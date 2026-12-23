
# Define a mutable struct to hold the Legendre polynomial and derivatives
mutable struct LegendrePoly
    p0::Float64   # Nth order Legendre polynomial
    p0_1::Float64 # First derivative of p0
    p0_2::Float64 # Second derivative of p0
    p1::Float64   # (N-1)th order Legendre polynomial
    p1_1::Float64 # First derivative of p1
    p1_2::Float64 # Second derivative of p1
    p2::Float64   # (N-2)th order Legendre polynomial
    p2_1::Float64 # First derivative of p2
    p2_2::Float64 # Second derivative of p2
    p00::Float64  # (N+1)th order Legendre polynomial
    p00_1::Float64 # First derivative of p00
    p00_2::Float64 # Second derivative of p00
end

# Write a value to every local copy of a global point (periodic duplicates chain).
@inline function _nc_assign_ip!(M, ip0, val, ip_dup_next)
    ip = ip0
    while true
        M[ip] = val
        ip = ip_dup_next[ip]
        (ip == 0 || ip == ip0) && break
    end
    return nothing
end

@inline function _nc_assign_gip!(M, gip, val, gip2ip, ip_dup_next)
    _nc_assign_ip!(M, gip2ip[gip], val, ip_dup_next)
    return nothing
end

mutable struct _NcfSyncPlan
    ns::Int
    ips::Vector{Int}
    write::BitVector
    gips::Vector{Int}
    send_slots::Vector{Int}
    send_counts::Vector{Int32}
    recv_counts::Vector{Int32}
    recv_dest::Vector{Int}
    nf::Int
    vals::Vector{Float64}
    sendv::Vector{Float64}
    recvv::Vector{Float64}
    backv::Vector{Float64}
    chosen::Vector{Int}
    sc::Vector{Int32}
    rc::Vector{Int32}
end

function _ensure_ncf_sync_plan!(mesh)::_NcfSyncPlan
    mesh.ncf_sync !== nothing && return mesh.ncf_sync
    comm = get_mpi_comm()
    np = MPI.Comm_size(comm)
    rank = MPI.Comm_rank(comm)
    if np <= 1
        mesh.ncf_sync = _NcfSyncPlan(0, Int[], BitVector(), Int[], Int[],
                                     Int32[], Int32[], Int[],
                                     0, Float64[], Float64[], Float64[],
                                     Float64[], Int[], Int32[], Int32[])
        return mesh.ncf_sync::_NcfSyncPlan
    end
    write_gips = Set{Int}()
    for arr in (mesh.IPc_list, mesh.IPc_list_pg)
        if arr isa AbstractMatrix && size(arr, 2) > 0
            for j = 1:size(arr, 2), i = 1:size(arr, 1)
                ip = Int(arr[i, j])
                ip >= 1 && push!(write_gips, Int(mesh.ip2gip[ip]))
            end
        end
    end
    parts = MPI.gather(collect(write_gips), comm; root = 0)
    allg = rank == 0 ? reduce(vcat, parts; init = Int[]) : Int[]
    allg = MPI.bcast(allg, 0, comm)
    T = Set{Int}(allg)
    ips0 = Int[]; gips0 = Int[]; owners0 = Int[]; write0 = BitVector()
    seen = Set{Int}()
    for ip = 1:Int(mesh.npoin)
        g = Int(mesh.ip2gip[ip])
        (g in T && !(g in seen)) || continue
        push!(seen, g)
        push!(ips0, ip); push!(gips0, g)
        push!(owners0, Int(mesh.gip2owner[ip]))
        push!(write0, g in write_gips)
    end
    # First exchange: owners learn which of their gips are shared with other ranks.
    groups0 = [Int[] for _ = 1:np]
    for j = 1:length(ips0)
        o = owners0[j]
        o != rank && push!(groups0[o + 1], j)
    end
    sc0 = Vector{Int32}(undef, np)
    send_g0 = Int64[]
    for o = 1:np
        sc0[o] = Int32(length(groups0[o]))
        for j in groups0[o]
            push!(send_g0, gips0[j])
        end
    end
    rc0 = MPI.Alltoall(MPI.UBuffer(sc0, 1), comm)
    recv_g0 = Vector{Int64}(undef, sum(rc0))
    MPI.Alltoallv!(MPI.VBuffer(send_g0, sc0), MPI.VBuffer(recv_g0, rc0), comm)
    shared_on_owner = Set{Int}(Int(g) for g in recv_g0)
    keep = [owners0[j] != rank ||
            (owners0[j] == rank && (gips0[j] in shared_on_owner))
            for j = 1:length(ips0)]
    ips = ips0[keep]; gips = gips0[keep]
    owners = owners0[keep]; write = write0[keep]
    ns = length(ips)
    send_groups = [Int[] for _ = 1:np]
    for j = 1:ns
        o = owners[j]
        o != rank && push!(send_groups[o + 1], j)
    end
    send_slots = Int[]
    send_counts = Vector{Int32}(undef, np)
    for o = 1:np
        append!(send_slots, send_groups[o])
        send_counts[o] = Int32(length(send_groups[o]))
    end
    recv_counts = MPI.Alltoall(MPI.UBuffer(send_counts, 1), comm)
    send_gip = Int64[gips[j] for j in send_slots]
    recv_gip = Vector{Int64}(undef, sum(recv_counts))
    MPI.Alltoallv!(MPI.VBuffer(send_gip, send_counts),
                   MPI.VBuffer(recv_gip, recv_counts), comm)
    slot_of = Dict{Int,Int}(gips[j] => j for j = 1:ns)
    recv_dest = Vector{Int}(undef, length(recv_gip))
    for (k, g) in enumerate(recv_gip)
        j = get(slot_of, Int(g), 0)
        j == 0 && error("NCF sync: owner missing gip $(g)")
        recv_dest[k] = j
    end
    mesh.ncf_sync = _NcfSyncPlan(ns, ips, write, gips, send_slots,
                                 send_counts, recv_counts, recv_dest,
                                 0, Float64[], Float64[], Float64[],
                                 Float64[], Int[], Int32[], Int32[])
    return mesh.ncf_sync::_NcfSyncPlan
end

function _nc_sync_buffers!(plan::_NcfSyncPlan, nf::Int)
    if plan.nf != nf
        ns = plan.ns
        plan.nf = nf
        plan.vals = Vector{Float64}(undef, ns * nf)
        plan.sendv = Vector{Float64}(undef, length(plan.send_slots) * nf)
        plan.recvv = Vector{Float64}(undef, sum(plan.recv_counts) * nf)
        plan.backv = Vector{Float64}(undef, length(plan.recv_dest) * nf)
        plan.chosen = Vector{Int}(undef, ns)
        np = MPI.Comm_size(get_mpi_comm())
        resize!(plan.sc, np)
        resize!(plan.rc, np)
        for i = 1:np
            plan.sc[i] = Int32(plan.send_counts[i] * nf)
            plan.rc[i] = Int32(plan.recv_counts[i] * nf)
        end
    end
    return nothing
end

function _nc_sync_ncf!(a, mesh)
    plan = _ensure_ncf_sync_plan!(mesh)::_NcfSyncPlan
    comm = get_mpi_comm()
    np = MPI.Comm_size(comm)
    np <= 1 && return nothing
    ismat = ndims(a) == 2
    nf = ismat ? size(a, 2) : 1
    _nc_sync_buffers!(plan, nf)
    ns = plan.ns
    rank = MPI.Comm_rank(comm)
    vals = plan.vals
    for j = 1:ns
        base = (j - 1) * nf
        if plan.write[j]
            ip = plan.ips[j]
            for f = 1:nf
                vals[base + f] = ismat ? Float64(a[ip, f]) : Float64(a[ip])
            end
        else
            for f = 1:nf
                vals[base + f] = NaN
            end
        end
    end
    sendv = plan.sendv
    for (k, j) in enumerate(plan.send_slots)
        src = (j - 1) * nf
        dst = (k - 1) * nf
        for f = 1:nf
            sendv[dst + f] = vals[src + f]
        end
    end
    sc = plan.sc
    rc = plan.rc
    recvv = plan.recvv
    MPI.Alltoallv!(MPI.VBuffer(sendv, sc), MPI.VBuffer(recvv, rc), comm)
    chosen = plan.chosen
    fill!(chosen, typemax(Int))
    for j = 1:ns
        if plan.write[j]
            chosen[j] = rank
        end
    end
    k = 1
    for src_rank = 0:np-1
        nc = Int(plan.recv_counts[src_rank + 1])
        for _ = 1:nc
            ub = (k - 1) * nf
            j = plan.recv_dest[k]
            k += 1
            if !isnan(recvv[ub + 1]) && src_rank < chosen[j]
                chosen[j] = src_rank
                vb = (j - 1) * nf
                for f = 1:nf
                    vals[vb + f] = recvv[ub + f]
                end
            end
        end
    end
    backv = plan.backv
    for (k, j) in enumerate(plan.recv_dest)
        src = (j - 1) * nf
        dst = (k - 1) * nf
        for f = 1:nf
            backv[dst + f] = vals[src + f]
        end
    end
    back_recv = plan.sendv
    MPI.Alltoallv!(MPI.VBuffer(backv, rc), MPI.VBuffer(back_recv, sc), comm)
    for (k, j) in enumerate(plan.send_slots)
        src = (k - 1) * nf
        dst = (j - 1) * nf
        for f = 1:nf
            vals[dst + f] = back_recv[src + f]
        end
    end
    for j = 1:ns
        base = (j - 1) * nf
        ip0 = plan.ips[j]
        for f = 1:nf
            v = vals[base + f]
            if isnan(v)
                v = ismat ? Float64(a[ip0, f]) : Float64(a[ip0])
            end
            if ismat
                ip = ip0
                while true
                    a[ip, f] = v
                    ip = mesh.ip_dup_next[ip]
                    (ip == 0 || ip == ip0) && break
                end
            else
                _nc_assign_ip!(a, ip0, v, mesh.ip_dup_next)
            end
        end
    end
    return nothing
end

# Function to construct the Legendre polynomial and its derivatives
function legendre_poly_loc(n::Int, x::Float64)::LegendrePoly
    # Initialize all polynomials and their derivatives
    p2, p2_1, p2_2 = 0.0, 0.0, 0.0
    p1, p1_1, p1_2 = 0.0, 0.0, 0.0
    p0, p0_1, p0_2 = 1.0, 0.0, 0.0
    p00, p00_1, p00_2 = 1.0, 0.0, 0.0

    # Construct the Nth order Legendre polynomial using recurrence relations
    for j in 1:n
        # Save previous values
        p2, p2_1, p2_2 = p1, p1_1, p1_2
        p1, p1_1, p1_2 = p0, p0_1, p0_2

        # Recurrence coefficients
        a = (2.0 * j - 1.0) / j
        b = (j - 1.0) / j
        # Update p0 and its derivatives
        p0 = a * x * p1 - b * p2
        p0_1 = a * (p1 + x * p1_1) - b * p2_1
        p0_2 = a * (2.0 * p1_1 + x * p1_2) - b * p2_2

        # For p00 (N+1 order polynomial)
        a = (2.0 * j + 1.0) / (j + 1.0)
        b = j / (j + 1.0)
        p00 = a * x * p0 - b * p1
        p00_1 = a * (p0 + x * p0_1) - b * p1_1
        p00_2 = a * (2.0 * p0_1 + x * p0_2) - b * p1_2
    end

    # Return the Legendre polynomial and its derivatives as a struct
    return LegendrePoly(p0, p0_1, p0_2, p1, p1_1, p1_2, p2, p2_1, p2_2, p00, p00_1, p00_2)
end


# Lagrange Polynomial Construction
function lagrange_poly(L, xq, xgl, nq, ngl)
    L .= 1.0

    for i in 1:ngl
        for j in 1:ngl
            if i != j
                for k in 1:nq
                    L[i, k] *= (xq[k] - xgl[j]) / (xgl[i] - xgl[j])
                end
            end
        end
    end
end

function scatter_gather_projection!(plane, nglx, ngly, nglz)
    ngl1, ngl2 = (plane == 1) ? (nglx, ngly) :
                 (plane == 2) ? (nglx, nglz) :
                 (plane == 3) ? (ngly, nglz) : (0, 0)

    nq1 = ngl1 + 1
    nq2 = ngl2 + 1
    nngl = ngl1 * ngl2

    Psg = zeros(Float64, nngl, nngl, 8)
    M = zeros(Float64, nngl, nngl)
    xlgl1 = basis_structs_ξ_ω!(LGL(), ngl1-1, CPU())
    xlgl2 = basis_structs_ξ_ω!(LGL(), ngl2-1, CPU())
    qlgl1 = basis_structs_ξ_ω!(LGL(), nq1-1, CPU())
    qlgl2 = basis_structs_ξ_ω!(LGL(), nq2-1, CPU())

    xgl1, wgl1 = xlgl1.ξ, xlgl1.ω
    xgl2, wgl2 = xlgl2.ξ, xlgl2.ω
    xq1, wq1 = qlgl1.ξ, qlgl1.ω
    xq2, wq2 = qlgl2.ξ, qlgl2.ω

    xq3, xq4 = copy(xq1), copy(xq2)
    L1o, L2o = zeros(Float64, ngl1, nq1), zeros(Float64, ngl2, nq2)
    L1, L2, L3, L4 = zeros(Float64, ngl1, nq1), zeros(Float64, ngl2, nq2), zeros(Float64, ngl1, nq1), zeros(Float64, ngl2, nq2)

    lagrange_poly(L1o, xq1, xgl1, nq1, ngl1)
    lagrange_poly(L2o, xq2, xgl2, nq2, ngl2)

    # Scaling factors
    s = 0.5
    o1 = -0.5
    o2 = 0.5

    # Offset quadrature points
    xq1 .= o1 .+ s .* xq1
    xq3 .= o2 .+ s .* xq3
    xq2 .= o1 .+ s .* xq2
    xq4 .= o2 .+ s .* xq4

    lagrange_poly(L1, xq1, xgl1, nq1, ngl1)
    lagrange_poly(L2, xq2, xgl2, nq2, ngl2)
    lagrange_poly(L3, xq3, xgl1, nq1, ngl1)
    lagrange_poly(L4, xq4, xgl2, nq2, ngl2)

    # Initialize matrices
    M .= 0.0
    Psg .= 0.0

    # Compute projection matrices
    for l in 1:ngl1, k in 1:ngl2
        mm = (l - 1) * ngl2 + k
        for j in 1:ngl1, i in 1:ngl2
            nn = (j - 1) * ngl2 + i
            for q in 1:nq1, p in 1:nq2
                M[nn, mm] += L2o[i, p] * L1o[j, q] * L2o[k, p] * L1o[l, q] * wq2[p] * wq1[q]
                Psg[nn, mm, 1] += L2[i, p] * L1[j, q] * L2o[k, p] * L1o[l, q] * wq2[p] * wq1[q]
                Psg[nn, mm, 2] += L4[i, p] * L1[j, q] * L2o[k, p] * L1o[l, q] * wq2[p] * wq1[q]
                Psg[nn, mm, 3] += L2[i, p] * L3[j, q] * L2o[k, p] * L1o[l, q] * wq2[p] * wq1[q]
                Psg[nn, mm, 4] += L4[i, p] * L3[j, q] * L2o[k, p] * L1o[l, q] * wq2[p] * wq1[q]
                Psg[nn, mm, 5] += L2o[i, p] * L1o[j, q] * L2[k, p] * L1[l, q] * wq2[p] * wq1[q] * s * s
                Psg[nn, mm, 6] += L2o[i, p] * L1o[j, q] * L4[k, p] * L1[l, q] * wq2[p] * wq1[q] * s * s
                Psg[nn, mm, 7] += L2o[i, p] * L1o[j, q] * L2[k, p] * L3[l, q] * wq2[p] * wq1[q] * s * s
                Psg[nn, mm, 8] += L2o[i, p] * L1o[j, q] * L4[k, p] * L3[l, q] * wq2[p] * wq1[q] * s * s
            end
        end
    end

    # Matrix inversion using LU decomposition
    M_inv = inv(M)

    # Final projection matrix computation
    for i in 1:8
        Psg[:, :, i] = Psg[:, :, i] * M_inv
    end

    # Fix for 2D
    if ngl2 == 1
        Psg[:, :, 1] = 0.5 * (Psg[:, :, 1] + Psg[:, :, 2])
        Psg[:, :, 2] = 0.5 * (Psg[:, :, 3] + Psg[:, :, 4])
        Psg[:, :, 3] = Psg[:, :, 5] + Psg[:, :, 6]
        Psg[:, :, 4] = Psg[:, :, 7] + Psg[:, :, 8]
    elseif ngl1 == 1
        Psg[:, :, 1] = 0.5 * (Psg[:, :, 1] + Psg[:, :, 3])
        Psg[:, :, 2] = 0.5 * (Psg[:, :, 2] + Psg[:, :, 4])
        Psg[:, :, 3] = Psg[:, :, 5] + Psg[:, :, 7]
        Psg[:, :, 4] = Psg[:, :, 6] + Psg[:, :, 8]
    end

    return Psg
end

function build_interpolation(ra, rb, wa)
    Nra = length(ra)
    Nrb = length(rb)

    # Initialize the interpolation matrix
    I_a2b = zeros(Float64, Nrb, Nra)

    # Loop over all points in rb
    for k in 1:Nrb
        d = 0.0
        # Loop over all points in ra
        for j in 1:Nra
            # Check if ra and rb values are approximately equal
            if isapprox(rb[k], ra[j], atol=sqrt(eps(Float64)))
                # Set the entire row to 0
                I_a2b[k, :] .= 0.0
                # Set the matching element to 1
                I_a2b[k, j] = 1.0
                d = 1.0
                break
            end
            # Compute the value for I_a2b
            I_a2b[k, j] = wa[j] / (rb[k] - ra[j])
            d += wa[j] / (rb[k] - ra[j])
        end

        # Normalize the row by dividing by d
        if d != 1.0  # Avoid redundant division for the case where d was set to 1.0
            for j in 1:Nra
                I_a2b[k, j] /= d
            end
        end
    end

    return I_a2b
end


function barycentric_weights(ra)
    Nra = length(ra)
    wa = ones(Float64, Nra)  # Initialize weights to 1

    # Loop over all points in ra to compute barycentric weights
    for k in 1:Nra
        for j in 1:Nra
            if j != k
                wa[k] *= (ra[k] - ra[j])
            end
        end
        wa[k] = 1.0 / wa[k]  # Final weight is the reciprocal
    end

    return wa
end


function build_projection_1d(ξa)
    Np = length(ξa)

    # Create the barycentric weights
    ωa = barycentric_weights(ξa)

    # Create top and bottom grids
    ξa_t = (ξa .+ 1) ./ 2
    ξa_b = (ξa .- 1) ./ 2

    # Initialize interpolation matrices
    interp = zeros(Float64, Np, Np, 2)

    # Build interpolation matrices
    interp[:, :, 1] = build_interpolation(ξa, ξa_t, ωa)
    interp[:, :, 2] = build_interpolation(ξa, ξa_b, ωa)

    # Build the mass matrix and its inverse
    lgb =  basis_structs_ξ_ω!(LG(),Np-1, CPU())
    ξb, ωb_gl = lgb.ξ, lgb.ω
    # Get barycentric weights for ξb
    ωb = barycentric_weights(ξb)

    # Build interpolation matrices I_a2b and I_b2a
    I_a2b = build_interpolation(ξa, ξb, ωa)
    I_b2a = build_interpolation(ξb, ξa, ωb)

    # Initialize mass matrix M and its inverse MI
    M = diagm(ωb_gl)   # Mass matrix
    MI = diagm(1.0 ./ ωb_gl)  # Inverse of the mass matrix

    # Update M and MI using interpolation matrices
    M = transpose(I_a2b) * M * I_a2b
    MI = I_b2a * MI * transpose(I_b2a)

    # Create the projection matrices
    project = zeros(Float64, Np, Np, 2)
    project[:, :, 1] = MI * (transpose(interp[:, :, 1]) * M) / 2
    project[:, :, 2] = MI * (transpose(interp[:, :, 2]) * M) / 2

    return interp, project
end



function p8est_transfer_q!(q_dst, q_src, lvl_src, lvl_dst, mesh_dst, mesh_src, n2o_ele_map, interp, project, SD::NSD_3D)

    # Dimensions of the source and destination grids (global variables nglx, ngly, nglz are assumed defined)
    nx = mesh_dst.ngl
    ny = mesh_dst.ngl
    nz = mesh_dst.ngl
    np = nx * ny * nz  # Number of points
    nf = size(q_dst, 2)  # Number of fields
    child_order = [[1,2,2],[2,2,2],[1,2,1],[2,2,1],[1,1,2],[2,1,2],[1,1,1],[2,1,1]]

    num_elem = length(lvl_dst)  # Number of elements in destination

    # Temporary storage for interpolation and projection
    qx = zeros(Float64, np, nf)
    qxy = zeros(Float64, np, nf)


    # Ensure the interpolation matrices are computed
    # if !@isdefined(interp_x)
    #     global interp_x, project_x, interp_y, project_y, interp_z, project_z
    interp_x  = interp
    interp_y  = interp
    interp_z  = interp
    project_x = project
    project_y = project
    project_z = project
    # end
    # @info "interp_x", interp_x[:,:,1], interp_x[:,:,1]
    # @info "project_x", project_x[:,:,1], project_x[:,:,1]

    # Initialize source and destination element indices
    k_dst, o_dst = 1, 0
    k_src, o_src = 1, 0
    ip_dst = 0
    ip_src = 0
    # @info n2o_ele_map
    # Main transfer loop
    if typeof(n2o_ele_map) == Vector
        while k_dst <= num_elem
            k_src = n2o_ele_map[k_dst]
            
            # Source and Destination are at the same level
            if lvl_src[k_src] == lvl_dst[k_dst]
                for k=1:nz, j=1:ny, i=1:nx
                    for f in 1:nf
                        ip_dst = mesh_dst.connijk[k_dst,i,j,k]
                        ip_src = mesh_src.connijk[k_src,i,j,k]
                        q_dst[ip_dst, f] = q_src[ip_src, f]
                    end
                end
                k_dst += 1

            # Destination is refined (hanging node)
            elseif lvl_src[k_src] < lvl_dst[k_dst]
                # Interpolate for each child
                for order in child_order
                    cx = order[1]
                    cy = order[2]
                    cz = order[3]
                    qx .= 0.0
                    qxy .= 0.0

                    # Zero out q_dst for this element
                    for k=1:nz, j=1:ny, i=1:nx
                        for f in 1:nf
                            ip_dst = mesh_dst.connijk[k_dst,i,j,k]
                            ip_src = mesh_src.connijk[k_src,i,j,k]
                            q_dst[ip_dst, f] = 0.0
                        end
                    end

                    # Interpolation in x: (I ⊗ I ⊗ A) * v
                    for iz in 0:nz-1, iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = mesh_src.connijk[k_src,ix+1,iy+1,iz+1]
                                qx[(iz * ny + iy) * nx + jx + 1, f] += interp_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Interpolation in y: (I ⊗ A ⊗ I) * v
                    for iy in 0:ny-1, jy in 0:ny-1
                        for iz in 0:nx-1, ix in 0:nx-1
                            for f in 1:nf
                                # ip_dst = mesh_dst.connijk[k_dst,ix+1,jy+1]
                                qxy[(iz * ny + jy) * nx + ix + 1, f] += interp_y[jy + 1, iy + 1, cy] * qx[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                    # # Interpolation in z: (A ⊗ I ⊗ I) * v
                    for iz in 0:nz-1, jz in 0:nz-1
                        for iy in 0:ny-1, ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = mesh_dst.connijk[k_dst,ix+1,iy+1,jz+1]
                                q_dst[ip_dst, f] += interp_z[jz + 1, iz + 1, cz] * qxy[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end
                    k_dst += 1
                    k_src = n2o_ele_map[k_dst]
                end
                # k_src += 1
            end
        end
    else
        while k_dst <= num_elem
            k_src_vec = n2o_ele_map[k_dst]
            k_src = k_src_vec[1]
            # Source and Destination are at the same level
            if lvl_src[k_src] == lvl_dst[k_dst]
                for k=1:nz, j=1:ny, i=1:nx
                    for f in 1:nf
                        ip_dst = mesh_dst.connijk[k_dst,i,j,k]
                        ip_src = mesh_src.connijk[k_src,i,j,k]
                        q_dst[ip_dst, f] = q_src[ip_src, f]
                    end
                end
                k_dst += 1

            # Destination is refined (hanging node)
            elseif lvl_src[k_src] < lvl_dst[k_dst]
                # Interpolate for each child
                for order in child_order
                    cx = order[1]
                    cy = order[2]
                    cz = order[3]
                    qx .= 0.0
                    qxy .= 0.0

                    # Zero out q_dst for this element
                    for k=1:nz, j=1:ny, i=1:nx
                        for f in 1:nf
                            ip_dst = mesh_dst.connijk[k_dst,i,j,k]
                            ip_src = mesh_src.connijk[k_src,i,j,k]
                            q_dst[ip_dst, f] = 0.0
                        end
                    end

                    # Interpolation in x: (I ⊗ I ⊗ A) * v
                    for iz in 0:nz-1, iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = mesh_src.connijk[k_src,ix+1,iy+1,iz+1]
                                # @info k_src
                                qx[(iz * ny + iy) * nx + jx + 1, f] += interp_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Interpolation in y: (I ⊗ A ⊗ I) * v
                    for iz in 0:nz-1, iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                # ip_dst = mesh_dst.connijk[k_dst,ix+1,jy+1,iz+1]
                                qxy[(iz * ny + jy) * nx + ix + 1, f] += interp_y[jy + 1, iy + 1, cy] * qx[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                    # # Interpolation in z: (A ⊗ I ⊗ I) * v
                    for iz in 0:nz-1, jz in 0:nz-1
                        for iy in 0:ny-1, ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = mesh_dst.connijk[k_dst,ix+1,iy+1,jz+1]
                                q_dst[ip_dst, f] += interp_z[jz + 1, iz + 1, cz] * qxy[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end
                    k_src = n2o_ele_map[k_dst][1]
                    k_dst += 1
                end
                # k_src += 1
            else
                # Source is refined (hanging node)
                # Zero out q_dst for this element
                for k=1:nz, j=1:ny, i=1:nx
                    for f in 1:nf
                        ip_dst = mesh_dst.connijk[k_dst,i,j,k]
                        q_dst[ip_dst, f] = 0.0
                    end
                end

                # Interpolation with projection in x, y, and z
                for order in 1:8
                    k_src_i = k_src_vec[order]
                    cx = child_order[order][1]
                    cy = child_order[order][2]
                    cz = child_order[order][3]
                    qx .= 0.0
                    qxy .= 0.0

                    # Projection in x: (I ⊗ I ⊗ A) * v
                    for iz in 0:nz-1, iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = mesh_src.connijk[k_src_i,ix+1,iy+1,iz+1]
                                qx[(iz * ny + iy) * nx + jx + 1, f] += project_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Projection in y: (I ⊗ A ⊗ I) * v
                    for iz in 0:nz-1, iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                # ip_dst = mesh_dst.connijk[k_dst,ix+1,jy+1]
                                qxy[(iz * ny + jy) * nx + ix + 1, f] += project_y[jy + 1, iy + 1, cy] * qx[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                    #     # Projection in z: (A ⊗ I ⊗ I) * v
                    for iz in 0:nz-1, jz in 0:nz-1
                        for iy in 0:ny-1, ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = mesh_dst.connijk[k_dst,ix+1,iy+1,jz+1]
                                q_dst[ip_dst, f] += project_z[jz + 1, iz + 1, cz] * qxy[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                end
                k_dst += 1
            end
        end
    end
end



function p8est_transfer_q!(q_dst, q_src, lvl_src, lvl_dst, mesh_dst, mesh_src, n2o_ele_map, interp, project, SD::NSD_2D)

    # Dimensions of the source and destination grids (global variables nglx, ngly, nglz are assumed defined)
    nx = mesh_dst.ngl
    ny = mesh_dst.ngl
    np = nx * ny  # Number of points
    nf = size(q_dst, 2)  # Number of fields
    child_order = [[2,1],[2,2],[1,1],[1,2]]

    num_elem = length(lvl_dst)  # Number of elements in destination

    # Temporary storage for interpolation and projection
    qx = zeros(Float64, np, nf)
    # qxy = zeros(Float64, np, nf)

    # lgl = basis_structs_ξ_ω!(LGL(), mesh_dst.nop, CPU())

    # Ensure the interpolation matrices are computed
    # if !@isdefined(interp_x)
        # global interp_x, project_x, interp_y, project_y
    interp_x  = interp
    interp_y  = interp
    project_x = project
    project_y = project
    # project_y = build_projection_1d(lgl.ξ)
    # end

    # Initialize source and destination element indices
    k_dst, o_dst = 1, 0
    k_src, o_src = 1, 0
    ip_dst = 0
    ip_src = 0
    # Main transfer loop
    # @info "typeof(n2o_ele_map) == Vector", (n2o_ele_map)
    if typeof(n2o_ele_map) == Vector{Int64}
        while k_dst <= num_elem
            k_src = n2o_ele_map[k_dst]
            # @info k_dst, lvl_src[k_src] , lvl_dst[k_dst]
            # Source and Destination are at the same level
            if lvl_src[k_src] == lvl_dst[k_dst]
                for j=1:mesh_dst.ngl, i=1:mesh_dst.ngl
                    for f in 1:nf
                        ip_dst = mesh_dst.connijk[k_dst,i,j]
                        ip_src = mesh_src.connijk[k_src,i,j]
                        q_dst[ip_dst, f] = q_src[ip_src, f]
                    end
                end
                k_dst += 1

            # Destination is refined (hanging node)
            elseif lvl_src[k_src] < lvl_dst[k_dst]
                # Interpolate for each child
                for order in child_order
                    cy = order[2]
                    cx = order[1]
                    qx .= 0.0
                    # qxy .= 0.0

                    # Zero out q_dst for this element
                    for j=1:mesh_dst.ngl, i=1:mesh_dst.ngl
                        for f in 1:nf
                            ip_dst = mesh_dst.connijk[k_dst,i,j]
                            ip_src = mesh_src.connijk[k_src,i,j]
                            q_dst[ip_dst, f] = 0.0
                        end
                    end

                    # Interpolation in x: (I ⊗ I ⊗ A) * v
                    for iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = mesh_src.connijk[k_src,ix+1,iy+1]
                                qx[iy * nx + jx + 1, f] += interp_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Interpolation in y: (I ⊗ A ⊗ I) * v
                    for iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = mesh_dst.connijk[k_dst,ix+1,jy+1]
                                q_dst[ip_dst, f] += interp_y[jy + 1, iy + 1, cy] * qx[iy * nx + ix + 1, f]
                            end
                        end
                    end

                    # # Interpolation in z: (A ⊗ I ⊗ I) * v
                    # for iz in 0:nz-1, jz in 0:nz-1
                    #     for iy in 0:ny-1, ix in 0:nx-1
                    #         for f in 1:nf
                    #             q_dst[f, n, o_dst + (jz * ny + iy) * nx + ix + 1] += interp_z[jz + 1, iz + 1, cz] * qxy[f, (iz * ny + iy) * nx + ix + 1]
                    #         end
                    #     end
                    # end
                    # @info k_dst, k_src
                    k_src = n2o_ele_map[k_dst]
                    k_dst += 1
                end
                # k_src += 1
            else
                # @info lvl_dst
            end
        end
    else
        # @info lvl_src
        while k_dst <= num_elem
            k_src_vec = n2o_ele_map[k_dst]
            k_src = k_src_vec[1]
            # @info k_dst, k_src, lvl_src[k_src], lvl_dst[k_dst]
            # Source and Destination are at the same level
            if lvl_src[k_src] == lvl_dst[k_dst]
                for j=1:mesh_dst.ngl, i=1:mesh_dst.ngl
                    for f in 1:nf
                        ip_dst = mesh_dst.connijk[k_dst,i,j]
                        ip_src = mesh_src.connijk[k_src,i,j]
                        q_dst[ip_dst, f] = q_src[ip_src, f]
                    end
                end
                k_dst += 1

            # Destination is refined (hanging node)
            elseif lvl_src[k_src] < lvl_dst[k_dst]
                # Interpolate for each child
                for order in child_order
                    cy = order[2]
                    cx = order[1]
                    qx .= 0.0
                    # qxy .= 0.0

                    # Zero out q_dst for this element
                    for j=1:mesh_dst.ngl, i=1:mesh_dst.ngl
                        for f in 1:nf
                            ip_dst = mesh_dst.connijk[k_dst,i,j]
                            ip_src = mesh_src.connijk[k_src,i,j]
                            q_dst[ip_dst, f] = 0.0
                        end
                    end

                    # Interpolation in x: (I ⊗ I ⊗ A) * v
                    for iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = mesh_src.connijk[k_src,ix+1,iy+1]
                                # @info k_src
                                qx[iy * nx + jx + 1, f] += interp_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Interpolation in y: (I ⊗ A ⊗ I) * v
                    for iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = mesh_dst.connijk[k_dst,ix+1,jy+1]
                                q_dst[ip_dst, f] += interp_y[jy + 1, iy + 1, cy] * qx[iy * nx + ix + 1, f]
                            end
                        end
                    end

                    # # Interpolation in z: (A ⊗ I ⊗ I) * v
                    # for iz in 0:nz-1, jz in 0:nz-1
                    #     for iy in 0:ny-1, ix in 0:nx-1
                    #         for f in 1:nf
                    #             q_dst[f, n, o_dst + (jz * ny + iy) * nx + ix + 1] += interp_z[jz + 1, iz + 1, cz] * qxy[f, (iz * ny + iy) * nx + ix + 1]
                    #         end
                    #     end
                    # end
                    k_src = n2o_ele_map[k_dst][1]
                    k_dst += 1
                end
                # k_src += 1
            else
                # Source is refined (hanging node)
                # Zero out q_dst for this element
                for j=1:mesh_dst.ngl, i=1:mesh_dst.ngl
                    for f in 1:nf
                        ip_dst = mesh_dst.connijk[k_dst,i,j]
                        q_dst[ip_dst, f] = 0.0
                    end
                end

                # Interpolation with projection in x, y, and z
                for order in 1:4
                    k_src_i = k_src_vec[order]
                    cy = child_order[order][2]
                    cx = child_order[order][1]
                    qx .= 0.0
                    # qxy .= 0.0

                    # Projection in x: (I ⊗ I ⊗ A) * v
                    for iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = mesh_src.connijk[k_src_i,ix+1,iy+1]
                                qx[iy * nx + jx + 1, f] += project_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Projection in y: (I ⊗ A ⊗ I) * v
                    for iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = mesh_dst.connijk[k_dst,ix+1,jy+1]
                                q_dst[ip_dst, f] += project_y[jy + 1, iy + 1, cy] * qx[iy * nx + ix + 1, f]
                            end
                        end
                    end

                    #     # Projection in z: (A ⊗ I ⊗ I) * v
                    #     for iz in 0:nz-1, jz in 0:nz-1
                    #         for iy in 0:ny-1, ix in 0:nx-1
                    #             for f in 1:nf
                    #                 q_dst[f, n, o_dst + (jz * ny + iy) * nx + ix + 1] += project_z[jz + 1, iz + 1, cz] * qxy[f, (iz * ny + iy) * nx + ix + 1]
                    #             end
                    #         end
                    #     end

                end
                k_dst += 1
            end
        end
    end
end




function DSS_nc_gather_mass!(M, mesh, SD::NSD_2D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                             non_conforming_facets, non_conforming_facets_parents_ghost, ip2gip, gip2ip, gip_gather_ghost, gip_gather_owner, N, interp)

    ngl = N+1
    Mg = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    M_gatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    Imn = KernelAbstractions.zeros(CPU(),  TInt, ngl)
    
    

    Lt = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)


    #     3
    #   -----
    # 1|     |2
    #  |     |
    #   -----
    #     4

    for ncf in non_conforming_facets
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child, ngl, n]
            IPp = conn[cell_ip_parent, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child, 1, n]
            IPp = conn[cell_ip_parent, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child, m, 1]
            IPp = conn[cell_ip_parent, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child, m, ngl]
            IPp = conn[cell_ip_parent, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        end
        Mg .= TFloat(0.0)
        M_gatter_tmp .= TFloat(0.0)

        @turbo for l = 1:ngl 
            I = Imn[l]
            for j = 1:ngl
                for i = 1:ngl
                    J = i + (j - 1)*ngl
                    Mg[l] += Mel[I,J,cell_ip_child]
                end
            end
        end


        for i = 1:ngl
            ipc = IPc[i]
            ipp = IPp[i]
            if ip2gip[ipc] == ip2gip[ipp]
                continue
            end
            for j = 1:ngl
                ipp = IPp[j]
                M[ipp] += Lt[j,i] * Mg[i]
            end
            
        end
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    num_p_ghost = size(non_conforming_facets_parents_ghost, 1)
    # if num_p_ghost == 0
    #     return
    # # end
    M_gather_ghost = KernelAbstractions.zeros(CPU(),  TFloat, num_p_ghost * (ngl))
    
    for (idx, ncf) in enumerate(non_conforming_facets_parents_ghost)
        cell_ip_child, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        end
        Mg .= TFloat(0.0)
        M_gatter_tmp .= TFloat(0.0)
        @turbo for l = 1:ngl
            I = Imn[l]
            for j = 1:ngl
                for i = 1:ngl
                    J = i + (j - 1) * ngl
                    Mg[l] += Mel[I,J,cell_ip_child]
                end
            end
        end


        for i = 1:ngl
            ipc = ip2gip[IPc[i]]
            ipp = gip_gather_ghost[(idx-1) * ngl + i]
            if ipc == ipp
                continue
            end
            for j = 1:ngl
                ipp = (idx-1) * ngl + j
                M_gather_ghost[ipp] += Lt[j,i] * Mg[i]
            end
            
        end
    end

    M_local = send_and_receive(M_gather_ghost, gip_gather_owner, comm)[1]
    gip_local = send_and_receive(gip_gather_ghost, gip_gather_owner, comm)[1]

    for (gip, m_value) in zip(gip_local, M_local)
        M[gip2ip[gip]] += m_value
    end
end

function DSS_nc_scatter_mass!(M, SD::NSD_2D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                              non_conforming_facets, non_conforming_facets_children_ghost, ip2gip, gip2ip, gip_scatter_ghost, gip_scatter_owner, N, interp, ip_dup_next)
    # gather and scatter
    ngl = N+1
    Ms = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    M_scatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    

    L = zeros(Float64, ngl, ngl)
    for ncf in non_conforming_facets
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
        Imn = zeros(TInt, ngl)
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child, ngl, n]
            IPp = conn[cell_ip_parent, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child, 1, n]
            IPp = conn[cell_ip_parent, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child, m, 1]
            IPp = conn[cell_ip_parent, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child, m, ngl]
            IPp = conn[cell_ip_parent, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        end
        Ms .= TFloat(0.0)
        M_scatter_tmp .= TFloat(0.0)
        @turbo for j = 1:ngl
            ipp = IPp[j]
            Ms[j] = M[ipp]
            for i = 1:ngl
                M_scatter_tmp[i] += L[i,j] * Ms[j]
            end
        end
        for i = 1:ngl
            ipc = IPc[i]
            ipp = IPp[i]
            _nc_assign_ip!(M, ipc, M_scatter_tmp[i], ip_dup_next)
        end
    end



    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    num_p_ghost = size(non_conforming_facets_children_ghost, 1)
    # if num_p_ghost == 0
    #     return
    # end
    M_scatter_ghost = KernelAbstractions.zeros(CPU(),  TFloat, num_p_ghost * (ngl))

    for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        cell_ip_parent, local_parent_facet_id, half = ncf
        Imn = zeros(TInt, ngl)
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPp = conn[cell_ip_parent, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPp = conn[cell_ip_parent, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPp = conn[cell_ip_parent, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPp = conn[cell_ip_parent, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        end
        Ms .= TFloat(0.0)
        M_scatter_tmp .= TFloat(0.0)
        @turbo for j = 1:ngl
            ipp = IPp[j]
            Ms[j] = M[ipp]
            for i = 1:ngl
                M_scatter_tmp[i] += L[i,j] * Ms[j]
            end
        end
        for i = 1:ngl
            ipc = (idx - 1) * ngl + i
            M_scatter_ghost[ipc] = M_scatter_tmp[i]
        end
    end
    M_local = send_and_receive(M_scatter_ghost, gip_scatter_owner, comm)[1]
    gip_local = send_and_receive(gip_scatter_ghost, gip_scatter_owner, comm)[1]
    for (gip, m_value) in zip(gip_local, M_local)
        _nc_assign_gip!(M, gip, m_value, gip2ip, ip_dup_next)
    end

end


function DSS_nc_gather_rhs!(M, SD::NSD_2D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                            non_conforming_facets, non_conforming_facets_parents_ghost, ip2gip, gip2ip, gip_gather_ghost, gip_gather_owner, N, neqs, interp)
    ngl = N+1
    Mg = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    M_gatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    

    Lt = zeros(Float64, ngl, ngl)


    #     3
    #   -----
    # 1|     |2
    #  |     |
    #   -----
    #     4

    # half 1 top, half 2 bottom
    for ncf in non_conforming_facets
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
        Imn = zeros(TInt, ngl)
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child, ngl, n]
            IPp = conn[cell_ip_parent, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child, 1, n]
            IPp = conn[cell_ip_parent, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child, m, 1]
            IPp = conn[cell_ip_parent, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child, m, ngl]
            IPp = conn[cell_ip_parent, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        end

        for ieq = 1:neqs
            Mg .= TFloat(0.0)
            M_gatter_tmp .= TFloat(0.0)

            
            Mg[:] .= Mel[cell_ip_child,m,n,ieq] #if inexact
            for i = 1:ngl
                ipc = IPc[i]
                ipp = IPp[i]
                if ip2gip[ipc] == ip2gip[ipp]
                    continue
                end
                for j = 1:ngl
                    M_gatter_tmp[j] += Lt[j,i] * Mg[i]
                end
                
            end
            for j = 1:ngl
                ipp = IPp[j]
                M[ipp,ieq] += M_gatter_tmp[j]
            end
        end
    end


    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    num_p_ghost = size(non_conforming_facets_parents_ghost, 1)
    # if num_p_ghost == 0
    #     return
    # end
    M_gather_ghost = KernelAbstractions.zeros(CPU(),  TFloat, num_p_ghost * (ngl), neqs)
    
    for (idx, ncf) in enumerate(non_conforming_facets_parents_ghost)
        cell_ip_child, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            Lt .= @view(interp[:,:,half])'
        end

        for ieq = 1:neqs
            Mg .= TFloat(0.0)
            M_gatter_tmp .= TFloat(0.0)

            Mg[:] .= Mel[cell_ip_child,m,n,ieq] #if inexact


            for i = 1:ngl
                ipc = ip2gip[IPc[i]]
                ipp = gip_gather_ghost[(idx-1) * ngl + i]
                if ipc == ipp
                    continue
                end
                for j = 1:ngl
                    ipp = (idx-1) * ngl + j
                    M_gather_ghost[ipp, ieq] += Lt[j,i] * Mg[i]
                end
                
            end
        end
    end
    for ieq in 1:neqs
        M_local = send_and_receive(@view(M_gather_ghost[:,ieq]), gip_gather_owner, comm)[1]
        gip_local = send_and_receive(gip_gather_ghost, gip_gather_owner, comm)[1]
        for (gip, m_value) in zip(gip_local, M_local)
            M[gip2ip[gip], ieq] += m_value
        end
    end
end

function DSS_nc_gather_rhs!(M, SD::NSD_2D, QT::Inexact, Mel::AbstractArray,
                            non_conforming_facets,
                            non_conforming_facets_parents_ghost, cache_ghost_p,
                            Mg, M_gatter_tmp, M_gather_ghost,
                            IPc_list, IPp_list, IPc_list_pg,
                            ip2gip, gip2ip, gip_gather_ghost, gip_local, N, neqs, interp)
    ngl = N+1

    #     3
    #   -----
    # 1|     |2
    #  |     |
    #   -----
    #     4

    # half 1 top, half 2 bottom
    for (idx, ncf) in enumerate(non_conforming_facets)

        cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
        end
        for ieq = 1:neqs
            fill!(Mg, zero(TFloat))
            fill!(M_gatter_tmp, zero(TFloat))

            if local_parent_facet_id == 1
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, ngl, k, ieq]
                end
            elseif local_parent_facet_id == 2
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, 1, k, ieq]
                end
            elseif local_parent_facet_id == 3
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, k, 1, ieq]
                end
            else
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, k, ngl, ieq]
                end
            end
            @inbounds for i = 1:ngl
                ipc = IPc_list[i, idx]
                ipp = IPp_list[i, idx]
                if ip2gip[ipc] == ip2gip[ipp]
                    continue
                end
                for j = 1:ngl
                    M_gatter_tmp[j] += interp[i, j, half] * Mg[i]
                end
            end
            @inbounds for j = 1:ngl
                ipp = IPp_list[j, idx]
                M[ipp, ieq] += M_gatter_tmp[j]
            end
        end
    end


    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    fill!(M_gather_ghost, zero(TFloat))
    
    for (idx, ncf) in enumerate(non_conforming_facets_parents_ghost)
        cell_ip_child, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
        end

        for ieq = 1:neqs
            fill!(Mg, zero(TFloat))
            fill!(M_gatter_tmp, zero(TFloat))

            if local_parent_facet_id == 1
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, ngl, k, ieq]
                end
            elseif local_parent_facet_id == 2
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, 1, k, ieq]
                end
            elseif local_parent_facet_id == 3
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, k, 1, ieq]
                end
            else
                @inbounds for k = 1:ngl
                    Mg[k] = Mel[cell_ip_child, k, ngl, ieq]
                end
            end

            @inbounds for i = 1:ngl
                ipc = ip2gip[IPc_list_pg[i, idx]]
                ipp = gip_gather_ghost[(idx-1) * ngl + i]
                if ipc == ipp
                    continue
                end
                for j = 1:ngl
                    ipp2 = (idx-1) * ngl + j
                    M_gather_ghost[ipp2, ieq] += interp[i, j, half] * Mg[i]
                end
            end
        end
    end
    for ieq in 1:neqs
        send_and_receive!(cache_ghost_p, @view(M_gather_ghost[:,ieq]))
        for (gip, m_value) in zip(gip_local, cache_ghost_p.combined_recv_data)
            M[gip2ip[gip], ieq] += m_value
        end
    end
end


function DSS_nc_scatter_rhs!(M, SD::NSD_2D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                             non_conforming_facets, non_conforming_facets_children_ghost, ip2gip, gip2ip, gip_scatter_ghost, gip_scatter_owner, N, interp)
    ngl = N+1
    Ms = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    M_scatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl)
    

    L = zeros(Float64, ngl, ngl)

    for ncf in non_conforming_facets
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
        Imn = zeros(TInt, ngl)
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child, ngl, n]
            IPp = conn[cell_ip_parent, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child, 1, n]
            IPp = conn[cell_ip_parent, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child, m, 1]
            IPp = conn[cell_ip_parent, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child, m, ngl]
            IPp = conn[cell_ip_parent, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        end
        Ms .= TFloat(0.0)
        M_scatter_tmp .= TFloat(0.0)
        @turbo for j = 1:ngl
            ipp = IPp[j]
            Ms[j] = M[ipp]
            for i = 1:ngl
                M_scatter_tmp[i] += L[i,j] * Ms[j]
            end
        end
        for i = 1:ngl
            ipc = IPc[i]
            M[ipc] = M_scatter_tmp[i]
        end
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    num_p_ghost = size(non_conforming_facets_children_ghost, 1)
    # if num_p_ghost == 0
    #     return
    # end
    M_scatter_ghost = KernelAbstractions.zeros(CPU(),  TFloat, num_p_ghost * (ngl))

    for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        cell_ip_parent, local_parent_facet_id, half = ncf
        Imn = zeros(TInt, ngl)
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
            IPp = conn[cell_ip_parent, 1, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
            IPp = conn[cell_ip_parent, ngl, n]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
            IPp = conn[cell_ip_parent, m, ngl]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
            IPp = conn[cell_ip_parent, m, 1]
            Imn = m .+ (n .- 1) .* ngl
            L .= @view(interp[:,:,half])
        end
        Ms .= TFloat(0.0)
        M_scatter_tmp .= TFloat(0.0)
        @turbo for j = 1:ngl
            ipp = IPp[j]
            Ms[j] = M[ipp]
            for i = 1:ngl
                M_scatter_tmp[i] += L[i,j] * Ms[j]
            end
        end
        for i = 1:ngl
            ipc = (idx - 1) * ngl + i
            M_scatter_ghost[ipc] = M_scatter_tmp[i]
        end
    end
    M_local = send_and_receive(M_scatter_ghost, gip_scatter_owner, comm)[1]
    gip_local = send_and_receive(gip_scatter_ghost, gip_scatter_owner, comm)[1]
    for (gip, m_value) in zip(gip_local, M_local)
        M[gip2ip[gip]] = m_value
    end
end

function DSS_nc_scatter_rhs!(M, SD::NSD_2D, QT::Inexact,
                             non_conforming_facets,
                             non_conforming_facets_children_ghost, cache_ghost_c,
                             Ms, M_scatter_tmp, M_scatter_ghost,
                             IPc_list, IPp_list, IPp_list_cg,
                             gip2ip, gip_local, N, interp, ip_dup_next)
    ngl = N+1

    for (idx, ncf) in enumerate(non_conforming_facets)
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
        end

        IPc = @view(IPc_list[:,idx])
        IPp = @view(IPp_list[:,idx])
        
        L   = @view(interp[:,:,half])

        fill!(Ms, zero(TFloat))
        fill!(M_scatter_tmp, zero(TFloat))
        @turbo for j = 1:ngl
            ipp = IPp[j]
            Ms[j] = M[ipp]
            for i = 1:ngl
                M_scatter_tmp[i] += L[i,j] * Ms[j]
            end
        end
        for i = 1:ngl
            ipc = IPc[i]
            _nc_assign_ip!(M, ipc, M_scatter_tmp[i], ip_dup_next)
        end
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        cell_ip_parent, local_parent_facet_id, half = ncf
        if (local_parent_facet_id == 1)
            m = ngl
            n = 1:ngl
        elseif (local_parent_facet_id == 2)
            m = 1
            n = 1:ngl
        elseif (local_parent_facet_id == 3)
            m = 1:ngl
            n = 1
        elseif (local_parent_facet_id == 4)
            m = 1:ngl
            n = ngl
        end

        IPp = @view(IPp_list_cg[:,idx])
        L   = @view(interp[:,:,half])

        fill!(Ms, TFloat(0.0))
        fill!(M_scatter_tmp, TFloat(0.0))
        @turbo for j = 1:ngl
            ipp = IPp[j]
            Ms[j] = M[ipp]
            for i = 1:ngl
                M_scatter_tmp[i] += L[i,j] * Ms[j]
            end
        end
        for i = 1:ngl
            ipc = (idx - 1) * ngl + i
            M_scatter_ghost[ipc] = M_scatter_tmp[i]
        end
    end
    send_and_receive!(cache_ghost_c, M_scatter_ghost)
    for (gip, m_value) in zip(gip_local, cache_ghost_c.combined_recv_data)
        _nc_assign_gip!(M, gip, m_value, gip2ip, ip_dup_next)
    end
end



function DSS_nc_gather_mass!(M, mesh, SD::NSD_3D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                             non_conforming_facets, non_conforming_facets_parents_ghost, ip2gip, gip2ip, gip_gather_ghost, gip_gather_owner, N, interp)

    ngl          = N+1
    ngl2         = ngl * ngl
    Mg           = KernelAbstractions.zeros(CPU(),  TFloat, ngl2)
    Lt_1         = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)
    Lt_2         = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)
    M_gatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl2)
    Imn          = KernelAbstractions.zeros(CPU(),  TInt,   ngl2)

    # half 1 top, half 2 bottom
    for ncf in non_conforming_facets
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  l, ngl, n]
            IPp = conn[cell_ip_parent, l, 1,   n]
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child,  l, 1,   n]
            IPp = conn[cell_ip_parent, l, ngl, n]
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child,  l, m, ngl]
            IPp = conn[cell_ip_parent, l, m, 1  ]
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child,  l, m, 1  ]
            IPp = conn[cell_ip_parent, l, m, ngl]
        elseif (local_parent_facet_id == 5) # right
            l = 1
            m = 1:ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  1,   m, n]
            IPp = conn[cell_ip_parent, ngl, m, n]
        elseif (local_parent_facet_id == 6) # left
            l = ngl
            m = 1:ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  ngl, m, n]
            IPp = conn[cell_ip_parent, 1,   m, n]
        end
        cnt = 1
        for k in n
            for j in m
                for i in l
                    Imn[cnt] = i + (j -1) * ngl + (k - 1) * ngl2
                    cnt      += 1
                end
            end
        end
        Lt_1 .= @view(interp[:,:,half_1])'
        Lt_2 .= @view(interp[:,:,half_2])'
        Mg .= TFloat(0.0)
        M_gatter_tmp .= TFloat(0.0)
        for q = 1:ngl2
            I = Imn[q]
            for k = 1:ngl
                for j = 1:ngl
                    for i = 1:ngl
                        J = i + (j - 1)*ngl + (k - 1)*ngl2
                        Mg[q] += Mel[I,J,cell_ip_child]
                    end
                end
            end
        end


        for i2 = 1:ngl
            for i1 = 1:ngl
                i = i1 + (i2 - 1) * ngl
                ipc = IPc[i]
                ipp = IPp[i]
                if ip2gip[ipc] == ip2gip[ipp]
                    continue
                end
                for j2 = 1:ngl
                    for j1 = 1:ngl
                        j = j1 + (j2 - 1) * ngl
                        ipp = IPp[j]
                        M[ipp] += Lt_1[j1,i1] * Lt_2[j2,i2] * Mg[i]
                    end
                end
            end
        end
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    num_p_ghost = size(non_conforming_facets_parents_ghost, 1)
    # if num_p_ghost == 0
    #     return
    # # end
    M_gather_ghost = KernelAbstractions.zeros(CPU(),  TFloat, num_p_ghost * (ngl2))
    
    for (idx, ncf) in enumerate(non_conforming_facets_parents_ghost)
        cell_ip_child, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  l, ngl, n]
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child,  l, 1,   n]
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child,  l, m, ngl]
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child,  l, m, 1  ]
        elseif (local_parent_facet_id == 5) # right
            l = 1
            m = 1:ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  1,   m, n]
        elseif (local_parent_facet_id == 6) # left
            l = ngl
            m = 1:ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  ngl, m, n]
        end
        cnt = 1
        for k in n
            for j in m
                for i in l
                    Imn[cnt] = i + (j -1) * ngl + (k - 1) * ngl2
                    cnt      += 1
                end
            end
        end
        Lt_1 .= @view(interp[:,:,half_1])'
        Lt_2 .= @view(interp[:,:,half_2])'
        Mg .= TFloat(0.0)
        M_gatter_tmp .= TFloat(0.0)

        for q = 1:ngl2
            I = Imn[q]
            for k = 1:ngl
                for j = 1:ngl
                    for i = 1:ngl
                        J = i + (j - 1)*ngl + (k - 1)*ngl2
                        Mg[q] += Mel[I,J,cell_ip_child]
                    end
                end
            end
        end

        for i2 = 1:ngl
            for i1 = 1:ngl
                i = i1 + (i2 - 1) * ngl
                ipc = ip2gip[IPc[i]]
                ipp = gip_gather_ghost[(idx-1) * ngl2 + i]
                if ipc == ipp
                    continue
                end
                for j2 = 1:ngl
                    for j1 = 1:ngl
                        j = j1 + (j2 - 1) * ngl
                        ipp = (idx-1) * ngl2 + j
                        M_gather_ghost[ipp] += Lt_1[j1,i1] * Lt_2[j2,i2] * Mg[i]
                    end
                end
            end
        end
    end
    # # @info "gip_gather_owner", rank, gip_gather_owner
    M_local = send_and_receive(M_gather_ghost, gip_gather_owner, comm)[1]
    gip_local = send_and_receive(gip_gather_ghost, gip_gather_owner, comm)[1]
    # @info "M_local", rank, [(mesh.coords[1,gip2ip[gip]], mesh.coords[2,gip2ip[gip]], gip) for gip in gip_local]

    # println("[DBG mass R$(rank)] pgip_ghost=$(collect(gip_gather_ghost))")
    # println("[DBG mass R$(rank)] pgip_owner=$(collect(gip_gather_owner))")
    # println("[DBG mass R$(rank)] gip_local=$(collect(gip_local)) (GIPs this rank must serve)")
    for (idx2, (gip, m_value)) in enumerate(zip(gip_local, M_local))
        lip = gip2ip[gip]
        if lip == 0
            # println("[DBG mass R$(rank)] BAD gip at idx=$(idx2): gip=$(gip) → gip2ip=$(lip) (not on this rank!)")
            continue   # skip to avoid BoundsError; mass will be incomplete
        end
        M[lip] += m_value
    end
end

function DSS_nc_scatter_mass!(M, SD::NSD_3D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                              non_conforming_facets, non_conforming_facets_children_ghost, ip2gip, gip2ip, gip_scatter_ghost, gip_scatter_owner, N, interp, ip_dup_next)
    ngl           = N+1
    ngl2          = ngl * ngl
    L_1           = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)
    L_2           = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)
    Ms            = KernelAbstractions.zeros(CPU(),  TFloat, ngl2)
    M_scatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl2)
    Imn           = KernelAbstractions.zeros(CPU(),  TInt, ngl2)

    # half 1 top, half 2 bottom
    for ncf in non_conforming_facets
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl
            m = ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  l, ngl, n]
            IPp = conn[cell_ip_parent, l, 1,   n]
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl
            m = 1
            n = 1:ngl
            IPc = conn[cell_ip_child,  l, 1,   n]
            IPp = conn[cell_ip_parent, l, ngl, n]
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl
            m = 1:ngl
            n = ngl
            IPc = conn[cell_ip_child,  l, m, ngl]
            IPp = conn[cell_ip_parent, l, m, 1  ]
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl
            m = 1:ngl
            n = 1
            IPc = conn[cell_ip_child,  l, m, 1  ]
            IPp = conn[cell_ip_parent, l, m, ngl]
        elseif (local_parent_facet_id == 5) # right
            l = 1
            m = 1:ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  1,   m, n]
            IPp = conn[cell_ip_parent, ngl, m, n]
        elseif (local_parent_facet_id == 6) # left
            l = ngl
            m = 1:ngl
            n = 1:ngl
            IPc = conn[cell_ip_child,  ngl, m, n]
            IPp = conn[cell_ip_parent, 1,   m, n]
        end
        cnt = 1
        for k in n
            for j in m
                for i in l
                    Imn[cnt] = i + (j -1) * ngl + (k - 1) * ngl2
                    cnt      += 1
                end
            end
        end
        L_1 .= @view(interp[:,:,half_1])
        L_2 .= @view(interp[:,:,half_2])

        Ms            .= TFloat(0.0)
        M_scatter_tmp .= TFloat(0.0)
        for j2 = 1:ngl
            for j1 = 1:ngl
                j = j1 + (j2 - 1) * ngl
                ipp = IPp[j]
                Ms[j] = M[ipp]
                for i2 = 1:ngl
                    for i1 = 1:ngl
                        i = i1 + (i2 - 1) * ngl
                        M_scatter_tmp[i] += L_1[i1,j1] * L_2[i2,j2] * Ms[j]
                    end
                end
            end
        end
        for i = 1:ngl2
            ipc = IPc[i]
            _nc_assign_ip!(M, ipc, M_scatter_tmp[i], ip_dup_next)
        end
    end



    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    num_p_ghost = size(non_conforming_facets_children_ghost, 1)
    # if num_p_ghost == 0
    #     return
    # end
    M_scatter_ghost = KernelAbstractions.zeros(CPU(),  TFloat, num_p_ghost * (ngl2))
    # @info rank , num_p_ghost * (ngl), size(gip_scatter_owner,1)

    for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf

        if (local_parent_facet_id == 1) # front
            l = 1:ngl
            m = ngl
            n = 1:ngl
            IPp = conn[cell_ip_parent, l, 1,   n]
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl
            m = 1
            n = 1:ngl
            IPp = conn[cell_ip_parent, l, ngl, n]
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl
            m = 1:ngl
            n = ngl
            IPp = conn[cell_ip_parent, l, m, 1  ]
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl
            m = 1:ngl
            n = 1
            IPp = conn[cell_ip_parent, l, m, ngl]
        elseif (local_parent_facet_id == 5) # right
            l = 1
            m = 1:ngl
            n = 1:ngl
            IPp = conn[cell_ip_parent, ngl, m, n]
        elseif (local_parent_facet_id == 6) # left
            l = ngl
            m = 1:ngl
            n = 1:ngl
            IPp = conn[cell_ip_parent, 1,   m, n]
        end
        cnt = 1
        for k in n
            for j in m
                for i in l
                    Imn[cnt] = i + (j -1) * ngl + (k - 1) * ngl2
                    cnt     += 1
                end
            end
        end
        L_1 .= @view(interp[:,:,half_1])
        L_2 .= @view(interp[:,:,half_2])

        Ms            .= TFloat(0.0)
        M_scatter_tmp .= TFloat(0.0)

        for j2 = 1:ngl
            for j1 = 1:ngl
                j     = j1 + (j2 - 1) * ngl
                ipp   = IPp[j]
                Ms[j] = M[ipp]
                for i2 = 1:ngl
                    for i1 = 1:ngl
                        i = i1 + (i2 - 1) * ngl
                        M_scatter_tmp[i] += L_1[i1,j1] * L_2[i2,j2] * Ms[j]
                    end
                end
            end
        end
        for i = 1:ngl2
            ipc                  = (idx -1) * ngl2 + i
            M_scatter_ghost[ipc] = M_scatter_tmp[i]
        end
    end
    M_local = send_and_receive(M_scatter_ghost, gip_scatter_owner, comm)[1]
    gip_local = send_and_receive(gip_scatter_ghost, gip_scatter_owner, comm)[1]
    for (gip, m_value) in zip(gip_local, M_local)
        _nc_assign_gip!(M, gip, m_value, gip2ip, ip_dup_next)
    end

end

function DSS_nc_gather_rhs!(M, SD::NSD_3D, QT::Inexact, Mel::AbstractArray,
                            non_conforming_facets,
                            non_conforming_facets_parents_ghost, cache_ghost_p,
                            Mg, M_gatter_tmp, M_gather_ghost,
                            IPc_list, IPp_list, IPc_list_pg,
                            ip2gip, gip2ip, gip_gather_ghost, gip_local, N, neqs, interp)
    
    ngl          = N+1
    ngl2         = ngl * ngl
    

    # half 1 top, half 2 bottom
    for (idx, ncf) in enumerate(non_conforming_facets)

        # cell_ip_child         = cip[idx]
        # cell_ip_parent        = pip[idx] 
        # local_parent_facet_id = lfid[idx] 
        # half_1                = half1[idx]
        # half_2                = half2[idx]
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl; m = ngl; n = 1:ngl
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl; m = 1; n = 1:ngl
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl; m = 1:ngl; n = ngl
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl; m = 1:ngl; n = 1
        elseif (local_parent_facet_id == 5) # right
            l = 1; m = 1:ngl; n = 1:ngl
        elseif (local_parent_facet_id == 6) # left
            l = ngl; m = 1:ngl; n = 1:ngl
        end

        IPc  = @view(IPc_list[:,idx])
        IPp  = @view(IPp_list[:,idx])

        Lt_1 = @view(interp[:,:,half_1])'
        Lt_2 = @view(interp[:,:,half_2])'

        for ieq = 1:neqs
            fill!(Mg, zero(TFloat))
            fill!(M_gatter_tmp, zero(TFloat))
            cnt = 1
            for k in n
                for j in m
                    for i in l
                        Mg[cnt] = Mel[cell_ip_child,i,j,k,ieq]
                        cnt    += 1
                    end
                end
            end
            
            for i2 = 1:ngl
                for i1 = 1:ngl
                    i   = i1 + (i2 - 1) * ngl
                    ipc = IPc[i]
                    ipp = IPp[i]
                    if ip2gip[ipc] == ip2gip[ipp]
                        continue
                    # M_gatter_tmp[i] -= Mg[i]
                    end
                    for j2 = 1:ngl
                        for j1 = 1:ngl
                            j                = j1 + (j2 - 1) * ngl
                            M_gatter_tmp[j] += Lt_1[j1,i1] * Lt_2[j2,i2] * Mg[i]
                        end
                    end
                end
            end
            for j2 = 1:ngl
                for j1 = 1:ngl
                    j           = j1 + (j2 - 1) * ngl
                    ipp         = IPp[j]
                    M[ipp,ieq] += M_gatter_tmp[j]
                end
            end
        end
    end


    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    # M_gather_ghost = cache_ghost_p.data2send
    fill!(M_gather_ghost, zero(TFloat))

    
    for (idx, ncf) in enumerate(non_conforming_facets_parents_ghost)
        cell_ip_child, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl; m = ngl; n = 1:ngl
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl; m = 1; n = 1:ngl
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl; m = 1:ngl; n = ngl
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl; m = 1:ngl; n = 1
        elseif (local_parent_facet_id == 5) # right
            l = 1; m = 1:ngl; n = 1:ngl
        elseif (local_parent_facet_id == 6) # left
            l = ngl; m = 1:ngl; n = 1:ngl
        end
        IPc  = @view(IPc_list_pg[:,idx])
        Lt_1 = @view(interp[:,:,half_1])'
        Lt_2 = @view(interp[:,:,half_2])'
        for ieq = 1:neqs
            fill!(Mg, zero(TFloat))
            fill!(M_gatter_tmp, zero(TFloat))
            cnt = 1
            for k in n
                for j in m
                    for i in l
                        Mg[cnt] = Mel[cell_ip_child,i,j,k,ieq]
                        cnt    += 1
                    end
                end
            end
            
            for i2 = 1:ngl
                for i1 = 1:ngl
                    i   = i1 + (i2 - 1) * ngl
                    ipc = ip2gip[IPc[i]]
                    ipp = gip_gather_ghost[(idx-1) * ngl2 + i]
                    if ipc == ipp
                        continue
                    # M_gatter_tmp[i] -= Mg[i]
                    end
                    for j2 = 1:ngl
                        for j1 = 1:ngl
                            j                = j1 + (j2 - 1) * ngl
                            M_gatter_tmp[j] += Lt_1[j1,i1] * Lt_2[j2,i2] * Mg[i]
                        end
                    end
                end
            end
            for j2 = 1:ngl
                for j1 = 1:ngl
                    j                        = j1 + (j2 - 1) * ngl
                    ipp                      = (idx-1) * ngl2 + j
                    M_gather_ghost[ipp,ieq] += M_gatter_tmp[j]
                end
            end
        end
    end


    for ieq in 1:neqs
        send_and_receive!(cache_ghost_p, @view(M_gather_ghost[:,ieq]))
        for (gip, m_value) in zip(gip_local, cache_ghost_p.combined_recv_data)
            M[gip2ip[gip], ieq] += m_value
        end
    end
end

function DSS_nc_scatter_rhs!(M, SD::NSD_3D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                             non_conforming_facets, cip, pip, lfid, half1, half2,
                             non_conforming_facets_children_ghost, pip_cg, lfid_cg, half1_cg, half2_cg, 
                             Ms, M_scatter_tmp, L_1, L_2, M_scatter_local, M_scatter_ghost, IPc_list, IPp_list, IPp_list_cg,
                             ip2gip, gip2ip, gip_scatter_ghost, gip_scatter_owner, gip_local, N, interp)
    ngl           = N+1
    ngl2          = ngl * ngl
    
    # half 1 top, half 2 bottom
    for (idx, ncf) in enumerate(non_conforming_facets)

        cell_ip_child         = cip[idx]
        cell_ip_parent        = pip[idx] 
        local_parent_facet_id = lfid[idx] 
        half_1                = half1[idx]
        half_2                = half2[idx]
        # cell_ip_child, cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl; m = ngl; n = 1:ngl
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl; m = 1; n = 1:ngl
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl; m = 1:ngl; n = ngl
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl; m = 1:ngl; n = 1
        elseif (local_parent_facet_id == 5) # right
            l = 1; m = 1:ngl; n = 1:ngl
        elseif (local_parent_facet_id == 6) # left
            l = ngl; m = 1:ngl; n = 1:ngl
        end

        IPc = @view(IPc_list[:,idx])
        IPp = @view(IPp_list[:,idx])

        L_1 .= @view(interp[:,:,half_1])
        L_2 .= @view(interp[:,:,half_2])

        fill!(Ms, zero(TFloat))
        fill!(M_scatter_tmp, zero(TFloat))
        for j2 = 1:ngl
            for j1 = 1:ngl
                j = j1 + (j2 - 1) * ngl
                ipp = IPp[j]
                Ms[j] = M[ipp]
                for i2 = 1:ngl
                    for i1 = 1:ngl
                        i = i1 + (i2 - 1) * ngl
                        M_scatter_tmp[i] += L_1[i1,j1] * L_2[i2,j2] * Ms[j]
                    end
                end
            end
        end
        for i = 1:ngl2
            ipc = IPc[i]
            M[ipc] = M_scatter_tmp[i]
        end
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        cell_ip_parent        = pip_cg[idx] 
        local_parent_facet_id = lfid_cg[idx] 
        half_1                = half1_cg[idx]
        half_2                = half2_cg[idx]
        # cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl; m = ngl; n = 1:ngl
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl; m = 1; n = 1:ngl
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl; m = 1:ngl; n = ngl
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl; m = 1:ngl; n = 1
        elseif (local_parent_facet_id == 5) # right
            l = 1; m = 1:ngl; n = 1:ngl
        elseif (local_parent_facet_id == 6) # left
            l = ngl; m = 1:ngl; n = 1:ngl
        end
        
        IPp  = @view(IPp_list_cg[:,idx])
        L_1 .= @view(interp[:,:,half_1])
        L_2 .= @view(interp[:,:,half_2])

        fill!(Ms, TFloat(0.0))
        fill!(M_scatter_tmp, TFloat(0.0))

        for j2 = 1:ngl
            for j1 = 1:ngl
                j     = j1 + (j2 - 1) * ngl
                ipp   = IPp[j]
                Ms[j] = M[ipp]
                for i2 = 1:ngl
                    for i1 = 1:ngl
                        i                 = i1 + (i2 - 1) * ngl
                        M_scatter_tmp[i] += L_1[i1,j1] * L_2[i2,j2] * Ms[j]
                    end
                end
            end
        end
        for i = 1:ngl2
            ipc                  = (idx - 1) * ngl2 + i
            M_scatter_ghost[ipc] = M_scatter_tmp[i]
        end
    end
    # @info rank, length(M_scatter_ghost)
    send_and_receive!(M_scatter_local, M_scatter_ghost, gip_scatter_owner, comm)[1]
    # gip_local1 = send_and_receive(gip_scatter_ghost, gip_scatter_owner, comm)[1]
    for (gip, m_value) in zip(gip_local, M_scatter_local)
        M[gip2ip[gip]] = m_value
    end
end

function DSS_nc_scatter_rhs!(M, SD::NSD_3D, QT::Inexact,
                             non_conforming_facets,
                             non_conforming_facets_children_ghost, cache_ghost_c,
                             Ms, M_scatter_tmp, M_scatter_ghost,
                             IPc_list, IPp_list, IPp_list_cg,
                             gip2ip, gip_local, N, interp, ip_dup_next)
    ngl           = N+1
    ngl2          = ngl * ngl
    
    # half 1 top, half 2 bottom
    for (idx, ncf) in enumerate(non_conforming_facets)

        # cell_ip_child         = cip[idx]
        # cell_ip_parent        = pip[idx] 
        # local_parent_facet_id = lfid[idx] 
        # half_1                = half1[idx]
        # half_2                = half2[idx]
        cell_ip_child, cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl; m = ngl; n = 1:ngl
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl; m = 1; n = 1:ngl
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl; m = 1:ngl; n = ngl
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl; m = 1:ngl; n = 1
        elseif (local_parent_facet_id == 5) # right
            l = 1; m = 1:ngl; n = 1:ngl
        elseif (local_parent_facet_id == 6) # left
            l = ngl; m = 1:ngl; n = 1:ngl
        end

        IPc = @view(IPc_list[:,idx])
        IPp = @view(IPp_list[:,idx])

        L_1 = @view(interp[:,:,half_1])
        L_2 = @view(interp[:,:,half_2])

        fill!(Ms, zero(TFloat))
        fill!(M_scatter_tmp, zero(TFloat))
        for j2 = 1:ngl
            for j1 = 1:ngl
                j = j1 + (j2 - 1) * ngl
                ipp = IPp[j]
                Ms[j] = M[ipp]
                for i2 = 1:ngl
                    for i1 = 1:ngl
                        i = i1 + (i2 - 1) * ngl
                        M_scatter_tmp[i] += L_1[i1,j1] * L_2[i2,j2] * Ms[j]
                    end
                end
            end
        end
        for i = 1:ngl2
            ipc = IPc[i]
            _nc_assign_ip!(M, ipc, M_scatter_tmp[i], ip_dup_next)
        end
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    # M_scatter_ghost = cache_ghost_c.data2send

    for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
        if (local_parent_facet_id == 1) # front
            l = 1:ngl; m = ngl; n = 1:ngl
        elseif (local_parent_facet_id == 2) # back
            l = 1:ngl; m = 1; n = 1:ngl
        elseif (local_parent_facet_id == 3) # bottom
            l = 1:ngl; m = 1:ngl; n = ngl
        elseif (local_parent_facet_id == 4) # top
            l = 1:ngl; m = 1:ngl; n = 1
        elseif (local_parent_facet_id == 5) # right
            l = 1; m = 1:ngl; n = 1:ngl
        elseif (local_parent_facet_id == 6) # left
            l = ngl; m = 1:ngl; n = 1:ngl
        end
        
        IPp = @view(IPp_list_cg[:,idx])
        L_1 = @view(interp[:,:,half_1])
        L_2 = @view(interp[:,:,half_2])

        fill!(Ms, TFloat(0.0))
        fill!(M_scatter_tmp, TFloat(0.0))

        for j2 = 1:ngl
            for j1 = 1:ngl
                j     = j1 + (j2 - 1) * ngl
                ipp   = IPp[j]
                Ms[j] = M[ipp]
                for i2 = 1:ngl
                    for i1 = 1:ngl
                        i                 = i1 + (i2 - 1) * ngl
                        M_scatter_tmp[i] += L_1[i1,j1] * L_2[i2,j2] * Ms[j]
                    end
                end
            end
        end
        for i = 1:ngl2
            ipc                  = (idx - 1) * ngl2 + i
            M_scatter_ghost[ipc] = M_scatter_tmp[i]
        end
    end
    # @info rank, length(M_scatter_ghost)
    send_and_receive!(cache_ghost_c, M_scatter_ghost)
    # gip_local1 = send_and_receive(gip_scatter_ghost, gip_scatter_owner, comm)[1]
    for (gip, m_value) in zip(gip_local, cache_ghost_c.combined_recv_data)
        _nc_assign_gip!(M, gip, m_value, gip2ip, ip_dup_next)
    end
end

function conformity4ncf_q!(q, q_el_tmp, q_tmp, vaux, g_dss_cache,
                           SD::NSD_1D, QT::Inexact, conn::AbstractArray, mesh, Minv, Je, ω, AD, params; ladapt = true, neqs = 4) 
    nothing 
end

function conformity4ncf_q!(q, q_el_tmp, q_tmp, vaux, g_dss_cache,
                           SD::NSD_2D, QT::Inexact, conn::AbstractArray, mesh, Minv, Je, ω, AD,
                           q_el, q_el_pro,
                           cache_ghost_p, q_ghost_p,
                           cache_ghost_c, q_ghost_c,
                           interp; ladapt = true, neqs = 4)
    nelem = mesh.nelem
    npoin = mesh.npoin
    ngl = mesh.ngl
    T = eltype(q)
    fill!(q_el_tmp, zero(T))
    fill!(q_tmp, zero(T))
    for ieq = 1:neqs
        for iel = 1:nelem
            for i = 1:ngl
                for j = 1:ngl
                    ip = conn[iel,i,j]
                    ωJac = ω[i]*ω[j]*Je[iel,i,j]
                    q_el_tmp[iel,i,j,ieq] = ωJac*q[ip,ieq]
                    q_tmp[ip,ieq] += ωJac*q[ip,ieq]
                end
            end
        end
    end
    if ladapt == true
        DSS_nc_gather_rhs!(q_tmp, SD, QT, q_el_tmp,
                           mesh.non_conforming_facets,
                           mesh.non_conforming_facets_parents_ghost, cache_ghost_p,
                           q_el, q_el_pro, q_ghost_p,
                           mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                           mesh.ip2gip, mesh.gip2ip, mesh.pgip_ghost, mesh.pgip_local, ngl-1, neqs, interp)
    end
    DSS_global_RHS!(@view(q_tmp[:,:]), g_dss_cache, neqs)
    for ieq=1:neqs
        divide_by_mass_matrix!(@view(q_tmp[:,ieq]), vaux, Minv, neqs, npoin, AD)
        if ladapt == true
            DSS_nc_scatter_rhs!(@view(q_tmp[:,ieq]), SD, QT,
                                mesh.non_conforming_facets,
                                mesh.non_conforming_facets_children_ghost, cache_ghost_c,
                                q_el, q_el_pro, q_ghost_c,
                                mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                                mesh.gip2ip, mesh.cgip_local, ngl-1, interp, mesh.ip_dup_next)
        end
    end
    if ladapt == true
        _nc_sync_ncf!(q_tmp, mesh)
    end
    for ieq = 1:neqs
        q[:,ieq] .= @view(q_tmp[:,ieq])
    end

end


function conformity4ncf_q!(q, q_el_tmp, q_tmp, vaux, g_dss_cache,
                           SD::NSD_2D, QT::Inexact, conn::AbstractArray, mesh, Minv, Je, ω, AD::DiscGal,
                           q_el, q_el_pro,
                           cache_ghost_p, q_ghost_p,
                           cache_ghost_c, q_ghost_c,
                           interp; ladapt = true, neqs = 4)
    # DG: no projection onto the conforming space — inter-element coupling is the
    # numerical flux. Strictly more specific than the untyped-AD method above
    # (AD is a value argument there, not a dispatch parameter), so fully additive.
    nothing
end


function conformity4ncf_q!(q, q_el_tmp, q_tmp, vaux, g_dss_cache,
                           SD::NSD_3D, QT::Inexact, conn::AbstractArray, mesh, Minv, Je, ω, AD,
                           q_el, q_el_pro,
                           cache_ghost_p, q_ghost_p,
                           cache_ghost_c, q_ghost_c,
                           interp; ladapt=true, neqs=5)
    nelem = mesh.nelem
    npoin = mesh.npoin
    ngl = mesh.ngl
    T = eltype(q)
    fill!(q_el_tmp, zero(T))
    fill!(q_tmp, zero(T))
    for ieq = 1:neqs
        for iel = 1:nelem
            for i = 1:ngl
                for j = 1:ngl
                    ωi = ω[i]
                    ωj = ω[j]
                    ωij = ωi * ωj
                    for k = 1:ngl
                        ip = conn[iel,i,j,k]
                        Je_ijk = Je[iel,i,j,k]
                        ωJac = ωij*ω[k]*Je_ijk
                        q_el_tmp[iel,i,j,k,ieq] = ωJac*q[ip,ieq]
                        q_tmp[ip,ieq] += ωJac*q[ip,ieq]
                    end
                end
            end
        end
    end
    if (ladapt == true)
        DSS_nc_gather_rhs!(q_tmp, SD, QT, q_el_tmp,
                           mesh.non_conforming_facets,
                           mesh.non_conforming_facets_parents_ghost, cache_ghost_p,
                           q_el, q_el_pro, q_ghost_p,
                           mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                           mesh.ip2gip, mesh.gip2ip, mesh.pgip_ghost, mesh.pgip_local, ngl-1, neqs, interp)
    end
    DSS_global_RHS!(@view(q_tmp[:,:]), g_dss_cache, neqs)
    for ieq = 1:neqs
        divide_by_mass_matrix!(@view(q_tmp[:,ieq]), vaux, Minv, neqs, npoin, AD)
        if (ladapt == true)
            DSS_nc_scatter_rhs!(@view(q_tmp[:,ieq]), SD, QT,
                                mesh.non_conforming_facets,
                                mesh.non_conforming_facets_children_ghost, cache_ghost_c,
                                q_el, q_el_pro, q_ghost_c,
                                mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                                mesh.gip2ip, mesh.cgip_local, ngl-1, interp, mesh.ip_dup_next)
        end
    end
    if (ladapt == true)
        _nc_sync_ncf!(q_tmp, mesh)
    end
    for ieq = 1:neqs
        q[:,ieq] .= @view(q_tmp[:,ieq])
    end
end


function reconcile_periodic_flags(a, b)
    # Refine takes priority; coarsen only if both agree.
    # Used for periodic pairs: one refining forces the other to also refine.
    if a == refine_flag || b == refine_flag
        return refine_flag
    elseif a == nothing_flag || b == nothing_flag
        return nothing_flag
    else
        return coarsen_flag
    end
end

function reconcile_sibling_coarsen(a, b)
    # Used for sibling groups (children of the same parent).
    # Coarsen only if ALL siblings agree; refine_flag is never propagated to
    # siblings that did not request it — only the requesting element refines.
    if a == coarsen_flag && b == nothing_flag
        return nothing_flag   # a wants to coarsen but a sibling disagrees → block it
    end
    if a == nothing_flag && b == coarsen_flag
        return nothing_flag   # a wants to coarsen but a sibling disagrees → block it
    end
    return a                  # otherwise keep a unchanged
end

function adapt4periodicity!(adapt_flags, mesh, SD::NSD_2D, max_level)

end


function adapt4periodicity!(adapt_flags, mesh, SD::NSD_3D, max_level)

    mpi_cache = setup_assembler(SD, adapt_flags, mesh.el2gel, mesh.gel2owner)
    assemble_mpi!(adapt_flags, mpi_cache; operator = reconcile_periodic_flags)

end

function do_adapt!(adapt_flags, inputs, mesh, uaux, qp,
                   Tabs, qn, qc, qi, qr,
                   qs, qg, Pr, Ps, Pg,
                   S_micro, qsatt)
    
    user_get_adapt_flags!(adapt_flags, inputs, mesh.ad_lvl,
                          uaux, qp.qe,
                          Tabs, qn, qc, qi, qr,
                          qs, qg, Pr, Ps, Pg,
                          S_micro, qsatt,
                          mesh.connijk, mesh.nelem, mesh.ngl,
                          mesh.coords,
                          inputs[:amr_max_level] )
    # adapt4periodicity!(adapt_flags, mesh, mesh.SD, inputs[:amr_max_level])
end

function do_preadapt!(adapt_flags, inputs, mesh)
    user_get_preadapt_flags!(adapt_flags, inputs, mesh, mesh.ad_lvl, mesh.connijk, mesh.nelem, mesh.ngl, inputs[:preadapt_max_level])
end

function amr_strategy!(args...)
    inputs = args[1]
    params = args[2]
    u = args[3]
    t = args[4]
    partitioned_model = args[5]
    u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)
    ref_coarse_flags = KernelAbstractions.zeros(CPU(), TInt, Int64(params.mesh.nelem))
    do_adapt!(ref_coarse_flags, inputs, params.mesh, params.uaux, params.qp,
              params.mp.Tabs, params.mp.qn, params.mp.qc, params.mp.qi, params.mp.qr,
              params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
              params.mp.S_micro, params.mp.qsatt)
    # @info ref_coarse_flags
    # re - sem, init, and params_setup

    # vtk_directory = "./output_mesh_old/"
    # Ω_old = Triangulation(partitioned_model)
    # flags_dist = map(params.mesh.parts) do _
    #     collect(Float64, ref_coarse_flags)
    # end
    # writevtk(Ω_old, vtk_directory; celldata = ["adapt_flags" => flags_dist])
    
    inputs[:lrestart] = false
    inputs[:lrestart_amr] = false
    sem, partitioned_model_new, uaux_new = sem_setup(inputs, params.nparts, params.distribute, ref_coarse_flags, partitioned_model, params.mesh, params.interp, params.project, params.uaux)

    
    qp = initialize(sem.mesh.SD, 0, sem.mesh, inputs, OUTPUT_DIR, TFloat)

    amr_freq = inputs[:amr_freq]
    Δt_amr   = amr_freq * inputs[:Δt]
    tspan    = [t, min(t + Δt_amr, inputs[:tend])]
    nparams, nu =  params_setup(sem,
                              qp,
                              inputs,
                              OUTPUT_DIR,
                              TFloat,
                              tspan)
    
    uaux2u!(nu, uaux_new, nparams.neqs, nparams.mesh.npoin)
    prob = ODEProblem{true, FullSpecialize}(rhs!,
                    nu,
                    nparams.tspan,
                    nparams);
    
    return prob, partitioned_model_new
end
