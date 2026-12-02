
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
    # mesh fields are untyped: the transfer runs behind a function barrier so the
    # connectivity, ngl and every index below are concrete (it was dynamically
    # dispatched per point and field, ~2 s per AMR transfer on 2200 elements)
    _p8est_transfer_q_3d!(q_dst, q_src, lvl_src, lvl_dst, mesh_dst.connijk, mesh_src.connijk,
                          Int(mesh_dst.ngl), n2o_ele_map, interp, project)
    return nothing
end

function _p8est_transfer_q_3d!(q_dst, q_src, lvl_src, lvl_dst, conn_dst, conn_src, nx::Int,
                               n2o_ele_map, interp, project)

    # Dimensions of the source and destination grids (global variables nglx, ngly, nglz are assumed defined)
    ny = nx
    nz = nx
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
                        ip_dst = conn_dst[k_dst,i,j,k]
                        ip_src = conn_src[k_src,i,j,k]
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
                            ip_dst = conn_dst[k_dst,i,j,k]
                            ip_src = conn_src[k_src,i,j,k]
                            q_dst[ip_dst, f] = 0.0
                        end
                    end

                    # Interpolation in x: (I ⊗ I ⊗ A) * v
                    for iz in 0:nz-1, iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = conn_src[k_src,ix+1,iy+1,iz+1]
                                qx[(iz * ny + iy) * nx + jx + 1, f] += interp_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Interpolation in y: (I ⊗ A ⊗ I) * v
                    for iy in 0:ny-1, jy in 0:ny-1
                        for iz in 0:nx-1, ix in 0:nx-1
                            for f in 1:nf
                                # ip_dst = conn_dst[k_dst,ix+1,jy+1]
                                qxy[(iz * ny + jy) * nx + ix + 1, f] += interp_y[jy + 1, iy + 1, cy] * qx[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                    # # Interpolation in z: (A ⊗ I ⊗ I) * v
                    for iz in 0:nz-1, jz in 0:nz-1
                        for iy in 0:ny-1, ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = conn_dst[k_dst,ix+1,iy+1,jz+1]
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
                        ip_dst = conn_dst[k_dst,i,j,k]
                        ip_src = conn_src[k_src,i,j,k]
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
                            ip_dst = conn_dst[k_dst,i,j,k]
                            ip_src = conn_src[k_src,i,j,k]
                            q_dst[ip_dst, f] = 0.0
                        end
                    end

                    # Interpolation in x: (I ⊗ I ⊗ A) * v
                    for iz in 0:nz-1, iy in 0:ny-1, ix in 0:nx-1
                        for jx in 0:nx-1
                            for f in 1:nf
                                ip_src = conn_src[k_src,ix+1,iy+1,iz+1]
                                # @info k_src
                                qx[(iz * ny + iy) * nx + jx + 1, f] += interp_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Interpolation in y: (I ⊗ A ⊗ I) * v
                    for iz in 0:nz-1, iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                # ip_dst = conn_dst[k_dst,ix+1,jy+1,iz+1]
                                qxy[(iz * ny + jy) * nx + ix + 1, f] += interp_y[jy + 1, iy + 1, cy] * qx[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                    # # Interpolation in z: (A ⊗ I ⊗ I) * v
                    for iz in 0:nz-1, jz in 0:nz-1
                        for iy in 0:ny-1, ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = conn_dst[k_dst,ix+1,iy+1,jz+1]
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
                        ip_dst = conn_dst[k_dst,i,j,k]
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
                                ip_src = conn_src[k_src_i,ix+1,iy+1,iz+1]
                                qx[(iz * ny + iy) * nx + jx + 1, f] += project_x[jx + 1, ix + 1, cx] * q_src[ip_src, f]
                            end
                        end
                    end

                    # Projection in y: (I ⊗ A ⊗ I) * v
                    for iz in 0:nz-1, iy in 0:ny-1, jy in 0:ny-1
                        for ix in 0:nx-1
                            for f in 1:nf
                                # ip_dst = conn_dst[k_dst,ix+1,jy+1]
                                qxy[(iz * ny + jy) * nx + ix + 1, f] += project_y[jy + 1, iy + 1, cy] * qx[(iz * ny + iy) * nx + ix + 1, f]
                            end
                        end
                    end

                    #     # Projection in z: (A ⊗ I ⊗ I) * v
                    for iz in 0:nz-1, jz in 0:nz-1
                        for iy in 0:ny-1, ix in 0:nx-1
                            for f in 1:nf
                                ip_dst = conn_dst[k_dst,ix+1,iy+1,jz+1]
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




const get_d_to_face_to_parent_face = Gridap.Adaptivity.get_d_to_face_to_parent_face


function mod_mesh_adaptive!(partitioned_model_coarse, ref_coarse_flags, omesh, mesh::St_mesh, inputs, nparts, distribute)

    # determine backend
    backend = CPU()
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    
    #
    # Read GMSH grid from file
    #      
    parts  = distribute(LinearIndices((nparts,)))
    mesh.parts = distribute(LinearIndices((nparts,)))
    mesh.nparts = nparts
    ladpative = 1
    if ladpative == 0
        gmodel = GmshDiscreteModel(inputs[:gmsh_filename], renumber=true)
        partitioned_model = GmshDiscreteModel(parts, inputs[:gmsh_filename], renumber=true)
    elseif ladpative == 1
        # ref_coarse_flags=map(parts,partition(get_cell_gids(partitioned_model_coarse.dmodel))) do rank,indices
        #     flags=zeros(Cint,length(indices))
        #     flags.=nothing_flag
        #     if rank == 3
        #         flags .= refine_flag
        #     end
        #     flags
        # end
        partitioned_model,glue_adapt=Gridap.Adaptivity.adapt(partitioned_model_coarse,ref_coarse_flags);
    end



    cell_gids = local_views(partition(get_cell_gids(partitioned_model))).item_ref[]
    dmodel = local_views(partitioned_model.dmodel.models).item_ref[]
    model  = DiscreteModelPortion(dmodel, own_to_local(cell_gids))
    topology      = get_grid_topology(model)
    gtopology      = get_grid_topology(model)
    mesh.nsd      = num_cell_dims(model)
    
    POIN_flg = 0
    EDGE_flg = 1
    FACE_flg = 2
    ELEM_flg = 3
    
    if mesh.nsd == 3
        mesh.SD = NSD_3D()

        mesh.NNODES_EL  = 8
        mesh.NEDGES_EL  = 12
        mesh.NFACES_EL  = 6
        mesh.EDGE_NODES = 2
        mesh.FACE_NODES = 4
    elseif mesh.nsd == 2

        mesh.SD = NSD_2D()
        ELEM_flg = FACE_flg
        
        mesh.NNODES_EL  = 4
        mesh.NEDGES_EL  = 4
        mesh.NFACES_EL  = 1
        mesh.EDGE_NODES = 2
        mesh.FACE_NODES = 4
    elseif mesh.nsd == 1
        mesh.SD = NSD_1D()

        mesh.NNODES_EL  = 2
        mesh.NEDGES_EL  = 1
        mesh.NFACES_EL  = 0
        mesh.EDGE_NODES = 2
        mesh.FACE_NODES = 0
    else
        error( " WRONG NSD: This is not theoretical physics: we only handle 1, 2, or 3 dimensions!")
    end
    
    vtk_directory = "./refine/" 
    writevtk(partitioned_model, vtk_directory)
    

    p2pp = Geometry.get_face_to_parent_face(model,0)

    pgids = local_views(partition(get_face_gids(partitioned_model,POIN_flg))).item_ref[]
    edgids = local_views(partition(get_face_gids(partitioned_model,EDGE_flg))).item_ref[]
    fgids = local_views(partition(get_face_gids(partitioned_model,FACE_flg))).item_ref[]
    elgids = local_views(partition(get_face_gids(partitioned_model,ELEM_flg))).item_ref[]
    point2ppoint = local_to_global(pgids)[p2pp]
    edge2pedge = local_to_global(edgids)
    face2pface = local_to_global(fgids)
    elm2pelm = local_to_global(elgids)


    mesh.gnpoin_linear = num_faces(partitioned_model.dmodel,POIN_flg)    
    mesh.gnpoin        = mesh.gnpoin_linear         #This will be updated for the high order grid
    mesh.gnedges       = num_faces(partitioned_model,EDGE_flg)
    mesh.gnfaces       = num_faces(partitioned_model,FACE_flg)   
    mesh.gnelem        = num_faces(partitioned_model,ELEM_flg)


    mesh.npoin_linear = num_faces(model,POIN_flg)    
    mesh.npoin        = mesh.npoin_linear         #This will be updated for the high order grid
    mesh.nedges       = num_faces(model,EDGE_flg)
    mesh.nfaces       = num_faces(model,FACE_flg)   
    mesh.nelem        = num_faces(model,ELEM_flg)


    
    if (ladpative == 1)
        mesh.nelem_bdy    = length(get_boundary_cells(model,mesh.nsd))
        mesh.nfaces_bdy   = length(get_boundary_faces(model,mesh.nsd,FACE_flg))
        mesh.nedges_bdy   = length(get_boundary_faces(model,mesh.nsd,EDGE_flg))
    else 
        mesh.nelem_bdy    = count(get_isboundary_face(topology,mesh.nsd))
        mesh.nfaces_bdy   = count(get_isboundary_face(topology,mesh.nsd-1))
        mesh.nedges_bdy   = count(get_isboundary_face(topology,mesh.nsd-2))
    end
    mesh.nelem_int    = mesh.nelem - mesh.nelem_bdy
    mesh.nfaces_int   = mesh.nfaces - mesh.nfaces_bdy
    mesh.nedges_int   = mesh.nedges - mesh.nedges_bdy

    #get_isboundary_face(topology,mesh.nsd-1)
    println(" # GMSH LINEAR GRID PROPERTIES")
    println(" # N. Global points         : ", mesh.gnpoin_linear)
    println(" # N. Global elements       : ", mesh.gnelem)
    println(" # N. Global edges          : ", mesh.gnedges)
    println(" # N. Global faces          : ", mesh.gnfaces)    
    println(" # N. points         : ", mesh.npoin_linear)
    println(" # N. elements       : ", mesh.nelem)
    println(" # N. edges          : ", mesh.nedges)
    println(" # N. faces          : ", mesh.nfaces)    
    println(" # N. internal elem  : ", mesh.nelem_int)
    println(" # N. internal edges : ", mesh.nedges_int) 
    println(" # N. internal faces : ", mesh.nfaces_int)    
    println(" # N. boundary elem  : ", mesh.nelem_bdy)
    println(" # N. boundary edges : ", mesh.nedges_bdy)
    println(" # N. boundary faces : ", mesh.nfaces_bdy)
    println(" # GMSH LINEAR GRID PROPERTIES ...................... END")
    
    ngl                     = mesh.nop + 1
    tot_linear_poin         = mesh.npoin_linear
    
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    tot_faces_internal_nodes = mesh.nfaces*(ngl-2)*(ngl-2)
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)^(mesh.nsd)
    
    el_edges_internal_nodes = mesh.NEDGES_EL*(ngl-2)
    el_faces_internal_nodes = mesh.NFACES_EL*(ngl-2)*(ngl-2)
    el_vol_internal_nodes   = (ngl-2)^(mesh.nsd)
    
    #Update number of grid points from linear count to total high-order points
    mesh.npoin = tot_linear_poin + tot_edges_internal_nodes + tot_faces_internal_nodes + (mesh.nsd - 2)*tot_vol_internal_nodes
    
    if (mesh.nop > 1)
        println(" # GMSH HIGH-ORDER GRID PROPERTIES")
        println(" # N. edges internal points   : ", tot_edges_internal_nodes)
        println(" # N. faces internal points   : ", tot_faces_internal_nodes)
        println(" # N. volumes internal points : ", tot_vol_internal_nodes)
        println(" # N. total high order points : ", mesh.npoin)
        println(" # GMSH HIGH-ORDER GRID PROPERTIES ...................... END")
    end
    
    #
    # Resize as needed
    #
    # These three lines used to REBIND mesh.x/y/z to fresh arrays after npoin
    # changed. coords is one array, so the equivalent is one reallocation --
    # and it must stay three rows, which is what every consumer now indexes.
    mesh.coords = KernelAbstractions.zeros(backend, TFloat, 3, Int64(mesh.npoin))

    mesh.ip2gip = KernelAbstractions.zeros(backend, TInt, Int64(mesh.npoin))
    mesh.gip2owner = KernelAbstractions.ones(backend, TInt, Int64(mesh.npoin))*local_views(parts).item_ref[]
    
    
    mesh.conn_edge_el = KernelAbstractions.zeros(backend, TInt, 2, Int64(mesh.NEDGES_EL), Int64(mesh.nelem))    
    mesh.conn_face_el = KernelAbstractions.zeros(backend, TInt,  4, Int64(mesh.NFACES_EL), Int64(mesh.nelem))  
    mesh.bdy_edge_in_elem = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges_bdy))  
    mesh.poin_in_edge = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges), Int64(mesh.ngl))
    mesh.poin_in_bdy_edge = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges_bdy), Int64(mesh.ngl))
    
    mesh.poin_in_face     = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nfaces), Int64(mesh.ngl), Int64(mesh.ngl))
    mesh.edge_type        = Array{Union{Nothing, String}}(nothing, Int64(mesh.nedges))
    mesh.bdy_edge_type    = Array{Union{Nothing, String}}(nothing, Int64(mesh.nedges_bdy))
    mesh.bdy_edge_type_id = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges_bdy))  
    
    if mesh.nsd > 2
        mesh.poin_in_bdy_face = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nfaces_bdy), Int64(mesh.ngl), Int64(mesh.ngl))
        mesh.face_type = Array{Union{Nothing, String}}(nothing, Int64(mesh.nfaces))
        mesh.bdy_face_type = Array{Union{Nothing, String}}(nothing, Int64(mesh.nfaces_bdy))
        mesh.bdy_face_in_elem = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nfaces_bdy))
    end
    mesh.npoin_el         = mesh.NNODES_EL + el_edges_internal_nodes + el_faces_internal_nodes + (mesh.nsd - 2)*el_vol_internal_nodes
    mesh.conn = KernelAbstractions.zeros(backend,TInt, Int64(mesh.nelem), Int64(mesh.npoin_el))
    
    #
    # Connectivity matrices
    #
    mesh.cell_node_ids     = get_cell_node_ids(get_grid(model))
    mesh.conn_unique_faces = get_face_nodes(model, FACE_flg) #faces --> 4 nodes
    mesh.conn_unique_edges = get_face_nodes(model, EDGE_flg) #edges --> 2 nodes

    mesh.cell_edge_ids     = get_faces(topology, mesh.nsd, 1) #edge map from local to global numbering i.e. iedge_g = cell_edge_ids[1:NELEM][1:NEDGES_EL]
    mesh.cell_face_ids     = get_faces(topology, mesh.nsd, mesh.nsd-1) #face map from local to global numbering i.e. iface_g = cell_face_ids[1:NELEM][1:NFACE_EL]
    mesh.face_edge_ids     = get_faces(topology,mesh.nsd-1, 1)
    mesh.edge_g_color::Array{Int64, 1} = zeros(Int64, mesh.nedges)
    # @info rank,node_global

    #
    # element refinement level
    #
    mesh.ad_lvl = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem))

    glue = local_views(glue_adapt).item_ref[]
    r_c_flags = local_views(ref_coarse_flags).item_ref[]
    for i = 1:omesh.nelem
        elem_idx = glue.o2n_faces_map[i]
        for j in elem_idx
            mesh.ad_lvl[j] = omesh.ad_lvl[i]
            if r_c_flags[i] == 1
                mesh.ad_lvl[j] += 1
            elseif r_c_flags[i] == 2
                mesh.ad_lvl[j] -= 1
            end
        end
    end
    # @info rank, mesh.ad_lvl


    if (mesh.nsd == 1)
        nothing
    elseif (mesh.nsd == 2)
    
        mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.ngl), Int64(mesh.ngl),1)
    
        # PERF: cache cell_node_ids Table row (8 accesses per element).
        _cache_node_ids = array_cache(mesh.cell_node_ids)
        for iel = 1:mesh.nelem
            node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
            mesh.conn[iel, 1] = node_ids[1]
            mesh.conn[iel, 2] = node_ids[2]
            mesh.conn[iel, 3] = node_ids[4]
            mesh.conn[iel, 4] = node_ids[3]

            #
            # 3-----4
            # |     |
            # |     |
            # 1-----2
            #
            mesh.connijk[iel, 1,      1] = node_ids[2]
            mesh.connijk[iel, 1,    ngl] = node_ids[1]
            mesh.connijk[iel, ngl,  ngl] = node_ids[3]
            mesh.connijk[iel, ngl,    1] = node_ids[4]

            # @printf(" [1,1] [ngl, 1] [1, ngl] [ngl, ngl] %d %d %d %d\n", mesh.connijk[iel, 1, 1], mesh.connijk[iel, ngl, 1] , mesh.connijk[iel, 1,ngl], mesh.connijk[iel, ngl, ngl] )
        end
        #
        # Fill in elements dictionary needed by NodeOrdering.jl
        #
        elements = Dict(
            kk => mesh.conn[kk, 1:4]
            for kk = 1:mesh.nelem)
        element_types = Dict(
            kk => :Quad4
            for kk = 1:mesh.nelem)
        
        #
        # Rewrite coordinates in RCM order:
        #
        # filename = "./COORDS_LO_" + rank + ".dat" 
        open("./COORDS_LO_$rank.dat", "w") do f
            # PERF: hoist Gridap accessor once instead of per-node.
            node_coords = get_node_coordinates(get_grid(model))
            for ip = 1:mesh.npoin_linear

                mesh.coords[1,ip] = node_coords[ip][1]
                mesh.coords[2,ip] = node_coords[ip][2]

                mesh.ip2gip[ip] = point2ppoint[ip]
                # mesh.gip2owner[ip] = 1
                @printf(f, " %.6f %.6f 0.000000 %d %d\n", mesh.coords[1,ip],  mesh.coords[2,ip], ip, point2ppoint[ip])
            end
        end #f

    elseif (mesh.nsd == 3)
        
        mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.ngl), Int64(mesh.ngl), Int64(mesh.ngl))
        mesh.conn_edgesijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.NEDGES_EL))

        # PERF: cache cell_node_ids Table row (16 accesses per element).
        _cache_node_ids = array_cache(mesh.cell_node_ids)
        for iel = 1:mesh.nelem
            node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
            #CGNS numbering: OK ref: HEXA...
            mesh.conn[iel, 1] = node_ids[1]#9
            mesh.conn[iel, 2] = node_ids[5]#11
            mesh.conn[iel, 3] = node_ids[6]#6
            mesh.conn[iel, 4] = node_ids[2]#1
            mesh.conn[iel, 5] = node_ids[3]#10
            mesh.conn[iel, 6] = node_ids[7]#12
            mesh.conn[iel, 7] = node_ids[8]#5
            mesh.conn[iel, 8] = node_ids[4]#4

            #OK
            mesh.connijk[iel, 1, 1, 1]       = node_ids[2]
            mesh.connijk[iel, ngl, 1, 1]     = node_ids[1]
            mesh.connijk[iel, ngl, ngl, 1]   = node_ids[5]
            mesh.connijk[iel, 1, ngl, 1]     = node_ids[6]
            mesh.connijk[iel, 1, 1, ngl]     = node_ids[4]
            mesh.connijk[iel, ngl, 1, ngl]   = node_ids[3]
            mesh.connijk[iel, ngl, ngl, ngl] = node_ids[7]
            mesh.connijk[iel, 1, ngl, ngl]   = node_ids[8]

        end
        
        #
        # Fill in elements dictionary needed by NodeOrdering.jl
        #
        elements = Dict(
            kk => mesh.conn[kk, 1:8]
            for kk = 1:mesh.nelem)
        element_types = Dict(
            kk => :Hexa8
            for kk = 1:mesh.nelem)
        
        #
        #Use NodeNumbering.jl
        #
        #adjacency = create_adjacency_graph(elements, element_types)
        #degrees = node_degrees(adjacency)
        #neworder = RCM(adjacency, degrees, tot_linear_poin, tot_linear_poin)
        #finalorder = renumbering(neworder)
        #RCM_adjacency = create_RCM_adjacency(adjacency, finalorder)
        #newmatrix = adjacency_visualization(RCM_adjacency)
        #display(UnicodePlots.heatmap(newmatrix))
        
        
        #
        # Rewrite coordinates in RCM order:
        #
        open("./COORDS_LO_$rank.dat", "w") do f
            #open("./COORDS_LO.dat", "w") do f
            # PERF: hoist Gridap accessor once instead of per-node.
            node_coords = get_node_coordinates(get_grid(model))
            for ip = 1:mesh.npoin_linear
                mesh.coords[1,ip] = node_coords[ip][1]
                mesh.coords[2,ip] = node_coords[ip][2]
                mesh.coords[3,ip] = node_coords[ip][3]
                mesh.ip2gip[ip] = point2ppoint[ip]
                # mesh.gip2owner[ip] = 1
                @printf(f, " %.6f %.6f %.6f %d %d\n", mesh.coords[1,ip],  mesh.coords[2,ip], mesh.coords[3,ip], ip, point2ppoint[ip])
            end
        end #f
    end


    #
    # Add high-order points to edges, faces, and elements (volumes)
    #
    # initialize LGL struct and buyild Gauss-Lobatto-xxx points
    lgl = basis_structs_ξ_ω!(inputs[:interpolation_nodes], mesh.nop, backend)

    println(" # POPULATE GRID with SPECTRAL NODES ............................ ")
    #
    # Edges
    #
    populate_conn_edge_el!(mesh, mesh.SD)
    add_high_order_nodes_edges!(mesh, lgl, mesh.SD, backend, edge2pedge)

    #
    # Faces
    #
    populate_conn_face_el!(mesh, mesh.SD)
    add_high_order_nodes_faces!(mesh, lgl, mesh.SD, face2pface)

    #
    # Volume
    #
    # NOTICE: in 2D we consider only edges. faces are the elements.
    #         
    add_high_order_nodes_volumes!(mesh, lgl, mesh.SD, elm2pelm)

    mesh.gnpoin = MPI.Allreduce(maximum(mesh.ip2gip), MPI.MAX, comm)
    # @info mesh.gnpoin
    mesh.gip2owner = find_gip_owner(mesh.ip2gip)
    
    for ip = mesh.npoin_linear+1:mesh.npoin
        mesh.coords[1,ip] = mesh.x_ho[ip]
        mesh.coords[2,ip] = mesh.y_ho[ip]
        mesh.coords[3,ip] = 0.0
        if (mesh.nsd > 2)
            mesh.coords[3,ip] = mesh.z_ho[ip]
        end
    end
    
    mesh.xmax = maximum(@view(mesh.coords[1,:]))
    mesh.xmin = minimum(@view(mesh.coords[1,:]))
    mesh.ymax = maximum(@view(mesh.coords[2,:]))
    mesh.ymin = minimum(@view(mesh.coords[2,:]))
    if (mesh.nsd > 2)
        mesh.zmax = maximum(@view(mesh.coords[3,:]))
        mesh.zmin = minimum(@view(mesh.coords[3,:]))
    end

    for ip = 1: mesh.npoin
        if mesh.gip2owner[ip] != rank+1
            # @info mesh.coords[1,ip], mesh.coords[2,ip], mesh.gip2owner[ip], rank+1
        end
    end

    #----------------------------------------------------------------------
    # Extract boundary edges and faces nodes:
    #----------------------------------------------------------------------
    #
    # Bdy edges
    #
    if mesh.nsd == 2
        # isboundary_edge = compute_isboundary_face(topology, EDGE_flg)
        isboundary_edge = fill(false, mesh.nedges)  
        
        # @info isboundary_edge
        #
        # Get labels contained in the current GMSH grid:
        #
        n_semi_inf = 0
        labels = get_face_labeling(model)
        # @info rank, labels.tag_to_name
        for ilabel in labels.tag_to_name
            edges_to_tag  = get_face_tag_index(labels,ilabel,EDGE_flg)
            idx_edges_inflow = findall( x -> x == 1, edges_to_tag)
            #    
            # Tag the boundary edge with its type as defined in the user-provided GMSH file:
            #
            for idx in idx_edges_inflow
                mesh.edge_type[idx] = ilabel
                isboundary_edge[idx] = true
            end
            # @info mesh.edge_type
        end
        # @info rank, isboundary_edge
        iedge_bdy = 1
        for iedge = 1:mesh.nedges #total nedges
            if isboundary_edge[iedge] == true
                # if rank == 1
                #     @info mesh.coords[1,mesh.poin_in_edge[iedge, 1]], mesh.coords[2,mesh.poin_in_edge[iedge, 1]]
                # end
                for igl = 1:mesh.ngl
                    mesh.poin_in_bdy_edge[iedge_bdy, igl] = mesh.poin_in_edge[iedge, igl]
                    mesh.bdy_edge_type[iedge_bdy] = mesh.edge_type[iedge]
                end
                if (mesh.bdy_edge_type[iedge_bdy] == "Laguerre")
                    n_semi_inf += 1
                end
                iedge_bdy += 1
            end
        end
        for iel = 1:mesh.nelem
            for iedge_bdy = 1:mesh.nedges_bdy
                if issubset(mesh.poin_in_bdy_edge[iedge_bdy, :], mesh.connijk[iel, :, :])
                    mesh.bdy_edge_in_elem[iedge_bdy] = iel
                end
            end
        end
        # build mesh data structs for Laguerre semi-infinite elements
        if ("Laguerre" in mesh.bdy_edge_type)
            gr = basis_structs_ξ_ω!(LGR(), mesh.ngr-1,inputs[:laguerre_beta],backend) 
            factorx = inputs[:xfac_laguerre]#0.1
            factory = inputs[:yfac_laguerre]#0.025
            mesh.connijk_lag = KernelAbstractions.zeros(backend, TInt, Int64(n_semi_inf), Int64(mesh.ngl), Int64(mesh.ngr),1)
            bdy_normals = zeros(n_semi_inf, 2)
            bdy_tangents = zeros(n_semi_inf, 2)
            e_iter = 1
            iter = mesh.npoin + 1
            x_new = KernelAbstractions.zeros(backend, TFloat, mesh.npoin + n_semi_inf*(mesh.ngl-1)*(mesh.ngr-1)+mesh.ngr-1)
            y_new = KernelAbstractions.zeros(backend, TFloat, mesh.npoin + n_semi_inf*(mesh.ngl-1)*(mesh.ngr-1)+mesh.ngr-1)
            x_new[1:mesh.npoin] .= @view(mesh.coords[1,:])
            y_new[1:mesh.npoin] .= @view(mesh.coords[2,:])
            for iedge = 1:size(mesh.bdy_edge_type,1)
                if (mesh.bdy_edge_type[iedge] == "Laguerre") 
                    iel = mesh.bdy_edge_in_elem[iedge]
                    #find tangent and normal vectors to the boundary
                    ip = mesh.poin_in_bdy_edge[iedge,1]
                    ip1 = mesh.poin_in_bdy_edge[iedge,2]
                    #tangent vector 
                    x = mesh.coords[1,ip]
                    x1 = mesh.coords[1,ip1]
                    y = mesh.coords[2,ip]
                    y1 = mesh.coords[2,ip1]
                    tan = [x-x1, y-y1]
                    # deduce normal vector components
                    if (tan[2] > 1e-7)
                        x2 = 1.0
                        y2 = -x2*tan[1]/tan[2]
                    else
                        y2 = 1.0
                        x2 = -y2*tan[2]/tan[1]
                    end
                    nor = [x2,y2]
                    # generate unit versions of tangent and normal vectors
                    modu = sqrt(tan[1]^2+tan[2]^2)
                    tan = tan * (1/modu)
                    modu = sqrt(nor[1]^2+nor[2]^2)
                    nor = nor * (1/modu)
                    #make sure normal is outward facing
                    l = 1
                    m = 1
                    l1 = 1
                    m1 = 1
                    for ii=1:mesh.ngl
                        for jj=1:mesh.ngl
                            if (mesh.connijk[iel,ii,jj] == ip)
                                l=ii
                                m=jj
                            end
                            if (mesh.connijk[iel,ii,jj] == ip1)
                                l1 = ii
                                m1 = jj
                            end
                        end
                    end
                    if (l == l1)
                        ip2 = mesh.connijk[iel,3,m]
                    else
                        ip2 = mesh.connijk[iel,l,3]
                    end
                    v = [mesh.coords[1,ip2]-x, mesh.coords[2,ip2]-y]
                    if (dot(v,nor) > 0.0)
                        nor .= -nor
                    end
                    bdy_normals[e_iter,:] .= nor
                    bdy_tangents[e_iter,:] .= tan
                    for i=1:mesh.ngl
                        ip = mesh.poin_in_bdy_edge[iedge,i]
                        mesh.connijk_lag[e_iter,i,1] = ip
                        for j=2:mesh.ngr
			                if (inputs[:xscale]==1.0)
                                x_temp = mesh.coords[1,ip] + nor[1]*gr.ξ[j]*factorx
                            else
                                x_temp = mesh.coords[1,ip] + nor[1]*gr.ξ[j]*factorx/(inputs[:xscale] * 0.5)
			                end
                            if (inputs[:yscale] == 1.0)
			                    y_temp = mesh.coords[2,ip] + nor[2]*gr.ξ[j]*factory
			                else 
                                y_temp = mesh.coords[2,ip] + nor[2]*gr.ξ[j]*factory/(inputs[:yscale] * 0.5)
                            end
			                matched = 0
                            if (i == mesh.ngl || i == 1)
                                iter_end = 0
                                while (matched == 0 && iter_end == 0)
                                    for e_check = 1:n_semi_inf
                                        for i_check =1:mesh.ngl
                                            for j_check =1:mesh.ngr
                                                ip_check = mesh.connijk_lag[e_check,i_check,j_check]
                                                if (ip_check != 0.0 && e_check != e_iter)
                                                    if (AlmostEqual(x_temp,x_new[ip_check]) && AlmostEqual(y_temp,y_new[ip_check]))
                                                        mesh.connijk_lag[e_iter,i,j] = ip_check
                                                        matched = 1
                                                    end
                                                end
                                            end
                                        end 
                                    end
                                    iter_end = 1
                                end    
                            else
                                x_new[iter] = x_temp#mesh.coords[1,ip] + nor[1]*gr.ξ[j]*factorx
                                y_new[iter] = y_temp#mesh.coords[2,ip] + nor[2]*gr.ξ[j]*factory
                                mesh.connijk_lag[e_iter,i,j] = iter
                                iter += 1
                                matched = 1
                            end
                            if (matched == 0)
                                x_new[iter] = x_temp#mesh.coords[1,ip] + nor[1]*gr.ξ[j]*factorx
                                y_new[iter] = y_temp#mesh.coords[2,ip] + nor[2]*gr.ξ[j]*factory
                                mesh.connijk_lag[e_iter,i,j] = iter
                                iter += 1 
                            end
                            
                            #@info nor[1],nor[2],x_new[iter],y_new[iter], mesh.coords[1,ip],mesh.coords[2,ip]
                        end
                    end
                    e_iter += 1
                end
            end
            #@info mesh.npoin, iter - 1, mesh.ngr, n_semi_inf, e_iter - 1
            mesh.npoin_original = mesh.npoin
            mesh.npoin = iter -1
            # Rebind, not element-write: mesh.npoin has just changed, so the
            # array is reallocated at the new size and the (possibly longer)
            # x_new/y_new are copied into its first mesh.npoin columns. Row 3
            # stays zero, as the z array it replaces was here.
            mesh.coords = KernelAbstractions.zeros(backend, TFloat, 3, Int64(mesh.npoin))
            @views mesh.coords[1,1:mesh.npoin] .= x_new[1:mesh.npoin]
            @views mesh.coords[2,1:mesh.npoin] .= y_new[1:mesh.npoin]
            mesh.nelem_semi_inf = n_semi_inf
        end

    elseif mesh.nsd > 2
        # isboundary_face = compute_isboundary_face(topology, FACE_flg)
        isboundary_face = fill(false, mesh.nfaces)  
        #
        # Get labels contained in the current GMSH grid:
        #
        labels = get_face_labeling(model)
        for ilabel in labels.tag_to_name
            faces_to_tag  = get_face_tag_index(labels,ilabel,FACE_flg)
            idx_faces_inflow = findall( x -> x == 1, faces_to_tag)
            #    
            # Tag the boundary edge with its type as defined in the user-provided GMSH file:
            #
            for idx in idx_faces_inflow
                mesh.face_type[idx] = ilabel
                isboundary_face[idx] = true
            end
        end
        get_bdy_poin_in_face_on_edges!(mesh, @view(isboundary_face[:]), mesh.SD)
        iface_bdy = 1
        for iface in findall(x -> x == true, isboundary_face) #total nedges
            # if isboundary_face[iface] == true
            for igl = 1:mesh.ngl
                for jgl = 1:mesh.ngl
                    mesh.poin_in_bdy_face[iface_bdy, igl,jgl] = mesh.poin_in_face[iface, igl,jgl]
                    mesh.bdy_face_type[iface_bdy] = mesh.face_type[iface]
                    #@info "face point number", mesh.poin_in_face[iface,igl,jgl],iface,igl,jgl
                end
            end
            iface_bdy += 1
            # end
        end
        for iel = 1:mesh.nelem
            for iface_bdy = 1:mesh.nfaces_bdy
                if issubset(mesh.poin_in_bdy_face[iface_bdy, :,:], mesh.connijk[iel, :, :, :])
                    mesh.bdy_face_in_elem[iface_bdy] = iel
                end
            end
        end
        #=for iface =1:mesh.nfaces_bdy
            for i=1:mesh.ngl
                for j=1:mesh.ngl
                    ip = mesh.poin_in_bdy_face[iface,i,j]
                    @info "bdy points coords", mesh.coords[1,ip],mesh.coords[2,ip],mesh.coords[3,ip]
                end
            end
        end=#
    end

    #----------------------------------------------------------------------
    # END Extract boundary edges and faces nodes
    #----------------------------------------------------------------------
    #
    #
    # Free memory of obsolete arrays
    #
    mesh.x_ho = zeros(1)
    mesh.y_ho = zeros(1)
    mesh.z_ho = zeros(1)
    GC.gc()
    #

    write_vtk_grid_only(mesh.SD, mesh, "VTK_grid_refined", "./", parts, nparts)


    #show(stdout, "text/plain", mesh.conn')
    println(" # POPULATE GRID with SPECTRAL NODES ............................ DONE")
    # @info glue.n2o_cell_to_child_id
    # @info rank, glue.o2n_faces_map, glue.n2o_cell_to_child_id
    return partitioned_model, glue.n2o_faces_map[mesh.nsd+1]
end

function projection_solutions(q_src, ref_coarse_flags, partitioned_model, omesh, nmesh, inputs, nparts, distribute)


    # Read gmsh grid using the GridapGmsh reader
    # @info q_src[:,4]
    partitioned_model_refined, n2o_ele_map = mod_mesh_adaptive!(partitioned_model, ref_coarse_flags, omesh, nmesh, inputs, nparts, distribute)
    q_dst = KernelAbstractions.zeros(CPU(),  TFloat, (nmesh.npoin, size(q_src, 2)))
    p8est_transfer_q!(q_dst, q_src, omesh.ad_lvl, nmesh.ad_lvl, nmesh, omesh, n2o_ele_map, nmesh.SD)
    return q_dst, partitioned_model_refined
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
            if ipc == ipp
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
                              non_conforming_facets, non_conforming_facets_children_ghost, ip2gip, gip2ip, gip_scatter_ghost, gip_scatter_owner, N, interp)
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
                if ipc == ipp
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
        IPc  = @view(IPc_list[:,idx])
        IPp  = @view(IPp_list[:,idx])
        Lt  = @view(interp[:,:,half])'
        for ieq = 1:neqs
            fill!(Mg, zero(TFloat))
            fill!(M_gatter_tmp, zero(TFloat))

            
            Mg[:] .= Mel[cell_ip_child,m,n,ieq] #if inexact
            for i = 1:ngl
                ipc = IPc[i]
                ipp = IPp[i]
                if ipc == ipp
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

        IPc  = @view(IPc_list_pg[:,idx])
        Lt   = @view(interp[:,:,half])'
        
        for ieq = 1:neqs
            fill!(Mg, zero(TFloat))
            fill!(M_gatter_tmp, zero(TFloat))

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
                             gip2ip, gip_local, N, interp)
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
            M[ipc] = M_scatter_tmp[i]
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
        M[gip2ip[gip]] = m_value
    end
end



#
# Gather plan for the 3D hanging-facet gather, so that every element owning a hanging child node
# contributes there exactly once:
#
# skip / skip_pg: a child cell at a convex edge of the refined region owns two (or three, at a
#   corner) hanging facets sharing that edge; facet-by-facet gathering would add the cell's
#   contribution at the shared child nodes once per facet. skip[i,idx] / skip_pg[i,idx] mark every
#   (child cell, child node) already gathered by an earlier facet (local facets first, then
#   parent-ghost facets).
#
# unc / app: at a concave edge a fine cell touches the coarse cell only along the edge, so none of
#   its hanging facets reaches the child nodes on that edge, and that cell may sit on another rank
#   than every facet that does. Such "uncovered" contributions (unc: [cell, i, j, k, s]) are summed
#   per rank into a buffer over the local hanging child nodes s that receive one. The weights to the
#   parent nodes depend only on the node's position on the parent face, so the gather is linear in
#   these sums and each rank can send its own:
#   - if the rank has a facet reaching s, it adds its sum with that facet's weights, like a facet
#     contribution (app: [s, kind (1 local facet / 2 parent-ghost facet), facet idx, node idx on
#     facet, half_1, half_2]);
#   - otherwise ("orphan" node: only edge-only cells on this rank) it adds w * sum as extra rows
#     (orph_s, orph_w) to the parent-ghost send, addressed to the parent nodes' owners; the parent
#     gips, owners and weights come at setup from a rank covering s (via the owner of s).
#   So no exchange beyond the parent-ghost send. When no rank has orphan rows (lx false) the
#   parent-ghost send is the original one (cache_ghost_p); otherwise every rank uses cache_x over
#   [parent-ghost rows; orphan rows] with gip_local_x.
#   Assumes a hanging child node has one local ip per rank (no periodic duplicate of it).
#
# Built (collectively) by DSS_nc_gather_mass!, which has the connectivity, at every (re)mesh; the rhs
# gather reuses it. Cached on the identity of the mesh lists.
#
struct NCFGatherPlan
    skip::BitMatrix
    skip_pg::BitMatrix
    unc::Matrix{Int}
    app::Matrix{Int}
    nsub::Int
    orph_s::Vector{Int}
    orph_w::Vector{Float64}
    lx::Bool
    npg::Int                              # parent-ghost rows (length of the parent-ghost owner list)
    targets_x::Vector{Int}
    gip_local_x::Vector{Int}
    gip_x::Vector{Int}                    # the gids targets_x is addressed to (sender side; SchurNCMats)
    cache_x::Any                          # SendReceiveCache over targets_x, or nothing
                                          # (Any: mpi_communications.jl is included after this file)
    buf::Dict{Int, Matrix{Float64}}
    xbuf::Dict{Int, Matrix{Float64}}
    # orphan scatter (ncf_orphan_scatter!): the parents' owners send the parents' final values back
    # (osend_ip: their local points, ocache: to the orphan ranks); the orphan rank sets
    # u(orecv_ip) = sum of orecv_w * value over the rows, after zeroing oip_u
    ocache::Any
    osend_ip::Vector{Int}
    orecv_ip::Vector{Int}
    orecv_w::Vector{Float64}
    oip_u::Vector{Int}
    obuf::Dict{Int, Matrix{Float64}}
    orph_ip::Vector{Int}                  # local point of each orphan row (orph_s order; diagnostics)
end

# concretely typed so that a cache hit in the per-stage gather does not allocate
struct NCFGatherPlanCache
    ncf::Any
    ncf_pg::Any
    IPc_list::Any
    IPc_list_pg::Any
    plan::NCFGatherPlan
end

const _NCF_GATHER_PLAN = Ref{Union{Nothing, NCFGatherPlanCache}}(nothing)

# Wall-time accumulators for the 3D hanging-facet rhs gather/scatter [s] and call counts,
# reported and reset per AMR window by time_loop! (report_ncf_timers):
#   1 gather total   2 gather: uncovered contributions (local, no exchange)   3 gather: parent-ghost send
#   4 scatter total  5 gather calls   6 scatter calls
const NCF_TIMERS = zeros(6)

function ncf_gather_plan(non_conforming_facets, non_conforming_facets_parents_ghost,
                         IPc_list, IPp_list, IPc_list_pg, ip2gip, gip_gather_ghost, ngl,
                         conn=nothing, gip2owner=nothing, gip_gather_owner=nothing, interp=nothing;
                         gip2ip=nothing)
    c = _NCF_GATHER_PLAN[]
    if c !== nothing && c.ncf === non_conforming_facets && c.ncf_pg === non_conforming_facets_parents_ghost &&
       c.IPc_list === IPc_list && c.IPc_list_pg === IPc_list_pg
        return c.plan
    end
    conn === nothing && error("ncf_gather_plan: no plan for this mesh; DSS_nc_gather_mass! must run after every (re)mesh before the rhs gather")
    comm = MPI.COMM_WORLD

    ngl2    = ngl * ngl
    skip    = falses(ngl2, length(non_conforming_facets))
    skip_pg = falses(ngl2, length(non_conforming_facets_parents_ghost))
    seen    = Set{Tuple{Int,Int}}()
    owner   = Dict{Int, NTuple{5,Int}}()   # covered child node ip => (kind, facet idx, node idx on facet, half_1, half_2)
    for (idx, ncf) in enumerate(non_conforming_facets)
        for i = 1:ngl2
            ipc = Int(IPc_list[i,idx])
            ipc == IPp_list[i,idx] && continue
            key = (Int(ncf[1]), ipc)
            key in seen ? (skip[i,idx] = true) : push!(seen, key)
            haskey(owner, ipc) || (owner[ipc] = (1, idx, i, Int(ncf[4]), Int(ncf[5])))
        end
    end
    for (idx, ncf) in enumerate(non_conforming_facets_parents_ghost)
        for i = 1:ngl2
            ipc = Int(IPc_list_pg[i,idx])
            ip2gip[ipc] == gip_gather_ghost[(idx-1) * ngl2 + i] && continue
            key = (Int(ncf[1]), ipc)
            key in seen ? (skip_pg[i,idx] = true) : push!(seen, key)
            haskey(owner, ipc) || (owner[ipc] = (2, idx, i, Int(ncf[3]), Int(ncf[4])))
        end
    end

    # hanging child nodes: covered by a facet on some rank (known on every rank holding a copy)
    npoin   = length(ip2gip)
    gowner  = Vector{Int}(gip2owner[1:npoin])
    ncov    = zeros(Float64, npoin, 1)
    for ip in keys(owner)
        ncov[ip,1] = 1.0
    end
    asm_all = setup_assembler(NSD_3D(), ncov, Vector{Int}(ip2gip[1:npoin]), gowner)
    assemble_mpi!(ncov, asm_all)

    # local uncovered contributions and their buffer rows
    s_of = Dict{Int,Int}()
    unc  = Int[]
    for e = 1:size(conn, 1), k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = Int(conn[e,i,j,k])
        (ncov[ip,1] > 0.5 && !((e, ip) in seen)) || continue
        s = get!(s_of, ip, length(s_of) + 1)
        append!(unc, (e, i, j, k, s))
    end
    app     = Int[]
    orphans = Int[]
    for (ip, s) in s_of
        if haskey(owner, ip)
            append!(app, (s, owner[ip]...))
        else
            push!(orphans, ip)
        end
    end
    sort!(orphans)

    # parent gips, owners and weights of a covered node, from one of its facets
    function parent_targets(ip)
        kind, f, fi, h1, h2 = owner[ip]
        i1 = (fi - 1) % ngl + 1
        i2 = (fi - 1) ÷ ngl + 1
        pg = Int[]; po = Int[]; w = Float64[]
        for j2 = 1:ngl, j1 = 1:ngl
            jj = j1 + (j2 - 1) * ngl
            if kind == 1
                pip = Int(IPp_list[jj,f])
                push!(pg, Int(ip2gip[pip])); push!(po, gowner[pip])
            else
                push!(pg, Int(gip_gather_ghost[(f-1) * ngl2 + jj])); push!(po, Int(gip_gather_owner[(f-1) * ngl2 + jj]))
            end
            push!(w, interp[i1,j1,h1] * interp[i2,j2,h2])
        end
        return pg, po, w
    end

    # orphan rows: covering ranks of a node some rank lacks a facet for send its targets to the
    # node's owner, orphan ranks ask the owner (setup only)
    norph = zeros(Float64, npoin, 1)
    for ip in orphans
        norph[ip,1] = 1.0
    end
    assemble_mpi!(norph, asm_all)
    rg = Int[]; rpg = Int[]; rpo = Int[]; rw = Float64[]; rt = Int[]
    for ip in sort!(collect(keys(owner)))
        norph[ip,1] > 0.5 || continue
        pg, po, w = parent_targets(ip)
        append!(rg, fill(Int(ip2gip[ip]), ngl2)); append!(rpg, pg); append!(rpo, po); append!(rw, w)
        append!(rt, fill(gowner[ip], ngl2))
    end
    Rg  = send_and_receive(rg,  rt, comm)[1]
    Rpg = send_and_receive(rpg, rt, comm)[1]
    Rpo = send_and_receive(rpo, rt, comm)[1]
    Rw  = send_and_receive(rw,  rt, comm)[1]
    rec = Dict{Int,Int}()
    for k = 1:ngl2:length(Rg)
        haskey(rec, Rg[k]) || (rec[Rg[k]] = k)
    end
    # a periodic boundary can give one gip several local ips: one request per gip, rows for each ip
    s_of_g = Dict{Int,Vector{Int}}()
    o_of_g = Dict{Int,Int}()
    for ip in orphans
        g = Int(ip2gip[ip])
        push!(get!(s_of_g, g, Int[]), s_of[ip])
        o_of_g[g] = gowner[ip]
    end
    qg = sort!(collect(keys(s_of_g)))
    Qg, Qsrc = send_and_receive(qg, Int[o_of_g[g] for g in qg], comm)
    ag = Int[]; apg = Int[]; apo = Int[]; aw = Float64[]; at = Int[]
    for (g, src) in zip(Qg, Qsrc)
        k = get(rec, g, 0)
        k == 0 && error("ncf_gather_plan: no covering facet found for hanging node gip $g")
        append!(ag, Rg[k:k+ngl2-1]); append!(apg, Rpg[k:k+ngl2-1]); append!(apo, Rpo[k:k+ngl2-1]); append!(aw, Rw[k:k+ngl2-1])
        append!(at, fill(src, ngl2))
    end
    Ag  = send_and_receive(ag,  at, comm)[1]
    Apg = send_and_receive(apg, at, comm)[1]
    Apo = send_and_receive(apo, at, comm)[1]
    Aw  = send_and_receive(aw,  at, comm)[1]
    orph_s = Int[]; orph_w = Float64[]; x_gip = Int[]; x_owner = Int[]
    done = Set{Int}()
    for k = 1:ngl2:length(Ag)
        g = Ag[k]
        g in done && continue
        push!(done, g)
        for s in s_of_g[g], q = k:k+ngl2-1
            Aw[q] == 0.0 && continue
            push!(orph_s, s); push!(orph_w, Aw[q]); push!(x_gip, Apg[q]); push!(x_owner, Apo[q])
        end
    end
    length(done) == length(qg) || error("ncf_gather_plan: $(length(qg) - length(done)) orphan nodes without parent targets")

    npg = length(gip_gather_owner)
    lx  = MPI.Allreduce(isempty(orph_s) ? 0 : 1, MPI.MAX, comm) == 1
    if lx
        targets_x   = vcat(Vector{Int}(gip_gather_owner), x_owner)
        gip_x       = vcat(Vector{Int}(gip_gather_ghost[1:npg]), x_gip)
        gip_local_x = send_and_receive(gip_x, targets_x, comm)[1]
        cache_x     = SendReceiveCache(comm, zeros(Float64, length(targets_x)), targets_x)
    else
        targets_x, gip_local_x, gip_x, cache_x = Int[], Int[], Int[], nothing
    end

    # Orphan scatter. The scatter sets a hanging node from its parents only on ranks with a facet
    # reaching it, so on an orphan rank the node kept its DSS value: its copies disagreed across
    # ranks. The orphan rows are the transpose: the orphan rank asks the parents' owners for the
    # parents' final values (same gids, owners and weights as the gather) and interpolates.
    sub_ip = zeros(Int, length(s_of))
    for (ip, s) in s_of
        sub_ip[s] = ip
    end
    orph_ip  = Int[sub_ip[s] for s in orph_s]
    ocache   = nothing; osend_ip = Int[]; orecv_ip = Int[]; orecv_w = Float64[]; oip_u = Int[]
    if lx
        g2ip = gip2ip === nothing ? Dict{Int,Int}(Int(ip2gip[ip]) => ip for ip = 1:npoin) : gip2ip
        operm = sortperm(x_owner; alg = MergeSort)        # the order the values come back in
        Rg, Rsrc = send_and_receive(x_gip, x_owner, comm)
        osend_ip = Int[Int(g2ip[g]) for g in Rg]
        all(>(0), osend_ip) || error("ncf_gather_plan: orphan scatter asks for a parent this rank does not hold")
        echo = send_and_receive(Rg, Vector{Int}(Rsrc), comm)[1]
        echo == x_gip[operm] || error("ncf_gather_plan: orphan scatter values would come back out of order")
        ocache   = SendReceiveCache(comm, zeros(Float64, length(Rsrc)), Vector{Int}(Rsrc))
        orecv_ip = orph_ip[operm]
        orecv_w  = orph_w[operm]
        oip_u    = sort!(unique(orph_ip))
    end
    if get(ENV, "JEXPRESSO_NCF_PLAN_VERBOSE", "0") == "1"
        cnt = MPI.Allreduce([length(unc) ÷ 5, length(app) ÷ 6, length(orphans), length(orph_s),
                             isempty(orphans) ? 0 : 1], MPI.SUM, comm)
        MPI.Comm_rank(comm) == 0 &&
            println(" # [ncf plan] edge-only (cell, node) contributions ", cnt[1], ": ", cnt[2],
                    " hanging nodes through a facet of the same rank, ", cnt[3], " orphan nodes (",
                    cnt[4], " rows) on ", cnt[5], " ranks")
    end

    plan = NCFGatherPlan(skip, skip_pg, reshape(unc, 5, :), reshape(app, 6, :), length(s_of),
                         orph_s, orph_w, lx, npg, targets_x, gip_local_x, gip_x, cache_x,
                         Dict{Int, Matrix{Float64}}(), Dict{Int, Matrix{Float64}}(),
                         ocache, osend_ip, orecv_ip, orecv_w, oip_u, Dict{Int, Matrix{Float64}}(), orph_ip)
    _NCF_GATHER_PLAN[] = NCFGatherPlanCache(non_conforming_facets, non_conforming_facets_parents_ghost, IPc_list, IPc_list_pg, plan)
    return plan
end

# Buffer over the local hanging child nodes with uncovered contributions, m columns.
function ncf_sub_buffer!(plan::NCFGatherPlan, m::Int)
    b = get(plan.buf, m, nothing)
    if b === nothing
        b = zeros(Float64, plan.nsub, m)
        plan.buf[m] = b
    end
    return b
end

# Parent-ghost rows followed by the orphan rows (lx), m columns.
function ncf_x_buffer!(plan::NCFGatherPlan, M_gather_ghost, B, m::Int)
    X = get(plan.xbuf, m, nothing)
    if X === nothing
        X = zeros(Float64, plan.npg + length(plan.orph_s), m)
        plan.xbuf[m] = X
    end
    npg = plan.npg
    @inbounds for ieq = 1:m
        for r = 1:npg
            X[r,ieq] = M_gather_ghost[r,ieq]
        end
        for x in eachindex(plan.orph_s)
            X[npg + x,ieq] = plan.orph_w[x] * B[plan.orph_s[x],ieq]
        end
    end
    return X
end

# Orphan scatter (see ncf_gather_plan), on all columns of M after the facet scatter: collective
# whenever plan.lx. M may be a vector (one column).
function ncf_orphan_scatter!(M::AbstractVecOrMat, plan::NCFGatherPlan)
    plan.lx || return nothing
    m = size(M, 2)
    X = get(plan.obuf, m, nothing)
    if X === nothing
        X = zeros(Float64, length(plan.osend_ip), m)
        plan.obuf[m] = X
    end
    @inbounds for j = 1:m, k in eachindex(plan.osend_ip)
        X[k, j] = M[plan.osend_ip[k], j]
    end
    C = send_and_receive_cols!(plan.ocache, X)
    @inbounds for j = 1:m
        for ip in plan.oip_u
            M[ip, j] = zero(eltype(M))
        end
        for k in eachindex(plan.orecv_ip)
            M[plan.orecv_ip[k], j] += plan.orecv_w[k] * C[k, j]
        end
    end
    return nothing
end

# the plan of this mesh, if DSS_nc_gather_mass! has built one (for the scatters)
function ncf_plan_of(non_conforming_facets)
    c = _NCF_GATHER_PLAN[]
    return (c !== nothing && c.ncf === non_conforming_facets) ? c.plan : nothing
end

# parent-ghost send of all columns and accumulation at the receiving parent nodes (function barrier)
function ncf_send_add!(M, cache, X, gl, gip2ip, neqs)
    C = send_and_receive_cols!(cache, X)
    @inbounds for ieq in 1:neqs, k in 1:min(length(gl), size(C, 1))
        M[gip2ip[gl[k]], ieq] += C[k, ieq]
    end
    return nothing
end

function DSS_nc_gather_mass!(M, mesh, SD::NSD_3D, QT::Inexact, Mel::AbstractArray, conn::AbstractArray, conn_facets::AbstractArray,
                             non_conforming_facets, non_conforming_facets_parents_ghost, ip2gip, gip2ip, gip_gather_ghost, gip_gather_owner, N, interp)

    ngl          = N+1
    ngl2         = ngl * ngl
    plan          = ncf_gather_plan(non_conforming_facets, non_conforming_facets_parents_ghost,
                                    mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg, ip2gip, gip_gather_ghost, ngl,
                                    conn, mesh.gip2owner, gip_gather_owner, interp; gip2ip = gip2ip)
    skip, skip_pg = plan.skip, plan.skip_pg
    _amrt!("      nc mass: gather plan")
    Mg           = KernelAbstractions.zeros(CPU(),  TFloat, ngl2)
    Lt_1         = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)
    Lt_2         = KernelAbstractions.zeros(CPU(),  TFloat, ngl, ngl)
    M_gatter_tmp = KernelAbstractions.zeros(CPU(),  TFloat, ngl2)
    Imn          = KernelAbstractions.zeros(CPU(),  TInt,   ngl2)

    # half 1 top, half 2 bottom
    for (idx, ncf) in enumerate(non_conforming_facets)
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
                if ipc == ipp || skip[i,idx]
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

    _amrt!("      nc mass: local facets")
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
                if ipc == ipp || skip_pg[i,idx]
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
    # contributions not gathered by a facet of their own cell (see ncf_gather_plan)
    B = ncf_sub_buffer!(plan, 1)
    fill!(B, 0.0)
    unc = plan.unc
    for x in axes(unc, 2)
        e, i, j, k, s = unc[1,x], unc[2,x], unc[3,x], unc[4,x], unc[5,x]
        I = i + (j - 1)*ngl + (k - 1)*ngl2
        for J = 1:ngl*ngl2
            B[s,1] += Mel[I,J,e]
        end
    end
    app = plan.app
    for x in axes(app, 2)
        s, kind, f, fi, h1, h2 = app[1,x], app[2,x], app[3,x], app[4,x], app[5,x], app[6,x]
        v  = B[s,1]
        i1 = (fi - 1) % ngl + 1
        i2 = (fi - 1) ÷ ngl + 1
        for j2 = 1:ngl
            for j1 = 1:ngl
                jj = j1 + (j2 - 1) * ngl
                w  = interp[i1,j1,h1] * interp[i2,j2,h2]
                if kind == 1
                    M[mesh.IPp_list[jj,f]] += w * v
                else
                    M_gather_ghost[(f-1) * ngl2 + jj] += w * v
                end
            end
        end
    end
    # # @info "gip_gather_owner", rank, gip_gather_owner
    _amrt!("      nc mass: ghost facets, unclaimed")
    if plan.lx
        X = ncf_x_buffer!(plan, reshape(M_gather_ghost, :, 1), B, 1)
        M_local   = send_and_receive(vec(X), plan.targets_x, comm)[1]
        gip_local = plan.gip_local_x
    else
        M_local = send_and_receive(M_gather_ghost, gip_gather_owner, comm)[1]
        gip_local = send_and_receive(gip_gather_ghost, gip_gather_owner, comm)[1]
    end
    # @info "M_local", rank, [(mesh.x[gip2ip[gip]], mesh.y[gip2ip[gip]], gip) for gip in gip_local]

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
                              non_conforming_facets, non_conforming_facets_children_ghost, ip2gip, gip2ip, gip_scatter_ghost, gip_scatter_owner, N, interp)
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
            M[ipc] = M_scatter_tmp[i]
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
        M[gip2ip[gip]] = m_value
    end

end

function DSS_nc_gather_rhs!(M, SD::NSD_3D, QT::Inexact, Mel::AbstractArray,
                            non_conforming_facets,
                            non_conforming_facets_parents_ghost, cache_ghost_p,
                            Mg, M_gatter_tmp, M_gather_ghost,
                            IPc_list, IPp_list, IPc_list_pg,
                            ip2gip, gip2ip, gip_gather_ghost, gip_local, N, neqs, interp)
    
    t_start      = time_ns()
    ngl          = N+1
    ngl2         = ngl * ngl
    plan          = ncf_gather_plan(non_conforming_facets, non_conforming_facets_parents_ghost,
                                    IPc_list, IPp_list, IPc_list_pg, ip2gip, gip_gather_ghost, ngl)
    skip, skip_pg = plan.skip, plan.skip_pg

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
                    if ipc == ipp || skip[i,idx]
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
                    if ipc == ipp || skip_pg[i,idx]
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


    # contributions not gathered by a facet of their own cell (see ncf_gather_plan)
    t_x = time_ns()
    B = ncf_sub_buffer!(plan, neqs)
    fill!(B, 0.0)
    unc = plan.unc
    for x in axes(unc, 2)
        e, i, j, k, s = unc[1,x], unc[2,x], unc[3,x], unc[4,x], unc[5,x]
        for ieq = 1:neqs
            B[s,ieq] += Mel[e,i,j,k,ieq]
        end
    end
    app = plan.app
    for x in axes(app, 2)
        s, kind, f, fi, h1, h2 = app[1,x], app[2,x], app[3,x], app[4,x], app[5,x], app[6,x]
        i1 = (fi - 1) % ngl + 1
        i2 = (fi - 1) ÷ ngl + 1
        for ieq = 1:neqs
            v = B[s,ieq]
            for j2 = 1:ngl
                for j1 = 1:ngl
                    jj = j1 + (j2 - 1) * ngl
                    w  = interp[i1,j1,h1] * interp[i2,j2,h2]
                    if kind == 1
                        M[IPp_list[jj,f],ieq] += w * v
                    else
                        M_gather_ghost[(f-1) * ngl2 + jj,ieq] += w * v
                    end
                end
            end
        end
    end

    t_g = time_ns()
    NCF_TIMERS[2] += (t_g - t_x) * 1e-9
    # all equations in one exchange; with orphan rows (plan.lx) these ride along
    if plan.lx
        ncf_send_add!(M, plan.cache_x, ncf_x_buffer!(plan, M_gather_ghost, B, neqs), plan.gip_local_x, gip2ip, neqs)
    else
        ncf_send_add!(M, cache_ghost_p, @view(M_gather_ghost[:, 1:neqs]), gip_local, gip2ip, neqs)
    end
    t_end = time_ns()
    NCF_TIMERS[3] += (t_end - t_g) * 1e-9
    NCF_TIMERS[1] += (t_end - t_start) * 1e-9
    NCF_TIMERS[5] += 1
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
    plan = ncf_plan_of(non_conforming_facets)       # hanging nodes no local facet reaches
    plan === nothing || ncf_orphan_scatter!(M, plan)
end

const _SCATTER_GHOST_COLS = Ref(Matrix{Float64}(undef, 0, 0))

"""
    DSS_nc_scatter_rhs_cols!(M, SD::NSD_3D, QT, ...)

DSS_nc_scatter_rhs! (3D) for all columns of `M` at once, with one ghost exchange instead of one
per column; the per-column arithmetic and facet order are unchanged.
"""
function DSS_nc_scatter_rhs_cols!(M, SD::NSD_3D, QT::Inexact,
                                  non_conforming_facets,
                                  non_conforming_facets_children_ghost, cache_ghost_c,
                                  M_scatter_tmp,
                                  IPc_list, IPp_list, IPp_list_cg,
                                  gip2ip, gip_local, N, interp)
    t_start = time_ns()
    ngl  = N+1
    ngl2 = ngl * ngl
    nc   = size(M, 2)
    @inbounds for (idx, ncf) in enumerate(non_conforming_facets)
        half_1, half_2 = ncf[4], ncf[5]
        for ieq in 1:nc
            fill!(M_scatter_tmp, zero(TFloat))
            for j2 = 1:ngl, j1 = 1:ngl
                j = j1 + (j2 - 1) * ngl
                v = M[IPp_list[j,idx], ieq]
                for i2 = 1:ngl, i1 = 1:ngl
                    M_scatter_tmp[i1 + (i2 - 1) * ngl] += interp[i1,j1,half_1] * interp[i2,j2,half_2] * v
                end
            end
            for i = 1:ngl2
                M[IPc_list[i,idx], ieq] = M_scatter_tmp[i]
            end
        end
    end
    nghost = length(non_conforming_facets_children_ghost) * ngl2
    G = _SCATTER_GHOST_COLS[]
    if size(G) != (nghost, nc)
        G = Matrix{Float64}(undef, nghost, nc)
        _SCATTER_GHOST_COLS[] = G
    end
    @inbounds for (idx, ncf) in enumerate(non_conforming_facets_children_ghost)
        half_1, half_2 = ncf[3], ncf[4]
        for ieq in 1:nc
            fill!(M_scatter_tmp, zero(TFloat))
            for j2 = 1:ngl, j1 = 1:ngl
                j = j1 + (j2 - 1) * ngl
                v = M[IPp_list_cg[j,idx], ieq]
                for i2 = 1:ngl, i1 = 1:ngl
                    M_scatter_tmp[i1 + (i2 - 1) * ngl] += interp[i1,j1,half_1] * interp[i2,j2,half_2] * v
                end
            end
            for i = 1:ngl2
                G[(idx - 1) * ngl2 + i, ieq] = M_scatter_tmp[i]
            end
        end
    end
    C = send_and_receive_cols!(cache_ghost_c, G)
    @inbounds for ieq in 1:nc, k in 1:min(length(gip_local), size(C, 1))
        M[gip2ip[gip_local[k]], ieq] = C[k, ieq]
    end
    plan = ncf_plan_of(non_conforming_facets)       # hanging nodes no local facet reaches
    plan === nothing || ncf_orphan_scatter!(M, plan)
    NCF_TIMERS[4] += (time_ns() - t_start) * 1e-9
    NCF_TIMERS[6] += 1
    return nothing
end

function DSS_nc_scatter_rhs!(M, SD::NSD_3D, QT::Inexact,
                             non_conforming_facets,
                             non_conforming_facets_children_ghost, cache_ghost_c,
                             Ms, M_scatter_tmp, M_scatter_ghost,
                             IPc_list, IPp_list, IPp_list_cg,
                             gip2ip, gip_local, N, interp)
    t_start       = time_ns()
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
            M[ipc] = M_scatter_tmp[i]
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
        M[gip2ip[gip]] = m_value
    end
    plan = ncf_plan_of(non_conforming_facets)       # hanging nodes no local facet reaches
    plan === nothing || ncf_orphan_scatter!(M, plan)
    NCF_TIMERS[4] += (time_ns() - t_start) * 1e-9
    NCF_TIMERS[6] += 1
end

"""
    any_nonconforming_facets(mesh) -> Bool

True if any rank holds a non-conforming (hanging) facet, including periodic ones and the
parent/child ghost facets. Collective: call it on every rank.
"""
function any_nonconforming_facets(mesh)
    n = 0
    for f in (:num_ncf, :num_ncf_pg, :num_ncf_cg, :num_ncf_peri, :num_ncf_pg_peri, :num_ncf_cg_peri)
        hasproperty(mesh, f) && (n += Int(coalesce(getproperty(mesh, f), 0)))
    end
    return MPI.Allreduce(n, +, get_mpi_comm()) > 0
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
                                mesh.gip2ip, mesh.cgip_local, ngl-1, interp)
        end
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
    end
    if (ladapt == true)
        # all equations in one ghost exchange
        DSS_nc_scatter_rhs_cols!(@view(q_tmp[:,1:neqs]), SD, QT,
                                 mesh.non_conforming_facets,
                                 mesh.non_conforming_facets_children_ghost, cache_ghost_c,
                                 q_el_pro,
                                 mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                                 mesh.gip2ip, mesh.cgip_local, ngl-1, interp)
    end
    for ieq = 1:neqs
        q[:,ieq] .= @view(q_tmp[:,ieq])
    end
end


function test_projection_solutions(omesh, qp, partitioned_model, inputs, nparts, distribute)


    q_src = KernelAbstractions.zeros(CPU(),  TFloat, (omesh.npoin, qp.neqs+1))
    q_src .= qp.qn .- qp.qe
    
    nmesh = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
    nop=TInt(inputs[:nop]),
    ngr=TInt(inputs[:nop_laguerre]+1),
    SD=NSD_1D())

    ref_coarse_flags=map(omesh.parts,partition(get_cell_gids(partitioned_model.dmodel))) do rank,indices
        flags=zeros(Cint,length(indices))
        flags.=nothing_flag
        for el_i = 1:omesh.nelem
            for i = 1:omesh.ngl
                for j = 1:omesh.ngl, k = 1:omesh.ngl
                    ip = omesh.connijk[el_i,i,j,k]
                    if abs(q_src[ip,5]) > 0.0
                        flags[el_i] = refine_flag
                    end
                end
            end
        end
        # @info "ref_coarse_flags", rank, flags
        flags
    end

    q_dst, partitioned_model_refined = projection_solutions(q_src, ref_coarse_flags, partitioned_model, omesh, nmesh, inputs, nparts, distribute)

    ref_coarse_flags2=map(nmesh.parts,partition(get_cell_gids(partitioned_model_refined.dmodel))) do rank,indices
        flags=zeros(Cint,length(indices))
        flags.=nothing_flag
        for el_i = 1:nmesh.nelem
            for i = 1:nmesh.ngl
                for j = 1:omesh.ngl, k = 1:omesh.ngl
                    ip = nmesh.connijk[el_i,i,j,k]
                    if abs(q_dst[ip,5]) > 0.2
                        flags[el_i] = refine_flag
                    end
                    if (abs(q_dst[ip,5]) < 0.05 && abs(q_dst[ip,5] > 0.01))
                        flags[el_i] = coarsen_flag
                    end
                end
            end
        end
        # @info "ref_coarse_flags", rank, flags
        flags
    end

    nmesh2 = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
    nop=TInt(inputs[:nop]),
    ngr=TInt(inputs[:nop_laguerre]+1),
    SD=NSD_1D())
    q_dst2, partitioned_model_refined2 = projection_solutions(q_dst, ref_coarse_flags2, partitioned_model_refined, nmesh, nmesh2, inputs, nparts, distribute)
    # @info n2o_ele_map2
    
    comm = get_mpi_comm()

    MPI.Barrier(comm)
    @mystop("my stop at mesh.jl L135")
end


# NOTE: periodic-NCF pairs are merged into non_conforming_facets by
# collect_periodic_ncf_pairs_3D! (see restructure_for_periodicity.jl).
# DSS_nc_gather_rhs! / DSS_nc_scatter_rhs! handle them automatically —
# no separate DSS_nc_per_* functions are needed.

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

# JEXPRESSO_AMR_TIMING (default 0): per-phase wall time of each re-adaptation (amr_strategy!, inside
# sem_setup and params_setup), max / avg over ranks, printed by rank 0. Each rank only records time
# stamps (no barrier between the phases); one Allreduce at the end.  Off by default because a
# production run re-adapts thousands of times and each report is ~25 lines.
const AMR_TIMING = Ref(get(ENV, "JEXPRESSO_AMR_TIMING", "0") == "1")
# each mark also records the process's cumulative GC time and full-sweep count, so the report can
# say how much of each phase was collection rather than work
# and the cumulative compile time (Base.cumulative_compile_timing is switched on at the first
# re-adaptation): a new mesh size changes the types of the params arrays, so the methods
# specialised on them are compiled again -- here, and in the first steps after.
const _AMRT = Tuple{String, Float64, Float64, Int, Float64}[]
const _AMRT_ON = Ref(false)                      # only inside amr_strategy!
const _AMRT_CT_ON = Ref(false)
const _AMRT_CT_LAST = Ref(NaN)                   # compile seconds at the end of the last report
_amrt_ct() = Float64(Base.cumulative_compile_time_ns()[1]) * 1.0e-9
_amrt!(name::String) = (_AMRT_ON[] && push!(_AMRT, (name, time(), Base.gc_time_ns() * 1.0e-9,
                                                    Int(Base.gc_num().full_sweep), _amrt_ct())); nothing)
function _amrt_report!(comm)
    _AMRT_ON[] = false
    n = length(_AMRT)
    nmin = MPI.Allreduce(n, MPI.MIN, comm); nmax = MPI.Allreduce(n, MPI.MAX, comm)
    if nmin != nmax                              # a rank-dependent branch: no common phase list
        MPI.Comm_rank(comm) == 0 && println(" # [amr time] phase counts differ across ranks ($nmin..$nmax): not reported")
        empty!(_AMRT)
        return nothing
    end
    if n >= 2
        dts = [_AMRT[k][2] - _AMRT[k - 1][2] for k = 2:n]
        gcs = [_AMRT[k][3] - _AMRT[k - 1][3] for k = 2:n]
        nfs = [_AMRT[k][4] - _AMRT[k - 1][4] for k = 2:n]
        cts = [_AMRT[k][5] - _AMRT[k - 1][5] for k = 2:n]
        # compile time between the end of the previous re-adaptation and the start of this
        # one: the ODE window, i.e. what the new mesh's types cost in the first steps
        cwin = isnan(_AMRT_CT_LAST[]) ? 0.0 : _AMRT[1][5] - _AMRT_CT_LAST[]
        ctot = _AMRT[n][5] - _AMRT[1][5]
        tot = _AMRT[n][2] - _AMRT[1][2]
        gtot = _AMRT[n][3] - _AMRT[1][3]
        mx = MPI.Allreduce(dts, MPI.MAX, comm)
        av = MPI.Allreduce(dts, MPI.SUM, comm) ./ MPI.Comm_size(comm)
        gmx = MPI.Allreduce(gcs, MPI.MAX, comm)
        fmx = MPI.Allreduce(nfs, MPI.MAX, comm)
        tmx = MPI.Allreduce(tot, MPI.MAX, comm)
        gtmx = MPI.Allreduce(gtot, MPI.MAX, comm)
        cmx = MPI.Allreduce(cts, MPI.MAX, comm)
        ctmx = MPI.Allreduce(ctot, MPI.MAX, comm)
        cwmx = MPI.Allreduce(cwin, MPI.MAX, comm)
        if MPI.Comm_rank(comm) == 0
            println(" # [amr time] re-adaptation phases (s, max / avg over ranks; GC s, full sweeps and compile s, max over ranks):")
            for k = 1:n - 1
                @printf(" # [amr time]   %-58s %7.2f %7.2f   gc %5.2f  jit %5.2f %s\n", _AMRT[k + 1][1], mx[k], av[k],
                        gmx[k], cmx[k], fmx[k] > 0 ? string("(", fmx[k], " full)") : "")
            end
            @printf(" # [amr time]   %-58s %7.2f   gc %5.2f  jit %5.2f\n", "total (max over ranks)", tmx, gtmx, ctmx)
            @printf(" # [amr time]   compile in the ODE window before this re-adaptation (max over ranks) %.2f s\n", cwmx)
        end
    end
    empty!(_AMRT)
    return nothing
end

# JEXPRESSO_AMR_PROFILE=n: CPU-sample the n-th re-adaptation on rank 0 (all ranks run it as
# usual) and write a flat, per-line profile to amr_profile_rank0_<n>.txt in the working dir.
# Finds the loops that are still dynamically dispatched over the untyped mesh fields.
const _AMR_PROF_COUNT = Ref(0)
function amr_strategy!(args...)
    n = parse(Int, get(ENV, "JEXPRESSO_AMR_PROFILE", "0"))
    _AMR_PROF_COUNT[] += 1
    (n > 0 && _AMR_PROF_COUNT[] == n && MPI.Comm_rank(MPI.COMM_WORLD) == 0) ||
        return _amr_strategy_impl!(args...)
    Prof = Base.require(Base.PkgId(Base.UUID("9abbd945-dff8-562f-b5e8-e1ebf5ef1b79"), "Profile"))
    Base.invokelatest(Prof.init; n = 20_000_000, delay = 0.001)
    Base.invokelatest(Prof.clear)
    Base.invokelatest(Prof.start_timer)
    local res
    try
        res = _amr_strategy_impl!(args...)
    finally
        Base.invokelatest(Prof.stop_timer)
    end
    fn = "amr_profile_rank0_$(n).txt"
    open(fn, "w") do io
        ctx = IOContext(io, :displaysize => (100000, 400))
        Base.invokelatest(Prof.print, ctx; format = :flat, sortedby = :count, mincount = 20)
    end
    println(" # [amr profile] re-adaptation $n sampled on rank 0 -> ", abspath(fn))
    return res
end

function _amr_strategy_impl!(args...)
    inputs = args[1]
    params = args[2]
    u = args[3]
    t = args[4]
    partitioned_model = args[5]
    if AMR_TIMING[]
        empty!(_AMRT); _AMRT_ON[] = true
        _AMRT_CT_ON[] || (Base.cumulative_compile_timing(true); _AMRT_CT_ON[] = true)
    end
    _amrt!("(start)")
    u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)
    ref_coarse_flags = KernelAbstractions.zeros(CPU(), TInt, Int64(params.mesh.nelem))
    do_adapt!(ref_coarse_flags, inputs, params.mesh, params.uaux, params.qp,
              params.mp.Tabs, params.mp.qn, params.mp.qc, params.mp.qi, params.mp.qr,
              params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
              params.mp.S_micro, params.mp.qsatt)
    _amrt!("do_adapt! (refinement flags)")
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

    
    _amrt!("sem_setup: tail")
    qp = initialize(sem.mesh.SD, 0, sem.mesh, inputs, OUTPUT_DIR, TFloat)
    _amrt!("initialize (qp, reference state)")

    amr_freq = inputs[:amr_freq]
    Δt_amr   = amr_freq * inputs[:Δt]
    # clamp to tend: the AMR loop re-solves window by window and used to overshoot tend
    # by up to one window (a tend 40 test with amr_freq 50 ran to t = 100+)
    tspan    = [t, min(t + Δt_amr, Float64(inputs[:tend]))]
    nparams, nu =  params_setup(sem,
                              qp,
                              inputs,
                              OUTPUT_DIR,
                              TFloat,
                              tspan)
    
    uaux2u!(nu, uaux_new, nparams.neqs, nparams.mesh.npoin)
    prob = ODEProblem(rhs!,
                    nu,
                    nparams.tspan,
                    nparams);
    _amrt!("params_setup: rest + ODEProblem")
    AMR_TIMING[] && _amrt_report!(nparams.mesh.parts.comm)
    AMR_TIMING[] && (_AMRT_CT_LAST[] = _amrt_ct())
    # JEXPRESSO_AMR_TYPECHECK (default 1): which entries of params changed TYPE with the new mesh.
    # Every method specialised on typeof(params) (rhs!, the integrator, build_imex3d, ...) is
    # compiled again when any of them does -- seconds per re-adaptation.
    if get(ENV, "JEXPRESSO_AMR_TYPECHECK", "1") == "1" && MPI.Comm_rank(nparams.mesh.parts.comm) == 0
        same = typeof(params) == typeof(nparams)
        diff = Symbol[k for k in keys(nparams) if haskey(params, k) && typeof(params[k]) != typeof(nparams[k])]
        println(" # [amr types] params type ", same ? "UNCHANGED" : "CHANGED", " across the re-adaptation",
                isempty(diff) ? "" : string("; entries with a new type: ", join(diff, ", ")))
    end
    return prob, partitioned_model_new
end


function redistributed_q!(u, u_old, glue_redistribute, connijk, old_connijk, ngl, SD::NSD_2D)

    neq = size(u_old,2)
    lids_rcv, lids_snd, parts_rcv, parts_snd, new2old = GridapDistributed.get_glue_components(glue_redistribute,Val(false))
    id2send      = local_views(lids_snd).item_ref[]
    num2send     = id2send.ptrs[end]-1
    u2send  = KernelAbstractions.zeros(CPU(), TFloat, Int64(num2send * ngl*ngl*neq))
    u2owner = KernelAbstractions.zeros(CPU(), TInt, Int64(num2send * ngl*ngl*neq))
    cnt = 1
    for (i, part) in enumerate(local_views(parts_snd).item_ref[])
        for idx in getindex(id2send, i)
            for l = 1:ngl
                for m = 1:ngl
                    ip = old_connijk[idx,l,m]
                    for ieq = 1:neq
                        u2send[cnt]  = u_old[ip,ieq]
                        u2owner[cnt] = part-1
                        cnt += 1
                    end
                end
            end
        end
    end
    
    u2recv, u2recver = send_and_receive(u2send, u2owner, comm)

    id2recv = local_views(lids_rcv).item_ref[]
    cnt = 1
    for (i, part) in enumerate(local_views(parts_rcv).item_ref[])
        for idx in getindex(id2recv, i)
            for l = 1:ngl
                for m = 1:ngl
                    ip = connijk[idx,l,m]
                    for ieq = 1:neq
                        u[ip,ieq]  = u2recv[cnt]
                        if part-1 != u2recver[cnt]
                            @mystop("part-1 != u2recver[cnt]")
                        end
                        cnt += 1
                    end
                end
            end
        end
    end
    for (id, n2o_id) in enumerate(local_views(new2old).item_ref[])
        if n2o_id == 0
            continue
        end
        for l = 1:ngl
            for m = 1:ngl
                old_ip = old_connijk[n2o_id,l,m]
                new_ip = connijk[id,l,m]
                for ieq = 1:neq
                    u[new_ip,ieq]  = u_old[old_ip,ieq]
                end
            end
        end
    end
end

function redistributed_q!(u, u_old, glue_redistribute, connijk, old_connijk, ngl, SD::NSD_3D)

    neq = size(u_old,2)
    lids_rcv, lids_snd, parts_rcv, parts_snd, new2old = GridapDistributed.get_glue_components(glue_redistribute,Val(false))
    id2send      = local_views(lids_snd).item_ref[]
    num2send     = id2send.ptrs[end]-1
    u2send  = KernelAbstractions.zeros(CPU(), TFloat, Int64(num2send * ngl*ngl*ngl*neq))
    u2owner = KernelAbstractions.zeros(CPU(), TInt, Int64(num2send * ngl*ngl*ngl*neq))
    cnt = 1
    for (i, part) in enumerate(local_views(parts_snd).item_ref[])
        for idx in getindex(id2send, i)
            for l = 1:ngl
                for m = 1:ngl
                    for n = 1:ngl
                        ip = old_connijk[idx,l,m,n]
                        for ieq = 1:neq
                            u2send[cnt]  = u_old[ip,ieq]
                            u2owner[cnt] = part-1
                            cnt += 1
                        end
                    end
                end
            end
        end
    end
    
    u2recv, u2recver = send_and_receive(u2send, u2owner, comm)

    id2recv = local_views(lids_rcv).item_ref[]
    cnt = 1
    for (i, part) in enumerate(local_views(parts_rcv).item_ref[])
        for idx in getindex(id2recv, i)
            for l = 1:ngl
                for m = 1:ngl
                    for n = 1:ngl
                        ip = connijk[idx,l,m,n]
                        for ieq = 1:neq
                            u[ip,ieq]  = u2recv[cnt]
                            if part-1 != u2recver[cnt]
                                @mystop("part-1 != u2recver[cnt]")
                            end
                            cnt += 1
                        end
                    end
                end
            end
        end
    end
    for (id, n2o_id) in enumerate(local_views(new2old).item_ref[])
        if n2o_id == 0
            continue
        end
        for l = 1:ngl
            for m = 1:ngl
                for n = 1:ngl
                    old_ip = old_connijk[n2o_id,l,m,n]
                    new_ip = connijk[id,l,m,n]
                    for ieq = 1:neq
                        u[new_ip,ieq]  = u_old[old_ip,ieq]
                    end
                end
            end
        end
    end
end
