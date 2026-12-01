#---------------------------------------------------------------------------------
# sphere_walls.jl
#
# Free-slip walls (coastlines) on the spherical shell. Opt-in: a case turns them
# on with :lsphere_walls => true, and they only do anything on a grid that has
# boundary edges, e.g. an ocean with the continents cut out as holes.
#
# The shell RHS has no boundary term (sphere_rhs.jl), so a wall is imposed
# strongly, the way the flat ShallowWater/SoliWaveIsland case does it: at every
# boundary node the momentum component along the wall normal is removed,
#
#     m ← m - (m·n̂_b) n̂_b ,     m = (φu, φv, φw) ,
#
# after every RK stage and after the filter, next to the Lagrange projection.
# n̂_b = t̂ × x̂ is tangent to the shell and perpendicular to the coast (t̂ is the
# coast direction), so removing it never puts momentum back off the shell, and
# its sign is irrelevant. At a node shared by two boundary edges t̂ is the
# average of the two edge directions.
#
# At a SHARP CORNER (the coast turns by more than :sphere_wall_corner_angle,
# default 30°, between two edges) the averaged normal points along the corner's
# diagonal and free slip lets fluid run straight into the corner; on a coarse
# coastline that grows without bound. Corner nodes are therefore no-slip: the
# whole momentum is set to zero there.
#
# MASS-CONSISTENT NORMALS (default when the metrics are passed in). The RHS is in
# strong form, so the total mass changes by  d/dt Σ M φ = -Σ_ip C_ip · m_ip ,
# where C_ip collects the quadrature weights, Jacobians, metric terms and LGL
# derivative entries that multiply the momentum at node ip. Inside the ocean the
# contributions of neighbouring elements cancel; on the coast what is left is a
# discrete, weighted outward normal. Using the tangential part of C_ip as n̂_b
# makes the wall flux vanish EXACTLY, so mass is conserved to round-off. The
# geometric t̂ × x̂ normal differs from it slightly (averaging at element
# vertices, curved edges) and leaks a little mass wherever the wave meets the
# coast. :sphere_wall_normals => :geometric switches back to t̂ × x̂.
#---------------------------------------------------------------------------------

export build_sphere_walls, apply_sphere_walls!

struct St_sphere_walls{TF}
    nodes::Vector{Int}                  # global indices of the free-slip boundary nodes
    normal::Matrix{TF}                  # 3 × length(nodes), unit wall normals
    corners::Vector{Int}                # global indices of the no-slip corner nodes
    removed::Base.RefValue{Float64}     # largest |m·n̂_b| removed so far
end

"""
    build_sphere_walls(mesh, inputs; verbose = true) -> St_sphere_walls or nothing

Wall nodes and normals from the boundary edges of a shell grid, or `nothing`
when :lsphere_walls is not set or the grid has no boundary.
"""
function build_sphere_walls(mesh::St_mesh, inputs; verbose = true, metrics = nothing)

    get(inputs, :lsphere_walls, false) == true || return nothing

    nb = Int(mesh.nedges_bdy)
    comm = get_mpi_comm()
    parallel = MPI.Comm_size(comm) > 1
    nboundary = parallel ? MPI.Allreduce(nb, +, comm) : nb
    if nboundary == 0
        verbose && println(" #   coast walls: :lsphere_walls => true, but the grid has no boundary edges — nothing to do")
        return nothing
    end

    crd = mesh.coords
    ngl = Int(mesh.ngl)
    TF  = eltype(crd)

    # cosine of the largest direction change still treated as a smooth coast
    cosmax = cosd(Float64(get(inputs, :sphere_wall_corner_angle, 30.0)))

    # Exchange physical edge incidences once during setup. A rank sharing a
    # coastal vertex can own one, both, or neither of its incident wall edges.
    # Every copy must see both tangents before it classifies a corner.
    ids = Vector{Int}(undef, nb*ngl)
    tangent = Matrix{Float64}(undef, 3, nb*ngl)
    for ie = 1:nb, k = 1:ngl
        ip = Int(mesh.poin_in_bdy_edge[ie, k])
        ia = Int(mesh.poin_in_bdy_edge[ie, max(k - 1, 1)])
        ib = Int(mesh.poin_in_bdy_edge[ie, min(k + 1, ngl)])
        t  = (crd[1, ib] - crd[1, ia], crd[2, ib] - crd[2, ia], crd[3, ib] - crd[3, ia])
        n = (ie-1)*ngl + k
        tangent[:, n] .= t ./ sqrt(t[1]^2 + t[2]^2 + t[3]^2)
        ids[n] = parallel ? mesh.ip2gip[ip] : ip
    end
    if parallel
        counts = MPI.Allgather(Int32(length(ids)), comm)
        ids = MPI.Allgatherv(ids, counts, comm)
        tangent = reshape(MPI.Allgatherv(vec(tangent), Int32(3) .* counts, comm), 3, :)
    end

    tsum   = Dict{Int, NTuple{3, Float64}}()
    tfirst = Dict{Int, NTuple{3, Float64}}()
    corner = Dict{Int, Bool}()
    for (n, id) in enumerate(ids)
        ip = parallel ? mesh.gip2ip[id] : id
        ip == 0 && continue
        t = (tangent[1, n], tangent[2, n], tangent[3, n])
        if haskey(tfirst, ip)
            f = tfirst[ip]
            # |cos| between the two edge directions; their orientation is arbitrary
            abs(f[1]*t[1] + f[2]*t[2] + f[3]*t[3]) < cosmax && (corner[ip] = true)
        end
        a  = get(tsum, ip, (0.0, 0.0, 0.0))
        # the two edges meeting at a node may be traversed in opposite directions
        s  = a[1]*t[1] + a[2]*t[2] + a[3]*t[3] < 0 ? -1.0 : 1.0
        tsum[ip] = (a[1] + s*t[1], a[2] + s*t[2], a[3] + s*t[3])
        haskey(tfirst, ip) || (tfirst[ip] = t)
    end

    corners = sort!(collect(keys(corner)))
    nodes   = sort!([ip for ip in keys(tsum) if !haskey(corner, ip)])
    normal  = zeros(TF, 3, length(nodes))
    for (j, ip) in enumerate(nodes)
        t = tsum[ip]
        # a coast that doubles back on itself cancels the sum: use one edge
        sqrt(t[1]^2 + t[2]^2 + t[3]^2) < 1.0e-6 && (t = tfirst[ip])
        x, y, z = crd[1, ip], crd[2, ip], crd[3, ip]
        n  = (t[2]*z - t[3]*y, t[3]*x - t[1]*z, t[1]*y - t[2]*x)      # t × x
        ln = sqrt(n[1]^2 + n[2]^2 + n[3]^2)
        normal[1, j] = n[1]/ln
        normal[2, j] = n[2]/ln
        normal[3, j] = n[3]/ln
    end

    consistent = metrics !== nothing && get(inputs, :sphere_wall_normals, :consistent) != :geometric
    if consistent
        C = sphere_mass_flux_weights(mesh, metrics)
        if parallel
            # Sum Cartesian mass-flux weights before projecting or normalizing.
            dss = setup_assembler(mesh.SD, C, mesh.ip2gip, mesh.gip2owner)
            assemble_mpi!(C, dss)
        end
        maxang = 0.0
        for (j, ip) in enumerate(nodes)
            x  = (crd[1, ip], crd[2, ip], crd[3, ip]) ./ sqrt(crd[1, ip]^2 + crd[2, ip]^2 + crd[3, ip]^2)
            c  = (C[ip, 1], C[ip, 2], C[ip, 3])
            cr = c[1]*x[1] + c[2]*x[2] + c[3]*x[3]
            c  = (c[1] - cr*x[1], c[2] - cr*x[2], c[3] - cr*x[3])       # tangential part
            lc = sqrt(c[1]^2 + c[2]^2 + c[3]^2)
            lc > 0 || continue                                          # keep t̂ × x̂
            c  = c ./ lc
            maxang = max(maxang, acosd(min(1.0, abs(c[1]*normal[1, j] + c[2]*normal[2, j] + c[3]*normal[3, j]))))
            normal[1, j] = c[1]; normal[2, j] = c[2]; normal[3, j] = c[3]
        end
        parallel && (maxang = MPI.Allreduce(maxang, max, comm))
        verbose && @printf(" #   coast walls: mass-consistent normals (largest angle to t̂ × x̂ = %.1f°)\n", maxang)
    end

    tags = unique(string.(something.(mesh.bdy_edge_type[1:nb], "untagged")))
    nslip, ncorner = length(nodes), length(corners)
    if parallel
        rank = MPI.Comm_rank(comm)
        nslip = MPI.Allreduce(count(ip -> mesh.gip2owner[ip] == rank, nodes), +, comm)
        ncorner = MPI.Allreduce(count(ip -> mesh.gip2owner[ip] == rank, corners), +, comm)
        tagsets = MPI.gather(tags, comm)
        rank == 0 && (tags = unique(vcat(tagsets...)))
    end
    verbose && println(" #   coast walls: ON on ", nboundary, " boundary edges (tags ",
                       join(sort(tags), ", "), "): free slip at ", nslip,
                       " nodes, no slip at ", ncorner, " sharp corners")
    return St_sphere_walls{TF}(nodes, normal, corners, Ref(0.0))
end

"""
    sphere_mass_flux_weights(mesh, metrics) -> C (npoin × 3)

The vectors C_ip with  Σ_e ∫ ∇·m dΩ (as sphere_rhs.jl evaluates it) = Σ_ip C_ip · m_ip.
"""
function sphere_mass_flux_weights(mesh::St_mesh, metrics)
    ngl = Int(mesh.ngl)
    ω, dψ, Je = metrics.ω, metrics.dψ, metrics.Je
    dξ = (metrics.dξdx, metrics.dξdy, metrics.dξdz)
    dη = (metrics.dηdx, metrics.dηdy, metrics.dηdz)
    C  = zeros(Float64, Int(mesh.npoin), 3)
    @inbounds for iel = 1:Int(mesh.nelem), b = 1:ngl, a = 1:ngl
        ip = mesh.connijk[iel, a, b]
        for d = 1:3
            c = 0.0
            # m(a,b) enters dF/dξ at (i,b) through dψ[a,i], and dF/dη at (a,j) through dψ[b,j]
            for i = 1:ngl
                c += ω[i]*ω[b]*Je[iel, i, b]*dψ[a, i]*dξ[d][iel, i, b]
            end
            for j = 1:ngl
                c += ω[a]*ω[j]*Je[iel, a, j]*dψ[b, j]*dη[d][iel, a, j]
            end
            C[ip, d] += c
        end
    end
    return C
end

"""
    apply_sphere_walls!(u, walls; ivar = 2) -> max|m·n̂_b| removed

Remove the wall-normal momentum at every wall node. A no-op for `nothing`.
"""
apply_sphere_walls!(u, ::Nothing; ivar::Int = 2) = 0.0

function apply_sphere_walls!(u::AbstractMatrix, w::St_sphere_walls; ivar::Int = 2)
    dmax = 0.0
    @inbounds for j in eachindex(w.nodes)
        ip = w.nodes[j]
        nx, ny, nz = w.normal[1, j], w.normal[2, j], w.normal[3, j]
        mn = u[ip, ivar]*nx + u[ip, ivar+1]*ny + u[ip, ivar+2]*nz
        u[ip, ivar]   -= mn*nx
        u[ip, ivar+1] -= mn*ny
        u[ip, ivar+2] -= mn*nz
        dmax = max(dmax, abs(mn))
    end
    @inbounds for ip in w.corners
        u[ip, ivar]   = zero(eltype(u))
        u[ip, ivar+1] = zero(eltype(u))
        u[ip, ivar+2] = zero(eltype(u))
    end
    w.removed[] = max(w.removed[], dmax)
    return dmax
end
