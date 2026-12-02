#=============================================================================
 qn_profile.jl -- time series of the horizontally averaged cloud condensate
 profile (qn = qc + qi, params.mp.qn) on a fixed vertical grid, independent
 of the AMR level of the mesh.

 INPUT (user_inputs.jl)
 ----------------------
     :qn_profile_interval => 2.0     # seconds between profiles; 0 (default) = off
     :qn_profile_dz       => 100.0   # layer thickness of the output grid [m] (default 100)

 OUTPUT (rank 0, appended: continues across AMR windows and restarts)
 ------
     <output_dir>/qn_profile.dat
         "# z_bottom ..." and "# z_top ..." header lines, then one row per profile:
         t  qn_1 ... qn_nz
     qn_k = ∫_{layer k} qn dV / (Lx Ly Δz_k), the horizontal and in-layer mean [kg/kg].
     Layers are [zmin + (k-1) dz, zmin + k dz); the top one is cut at zmax.
     A restart from an earlier snapshot appends rows with times already in the
     file; readers should keep the last row for each time.

 METHOD
 ------
 For every element and every output layer it overlaps, the solution polynomial is
 integrated exactly over the overlap: ngl-point Gauss-Legendre in the vertical on
 the overlap, the element's own LGL rule in the horizontal. The layers therefore
 add up to the exact column integral whatever the local AMR level. The per-mesh
 plan (node weights of every element/layer overlap) is built once per (re)mesh.
 Requires undeformed axis-aligned box elements (no warping); checked at plan build.
=============================================================================#

struct QnProfilePlan
    mesh     ::Any                  # identity of the mesh the plan was built for
    dz       ::Float64
    zedges   ::Vector{Float64}
    area     ::Float64              # Lx * Ly
    elem     ::Vector{Int32}        # element of each element/layer overlap
    layer    ::Vector{Int32}        # output layer of each overlap
    w        ::Matrix{Float64}      # ngl^3 × noverlaps: weights on connijk[e,i,j,k] (k outer, i inner)
end

const QN_PROFILE_PLAN = Ref{Union{Nothing, QnProfilePlan}}(nothing)

function _gauss_legendre(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), β))
    return F.values, 2 .* F.vectors[1, :] .^ 2
end

@inline function _lagrange_at(ξn, a, x)
    v = 1.0
    @inbounds for b in eachindex(ξn)
        b == a && continue
        v *= (x - ξn[b]) / (ξn[a] - ξn[b])
    end
    return v
end

function build_qn_profile_plan(params, dz)
    mesh  = params.mesh
    comm  = MPI.COMM_WORLD
    ngl   = mesh.ngl
    ω     = params.ω
    conn  = mesh.connijk
    x, y, z = mesh.x, mesh.y, mesh.z

    zmin  = MPI.Allreduce(minimum(z), MPI.MIN, comm)
    zmax  = MPI.Allreduce(maximum(z), MPI.MAX, comm)
    Lx    = MPI.Allreduce(maximum(x), MPI.MAX, comm) - MPI.Allreduce(minimum(x), MPI.MIN, comm)
    Ly    = MPI.Allreduce(maximum(y), MPI.MAX, comm) - MPI.Allreduce(minimum(y), MPI.MIN, comm)
    nz    = ceil(Int, (zmax - zmin) / dz - 1e-9)
    zedges = [min(zmin + (k-1)*dz, zmax) for k in 1:nz+1]

    xg, wg = _gauss_legendre(ngl)
    elem = Int32[]; layer = Int32[]; W = Float64[]
    idx(e, d, l) = d == 1 ? conn[e,l,1,1] : d == 2 ? conn[e,1,l,1] : conn[e,1,1,l]
    for e in 1:mesh.nelem
        # local direction of z, x, y and the 1D node coordinates along each
        ext(c, d) = abs(c[idx(e,d,ngl)] - c[idx(e,d,1)])
        dzv = argmax([ext(z,1), ext(z,2), ext(z,3)])
        dxv = argmax([ext(x,1), ext(x,2), ext(x,3)])
        dyv = 6 - dzv - dxv
        (dxv != dzv && dyv in 1:3 && dyv != dxv) || error("qn_profile: cannot identify the axes of element $e")
        zl = [z[idx(e,dzv,l)] for l in 1:ngl]
        zlo, zhi = extrema(zl)
        hx = maximum(x[conn[e,:,:,:]]) - minimum(x[conn[e,:,:,:]])
        hy = maximum(y[conn[e,:,:,:]]) - minimum(y[conn[e,:,:,:]])
        # box check: z depends only on the index along dzv
        for k in 1:ngl, j in 1:ngl, i in 1:ngl
            l = (i, j, k)[dzv]
            # fp32: the coordinate round-off at z ~ 25 km is ~3 mm, 750x the old 4 um
            # (1e-8 * 400 m) tolerance, so the undeformed-box test has to scale with eps(T).
            _ztol = max(1e-8 * (zhi - zlo), 64 * eps(eltype(z)) * max(abs(zhi), abs(zlo)))
            abs(z[conn[e,i,j,k]] - zl[l]) <= _ztol ||
                error("qn_profile: element $e is not an undeformed box (z varies horizontally)")
        end
        ζn = 2 .* (zl .- zlo) ./ (zhi - zlo) .- 1
        k1 = max(1,  floor(Int, (zlo - zmin) / dz + 1e-9) + 1)
        k2 = min(nz, ceil(Int,  (zhi - zmin) / dz - 1e-9))
        for kl in k1:k2
            a = max(zlo, zedges[kl]); b = min(zhi, zedges[kl+1])
            b - a > 1e-9 * dz || continue
            # vertical weights c_l = ∫_a^b ℓ_l(ζ(z)) dz by Gauss-Legendre on [a, b]
            c = zeros(ngl)
            for g in 1:ngl
                zq = (a + b) / 2 + (b - a) / 2 * xg[g]
                ζq = 2 * (zq - zlo) / (zhi - zlo) - 1
                for l in 1:ngl
                    c[l] += wg[g] * (b - a) / 2 * _lagrange_at(ζn, l, ζq)
                end
            end
            push!(elem, e); push!(layer, kl)
            for k in 1:ngl, j in 1:ngl, i in 1:ngl
                ijk = (i, j, k)
                hor = [ijk[d] for d in 1:3 if d != dzv]
                push!(W, ω[hor[1]] * ω[hor[2]] * (hx / 2) * (hy / 2) * c[ijk[dzv]])
            end
        end
    end
    return QnProfilePlan(mesh, Float64(dz), zedges, Lx * Ly, elem, layer, reshape(W, ngl^3, :))
end

# function barrier: params is not concretely typed, the loop must see concrete array types
function _qn_layer_sums!(s, elem, layer, w, field, conn, ngl)
    @inbounds for x in eachindex(elem)
        e = elem[x]; acc = 0.0; n = 0
        for k in 1:ngl, j in 1:ngl, i in 1:ngl
            n += 1
            acc += w[n,x] * field[conn[e,i,j,k]]
        end
        s[layer[x]] += acc
    end
    return s
end

"""
    qn_layer_means(params, field, dz) -> (zedges, means)

Horizontal and in-layer mean of the nodal `field` on layers of thickness `dz`
(collective; result on every rank). The plan is cached per mesh and dz.
"""
function qn_layer_means(params, field, dz)
    p = QN_PROFILE_PLAN[]
    if p === nothing || p.mesh !== params.mesh || p.dz != dz
        p = build_qn_profile_plan(params, dz)
        QN_PROFILE_PLAN[] = p
    end
    s = zeros(length(p.zedges) - 1)
    _qn_layer_sums!(s, p.elem, p.layer, p.w, field, params.mesh.connijk, Int(params.mesh.ngl))
    MPI.Allreduce!(s, MPI.SUM, MPI.COMM_WORLD)
    for k in eachindex(s)
        s[k] /= p.area * (p.zedges[k+1] - p.zedges[k])
    end
    return p.zedges, s
end

function write_qn_profile(params, t, inputs)
    # JEXPRESSO_DEV_STORAGE=1: mp.qn lives on the device; this profile is written
    # once per :qn_profile_interval (30 s), so one D2H here is free.
    qn = params.mp.qn isa Array ? params.mp.qn : Array(params.mp.qn)
    zedges, prof = qn_layer_means(params, qn, Float64(inputs[:qn_profile_dz]))
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 || return nothing
    fname = joinpath(inputs[:output_dir], "qn_profile.dat")
    newfile = !isfile(fname) || filesize(fname) == 0
    open(fname, "a") do io
        if newfile
            println(io, "# qn (qc+qi) horizontal and in-layer mean [kg/kg]; one row per time: t [s], then layers 1..", length(prof))
            println(io, "# z_bottom ", join(zedges[1:end-1], " "))
            println(io, "# z_top ", join(zedges[2:end], " "))
        end
        print(io, t)
        for v in prof
            print(io, " ", v)
        end
        println(io)
    end
    return nothing
end
