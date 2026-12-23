# Host metadata and device storage are reused until the mesh changes.
struct St_sphere_jacc{H,C}
    host::H
    cache::C
end

function _sphere_bind_device!()
    backend = JACC.default_backend()
    backend isa KernelAbstractions.GPU ||
        error("Set JACC's default_backend to cuda and import CUDA before running the shell.")
    comm = get_mpi_comm()
    node = MPI.Comm_split_type(comm, MPI.COMM_TYPE_SHARED, MPI.Comm_rank(comm))
    id = MPI.Comm_rank(node) + 1
    count = MPI.Comm_size(node)
    MPI.free(node)
    available = KernelAbstractions.ndevices(backend)
    MPI.Allreduce(available >= count, MPI.LAND, comm) ||
        error("The shell needs one visible GPU per local MPI rank.")
    # CUDA.jl 5.8 implements the one-based KA selector for Int32.
    KernelAbstractions.device!(backend, Int32(id))
    KernelAbstractions.device(backend) == id || error("JACC device selection failed")
    println(" # JACC shell rank=$(MPI.Comm_rank(comm)) device=$id backend=$backend")
    return nothing
end

_sphere_upload(a) = copyto!(JACC.zeros(eltype(a), size(a)...), a)

# Each launch spec caches its grid size. Kernels on the same stream run in order.
_sphere_launch(threads=128) = JACC.launch_spec(; threads, shmem_size=0, sync=false)

function _sphere_jacc_reductions(T, n)
    lanes = min(32768, n)
    rows = min(1024, n)
    return (; work=JACC.zeros(T, lanes, 5), partial=JACC.zeros(T, rows, 6),
            host=zeros(T, rows, 6), first=_sphere_launch(), fold=_sphere_launch(64))
end

# Restrict the existing MPI assembler to shared rows, retaining the owner order.
function _sphere_jacc_exchange(dss, n, T)
    dss === nothing && return nothing
    ids = sort!(unique(vcat(dss.send_i..., dss.recv_idx_buffers..., dss.recvback_idx_buffers...)))
    isempty(ids) && return nothing
    slots = zeros(Int, n)
    slots[ids] = eachindex(ids)
    compact(v) = [slots[rows] for rows in v]
    cache = AssemblerCache(dss.comm, dss.rank_sz, compact(dss.recv_idx_buffers),
                           compact(dss.recvback_idx_buffers), compact(dss.send_i),
                           dss.send_data_buffers, dss.recv_data_buffers,
                           dss.send_data_sizes, dss.recv_data_sizes,
                           dss.active_send_ranks, dss.active_recv_ranks,
                           dss.requests, dss.requests_back)
    return (; ids = _sphere_upload(ids), buf = JACC.zeros(T, length(ids), 4),
            host = zeros(T, length(ids), 4), cache, launch = _sphere_launch())
end

# A row reads only previously resolved levels. Keep the CPU summation order
# within each destination and use the opposite level order for the transpose.
function _sphere_interface_levels(rows, depth)
    function level(d)
        dst = findall(k -> depth[k] == d && !isempty(rows[k]), eachindex(rows))
        ptr = Int[1]
        src = Int[]
        weights = Float64[]
        for k in dst
            for (id, w) in rows[k]
                push!(src, id)
                push!(weights, w)
            end
            push!(ptr, length(src)+1)
        end
        return (; data=map(_sphere_upload, (dst, ptr, src, weights)), launch=_sphere_launch())
    end
    return [level(d) for d in sort!(unique(depth[findall(!isempty, rows)]))]
end

function _sphere_jacc_constraints(nc)
    nc === nothing && return nothing
    comm = get_mpi_comm()
    n = length(nc.inverse)
    owner = fill(-1, n)
    source = zeros(Int, n)
    for (ip,k) in nc.owned
        owner[k] = MPI.Comm_rank(comm)
        source[k] = ip
    end
    MPI.Allreduce!(owner, MPI.MAX, comm)
    all(>=(0), owner) || error("Missing owner for a shell interface node")

    # Close local interpolation stencils towards the coarse side, then include
    # fine residuals needed by the transpose, even across a partition boundary.
    interpolate = falses(n)
    for (_,k) in nc.nodes
        interpolate[k] = true
    end
    for (k,parents,_) in Iterators.reverse(nc.rows)
        interpolate[k] && (interpolate[parents] .= true)
    end
    needed = copy(interpolate)
    depth = zeros(Int, n)
    for (k,parents,_) in nc.rows
        any(p -> needed[p], parents) && (needed[k] = true)
        depth[k] = 1 + maximum(p -> depth[p], parents)
    end
    ids = findall(needed)
    count = length(ids)
    dss = MPI.Comm_size(comm) == 1 ? nothing :
          setup_assembler(NSD_2D(), nc.values, ids, owner[ids])
    isempty(ids) && return nothing
    slot = zeros(Int, n)
    slot[ids] = eachindex(ids)
    forward = [Tuple{Int,Float64}[] for _ in ids]
    transpose = [Tuple{Int,Float64}[] for _ in ids]
    for (k,parents,w) in nc.rows
        interpolate[k] || continue
        for (p,weight) in zip(parents,w)
            push!(forward[slot[k]], (slot[p],weight))
        end
    end
    for (k,parents,w) in Iterators.reverse(nc.rows)
        for (p,weight) in zip(parents,w)
            needed[p] && push!(transpose[slot[p]], (slot[k],weight))
        end
    end
    levels = depth[ids]
    return (; gather=_sphere_launch(), scatter=_sphere_launch(),
            source=_sphere_upload(source[ids]), values=JACC.zeros(Float64, count, 4),
            inverse=_sphere_upload(nc.inverse[ids]), exchange=_sphere_jacc_exchange(dss, count, Float64),
            nodes=_sphere_upload(first.(nc.nodes)), slots=_sphere_upload([slot[k] for (_,k) in nc.nodes]),
            fold=reverse(_sphere_interface_levels(transpose, levels)),
            interp=_sphere_interface_levels(forward, levels))
end

function _sphere_interface_apply!(values, levels, add)
    for level in levels
        JACC.parallel_for(level.launch, length(first(level.data)), _sphere_interface_rows!,
                          values, level.data..., add)
    end
    return nothing
end

function _sphere_jacc_constrain!(a, c, residual)
    nc = c.nc
    if nc !== nothing
        JACC.parallel_for(nc.gather, length(nc.source), _sphere_interface_gather!,
                          nc.values, a, nc.source)
        _sphere_jacc_exchange!(nc.values, nc.exchange)
        if residual
            _sphere_interface_apply!(nc.values, nc.fold, true)
            JACC.parallel_for(nc.gather, length(nc.source), _sphere_mass_scale!, nc.values, nc.inverse)
        end
        _sphere_interface_apply!(nc.values, nc.interp, false)
    end
    residual && JACC.parallel_for(c.nodes, c.n, _sphere_mass_scale!, a, c.invmass)
    if nc !== nothing
        JACC.parallel_for(nc.scatter, length(nc.nodes), _sphere_interface_scatter!,
                          a, nc.values, nc.nodes, nc.slots)
    end
    return nothing
end

function _sphere_jacc_setup(p, u, inputs)
    get(inputs, :case, "") == "north_atlantic_reduced_gravity" ||
        error("The JACC shell path currently supports NorthAtlanticReducedGravity20S75N.")
    p.dsgs !== nothing && p.seasonal_wind !== nothing && p.wetdry !== nothing &&
        p.walls !== nothing && !p.sp.lfilter && p.forcing === nothing && !p.sp.lsrcder &&
        p.SVT isa TOTAL && !p.dsgs.lelement && p.wetdry.umax == 0 ||
        error("Use the North Atlantic DynSGS, seasonal wind, walls and wet/dry settings with no filter or speed cap.")
    mesh, mt, ds = p.mesh, p.metrics, p.dsgs
    saved = get(inputs, :_sphere_jacc_cache, nothing)
    if saved !== nothing && saved.sp === p.sp
        c = saved.cache
        copyto!(saved.u, u)
        copyto!(c.qn, ds.qn)
        copyto!(c.qnm1, ds.qnm1)
        copyto!(c.qnm2, ds.qnm2)
        return saved.u, St_sphere_jacc(p, c)
    end
    _sphere_bind_device!()
    n, ne, ng = Int(mesh.npoin), Int(mesh.nelem), Int(mesh.ngl)
    dims = (ne, ng, ng)
    T = eltype(u)
    T === Float64 && size(u) == (n, 5) || error("Expected four FP64 variables and a spare column.")
    geom = map(_sphere_upload, (mt.dξdx, mt.dξdy, mt.dξdz, mt.dηdx, mt.dηdy, mt.dηdz))
    p2e = map(_sphere_upload, _jacc_build_p2e(mesh.connijk, n, ne, ng))
    work() = JACC.zeros(T, dims..., 4)
    c = (; n, ne, ng, dims, geom, p2e,
         nodes = _sphere_launch(), elements = _sphere_launch(0),
         crd = _sphere_upload(mesh.coords), conn = _sphere_upload(mesh.connijk),
         qe = _sphere_upload(p.qe), owner = _sphere_upload(mesh.gip2owner),
         Je = _sphere_upload(mt.Je), ω = _sphere_upload(mt.ω), dψ = _sphere_upload(mt.dψ),
         mass = _sphere_upload(mt.M), invmass = _sphere_upload(mt.Minv),
         exchange = _sphere_jacc_exchange(p.sp.dss, n, T),
         nc = _sphere_jacc_constraints(p.sp.nc), constrained = p.sp.nc !== nothing,
         flux = JACC.zeros(T, dims..., 12), source = work(), gξ = work(), gη = work(),
         elem = work(), correction = JACC.zeros(T, n, 4), μ = _sphere_upload(p.sp.μ),
         wind = _sphere_upload(p.seasonal_wind.tau_cartesian), fnod = JACC.zeros(T, n, 4),
         qn = _sphere_upload(ds.qn), qnm1 = _sphere_upload(ds.qnm1), qnm2 = _sphere_upload(ds.qnm2),
         ν = _sphere_upload(ds.ν), Δ = _sphere_upload(ds.Δ), cap = _sphere_upload(ds.μstab),
         xhat = _sphere_upload(ds.xhat), wn = _sphere_upload(ds.wn), corner = _sphere_upload(ds.corner),
         reductions = _sphere_jacc_reductions(T, n), sums = zeros(T, 6))
    state = _sphere_upload(u)
    if haskey(inputs, :_sphere_forest)
        inputs[:_sphere_jacc_cache] = (; sp=p.sp, cache=c, u=state)
    end
    return state, St_sphere_jacc(p, c)
end

function _sphere_jacc_exchange!(a, x)
    if x !== nothing
        JACC.parallel_for(x.launch, length(x.ids), _sphere_pack!, x.buf, a, x.ids)
        JACC.synchronize()
        copyto!(x.host, x.buf)
        assemble_mpi!(x.host, x.cache)
        copyto!(x.buf, x.host)
        JACC.parallel_for(x.launch, length(x.ids), _sphere_unpack!, x.buf, a, x.ids)
    end
    return nothing
end

function _sphere_jacc_dss!(a, c)
    JACC.parallel_for(c.nodes, c.n, _jacc_sphere_dss!, c.elem, a, c.p2e..., 4)
    _sphere_jacc_exchange!(a, c.exchange)
    _sphere_jacc_constrain!(a, c, true)
    return nothing
end

function _sphere_partials!(c, kernel, ops, args...)
    r = c.reductions
    if ops === nothing
        # Keep the original domain mean summation order for DynSGS.
        JACC.parallel_for(r.fold, size(r.partial,1), kernel, r.partial, args...)
    else
        JACC.parallel_for(r.first, size(r.work,1), kernel, r.work, args...)
        JACC.parallel_for(r.fold, size(r.partial,1), _sphere_fold_partials!, r.partial, r.work, ops)
    end
    JACC.synchronize()
    copyto!(r.host, r.partial)
    return r.host
end

function _sphere_jacc_norms!(ds, u, c)
    comm = get_mpi_comm()
    part = _sphere_partials!(c, _sphere_partial_means!, nothing,
                              u, c.qe, c.mass, c.owner, ds.rank)
    for j in 1:6
        c.sums[j] = sum(@view part[:,j])
    end
    ds.lglobal && MPI.Allreduce!(c.sums, MPI.SUM, comm)
    W, h, dh, x, y, z = c.sums
    invW = inv(max(W, floatmin(eltype(u))))
    part = _sphere_partials!(c, _sphere_partial_spreads!, (max, max),
                              u, c.qe, dh*invW, x*invW, y*invW, z*invW)
    spreads = view(c.sums, 1:2)
    spreads[1] = maximum(@view part[:,1])
    spreads[2] = maximum(@view part[:,2])
    ds.lglobal && MPI.Allreduce!(spreads, MPI.MAX, comm)
    _sphere_dsgs_denominators!(ds, h*invW, spreads[1], spreads[2])
end

function _sphere_jacc_sgs!(ds, u, c)
    _sphere_jacc_norms!(ds, u, c)
    data = (; ds.nhist, ds.hold, ds.h, ds.φwet, ds.C1, ds.Cmax, ds.Cmin, ds.cutoff,
            c.qnm1, c.qnm2, c.Δ, c.fnod, c.xhat, c.wn, c.corner)
    a = _sphere_partials!(c, _sphere_partial_sgs!, (max, max, +, +, +),
                          u, c.conn, c.ng, data, c.elem,
                          c.ν, c.cap, ds.nφ, ds.nm)
    ds.νmax = max(ds.νmax, maximum(@view a[:,1]))
    ds.rmax = max(ds.rmax, maximum(@view a[:,2]))
    ds.νsum += sum(@view a[:,3])
    ds.ncap += Int(sum(@view a[:,4]))
    ds.nstab += Int(sum(@view a[:,5]))
    ds.nel += c.ne
    _dsgs_record!(ds.rmax, ds.νmax)
    ds.due = false
    return nothing
end

function _sphere_jacc_wind!(a, u, w, t, c)
    m0, m1, α = seasonal_wind_month_weights(t, w.month_seconds, w.time_origin)
    JACC.parallel_for(c.nodes, c.n, _sphere_wind_node!, a, u, c.wind, m0, m1, α, 1-α,
                      w.gprime/w.density, w.gprime, w.hmin, w.wet_depth,
                      w.dry_relaxation, w.wet_depth > w.hmin)
    return nothing
end

function _sphere_ode_rhs!(du, u, p::St_sphere_jacc, t)
    c, ds, wind = p.cache, p.host.dsgs, p.host.seasonal_wind
    fill!(du, zero(eltype(du)))
    JACC.parallel_for(c.elements, c.dims, _jacc_sphere_volume!, u, c.qe, c.crd, c.conn,
                      c.flux, c.source, 4, nothing, false)
    JACC.parallel_for(c.elements, c.dims, _jacc_sphere_divergence!, c.flux, c.source,
                      c.geom..., c.dψ, c.elem, c.ng, 4)
    if ds.due
        fill!(c.fnod, zero(eltype(u)))
        _sphere_jacc_wind!(c.fnod, u, wind, t, c)
        _sphere_jacc_sgs!(ds, u, c)
    end
    JACC.parallel_for(c.elements, c.dims, _jacc_sphere_visc_grad!, u, c.conn, c.geom...,
                      c.Je, c.dψ, c.ω, c.gξ, c.gη, c.μ, c.ν, c.ng, 4)
    JACC.parallel_for(c.elements, c.dims, _jacc_sphere_residual!, c.elem, c.gξ, c.gη,
                      c.Je, c.dψ, c.ω, c.ng, 4)
    _sphere_jacc_dss!(du, c)
    _sphere_jacc_wind!(du, u, wind, t, c)
    return nothing
end

function _sphere_stage_limiter!(u, integrator, p::St_sphere_jacc, t)
    c, host = p.cache, p.host
    w = host.wetdry
    comm = get_mpi_comm()
    correct = false
    if w.conservative
        a = _sphere_partials!(c, _sphere_partial_limiter!, (+, +, min, min),
                              c.elem, u, c.conn, c.ω, c.Je, c.ng, w.phimin, w.froude)
        nlim = Int(sum(@view a[:,1]))
        w.limited_elems += nlim
        w.failed_elems += Int(sum(@view a[:,2]))
        w.theta_h_min = min(w.theta_h_min, minimum(@view a[:,3]))
        w.theta_u_min = min(w.theta_u_min, minimum(@view a[:,4]))
        correct = MPI.Allreduce(nlim, MPI.SUM, comm) > 0
        correct && _sphere_jacc_dss!(c.correction, c)
    end
    a = _sphere_partials!(c, _sphere_partial_floor!, (min, +, +, +),
                          u, c.correction, correct,
                          c.mass, c.owner, host.dsgs.rank, w.phimin)
    lowest = MPI.Allreduce(minimum(@view a[:,1]), MPI.MIN, comm)
    w.min_h_before = min(w.min_h_before, lowest/w.g)
    scale = one(eltype(u))
    if lowest < w.phimin
        deficit = MPI.Allreduce(sum(@view a[:,2]), MPI.SUM, comm)
        excess = MPI.Allreduce(sum(@view a[:,3]), MPI.SUM, comm)
        if w.conserve_volume
            deficit <= excess || error("Wet/dry floor cannot conserve volume: dry deficit exceeds wet reserve")
            scale -= deficit/excess
        end
        w.corrected_nodes += Int(sum(@view a[:,4]))
        w.volume_redistributed += deficit/w.g
    end
    a = _sphere_partials!(c, _sphere_partial_project!, (max, max),
                          u, c.crd, c.wn, c.corner,
                          w.phimin, scale, lowest < w.phimin, host.lproject)
    host.driftmax[] = max(host.driftmax[], maximum(@view a[:,1]))
    host.walls.removed[] = max(host.walls.removed[], maximum(@view a[:,2]))
    if c.constrained
        _sphere_jacc_constrain!(u, c, false)
        host.lproject && JACC.parallel_for(c.nodes, c.n, _sphere_reproject!, u, c.crd)
    end
    return nothing
end

function _sphere_step_limiter!(u, integrator, p::St_sphere_jacc, t)
    _sphere_stage_limiter!(u, integrator, p, t)
    c, ds = p.cache, p.host.dsgs
    JACC.parallel_for(c.nodes, c.n, _sphere_history_node!, u, c.qn, c.qnm1, c.qnm2)
    ds.nhist = min(ds.nhist + 1, 1000)
    ds.due = true
    return nothing
end

function _sphere_monitor_state!(mon, u, p::St_sphere_jacc)
    c, ds = p.cache, mon.dsgs
    JACC.synchronize()
    copyto!(mon.q.qn, u)
    copyto!(ds.qnm1, c.qnm1)
    copyto!(ds.qnm2, c.qnm2)
    copyto!(ds.ν, c.ν)
    return mon.q.qn
end
