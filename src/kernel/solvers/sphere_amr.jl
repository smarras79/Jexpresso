# Each interface has two independently oriented half edges. Match the common
# vertex before applying the reference-element interpolation on [-1,0].
function _sphere_edges(mesh, model)
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    n = Int(mesh.ngl)
    packed = Int64[]
    start = isempty(mesh.el2gel) ? 0 : Int(first(mesh.el2gel)) - 1
    for face in model.ncf
        for fine in (true, false)
            (fine ? face.fine_owner : face.coarse_owner) == rank || continue
            e = (fine ? face.fine_gid : face.coarse_gid) - start
            f = fine ? face.fine_facet : face.parent_facet
            ids = _je_face_slice_2d(mesh.connijk, e, f, n)
            push!(packed, face.fine_gid, face.coarse_gid, fine, mesh.ad_lvl[e])
            append!(packed, mesh.ip2gip[ids])
        end
    end
    counts = MPI.Allgather([Int32(length(packed))], comm)
    sum(counts) == 0 && return Tuple{Vector{Int},Vector{Int}}[]
    table = reshape(MPI.Allgatherv(packed, counts, comm), n+4, :)
    halves = Dict{Tuple{Int,Int,Bool},Int}()
    for i in axes(table,2)
        halves[(table[1,i],table[2,i],Bool(table[3,i]))] = i
    end
    keys_fine = filter(last, collect(keys(halves)))
    sort!(keys_fine; by=k -> (table[4,halves[k]], k[1], k[2]))
    length(halves) == 2 * length(keys_fine) || error("Incomplete hanging edge table")
    return [(table[5:end,halves[(f,c,true)]], table[5:end,halves[(f,c,false)]])
            for (f,c,_) in keys_fine]
end

struct SphereConstraints{T}
    nodes::Vector{Tuple{Int,Int}}
    owned::Vector{Tuple{Int,Int}}
    rows::Vector{Tuple{Int,Vector{Int},Vector{T}}}
    values::Matrix{T}
    inverse::Vector{T}
end

function _sphere_constraints(mesh, edges, interp, mass::AbstractVector{T}, neqs) where T
    isempty(edges) && return nothing
    slots = Dict{Int,Int}()
    slot(g) = get!(slots, g, length(slots)+1)
    rows = Tuple{Int,Vector{Int},Vector{T}}[]
    dependent = Set{Int}()
    for (fine, coarse) in edges
        first(fine) in (first(coarse),last(coarse)) || reverse!(fine)
        first(fine) == first(coarse) || reverse!(coarse)
        first(fine) == first(coarse) || error("Hanging edges have no common endpoint")
        parents = slot.(coarse)
        for j in 2:length(fine)
            k = slot(fine[j])
            k in dependent && continue  # the two halves share a midpoint
            push!(dependent,k)
            push!(rows,(k,parents,T.(interp[j,:,2])))
        end
    end
    rank = MPI.Comm_rank(get_mpi_comm())
    nodes = [(ip,slots[g]) for (ip,g) in enumerate(mesh.ip2gip) if haskey(slots,g)]
    owned = filter(p -> mesh.gip2owner[first(p)] == rank, nodes)
    nc = SphereConstraints(nodes, owned, rows, zeros(T,length(slots),neqs), zeros(T,length(slots)))
    _sphere_collect!(nc, reshape(mass,:,1), 1)
    _sphere_fold!(nc, 1)
    for i in eachindex(nc.inverse)
        i in dependent && continue
        nc.values[i,1] > 0 || error("Nonpositive constrained shell mass")
        nc.inverse[i] = inv(nc.values[i,1])
    end
    return nc
end

# Gather only the interface nodes, once per global node after ordinary DSS.
function _sphere_collect!(nc, a, m)
    buf = view(nc.values,:,1:m)
    fill!(buf,0)
    for (ip,k) in nc.owned, j in 1:m
        buf[k,j] = a[ip,j]
    end
    MPI.Allreduce!(buf, MPI.SUM, get_mpi_comm())
end

function _sphere_fold!(nc, m)
    for (k,parents,w) in Iterators.reverse(nc.rows), j in 1:m
        for i in eachindex(parents)
            nc.values[parents[i],j] += w[i]*nc.values[k,j]
        end
    end
end

function _sphere_scatter!(a, nc, m)
    for (k,parents,w) in nc.rows, j in 1:m
        v = zero(eltype(a))
        for i in eachindex(parents)
            v += w[i]*nc.values[parents[i],j]
        end
        nc.values[k,j] = v
    end
    for (ip,k) in nc.nodes, j in 1:m
        a[ip,j] = nc.values[k,j]
    end
end

function _sphere_conform!(a, nc, m)
    nc === nothing && return
    _sphere_collect!(nc, a, m)
    _sphere_scatter!(a, nc, m)
end

# Constrain the independent coast endpoints before interpolating momentum.
function _sphere_conform_state!(u, sp, mesh, project)
    sp.nc === nothing && return
    _sphere_conform!(u, sp.nc, sp.neqs)
    project && project_momentum_to_sphere!(u, mesh; ivar=2)
    return
end

# Restrict the root's Gordon-Hall correction in reference space. Only
# boundary trees have nonzero corrections, and their owners can change.
function _sphere_root_blend!(δ, on_curve, mesh, model, ξ, opts, comm)
    roots = opts[:_sphere_root_blend]
    if roots === nothing
        part = Dict{Int,NTuple{3,Matrix{Float64}}}()
        for (e,c) in enumerate(model.local_cells)
            ids = view(mesh.connijk,e,:,:,1)
            any(ip -> on_curve[ip], ids) || continue
            part[Int(c.tree)] = ntuple(d -> δ[d][ids], 3)
        end
        pieces = MPI.gather(part, comm)
        allroots = MPI.Comm_rank(comm) == 0 ? merge(pieces...) : nothing
        opts[:_sphere_root_blend] = MPI.bcast(allroots, 0, comm)
        return
    end
    weights = barycentric_weights(ξ)
    L = Float64(JeGeom.cell_length(0))
    for (e,c) in enumerate(model.local_cells)
        c.level == 0 && continue
        data = get(roots, Int(c.tree), nothing)
        data === nothing && continue
        # Tensor i follows tree y and tensor j follows reversed tree x.
        h = JeGeom.cell_length(c.level)/L
        u = (2.0*c.x[2]/L - 1 + h) .+ h .* ξ
        v = (1 - 2.0*c.x[1]/L - h) .+ h .* ξ
        U = build_interpolation(ξ, u, weights)
        V = build_interpolation(ξ, v, weights)
        for d in 1:3
            child = U * data[d] * transpose(V)
            for j in eachindex(ξ), i in eachindex(ξ)
                ip = mesh.connijk[e,i,j,1]
                on_curve[ip] || (δ[d][ip] = child[i,j])
            end
        end
    end
end

function _sphere_mesh(inputs, nparts, distribute, directory)
    restarting = inputs[:lamr] && get(inputs, :lrestart_sphere_vtk, false)
    if (inputs[:lamr] || inputs[:linitial_refine]) && haskey(inputs, :exact_geometry)
        inputs[:_sphere_root_blend] = nothing
        if restarting || inputs[:linitial_refine]
            roots = copy(inputs)
            roots[:ladapt] = true
            roots[:linitial_refine] = roots[:lpreadapt] = false
            mod_mesh_mesh_driver(roots, nparts, distribute)
            inputs[:_sphere_root_blend] = roots[:_sphere_root_blend]
        end
    end
    if restarting
        i = inputs[:restart_sphere_iout]
        stem = i == 0 ? "sphere_grid_ho" : @sprintf("sphere_%04d", i)
        path = joinpath(get(inputs, :restart_sphere_input_dir, directory), stem * ".p4est")
        comm = get_mpi_comm()
        MPI.Allreduce(Int(isfile(path)), MPI.MIN, comm) == 1 || error("Missing shell forest $path")
        model = jegeom_forest_load(inputs, path, nparts, MPI.Comm_rank(comm))
        mesh, model, _ = mod_mesh_mesh_driver(inputs, nparts, distribute,
                                               TInt[], model, nothing, nothing, nothing, nothing)
        return mesh, model
    end
    return mod_mesh_mesh_driver(inputs, nparts, distribute)
end

function _sphere_amr_params(mesh, model, met, opts, interp, neqs)
    edges = _sphere_edges(mesh, model)
    nc = _sphere_constraints(mesh, edges, interp, met.M, neqs)
    return build_sphere_params(mesh, met, opts; neqs, nc)
end

function _sphere_adapt(mesh, model, met, sp, q, opts, nparts, distribute, interp, proj)
    comm = get_mpi_comm()
    verbose = MPI.Comm_rank(comm) == 0
    flags = zeros(TInt, mesh.nelem)
    user_sphere_adapt_flags!(flags, mesh, q, opts, opts[:tinit])
    valid = all(i -> flags[i] == nothing_flag ||
                     (flags[i] == refine_flag && mesh.ad_lvl[i] < opts[:amr_max_level]) ||
                     (flags[i] == coarsen_flag && mesh.ad_lvl[i] > 0), eachindex(flags))
    MPI.Allreduce(Int(valid), MPI.MIN, comm) == 1 || error("Invalid shell refinement request")
    if MPI.Allreduce(count(!iszero,flags), MPI.SUM, comm) == 0
        return mesh, met, sp, q
    end

    delete!(opts, :_sphere_jacc_cache)
    hist = get(opts, :_sphere_dsgs_history, nothing)
    fields = hcat(q.qn[:,1:4], q.qe[:,1:4])
    hist === nothing || (fields = hcat(fields, hist.qnm1, hist.qnm2))
    old_mass = first(sphere_diagnostics(q.qn, mesh, met))
    next, _, mapped = mod_mesh_mesh_driver(opts, nparts, distribute, flags, model, mesh,
                                           interp, proj, fields)
    metrics = build_sphere_metrics(next, opts; verbose=false)
    if get(opts, :lcheck_grid, true)
        ok = check_sphere_metrics(next, metrics; verbose=false,
                                  reference_area=get(opts, :sphere_area, nothing))
        !ok && get(opts, :lstop_on_bad_grid, true) && error("Bad adapted shell metrics")
    end
    params = _sphere_amr_params(next, model, metrics, opts, interp, q.neqs)
    state = define_q(next.SD, next.nelem, next.npoin, next.ngl, q.qvars, eltype(q.qn),
                     opts[:backend]; neqs=q.neqs, qoutvars=q.qoutvars)
    walls = build_sphere_walls(next, opts; verbose=false, metrics=metrics)
    for i in 1:4:size(mapped,2)
        level = view(mapped,:,i:i+3)
        project = get(opts, :llagrange_projection, true)
        project && project_momentum_to_sphere!(level, next; ivar=2)
        apply_sphere_walls!(level, walls; ivar=2)
        _sphere_conform_state!(level, params, next, project)
    end
    state.qn[:,1:4] .= view(mapped,:,1:4)
    state.qe[:,1:4] .= view(mapped,:,5:8)
    if hist !== nothing
        opts[:_sphere_dsgs_history] = (qnm1=mapped[:,9:12], qnm2=mapped[:,13:16],
                                       nhist=hist.nhist, h=hist.h)
    end

    # Changing curved quadrature changes the integrated layer volume slightly.
    if get(opts, :swe_conserve_volume, false)
        new_mass = first(sphere_diagnostics(state.qn, next, metrics))
        new_mass > 0 || error("Nonpositive volume after sphere AMR")
        state.qn[:,1] .*= old_mass/new_mass
    end
    if verbose
        n = params.nc === nothing ? 0 : length(params.nc.rows)
        println(" # Shell AMR t=$(opts[:tinit]): $(mesh.gnelem) -> $(next.gnelem) elements, $n hanging nodes")
        flush(stdout)
    end
    return next, metrics, params, state
end

function sphere_amr_loop!(mesh, model, met, q, inputs, directory, nparts, distribute, run_start)
    get(inputs, :lcfl_dt, true) && error("Shell AMR requires :lcfl_dt => false")
    get(inputs, :lpod, false) && error("POD snapshots require a fixed shell mesh")
    get(inputs, :lsphere_forcing, false) && error("Stochastic shell forcing requires a fixed mesh")
    isdefined(@__MODULE__, :user_sphere_adapt_flags!) ||
        error("Define user_sphere_adapt_flags!(flags, mesh, q, inputs, t) for this shell case")
    opts = copy(inputs)
    t = Float64(opts[:tinit])
    stop = Float64(opts[:tend])
    dt = Float64(opts[:Δt])
    isfinite(dt) && dt > 0 || error("Shell AMR needs a finite positive :Δt")
    steps = round(Int, (stop-t)/dt)
    steps >= 0 && isapprox(steps*dt, stop-t) || error("Shell AMR requires whole time steps")
    steps <= get(opts, :max_steps, 500_000) || error("Shell AMR exceeds :max_steps")
    delay = opts[:amr_start_time]/dt
    delay >= 0 && isapprox(delay,round(delay)) || error("Use a whole-step :amr_start_time")
    isinteger(opts[:amr_freq]) || error("Shell AMR requires an integer :amr_freq")
    opts[:lrestart_amr] = get(inputs, :lrestart_sphere_vtk, false)
    window = _initial_time_window(opts, Float64, run_start)
    opts[:lrestart_amr] = false
    opts[:_sphere_forest] = model.forest
    nout = get(opts, :ndiagnostics_outputs, 10)
    opts[:_sphere_outdt] = nout > 0 ? (stop-t)/nout : Inf
    interp, proj = build_projection_1d(met.ξ)
    sp = _sphere_amr_params(mesh, model, met, opts, interp, q.neqs)
    adapt = window.adapt_now
    target = last(window.tspan)
    verbose = MPI.Comm_rank(get_mpi_comm()) == 0
    # Checkpoints at a window boundary always precede that boundary's AMR pass.
    if adapt && get(opts, :lwrite_initial, true)
        ζ = zeros(eltype(q.qn), mesh.npoin)
        sphere_relative_vorticity!(ζ, q.qn, mesh, met, sp)
        _sphere_write!(q, mesh, opts, directory, 0, t, opts[:SOL_VARS_TYPE]; verbose,
                       dsgs=get(opts, :_sphere_dsgs_history, nothing), extra=("vorticity" => ζ,))
        opts[:lwrite_initial] = false
    end
    while t < stop
        if adapt
            mesh, met, sp, q = _sphere_adapt(mesh, model, met, sp, q, opts,
                                              nparts, distribute, interp, proj)
        end
        opts[:tend] = target
        t = sphere_time_loop!(mesh, met, sp, q, opts, directory; verbose)
        opts[:lwrite_initial] = false
        opts[:tinit] = t
        target = min(stop, t + opts[:amr_freq]*dt)
        adapt = true
    end
    return mesh, q, t
end
