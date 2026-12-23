# Save conservative fields independently of the case's plotted variables.
# DynSGS history is deliberately reinitialized by params_setup on restart.
function write_shallow_water_vtk_restart_data!(vtk, state, reference, mesh, inputs)
    get(inputs, :parsed_equations, "") == "ShallowWater" || return nothing
    size(reference, 2) >= 3 && length(state) == 3mesh.npoin || return nothing
    for (ivar, name) in enumerate(("H", "Hu", "Hv"))
        offset = (ivar - 1) * mesh.npoin
        vtk["restart_" * name, VTKPointData()] = @view state[offset+1:offset+mesh.npoin]
        vtk["restart_reference_" * name, VTKPointData()] = @view reference[:, ivar]
    end
    vtk["restart_nparts", VTKFieldData()] = Float64(mesh.nparts)
    return nothing
end

"""
Restore a 2D shallow-water snapshot from the latest PVD entry or the explicitly
selected :restart_vtk_iout. New snapshots carry conservative and reference
fields; older ReducedGravity snapshots use their H/Hu/Hv arrays and the normal
lake-at-rest reference from initialize. DynSGS history is never loaded.
"""
function read_shallow_water_vtk_restart!(q, mesh, inputs; output_dir="")
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    directory = get(inputs, :restart_vtk_input_dir, output_dir)
    iout = get(inputs, :restart_vtk_iout, -1)
    pvd_time = NaN
    if iout < 0
        last = rank == 0 ? read_pvd_last_entry(joinpath(directory, "simulation.pvd")) : (NaN, -1)
        pvd_time, iout = MPI.bcast(last, 0, comm)
    end
    nparts = MPI.Comm_size(comm)
    part = lpad(rank + 1, ndigits(nparts), '0')
    path = joinpath(directory, "iter_$(iout)", "iter_$(iout)_$(part).vtu")
    # Older files have no rank metadata; their PVTU piece count still records
    # the partitioning, including when local point counts happen to match.
    pvtu = joinpath(directory, "iter_$(iout).pvtu")
    pieces = length(collect(eachmatch(r"<Piece\s+Source=", read(pvtu, String))))
    pieces == nparts || error("Shallow-water VTK restart requires the same MPI rank count (saved $pieces, current $nparts).")
    names = ["H", "Hu", "Hv", "__coords__"]
    append!(names, ["restart_" * name for name in ("H", "Hu", "Hv")])
    append!(names, ["restart_reference_" * name for name in ("H", "Hu", "Hv")])
    data, npoin = read_vtu_point_data(path, names)
    npoin == mesh.npoin || error("Shallow-water VTK restart requires the same mesh and polynomial order (saved $npoin points, current $(mesh.npoin)).")
    metadata, _ = read_vtu_point_data(path, ["TimeValue", "restart_nparts"]; field_data=true)
    if haskey(metadata, "restart_nparts")
        only(metadata["restart_nparts"]) == nparts || error("Shallow-water VTK restart rank count differs.")
    end
    time = haskey(metadata, "TimeValue") ? only(metadata["TimeValue"]) : pvd_time
    isfinite(time) || error("VTK snapshot has no TimeValue; select it through simulation.pvd to recover the restart time.")
    ipmap = vtk_to_mesh_ipmap(data["__coords__"], view(mesh.coords, 1, :),
                             view(mesh.coords, 2, :), zeros(mesh.npoin))
    conservative = all(haskey(data, "restart_" * name) for name in ("H", "Hu", "Hv"))
    references = all(haskey(data, "restart_reference_" * name) for name in ("H", "Hu", "Hv"))
    for (ivar, name) in enumerate(("H", "Hu", "Hv"))
        key = conservative ? "restart_" * name : name
        haskey(data, key) || error("Shallow-water VTK snapshot is missing conservative field $name.")
        copyto!(view(q.qn, :, ivar), data[key][ipmap])
        if references
            copyto!(view(q.qe, :, ivar), data["restart_reference_" * name][ipmap])
        end
    end
    inputs[:tinit] = time
    inputs[:restart_vtk_iout] = iout
    rank == 0 && @printf(" # Shallow-water VTK restart: iter_%d at t=%.6g s (%.2f %s) (DynSGS history reinitialized)\n", iout, time, time_unit(time)...)
    return nothing
end

const _sphere_state_names = ["phi", "phiu", "phiv", "phiw"]
const _sphere_history_names = ["dsgs_$(lag)_$name" for lag in ("qnm1", "qnm2") for name in _sphere_state_names]

function _write_sphere_history!(vtk, ds)
    vtk["dsgs_nhist", VTKFieldData()] = Float64(ds.nhist)
    vtk["dsgs_dt", VTKFieldData()] = Float64(ds.h)
    for (k, name) in enumerate(_sphere_history_names)
        state = k <= 4 ? ds.qnm1 : ds.qnm2
        vtk[name, VTKPointData()] = Float64.(view(state, :, mod1(k, 4)))
    end
end

function _sphere_pieces(directory, iout)
    stem = iout == 0 ? "sphere_grid_ho" : @sprintf("sphere_%04d", iout)
    path = joinpath(directory, stem)
    if isfile(path * ".pvtu")
        manifest = read(path * ".pvtu", String)
        files = [joinpath(directory, m[1]) for m in eachmatch(r"<Piece\s+Source=\"([^\"]+)\"", manifest)]
        !isempty(files) && allunique(files) || error("Invalid piece list in $path.pvtu")
        return files
    end
    isfile(path * ".vtu") || error("Spherical snapshot not found: $path")
    return [path * ".vtu"]
end

function _sphere_metadata(file, saved, inputs)
    names = ["TimeValue", "restart_nparts", "restart_nop", "dsgs_nhist", "dsgs_dt"]
    fields, _ = read_vtu_point_data(file, names; field_data=true)
    getval(k, default) = haskey(fields, k) ? only(fields[k]) : default
    if haskey(fields, "restart_nop")
        all(k -> haskey(fields, k), ("TimeValue", "restart_nparts")) ||
            error("Incomplete spherical checkpoint metadata in $file")
        only(fields["restart_nop"]) > 0 || error("Invalid spectral order in $file")
    end
    getval("restart_nparts", saved) == saved || error("Wrong number of saved pieces in $file")
    time = getval("TimeValue", Float64(get(inputs, :restart_sphere_time, NaN)))
    isfinite(time) || error("Missing time in $file. Set :restart_sphere_time for legacy files.")
    nop = Int(getval("restart_nop", 0))
    nhist = Int(getval("dsgs_nhist", 0))
    dt = getval("dsgs_dt", 0.0)
    if haskey(fields, "dsgs_nhist") || haskey(fields, "dsgs_dt")
        1 <= nhist <= 1000 && isfinite(dt) && dt > 0 && nop > 0 ||
            error("Invalid DynSGS history metadata in $file")
    end
    return (; time, nop, nhist, dt)
end

# The fixed Gmsh partition can own disjoint ranges of global elements.
# Scan each saved piece once, then read fields only from overlapping pieces.
function _sphere_layout(files, mesh, inputs, meta, comm)
    rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm)
    stride = meta.nop^2
    layout = zeros(Int, 2, mesh.gnelem)
    total = _amr_read_checked(comm) do
        meta.nop == mesh.ngl - 1 || error("Spherical restart polynomial order differs")
        n = 0
        for part in rank+1:np:length(files)
            file = files[part]
            _sphere_metadata(file, length(files), inputs) == meta ||
                error("Inconsistent spherical checkpoint metadata in $file")
            cells, nc = read_vtu_cell_data(file, ["gel_id"])
            nc % stride == 0 || error("Invalid subcell count in $file")
            ids = cells["gel_id"]
            for slot in 1:nc÷stride
                first = (slot - 1) * stride + 1
                gid = Int(ids[first])
                all(==(gid), @view ids[first:first+stride-1]) || error("Mixed element IDs in $file")
                layout[1, gid] = part
                layout[2, gid] = slot
                n += 1
            end
        end
        n
    end
    MPI.Allreduce!(layout, MPI.SUM, comm)
    MPI.Allreduce(total, MPI.SUM, comm) == mesh.gnelem && all(>(0), layout) ||
        error("Spherical restart has missing or duplicate elements")
    return layout
end

function _sphere_fields(files, mesh, layout, names)
    groups = [Tuple{Int,Int}[] for _ in files]
    for (e, gid) in enumerate(mesh.el2gel)
        push!(groups[layout[1, gid]], (e, layout[2, gid]))
    end
    dest = Dict(k => Vector{Float64}(undef, mesh.npoin) for k in names)
    filled = falses(mesh.npoin)
    for part in eachindex(files)
        isempty(groups[part]) && continue
        _amr_copy_piece!(dest, filled, mesh, files[part], groups[part]; shell=true)
    end
    all(filled) || error("Incomplete spherical restart field")
    return dest
end

# Legacy snapshots have no element IDs. Match the fixed shell by its XYZ nodes.
function _legacy_sphere_fields(files, mesh, inputs, meta)
    nodes = Dict(Tuple(mesh.coords[:,ip]) => ip for ip in 1:mesh.npoin)
    length(nodes) == mesh.npoin || error("Ambiguous nodes in legacy spherical restart")
    dest = Dict(k => Vector{Float64}(undef, mesh.npoin) for k in _sphere_state_names)
    filled = falses(mesh.npoin)
    ncells = 0
    for file in files
        _sphere_metadata(file, length(files), inputs) == meta || error("Inconsistent metadata in $file")
        _, nc = read_vtu_cell_data(file, String[])
        ncells += nc
        data, n = read_vtu_point_data(file, [_sphere_state_names; "__coords__"])
        xyz = reshape(data["__coords__"], 3, n)
        for j in 1:n
            ip = get(nodes, (xyz[1,j], xyz[2,j], xyz[3,j]), 0)
            ip == 0 && continue
            for name in _sphere_state_names
                val = data[name][j]
                isfinite(val) || error("Non-finite $name in $file")
                filled[ip] && dest[name][ip] != val && error("Conflicting copies of $name in $file")
                dest[name][ip] = val
            end
            filled[ip] = true
        end
    end
    ncells == mesh.gnelem * (mesh.ngl-1)^2 && all(filled) ||
        error("Legacy spherical snapshot does not match the current mesh")
    return dest
end

"""Restore fields on a reconstructed spherical mesh from serial VTU or partitioned PVTU output."""
function read_sphere_shallow_water_vtk_restart!(q, mesh, inputs; output_dir="")
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    directory = String(get(inputs, :restart_sphere_input_dir, output_dir))
    iout = Int(get(inputs, :restart_sphere_iout, -1))
    iout >= 0 || error(":restart_sphere_iout must select a nonnegative sphere output number")
    info = _amr_read_checked(comm) do
        if rank == 0
            files = _sphere_pieces(directory, iout)
            (files, _sphere_metadata(first(files), length(files), inputs))
        end
    end
    files, meta = MPI.bcast(info, 0, comm)
    if meta.nop == 0
        data = _amr_read_checked(comm) do
            _legacy_sphere_fields(files, mesh, inputs, meta)
        end
    else
        layout = _sphere_layout(files, mesh, inputs, meta, comm)
        names = meta.nhist == 0 ? _sphere_state_names : [_sphere_state_names; _sphere_history_names]
        data = _amr_read_checked(comm) do
            _sphere_fields(files, mesh, layout, names)
        end
        # Copies on opposite sides of a new partition must agree as well.
        if MPI.Comm_size(comm) > 1
            mismatch = _cross_rank_mismatch([data[k] for k in names], mesh, comm)
            MPI.Allreduce(mismatch, MPI.MAX, comm) == 0 ||
                error("Conflicting spherical restart values across MPI ranks")
        end
    end
    for (k, name) in enumerate(_sphere_state_names)
        copyto!(view(q.qn, :, k), data[name])
    end
    inputs[:tinit] = meta.time
    delete!(inputs, :_sphere_dsgs_history)
    if get(inputs, :lvisc, false) && get(inputs, :visc_model, nothing) isa DSGS_SW
        if meta.nhist > 0
            history = [data[k] for k in _sphere_history_names]
            inputs[:_sphere_dsgs_history] = (qnm1=hcat(history[1:4]...), qnm2=hcat(history[5:8]...),
                                            nhist=meta.nhist, h=meta.dt)
        elseif rank == 0
            @warn "Spherical snapshot has no DynSGS history. Restarting the viscosity model from the current state."
        end
    end
    rank == 0 && @printf(" # Spherical VTK restart: %d saved pieces, %d ranks at t=%.12g s\n",
                         length(files), MPI.Comm_size(comm), meta.time)
    return nothing
end

function _restore_sphere_history!(ds, history; verbose=false)
    history === nothing && return
    copyto!(ds.qnm1, history.qnm1)
    copyto!(ds.qnm2, history.qnm2)
    ds.nhist = history.nhist
    verbose && println(" # Restored spherical DynSGS history (nhist=$(ds.nhist), Δt=$(ds.h) s)")
    return nothing
end
