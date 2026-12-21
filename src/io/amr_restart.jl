# One failed local read must stop all ranks before the next collective.
function _amr_read_checked(f, comm)
    message = ""
    result = try
        f()
    catch err
        message = sprint(showerror, err)
        nothing
    end
    np = MPI.Comm_size(comm)
    failed = MPI.Allreduce(isempty(message) ? np : MPI.Comm_rank(comm), MPI.MIN, comm)
    if failed != np
        reason = MPI.bcast(message, failed, comm)
        error("AMR checkpoint read failed on rank $failed: $reason")
    end
    return result
end

# Prefer the manifest so leftover pieces from earlier runs are ignored.
function _amr_piece_files(directory, iout)
    stem = "iter_$(iout)"
    manifest = joinpath(directory, stem * ".pvtu")
    folder = joinpath(directory, stem)
    names = if isfile(manifest)
        [basename(m[1]) for m in eachmatch(r"<Piece\s+Source=\"([^\"]+)\"", read(manifest, String))]
    else
        filter(s -> startswith(s, stem * "_") && endswith(s, ".vtu"), readdir(folder))
    end
    isempty(names) && error("No VTU pieces for $stem in $directory")
    # WriteVTK numbers parts from one and pads them to the saved rank count.
    paths = [joinpath(folder, "$(stem)_$(lpad(i, ndigits(length(names)), '0')).vtu")
             for i in eachindex(names)]
    sort(names) == basename.(paths) || error("Invalid VTU piece list for $stem")
    return paths
end

# Each p4est partition is a contiguous range of global leaves in Morton order.
function _amr_piece_layout(directory, iout, mesh, comm)
    rank = MPI.Comm_rank(comm)
    np = MPI.Comm_size(comm)
    files = _amr_read_checked(comm) do
        rank == 0 ? _amr_piece_files(directory, iout) : nothing
    end
    files = MPI.bcast(files, 0, comm)
    stride = (mesh.ngl - 1)^mesh.nsd
    counts = zeros(Int64, length(files))
    _amr_read_checked(comm) do
        for part in rank+1:np:length(files)
            _, nc = read_vtu_cell_data(files[part], String[])
            nc % stride == 0 || error("Incompatible element order in $(files[part])")
            counts[part] = nc ÷ stride
        end
    end
    MPI.Allreduce!(counts, MPI.SUM, comm)
    sum(counts) == mesh.gnelem || error("VTK has $(sum(counts)) leaves, forest has $(mesh.gnelem)")
    return files, cumsum(counts)
end

# Map by global leaf and tensor node. The VTK writer visits i, j, then k
# (fastest) and orders each quad face counterclockwise.
function _amr_copy_piece!(dest, filled, mesh, file, elements; shell=false)
    n = mesh.ngl - 1
    nz = mesh.nsd == 3 ? n : 1
    stride = n*n*nz
    corners = mesh.nsd == 3 ? 8 : 4
    names = collect(keys(dest))
    data, np = read_vtu_point_data(file, [names; "__coords__"])
    xyz = data["__coords__"]
    src = [data[name] for name in names]
    out = [dest[name] for name in names]
    cells, nc = read_vtu_cell_data(file, ["gel_id", "ad_lvl"])
    conn = _vtu_connectivity(file, nc * corners)
    for (e, slot) in elements
        gid = mesh.el2gel[e]
        start = (slot - 1) * stride
        if haskey(cells, "gel_id")
            cells["gel_id"][start+1] == gid || error("Unexpected global element $gid in $file")
        end
        if haskey(cells, "ad_lvl")
            cells["ad_lvl"][start+1] == mesh.ad_lvl[e] || error("Level mismatch for element $gid in $file")
        end
        for i in 1:n+1, j in 1:n+1, k in 1:(mesh.nsd == 3 ? n+1 : 1)
            ip = mesh.connijk[e,i,j,k]
            # The shell writer visits i fastest. The volume writer visits k fastest.
            a, b = shell ? (j, i) : (i, j)
            cell = start + ((min(a,n)-1)*n + min(b,n)-1)*nz + min(k,nz)-1
            corner = j > n ? (i > n ? 3 : 4) : (i > n ? 2 : 1)
            idx = 1 + conn[cell * corners + corner + (k > nz ? 4 : 0)]
            1 <= idx <= np || error("Invalid VTU point index in $file")
            for d in 1:(shell ? 3 : mesh.nsd)
                isapprox(xyz[3*(idx-1)+d], mesh.coords[d,ip]; atol=1e-8, rtol=1e-12) ||
                    error("Coordinate mismatch for element $gid, point $ip in $file")
            end
            filled[ip] && !shell && continue
            for v in eachindex(src)
                value = src[v][idx]
                if shell
                    isfinite(value) || error("Non-finite $(names[v]) in $file")
                    filled[ip] && out[v][ip] != value && error("Conflicting copies of $(names[v]) in $file")
                end
                out[v][ip] = value
            end
            filled[ip] = true
        end
    end
end

function _amr_local_fields(mesh, files, ends, varnames)
    dest = Dict(name => Vector{Float64}(undef, mesh.npoin) for name in varnames)
    filled = falses(mesh.npoin)
    gids = mesh.el2gel
    if !isempty(gids)
        last(gids) - first(gids) + 1 == mesh.nelem && issorted(gids) ||
            error("Expected contiguous global leaf IDs for AMR restart")
        for part in searchsortedfirst(ends, first(gids)):searchsortedfirst(ends, last(gids))
            lo = part == 1 ? 1 : ends[part-1] + 1
            a = max(1, lo - first(gids) + 1)
            b = min(mesh.nelem, ends[part] - first(gids) + 1)
            elements = ((e, gids[e] - lo + 1) for e in a:b)
            a <= b && _amr_copy_piece!(dest, filled, mesh, files[part], elements)
        end
    end
    all(filled) || error("Missing checkpoint values for $(count(!, filled)) local points")
    return dest
end
