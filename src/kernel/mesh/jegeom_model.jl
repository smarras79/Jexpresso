# Native JeGeom local mesh model for the non-adaptive gmsh path.
# Node/edge/face numbering and orientation follow the reader's connectivity
# conventions (cell corners in reference order, faces first-seen).

const _JE_QUAD4_PERM  = (1, 2, 4, 3)
const _JE_HEX8_PERM   = (1, 2, 4, 3, 5, 6, 8, 7)
const _JE_QUAD4_EDGES = ((1, 2), (3, 4), (1, 3), (2, 4))
const _JE_HEX8_EDGES  = ((1, 2), (3, 4), (5, 6), (7, 8), (1, 3), (2, 4), (5, 7), (6, 8),
                         (1, 5), (2, 6), (3, 7), (4, 8))
const _JE_HEX8_FACES  = ((1, 2, 3, 4), (5, 6, 7, 8), (1, 2, 5, 6),
                         (3, 4, 7, 8), (1, 3, 5, 7), (2, 4, 6, 8))
const _JE_QUAD_FACE_EDGES = ((1, 2), (3, 4), (1, 3), (2, 4))

struct JeLocalModel
    dc::Int
    dp::Int
    cell_node_ids::JeGeom.ConnTable{Int64}
    node_coords::Matrix{Float64}
    edge_nodes::JeGeom.ConnTable{Int64}
    face_nodes::JeGeom.ConnTable{Int64}
    cell_edge_ids::JeGeom.ConnTable{Int64}
    cell_face_ids::JeGeom.ConnTable{Int64}
    face_edge_ids::JeGeom.ConnTable{Int64}
    facet_cell_ids::JeGeom.ConnTable{Int64}
    parent_maps::Vector{Vector{Int64}}
    global_counts::Vector{Int64}
    tag_names::Vector{String}
    d_tag::Vector{Vector{Int32}}
end

_conn(rows) = JeGeom.ConnTable(rows; T = Int64)

"""
    jegeom_local_model(mshfile, inputs, nparts, rank) -> JeLocalModel

Collective: every rank reads the mesh through JeGeom and extracts the cells
of its partition (part = rank + 1).
"""
function jegeom_local_model(mshfile::AbstractString, inputs, nparts::Integer, rank::Integer)
    comm = get_mpi_comm()
    ctx = JeGeom.Context(comm, MPI.Comm_rank(comm), MPI.Comm_size(comm))
    md = JeGeom.read_gmsh(ctx, String(mshfile))
    m = JeGeom.domain(md)
    t = JeGeom.topology(md)
    ct = JeGeom.cell_type(m)
    (ct isa JeGeom.Quad4 || ct isa JeGeom.Hex8) ||
        error("JeGeom native mesh: unsupported cell type $(typeof(ct))")
    dc = JeGeom.ncell_dims(m)
    perm = ct isa JeGeom.Quad4 ? _JE_QUAD4_PERM : _JE_HEX8_PERM
    refedges = dc == 2 ? _JE_QUAD4_EDGES : _JE_HEX8_EDGES
    nc = JeGeom.ncell(m)
    nn = JeGeom.nnode(m)
    coords = JeGeom.coords(m)
    dp = size(coords, 1)

    # Global cells in the corner order the reader expects.
    cells = Vector{Vector{Int64}}(undef, nc)
    for iel = 1:nc
        ids = JeGeom.cell_nodes(m, iel)
        cells[iel] = Int64[Int64(ids[p]) for p in perm]
    end

    # Global unique edges/faces in first-seen order (per cell, per local face).
    edge_key = Dict{Tuple{Int64,Int64},Int64}()
    edge_nodes = Vector{Vector{Int64}}()
    edge_cells = Vector{Vector{Int64}}()
    cell_edge_ids = Vector{Vector{Int64}}(undef, nc)
    for iel = 1:nc
        ids = cells[iel]
        eids = Vector{Int64}(undef, length(refedges))
        for (le, (a, b)) in enumerate(refedges)
            va, vb = ids[a], ids[b]
            key = va < vb ? (va, vb) : (vb, va)
            id = get(edge_key, key, Int64(0))
            if id == 0
                push!(edge_nodes, Int64[va, vb])
                push!(edge_cells, Int64[])
                id = length(edge_nodes)
                edge_key[key] = id
            end
            eids[le] = id
            push!(edge_cells[id], Int64(iel))
        end
        cell_edge_ids[iel] = eids
    end

    face_nodes = Vector{Vector{Int64}}()
    face_cells = Vector{Vector{Int64}}()
    face_edge_ids = Vector{Vector{Int64}}()
    if dc == 3
        face_key = Dict{NTuple{4,Int64},Int64}()
        cell_face_ids = Vector{Vector{Int64}}(undef, nc)
        for iel = 1:nc
            ids = cells[iel]
            fids = Vector{Int64}(undef, length(_JE_HEX8_FACES))
            for (lf, fn) in enumerate(_JE_HEX8_FACES)
                va, vb, vc, vd = ids[fn[1]], ids[fn[2]], ids[fn[3]], ids[fn[4]]
                tmp = Int64[va, vb, vc, vd]
                sort!(tmp)
                key = (tmp[1], tmp[2], tmp[3], tmp[4])
                id = get(face_key, key, Int64(0))
                if id == 0
                    push!(face_nodes, Int64[va, vb, vc, vd])
                    push!(face_cells, Int64[])
                    id = length(face_nodes)
                    face_key[key] = id
                end
                fids[lf] = id
                push!(face_cells[id], Int64(iel))
            end
            cell_face_ids[iel] = fids
        end
        for f in 1:length(face_nodes)
            v = face_nodes[f]
            eids = Vector{Int64}(undef, 4)
            for (k, (a, b)) in enumerate(_JE_QUAD_FACE_EDGES)
                va, vb = v[a], v[b]
                key = va < vb ? (va, vb) : (vb, va)
                eids[k] = edge_key[key]
            end
            push!(face_edge_ids, eids)
        end
    end

    # Physical boundary tags from JeGeom, keyed by sorted node sets.
    jl = JeGeom.labels(m)
    tag_names, phys_to_uidx = _jegeom_tag_names(jl, dc, jl.d_to_dface_to_entity)
    edge_utag = Dict{Tuple{Int64,Int64},Int32}()
    for e = 1:JeGeom.nedges(t)
        phys = jl.d_to_dface_to_entity[2][e]
        (phys > 0 && phys_to_uidx[phys] > 0) || continue
        n = JeGeom.edge_nodes(t, e)
        a, b = Int64(n[1]), Int64(n[2])
        edge_utag[a < b ? (a, b) : (b, a)] = Int32(phys_to_uidx[phys])
    end
    face_utag = Dict{NTuple{4,Int64},Int32}()
    if dc == 3
        for f = 1:JeGeom.nfaces(t)
            phys = jl.d_to_dface_to_entity[3][f]
            (phys > 0 && phys_to_uidx[phys] > 0) || continue
            n = JeGeom.face_nodes(t, f)
            tmp = sort!(Int64[Int64(n[1]), Int64(n[2]), Int64(n[3]), Int64(n[4])])
            face_utag[(tmp[1], tmp[2], tmp[3], tmp[4])] = Int32(phys_to_uidx[phys])
        end
    end

    # Cell partition from cell centroids (same rules as _compute_*_partition).
    if nparts == 1
        cell_to_part = ones(Int32, nc)
    elseif inputs[:lxy_partition]
        cx = Vector{Float64}(undef, nc)
        cy = Vector{Float64}(undef, nc)
        for iel = 1:nc
            cc = [(coords[1, gn], coords[2, gn]) for gn in cells[iel]]
            cx[iel] = sum(p[1] for p in cc) / length(cc)
            cy[iel] = sum(p[2] for p in cc) / length(cc)
        end
        cell_to_part = _xy_partition_from_centroids(cx, cy, nparts;
            balanced = get(inputs, :lxy_partition_balanced, false) == true)
    else
        cen = zeros(Float64, 3, nc)
        for iel = 1:nc
            cc = [ntuple(d -> Float64(coords[d, gn]), dp) for gn in cells[iel]]
            for p in cc, d in 1:length(p)
                cen[d, iel] += p[d]
            end
            @views cen[:, iel] ./= length(cc)
        end
        cell_to_part = _p4est_partition_from_centroids(cen, nparts)
    end

    local_cells = Int64.(findall(==(rank + 1), cell_to_part))

    # Local entities, sorted by global id (same as a model portion).
    lnodes = Int64[]
    for c in local_cells
        append!(lnodes, cells[c])
    end
    sort!(lnodes); unique!(lnodes)
    g2ln = Dict{Int64,Int64}(g => Int64(i) for (i, g) in enumerate(lnodes))
    gcell2lc = Dict{Int64,Int64}(g => Int64(i) for (i, g) in enumerate(local_cells))

    ledges = Int64[]
    for c in local_cells
        append!(ledges, cell_edge_ids[c])
    end
    sort!(ledges); unique!(ledges)
    e2le = Dict{Int64,Int64}(g => Int64(i) for (i, g) in enumerate(ledges))

    cell_node_ids_l = Vector{Vector{Int64}}(undef, length(local_cells))
    cell_edge_ids_l = Vector{Vector{Int64}}(undef, length(local_cells))
    for (k, c) in enumerate(local_cells)
        cell_node_ids_l[k] = Int64[g2ln[g] for g in cells[c]]
        cell_edge_ids_l[k] = Int64[e2le[g] for g in cell_edge_ids[c]]
    end
    edge_nodes_l = Vector{Vector{Int64}}(undef, length(ledges))
    for (k, ge) in enumerate(ledges)
        v = edge_nodes[ge]
        edge_nodes_l[k] = Int64[g2ln[v[1]], g2ln[v[2]]]
    end
    facet_cell_ids_l = Vector{Vector{Int64}}(undef, length(ledges))
    for (k, ge) in enumerate(ledges)
        facet_cell_ids_l[k] = Int64[gcell2lc[gc] for gc in edge_cells[ge] if haskey(gcell2lc, gc)]
    end

    if dc == 3
        lfaces = Int64[]
        for c in local_cells
            append!(lfaces, cell_face_ids[c])
        end
        sort!(lfaces); unique!(lfaces)
        f2lf = Dict{Int64,Int64}(g => Int64(i) for (i, g) in enumerate(lfaces))
        cell_face_ids_l = Vector{Vector{Int64}}(undef, length(local_cells))
        for (k, c) in enumerate(local_cells)
            cell_face_ids_l[k] = Int64[f2lf[g] for g in cell_face_ids[c]]
        end
        face_nodes_l = Vector{Vector{Int64}}(undef, length(lfaces))
        face_edge_ids_l = Vector{Vector{Int64}}(undef, length(lfaces))
        facet_cell_ids_l = Vector{Vector{Int64}}(undef, length(lfaces))
        for (k, gf) in enumerate(lfaces)
            face_nodes_l[k] = Int64[g2ln[g] for g in face_nodes[gf]]
            face_edge_ids_l[k] = Int64[e2le[g] for g in face_edge_ids[gf]]
            facet_cell_ids_l[k] = Int64[gcell2lc[gc] for gc in face_cells[gf] if haskey(gcell2lc, gc)]
        end
        parent_maps = Vector{Vector{Int64}}([lnodes, ledges, lfaces, local_cells])
        global_counts = Int64[nn, length(edge_nodes), length(face_nodes), nc]
        d_tag = Vector{Vector{Int32}}([zeros(Int32, length(lnodes)),
                                       zeros(Int32, length(ledges)),
                                       zeros(Int32, length(lfaces)),
                                       zeros(Int32, length(local_cells))])
        for (k, ge) in enumerate(ledges)
            a, b = edge_nodes[ge][1], edge_nodes[ge][2]
            d_tag[2][k] = get(edge_utag, a < b ? (a, b) : (b, a), Int32(0))
        end
        for (k, gf) in enumerate(lfaces)
            tmp = sort!(Int64[face_nodes[gf]...])
            d_tag[3][k] = get(face_utag, (tmp[1], tmp[2], tmp[3], tmp[4]), Int32(0))
        end
    else
        cell_face_ids_l = cell_edge_ids_l
        face_nodes_l = Vector{Vector{Int64}}()
        face_edge_ids_l = [Int64[i] for i in 1:length(ledges)]
        parent_maps = Vector{Vector{Int64}}([lnodes, ledges, local_cells])
        global_counts = Int64[nn, length(edge_nodes), nc]
        d_tag = Vector{Vector{Int32}}([zeros(Int32, length(lnodes)),
                                       zeros(Int32, length(ledges)),
                                       zeros(Int32, length(local_cells))])
        for (k, ge) in enumerate(ledges)
            a, b = edge_nodes[ge][1], edge_nodes[ge][2]
            d_tag[2][k] = get(edge_utag, a < b ? (a, b) : (b, a), Int32(0))
        end
    end

    node_coords = Matrix{Float64}(undef, dp, length(lnodes))
    for (k, gn) in enumerate(lnodes)
        @views node_coords[:, k] .= coords[:, gn]
    end

    return JeLocalModel(dc, dp, _conn(cell_node_ids_l), node_coords,
                        _conn(edge_nodes_l), _conn(face_nodes_l),
                        _conn(cell_edge_ids_l), _conn(cell_face_ids_l),
                        _conn(face_edge_ids_l), _conn(facet_cell_ids_l),
                        parent_maps, global_counts, tag_names, d_tag)
end

# ---- model accessors ---------------------------------------------------------

_to_conntable(t::JeGeom.ConnTable{Int64}) = t

_model_num_faces(m::JeLocalModel, d::Integer) =
    d == 0 ? size(m.node_coords, 2) :
    d == m.dc ? length(m.cell_node_ids) :
    d == 1 ? length(m.edge_nodes) : length(m.face_nodes)
_model_num_cells(m::JeLocalModel) = length(m.cell_node_ids)
_model_cell_dims(m::JeLocalModel) = m.dc
_model_point_dims(m::JeLocalModel) = m.dp
_model_cell_node_ids(m::JeLocalModel) = m.cell_node_ids

function _model_face_nodes(m::JeLocalModel, d::Integer)
    d == m.dc && return m.cell_node_ids
    d == 1 && return m.edge_nodes
    d == 2 && return m.face_nodes
    error("JeLocalModel: no face table for dim $d")
end

function _model_faces_table(m::JeLocalModel, from::Integer, to::Integer)
    from == m.dc && to == 1 && return m.cell_edge_ids
    from == m.dc && to == m.dc - 1 && return m.cell_face_ids
    from == m.dc - 1 && to == 1 && return m.face_edge_ids
    from == m.dc - 1 && to == m.dc && return m.facet_cell_ids
    error("JeLocalModel: face table ($from -> $to) not available")
end

_model_parent_map(m::JeLocalModel, d::Integer) = m.parent_maps[d + 1]

_model_global_num_faces(partitioned_model, m::JeLocalModel, d::Integer) = m.global_counts[d + 1]

function _model_node_coords(m::JeLocalModel)
    n = size(m.node_coords, 2)
    return [ntuple(d -> m.node_coords[d, i], m.dp) for i in 1:n]
end

_model_tag_names(m::JeLocalModel) = m.tag_names

function _model_tag_mask(m::JeLocalModel, name::AbstractString, dim::Integer)
    n = _model_num_faces(m, dim)
    out = zeros(Int8, n)
    dim <= length(m.d_tag) - 1 || return out
    ui = findfirst(==(name), m.tag_names)
    ui === nothing && return out
    tags = m.d_tag[dim + 1]
    @inbounds for i in 1:n
        tags[i] == ui && (out[i] = Int8(1))
    end
    return out
end

function get_boundary_faces(model::JeLocalModel, nsd, dim)
    if dim == nsd
        return get_boundary_cells(model, nsd)
    end
    excluded = nsd == 3 ? ("internal", "hanging") : ("domain", "hanging")
    idx = Int64[]
    tags = model.d_tag[dim + 1]
    for i in 1:length(tags)
        t = tags[i]
        t > 0 || continue
        model.tag_names[t] in excluded && continue
        push!(idx, i)
    end
    return idx
end

function get_boundary_cells(model::JeLocalModel, nsd)
    facet_dim = nsd == 3 ? 2 : 1
    bdy_facets = get_boundary_faces(model, nsd, facet_dim)
    cells = Int64[]
    seen = falses(length(model.cell_node_ids))
    for f in bdy_facets
        for c in model.facet_cell_ids[f]
            if !seen[c]
                seen[c] = true
                push!(cells, c)
            end
        end
    end
    return cells
end
