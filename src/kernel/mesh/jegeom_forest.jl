# Native AMR mesh layer on JeGeom's distributed p4est forest.
#
# Each rank holds its p4est partition and extracts local leaves. Global
# vertex/edge/face numbering is built with distributed hash keys; state is
# transferred across ranks after each adapt step.

struct JeForestNcf
    fine_gid::Int
    coarse_gid::Int
    parent_facet::Int
    half1::Int
    half2::Int
    fine_owner::Int      # 0-based rank
    coarse_owner::Int    # 0-based rank
    fine_facet::Int      # local face on the fine side (2D)
end

mutable struct JeForestModel{D,Dp,CT,TF}
    md::JeGeom.MeshData{D,Dp,CT,TF}
    forest::JeGeom.P4estForest{D,Dp,CT,TF}
    periodicity::Union{Nothing,JeGeom.Periodicity}
    local_cells::Vector{JeGeom.Cell{D}}
    lmodel::JeLocalModel
    ncf::Vector{JeForestNcf}
    tag_names::Vector{String}
    vertex_owner::Vector{Int64}      # per local vertex (sorted global id order)
    edge_owner::Vector{Int64}        # per local edge (sorted global id order)
    face_owner::Vector{Int64}        # per local face (sorted global id order)
end

struct JeTransferPlan
    mid_keys::Vector{Any}            # intermediate local cell keys (before partition)
    mid_src::Vector{Vector{Any}}     # old local source leaf keys per intermediate cell
    mid_gidx::Vector{Int64}          # 0-based global quadrant index per intermediate cell
    mid_dest::Vector{Int32}          # destination rank after partition
    new_keys::Vector{Any}            # post-partition local cell keys
    old_local_keys::Vector{Any}      # old local cell keys (old mesh element order)
    dst_base::Int64                  # first 0-based global quadrant index on this rank
end

function _je_build_periodicity(md::JeGeom.MeshData)
    m = JeGeom.domain(md)
    t = JeGeom.topology(md)
    labels = JeGeom.labels(m)
    pairs = JeGeom.PeriodicPair[]
    for (tag, name) in enumerate(labels.tag_to_name)
        (name in ("periodicx", "periodicy", "periodicz")) || continue
        p = JeGeom.auto_periodic_pair(m, t, tag)
        p === nothing && continue
        push!(pairs, p)
    end
    return isempty(pairs) ? nothing : JeGeom.Periodicity(pairs)
end

# ---- model accessors ---------------------------------------------------------

_model_num_faces(m::JeForestModel, d::Integer) = _model_num_faces(m.lmodel, d)
_model_num_cells(m::JeForestModel) = _model_num_cells(m.lmodel)
_model_cell_dims(m::JeForestModel) = _model_cell_dims(m.lmodel)
_model_point_dims(m::JeForestModel) = _model_point_dims(m.lmodel)
_model_cell_node_ids(m::JeForestModel) = _model_cell_node_ids(m.lmodel)
_model_face_nodes(m::JeForestModel, d::Integer) = _model_face_nodes(m.lmodel, d)
_model_faces_table(m::JeForestModel, from::Integer, to::Integer) =
    _model_faces_table(m.lmodel, from, to)
_model_parent_map(m::JeForestModel, d::Integer) = _model_parent_map(m.lmodel, d)
_model_global_num_faces(pm, m::JeForestModel, d::Integer) = m.lmodel.global_counts[d + 1]
_model_node_coords(m::JeForestModel) = _model_node_coords(m.lmodel)
_model_tag_names(m::JeForestModel) = m.tag_names
_model_tag_mask(m::JeForestModel, name::AbstractString, dim::Integer) =
    _model_tag_mask(m.lmodel, name, dim)
get_boundary_faces(m::JeForestModel, nsd, dim) = get_boundary_faces(m.lmodel, nsd, dim)
get_boundary_cells(m::JeForestModel, nsd) = get_boundary_cells(m.lmodel, nsd)

# ---- p4est face-code decoding (same encoding as p4est_lnodes_decode) ---------

const _JE_P4_CORNER_FACES = ((0, 2), (1, 2), (0, 3), (1, 3))
const _JE_P4_CORNER_FACE_CORNERS = ((0, -1, 0, -1), (-1, 0, 1, -1),
                                    (1, -1, -1, 0), (-1, 1, -1, 1))
const _JE_P8_CORNER_FACES = ((0, 2, 4), (1, 2, 4), (0, 3, 4), (1, 3, 4),
                             (0, 2, 5), (1, 2, 5), (0, 3, 5), (1, 3, 5))
const _JE_P8_CORNER_FACE_CORNERS = ((0, -1, 0, -1, 0, -1), (-1, 0, 1, -1, 1, -1),
                                    (1, -1, -1, 0, 2, -1), (-1, 1, -1, 1, 3, -1),
                                    (2, -1, 2, -1, -1, 0), (-1, 2, 3, -1, -1, 1),
                                    (3, -1, -1, 2, -1, 2), (-1, 3, -1, 3, -1, 3))

function _je_decode_face_code_2d(fc::Integer)
    hf = fill(-1, 4)
    fc == 0 && return hf
    c = Int(fc) & 0x03
    work = Int(fc) >> 2
    for i = 0:1
        f = _JE_P4_CORNER_FACES[c + 1][i + 1]
        hf[f + 1] = (work & 1) != 0 ? _JE_P4_CORNER_FACE_CORNERS[c + 1][f + 1] : -1
        work >>= 1
    end
    return hf
end

function _je_decode_face_code_3d(fc::Integer)
    hf = fill(-1, 6)
    fc == 0 && return hf
    c = Int(fc) & 0x07
    work = Int(fc) >> 3
    for i = 0:2
        if (work & 1) != 0
            f = _JE_P8_CORNER_FACES[c + 1][i + 1]
            hf[f + 1] = _JE_P8_CORNER_FACE_CORNERS[c + 1][f + 1]
        end
        work >>= 1
    end
    return hf
end

# p4est face index -> Jexpresso local facet id.
const _JE_P4_TO_GRIDAP_2D = (3, 4, 1, 2)
const _JE_P4_TO_GRIDAP_3D = (5, 6, 3, 4, 1, 2)

# Raw (1..4) hanging-face half -> Jexpresso's two transverse halves.
@inline function _je_half3(parent_facet::Int, half::Int)
    if parent_facet in (1, 2, 3, 4)
        half == 1 && return (1, 2)
        half == 2 && return (2, 2)
        half == 3 && return (1, 1)
        half == 4 && return (2, 1)
    else
        half == 1 && return (2, 2)
        half == 2 && return (2, 1)
        half == 3 && return (1, 2)
        half == 4 && return (1, 1)
    end
    error("JeForest: bad 3D half $half on facet $parent_facet")
end

@inline function _je_half2(parent_facet::Int, off::AbstractVector{Int})
    return parent_facet in (3, 4) ? 3 - off[2] : off[1]
end

@inline function _je_quarter3(parent_facet::Int, off::AbstractVector{Int})
    if parent_facet in (5, 6)
        return 3 - off[3], 3 - off[2]
    elseif parent_facet in (3, 4)
        return off[1], 3 - off[3]
    else
        return off[1], 3 - off[2]
    end
end

# ---- leaf geometry -----------------------------------------------------------

function _je_leaf_corner_coords(md::JeGeom.MeshData{2,Dp}, c::JeGeom.Cell{2}) where {Dp}
    m = JeGeom.domain(md)
    ids = m.cells[Int(c.tree)]
    p = ntuple(k -> ntuple(d -> Float64(m.coords[d, ids[k]]), Dp), 4)
    h = Float64(JeGeom.cell_length(c.level))
    L = Float64(JeGeom.cell_length(0))
    u0 = Float64(c.x[1]) / L; u1 = (Float64(c.x[1]) + h) / L
    v0 = Float64(c.x[2]) / L; v1 = (Float64(c.x[2]) + h) / L
    out = Matrix{Float64}(undef, Dp, 4)
    corners = ((u0, v0), (u1, v0), (u1, v1), (u0, v1))
    for k = 1:4
        u, v = corners[k]
        for d = 1:Dp
            out[d, k] = (1 - u) * (1 - v) * p[1][d] + u * (1 - v) * p[2][d] +
                        u * v * p[3][d] + (1 - u) * v * p[4][d]
        end
    end
    return out
end

function _je_leaf_corner_coords(md::JeGeom.MeshData{3,Dp}, c::JeGeom.Cell{3}) where {Dp}
    m = JeGeom.domain(md)
    ids = m.cells[Int(c.tree)]
    p = ntuple(k -> ntuple(d -> Float64(m.coords[d, ids[k]]), Dp), 8)
    bits = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
            (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    h = Float64(JeGeom.cell_length(c.level))
    L = Float64(JeGeom.cell_length(0))
    lo = (Float64(c.x[1]) / L, Float64(c.x[2]) / L, Float64(c.x[3]) / L)
    hi = ((Float64(c.x[1]) + h) / L, (Float64(c.x[2]) + h) / L,
          (Float64(c.x[3]) + h) / L)
    out = Matrix{Float64}(undef, Dp, 8)
    for k = 1:8
        b = bits[k]
        u = b[1] == 1 ? hi[1] : lo[1]
        v = b[2] == 1 ? hi[2] : lo[2]
        w = b[3] == 1 ? hi[3] : lo[3]
        for d = 1:Dp
            out[d, k] = (1-u)*(1-v)*(1-w)*p[1][d] + u*(1-v)*(1-w)*p[2][d] +
                        u*v*(1-w)*p[3][d] + (1-u)*v*(1-w)*p[4][d] +
                        (1-u)*(1-v)*w*p[5][d] + u*(1-v)*w*p[6][d] +
                        u*v*w*p[7][d] + (1-u)*v*w*p[8][d]
        end
    end
    return out
end

function _je_leaf_on_tree_face(c::JeGeom.Cell{D}, f::Int) where {D}
    d = (f >> 1) + 1
    s = f & 1
    h = Int32(JeGeom.cell_length(c.level))
    fixed = c.x[d] + (s == 1 ? h : Int32(0))
    return s == 0 ? fixed == 0 : fixed == Int32(JeGeom.cell_length(0))
end

# ---- coarse tree face tags ---------------------------------------------------

function _je_tree_face_tags(md::JeGeom.MeshData{Dc}, dc::Int,
                            tag_names::Vector{String}, phys_to_uidx::Vector{Int}) where {Dc}
    m = JeGeom.domain(md)
    t = JeGeom.topology(md)
    jl = JeGeom.labels(m)
    perm = dc == 2 ? _JE_QUAD4_PERM : _JE_HEX8_PERM
    ncoarse = JeGeom.ncell(m)
    tags = zeros(Int32, ncoarse, 2 * dc)
    if dc == 2
        dtag = Dict{Tuple{Int,Int},Int32}()
        for e = 1:JeGeom.nedges(t)
            phys = jl.d_to_dface_to_entity[2][e]
            (phys > 0 && phys_to_uidx[phys] > 0) || continue
            n = JeGeom.edge_nodes(t, e)
            a, b = Int(n[1]), Int(n[2])
            dtag[(min(a, b), max(a, b))] = Int32(phys_to_uidx[phys])
        end
        for tree = 1:ncoarse
            cids = m.cells[tree]
            gnodes = [Int(cids[p]) for p in perm]
            for f = 0:3
                g = _JE_P4_TO_GRIDAP_2D[f + 1]
                a, b = _JE_QUAD4_EDGES[g]
                va, vb = gnodes[a], gnodes[b]
                tg = get(dtag, (min(va, vb), max(va, vb)), Int32(0))
                tags[tree, f + 1] = tg
            end
        end
    else
        dtag = Dict{NTuple{4,Int},Int32}()
        for f = 1:JeGeom.nfaces(t)
            phys = jl.d_to_dface_to_entity[3][f]
            (phys > 0 && phys_to_uidx[phys] > 0) || continue
            n = JeGeom.face_nodes(t, f)
            s = sort!(Int[Int(n[1]), Int(n[2]), Int(n[3]), Int(n[4])])
            dtag[(s[1], s[2], s[3], s[4])] = Int32(phys_to_uidx[phys])
        end
        for tree = 1:ncoarse
            cids = m.cells[tree]
            gnodes = [Int(cids[p]) for p in perm]
            for f = 0:5
                g = _JE_P4_TO_GRIDAP_3D[f + 1]
                fn = _JE_HEX8_FACES[g]
                vals = sort!(Int[gnodes[fn[1]], gnodes[fn[2]], gnodes[fn[3]], gnodes[fn[4]]])
                tg = get(dtag, (vals[1], vals[2], vals[3], vals[4]), Int32(0))
                tags[tree, f + 1] = tg
            end
        end
    end
    return tags
end

# ---- coarse tree partition ---------------------------------------------------

# ---- global geometry + local extraction --------------------------------------

function _je_build_forest_local(model::JeForestModel{D,Dp}, cells, face_code,
                                rank::Int, inputs) where {D,Dp}
    md = model.md
    m = JeGeom.domain(md)
    dc = D
    dp = Dp
    nlc = length(cells)
    coords_md = m.coords
    scale = max(1.0, Float64(maximum(abs, coords_md)))
    tol = 1e-10 * scale
    perm = dc == 2 ? _JE_QUAD4_PERM : _JE_HEX8_PERM
    jl = JeGeom.labels(m)
    tag_names, phys_to_uidx = _jegeom_tag_names(jl, dc, jl.d_to_dface_to_entity)
    tree_tags = _je_tree_face_tags(md, dc, tag_names, phys_to_uidx)
    nv_per_cell = dc == 2 ? 4 : 8

    comm = get_mpi_comm()
    gfp = JeGeom.global_first_quadrant(model.forest)
    base_gid = Int64(gfp[rank + 1])
    cell_gids = Int64[base_gid + i for i = 1:nlc]
    # Fixed shell VTK files have no forest. Keep the original root and child
    # numbering even when a rank starts partway through a uniform tree.
    if get(inputs, :lspherical_shell, false) && inputs[:linitial_refine] &&
       !inputs[:lamr] && !inputs[:lpreadapt]
        width = 4^Int(inputs[:init_refine_lvl])
        for (i, c) in enumerate(cells)
            cell_gids[i] = (Int64(c.tree) - 1) * width + mod(base_gid + i - 1, width) + 1
        end
    end
    ncell_global = Int64(MPI.Allreduce(Int64(nlc), MPI.SUM, comm))

    # --- vertices -------------------------------------------------------------
    vkeys = NTuple{3,Int64}[]
    vcoords3 = NTuple{3,Float64}[]
    vkey_tmp = Dict{NTuple{3,Int64},Int}()
    cell_vtemp = Vector{Vector{Int}}(undef, nlc)
    for i = 1:nlc
        c = cells[i]
        lc = _je_leaf_corner_coords(md, c)
        vt = Vector{Int}(undef, nv_per_cell)
        for k = 1:nv_per_cell
            slot = perm[k]
            x = Float64(lc[1, slot])
            y = Dp >= 2 ? Float64(lc[2, slot]) : 0.0
            z = Dp >= 3 ? Float64(lc[3, slot]) : 0.0
            key = (round(Int64, x / tol), round(Int64, y / tol), round(Int64, z / tol))
            tid = get(vkey_tmp, key, 0)
            if tid == 0
                push!(vkeys, key)
                push!(vcoords3, (x, y, z))
                tid = length(vkeys)
                vkey_tmp[key] = tid
            end
            vt[k] = tid
        end
        cell_vtemp[i] = vt
    end
    vg_tmp, vown_tmp, nv_global = JeGeom.number_keys(vkeys, comm)
    vorder = sortperm(vg_tmp)
    lnodes = Int64[vg_tmp[t] for t in vorder]
    nv = length(lnodes)
    vtmp_to_lvid = Vector{Int}(undef, length(vkeys))
    for (l, t) in enumerate(vorder)
        vtmp_to_lvid[t] = l
    end
    vertex_owner = Int64[Int(vown_tmp[t]) for t in vorder]
    node_coords = Matrix{Float64}(undef, Dp, nv)
    for (l, t) in enumerate(vorder)
        c3 = vcoords3[t]
        for d = 1:Dp
            node_coords[d, l] = c3[d]
        end
    end
    vgid_to_lvid = Dict{Int64,Int}(g => i for (i, g) in enumerate(lnodes))
    cell_vgid = [Int64[vg_tmp[t] for t in cell_vtemp[i]] for i = 1:nlc]
    cell_node_ids_l = Vector{Vector{Int64}}(undef, nlc)
    for i = 1:nlc
        cell_node_ids_l[i] = Int64[Int64(vtmp_to_lvid[t]) for t in cell_vtemp[i]]
    end

    # --- edges ----------------------------------------------------------------
    ref_edges = dc == 2 ? _JE_QUAD4_EDGES : _JE_HEX8_EDGES
    ed_keys = NTuple{2,Int64}[]
    ed_tmp_map = Dict{NTuple{2,Int64},Int}()
    ed_ends_gid = NTuple{2,Int64}[]
    cell_etemp = Vector{Vector{Int}}(undef, nlc)
    for i = 1:nlc
        vg = cell_vgid[i]
        et = Vector{Int}(undef, length(ref_edges))
        for (le, (a, b)) in enumerate(ref_edges)
            gu = vg[a]; gv = vg[b]
            key = gu < gv ? (gu, gv) : (gv, gu)
            eid = get(ed_tmp_map, key, 0)
            if eid == 0
                push!(ed_keys, key)
                push!(ed_ends_gid, (gu, gv))
                eid = length(ed_keys)
                ed_tmp_map[key] = eid
            end
            et[le] = eid
        end
        cell_etemp[i] = et
    end
    eg_tmp, eown_tmp, ne_global = JeGeom.number_keys(ed_keys, comm)
    eorder = sortperm(eg_tmp)
    ledges = Int64[eg_tmp[t] for t in eorder]
    ne = length(ledges)
    etmp_to_leid = Vector{Int}(undef, length(eorder))
    for (l, t) in enumerate(eorder)
        etmp_to_leid[t] = l
    end
    edge_owner = Int64[Int(eown_tmp[t]) for t in eorder]
    edge_nodes_l = Vector{Vector{Int64}}(undef, ne)
    for (l, t) in enumerate(eorder)
        gu, gv = ed_ends_gid[t]
        edge_nodes_l[l] = Int64[Int64(vgid_to_lvid[gu]), Int64(vgid_to_lvid[gv])]
    end
    cell_edge_ids_l = Vector{Vector{Int64}}(undef, nlc)
    for i = 1:nlc
        cell_edge_ids_l[i] = Int64[Int64(etmp_to_leid[t]) for t in cell_etemp[i]]
    end
    ekey_to_leid = Dict{NTuple{2,Int64},Int}()
    for (t, key) in enumerate(ed_keys)
        ekey_to_leid[key] = etmp_to_leid[t]
    end
    if dc == 2
        facet_cell_ids_l = [Int64[] for _ = 1:ne]
        for i = 1:nlc, le = 1:length(ref_edges)
            push!(facet_cell_ids_l[cell_edge_ids_l[i][le]], Int64(i))
        end
    end

    # --- faces (3D) -----------------------------------------------------------
    nf = 0
    lfaces = Int64[]
    face_owner = Int64[]
    face_nodes_l = Vector{Vector{Int64}}()
    face_edge_ids_l = Vector{Vector{Int64}}()
    cell_face_ids_l = Vector{Vector{Int64}}()
    if dc == 3
        ref_faces = _JE_HEX8_FACES
        fc_keys = NTuple{4,Int64}[]
        fc_tmp_map = Dict{NTuple{4,Int64},Int}()
        fc_nodes_gid = NTuple{4,Int64}[]
        cell_ftemp = Vector{Vector{Int}}(undef, nlc)
        for i = 1:nlc
            vg = cell_vgid[i]
            ft = Vector{Int}(undef, length(ref_faces))
            for (lf, fn) in enumerate(ref_faces)
                v1 = vg[fn[1]]; v2 = vg[fn[2]]; v3 = vg[fn[3]]; v4 = vg[fn[4]]
                s = sort!(Int64[v1, v2, v3, v4])
                key = (s[1], s[2], s[3], s[4])
                fid = get(fc_tmp_map, key, 0)
                if fid == 0
                    push!(fc_keys, key)
                    push!(fc_nodes_gid, (v1, v2, v3, v4))
                    fid = length(fc_keys)
                    fc_tmp_map[key] = fid
                end
                ft[lf] = fid
            end
            cell_ftemp[i] = ft
        end
        fg_tmp, fown_tmp, nf_global = JeGeom.number_keys(fc_keys, comm)
        forder = sortperm(fg_tmp)
        lfaces = Int64[fg_tmp[t] for t in forder]
        nf = length(lfaces)
        ftmp_to_lfid = Vector{Int}(undef, length(forder))
        for (l, t) in enumerate(forder)
            ftmp_to_lfid[t] = l
        end
        face_owner = Int64[Int(fown_tmp[t]) for t in forder]
        face_nodes_l = Vector{Vector{Int64}}(undef, nf)
        face_edge_ids_l = Vector{Vector{Int64}}(undef, nf)
        for (l, t) in enumerate(forder)
            fn = fc_nodes_gid[t]
            face_nodes_l[l] = Int64[Int64(vgid_to_lvid[fn[k]]) for k = 1:4]
            fe = Vector{Int64}(undef, 4)
            for (k, (a, b)) in enumerate(_JE_QUAD_FACE_EDGES)
                va = fn[a]; vb = fn[b]
                ekey = va < vb ? (va, vb) : (vb, va)
                fe[k] = Int64(ekey_to_leid[ekey])
            end
            face_edge_ids_l[l] = fe
        end
        cell_face_ids_l = Vector{Vector{Int64}}(undef, nlc)
        for i = 1:nlc
            cell_face_ids_l[i] = Int64[Int64(ftmp_to_lfid[t]) for t in cell_ftemp[i]]
        end
        facet_cell_ids_l = [Int64[] for _ = 1:nf]
        for i = 1:nlc, lf = 1:length(ref_faces)
            push!(facet_cell_ids_l[cell_face_ids_l[i][lf]], Int64(i))
        end
    else
        cell_face_ids_l = cell_edge_ids_l
    end

    # --- boundary tags --------------------------------------------------------
    edge_tag = zeros(Int32, ne)
    face_tag = dc == 3 ? zeros(Int32, nf) : Int32[]
    for i = 1:nlc
        c = cells[i]
        for f = 0:2*dc-1
            _je_leaf_on_tree_face(c, f) || continue
            tg = tree_tags[Int(c.tree), f + 1]
            tg == 0 && continue
            if dc == 2
                g = _JE_P4_TO_GRIDAP_2D[f + 1]
                edge_tag[cell_edge_ids_l[i][g]] = tg
            else
                g = _JE_P4_TO_GRIDAP_3D[f + 1]
                face_tag[cell_face_ids_l[i][g]] = tg
            end
        end
    end

    if dc == 2
        parent_maps = Vector{Vector{Int64}}([lnodes, ledges, cell_gids])
        global_counts = Int64[nv_global, ne_global, ncell_global]
        d_tag = Vector{Vector{Int32}}([zeros(Int32, nv), edge_tag, zeros(Int32, nlc)])
    else
        parent_maps = Vector{Vector{Int64}}([lnodes, ledges, lfaces, cell_gids])
        global_counts = Int64[nv_global, ne_global, nf_global, ncell_global]
        d_tag = Vector{Vector{Int32}}([zeros(Int32, nv), zeros(Int32, ne),
                                       face_tag, zeros(Int32, nlc)])
    end
    local_model = JeLocalModel(dc, dp, _conn(cell_node_ids_l), node_coords,
                               _conn(edge_nodes_l), _conn(face_nodes_l),
                               _conn(cell_edge_ids_l), _conn(cell_face_ids_l),
                               _conn(face_edge_ids_l), _conn(facet_cell_ids_l),
                               parent_maps, global_counts, tag_names, d_tag)

    # --- non-conforming faces locally and across ranks -----------------------
    ft = JeGeom.face_table(model.forest)
    nbl = Dict{Tuple{Any,Int},Tuple{Any,Any}}()
    for (c, f, nb, nbcell) in ft
        k = (JeGeom.cell_key(c), Int(f))
        if !haskey(nbl, k) || nbcell.level < nbl[k][2].level
            nbl[k] = (nb, nbcell)
        end
    end
    key2li = Dict{Any,Int}(JeGeom.cell_key(c) => i for (i, c) in enumerate(cells))
    ncf = JeForestNcf[]
    for (e, c) in enumerate(cells)
        fc = Int(face_code[e])
        fc == 0 && continue
        if dc == 2
            hf = _je_decode_face_code_2d(fc)
            for f = 0:3
                h = hf[f + 1]
                h == -1 && continue
                entry = get(nbl, (JeGeom.cell_key(c), f), nothing)
                entry === nothing && error("JeForest: missing face neighbour for hanging face")
                nb, nbcell = entry
                parent_facet = _JE_P4_TO_GRIDAP_2D[Int(nb.face) + 1]
                half = h + 1
                if parent_facet in (3, 4)
                    half = 3 - half
                end
                push!(ncf, JeForestNcf(cell_gids[e], nb.gid, parent_facet, half, 0,
                                       rank, Int(nb.owner), _JE_P4_TO_GRIDAP_2D[f+1]))
            end
        else
            hf = _je_decode_face_code_3d(fc)
            for f = 0:5
                h = hf[f + 1]
                h == -1 && continue
                entry = get(nbl, (JeGeom.cell_key(c), f), nothing)
                entry === nothing && error("JeForest: missing face neighbour for hanging face")
                nb, nbcell = entry
                parent_facet = _JE_P4_TO_GRIDAP_3D[Int(nb.face) + 1]
                h1, h2 = _je_half3(parent_facet, h + 1)
                push!(ncf, JeForestNcf(cell_gids[e], nb.gid, parent_facet, h1, h2,
                                       rank, Int(nb.owner), 0))
            end
        end
    end
    for (c, f, nb, nbcell) in ft
        Int(nb.owner) == rank && continue
        nbcell.level <= c.level && continue
        li = get(key2li, JeGeom.cell_key(c), 0)
        li == 0 && continue
        if dc == 2
            parent_facet = _JE_P4_TO_GRIDAP_2D[Int(f) + 1]
            off = Int[nbcell.x[j] > c.x[j] ? 2 : 1 for j = 1:2]
            half = _je_half2(parent_facet, off)
            push!(ncf, JeForestNcf(nb.gid, cell_gids[li], parent_facet, half, 0,
                                   Int(nb.owner), rank, _JE_P4_TO_GRIDAP_2D[Int(nb.face)+1]))
        else
            parent_facet = _JE_P4_TO_GRIDAP_3D[Int(f) + 1]
            off = Int[nbcell.x[j] > c.x[j] ? 2 : 1 for j = 1:3]
            h1, h2 = _je_quarter3(parent_facet, off)
            push!(ncf, JeForestNcf(nb.gid, cell_gids[li], parent_facet, h1, h2,
                                   Int(nb.owner), rank, 0))
        end
    end

    local_cells = JeGeom.Cell{D}[cells...]
    return local_model, local_cells, ncf, tag_names, vertex_owner, edge_owner,
           face_owner, cell_gids
end

function _je_forest_refresh!(model::JeForestModel, rank::Int, inputs)
    F = model.forest
    ln = JeGeom.lnodes_numbering(F, 1)
    local_model, local_cells, ncf, tag_names, vowner, eowner, fowner, _ =
        _je_build_forest_local(model, ln.cells, ln.face_code, rank, inputs)
    model.lmodel = local_model
    model.local_cells = local_cells
    model.ncf = ncf
    model.tag_names = tag_names
    model.vertex_owner = vowner
    model.edge_owner = eowner
    model.face_owner = fowner
    return model
end

function jegeom_forest_initial(inputs, nparts::Integer, rank::Integer; level::Integer = 0)
    comm = get_mpi_comm()
    ctx = JeGeom.Context(comm, MPI.Comm_rank(comm), MPI.Comm_size(comm))
    md = JeGeom.read_gmsh(ctx, String(inputs[:gmsh_filename]))
    m = JeGeom.domain(md)
    ct = JeGeom.cell_type(m)
    (ct isa JeGeom.Quad4 || ct isa JeGeom.Hex8) ||
        error("JeGeom native forest: unsupported cell type $(typeof(ct))")
    per = _je_build_periodicity(md)
    F = JeGeom.P4estForest(md, ctx; per = per, level = level, scheme = :ncf)
    if MPI.Comm_size(comm) > 1
        JeGeom.partition!(F; allow_coarsening = true)
    end
    return _je_wrap_forest_model(md, F, Int(rank), inputs, Int(nparts), per)
end

function _je_mid_sources(old_local_keys::Vector{Any}, old_set::Set{Any},
                          mid_cells::Vector{JeGeom.Cell{D}}) where {D}
    src_keys = Vector{Vector{Any}}(undef, length(mid_cells))
    for (k, c) in enumerate(mid_cells)
        ck = JeGeom.cell_key(c)
        if ck in old_set
            src_keys[k] = Any[ck]
            continue
        end
        anc = c
        found = nothing
        while anc.level > 0
            anc = JeGeom.cell_parent(anc)
            ack = JeGeom.cell_key(anc)
            if ack in old_set
                found = ack
                break
            end
        end
        if found !== nothing
            src_keys[k] = Any[found]
        else
            chs = JeGeom.cell_children(c)
            keys = Any[JeGeom.cell_key(ch) for ch in chs]
            all(key -> key in old_set, keys) ||
                error("JeForest transfer: new cell $(ck) has no old parent or children")
            src_keys[k] = keys
        end
    end
    return src_keys
end

function _je_gidx_dest(gidx::Vector{Int64}, gfp::Vector{Int64}, np::Int)
    dest = Vector{Int32}(undef, length(gidx))
    for (i, g) in enumerate(gidx)
        j = searchsortedlast(gfp, g)
        r = clamp(j - 1, 0, np - 1)
        dest[i] = Int32(r)
    end
    return dest
end

function jegeom_forest_adapt!(model::JeForestModel, adapt_flags, inputs,
                              nparts::Integer, rank::Integer, comm)
    old_local_cells = copy(model.local_cells)
    old_local_keys = Any[JeGeom.cell_key(c) for c in old_local_cells]
    F = model.forest
    np = MPI.Comm_size(comm)
    if isempty(adapt_flags)
        _je_forest_refresh!(model, Int(rank), inputs)
        gfp = JeGeom.global_first_quadrant(F)
        base = Int64(gfp[Int(rank) + 1])
        keys = Any[JeGeom.cell_key(c) for c in model.local_cells]
        mid_src = Vector{Vector{Any}}([Any[k] for k in keys])
        gidx = Int64[base + i - 1 for i = 1:length(keys)]
        dest = fill(Int32(rank), length(keys))
        return model, JeTransferPlan(copy(keys), mid_src, gidx, dest,
                                     copy(keys), old_local_keys, base)
    end
    old_set = Set{Any}(old_local_keys)
    length(adapt_flags) == length(old_local_cells) ||
        error("JeForest adapt: flag length $(length(adapt_flags)) != local cells $(length(old_local_cells))")
    CellT = eltype(model.local_cells)
    refine_list = CellT[]
    coarsen_candidates = CellT[]
    for k in eachindex(old_local_cells)
        fl = Int(adapt_flags[k])
        fl == 0 && continue
        if fl == 1
            push!(refine_list, old_local_cells[k])
        elseif fl == 2
            push!(coarsen_candidates, old_local_cells[k])
        end
    end
    coarsen_list = CellT[]
    cset = Set(JeGeom.cell_key(c) for c in coarsen_candidates)
    seen_parents = Set{Any}()
    for c in coarsen_candidates
        c.level == 0 && continue
        p = JeGeom.cell_parent(c)
        pk = JeGeom.cell_key(p)
        pk in seen_parents && continue
        push!(seen_parents, pk)
        chs = JeGeom.cell_children(p)
        if all(ch -> (JeGeom.cell_key(ch) in cset), chs)
            append!(coarsen_list, chs)
        end
    end
    JeGeom.refine!(F, refine_list; periodic = true)
    JeGeom.coarsen!(F, coarsen_list; periodic = true)
    JeGeom.balance!(F; connect = :full)

    gfp_pre = JeGeom.global_first_quadrant(F)
    base_pre = Int64(gfp_pre[Int(rank) + 1])
    mid_cells = JeGeom.local_cells(F)
    mid_keys = Any[JeGeom.cell_key(c) for c in mid_cells]
    mid_src = _je_mid_sources(old_local_keys, old_set, mid_cells)
    mid_gidx = Int64[base_pre + i - 1 for i = 1:length(mid_cells)]
    if np > 1
        JeGeom.partition!(F; allow_coarsening = true)
        gfp_post = JeGeom.global_first_quadrant(F)
    else
        gfp_post = gfp_pre
    end
    mid_dest = _je_gidx_dest(mid_gidx, gfp_post, np)
    _je_forest_refresh!(model, Int(rank), inputs)
    new_keys = Any[JeGeom.cell_key(c) for c in model.local_cells]
    base_post = Int64(gfp_post[Int(rank) + 1])
    plan = JeTransferPlan(mid_keys, mid_src, mid_gidx, mid_dest,
                          new_keys, old_local_keys, base_post)
    return model, plan
end


# ---- state transfer after adaptation -----------------------------------------

@inline function _je_child_halves(child_key, parent_key, ::Val{2})
    dxh = child_key[3] > parent_key[3]
    dyh = child_key[4] > parent_key[4]
    return (dyh ? 1 : 2, dxh ? 2 : 1)
end

@inline function _je_child_halves(child_key, parent_key, ::Val{3})
    dxh = child_key[3] > parent_key[3]
    dyh = child_key[4] > parent_key[4]
    dzh = child_key[5] > parent_key[5]
    return (dxh ? 2 : 1, dzh ? 1 : 2, dyh ? 1 : 2)
end

function _je_pack_element_buf!(q_buf, b, q, mesh, k, ngl, nf, ::NSD_2D)
    conn = mesh.connijk
    base = (b - 1) * ngl * ngl
    @inbounds for f = 1:nf, j = 1:ngl, i = 1:ngl
        l = i + (j - 1) * ngl
        q_buf[base + l, f] = q[conn[k, i, j], f]
    end
    return nothing
end

function _je_pack_element_buf!(q_buf, b, q, mesh, k, ngl, nf, ::NSD_3D)
    conn = mesh.connijk
    nx = ngl
    base = (b - 1) * nx * nx * nx
    @inbounds for f = 1:nf, k3 = 1:ngl, j = 1:ngl, i = 1:ngl
        l = i + (j - 1) * nx + (k3 - 1) * nx * nx
        q_buf[base + l, f] = q[conn[k, i, j, k3], f]
    end
    return nothing
end

function _je_copy_el_buf!(q_el, q_buf, b, ngl, nf, ::NSD_2D)
    np = ngl * ngl
    base = (b - 1) * np
    @inbounds for f = 1:nf, l = 1:np
        q_el[l, f] = q_buf[base + l, f]
    end
    return nothing
end

function _je_copy_el_buf!(q_el, q_buf, b, ngl, nf, ::NSD_3D)
    np = ngl * ngl * ngl
    base = (b - 1) * np
    @inbounds for f = 1:nf, l = 1:np
        q_el[l, f] = q_buf[base + l, f]
    end
    return nothing
end

function _je_add_1d_buf!(q_el, q_buf, b, M, halves, ngl, nf, qx, qxy, ::NSD_2D)
    nx, ny = ngl, ngl
    base = (b - 1) * nx * ny
    cx, cy = halves
    fill!(qx, 0.0)
    @inbounds for iy in 0:ny-1, ix in 0:nx-1
        for jx in 0:nx-1
            w = M[jx+1, ix+1, cx]
            for f = 1:nf
                qx[iy*nx + jx + 1, f] += w * q_buf[base + (ix+1) + iy*nx, f]
            end
        end
    end
    @inbounds for iy in 0:ny-1, jy in 0:ny-1
        for ix in 0:nx-1
            l = (ix+1) + jy*nx
            for f = 1:nf
                q_el[l, f] += M[jy+1, iy+1, cy] * qx[iy*nx + ix + 1, f]
            end
        end
    end
    return nothing
end

function _je_add_1d_buf!(q_el, q_buf, b, M, halves, ngl, nf, qx, qxy, ::NSD_3D)
    nx, ny, nz = ngl, ngl, ngl
    np = nx * ny * nz
    base = (b - 1) * np
    cx, cy, cz = halves
    fill!(qx, 0.0)
    fill!(qxy, 0.0)
    @inbounds for iz in 0:nz-1, iy in 0:ny-1, ix in 0:nx-1
        for jx in 0:nx-1
            w = M[jx+1, ix+1, cx]
            for f = 1:nf
                qx[(iz*ny + iy)*nx + jx + 1, f] +=
                    w * q_buf[base + (ix+1) + iy*nx + iz*nx*ny, f]
            end
        end
    end
    @inbounds for iz in 0:nz-1, iy in 0:ny-1, jy in 0:ny-1
        for ix in 0:nx-1
            for f = 1:nf
                qxy[(iz*ny + jy)*nx + ix + 1, f] +=
                    M[jy+1, iy+1, cy] * qx[(iz*ny + iy)*nx + ix + 1, f]
            end
        end
    end
    @inbounds for iz in 0:nz-1, jz in 0:nz-1
        for iy in 0:ny-1, ix in 0:nx-1
            l = (ix+1) + iy*nx + jz*nx*ny
            for f = 1:nf
                q_el[l, f] += M[jz+1, iz+1, cz] * qxy[(iz*ny + iy)*nx + ix + 1, f]
            end
        end
    end
    return nothing
end

function _je_unpack_el!(q_dst, wcell, wg, mesh, k, block, ngl, nf, ::NSD_2D)
    conn = mesh.connijk
    @inbounds for j = 1:ngl, i = 1:ngl
        l = i + (j - 1) * ngl
        ip = conn[k, i, j]
        wcell[ip] = wg
        for f = 1:nf
            q_dst[ip, f] = block[l, f]
        end
    end
    return nothing
end

function _je_unpack_el!(q_dst, wcell, wg, mesh, k, block, ngl, nf, ::NSD_3D)
    conn = mesh.connijk
    nx = ngl
    @inbounds for k3 = 1:ngl, j = 1:ngl, i = 1:ngl
        l = i + (j - 1) * nx + (k3 - 1) * nx * nx
        ip = conn[k, i, j, k3]
        wcell[ip] = wg
        for f = 1:nf
            q_dst[ip, f] = block[l, f]
        end
    end
    return nothing
end

@inline function _je_mix_u64(x::UInt64)
    x += 0x9e3779b97f4a7c15
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end

@inline function _je_key_bucket(k::NTuple{3,Int64}, np::Int)
    h = UInt64(0x123456789abcdef)
    for v in k
        h = _je_mix_u64(h ⊻ _je_mix_u64(reinterpret(UInt64, v)))
    end
    return Int(h % UInt64(np))
end

@inline function _je_coord_key(x::Float64, y::Float64, z::Float64, inv::Float64)
    return (round(Int64, x * inv), round(Int64, y * inv), round(Int64, z * inv))
end

# Make shared nodes consistent after unpacking: each physical node copy takes
# the value written by the highest global cell index, matching serial unpack.
function _je_sync_transfer_gips!(q_dst, mesh, wcell, nf::Int)
    comm = get_mpi_comm()
    np = MPI.Comm_size(comm)
    npoin = Int(mesh.npoin)
    x = mesh.x; y = mesh.y; z = mesh.z
    maxc = 0.0
    for ip = 1:npoin
        maxc = max(maxc, abs(Float64(x[ip])), abs(Float64(y[ip])),
                   abs(Float64(z[ip])))
    end
    maxc = MPI.Allreduce(maxc, MPI.MAX, comm)
    inv_tol = 1.0 / (1e-10 * max(1.0, maxc))
    rep = Dict{NTuple{3,Int64},Int}()
    for ip = 1:npoin
        k = _je_coord_key(Float64(x[ip]), Float64(y[ip]), Float64(z[ip]), inv_tol)
        old = get(rep, k, 0)
        if old == 0 || wcell[ip] > wcell[old]
            rep[k] = ip
        end
    end
    ns = length(rep)
    keys = Vector{NTuple{3,Int64}}(undef, ns)
    reps = Vector{Int}(undef, ns)
    prios = Vector{Int64}(undef, ns)
    slot_of_key = Dict{NTuple{3,Int64},Int}()
    j = 0
    for (k, ip) in rep
        j += 1
        keys[j] = k
        reps[j] = ip
        prios[j] = wcell[ip]
        slot_of_key[k] = j
    end
    groups = [Int[] for _ = 1:np]
    for s = 1:ns
        o = _je_key_bucket(keys[s], np)
        push!(groups[o + 1], s)
    end
    send_slots = Int[]
    sc = Vector{Int32}(undef, np)
    for o = 1:np
        append!(send_slots, groups[o])
        sc[o] = Int32(length(groups[o]))
    end
    m = length(send_slots)
    send_qx = Vector{Int64}(undef, m)
    send_qy = Vector{Int64}(undef, m)
    send_qz = Vector{Int64}(undef, m)
    send_prio = Vector{Int64}(undef, m)
    send_vals = Vector{Float64}(undef, m * nf)
    for (k, s) in enumerate(send_slots)
        key = keys[s]
        send_qx[k] = key[1]
        send_qy[k] = key[2]
        send_qz[k] = key[3]
        send_prio[k] = prios[s]
        ip = reps[s]
        base = (k - 1) * nf
        for f = 1:nf
            send_vals[base + f] = Float64(q_dst[ip, f])
        end
    end
    rc = MPI.Alltoall(MPI.UBuffer(sc, 1), comm)
    nr = sum(Int.(rc))
    recv_qx = Vector{Int64}(undef, nr)
    recv_qy = Vector{Int64}(undef, nr)
    recv_qz = Vector{Int64}(undef, nr)
    recv_prio = Vector{Int64}(undef, nr)
    MPI.Alltoallv!(MPI.VBuffer(send_qx, sc), MPI.VBuffer(recv_qx, rc), comm)
    MPI.Alltoallv!(MPI.VBuffer(send_qy, sc), MPI.VBuffer(recv_qy, rc), comm)
    MPI.Alltoallv!(MPI.VBuffer(send_qz, sc), MPI.VBuffer(recv_qz, rc), comm)
    MPI.Alltoallv!(MPI.VBuffer(send_prio, sc), MPI.VBuffer(recv_prio, rc), comm)
    rcf = Int32[rc[o] * nf for o = 1:np]
    scf = Int32[sc[o] * nf for o = 1:np]
    recv_vals = Vector{Float64}(undef, nr * nf)
    MPI.Alltoallv!(MPI.VBuffer(send_vals, scf), MPI.VBuffer(recv_vals, rcf), comm)
    best_slot = Dict{NTuple{3,Int64},Int}()
    best_prio = Int64[]
    best_val = Vector{Float64}[]
    for k = 1:nr
        key = (recv_qx[k], recv_qy[k], recv_qz[k])
        s = get(best_slot, key, 0)
        base = (k - 1) * nf
        if s == 0
            push!(best_slot, key => length(best_prio) + 1)
            push!(best_prio, recv_prio[k])
            push!(best_val, recv_vals[base + 1 : base + nf])
        elseif recv_prio[k] > best_prio[s]
            best_prio[s] = recv_prio[k]
            best_val[s] .= @view recv_vals[base + 1 : base + nf]
        end
    end
    back_vals = Vector{Float64}(undef, nr * nf)
    for k = 1:nr
        key = (recv_qx[k], recv_qy[k], recv_qz[k])
        s = best_slot[key]
        base = (k - 1) * nf
        for f = 1:nf
            back_vals[base + f] = best_val[s][f]
        end
    end
    recv_back = Vector{Float64}(undef, m * nf)
    MPI.Alltoallv!(MPI.VBuffer(back_vals, rcf), MPI.VBuffer(recv_back, scf), comm)
    chosen_vals = Matrix{Float64}(undef, ns, nf)
    for (k, s) in enumerate(send_slots)
        base = (k - 1) * nf
        for f = 1:nf
            chosen_vals[s, f] = recv_back[base + f]
        end
    end
    for ip = 1:npoin
        key = _je_coord_key(Float64(x[ip]), Float64(y[ip]), Float64(z[ip]), inv_tol)
        s = slot_of_key[key]
        for f = 1:nf
            q_dst[ip, f] = chosen_vals[s, f]
        end
    end
    return nothing
end

"""
    jegeom_transfer_q!(q_dst, q_src, mesh_dst, mesh_src, plan, interp, project, SD)

Transfer the state from the old local mesh to the new local mesh. Refined and
coarsened cells are transferred locally first; the result is then migrated to
the rank that owns the cell after the p4est partition.
"""
function jegeom_transfer_q!(q_dst, q_src, mesh_dst, mesh_src,
                            plan::JeTransferPlan, interp, project, SD)
    ngl = Int(mesh_dst.ngl)
    nf = size(q_dst, 2)
    Dval = SD isa NSD_2D ? Val(2) : Val(3)
    npt = SD isa NSD_2D ? ngl * ngl : ngl * ngl * ngl
    comm = get_mpi_comm()
    np = MPI.Comm_size(comm)
    length(plan.old_local_keys) == mesh_src.nelem ||
        error("JeForest transfer: plan has $(length(plan.old_local_keys)) old cells, mesh has $(mesh_src.nelem)")
    old_idx = Dict{Any,Int}(key => i for (i, key) in enumerate(plan.old_local_keys))
    buf_map = Dict{Any,Int}()
    buf_keys = Any[]
    for srcs in plan.mid_src, key in srcs
        haskey(buf_map, key) && continue
        haskey(old_idx, key) ||
            error("JeForest transfer: missing old local cell $key")
        push!(buf_keys, key)
        buf_map[key] = length(buf_keys)
    end
    q_buf = Matrix{Float64}(undef, length(buf_keys) * npt, nf)
    for (b, key) in enumerate(buf_keys)
        _je_pack_element_buf!(q_buf, b, q_src, mesh_src, old_idx[key], ngl, nf, SD)
    end

    nmid = length(plan.mid_keys)
    send_cells = zeros(Int, np)
    for d in plan.mid_dest
        send_cells[Int(d) + 1] += 1
    end
    send_data = [Vector{Float64}(undef, send_cells[d] * npt * nf) for d = 1:np]
    send_gidx = [Vector{Int64}(undef, send_cells[d]) for d = 1:np]
    ptr_d = zeros(Int, np)
    ptr_g = zeros(Int, np)
    qx = Matrix{Float64}(undef, npt, nf)
    qxy = SD isa NSD_2D ? nothing : Matrix{Float64}(undef, npt, nf)
    q_el = Matrix{Float64}(undef, npt, nf)
    for k = 1:nmid
        srcs = plan.mid_src[k]
        newkey = plan.mid_keys[k]
        newlev = Int(newkey[2])
        if length(srcs) == 1
            key = srcs[1]
            oldlev = Int(key[2])
            b = buf_map[key]
            if oldlev == newlev
                _je_copy_el_buf!(q_el, q_buf, b, ngl, nf, SD)
            elseif oldlev + 1 == newlev
                fill!(q_el, 0.0)
                halves = _je_child_halves(newkey, key, Dval)
                _je_add_1d_buf!(q_el, q_buf, b, interp, halves, ngl, nf,
                                qx, qxy, SD)
            else
                error("JeForest transfer: unsupported level jump $oldlev -> $newlev")
            end
        else
            fill!(q_el, 0.0)
            for key in srcs
                b = buf_map[key]
                halves = _je_child_halves(key, newkey, Dval)
                _je_add_1d_buf!(q_el, q_buf, b, project, halves, ngl, nf,
                                qx, qxy, SD)
            end
        end
        d = Int(plan.mid_dest[k]) + 1
        ptr_g[d] += 1
        send_gidx[d][ptr_g[d]] = plan.mid_gidx[k]
        off = ptr_d[d] * npt * nf
        copyto!(send_data[d], off + 1, q_el, 1, npt * nf)
        ptr_d[d] += 1
    end

    send_cell_counts = Int32[send_cells[d] for d = 1:np]
    recv_cell_counts = MPI.Alltoall(MPI.UBuffer(send_cell_counts, 1), comm)
    nrecv = sum(recv_cell_counts)
    recv_gidx = Vector{Int64}(undef, nrecv)
    send_gflat = reduce(vcat, send_gidx; init = Int64[])
    MPI.Alltoallv!(MPI.VBuffer(send_gflat, send_cell_counts),
                   MPI.VBuffer(recv_gidx, recv_cell_counts), comm)
    send_dcounts = Int32[send_cells[d] * npt * nf for d = 1:np]
    recv_dcounts = Int32[recv_cell_counts[d] * npt * nf for d = 1:np]
    send_dflat = reduce(vcat, send_data; init = Float64[])
    recv_dflat = Vector{Float64}(undef, sum(recv_dcounts))
    MPI.Alltoallv!(MPI.VBuffer(send_dflat, send_dcounts),
                   MPI.VBuffer(recv_dflat, recv_dcounts), comm)

    lcells = Vector{Int}(undef, nrecv)
    for j = 1:nrecv
        lc = Int(recv_gidx[j] - plan.dst_base) + 1
        (1 <= lc <= mesh_dst.nelem) ||
            error("JeForest transfer: received cell index $(recv_gidx[j]) outside local range")
        lcells[j] = lc
    end
    ord = sortperm(lcells)
    block = Matrix{Float64}(undef, npt, nf)
    wcell = zeros(Int64, Int(mesh_dst.npoin))
    for j in ord
        off = (j - 1) * npt * nf
        copyto!(block, 1, recv_dflat, off + 1, npt * nf)
        wg = Int64(plan.dst_base) + Int64(lcells[j])
        _je_unpack_el!(q_dst, wcell, wg, mesh_dst, lcells[j], block, ngl, nf, SD)
    end
    _je_sync_transfer_gips!(q_dst, mesh_dst, wcell, nf)
    return nothing
end

# Fill gip2owner for a distributed JeGeom forest mesh from the entity owners
# computed during local model construction.
function _je_assign_gip_owner!(mesh::St_mesh, model::JeForestModel, rank::Int, backend)
    npoin = Int(mesh.npoin)
    ngl = Int(mesh.ngl)
    ngl2 = ngl - 2
    nli = Int(mesh.npoin_linear)
    length(model.vertex_owner) == nli ||
        error("JeForest gip owner: local vertex count $(length(model.vertex_owner)) != $nli")
    owner = KernelAbstractions.zeros(backend, TInt, Int64(npoin))
    for ip = 1:nli
        owner[ip] = TInt(model.vertex_owner[ip])
    end
    if ngl2 > 0
        nedges = Int(mesh.nedges)
        length(model.edge_owner) == nedges ||
            error("JeForest gip owner: local edge count $(length(model.edge_owner)) != $nedges")
        for iedge = 1:nedges
            o = TInt(model.edge_owner[iedge])
            for l = 2:ngl-1
                owner[mesh.poin_in_edge[iedge, l]] = o
            end
        end
        nfaces_int = 0
        if mesh.nsd > 2
            nfaces = Int(mesh.nfaces)
            length(model.face_owner) == nfaces ||
                error("JeForest gip owner: local face count $(length(model.face_owner)) != $nfaces")
            for iface = 1:nfaces
                o = TInt(model.face_owner[iface])
                for l = 2:ngl-1, m = 2:ngl-1
                    owner[mesh.poin_in_face[iface, l, m]] = o
                end
            end
            nfaces_int = nfaces * ngl2 * ngl2
        end
        nelem = Int(mesh.nelem)
        el_block = ngl2^Int(mesh.nsd)
        ip0 = nli + nedges * ngl2 + nfaces_int
        nlast = ip0 + nelem * el_block
        nlast == npoin ||
            error("JeForest gip owner: node layout mismatch ($nlast vs $npoin)")
        for iel = 1:nelem
            b0 = ip0 + (iel - 1) * el_block
            for q = 1:el_block
                owner[b0 + q] = TInt(rank)
            end
        end
    end
    return owner
end

const _JE_OPP_FACE_2D = (2, 1, 4, 3)
const _JE_OPP_FACE_3D = (2, 1, 4, 3, 6, 5)

function _je_face_slice_2d(conn, iel::Integer, f::Integer, ngl::Integer)
    if f == 1
        return reshape(conn[iel, 1, 1:ngl], :)
    elseif f == 2
        return reshape(conn[iel, ngl, 1:ngl], :)
    elseif f == 3
        return reshape(conn[iel, 1:ngl, ngl], :)
    elseif f == 4
        return reshape(conn[iel, 1:ngl, 1], :)
    end
    error("_je_face_slice_2d: bad face $f")
end

function _je_face_slice_3d(conn, iel::Integer, f::Integer, ngl::Integer)
    if f == 1
        return reshape(conn[iel, 1:ngl, 1, 1:ngl], :)
    elseif f == 2
        return reshape(conn[iel, 1:ngl, ngl, 1:ngl], :)
    elseif f == 3
        return reshape(conn[iel, 1:ngl, 1:ngl, 1], :)
    elseif f == 4
        return reshape(conn[iel, 1:ngl, 1:ngl, ngl], :)
    elseif f == 5
        return reshape(conn[iel, ngl, 1:ngl, 1:ngl], :)
    elseif f == 6
        return reshape(conn[iel, 1, 1:ngl, 1:ngl], :)
    end
    error("_je_face_slice_3d: bad face $f")
end

function je_build_ncf!(mesh, model::JeForestModel, backend, comm, rank::Int,
                       ngl::Int, pelm2elm)
    dc = model.lmodel.dc
    T = TInt
    local_gids = model.lmodel.parent_maps[end]
    gid2local = Dict{Int64,Int}(Int64(glocal) => i for (i, glocal) in enumerate(local_gids))

    ncf = Vector{Vector{T}}()
    ncf_pg = Vector{Vector{T}}()
    ncf_cg = Vector{Vector{T}}()
    gpelm = Int64[]; gpfacets = Int64[]; gpfacets_owner = Int64[]
    gcelm = Int64[]; gcfacets = Int64[]; gcfacets_owner = Int64[]

    for n in model.ncf
        fl = get(gid2local, n.fine_gid, 0)
        cl = get(gid2local, n.coarse_gid, 0)
        if fl > 0 && cl > 0
            if dc == 2
                push!(ncf, T[fl, cl, n.parent_facet, n.half1])
            else
                push!(ncf, T[fl, cl, n.parent_facet, n.half1, n.half2])
            end
        elseif fl > 0
            if dc == 2
                push!(ncf_pg, T[fl, n.parent_facet, n.half1])
            else
                push!(ncf_pg, T[fl, n.parent_facet, n.half1, n.half2])
            end
            push!(gpelm, n.coarse_gid)
            push!(gpfacets, n.parent_facet)
            push!(gpfacets_owner, n.coarse_owner)
        elseif cl > 0
            if dc == 2
                push!(ncf_cg, T[cl, n.parent_facet, n.half1])
            else
                push!(ncf_cg, T[cl, n.parent_facet, n.half1, n.half2])
            end
            push!(gcelm, n.fine_gid)
            push!(gcfacets, n.parent_facet)
            push!(gcfacets_owner, n.fine_owner)
        end
    end

    if !isempty(gpfacets_owner)
        ord = sortperm(gpfacets_owner)
        gpelm = gpelm[ord]; gpfacets = gpfacets[ord]
        gpfacets_owner = gpfacets_owner[ord]; ncf_pg = ncf_pg[ord]
    end
    if !isempty(gcfacets_owner)
        ord = sortperm(gcfacets_owner)
        gcelm = gcelm[ord]; gcfacets = gcfacets[ord]
        gcfacets_owner = gcfacets_owner[ord]; ncf_cg = ncf_cg[ord]
    end

    mesh.non_conforming_facets = ncf
    mesh.non_conforming_facets_parents_ghost = ncf_pg
    mesh.non_conforming_facets_children_ghost = ncf_cg
    mesh.num_ncf = length(ncf)
    mesh.num_ncf_pg = length(ncf_pg)
    mesh.num_ncf_cg = length(ncf_cg)

    mesh.pgip_ghost, mesh.pgip_owner =
        get_ghost_ips(gpelm, gpfacets, gpfacets_owner, mesh.connijk,
                      pelm2elm, mesh.ip2gip, ngl, 1, comm, mesh.SD)
    mesh.pgip_local = send_and_receive(mesh.pgip_ghost, mesh.pgip_owner, comm)[1]
    mesh.cgip_ghost, mesh.cgip_owner =
        get_ghost_ips(gcelm, gcfacets, gcfacets_owner, mesh.connijk,
                      pelm2elm, mesh.ip2gip, ngl, 2, comm, mesh.SD)
    mesh.cgip_local = send_and_receive(mesh.cgip_ghost, mesh.cgip_owner, comm)[1]
    mesh.q_local_c = KernelAbstractions.zeros(backend, TFloat, length(mesh.cgip_local))

    if dc == 2
        mesh.cip = KernelAbstractions.zeros(backend, T, 0)
        mesh.pip = KernelAbstractions.zeros(backend, T, 0)
        mesh.lfid = KernelAbstractions.zeros(backend, T, 0)
        mesh.half1 = KernelAbstractions.zeros(backend, T, 0)
        mesh.half2 = KernelAbstractions.zeros(backend, T, 0)
        mesh.cip_pg = KernelAbstractions.zeros(backend, T, 0)
        mesh.lfid_pg = KernelAbstractions.zeros(backend, T, 0)
        mesh.half1_pg = KernelAbstractions.zeros(backend, T, 0)
        mesh.half2_pg = KernelAbstractions.zeros(backend, T, 0)
        mesh.pip_cg = KernelAbstractions.zeros(backend, T, 0)
        mesh.lfid_cg = KernelAbstractions.zeros(backend, T, 0)
        mesh.half1_cg = KernelAbstractions.zeros(backend, T, 0)
        mesh.half2_cg = KernelAbstractions.zeros(backend, T, 0)

        mesh.IPc_list = KernelAbstractions.zeros(backend, T, ngl, mesh.num_ncf)
        mesh.IPp_list = KernelAbstractions.zeros(backend, T, ngl, mesh.num_ncf)
        mesh.IPc_list_pg = KernelAbstractions.zeros(backend, T, ngl, mesh.num_ncf_pg)
        mesh.IPp_list_cg = KernelAbstractions.zeros(backend, T, ngl, mesh.num_ncf_cg)
        for (idx, e) in enumerate(ncf)
            cid, pid, pf, half = e
            mesh.IPc_list[:, idx] .= _je_face_slice_2d(mesh.connijk, cid,
                                                       _JE_OPP_FACE_2D[pf], ngl)
            mesh.IPp_list[:, idx] .= _je_face_slice_2d(mesh.connijk, pid, pf, ngl)
        end
        for (idx, e) in enumerate(ncf_pg)
            cid, pf, half = e
            mesh.IPc_list_pg[:, idx] .= _je_face_slice_2d(mesh.connijk, cid,
                                                          _JE_OPP_FACE_2D[pf], ngl)
        end
        for (idx, e) in enumerate(ncf_cg)
            pid, pf, half = e
            mesh.IPp_list_cg[:, idx] .= _je_face_slice_2d(mesh.connijk, pid, pf, ngl)
        end
    else
        mesh.cip = T[x[1] for x in ncf]
        mesh.pip = T[x[2] for x in ncf]
        mesh.lfid = T[x[3] for x in ncf]
        mesh.half1 = T[x[4] for x in ncf]
        mesh.half2 = T[x[5] for x in ncf]
        mesh.cip_pg = T[x[1] for x in ncf_pg]
        mesh.lfid_pg = T[x[2] for x in ncf_pg]
        mesh.half1_pg = T[x[3] for x in ncf_pg]
        mesh.half2_pg = T[x[4] for x in ncf_pg]
        mesh.pip_cg = T[x[1] for x in ncf_cg]
        mesh.lfid_cg = T[x[2] for x in ncf_cg]
        mesh.half1_cg = T[x[3] for x in ncf_cg]
        mesh.half2_cg = T[x[4] for x in ncf_cg]

        ngl2 = ngl * ngl
        mesh.IPc_list = KernelAbstractions.zeros(backend, T, ngl2, mesh.num_ncf)
        mesh.IPp_list = KernelAbstractions.zeros(backend, T, ngl2, mesh.num_ncf)
        mesh.IPc_list_pg = KernelAbstractions.zeros(backend, T, ngl2, mesh.num_ncf_pg)
        mesh.IPp_list_cg = KernelAbstractions.zeros(backend, T, ngl2, mesh.num_ncf_cg)
        for (idx, e) in enumerate(ncf)
            cid, pid, pf, h1, h2 = e
            mesh.IPc_list[:, idx] .= _je_face_slice_3d(mesh.connijk, cid,
                                                       _JE_OPP_FACE_3D[pf], ngl)
            mesh.IPp_list[:, idx] .= _je_face_slice_3d(mesh.connijk, pid, pf, ngl)
        end
        for (idx, e) in enumerate(ncf_pg)
            cid, pf, h1, h2 = e
            mesh.IPc_list_pg[:, idx] .= _je_face_slice_3d(mesh.connijk, cid,
                                                          _JE_OPP_FACE_3D[pf], ngl)
        end
        for (idx, e) in enumerate(ncf_cg)
            pid, pf, h1, h2 = e
            mesh.IPp_list_cg[:, idx] .= _je_face_slice_3d(mesh.connijk, pid, pf, ngl)
        end
    end
    return nothing
end

function _je_wrap_forest_model(md, F, rank::Int, inputs,
                               nparts::Int = 1,
                               per::Union{Nothing,JeGeom.Periodicity} = nothing)
    m = JeGeom.domain(md)
    dc0 = JeGeom.ncell_dims(m)
    dp0 = size(JeGeom.coords(m), 1)
    jl = JeGeom.labels(m)
    tag_names, _ = _jegeom_tag_names(jl, dc0, jl.d_to_dface_to_entity)
    empty_conn = _conn(Vector{Vector{Int64}}())
    local0 = JeLocalModel(dc0, dp0, empty_conn, zeros(dp0, 0),
                          empty_conn, empty_conn, empty_conn, empty_conn,
                          empty_conn, empty_conn, Vector{Vector{Int64}}(),
                          Int64[], tag_names, Vector{Vector{Int32}}())
    model = JeForestModel(md, F, per, JeGeom.Cell{dc0}[], local0,
                          JeForestNcf[], tag_names, Int64[], Int64[], Int64[])
    _je_forest_refresh!(model, rank, inputs)
    return model
end

function jegeom_forest_load(inputs, forest_file::AbstractString,
                            nparts::Integer, rank::Integer)
    comm = get_mpi_comm()
    ctx = JeGeom.Context(comm, MPI.Comm_rank(comm), MPI.Comm_size(comm))
    md = JeGeom.read_gmsh(ctx, String(inputs[:gmsh_filename]))
    m = JeGeom.domain(md)
    ct = JeGeom.cell_type(m)
    (ct isa JeGeom.Quad4 || ct isa JeGeom.Hex8) ||
        error("JeGeom native forest: unsupported cell type $(typeof(ct))")
    per = _je_build_periodicity(md)
    F = JeGeom.load_forest(md, String(forest_file);
                           per = per, scheme = :ncf, comm = comm)
    if MPI.Comm_size(comm) > 1
        JeGeom.partition!(F; allow_coarsening = true)
    end
    return _je_wrap_forest_model(md, F, Int(rank), inputs, Int(nparts), per)
end
