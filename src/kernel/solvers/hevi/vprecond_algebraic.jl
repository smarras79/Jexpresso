#=============================================================================
 vprecond_algebraic.jl -- topology-free vertical preconditioner for the
                          five-field IMEX3D stage solve
                          (:imex_precond => :algebraic).

 WHY
 ---
 The built-in five-field preconditioner (`IMEX3DPrecond`) is HEVI's vertical
 operator factorised as one banded matrix PER COLUMN. That needs every column
 whole and regular from floor to lid, which a non-conforming (AMR) mesh does not
 give: fine columns end at a refinement interface, hanging nodes sit on coarse
 nodes, and `build_column_comm` cannot cover the (column, level) slots.

 This builds the SAME operator, I - gdt*A_v with A_v the vertical-only acoustic
 operator (`build_hevi_operator(...; full = false)`), as one sparse matrix over
 the rank's points, by probing A_v itself -- so it inherits every detail of the
 discretisation (flux form, metric terms, wall rows, gamma_rho, and the
 non-conforming gather/scatter that hevi_apply_A! applies under :ladapt) without
 re-deriving any of it -- and factorises it with a sparse LU. No column, level
 or ownership structure is used anywhere. This is the five-field counterpart of
 the :hvlu prototype (imex_amg_wt, loworder_schur_pc.jl), which assembled the
 scalar Schur operator with zeta chains only and matched the column solve
 bit for bit.

 PROBING
 -------
 A_v couples a point to the points on the same zeta line of each element that
 holds it, and, on a non-conforming mesh, to the face points of the facet it
 hangs on (gather before the DSS, scatter after the mass division). Its pattern
 is therefore Sc * Sg * Sl (zeta lines first, then gather, then scatter,
 each with the identity). Columns that share no row get one colour; one application of A_v
 per colour and per field recovers every entry.

 SCOPE (for now)
 ---------------
 One rank. Periodic copies of a point (same mesh.ip2gip) are one unknown. The
 multi-rank version needs the p4est multiplicity fix first (columns.jl,
 check_columnar_partition).
=============================================================================#

mutable struct AlgVertPrecond
    opv::Any
    pvars::Vector{Int}
    qslot::Vector{Int}
    uid::Vector{Int}          # local point -> unknown id (periodic copies share)
    rep::Vector{Int}          # unknown id -> one local point
    nu::Int
    Av::SparseMatrixCSC{Float64, Int}
    gdt::Float64
    fac::Any
    rhs::Vector{Float64}
    sol::Vector{Float64}
    ncolors::Int
    tbuild::Float64
    nfactor::Int
    vcache::Any               # vector assembler (several ranks), or nothing
    invmult::Vector{Float64}  # 1 / copies of each point over all ranks
    tmp::Vector{Float64}
    minv_probe::Vector{Float64}   # the 1/mass the probe divided by (local at several ranks)
    hang_u::BitVector             # unknowns hanging on one of this rank's facets
end

function _algvp_pattern(mesh, uid, nu; with_nc::Bool = true)
    nelem = Int(mesh.nelem); ngl = Int(mesh.ngl); conn = mesh.connijk
    # zeta lines (with the identity)
    I = Int[]; J = Int[]
    sizehint!(I, nelem * ngl^4); sizehint!(J, nelem * ngl^4)
    line = zeros(Int, ngl)
    @inbounds for e = 1:nelem, j = 1:ngl, i = 1:ngl
        for k = 1:ngl
            line[k] = uid[conn[e, i, j, k]]
        end
        for a in line, b in line
            push!(I, a); push!(J, b)
        end
    end
    Sl = sparse(I, J, trues(length(I)), nu, nu, |)
    # non-conforming facets: child face points <-> parent face points
    Ig = collect(1:nu); Jg = collect(1:nu)
    if with_nc && hasproperty(mesh, :non_conforming_facets) && !isempty(mesh.non_conforming_facets)
        for idx = 1:length(mesh.non_conforming_facets)
            ipc = @view mesh.IPc_list[:, idx]
            ipp = @view mesh.IPp_list[:, idx]
            for c in ipc, p in ipp
                (c > 0 && p > 0) || continue
                push!(Ig, uid[p]); push!(Jg, uid[c])      # gather: child -> parent
            end
        end
    end
    Sg = sparse(Ig, Jg, trues(length(Ig)), nu, nu, |)
    Sc = sparse(Jg, Ig, trues(length(Ig)), nu, nu, |)    # scatter: parent -> child
    to_f(S) = SparseMatrixCSC{Float64, Int}(S)
    # operator order: zeta lines on V, then gather to parents, then scatter to children
    PA = to_f(Sc) * to_f(Sg) * to_f(Sl)
    return PA
end

# Child face points of parent facet lfid, in DSS_nc_gather_rhs!'s order (k, j, i nest)
function _algvp_face_nodes(lfid, ngl)
    if lfid == 1;     l = 1:ngl; m = ngl:ngl; n = 1:ngl     # front
    elseif lfid == 2; l = 1:ngl; m = 1:1;     n = 1:ngl     # back
    elseif lfid == 3; l = 1:ngl; m = 1:ngl;   n = ngl:ngl   # bottom
    elseif lfid == 4; l = 1:ngl; m = 1:ngl;   n = 1:1       # top
    elseif lfid == 5; l = 1:1;   m = 1:ngl;   n = 1:ngl     # right
    else;             l = ngl:ngl; m = 1:ngl; n = 1:ngl     # left
    end
    return [(i, j, k) for k in n for j in m for i in l]
end

# The model's non-conforming treatment, exactly as DSS_nc_gather_rhs! /
# DSS_nc_scatter_rhs! / conformity4ncf_q! apply it (one rank's facets):
#   Sseq  the scatter, facet by facet IN ORDER: every child face point becomes the
#         interpolation of the parent face points' CURRENT values, so a later facet
#         overwrites an earlier one and a hanging parent composes (nested levels);
#   Gt    the gather: slot (f, i) -- facet f's child element's own value at face
#         point i -- goes to the parent face points with the interpolation weights,
#         once per facet that lists it as hanging;
#   Gm    the same gather of the element mass M0_e(i) q(i) (conformity4ncf_q!).
# With A0 the probe WITHOUT gather/scatter and E the probed slot values,
#   A_nc = Sseq (A0 + Minv Gt E),   input projection Tin = Sseq Minv (M0 + Gm).
# A dictionary-of-pairs W (one interpolation per hanging point) is only right when no
# point hangs on two facets: a forced level-2 refinement next to level 1 broke it
# (2.7e-3 off the operator on one rank, GMRES then stalled).
# LGL nodes on [-1, 1], ascending
function _algvp_lgl_nodes(ngl)
    N = ngl - 1
    x = [-cospi(k / N) for k = 0:N]; xold = fill(2.0, ngl); P = zeros(ngl, ngl)
    while maximum(abs.(x .- xold)) > 1.0e-15
        xold .= x
        P[:, 1] .= 1.0; P[:, 2] .= x
        for k = 2:N
            P[:, k + 1] .= ((2k - 1) .* x .* P[:, k] .- (k - 1) .* P[:, k - 1]) ./ k
        end
        x .= xold .- (x .* P[:, ngl] .- P[:, N]) ./ (ngl .* P[:, ngl])
    end
    return x
end

# Every facet this rank can treat, in the order DSS_nc_scatter_rhs! sets their
# hanging points, with w[i, j] the weight of parent face slot j in child face slot i:
#   own facets (child and parent element local): the model's interpolation;
#   facets whose parent element is on another rank: only the parent face points that
#   coincide with child nodes (xi = -1, 0, 1 at ngl = 5: 3 x 3 of the 5 x 5) exist on
#   this rank, so the hanging points are interpolated from those (degree 2 instead
#   of 4) -- an approximation, but local and the same in the scatter and the gather.
function _algvp_facet_list(mesh, params, uid, idof)
    ngl = Int(mesh.ngl); ng2 = ngl^2; interp = params.interp
    ξ = _algvp_lgl_nodes(ngl)
    L = NamedTuple{(:child, :lfid, :cip, :puid, :hang, :w),
                   Tuple{Int, Int, Vector{Int}, Vector{Int}, BitVector, Matrix{Float64}}}[]
    function fullw(h1, h2)
        w = zeros(ng2, ng2)
        for i2 = 1:ngl, i1 = 1:ngl, j2 = 1:ngl, j1 = 1:ngl
            w[i1 + (i2 - 1) * ngl, j1 + (j2 - 1) * ngl] = interp[i1, j1, h1] * interp[i2, j2, h2]
        end
        return w
    end
    for (f, ncf) in enumerate(mesh.non_conforming_facets)
        child, _, lfid, h1, h2 = ncf
        cip = Int.(mesh.IPc_list[:, f]); pip = Int.(mesh.IPp_list[:, f])
        any(iszero, pip) && continue
        push!(L, (child = Int(child), lfid = Int(lfid), cip = cip, puid = [uid[p] for p in pip],
                  hang = BitVector(cip .!= pip), w = fullw(h1, h2)))
    end
    if hasproperty(mesh, :non_conforming_facets_parents_ghost)
        # child node positions in the parent's coordinate, and the parent nodes they hit
        xc = [sum(interp[i, j, h] * ξ[j] for j = 1:ngl) for i = 1:ngl, h = 1:size(interp, 3)]
        J  = [j for j = 1:ngl if any(abs(xc[i, h] - ξ[j]) < 1.0e-10 for i = 1:ngl, h = 1:size(interp, 3))]
        lag(x, k) = prod((x - ξ[J[m]]) / (ξ[J[k]] - ξ[J[m]]) for m = 1:length(J) if m != k; init = 1.0)
        npg = length(mesh.non_conforming_facets_parents_ghost); nacc = 0; why = ""
        for (idx, ncf) in enumerate(mesh.non_conforming_facets_parents_ghost)
            child, lfid, h1, h2 = ncf
            cip = Int.(mesh.IPc_list_pg[:, idx])
            any(iszero, cip) && (why = "zero child ip"; continue)
            pg = [Int(mesh.pgip_ghost[(idx - 1) * ng2 + j]) for j = 1:ng2]
            pu = [get(idof, g, 0) for g in pg]
            if !all(pu[ja + (jb - 1) * ngl] != 0 for ja in J, jb in J)
                why = "parent slots present: " * join(findall(!iszero, pu), ",") * "  child gids " *
                      join(Int.(mesh.ip2gip[cip[1:3]]), ",") * "  parent gids " * join(pg[1:3], ",")
                continue
            end
            nacc += 1
            w = zeros(ng2, ng2)
            for i2 = 1:ngl, i1 = 1:ngl, (kb, jb) in enumerate(J), (ka, ja) in enumerate(J)
                w[i1 + (i2 - 1) * ngl, ja + (jb - 1) * ngl] = lag(xc[i1, h1], ka) * lag(xc[i2, h2], kb)
            end
            push!(L, (child = Int(child), lfid = Int(lfid), cip = cip, puid = pu,
                      hang = BitVector([Int(mesh.ip2gip[cip[i]]) != pg[i] for i = 1:ng2]), w = w))
        end
        npg > 0 && println("   [algpc] rank ", MPI.Comm_rank(MPI.COMM_WORLD), ": ", npg, " ghost-parent facets, ", nacc,
                           " used, coinciding parent nodes ", J, nacc < npg ? "; last rejected: " * why : "")
    end
    return L
end

# The model's non-conforming treatment, exactly as DSS_nc_gather_rhs! /
# DSS_nc_scatter_rhs! / conformity4ncf_q! apply it (one rank's facets):
#   Sseq  the scatter, facet by facet IN ORDER: every child face point becomes the
#         interpolation of the parent face points' CURRENT values, so a later facet
#         overwrites an earlier one and a hanging parent composes (nested levels);
#   Gt    the gather: slot (f, i) -- facet f's child element's own value at face
#         point i -- goes to the parent face points with the interpolation weights,
#         once per facet that lists it as hanging;
#   Gm    the same gather of the element mass M0_e(i) q(i) (conformity4ncf_q!).
# With A0 the probe WITHOUT gather/scatter and E the probed slot values,
#   A_nc = Sseq (A0 + Minv Gt E),   input projection Tin = Sseq Minv (M0 + Gm).
# A dictionary-of-pairs W (one interpolation per hanging point) is only right when no
# point hangs on two facets: a forced level-2 refinement next to level 1 broke it
# (2.7e-3 off the operator on one rank, GMRES then stalled).
# Every facet this rank can treat, in the order DSS_nc_scatter_rhs! sets their
# hanging points: its own (child and parent element local), then those whose parent
# element is on another rank -- their parent face points coincide with child nodes,
# so they are this rank's shared copies and the facet is handled like an own one
# (with the parent element's share missing from those rows, as at any shared point).
function _algvp_facet_list(mesh, uid, idof)
    ngl = Int(mesh.ngl); ng2 = ngl^2
    L = NamedTuple{(:child, :lfid, :h1, :h2, :cip, :puid, :hang),
                   Tuple{Int, Int, Int, Int, Vector{Int}, Vector{Int}, BitVector}}[]
    for (f, ncf) in enumerate(mesh.non_conforming_facets)
        child, _, lfid, h1, h2 = ncf
        cip = Int.(mesh.IPc_list[:, f]); pip = Int.(mesh.IPp_list[:, f])
        any(iszero, pip) && continue
        push!(L, (child = Int(child), lfid = Int(lfid), h1 = Int(h1), h2 = Int(h2), cip = cip,
                  puid = [uid[p] for p in pip], hang = BitVector(cip .!= pip)))
    end
    if hasproperty(mesh, :non_conforming_facets_parents_ghost)
        for (idx, ncf) in enumerate(mesh.non_conforming_facets_parents_ghost)
            child, lfid, h1, h2 = ncf
            cip = Int.(mesh.IPc_list_pg[:, idx])
            pg  = [Int(mesh.pgip_ghost[(idx - 1) * ng2 + j]) for j = 1:ng2]
            pu  = [get(idof, g, 0) for g in pg]
            (any(iszero, pu) || any(iszero, cip)) && continue
            push!(L, (child = Int(child), lfid = Int(lfid), h1 = Int(h1), h2 = Int(h2), cip = cip, puid = pu,
                      hang = BitVector([Int(mesh.ip2gip[cip[i]]) != pg[i] for i = 1:ng2])))
        end
    end
    return L
end

# The model's non-conforming treatment, exactly as DSS_nc_gather_rhs! /
# DSS_nc_scatter_rhs! / conformity4ncf_q! apply it, over the facets of L:
#   Sseq  the scatter, facet by facet IN ORDER: every child face point becomes the
#         interpolation of the parent face points' CURRENT values, so a later facet
#         overwrites an earlier one and a hanging parent composes (nested levels);
#   Gt    the gather: slot (f, i) -- facet f's child element's own value at face
#         point i -- goes to the parent face points with the interpolation weights,
#         once per facet that lists it as hanging;
#   Gm    the same gather of the element mass M0_e(i) q(i) (conformity4ncf_q!).
# With A0 the probe WITHOUT gather/scatter and E the probed slot values,
#   A_nc = Sseq (A0 + Minv Gt E),   input projection Tin = Sseq Minv (M0 + Gm).
# A dictionary-of-pairs W (one interpolation per hanging point) is only right when no
# point hangs on two facets: a forced level-2 refinement next to level 1 broke it
# (2.7e-3 off the operator on one rank, GMRES then stalled).
function _algvp_nc_ops(mesh, params, uid, nu, L; ncw::Symbol = :full)
    ngl = Int(mesh.ngl); ng2 = ngl^2; interp = params.interp
    ω = params.ω; Je = params.metrics.Je
    nfs = length(L)
    rows = Dict{Int, Dict{Int, Float64}}()
    Ig = Int[]; Jg = Int[]; Vg = Float64[]
    Im = Int[]; Jm = Int[]; Vm = Float64[]
    hanging = falses(nu)
    wts = zeros(ng2)
    lonce = get(ENV, "JEXPRESSO_NC_GATHER_ONCE", "1") == "1"   # as the gather plan: each (cell, node) once
    seen  = Set{Tuple{Int, Int}}()
    for (f, F) in enumerate(L)
        fn = _algvp_face_nodes(F.lfid, ngl)
        newrows = Vector{Union{Nothing, Dict{Int, Float64}}}(nothing, ng2)
        for i2 = 1:ngl, i1 = 1:ngl
            i = i1 + (i2 - 1) * ngl
            c = F.cip[i]; c == 0 && continue
            for j = 1:ng2
                wts[j] = F.w[i, j]
            end
            if ncw === :nearest && F.hang[i]
                jb = argmax(wts); fill!(wts, 0.0); wts[jb] = 1.0
            end
            d = Dict{Int, Float64}()
            for j = 1:ng2
                w = wts[j]; w == 0.0 && continue
                up = F.puid[j]
                r = get(rows, up, nothing)
                if r === nothing
                    d[up] = get(d, up, 0.0) + w
                else
                    for (k, v) in r
                        d[k] = get(d, k, 0.0) + w * v
                    end
                end
            end
            newrows[i] = d
            if F.hang[i]
                uc = uid[c]; hanging[uc] = true
                # JEXPRESSO_NC_GATHER_ONCE: the gather takes each (child element, point) once
                if lonce
                    key = (F.child, c)
                    key in seen && continue
                    push!(seen, key)
                end
                ii, jj, kk = fn[i]
                mc = ω[ii] * ω[jj] * ω[kk] * Je[F.child, ii, jj, kk]
                for j = 1:ng2
                    w = wts[j]; w == 0.0 && continue
                    up = F.puid[j]
                    push!(Ig, up); push!(Jg, (f - 1) * ng2 + i); push!(Vg, w)
                    push!(Im, up); push!(Jm, uc); push!(Vm, w * mc)
                end
            end
        end
        for i = 1:ng2
            newrows[i] === nothing && continue
            rows[uid[F.cip[i]]] = newrows[i]
        end
    end
    Is = Int[]; Js = Int[]; Vs = Float64[]
    for u = 1:nu
        r = get(rows, u, nothing)
        if r === nothing
            push!(Is, u); push!(Js, u); push!(Vs, 1.0)
        else
            for (k, v) in r
                abs(v) > 1.0e-15 && (push!(Is, u); push!(Js, k); push!(Vs, v))
            end
        end
    end
    Sseq = sparse(Is, Js, Vs, nu, nu)
    Gt   = sparse(Ig, Jg, Vg, nu, nfs * ng2)
    Gm   = sparse(Im, Jm, Vm, nu, nu)
    return Sseq, Gt, Gm, count(hanging)
end

# Greedy colouring of the columns of PA so that no two columns of one colour
# share a row.
function _algvp_colour(PA)
    n = size(PA, 2)
    PAt = sparse(PA')                       # rows of PA as columns
    colour = zeros(Int, n)
    rowsof(j) = @view PA.rowval[PA.colptr[j]:PA.colptr[j+1]-1]
    colsof(r) = @view PAt.rowval[PAt.colptr[r]:PAt.colptr[r+1]-1]
    used = Int[]
    for j = 1:n
        empty!(used)
        for r in rowsof(j), k in colsof(r)
            colour[k] > 0 && push!(used, colour[k])
        end
        c = 1
        while c in used
            c += 1
        end
        colour[j] = c
    end
    return colour, maximum(colour; init = 0)
end

function build_alg_vert_precond(params, inputs, op, topo, comm, gdt::Real;
                                lwall_flux::Bool = true, lvdiff::Bool = false, factor::Bool = true,
                                blocks = nothing)
    t0 = time()
    nranks = MPI.Comm_size(comm)
    mesh  = params.mesh
    npoin = Int(mesh.npoin)
    pvars = vdiff_vars(params, inputs, hevi_choose_vars(params.metrics, comm))
    get(inputs, :imex_implicit_qt, false) == true && !(6 in pvars) && (pvars = vcat(pvars, 6))
    get(inputs, :imex_implicit_qp, false) == true && !(7 in pvars) && (pvars = vcat(pvars, 7))
    opv   = build_hevi_operator(params, topo, pvars; lwall_flux = lwall_flux,
                                full = false, vdiff = lvdiff)
    nv    = length(pvars)
    qslot = [something(findfirst(==(ieq), op.vars), 0) for ieq in pvars]
    any(iszero, qslot) && error("algebraic precond: vertical variable missing from the 3D operator")
    # blocks = [(row eq, col eq), ...]: probe and keep only these blocks of A_v (the
    # Schur preconditioner needs (rho_w, E) and (rho, rho_w): 2 of nv^2, and the
    # nc-composed full matrix was the setup's memory peak). nothing = all blocks.
    blkset = blocks === nothing ? nothing :
             Set{Tuple{Int, Int}}((findfirst(==(r), pvars), findfirst(==(c), pvars)) for (r, c) in blocks)
    blkset !== nothing && any(x -> x[1] === nothing || x[2] === nothing, blkset) &&
        error("algebraic precond: a requested block is not among the vertical variables $pvars")
    pcols = blkset === nothing ? collect(1:nv) : sort!(unique!([c for (_, c) in blkset]))
    want(q2, q) = blkset === nothing || (q2, q) in blkset

    # unknown ids: periodic copies (same ip2gip) are one unknown
    gip = mesh.ip2gip
    idof = Dict{Int, Int}(); uid = zeros(Int, npoin); rep = Int[]
    @inbounds for ip = 1:npoin
        g = Int(gip[ip])
        u = get(idof, g, 0)
        if u == 0
            push!(rep, ip); u = length(rep); idof[g] = u
        end
        uid[ip] = u
    end
    nu = length(rep)
    # copies of every unknown (CSR): periodic images share a gid
    cstart = zeros(Int, nu + 1); @inbounds for ip = 1:npoin; cstart[uid[ip] + 1] += 1; end
    cstart[1] = 1; @inbounds for u = 1:nu; cstart[u + 1] += cstart[u]; end
    cips = zeros(Int, npoin); cfill = copy(cstart)
    @inbounds for ip = 1:npoin; cips[cfill[uid[ip]]] = ip; cfill[uid[ip]] += 1; end

    # Non-conforming coupling (:imex_algprec_nc): :algebra (default) probes A0 without
    # the gather/scatter -- zeta lines only, a handful of colours -- and applies them
    # as the exact sparse operators of _algvp_nc_ops; :probe probes them (a hanging
    # row couples to a whole parent face: thousands of colours); :off drops them.
    ncmode = Symbol(get(inputs, :imex_algprec_nc, :algebra))
    ncw    = Symbol(get(inputs, :imex_algprec_ncw, :full))
    lnc_mesh = get(inputs, :ladapt, false) == true && hasproperty(mesh, :non_conforming_facets) &&
               !isempty(mesh.non_conforming_facets)
    HEVI_PROBE_NO_NC[] = ncmode !== :probe
    PA = _algvp_pattern(mesh, uid, nu; with_nc = ncmode === :probe)
    colour, ncol = _algvp_colour(PA)
    ncol_g = nranks > 1 ? MPI.Allreduce(ncol, MPI.MAX, comm) : ncol   # every rank probes alike

    # Several ranks: probe the rank's SUBDOMAIN operator -- its own elements, no MPI
    # sum, and its own mass at rank-shared points (the global mass there would scale
    # a partial row). Shared rows are then a Neumann-type local approximation; the
    # local solves are averaged over the copies in imex_precond_apply!.
    # the nc maps depend on the mesh only: build them first (the local mass below needs Gm)
    ncL   = (ncmode === :algebra && lnc_mesh) ? _algvp_facet_list(mesh, params, uid, idof) : nothing
    ncops = ncL === nothing ? nothing :
            _algvp_nc_ops(mesh, params, uid, nu, ncL; ncw = Symbol(get(inputs, :imex_algprec_ncw, :full)))
    vcache = nothing; invmult = ones(npoin)
    if nranks > 1
        vcache = setup_assembler(mesh.SD, zeros(npoin), mesh.ip2gip, mesh.gip2owner)
        mult = ones(npoin); assemble_mpi!(mult, vcache)
        invmult = 1.0 ./ mult
        lcnt = zeros(nu); @inbounds for ip = 1:npoin; lcnt[uid[ip]] += 1; end
        mel = zeros(nu)
        conn = mesh.connijk; ω = params.ω; Je = params.metrics.Je; ngl = Int(mesh.ngl)
        @inbounds for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
            mel[uid[conn[e, i, j, k]]] += ω[i] * ω[j] * ω[k] * Je[e, i, j, k]
        end
        # the global mass at a parent face point also holds the child masses gathered
        # from its hanging points (conformity4ncf_q! keeps a constant constant only so):
        # the local mass must hold this rank's share of them too
        gm = ncops === nothing ? zeros(nu) : vec(sum(ncops[3]; dims = 2))
        # and EVERY point takes the local mass, not only rank-shared ones: the global
        # mass of a parent face point whose children are on another rank holds their
        # gathered masses too, while its local row has only the parent element's share
        Minv_loc = [1.0 / (mel[uid[ip]] + gm[uid[ip]]) for ip = 1:npoin]
        dmax = 0.0
        for ip = 1:npoin
            mult[ip] > lcnt[uid[ip]] + 0.5 && continue
            dmax = max(dmax, abs(Minv_loc[ip] * Float64(1 / params.Minv[ip]) - 1.0))
        end
        dmax = MPI.Allreduce(dmax, MPI.MAX, comm)
        MPI.Comm_rank(comm) == 0 && @printf(" # algebraic precond: local vs global mass at unshared points differ by up to %.3g\n", dmax)
        # a point hanging on a facet whose parent is on another rank is not in this
        # rank's nc maps: its row is the child elements' own vertical line, so it must
        # be scaled by their mass, not by the global Minv (set there by the parents)
        ngh = 0; rmax = 0.0
        if hasproperty(mesh, :non_conforming_facets_parents_ghost)
            ng2_ = ngl^2
            for idx = 1:length(mesh.non_conforming_facets_parents_ghost), i = 1:ng2_
                ip = mesh.IPc_list_pg[i, idx]
                ip == 0 && continue
                Int(mesh.ip2gip[ip]) == Int(mesh.pgip_ghost[(idx - 1) * ng2_ + i]) && continue
                rmax = max(rmax, Float64(params.Minv[ip]) * mel[uid[ip]])
                Minv_loc[ip] = 1.0 / mel[uid[ip]]; ngh += 1
            end
        end
        ngh = MPI.Allreduce(ngh, MPI.SUM, comm); rmax = MPI.Allreduce(rmax, MPI.MAX, comm)
        MPI.Comm_rank(comm) == 0 && ngh > 0 &&
            @printf(" # algebraic precond: %d points hang on another rank's parent (global Minv / local mass up to %.3g)\n", ngh, rmax)
        HEVI_LOCAL_MINV[] = Minv_loc
        HEVI_LOCAL_ASSEMBLY[] = true
    end

    # probe A_v: one application per colour and per field
    V = zeros(Float64, npoin, nv); R = similar(V)
    Ii = Int[]; Jj = Int[]; Vv = Float64[]
    lslots = ncL !== nothing
    nf  = lslots ? length(ncL) : 0
    ng2 = Int(mesh.ngl)^2
    Bnc = lslots ? zeros(Float64, nf, ng2, nv) : nothing
    HEVI_PROBE_NCLOCAL[] = Bnc
    HEVI_PROBE_NCFACETS[] = lslots ? [(F.child, F.lfid) for F in ncL] : Tuple{Int, Int}[]
    hslots = Tuple{Int, Int, Int}[]          # (facet slot, face point, child point) of every hanging slot
    if lslots
        for (f, F) in enumerate(ncL), i = 1:ng2
            F.hang[i] && F.cip[i] != 0 && push!(hslots, (f, i, F.cip[i]))
        end
    end
    # hevi_apply_A! zeroes the wall-normal rows AFTER the scatter, so a hanging point
    # next to the floor interpolates the unmasked wall rows: probe unmasked, mask last
    lwalls = HEVI_DIRICHLET_WALLS[]
    HEVI_DIRICHLET_WALLS[] = false
    Ie = Int[]; Je_ = Int[]; Ve = Float64[]
    PAt = sparse(PA')
    colsof(r) = @view PAt.rowval[PAt.colptr[r]:PAt.colptr[r+1]-1]
    je_memlog("algpc: before probing")
    for c = 1:ncol_g, q in pcols
        fill!(V, 0.0)
        @inbounds for ip = 1:npoin
            colour[uid[ip]] == c && (V[ip, q] = 1.0)
        end
        hevi_apply_A!(R, V, params, opv)
        @inbounds for u = 1:nu
            # the one column of colour c in row u
            jc = 0
            for k in colsof(u)
                colour[k] == c && (jc = k; break)
            end
            jc == 0 && continue
            for q2 = 1:nv
                want(q2, q) || continue
                # local assembly skips the MPI sum, which is also what merges a point's
                # periodic copies on this rank: add the copies' rows here
                a = 0.0
                if HEVI_LOCAL_ASSEMBLY[]
                    for k = cstart[u]:cstart[u+1]-1
                        a += R[cips[k], q2]
                    end
                else
                    a = R[rep[u], q2]
                end
                a == 0.0 && continue
                push!(Ii, (q2 - 1) * nu + u); push!(Jj, (q - 1) * nu + jc); push!(Vv, a)
            end
        end
        if lslots
            # the child elements' own values at hanging points (the gather's input):
            # their pattern is inside the hanging point's row, so the colour holds one column
            @inbounds for (f, i, cn) in hslots
                u = uid[cn]; jc = 0
                for k in colsof(u)
                    colour[k] == c && (jc = k; break)
                end
                jc == 0 && continue
                for q2 = 1:nv
                    want(q2, q) || continue
                    a = Bnc[f, i, q2]
                    a == 0.0 && continue
                    push!(Ie, ((q2 - 1) * nf + (f - 1)) * ng2 + i); push!(Je_, (q - 1) * nu + jc); push!(Ve, a)
                end
            end
        end
    end
    HEVI_PROBE_NCLOCAL[] = nothing; HEVI_PROBE_NCFACETS[] = Tuple{Int, Int}[]
    HEVI_DIRICHLET_WALLS[] = lwalls
    Av = sparse(Ii, Jj, Vv, nv * nu, nv * nu)
    nhang = 0
    if ncmode === :algebra && lnc_mesh
        Minv_probe = HEVI_LOCAL_ASSEMBLY[] ? HEVI_LOCAL_MINV[] : Vector{Float64}(params.Minv)
        Minv_u = [Float64(Minv_probe[rep[u]]) for u = 1:nu]
        conn = mesh.connijk; ω = params.ω; Je = params.metrics.Je; ngl = Int(mesh.ngl)
        M0_u = zeros(nu)
        @inbounds for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
            M0_u[uid[conn[e, i, j, k]]] += ω[i] * ω[j] * ω[k] * Je[e, i, j, k]
        end
        Sseq, Gt, Gm, nhang = ncops
        ALGVP_SSEQ[] = Sseq
        E   = sparse(Ie, Je_, Ve, nv * nf * ng2, nv * nu)
        Mi  = Diagonal(Minv_u)
        # hevi_apply_A! also makes its INPUT conforming, as conformity4ncf_q! does
        Tin = Sseq * Mi * (Diagonal(M0_u) + Gm)
        je_memlog("algpc: probed, before nc composition")
        if blkset === nothing
            blk(X) = blockdiag(ntuple(_ -> X, nv)...)
            Anc = blk(Sseq) * (Av + blk(Mi * Gt) * E)
            Av  = Anc * blk(Tin)
        else
            # block (r, c) of blk(S) (A + blk(Mi Gt) E) blk(T) is S (A_rc + Mi Gt E_rc) T
            MGt = Mi * Gt; nE_ = nf * ng2
            Ib = Int[]; Jb = Int[]; Vb = Float64[]
            for (r, c) in blkset
                Arc = Av[(r - 1) * nu + 1:r * nu, (c - 1) * nu + 1:c * nu]
                Erc = E[(r - 1) * nE_ + 1:r * nE_, (c - 1) * nu + 1:c * nu]
                Brc = Sseq * (Arc + MGt * Erc) * Tin
                ii, jj, vv = findnz(Brc)
                append!(Ib, ii .+ (r - 1) * nu); append!(Jb, jj .+ (c - 1) * nu); append!(Vb, vv)
            end
            Av = sparse(Ib, Jb, Vb, nv * nu, nv * nu)
        end
        E = nothing
    end
    je_memlog("algpc: A_v composed")
    if lwalls
        keep = ones(nv * nu)
        @inbounds for (iq, ieq) in enumerate(pvars), u = 1:nu
            ip = rep[u]
            if (ieq == 4 && opv.wall[ip]) || (ieq == 2 && opv.wallx[ip]) || (ieq == 3 && opv.wally[ip])
                keep[(iq - 1) * nu + u] = 0.0
            end
        end
        Av = Diagonal(keep) * Av
        dropzeros!(Av)
    end
    HEVI_PROBE_NO_NC[] = false            # the self-check below compares against the full operator

    hang_u = falses(nu)
    if ncL !== nothing
        for F in ncL, i = 1:length(F.cip)
            F.hang[i] && F.cip[i] != 0 && (hang_u[uid[F.cip[i]]] = true)
        end
    end
    minvp = HEVI_LOCAL_ASSEMBLY[] ? copy(HEVI_LOCAL_MINV[]) : Vector{Float64}(params.Minv)
    pc = AlgVertPrecond(opv, pvars, qslot, uid, rep, nu, Av, 0.0, nothing,
                        zeros(nv * nu), zeros(nv * nu), ncol_g, 0.0, 0, vcache, invmult, zeros(npoin),
                        minvp, hang_u)
    factor && _algvp_refactor!(pc, Float64(gdt))
    pc.tbuild = time() - t0

    # self-check: the assembled matrix reproduces the operator it was probed from
    num = 0.0; den = 0.0
    for cset in (blkset === nothing ? [collect(1:nv)] : [[c] for c in pcols])
        fill!(V, 0.0)
        @inbounds for q in cset, ip = 1:npoin
            h = sin(1.0e-3 * Float64(gip[ip]) * (q + 0.37))
            V[ip, q] = h
        end
        hevi_apply_A!(R, V, params, opv)
        x = zeros(nv * nu)
        @inbounds for q = 1:nv, u = 1:nu
            x[(q - 1) * nu + u] = V[rep[u], q]
        end
        y = Av * x
        rows = blkset === nothing ? collect(1:nv) : [r for (r, c) in blkset if c == cset[1]]
        @inbounds for q in rows, u = 1:nu
            d = y[(q - 1) * nu + u] - R[rep[u], q]
            num += d^2; den += R[rep[u], q]^2
        end
    end
    HEVI_LOCAL_ASSEMBLY[] = false; HEVI_LOCAL_MINV[] = Float64[]; HEVI_PROBE_NO_NC[] = false
    if nranks > 1
        num = MPI.Allreduce(num, MPI.SUM, comm); den = MPI.Allreduce(den, MPI.SUM, comm)
    end
    relerr = sqrt(num / max(den, eps()))
    if MPI.Comm_rank(comm) == 0
        @printf(" # algebraic vertical precond: %d unknowns on rank 0 (%d fields x %d points), %d colours, nnz %d, nc=%s/%s (%d hanging), check vs operator %.2e, build %.2f s, %d ranks\n",
                nv * nu, nv, nu, ncol_g, nnz(Av), String(ncmode), String(ncw), nhang, relerr, pc.tbuild, nranks)
        flush(stdout)
    end
    (relerr < 1.0e-8 || nranks > 1 || ncmode === :off || (ncw !== :full && nhang > 0)) ||
        error("algebraic precond: the probed matrix does not reproduce A_v (rel. error $relerr) -- ",
              "the sparsity pattern misses a coupling")
    blkset === nothing && get(ENV, "JEXPRESSO_ALGPC_DIAG", "0") == "1" &&
        _algvp_quality_diag(pc, params, op, opv, Float64(gdt), comm)
    return pc
end

# JEXPRESSO_ALGPC_DIAG=1: how well does P^-1 invert I - gdt A_v, and where not?
# r(gid) -> x = P^-1 r -> e = (I - gdt A_v) x - r, split by point class:
# G hangs on another rank's parent, H hangs on a local facet, S rank-shared, O other.
function _algvp_quality_diag(pc, params, op, opv, gdt, comm)
    mesh = params.mesh; npoin = Int(mesh.npoin); nv = length(pc.pvars); ngl = Int(mesh.ngl)
    rank = MPI.Comm_rank(comm); nranks = MPI.Comm_size(comm)
    gip = mesh.ip2gip
    cls = fill(4, npoin)                               # 1 G, 2 H, 3 S, 4 O
    if nranks > 1
        mult = ones(npoin); vc = setup_assembler(mesh.SD, zeros(npoin), mesh.ip2gip, mesh.gip2owner)
        assemble_mpi!(mult, vc)
        for ip = 1:npoin; mult[ip] > 1.5 && (cls[ip] = 3); end
    end
    for f = 1:length(mesh.non_conforming_facets), i = 1:ngl^2
        c = mesh.IPc_list[i, f]; c != 0 && c != mesh.IPp_list[i, f] && (cls[c] = 2)
    end
    if hasproperty(mesh, :non_conforming_facets_parents_ghost)
        for idx = 1:length(mesh.non_conforming_facets_parents_ghost), i = 1:ngl^2
            ip = mesh.IPc_list_pg[i, idx]
            ip == 0 && continue
            Int(gip[ip]) != Int(mesh.pgip_ghost[(idx - 1) * ngl^2 + i]) && (cls[ip] = 1)
        end
    end
    Vf = zeros(Float64, npoin, length(op.vars)); r = zeros(Float64, npoin, nv)
    for (iv, q) in enumerate(pc.qslot), ip = 1:npoin
        g = Float64(gip[ip]); r[ip, iv] = sin(12.9898 * g + 78.233 * iv) ; Vf[ip, q] = r[ip, iv]
    end
    imex_precond_apply!(pc, Vf, params, gdt)
    X = zeros(Float64, npoin, nv)
    for (iv, q) in enumerate(pc.qslot), ip = 1:npoin; X[ip, iv] = Vf[ip, q]; end
    AX = similar(X); hevi_apply_A!(AX, X, params, opv)
    sE = zeros(4); sR = zeros(4); cnt = zeros(Int, 4); emax = 0.0; imax = 0; qmax = 0
    for iv = 1:nv, ip = 1:npoin
        e = X[ip, iv] - gdt * AX[ip, iv] - r[ip, iv]
        c = cls[ip]; sE[c] += e^2; sR[c] += r[ip, iv]^2; iv == 1 && (cnt[c] += 1)
        abs(e) > emax && (emax = abs(e); imax = ip; qmax = iv)
    end
    sE = MPI.Allreduce(sE, MPI.SUM, comm); sR = MPI.Allreduce(sR, MPI.SUM, comm); cnt = MPI.Allreduce(cnt, MPI.SUM, comm)
    # is the partition columnar? elements per (coarse 6 km column) per rank
    X = @view mesh.coords[1, :]; Y = @view mesh.coords[2, :]; Z = @view mesh.coords[3, :]
    xmin = MPI.Allreduce(minimum(X), MPI.MIN, comm); ymin = MPI.Allreduce(minimum(Y), MPI.MIN, comm)
    ncx = round(Int, (MPI.Allreduce(maximum(X), MPI.MAX, comm) - xmin) / 6000.0)
    ncy = round(Int, (MPI.Allreduce(maximum(Y), MPI.MAX, comm) - ymin) / 6000.0)
    have = zeros(Int, ncx * ncy); zlo = fill(1.0e9, ncx * ncy); zhi = fill(-1.0e9, ncx * ncy)
    conn = mesh.connijk
    for e = 1:Int(mesh.nelem)
        xc = 0.0; yc = 0.0; zc = 0.0
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = conn[e, i, j, k]; xc += X[ip]; yc += Y[ip]; zc += Z[ip]
        end
        xc /= ngl^3; yc /= ngl^3; zc /= ngl^3
        c = 1 + clamp(floor(Int, (xc - xmin) / 6000.0), 0, ncx - 1) + ncx * clamp(floor(Int, (yc - ymin) / 6000.0), 0, ncy - 1)
        have[c] += 1; zlo[c] = min(zlo[c], zc); zhi[c] = max(zhi[c], zc)
    end
    nranks_col = MPI.Allreduce(Int.(have .> 0), MPI.SUM, comm)
    nsplit = count(>(1), nranks_col)
    rank == 0 && println(" [algpc-diag] coarse columns held by more than one rank: ", nsplit, " of ", ncx * ncy)
    for c = 1:ncx * ncy
        nranks_col[c] > 1 && have[c] > 0 && @printf("   [algpc-diag] rank %d holds %d elements of split column %d (z %.0f..%.0f)\n", rank, have[c], c, zlo[c], zhi[c])
    end
    if rank == 0
        lab = ("G hang/ghost-parent", "H hang/local", "S rank-shared", "O other")
        println(" [algpc-diag] gdt = ", gdt, "  |e|/|r| total ", sqrt(sum(sE) / sum(sR)))
        for c = 1:4
            cnt[c] > 0 && @printf("   %-20s n %8d  |e|/|r| %.3e  |e| share %.3f\n", lab[c], cnt[c], sqrt(sE[c] / sR[c]), sE[c] / sum(sE))
        end
    end
    imax > 0 && @printf("   [algpc-diag] rank %d max |e| %.3e at x %.0f y %.0f z %.0f cls %d field %d\n", rank, emax,
                        mesh.coords[1, imax], mesh.coords[2, imax], mesh.coords[3, imax], cls[imax], qmax)
    flush(stdout)
    return nothing
end

function _algvp_refactor!(pc::AlgVertPrecond, gdt::Float64)
    n = size(pc.Av, 1)
    P = sparse(1.0I, n, n) - gdt * pc.Av
    pc.fac = lu(P)
    pc.gdt = gdt
    pc.nfactor += 1
    return pc
end

const ALGVP_RIN = Ref{Matrix{Float64}}(zeros(0, 0))

function imex_precond_apply!(pc::AlgVertPrecond, V, params, gdt)
    g = Float64(gdt)
    g == pc.gdt || _algvp_refactor!(pc, g)
    lscat = get(params.inputs, :ladapt, false) == true && get(ENV, "JEXPRESSO_ALGPC_NOSCATTER", "0") != "1"
    if lscat
        Rin = ALGVP_RIN[]
        size(Rin) == size(V) || (Rin = ALGVP_RIN[] = zeros(Float64, size(V)...))
        copyto!(Rin, V)
    end
    nu = pc.nu
    @inbounds for (iv, q) in enumerate(pc.qslot), u = 1:nu
        pc.rhs[(iv - 1) * nu + u] = V[pc.rep[u], q]
    end
    ldiv!(pc.sol, pc.fac, pc.rhs)
    npoin = length(pc.uid)
    @inbounds for (iv, q) in enumerate(pc.qslot), ip = 1:npoin
        V[ip, q] = pc.sol[(iv - 1) * nu + pc.uid[ip]]
    end
    if pc.vcache !== nothing
        # local solves differ at rank-shared points: average them so the field is
        # single-valued (krylov.jl's inner product requires it)
        for q in pc.qslot
            @inbounds for ip = 1:npoin; pc.tmp[ip] = V[ip, q]; end
            assemble_mpi!(pc.tmp, pc.vcache)
            @inbounds for ip = 1:npoin; V[ip, q] = pc.tmp[ip] * pc.invmult[ip]; end
        end
    end
    # AMR: the hanging rows of I - gdt A are slaved to their parents (A scatters its
    # output and projects its input), so the exact solution obeys, at every hanging c,
    #     x_c = interp(x_p) + r_c - interp(r_p),   i.e.  x = S (x - r) + r
    # with S the model's scatter. Impose it, across ranks too: the identity for an
    # exact inverse, and it slaves the points that hang on another rank's parent,
    # which the local solve can only treat as free lines (160+ iterations after a
    # level-2 refinement on 5 ranks without it). S x alone stalls (b is not exactly
    # conforming): residual 1.3e-3 after 600 iterations.
    if lscat
        mesh = params.mesh; ngl = Int(mesh.ngl); Rin = ALGVP_RIN[]
        V .-= Rin
        for q = 1:size(V, 2)
            DSS_nc_scatter_rhs!(@view(V[:, q]), params.SD, params.QT,
                                mesh.non_conforming_facets,
                                mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                params.q_el, params.q_el_pro, params.q_ghost_c,
                                mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                                mesh.gip2ip, mesh.cgip_local, ngl-1, params.interp)
        end
        V .+= Rin
    end
    return V
end

function imex_precond_refresh!(pc::AlgVertPrecond, params, gdt)
    # :PS: the operator's coefficients moved; re-probe would be exact, but the
    # RS default never calls this. Keep the factorisation (a stale but valid M).
    return pc
end

imex_precond_describe(pc::AlgVertPrecond) =
    @sprintf("algebraic vertical LU (sparse, no column topology), %d unknowns, %d colours, nnz %d",
             size(pc.Av, 1), pc.ncolors, nnz(pc.Av))


#=============================================================================
 AlgSchurPrecond -- the SCALAR Schur system's preconditioner on AMR meshes.

 The vertical part of H, composed algebraically from the probed vertical operator
 A_v (nc maps, walls and multi-rank local assembly already in it): with only the
 vertical momentum in the vertical operator,

     Grad_z[P] = -A_v[rho_w, E] * (P ./ beta)          (Theta slot = P/beta)
     Div[W m_z] = -A_v[rho, rho_w] * m_z
     m_z       = ( -lam Grad_z[P] - lam g P./(beta tpe) ) ./ (1 + lam^2 g W G_z/tpe)
     H_v[P]    = P./(beta tpe) + lam W G_z m_z ./ tpe + lam Div[W m_z]

 which is schur_H! with the horizontal momenta dropped, as a sparse matrix in the
 rank's unknowns, factorised once per gdt. tpe, G: see schur.jl (moisture terms).
=============================================================================#
mutable struct AlgSchurPrecond
    base::AlgVertPrecond
    op::Any
    GzOp::SparseMatrixCSC{Float64, Int}     # -A_v[rho_w, E] / beta   (kept; A_v itself is freed)
    DivOp::SparseMatrixCSC{Float64, Int}    # -A_v[rho, rho_w]
    Hv::SparseMatrixCSC{Float64, Int}
    fac::Any
    gdt::Float64
    rhs::Vector{Float64}
    sol::Vector{Float64}
    tbuild::Float64
    co::Any                                 # AlgSchurCO: whole-column solves on column owners, or nothing
end

function build_alg_schur_precond(params, inputs, op, topo, comm, gdt::Real; lwall_flux::Bool = true)
    get(ENV, "JEXPRESSO_SCHUR_GPU_NOPC", "0") == "1" && return _algschur_lean(params, op, comm, gdt)
    t0 = time()
    # JEXPRESSO_ALGSCHUR_BLOCKS=0: probe and compose all nv^2 blocks (the old setup)
    lblk = get(ENV, "JEXPRESSO_ALGSCHUR_BLOCKS", "1") == "1"
    ALGVP_SSEQ[] = nothing
    base = build_alg_vert_precond(params, inputs, op, topo, comm, gdt; lwall_flux = lwall_flux, factor = false,
                                  blocks = lblk ? [(4, 5), (1, 4)] : nothing)
    ALGSCHUR_SSEQ[] = ALGVP_SSEQ[]; ALGVP_SSEQ[] = nothing
    ilu = get(ENV, "JEXPRESSO_ALGSCHUR_ILU", "")
    ALGSCHUR_ILU_LINES[] = ilu in ("z", "lc") ? _algschur_lines(params, base) : nothing
    ALGSCHUR_ILU_PERM[] = ilu == "z" ? sortperm(collect(zip(ALGSCHUR_ILU_LINES[]...))) : nothing
    pv = base.pvars; nu = base.nu
    iρ = findfirst(==(1), pv); iw = findfirst(==(4), pv); iE = findfirst(==(5), pv)
    (iρ === nothing || iw === nothing || iE === nothing) &&
        error("algebraic Schur precond: the vertical operator needs rho, rho_w and E; got $pv")
    blk(r, c) = base.Av[(r - 1) * nu + 1:r * nu, (c - 1) * nu + 1:c * nu]
    β = [Float64(op.beta[base.rep[u]]) for u = 1:nu]
    GzOp = -(blk(iw, iE) * Diagonal(1.0 ./ β)); DivOp = -blk(iρ, iw)
    nnzAv = nnz(base.Av)
    base.Av = spzeros(0, 0)                  # only the two blocks are ever used again
    pc = AlgSchurPrecond(base, op, GzOp, DivOp, spzeros(0, 0), nothing, 0.0, zeros(nu), zeros(nu), 0.0, nothing)
    _algschur_refactor!(pc, Float64(gdt))
    # JEXPRESSO_ALGSCHUR_CO=1: solve whole coarse columns on column owners, so the mesh
    # partition may cut columns (see AlgSchurCO)
    if MPI.Comm_size(comm) > 1 && get(ENV, "JEXPRESSO_ALGSCHUR_CO", "0") == "1"
        pc.co = _algschur_co_build(pc, params, op, comm)
        _algschur_co_refactor!(pc.co, Float64(gdt))
    end
    pc.tbuild = time() - t0
    MPI.Comm_rank(comm) == 0 && @printf(" # algebraic Schur precond: %d scalar unknowns on rank 0, nnz(H_v) %d, build %.2f s (%s)\n",
                                        base.nu, nnz(pc.Hv), pc.tbuild, lblk ? "2 blocks probed" : "all blocks probed")
    je_memlog("algschur: built")
    _algschur_memreport(pc, nnzAv, comm)
    return pc
end

# JEXPRESSO_SCHUR_GPU_NOPC=1: the device solve never applies the preconditioner, so only what the
# device setup reads is built (unknown ids, the rank-shared averaging); no probing, no H_v, no
# factorisation (P60L2 at 89k elements: 40 s and several GB per rank per remesh, OOM-killed)
function _algschur_lean(params, op, comm, gdt::Real)
    mesh = params.mesh; npoin = Int(mesh.npoin); gip = mesh.ip2gip
    idof = Dict{Int, Int}(); uid = zeros(Int, npoin); rep = Int[]
    @inbounds for ip = 1:npoin
        g = Int(gip[ip]); u = get(idof, g, 0)
        u == 0 && (push!(rep, ip); u = length(rep); idof[g] = u)
        uid[ip] = u
    end
    nu = length(rep)
    _amrt!("          lean precond: unknown ids")
    vcache = nothing; invmult = ones(npoin)
    if MPI.Comm_size(comm) > 1
        # the operator's assembler is over the same points with the same owners: reuse it
        # rather than building a second one after every AMR step (the multiplicities are
        # integer sums, so this is bitwise what a fresh assembler gives)
        vcache = op.dss_cache
        mult = ones(npoin, 1); assemble_mpi!(mult, vcache); invmult = 1.0 ./ vec(mult)
    end
    _amrt!("          lean precond: multiplicities")
    base = AlgVertPrecond(nothing, Int[], Int[], uid, rep, nu, spzeros(0, 0), Float64(gdt), nothing,
                          zeros(0), zeros(0), 0, 0.0, 0, vcache, invmult, zeros(npoin), Float64[], falses(nu))
    MPI.Comm_rank(comm) == 0 && println(" # algebraic Schur precond: not built (JEXPRESSO_SCHUR_GPU_NOPC=1), $nu unknowns on rank 0")
    return AlgSchurPrecond(base, op, spzeros(0, 0), spzeros(0, 0), spzeros(0, 0), nothing, Float64(gdt),
                           zeros(nu), zeros(nu), 0.0, nothing)
end

# Per-rank memory of the Schur preconditioner (JEXPRESSO_MEMLOG != 0): the matrices it
# keeps, the LU (UMFPACK, C-allocated: counted from its factor nnz) and the RSS now.
function _je_rss_now_gb()
    try
        f = split(read("/proc/self/statm", String))
        return parse(Int, f[2]) * 4096 / 2^30
    catch
        return NaN
    end
end
function _algschur_memreport(pc::AlgSchurPrecond, nnzAv, comm)
    lowercase(strip(get(ENV, "JEXPRESSO_MEMLOG", "1"))) in ("0", "false", "no", "off") && return nothing
    gb(x) = x / 2^30
    lunz = try
        pc.fac isa AlgILU0 ? nnz(pc.fac.L) + nnz(pc.fac.U) :
        (l = SparseArrays.UMFPACK.umf_lunz(pc.fac); l[1] + l[2])
    catch
        -1
    end
    @printf(" # [mem] algschur rank %d: nu %d, A_v nnz %d (freed), GzOp %d, DivOp %d, Hv %d (%.2f GB kept), LU nnz %d (~%.2f GB), RSS now %.2f GB, peak %.2f GB\n",
            MPI.Comm_rank(comm), pc.base.nu, nnzAv, nnz(pc.GzOp), nnz(pc.DivOp), nnz(pc.Hv),
            gb(16.0 * (nnz(pc.GzOp) + nnz(pc.DivOp) + nnz(pc.Hv))), lunz, gb(16.0 * max(lunz, 0)),
            _je_rss_now_gb(), gb(Float64(Sys.maxrss())))
    flush(stdout)
    return nothing
end

function _algschur_refactor!(pc::AlgSchurPrecond, λ::Float64)
    b = pc.base; nu = b.nu; op = pc.op
    lqt = _sch_lqt(op)
    β   = [Float64(op.beta[b.rep[u]]) for u = 1:nu]
    tpe = [_sch_tpe(op, b.rep[u], lqt) for u = 1:nu]
    WG  = [op.wall[b.rep[u]] ? 0.0 : _sch_G(op, b.rep[u], lqt)[3] for u = 1:nu]
    pc.Hv = _algschur_hv(pc.GzOp, pc.DivOp, β, tpe, WG, λ)
    S = ALGSCHUR_SSEQ[]
    if get(ENV, "JEXPRESSO_ALGSCHUR_SLAVE", "1") == "1" && S !== nothing && size(S, 1) == nu
        pc.Hv = _algschur_slave(pc.Hv, S)
    end
    pc.Hv, pc.fac = _algschur_factor(pc.Hv)
    pc.gdt = λ
    pc.co === nothing || _algschur_co_refactor!(pc.co, λ)
    if get(ENV, "JEXPRESSO_ALGPC_DIAG", "0") == "1"
        lunz = try nnz(pc.fac.L) + nnz(pc.fac.U) catch; -1 end
        @printf(" # [algschur] rank %d: nu %d nnz Hv %d LU %d (%.1f/row)\n",
                MPI.Comm_rank(MPI.COMM_WORLD), nu, nnz(pc.Hv), lunz, lunz / nu)
    end
    return pc
end

# H_v = D + lam W G_z m_z / tpe + lam Div m_z with m_z(P) from the vertical momentum,
# from the two probed blocks and the pointwise coefficients
# Hanging unknowns are slaves: the preconditioner's output there is overwritten by the
# scatter (imex_precond_apply!'s lscat), so their own rows only carry the near-singular
# part of H_v (a tiny diagonal next to an interpolation of the parent rows; at level 3 the
# LU pivots there fell to 1e-7 of the largest and GMRES stalled at a residual of 0.99).
# Fold the hanging columns into the parents they interpolate (H_v Sseq: Sseq is the
# identity at the other unknowns and the parent weights at the hanging ones) and keep only
# the diagonal of the hanging rows. Points hanging on another rank's parent have identity
# Sseq rows here and keep their rows. JEXPRESSO_ALGSCHUR_SLAVE=0: the full H_v.
# H_v is not definite on refined meshes: at element-face nodes of level 2-3 elements the
# Div*Gz part of the composed vertical operator has the wrong sign (P60L3, 10-22: 600-1100
# negative diagonals per rank, beta/tpe normal there), and on some level-3 meshes the LU
# then has pivots of 1e-7 of the largest, amplifies by 1e8, and GMRES stalls at 0.99.
# JEXPRESSO_ALGSCHUR_NEGDIAG:
#   auto (default) -- factor H_v as it is; only a rank whose smallest pivot is below
#                     JEXPRESSO_ALGSCHUR_PIVMIN (1e-5) of the largest decouples, and refactors
#   decouple       -- always: unknowns with a negative diagonal keep only |diagonal|
#   abs            -- always: the diagonal becomes |d|, couplings kept
#   off            -- as is
# Decoupling everywhere cost 61 iterations per solve against 12-40 (2700-3200 s); on the
# dumped bad matrices it brings the amplification from 6e7 to 3.5e4.
function _algschur_negdiag(Hv::SparseMatrixCSC, mode::String)
    mode == "off" && return Hv
    dg = diag(Hv); neg = dg .< 0
    any(neg) || return Hv
    H = copy(Hv); rv = rowvals(H); nz = nonzeros(H)
    @inbounds for c = 1:size(H, 2), k in nzrange(H, c)
        r = rv[k]
        if r == c
            neg[r] && (nz[k] = abs(nz[k]))
        elseif mode == "decouple" && (neg[r] || neg[c])
            nz[k] = 0.0
        end
    end
    return dropzeros!(H)
end
_algschur_minpivot(F) = (du = abs.(diag(F.U)); isempty(du) ? 1.0 : minimum(du) / maximum(du))
#=
JEXPRESSO_ALGSCHUR_ILU=z (or 0): ILU(0) of H_v instead of its LU -- no fill (P60L2 3600 s: factors
149M nnz over 40 ranks against 610M, max rank 6.1M against 36.8M), 28 GMRES iterations against
20 for the LU and 46 without a preconditioner (offline, tools/pcx_offline.jl). "z" orders the
unknowns by vertical line (first appearance of the horizontal position, then height), so every
line is factored exactly and only the couplings between lines are incomplete (natural order:
39 iterations). The factors carry the fields of a UMFPACK factorisation (L, U, p, q, Rs:
x[q] = U \ (L \ (Rs .* b)[p])), so the device upload and solves are unchanged.
=#
struct AlgILU0
    L::SparseMatrixCSC{Float64, Int}         # unit lower triangle, diagonal stored
    U::SparseMatrixCSC{Float64, Int}
    p::Vector{Int}; q::Vector{Int}; Rs::Vector{Float64}
    nfix::Int                                # pivots replaced by the original diagonal
end
const ALGSCHUR_ILU_PERM = Ref{Any}(nothing)
const ALGSCHUR_ILU_LINES = Ref{Any}(nothing)      # (line id, height) of every unknown

function LinearAlgebra.ldiv!(x::AbstractVector, F::AlgILU0, b::AbstractVector)
    y = b[F.p]
    ldiv!(LowerTriangular(F.L), y); ldiv!(UpperTriangular(F.U), y)
    x[F.q] = y
    return x
end
Base.:\(F::AlgILU0, b::AbstractVector) = ldiv!(similar(b, Float64), F, b)

function _ilu0_factor(A::SparseMatrixCSC, perm)
    B = perm === nothing ? A : A[perm, perm]
    At = sparse(transpose(B))                        # its columns are the rows of B, sorted
    n = size(B, 1); rp = At.colptr; col = At.rowval; val = copy(At.nzval)
    dpos = zeros(Int, n)
    for i = 1:n, k = rp[i]:rp[i + 1] - 1; col[k] == i && (dpos[i] = k); end
    any(iszero, dpos) && error("ILU(0): a diagonal entry is missing from the pattern of H_v")
    d0 = [val[dpos[i]] for i = 1:n]
    mark = zeros(Int, n); nfix = 0
    @inbounds for i = 1:n
        for k = rp[i]:rp[i + 1] - 1; mark[col[k]] = k; end
        for k = rp[i]:dpos[i] - 1                    # l_ik, k < i ascending
            j = col[k]
            val[k] /= val[dpos[j]]
            lij = val[k]
            for t = dpos[j] + 1:rp[j + 1] - 1
                m = mark[col[t]]
                m != 0 && (val[m] -= lij * val[t])
            end
        end
        if abs(val[dpos[i]]) < 1.0e-8 * abs(d0[i])
            val[dpos[i]] = d0[i]; nfix += 1
        end
        for k = rp[i]:rp[i + 1] - 1; mark[col[k]] = 0; end
    end
    IL = Int[]; JL = Int[]; VL = Float64[]; IU = Int[]; JU = Int[]; VU = Float64[]
    @inbounds for i = 1:n, k = rp[i]:rp[i + 1] - 1
        j = col[k]
        if j < i
            push!(IL, i); push!(JL, j); push!(VL, val[k])
        else
            push!(IU, i); push!(JU, j); push!(VU, val[k])
        end
        j == i && (push!(IL, i); push!(JL, i); push!(VL, 1.0))
    end
    pp = perm === nothing ? collect(1:n) : Vector{Int}(perm)
    return AlgILU0(sparse(IL, JL, VL, n, n), sparse(IU, JU, VU, n, n), pp, copy(pp), ones(n), nfix)
end

# vertical line (periodic images of a horizontal position merged) and height of every unknown
function _algschur_lines(params, base)
    X = params.mesh.coords; comm = MPI.COMM_WORLD
    xs = [X[1, ip] for ip in base.rep]; ys = [X[2, ip] for ip in base.rep]
    x1 = MPI.Allreduce(maximum(xs; init = -Inf), MPI.MAX, comm); x0 = MPI.Allreduce(minimum(xs; init = Inf), MPI.MIN, comm)
    y1 = MPI.Allreduce(maximum(ys; init = -Inf), MPI.MAX, comm); y0 = MPI.Allreduce(minimum(ys; init = Inf), MPI.MIN, comm)
    nu = length(base.rep); key = Dict{Tuple{Int, Int}, Int}(); lid = zeros(Int, nu)
    for u = 1:nu
        x = xs[u]; y = ys[u]
        abs(x - x1) < 1.0e-3 && (x -= x1 - x0); abs(y - y1) < 1.0e-3 && (y -= y1 - y0)
        lid[u] = get!(key, (round(Int, 100x), round(Int, 100y)), length(key) + 1)
    end
    z = [X[3, ip] for ip in base.rep]
    return lid, z
end

# JEXPRESSO_ALGSCHUR_ILU=lc: lines coloured so that lines coupled in H_v differ, ordered by
# (colour, line, height). Each line stays exact in the ILU(0), and the triangular solves have
# ~4x fewer levels than the plain line order (P60L2 3600 s: 811/912 against 2949/3614 levels,
# 30 GMRES iterations against 28; offline, tools/pcx_offline.jl)
function _algschur_linemc_perm(Hv::SparseMatrixCSC, lid, z)
    nl = maximum(lid; init = 0)
    nbr = [Int[] for _ = 1:nl]; rv = rowvals(Hv)
    for c = 1:size(Hv, 2), k in nzrange(Hv, c)
        a = lid[rv[k]]; b = lid[c]
        a != b && (push!(nbr[a], b); push!(nbr[b], a))
    end
    lc = zeros(Int, nl); stamp = zeros(Int, nl + 1)
    for l = 1:nl
        for m in nbr[l]; lc[m] > 0 && (stamp[lc[m]] = l); end
        c = 1; while stamp[c] == l; c += 1; end
        lc[l] = c
    end
    return sortperm(collect(zip(lc[lid], lid, z)))
end

function _algschur_factor(Hv::SparseMatrixCSC)
    ilu = get(ENV, "JEXPRESSO_ALGSCHUR_ILU", "")
    if ilu in ("0", "z", "lc")
        perm = ilu == "z" ? ALGSCHUR_ILU_PERM[] :
               ilu == "lc" ? _algschur_linemc_perm(Hv, ALGSCHUR_ILU_LINES[]...) : nothing
        F = _ilu0_factor(Hv, perm)
        F.nfix > 0 && @printf(" # [algschur] rank %d: ILU(0) replaced %d small pivots\n", MPI.Comm_rank(MPI.COMM_WORLD), F.nfix)
        return Hv, F
    end
    mode = get(ENV, "JEXPRESSO_ALGSCHUR_NEGDIAG", "auto")
    if mode == "auto"
        F = lu(Hv)
        r = _algschur_minpivot(F)
        r >= parse(Float64, get(ENV, "JEXPRESSO_ALGSCHUR_PIVMIN", "1.0e-5")) && return Hv, F
        H2 = _algschur_negdiag(Hv, "decouple"); F2 = lu(H2)
        @printf(" # [algschur] rank %d: smallest pivot %.2e of the largest -> %d negative-diagonal unknowns decoupled, now %.2e\n",
                MPI.Comm_rank(MPI.COMM_WORLD), r, count(<(0), diag(Hv)), _algschur_minpivot(F2))
        flush(stdout)
        return H2, F2
    end
    H2 = _algschur_negdiag(Hv, mode)
    return H2, lu(H2)
end

const ALGVP_SSEQ = Ref{Any}(nothing)
const ALGSCHUR_SSEQ = Ref{Any}(nothing)
function _algschur_slave(Hv::SparseMatrixCSC, S::SparseMatrixCSC)
    nu = size(S, 1)
    cnt = zeros(Int, nu)
    for r in rowvals(S); cnt[r] += 1; end
    dS = diag(S)
    ident = [cnt[u] == 1 && dS[u] == 1.0 for u = 1:nu]
    all(ident) && return Hv
    # a hanging row may name a point that hangs itself (nested levels, facet order):
    # compose until hanging rows name only non-hanging points
    for _ = 1:6
        rv = rowvals(S); nested = false
        for c = 1:nu
            ident[c] && continue
            for k in nzrange(S, c)
                ident[rv[k]] && continue                 # column c of a non-identity row r
                nested = true; break
            end
            nested && break
        end
        nested || break
        S = S * S
    end
    keep = Float64.(ident)
    dh = diag(Hv)
    dd = [ident[u] ? 0.0 : (dh[u] != 0.0 ? dh[u] : 1.0) for u = 1:nu]
    Hc = Diagonal(keep) * (Hv * S) + spdiagm(0 => dd)
    return dropzeros!(Hc)
end

function _algschur_hv(GzOp, DivOp, β, tpe, WG, λ::Float64)
    g = PhysicalConst{Float64}().g
    den = 1.0 .+ λ^2 * g .* WG ./ tpe
    Mz  = Diagonal(1.0 ./ den) * (-λ * GzOp - λ * g * Diagonal(1.0 ./ (β .* tpe)))
    Hv  = sparse(Diagonal(1.0 ./ (β .* tpe))) + λ * Diagonal(WG ./ tpe) * Mz + λ * DivOp * Mz
    # JEXPRESSO_ALGSCHUR_DROP=tau (default 1e-3, 0 = keep all): drop |h_ij| < tau *
    # sqrt(|h_ii h_jj|). The nested nc maps compose into wide, mostly tiny rows on the
    # refined rank (LU fill 585/row vs 160 elsewhere, and every other rank waits for it
    # at the halo exchange). Level-2 dump, rtol 1e-4: 1e-3 halves the fill, 3.1 -> 3.7
    # iterations, 1.43 -> 1.37 s/step; 1e-2 doubles the iterations.
    τd = parse(Float64, get(ENV, "JEXPRESSO_ALGSCHUR_DROP", "1.0e-3"))
    if τd > 0
        dg = abs.(diag(Hv))
        rv = rowvals(Hv); nzv = nonzeros(Hv)
        @inbounds for c = 1:size(Hv, 2), k in nzrange(Hv, c)
            r = rv[k]
            r != c && abs(nzv[k]) < τd * sqrt(dg[r] * dg[c]) && (nzv[k] = 0.0)
        end
        Hv = dropzeros(Hv)
    end
    return Hv
end


#=============================================================================
 AlgSchurCO -- the Schur preconditioner on COLUMN OWNERS, so the mesh partition may cut
 coarse columns.

 The preconditioner is block Jacobi over whole vertical columns: an exact LU of the
 vertical Schur operator per column. When the mesh partition cuts a column, each rank
 only has a truncated column and the solve stagnates. Here every coarse column has an
 OWNER (the rank holding most of its points), and the owner solves the whole column:

  build  every rank composes its two probed blocks (GzOp, DivOp) as before, in local
         unknowns, and sends each row to the owner of the row's column, in global ids.
         At conforming points a row times the probe's (local) mass is a sum of element
         contributions, so the owner SUMS those rows over ranks and divides by the
         global mass -- exactly the row a rank holding the whole column would have.
         Hanging rows (an interpolation of parent rows, not a sum) are taken from one
         rank. Couplings to points of other owners' columns are dropped (as couplings to
         other ranks are in the per-rank version).
  apply  points of columns owned elsewhere send their right-hand side to the owner and
         get the solution back: two exchanges per apply, and only the cut columns move.

 A column of a point: the structured coarse grid (level-0 element width), the smallest
 over a point's copies so periodic images agree. With a column-preserving partition
 nothing moves and the rows differ from the per-rank version only at points shared
 between ranks (global instead of local sums there).
=============================================================================#
mutable struct AlgSchurCO
    comm::MPI.Comm
    nown::Int
    ownloc::Vector{Int}                       # local unknown -> owner index (0: owned elsewhere)
    send_ranks::Vector{Int}; send_u::Vector{Vector{Int}}
    recv_ranks::Vector{Int}; recv_k::Vector{Vector{Int}}
    GzOp::SparseMatrixCSC{Float64, Int}; DivOp::SparseMatrixCSC{Float64, Int}
    β::Vector{Float64}; tpe::Vector{Float64}; WG::Vector{Float64}
    Hv::SparseMatrixCSC{Float64, Int}; fac::Any; gdt::Float64
    rhs::Vector{Float64}; sol::Vector{Float64}; solu::Vector{Float64}
    sb1::Vector{Vector{Float64}}; rb1::Vector{Vector{Float64}}
    sb2::Vector{Vector{Float64}}; rb2::Vector{Vector{Float64}}
    ncut::Int
end

# p2p exchange of Float64 vectors with given partners (counts known on both sides)
function _co_exchange!(comm, sranks, sbufs, rranks, rbufs, tag)
    reqs = MPI.Request[]
    for (i, r) in enumerate(rranks); push!(reqs, MPI.Irecv!(rbufs[i], comm; source = r, tag = tag)); end
    for (i, r) in enumerate(sranks); push!(reqs, MPI.Isend(sbufs[i], comm; dest = r, tag = tag)); end
    MPI.Waitall(reqs)
    return nothing
end

# variable-size all-to-all of Float64 records (to every rank with a nonzero count)
function _co_alltoallv(comm, sendv::Vector{<:Vector})
    # JEXPRESSO_PREC=32: the recv buffers must follow the (possibly Float32) payload instead of
    # the Float64 default of zeros(n)
    _T = isempty(sendv) ? Float64 : eltype(sendv[1])
    nr = MPI.Comm_size(comm)
    scount = [length(sendv[r + 1]) for r = 0:nr - 1]
    rcount = MPI.Alltoall(MPI.UBuffer(scount, 1), comm)
    recv = [_T[zeros(_T, rcount[r + 1])...] for r = 0:nr - 1]
    reqs = MPI.Request[]
    for r = 0:nr - 1
        rcount[r + 1] > 0 && push!(reqs, MPI.Irecv!(recv[r + 1], comm; source = r, tag = 70))
        scount[r + 1] > 0 && push!(reqs, MPI.Isend(sendv[r + 1], comm; dest = r, tag = 70))
    end
    MPI.Waitall(reqs)
    return recv
end

function _algschur_co_build(pc, params, op, comm)
    t0 = time()
    b = pc.base; nu = b.nu; mesh = params.mesh
    npoin = Int(mesh.npoin); nelem = Int(mesh.nelem); ngl = Int(mesh.ngl)
    rank = MPI.Comm_rank(comm); nr = MPI.Comm_size(comm)
    X = mesh.coords; conn = mesh.connijk
    # ---- coarse column of every point
    hx = 0.0; hy = 0.0
    # the horizontal extent of an element from its 8 corners (the local axes need not be x, y, z)
    for e = 1:nelem
        xa = Inf; xb = -Inf; ya = Inf; yb = -Inf
        for k in (1, ngl), j in (1, ngl), i in (1, ngl)
            ip = conn[e, i, j, k]
            xa = min(xa, X[1, ip]); xb = max(xb, X[1, ip]); ya = min(ya, X[2, ip]); yb = max(yb, X[2, ip])
        end
        hx = max(hx, xb - xa); hy = max(hy, yb - ya)
    end
    hx = MPI.Allreduce(hx, MPI.MAX, comm); hy = MPI.Allreduce(hy, MPI.MAX, comm)
    xmn = MPI.Allreduce(minimum(@view X[1, 1:npoin]), MPI.MIN, comm)
    xmx = MPI.Allreduce(maximum(@view X[1, 1:npoin]), MPI.MAX, comm)
    ymn = MPI.Allreduce(minimum(@view X[2, 1:npoin]), MPI.MIN, comm)
    ymx = MPI.Allreduce(maximum(@view X[2, 1:npoin]), MPI.MAX, comm)
    ncx = max(1, round(Int, (xmx - xmn) / hx)); ncy = max(1, round(Int, (ymx - ymn) / hy))
    colf = zeros(npoin)
    for ip = 1:npoin
        cx = clamp(floor(Int, (X[1, ip] - xmn) / hx + 1.0e-7), 0, ncx - 1)
        cy = clamp(floor(Int, (X[2, ip] - ymn) / hy + 1.0e-7), 0, ncy - 1)
        colf[ip] = cx + ncx * cy
    end
    assemble_mpi!(colf, b.vcache; operator = min)          # one column per global id
    ncol = ncx * ncy
    col_u = [round(Int, colf[b.rep[u]]) for u = 1:nu]
    # ---- owners: the rank holding most of a column's unknowns
    cnt = zeros(Int, ncol, nr)
    for u = 1:nu; cnt[col_u[u] + 1, rank + 1] += 1; end
    MPI.Allreduce!(cnt, MPI.SUM, comm)
    owner = [argmax(@view cnt[c, :]) - 1 for c = 1:ncol]
    ncut = count(c -> count(>(0), @view cnt[c, :]) > 1, 1:ncol)
    own_u = [owner[col_u[u] + 1] for u = 1:nu]
    # ---- per-unknown records and block rows, to the owners
    lqt = _sch_lqt(op)
    gid_u = [Int(mesh.ip2gip[b.rep[u]]) for u = 1:nu]
    unk = [Float64[] for _ = 1:nr]; trip = [Float64[] for _ = 1:nr]
    send_u = [Int[] for _ = 1:nr]
    for u = 1:nu
        o = own_u[u]; ip = b.rep[u]
        tpe = _sch_tpe(op, ip, lqt)
        WG = op.wall[ip] ? 0.0 : _sch_G(op, ip, lqt)[3]
        append!(unk[o + 1], (gid_u[u], Float64(op.beta[ip]), tpe, WG, Float64(params.Minv[ip]), b.hang_u[u] ? 1.0 : 0.0))
        o != rank && push!(send_u[o + 1], u)
    end
    for (which, M) in ((1, pc.GzOp), (2, pc.DivOp))
        rv = rowvals(M); nz = nonzeros(M)
        for v = 1:nu, k in nzrange(M, v)
            u = rv[k]; o = own_u[u]
            hang = b.hang_u[u]
            val = hang ? nz[k] : nz[k] / b.minv_probe[b.rep[u]]      # K form at conforming rows
            append!(trip[o + 1], (gid_u[u], gid_u[v], val, Float64(which), hang ? 1.0 : 0.0))
        end
    end
    runk = _co_alltoallv(comm, unk)
    rtrip = _co_alltoallv(comm, trip)
    # ---- the owner's unknowns
    kof = Dict{Int, Int}(); β = Float64[]; tpev = Float64[]; WGv = Float64[]; minvg = Float64[]
    recv_k = [Int[] for _ = 1:nr]
    ownloc = zeros(Int, nu)
    for src = 0:nr - 1
        rec = runk[src + 1]
        for i = 1:6:length(rec)
            g = round(Int, rec[i])
            k = get(kof, g, 0)
            if k == 0
                push!(β, rec[i + 1]); push!(tpev, rec[i + 2]); push!(WGv, rec[i + 3]); push!(minvg, rec[i + 4])
                k = length(β); kof[g] = k
            end
            src != rank && push!(recv_k[src + 1], k)
        end
    end
    for u = 1:nu
        own_u[u] == rank && (ownloc[u] = kof[gid_u[u]])
    end
    nown = length(β)
    # ---- assemble: sum K rows, take hanging rows from the first rank that has them
    hsrc = Dict{Int, Int}()
    Ig = Int[]; Jg = Int[]; Vg = Float64[]; Id = Int[]; Jd = Int[]; Vd = Float64[]
    for src = 0:nr - 1
        rec = rtrip[src + 1]
        for i = 1:5:length(rec)
            kr = get(kof, round(Int, rec[i]), 0); kc = get(kof, round(Int, rec[i + 1]), 0)
            (kr == 0 || kc == 0) && continue
            hang = rec[i + 4] != 0.0
            if hang
                s0 = get!(hsrc, kr, src); s0 == src || continue
                val = rec[i + 2]
            else
                val = rec[i + 2] * minvg[kr]
            end
            if rec[i + 3] == 1.0
                push!(Ig, kr); push!(Jg, kc); push!(Vg, val)
            else
                push!(Id, kr); push!(Jd, kc); push!(Vd, val)
            end
        end
    end
    GzOp = sparse(Ig, Jg, Vg, nown, nown); DivOp = sparse(Id, Jd, Vd, nown, nown)
    sranks = [r for r = 0:nr - 1 if !isempty(send_u[r + 1])]
    rranks = [r for r = 0:nr - 1 if !isempty(recv_k[r + 1])]
    co = AlgSchurCO(comm, nown, ownloc, sranks, [send_u[r + 1] for r in sranks],
                    rranks, [recv_k[r + 1] for r in rranks], GzOp, DivOp, β, tpev, WGv,
                    spzeros(0, 0), nothing, 0.0, zeros(nown), zeros(nown), zeros(nu),
                    [zeros(length(send_u[r + 1])) for r in sranks], [zeros(length(recv_k[r + 1])) for r in rranks],
                    [zeros(length(recv_k[r + 1])) for r in rranks], [zeros(length(send_u[r + 1])) for r in sranks],
                    ncut)
    nsend = MPI.Allreduce(sum(length, co.send_u; init = 0), MPI.SUM, comm)
    nmax = MPI.Allreduce(nown, MPI.MAX, comm); nmin = MPI.Allreduce(nown, MPI.MIN, comm)
    rank == 0 && @printf(" # [algschur co] %d x %d coarse columns (%.0f x %.0f m), %d cut by the partition; owner unknowns min/max %d / %d; %d unknowns move per apply; build %.2f s\n",
                         ncx, ncy, hx, hy, ncut, nmin, nmax, nsend, time() - t0)
    flush(stdout)
    return co
end

function _algschur_co_refactor!(co::AlgSchurCO, λ::Float64)
    co.Hv = _algschur_hv(co.GzOp, co.DivOp, co.β, co.tpe, co.WG, λ)
    co.fac = co.nown > 0 ? lu(co.Hv) : nothing
    co.gdt = λ
    return co
end

# V[:, 1] <- the whole-column solve of the points' values (single-valued by construction)
function _algschur_co_apply!(co::AlgSchurCO, b, V)
    nu = b.nu; npoin = length(b.uid)
    @inbounds for u = 1:nu
        k = co.ownloc[u]
        k > 0 && (co.rhs[k] = V[b.rep[u], 1])
    end
    @inbounds for (i, us) in enumerate(co.send_u), (j, u) in enumerate(us)
        co.sb1[i][j] = V[b.rep[u], 1]
    end
    _co_exchange!(co.comm, co.send_ranks, co.sb1, co.recv_ranks, co.rb1, 71)
    @inbounds for (i, ks) in enumerate(co.recv_k), (j, k) in enumerate(ks)
        co.rhs[k] = co.rb1[i][j]
    end
    co.nown > 0 && ldiv!(co.sol, co.fac, co.rhs)
    @inbounds for (i, ks) in enumerate(co.recv_k), (j, k) in enumerate(ks)
        co.sb2[i][j] = co.sol[k]
    end
    _co_exchange!(co.comm, co.recv_ranks, co.sb2, co.send_ranks, co.rb2, 72)
    @inbounds for u = 1:nu
        k = co.ownloc[u]
        k > 0 && (co.solu[u] = co.sol[k])
    end
    @inbounds for (i, us) in enumerate(co.send_u), (j, u) in enumerate(us)
        co.solu[u] = co.rb2[i][j]
    end
    @inbounds for ip = 1:npoin
        V[ip, 1] = co.solu[b.uid[ip]]
    end
    return V
end

# Function barrier: pc.op is untyped, and this loop runs over every point on every
# preconditioner apply (dynamic dispatch per point cost 0.12 s per apply, ~20% of a
# level-3 step, against 1 ms for the scatter itself).
function _algschur_slave_in!(V, Rin, D, op, lqt::Int, npoin::Int)
    @inbounds for ip = 1:npoin
        D[ip] = 1.0 / (op.beta[ip] * _sch_tpe(op, ip, lqt))
        V[ip, 1] = D[ip] * V[ip, 1] - Rin[ip]
    end
    return nothing
end

const ALGSCHUR_RIN = Ref{Vector{Float64}}(Float64[])
const ALGSCHUR_D   = Ref{Vector{Float64}}(Float64[])

function imex_precond_apply!(pc::AlgSchurPrecond, V, params, gdt)
    λ = Float64(gdt)
    λ == pc.gdt || _algschur_refactor!(pc, λ)
    b = pc.base; nu = b.nu; npoin = length(b.uid)
    _tpc = hevi_prof_on() ? time_ns() : UInt64(0)
    lscat = get(params.inputs, :ladapt, false) == true && get(ENV, "JEXPRESSO_ALGSCHUR_NOSCATTER", "0") != "1"
    if lscat
        Rin = ALGSCHUR_RIN[]
        length(Rin) == npoin || (Rin = ALGSCHUR_RIN[] = zeros(npoin))
        @inbounds for ip = 1:npoin; Rin[ip] = V[ip, 1]; end
    end
    if pc.co !== nothing
        _tb = hevi_prof_on() ? time_ns() : UInt64(0)
        _algschur_co_apply!(pc.co, b, V)
        if hevi_prof_on()
            HEVI_PROFILE.t_band += (time_ns() - _tb) * 1e-9; HEVI_PROFILE.n_band += 1
        end
        @goto slave
    end
    @inbounds for u = 1:nu
        pc.rhs[u] = V[b.rep[u], 1]
    end
    _tb = hevi_prof_on() ? time_ns() : UInt64(0)
    ldiv!(pc.sol, pc.fac, pc.rhs)
    if hevi_prof_on()
        HEVI_PROFILE.t_band += (time_ns() - _tb) * 1e-9; HEVI_PROFILE.n_band += 1
        SCHUR_SUBT[7] += (time_ns() - _tb) * 1e-9; SCHUR_SUBN[7] += 1
    end
    @inbounds for ip = 1:npoin
        V[ip, 1] = pc.sol[b.uid[ip]]
    end
    _t = _sst0()
    if b.vcache !== nothing
        @inbounds for ip = 1:npoin; b.tmp[ip] = V[ip, 1]; end
        assemble_mpi!(b.tmp, b.vcache)
        @inbounds for ip = 1:npoin; V[ip, 1] = b.tmp[ip] * b.invmult[ip]; end
    end
    _sst!(8, _t)
    @label slave
    _t = _sst0()
    # AMR: slave the hanging rows, as the five-field LU does (x = S (x - r) + r), here on
    # y = D P with D = 1/(beta tpe) the pointwise part of H = D + K: K's hanging rows are
    # (to the coefficients' variation over one face) the scatter of its parent rows, so
    # the solution obeys y = S (y - r) + r. Without it the points hanging on ANOTHER
    # rank's parent stay free lines of the local solve and GMRES stalls at ~2e-4 after a
    # heavy level-2 refinement on 5 ranks (1 rank: 5 iterations on the same state).
    if lscat
        mesh = params.mesh; ngl = Int(mesh.ngl); op = pc.op; Rin = ALGSCHUR_RIN[]
        lqt = _sch_lqt(op)
        D = ALGSCHUR_D[]; length(D) == npoin || (D = ALGSCHUR_D[] = zeros(npoin))
        _algschur_slave_in!(V, Rin, D, op, lqt, npoin)
        if _schur_nc_mode() == 2
            _ncm_scatter!(@view(V[:, 1]), _schur_ncmats(params), params)
        else
        DSS_nc_scatter_rhs!(@view(V[:, 1]), params.SD, params.QT,
                            mesh.non_conforming_facets,
                            mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                            params.q_el, params.q_el_pro, params.q_ghost_c,
                            mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                            mesh.gip2ip, mesh.cgip_local, ngl-1, params.interp)
        end
        @inbounds for ip = 1:npoin
            V[ip, 1] = (V[ip, 1] + Rin[ip]) / D[ip]
        end
        _sst!(9, _t)
    end
    if hevi_prof_on()
        HEVI_PROFILE.t_pc += (time_ns() - _tpc) * 1e-9; HEVI_PROFILE.n_pc += 1
    end
    return V
end

imex_precond_refresh!(pc::AlgSchurPrecond, params, gdt) = pc
imex_precond_describe(pc::AlgSchurPrecond) =
    "algebraic vertical Schur LU (scalar, sparse, no column topology), $(pc.base.nu) unknowns, nnz $(nnz(pc.Hv))"
