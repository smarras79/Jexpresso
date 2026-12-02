#=============================================================================
 schur_gpu_ncx.jl -- the projection Pi of the Schur sweeps in ONE message round.

 Pi(t) = scatter( Minv .* DSS( t_local + ghost gather ) ) took four rounds on the
 device path: the ghost gather (children -> parents on another rank), the two phases of
 assemble_mpi! (copies -> owner, owner -> copies) and the ghost scatter (parents ->
 children on another rank), each with its own copies to and from the host.

 Here every global point g is a sum of CONTRIBUTIONS, one per rank r:
     c_r(g) = sum of r's local copies of g  +  r's ghost-gather rows aimed at g,
 and every rank that needs DSS(g) (it holds a shared copy, receives ghost gathers at g,
 or interpolates a hanging child from g) is a READER of g. In one round each contributor
 sends c_r(g) to every other reader; every reader sums the contributions in ascending
 rank order, so all readers get the same bits. A rank that interpolates a child from a
 parent it does not hold keeps that parent as a HALO value; the interpolation rows (the
 parent rank's Sg rows) are sent over once per mesh. The hanging rows are then applied
 to [local points; halo] exactly as before: all from the pre-scatter values, the rows of
 children on another rank's parent last (overwriting).

 Who contributes to and reads which point comes from a directory (point g lives on rank
 g mod nranks), set up once per mesh. Equal to the four-round version up to rounding.
 JEXPRESSO_SCHUR_GPU_NCX=0 goes back to the four rounds.
=============================================================================#

mutable struct GPUNCX
    comm::MPI.Comm
    npoin::Int; nhalo::Int; nslot_p::Int
    # contributed points: c(s) = sum over csrc[cptr[s]:cptr[s+1]-1], >0 a local point, <0 a ghost-gather row
    nc::Int
    cptr::CuVector{Int32}; csrc::CuVector{Int32}
    # the round: entries per neighbour soff[k]+1:soff[k+1]; buffers entry-major, field-minor
    nbr_send::Vector{Int}; soff::Vector{Int}
    nbr_recv::Vector{Int}; roff::Vector{Int}
    sslot::CuVector{Int32}
    dsend::CuVector{TFloat}; drecv::CuVector{TFloat}
    hsend::Vector{TFloat}; hrecv::Vector{TFloat}       # page-locked
    # read points: terms in ascending contributor rank (>0 own contributed point, <0 received entry),
    # outputs (>0 local point, <0 halo slot)
    nr::Int
    rptr::CuVector{Int32}; rsrc::CuVector{Int32}
    optr::CuVector{Int32}; oidx::CuVector{Int32}
    Minvh::CuVector{TFloat}
    # hanging rows on [local points; halo], targets written after all rows are formed
    nhr::Int
    hptr::CuVector{Int32}; hcol::CuVector{Int32}; hval::CuVector{TFloat}; htgt::CuVector{Int32}
    hb::NTuple{3, CuVector{TFloat}}                      # ghost-gather rows (Bin_g x, Bout_g relT) per field
    hx::NTuple{3, CuVector{TFloat}}                      # halo values per field
    sh::CuVector{TFloat}                                 # hanging rows x 3 fields
    reqs::Vector{MPI.Request}
    tsetup::TFloat
end

_ncx_on() = get(ENV, "JEXPRESSO_SCHUR_GPU_NCX", "1") == "1"

# concatenate a vector of vectors in one pass, in order (reduce(vcat, vs; init = ...) folds pairwise
# and copies the growing result every time: O(n^2), 12 s for the ~19k hanging rows of one B rank)
function _flatcat(::Type{T}, vs) where {T}
    out = Vector{T}(undef, sum(length, vs; init = 0))
    k = 0
    @inbounds for v in vs, x in v
        k += 1; out[k] = x
    end
    return out
end

# CSR (ptr, idx) from a list of index vectors
function _ncx_csr(lists)
    ptr = Vector{Int32}(undef, length(lists) + 1); ptr[1] = 1
    idx = Int32[]
    for (s, l) in enumerate(lists)
        append!(idx, Int32.(l)); ptr[s + 1] = length(idx) + 1
    end
    return ptr, idx
end

function _gpu_ncx_build(params, op, A::SchurNCMats, comm)
    t0 = time()
    mesh = params.mesh
    rank = MPI.Comm_rank(comm); nr = MPI.Comm_size(comm)
    npoin = Int(mesh.npoin)
    ip2gip = mesh.ip2gip; gip2ip = mesh.gip2ip
    Minv = params.Minv
    cache = op.dss_cache
    gid(ip) = Int(ip2gip[ip])
    tph = TFloat[]; tlast = Ref(time())
    tick!() = (t = time(); push!(tph, t - tlast[]); tlast[] = t; nothing)

    # local copies of every global point, ascending
    g2loc = Dict{Int, Vector{Int}}()
    for ip = 1:npoin
        push!(get!(g2loc, gid(ip), Int[]), ip)
    end
    shared = Set{Int}()
    for v in cache.send_i, i in v; push!(shared, gid(i)); end
    for v in cache.recv_idx_buffers, i in v; push!(shared, gid(i)); end

    tick!()   # 1 local point map + shared set
    # ---- the parent ranks' interpolation rows of our hanging children (Sg), sent once
    ctg = params.cache_ghost_c.send_targets; cgh = mesh.cgip_ghost; cgl = mesh.cgip_local
    size(A.Sg, 1) == length(ctg) == length(cgh) ||
        error("schur_gpu ncx: $(size(A.Sg, 1)) ghost child rows, $(length(ctg)) targets, $(length(cgh)) gids")
    SgT = sparse(transpose(A.Sg))
    rv = rowvals(SgT); nz = nonzeros(SgT)
    sendv = [TFloat[] for _ = 1:nr]
    sgcols = Set{Int}()
    for k = 1:length(ctg)
        v = sendv[ctg[k] + 1]
        rng = nzrange(SgT, k)
        gs = [gid(rv[i]) for i in rng]; vs = nz[rng]
        o = sortperm(gs)
        push!(v, Float64(cgh[k]), Float64(length(o)))
        for i in o; push!(v, Float64(gs[i]), vs[i]); push!(sgcols, gs[i]); end
    end
    recv = _co_alltoallv(comm, sendv)
    # the target is the point the child's gid maps to here (gip2ip, as the scatter does; the
    # gid may be a periodic image); cgip_local's order is only compared, not relied on
    grows = Tuple{Int, Vector{Int}, Vector{TFloat}}[]       # (target point, column gids, values)
    m = 0; nmisc = 0
    for s = 0:nr - 1
        v = recv[s + 1]; p = 1
        while p <= length(v)
            g = Int(v[p]); nn = Int(v[p + 1]); p += 2
            m += 1
            ip = Int(gip2ip[g]); ip > 0 || error("schur_gpu ncx: rank $s scatters to point $g, which is not on this rank")
            (m <= length(cgl) && Int(cgl[m]) == g) || (nmisc += 1)
            push!(grows, (ip, [Int(v[p + 2i]) for i = 0:nn - 1], [v[p + 2i + 1] for i = 0:nn - 1]))
            p += 2nn
        end
    end
    m == length(cgl) || error("schur_gpu ncx: $m ghost child rows received, $(length(cgl)) expected")
    halo = sort!(unique([g for (_, gs, _) in grows for g in gs if !haskey(g2loc, g)]))
    hidx = Dict(g => h for (h, g) in enumerate(halo))

    tick!()   # 2 Sg rows exchange + halo
    # ---- who contributes, who reads
    pgh = A.ggh; ptg = A.gtg                    # parent-ghost slots (+ the gather plan's orphan rows)
    nslot_p = size(A.Bin_g, 1)
    (nslot_p == length(pgh) == length(ptg)) || error("schur_gpu ncx: $nslot_p ghost parent rows, $(length(pgh)) gids, $(length(ptg)) targets")
    # ghost-gather targets in the parent rank's own ids: the gid a child rank holds for another
    # rank's parent node can be a periodic image (restructure_for_periodicity); the parent maps it
    # with gip2ip, as the gather does, and sends back ip2gip of that point
    sendp = [TFloat[] for _ = 1:nr]
    for k = 1:nslot_p; push!(sendp[ptg[k] + 1], Float64(pgh[k])); end
    gotp = _co_alltoallv(comm, sendp)
    R = Set{Int}(shared); retp = [TFloat[] for _ = 1:nr]
    for s = 0:nr - 1, x in gotp[s + 1]
        ip = Int(gip2ip[Int(x)]); ip > 0 || error("schur_gpu ncx: rank $s gathers to point $(Int(x)), which is not on this rank")
        push!(R, gid(ip)); push!(retp[s + 1], Float64(gid(ip)))
    end
    backp = _co_alltoallv(comm, retp)
    pos = zeros(Int, nr); pgc = Vector{Int}(undef, nslot_p); nimg = 0
    for k = 1:nslot_p
        t = ptg[k] + 1; pos[t] += 1; pgc[k] = Int(backp[t][pos[t]]); pgc[k] == Int(pgh[k]) || (nimg += 1)
    end
    all(pos[t] == length(backp[t]) for t = 1:nr) || error("schur_gpu ncx: ghost-gather id exchange out of step")
    growsof = Dict{Int, Vector{Int}}()                       # gid -> our ghost-gather rows aimed at it
    for k = 1:nslot_p; push!(get!(growsof, pgc[k], Int[]), k); end
    union!(R, halo)
    C = Set{Int}(g for g in R if haskey(g2loc, g)); union!(C, keys(growsof)); union!(C, sgcols)

    tick!()   # 3 ghost-gather id exchange, C and R
    # ---- directory: point g lives on rank g mod nr
    recs = [TFloat[] for _ = 1:nr]
    for g in C
        push!(recs[mod(g, nr) + 1], Float64(g), 1.0, haskey(g2loc, g) ? Minv[g2loc[g][1]] : NaN)
    end
    for g in R
        push!(recs[mod(g, nr) + 1], Float64(g), 2.0, 0.0)
    end
    got = _co_alltoallv(comm, recs)
    dC = Dict{Int, Vector{Int}}(); dR = Dict{Int, Vector{Int}}(); dM = Dict{Int, Float64}()
    nmis = 0
    for s = 0:nr - 1
        v = got[s + 1]
        for p = 1:3:length(v)
            g = Int(v[p])
            if v[p + 1] == 1.0
                push!(get!(dC, g, Int[]), s)
                if !isnan(v[p + 2])
                    (haskey(dM, g) && dM[g] != v[p + 2]) && (nmis += 1)
                    haskey(dM, g) || (dM[g] = v[p + 2])
                end
            else
                push!(get!(dR, g, Int[]), s)
            end
        end
    end
    resp = [TFloat[] for _ = 1:nr]
    for (g, rs) in dR
        cs = sort!(get(dC, g, Int[]))
        isempty(cs) && error("schur_gpu ncx: point $g is read by ranks $rs but nobody contributes to it")
        for q in rs; push!(resp[q + 1], Float64(g), 2.0, get(dM, g, NaN), Float64(length(cs)), Float64.(cs)...); end
    end
    for (g, cs) in dC
        rs = sort!(get(dR, g, Int[]))
        for r in cs; push!(resp[r + 1], Float64(g), 1.0, 0.0, Float64(length(rs)), Float64.(rs)...); end
    end
    back = _co_alltoallv(comm, resp)
    contribs = Dict{Int, Vector{Int}}(); readers = Dict{Int, Vector{Int}}(); minvh = Dict{Int, Float64}()
    for s = 0:nr - 1
        v = back[s + 1]; p = 1
        while p <= length(v)
            g = Int(v[p]); role = v[p + 1]; mv = v[p + 2]; n = Int(v[p + 3])
            l = [Int(v[p + 3 + i]) for i = 1:n]; p += 4 + n
            role == 2.0 ? (contribs[g] = l; minvh[g] = mv) : (readers[g] = l)
        end
    end
    for g in R; haskey(contribs, g) || error("schur_gpu ncx: no directory answer for read point $g"); end
    for g in C; haskey(readers, g) || (readers[g] = Int[]); end

    tick!()   # 4 directory (records, answers)
    # ---- the round
    sendl = Dict{Int, Vector{Int}}(); recvl = Dict{Int, Vector{Int}}()
    for g in C, q in readers[g]
        q == rank || push!(get!(sendl, q, Int[]), g)
    end
    for g in R, s in contribs[g]
        s == rank || push!(get!(recvl, s, Int[]), g)
    end
    nbr_send = sort!(collect(keys(sendl))); nbr_recv = sort!(collect(keys(recvl)))
    cg = sort!(collect(C)); cidx = Dict(g => s for (s, g) in enumerate(cg))
    soff = [0]; sslot = Int32[]
    for q in nbr_send
        l = sort!(sendl[q]); append!(sslot, Int32[cidx[g] for g in l]); push!(soff, soff[end] + length(l))
    end
    roff = [0]; rent = Dict{Tuple{Int, Int}, Int}()
    for s in nbr_recv
        l = sort!(recvl[s])
        for (i, g) in enumerate(l); rent[(s, g)] = roff[end] + i; end
        push!(roff, roff[end] + length(l))
    end
    cptr, csrc = _ncx_csr([vcat(get(g2loc, g, Int[]), .-get(growsof, g, Int[])) for g in cg])
    rg = sort!(collect(R))
    rptr, rsrc = _ncx_csr([[s == rank ? cidx[g] : -rent[(s, g)] for s in contribs[g]] for g in rg])
    optr, oidx = _ncx_csr([haskey(g2loc, g) ? g2loc[g] : [-hidx[g]] for g in rg])
    Mh = [minvh[g] for g in halo]
    any(isnan, Mh) && error("schur_gpu ncx: halo point without a mass")

    tick!()   # 5 round lists and CSR maps
    # ---- hanging rows: ours, then those of children on another rank's parent (overwrite)
    rows = Dict{Int, Tuple{Vector{Int}, Vector{TFloat}}}()
    for r in eachindex(A.Sh)
        k = A.Sptr[r]:A.Sptr[r + 1] - 1
        rows[A.Sh[r]] = (A.Scol[k], A.Sval[k])
    end
    for (tgt, gs, vs) in grows
        rows[tgt] = ([haskey(g2loc, g) ? g2loc[g][1] : npoin + hidx[g] for g in gs], vs)
    end
    htgt = sort!(collect(keys(rows)))
    hptr, hcol = _ncx_csr([rows[t][1] for t in htgt])
    hval = _flatcat(Float64, [rows[t][2] for t in htgt])

    tick!()   # 6 hanging rows
    ns = soff[end]; nrv = roff[end]; nh = length(halo); nhr = length(htgt)
    _ncx_inb(name, v, lo, hi) = all(x -> lo <= x <= hi, v) ||
        error("schur_gpu ncx (rank $rank): $name out of range [$lo, $hi]: min $(minimum(v)) max $(maximum(v))")
    _ncx_inb("csrc", csrc, -nslot_p, npoin); any(==(0), csrc) && error("schur_gpu ncx (rank $rank): csrc has 0")
    _ncx_inb("sslot", sslot, 1, length(cg))
    _ncx_inb("rsrc", rsrc, -nrv, length(cg)); any(==(0), rsrc) && error("schur_gpu ncx (rank $rank): rsrc has 0")
    _ncx_inb("oidx", oidx, -nh, npoin); any(==(0), oidx) && error("schur_gpu ncx (rank $rank): oidx has 0")
    _ncx_inb("hcol", hcol, 1, npoin + nh); _ncx_inb("htgt", htgt, 1, npoin)
    hsend = zeros(max(3ns, 1)); hrecv = zeros(max(3nrv, 1))
    # JEXPRESSO_SCHUR_GPU_PIN=1: page-lock the message buffers (two restarts hit an MPS
    # fatal GPU error at setup with them; the buffers are small, pageable copies cost little)
    get(ENV, "JEXPRESSO_SCHUR_GPU_PIN", "0") == "1" && (try CUDA.pin(hsend); CUDA.pin(hrecv) catch end)
    zb(n) = CUDA.zeros(TFloat, max(n, 1))
    X = GPUNCX(comm, npoin, nh, nslot_p,
               length(cg), CuArray(cptr), CuArray(csrc),
               nbr_send, soff, nbr_recv, roff, CuArray(sslot),
               zb(3ns), zb(3nrv), hsend, hrecv,
               length(rg), CuArray(rptr), CuArray(rsrc), CuArray(optr), CuArray(oidx),
               CuArray(isempty(Mh) ? [0.0] : Mh),
               nhr, CuArray(hptr), CuArray(hcol), CuArray(isempty(hval) ? [0.0] : hval), CuArray(Int32.(htgt)),
               (zb(nslot_p), zb(nslot_p), zb(nslot_p)), (zb(nh), zb(nh), zb(nh)), zb(3nhr),
               MPI.Request[], time() - t0)
    tick!()   # 7 checks, buffers, uploads
    tmx = MPI.Allreduce(tph, MPI.MAX, comm)
    rank == 0 && @printf(" # [schur gpu ncx] phases (s, max over ranks): local map %.2f | Sg rows %.2f | gather ids %.2f | directory %.2f | round lists %.2f | hanging rows %.2f | uploads %.2f\n", tmx...)
    if rank == 0 || nimg > 0 || nmisc > 0 || get(ENV, "JEXPRESSO_SCHUR_GPU_VERBOSE", "0") == "1"
        @printf(" # [schur gpu ncx] rank %d: %d contributed / %d read points, %d halo; send %d entries to %d ranks, receive %d from %d; %d hanging rows (%d from other ranks); Minv mismatches %d; periodic-image gather ids %d, child rows out of cgip_local order %d; set up in %.2f s\n",
                rank, length(cg), length(rg), nh, ns, length(nbr_send), nrv, length(nbr_recv), nhr, length(grows), nmis, nimg, nmisc, X.tsetup)
        flush(stdout)
    end
    return X
end

#-----------------------------------------------------------------------------
# kernels
#-----------------------------------------------------------------------------
@inline function _ncx_part(c, hb, cptr, csrc, s)
    acc = 0.0
    @inbounds for k = cptr[s]:cptr[s + 1] - 1
        q = csrc[k]
        acc += q > 0 ? c[q] : hb[-q]
    end
    return acc
end

function _kncx_pack!(dsend, cols, hbs, cptr, csrc, sslot, n, ::Val{NQ}) where {NQ}
    e = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if e <= n
        @inbounds s = sslot[e]
        for j = 1:NQ
            @inbounds dsend[(e - 1) * NQ + j] = _ncx_part(cols[j], hbs[j], cptr, csrc, s)
        end
    end
    return nothing
end

# each read point sums its terms in ascending rank order and writes all its copies; the
# own term reads only this point's own copies, so threads never touch each other's data
function _kncx_sum!(cols, hxs, drecv, hbs, cptr, csrc, rptr, rsrc, optr, oidx, n, ::Val{NQ}) where {NQ}
    r = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if r <= n
        for j = 1:NQ
            acc = 0.0
            @inbounds for k = rptr[r]:rptr[r + 1] - 1
                q = rsrc[k]
                acc += q > 0 ? _ncx_part(cols[j], hbs[j], cptr, csrc, q) : drecv[(-q - 1) * NQ + j]
            end
            @inbounds for k = optr[r]:optr[r + 1] - 1
                o = oidx[k]
                if o > 0
                    cols[j][o] = acc
                else
                    hxs[j][-o] = acc
                end
            end
        end
    end
    return nothing
end

function _kncx_hang!(sh, cols, hxs, hptr, hcol, hval, npoin, n, ::Val{NQ}) where {NQ}
    r = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if r <= n
        for j = 1:NQ
            acc = 0.0
            @inbounds for k = hptr[r]:hptr[r + 1] - 1
                c = hcol[k]
                acc += hval[k] * (c <= npoin ? cols[j][c] : hxs[j][c - npoin])
            end
            @inbounds sh[(j - 1) * n + r] = acc
        end
    end
    return nothing
end

function _kncx_hwrite!(cols, sh, htgt, n, ::Val{NQ}) where {NQ}
    r = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if r <= n
        for j = 1:NQ
            @inbounds cols[j][htgt[r]] = sh[(j - 1) * n + r]
        end
    end
    return nothing
end

#-----------------------------------------------------------------------------
# Pi on NQ fields: cols hold the local part (Bin x or Bout relT), X.hb[1:NQ] the ghost-gather
# rows (Bin_g x or Bout_g relT); on return cols = Pi(...)
#-----------------------------------------------------------------------------
function _ncx_apply!(cols::NTuple{NQ, CuVector{TFloat}}, X::GPUNCX, D) where {NQ}
    hbs = ntuple(j -> X.hb[j], NQ); hxs = ntuple(j -> X.hx[j], NQ)
    t0 = _gtic()
    reqs = X.reqs; empty!(reqs)
    ns = X.soff[end]
    # the download synchronises the stream; only then may MPI write hrecv again, since the
    # previous round's upload from that page-locked buffer is asynchronous
    if ns > 0
        @cuda threads = 256 blocks = cld(ns, 256) _kncx_pack!(X.dsend, cols, hbs, X.cptr, X.csrc, X.sslot, ns, Val(NQ))
        copyto!(X.hsend, 1, X.dsend, 1, ns * NQ)
    else
        CUDA.synchronize()
    end
    for (k, s) in enumerate(X.nbr_recv)
        push!(reqs, MPI.Irecv!(view(X.hrecv, X.roff[k] * NQ + 1:X.roff[k + 1] * NQ), X.comm; source = s, tag = 63))
    end
    for (k, q) in enumerate(X.nbr_send)
        push!(reqs, MPI.Isend(view(X.hsend, X.soff[k] * NQ + 1:X.soff[k + 1] * NQ), X.comm; dest = q, tag = 63))
    end
    _gtoc!(13, t0)
    tw = time_ns(); MPI.Waitall(reqs); wt = (time_ns() - tw) * 1e-9
    hevi_prof_on() && (GPU_SUBT[4] += wt; GPU_SUBN[4] += 1)
    t0 = _gtic()
    nrv = X.roff[end]
    nrv > 0 && copyto!(X.drecv, 1, X.hrecv, 1, nrv * NQ)
    X.nr > 0 && @cuda threads = 256 blocks = cld(X.nr, 256) _kncx_sum!(cols, hxs, X.drecv, hbs, X.cptr, X.csrc,
                                                                    X.rptr, X.rsrc, X.optr, X.oidx, X.nr, Val(NQ))
    for j = 1:NQ
        cols[j] .*= D.Minv
        X.nhalo > 0 && (hxs[j] .*= X.Minvh)
    end
    _gtoc!(14, t0); t0 = _gtic()
    if X.nhr > 0
        nb = cld(X.nhr, 256)
        @cuda threads = 256 blocks = nb _kncx_hang!(X.sh, cols, hxs, X.hptr, X.hcol, X.hval, X.npoin, X.nhr, Val(NQ))
        @cuda threads = 256 blocks = nb _kncx_hwrite!(cols, X.sh, X.htgt, X.nhr, Val(NQ))
    end
    _gpu_orphan!(cols, D)                  # hanging nodes no facet of this rank reaches
    _gtoc!(15, t0)
    return cols
end
