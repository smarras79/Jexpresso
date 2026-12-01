#=============================================================================
 schur_gpu.jl -- the scalar Schur stage solve on one CUDA GPU.

 Loaded only with JEXPRESSO_SCHUR_GPU=1 (Jexpresso.jl does `using CUDA` first, and
 the environment must have CUDA.jl). imex3d_solve_schur! then hands the GMRES on
 H P = R to schur_gpu_solve!: the operator H (schur_H!), the algebraic vertical
 Schur preconditioner and the Krylov iteration all run on the device; only the
 right-hand side, the warm start and the solution cross the bus, once per solve.

 The pieces are the CPU fast path's, moved as they are:
   * input projection conformity4ncf_q!  -> Bin SpMV, Minv, hanging rows (SchurNCMats)
   * element sweeps (grad / masked div)  -> one thread block per element, N^3 threads
   * DSS + nc gather of the sweeps       -> Bout SpMV on the element-contiguous relT
   * pointwise momentum inverse and the final combination -> broadcasts, with the
     coefficients 1/(beta tpe), W G/tpe and 1 + lam^2 g W G_z/tpe formed on the
     host once per solve (they depend on the state)
   * preconditioner: the UMFPACK factors (L, U, p, q, Rs) of the host H_v, two
     cuSPARSE triangular solves, the same hanging-row slaving as on the host
   * GMRES: the same restarted, right-preconditioned, CGS2 Arnoldi as krylov.jl,
     with the basis on the device and the small Hessenberg on the host.

 ONE RANK for now (the halo exchanges of the matvec are not here yet). FP64 throughout.
 JEXPRESSO_SCHUR_GPU_CHECK=1 compares H and the preconditioner with the host ones at
 the first solve.
=============================================================================#
using CUDA
using CUDA.CUSPARSE
using Serialization

mutable struct SchurGPUData
    conn::Any; je::Any; ncm::Any            # host identity keys (===)
    npoin::Int; nelem::Int; ngl::Int; nh::Int; nu::Int
    cT::CuArray{Int32, 4}
    Gm::CuArray{TFloat, 5}
    DT::CuMatrix{TFloat}
    Minv::CuVector{TFloat}
    Bin::CuSparseMatrixCSR{TFloat, Int32}
    Bout::CuSparseMatrixCSR{TFloat, Int32}
    S::CuSparseMatrixCSR{TFloat, Int32}
    Sh::CuVector{Int32}
    Q::Any                                   # assemble_mpi! on one rank: sum over periodic copies (or nothing)
    t2::CuVector{TFloat}
    # several ranks: assemble_mpi!(op.dss_cache) and the preconditioner's vcache on the device,
    # the nc maps to and from other ranks' facets, and the reductions
    comm::MPI.Comm; nranks::Int
    asm::Any; pcasm::Any; invmult::Any
    Bin_g::Any; Bout_g::Any; Sg::Any
    gidx_p::Any; gidx_c::Any                  # local points the ghost gather adds to / the ghost scatter sets
    gbp::Any; gbc::Any; hbp::Vector{TFloat}; hbc::Vector{TFloat}; grp::Any; grc::Any
    wallx::CuVector{Bool}; wally::CuVector{Bool}; wall::CuVector{Bool}
    beta::CuVector{TFloat}; ibt::CuVector{TFloat}
    vx::CuVector{TFloat}; vy::CuVector{TFloat}; vz::CuVector{TFloat}; den::CuVector{TFloat}
    t1::CuVector{TFloat}; sh::CuVector{TFloat}; Pb::CuVector{TFloat}
    tb::NTuple{3, CuVector{TFloat}}         # batched projections: one halo exchange for 3 fields
    G::CuMatrix{TFloat}                      # 3 components as columns (one batched spmv)
    rx::CuVector{TFloat}; ry::CuVector{TFloat}; rz::CuVector{TFloat}
    mx::CuVector{TFloat}; my::CuVector{TFloat}; mz::CuVector{TFloat}
    px::CuVector{TFloat}; py::CuVector{TFloat}; pz::CuVector{TFloat}
    d::CuVector{TFloat}
    R3::CuMatrix{TFloat}                     # element gradient, 3 components as columns
    relT1::CuArray{TFloat, 4}
    # preconditioner
    pcfac::Any
    rep::CuVector{Int32}; uid::CuVector{Int32}
    L::Any; U::Any; Lplan::Any; Uplan::Any
    gco::Any                                  # GPUCO when the preconditioner solves on column owners
    p::CuVector{Int32}; q::CuVector{Int32}; Rs::CuVector{TFloat}
    u0::CuVector{TFloat}; u1::CuVector{TFloat}; u2::CuVector{TFloat}
    Rin::CuVector{TFloat}
    # GMRES
    m::Int
    V::CuMatrix{TFloat}
    W::CuVector{TFloat}; Z::CuVector{TFloat}; C::CuVector{TFloat}
    X::CuVector{TFloat}; B::CuVector{TFloat}
    w::CuVector{TFloat}; ww::CuVector{TFloat}
    hs::CuVector{TFloat}
    PW::CuMatrix{TFloat}                     # low-synch: [w.*p  w.*Ap] (npoin x 2)
    Gd::CuVector{TFloat}                     # [V[:,1:j]' PW[:,1]; V[:,1:j]' PW[:,2]] (2(m+1))
    ad::CuVector{TFloat}; cd::CuVector{TFloat}
    # seconds: matvec, precond, orthogonalise, upload, solves
    tm::Vector{TFloat}; nm::Vector{Int}
    ncx::Any                                  # GPUNCX: the projection in one round (several ranks)
end

# cuSPARSE triangular solve with the analysis done ONCE per factorisation (CUDA.jl's
# ldiv!/sv! redo it on every call: 10 ms instead of ~1 ms on a 200k vertical operator).
# X and Y are fixed device vectors the descriptors are bound to.
mutable struct SpSVPlan
    descA::Any; descX::Any; descY::Any; spsv::Any; buf::CuVector{UInt8}; A::Any; X::Any; Y::Any
end
function SpSVPlan(A::CuSparseMatrixCSR{TFloat}, uplo::Char, X::CuVector{TFloat}, Y::CuVector{TFloat})
    descA = CUSPARSE.CuSparseMatrixDescriptor(A, 'O')
    fm = Ref{CUSPARSE.cusparseFillMode_t}(uplo); dt = Ref{CUSPARSE.cusparseDiagType_t}('N')
    CUSPARSE.cusparseSpMatSetAttribute(descA, 'F', fm, Csize_t(sizeof(fm)))
    CUSPARSE.cusparseSpMatSetAttribute(descA, 'D', dt, Csize_t(sizeof(dt)))
    descX = CUSPARSE.CuDenseVectorDescriptor(X); descY = CUSPARSE.CuDenseVectorDescriptor(Y)
    spsv = CUSPARSE.CuSparseSpSVDescriptor()
    algo = CUSPARSE.CUSPARSE_SPSV_ALG_DEFAULT
    out = Ref{Csize_t}()
    CUSPARSE.cusparseSpSV_bufferSize(CUSPARSE.handle(), 'N', Ref{Float64}(1.0), descA, descX, descY,
                                     Float64, algo, spsv, out)
    buf = CuVector{UInt8}(undef, max(Int(out[]), 1))
    CUSPARSE.cusparseSpSV_analysis(CUSPARSE.handle(), 'N', Ref{Float64}(1.0), descA, descX, descY,
                                   Float64, algo, spsv, buf)
    return SpSVPlan(descA, descX, descY, spsv, buf, A, X, Y)
end
spsv_solve!(P::SpSVPlan) =
    CUSPARSE.cusparseSpSV_solve(CUSPARSE.handle(), 'N', Ref{Float64}(1.0), P.descA, P.descX, P.descY,
                                Float64, CUSPARSE.CUSPARSE_SPSV_ALG_DEFAULT, P.spsv)

#-----------------------------------------------------------------------------
# assemble_mpi!(x, cache) on device vectors: the same two phases as the host routine
# (sum at the owner's first copy, send the sums back to every copy), with only the
# exchanged entries crossing the bus. Own message buffers and tags (61/62): every rank
# runs this same code, so the messages match. Self-messages carry the periodic copies.
#-----------------------------------------------------------------------------
mutable struct GPUAssembler
    comm::MPI.Comm
    send_ranks::Vector{Int}; send_off::Vector{Int}      # active_send_ranks, offsets into send_cat
    recv_ranks::Vector{Int}; recv_off::Vector{Int}      # active_recv_ranks, offsets into recv_cat
    send_cat::CuVector{Int32}; recvback_cat::CuVector{Int32}; recv_cat::CuVector{Int32}
    nq::Int
    dsend::Vector{CuVector{TFloat}}; drecv::Vector{CuVector{TFloat}}
    hsend::Matrix{TFloat}; hrecv::Matrix{TFloat}
    sbuf::Vector{Vector{TFloat}}; rbuf::Vector{Vector{TFloat}}   # phase-1 messages
    bsbuf::Vector{Vector{TFloat}}; brbuf::Vector{Vector{TFloat}} # phase-2 messages
end

function GPUAssembler(cache, nq::Int)
    cache === nothing && return nothing
    sr = copy(cache.active_send_ranks); rr = copy(cache.active_recv_ranks)
    soff = [0]; for o in sr; push!(soff, soff[end] + length(cache.send_i[o + 1])); end
    roff = [0]; for r in rr; push!(roff, roff[end] + length(cache.recv_idx_buffers[r + 1])); end
    scat = Int32[]; bcat = Int32[]; rcat = Int32[]
    for o in sr
        append!(scat, Int32.(cache.send_i[o + 1])); append!(bcat, Int32.(cache.recvback_idx_buffers[o + 1]))
    end
    for r in rr; append!(rcat, Int32.(cache.recv_idx_buffers[r + 1])); end
    ns = soff[end]; nr = roff[end]
    return GPUAssembler(cache.comm, sr, soff, rr, roff, CuArray(scat), CuArray(bcat), CuArray(rcat), nq,
                        [CUDA.zeros(TFloat, max(ns, 1)) for _ = 1:nq], [CUDA.zeros(TFloat, max(nr, 1)) for _ = 1:nq],
                        zeros(max(ns, 1), nq), zeros(max(nr, 1), nq),
                        [zeros((soff[k + 1] - soff[k]) * nq) for k = 1:length(sr)],
                        [zeros((roff[k + 1] - roff[k]) * nq) for k = 1:length(rr)],
                        [zeros((roff[k + 1] - roff[k]) * nq) for k = 1:length(rr)],
                        [zeros((soff[k + 1] - soff[k]) * nq) for k = 1:length(sr)])
end

function _katomic_add!(a, idx, v, n)
    k = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if k <= n
        @inbounds CUDA.@atomic a[idx[k]] += v[k]
    end
    return nothing
end
function _gpu_atomic_add!(a, idx, v, n::Int)
    n == 0 && return a
    @cuda threads = 256 blocks = cld(n, 256) _katomic_add!(a, idx, v, n)
    return a
end

function gpu_assemble!(G::GPUAssembler, cols)
    nq = length(cols); nq <= G.nq || error("gpu_assemble!: $nq columns, assembler built for $(G.nq)")
    ns = G.send_off[end]; nr = G.recv_off[end]
    # phase 1: copies -> owner
    for (j, c) in enumerate(cols)
        ns > 0 && (G.dsend[j] .= view(c, G.send_cat); copyto!(G.hsend, (j - 1) * size(G.hsend, 1) + 1, G.dsend[j], 1, ns))
    end
    reqs = MPI.Request[]
    for (k, o) in enumerate(G.send_ranks)
        b = G.sbuf[k]; n = G.send_off[k + 1] - G.send_off[k]
        @inbounds for j = 1:nq, i = 1:n; b[(i - 1) * nq + j] = G.hsend[G.send_off[k] + i, j]; end
        push!(reqs, MPI.Isend(view(b, 1:n * nq), G.comm; dest = o, tag = 61))
    end
    for (k, r) in enumerate(G.recv_ranks)
        n = G.recv_off[k + 1] - G.recv_off[k]
        push!(reqs, MPI.Irecv!(view(G.rbuf[k], 1:n * nq), G.comm; source = r, tag = 61))
    end
    _tw = time_ns(); MPI.Waitall(reqs); _wt = (time_ns() - _tw) * 1e-9
    for (k, r) in enumerate(G.recv_ranks)
        b = G.rbuf[k]; n = G.recv_off[k + 1] - G.recv_off[k]
        @inbounds for j = 1:nq, i = 1:n; G.hrecv[G.recv_off[k] + i, j] = b[(i - 1) * nq + j]; end
    end
    for (j, c) in enumerate(cols)
        nr > 0 || continue
        copyto!(G.drecv[j], 1, G.hrecv, (j - 1) * size(G.hrecv, 1) + 1, nr)
        _gpu_atomic_add!(c, G.recv_cat, G.drecv[j], nr)
    end
    # phase 2: owner sums -> every copy
    for (j, c) in enumerate(cols)
        nr > 0 && (G.drecv[j] .= view(c, G.recv_cat); copyto!(G.hrecv, (j - 1) * size(G.hrecv, 1) + 1, G.drecv[j], 1, nr))
    end
    reqs = MPI.Request[]
    for (k, r) in enumerate(G.recv_ranks)
        b = G.bsbuf[k]; n = G.recv_off[k + 1] - G.recv_off[k]
        @inbounds for j = 1:nq, i = 1:n; b[(i - 1) * nq + j] = G.hrecv[G.recv_off[k] + i, j]; end
        push!(reqs, MPI.Isend(view(b, 1:n * nq), G.comm; dest = r, tag = 62))
    end
    for (k, o) in enumerate(G.send_ranks)
        n = G.send_off[k + 1] - G.send_off[k]
        push!(reqs, MPI.Irecv!(view(G.brbuf[k], 1:n * nq), G.comm; source = o, tag = 62))
    end
    _tw = time_ns(); MPI.Waitall(reqs); _wt += (time_ns() - _tw) * 1e-9
    hevi_prof_on() && (GPU_SUBT[4] += _wt; GPU_SUBN[4] += 1)
    for (k, o) in enumerate(G.send_ranks)
        b = G.brbuf[k]; n = G.send_off[k + 1] - G.send_off[k]
        @inbounds for j = 1:nq, i = 1:n; G.hsend[G.send_off[k] + i, j] = b[(i - 1) * nq + j]; end
    end
    for (j, c) in enumerate(cols)
        ns > 0 || continue
        copyto!(G.dsend[j], 1, G.hsend, (j - 1) * size(G.hsend, 1) + 1, ns)
        c[G.recvback_cat] = G.dsend[j]
    end
    return cols
end

# GPU memory of this process: what CUDA.jl has handed out, what its pool holds, and the
# device-wide free/total (all processes, contexts included)
function _gpu_memline(tag, D)
    used = try CUDA.used_memory() catch; -1 end
    cached = try CUDA.cached_memory() catch; -1 end
    free = try CUDA.free_memory() catch; -1 end
    tot = try CUDA.total_memory() catch; -1 end
    gb(x) = x / 2^30
    @printf(" # [schur gpu mem] %s rank %d: CUDA.jl used %.3f GB, pool %.3f GB; device free %.2f of %.2f GB\n",
            tag, MPI.Comm_rank(D.comm), gb(used), gb(cached), gb(free), gb(tot))
    flush(stdout)
    return nothing
end

#-----------------------------------------------------------------------------
# The column-owner preconditioner (AlgSchurCO, vprecond_algebraic.jl) on the device:
# the same two exchanges (cut columns' right-hand sides to the owner, solutions back),
# staged through the host; the owner's LU in cuSPARSE triangular solves.
#-----------------------------------------------------------------------------
mutable struct GPUCO
    co::Any
    nown::Int
    own_u::CuVector{Int32}; own_k::CuVector{Int32}
    s_off::Vector{Int}; s_cat::Any; r_off::Vector{Int}; r_cat::Any
    rhs::CuVector{TFloat}; sol::CuVector{TFloat}; solu::CuVector{TFloat}; xu::CuVector{TFloat}
    ds::Any; dr::Any; hs::Vector{TFloat}; hr::Vector{TFloat}
    fac::Any; L::Any; U::Any
    p::CuVector{Int32}; q::CuVector{Int32}; Rs::CuVector{TFloat}
    u1::CuVector{TFloat}; u2::CuVector{TFloat}; Lplan::Any; Uplan::Any
    tu::CuVector{TFloat}                     # staging for the owned unknowns (no per-apply temporaries)
end

function GPUCO(co, nu::Int)
    ou = Int32[u for u = 1:nu if co.ownloc[u] > 0]; ok = Int32[co.ownloc[u] for u in ou]
    soff = [0]; for us in co.send_u; push!(soff, soff[end] + length(us)); end
    roff = [0]; for ks in co.recv_k; push!(roff, roff[end] + length(ks)); end
    scat = Int32.(_flatcat(Int, co.send_u)); rcat = Int32.(_flatcat(Int, co.recv_k))
    ns = soff[end]; nr = roff[end]; no = max(co.nown, 1)
    return GPUCO(co, co.nown, CuArray(ou), CuArray(ok), soff, ns > 0 ? CuArray(scat) : nothing,
                 roff, nr > 0 ? CuArray(rcat) : nothing,
                 CUDA.zeros(TFloat, no), CUDA.zeros(TFloat, no), CUDA.zeros(TFloat, nu), CUDA.zeros(TFloat, nu),
                 ns > 0 ? CUDA.zeros(TFloat, ns) : nothing, nr > 0 ? CUDA.zeros(TFloat, nr) : nothing,
                 zeros(ns), zeros(nr), nothing, nothing, nothing,
                 CUDA.zeros(Int32, no), CUDA.zeros(Int32, no), CUDA.zeros(TFloat, no),
                 CUDA.zeros(TFloat, no), CUDA.zeros(TFloat, no), nothing, nothing,
                 CUDA.zeros(TFloat, max(length(ou), 1)))
end

function _gpu_co_factors!(G::GPUCO)
    F = G.co.fac
    (F === nothing || G.fac === F) && return G
    G.L = _csr(F.L); G.U = _csr(F.U)
    copyto!(G.p, Int32.(F.p)); copyto!(G.q, Int32.(F.q)); copyto!(G.Rs, Vector{TFloat}(F.Rs))
    G.Lplan = SpSVPlan(G.L, 'L', G.u1, G.u2)
    G.Uplan = SpSVPlan(G.U, 'U', G.u2, G.u1)
    G.fac = F
    return G
end

function _gpu_co_precond!(V, D, G::GPUCO)
    co = G.co
    t0 = _gtic()
    G.xu .= view(V, D.rep)
    if length(G.own_u) > 0
        G.tu .= view(G.xu, G.own_u); G.rhs[G.own_k] = G.tu
    end
    ns = G.s_off[end]; nr = G.r_off[end]
    if ns > 0
        G.ds .= view(G.xu, G.s_cat); copyto!(G.hs, 1, G.ds, 1, ns)
        for i = 1:length(co.send_ranks)
            copyto!(co.sb1[i], 1, G.hs, G.s_off[i] + 1, G.s_off[i + 1] - G.s_off[i])
        end
    end
    _gtoc!(9, t0); t0 = _gtic()
    _co_exchange!(co.comm, co.send_ranks, co.sb1, co.recv_ranks, co.rb1, 71)
    if nr > 0
        for i = 1:length(co.recv_ranks)
            copyto!(G.hr, G.r_off[i] + 1, co.rb1[i], 1, G.r_off[i + 1] - G.r_off[i])
        end
        copyto!(G.dr, 1, G.hr, 1, nr)
        G.rhs[G.r_cat] = G.dr
    end
    _gtoc!(10, t0); t0 = _gtic()
    if G.nown > 0
        G.u2 .= G.Rs .* G.rhs
        G.u1 .= view(G.u2, G.p)
        spsv_solve!(G.Lplan); spsv_solve!(G.Uplan)
        G.sol[G.q] = G.u1
    end
    _gtoc!(11, t0); t0 = _gtic()
    if nr > 0
        G.dr .= view(G.sol, G.r_cat); copyto!(G.hr, 1, G.dr, 1, nr)
        for i = 1:length(co.recv_ranks)
            copyto!(co.sb2[i], 1, G.hr, G.r_off[i] + 1, G.r_off[i + 1] - G.r_off[i])
        end
    end
    _co_exchange!(co.comm, co.recv_ranks, co.sb2, co.send_ranks, co.rb2, 72)
    if ns > 0
        for i = 1:length(co.send_ranks)
            copyto!(G.hs, G.s_off[i] + 1, co.rb2[i], 1, G.s_off[i + 1] - G.s_off[i])
        end
        copyto!(G.ds, 1, G.hs, 1, ns)
        G.solu[G.s_cat] = G.ds
    end
    if length(G.own_u) > 0
        G.tu .= view(G.sol, G.own_k); G.solu[G.own_u] = G.tu
    end
    V .= view(G.solu, D.uid)
    _gtoc!(10, t0)
    return V
end

# sub-timers of the device operator and preconditioner (JEXPRESSO_HEVI_PROFILE; each
# piece is bracketed by device synchronisations, so the pieces add up to what a rank
# waits for, MPI waits included)
const GPU_SUBNAMES = ("spmv", "ghost gather", "dss pack", "dss mpi wait", "minv+scatter", "ghost scatter",
                      "elem kernels", "pointwise", "pc gather", "pc exchange", "pc lu", "pc back+slave",
                      "x pack", "x sum+minv", "x hang")
const GPU_SUBT = zeros(length(GPU_SUBNAMES))
const GPU_SUBN = zeros(Int, length(GPU_SUBNAMES))
@inline _gtic() = hevi_prof_on() ? (CUDA.synchronize(); time_ns()) : UInt64(0)
@inline function _gtoc!(k::Int, t0::UInt64)
    if hevi_prof_on()
        CUDA.synchronize(); GPU_SUBT[k] += (time_ns() - t0) * 1e-9; GPU_SUBN[k] += 1
    end
    return nothing
end

const SCHUR_GPU_DATA = Ref{Any}(nothing)
const SCHUR_GPU_CHECKED = Ref(false)
include("schur_gpu_ncx.jl")
SCHUR_GPU_ON[] = true

_cu(x) = CuArray(x)
_csr(A::SparseMatrixCSC) = CuSparseMatrixCSR(SparseMatrixCSC{TFloat, Int32}(A))

#-----------------------------------------------------------------------------
# element kernels: block = one element, thread (i,j,k) = one node
#-----------------------------------------------------------------------------
function _kgrad!(R, P, cT, Gm, DT, ::Val{N}) where {N}
    i = Int(threadIdx().x); j = Int(threadIdx().y); k = Int(threadIdx().z); e = Int(blockIdx().x)
    Pel = CuStaticSharedArray(TSolve, (N, N, N))
    D   = CuStaticSharedArray(TSolve, (N, N))
    @inbounds begin
        Pel[i, j, k] = TSolve(P[cT[i, j, k, e]])
        k == 1 && (D[i, j] = TSolve(DT[i, j]))
    end
    sync_threads()
    @inbounds begin
        a = zero(TSolve); b = zero(TSolve); c = zero(TSolve)
        for m = 1:N
            a += D[i, m] * Pel[m, j, k]
            b += D[j, m] * Pel[i, m, k]
            c += D[k, m] * Pel[i, j, m]
        end
        base = (e - 1) * N * N * N + (k - 1) * N * N + (j - 1) * N + i
        R[base, 1] = a * Gm[i, j, k, 1, e] + b * Gm[i, j, k, 2, e] + c * Gm[i, j, k, 3, e]
        R[base, 2] = a * Gm[i, j, k, 4, e] + b * Gm[i, j, k, 5, e] + c * Gm[i, j, k, 6, e]
        R[base, 3] = a * Gm[i, j, k, 7, e] + b * Gm[i, j, k, 8, e] + c * Gm[i, j, k, 9, e]
    end
    return nothing
end

function _kdiv!(r, vx, vy, vz, wall, wallx, wally, cT, Gm, DT, ::Val{N}) where {N}
    i = Int(threadIdx().x); j = Int(threadIdx().y); k = Int(threadIdx().z); e = Int(blockIdx().x)
    Mx = CuStaticSharedArray(TSolve, (N, N, N))
    My = CuStaticSharedArray(TSolve, (N, N, N))
    Mz = CuStaticSharedArray(TSolve, (N, N, N))
    D  = CuStaticSharedArray(TSolve, (N, N))
    @inbounds begin
        ip = cT[i, j, k, e]
        Mx[i, j, k] = wallx[ip] ? zero(TSolve) : TSolve(vx[ip])
        My[i, j, k] = wally[ip] ? zero(TSolve) : TSolve(vy[ip])
        Mz[i, j, k] = wall[ip]  ? zero(TSolve) : TSolve(vz[ip])
        k == 1 && (D[i, j] = TSolve(DT[i, j]))
    end
    sync_threads()
    @inbounds begin
        axξ = zero(TSolve); axη = zero(TSolve); axζ = zero(TSolve)
        ayξ = zero(TSolve); ayη = zero(TSolve); ayζ = zero(TSolve)
        azξ = zero(TSolve); azη = zero(TSolve); azζ = zero(TSolve)
        for m = 1:N
            dξm = D[i, m]; dηm = D[j, m]; dζm = D[k, m]
            axξ += dξm * Mx[m, j, k]; axη += dηm * Mx[i, m, k]; axζ += dζm * Mx[i, j, m]
            ayξ += dξm * My[m, j, k]; ayη += dηm * My[i, m, k]; ayζ += dζm * My[i, j, m]
            azξ += dξm * Mz[m, j, k]; azη += dηm * Mz[i, m, k]; azζ += dζm * Mz[i, j, m]
        end
        r[i, j, k, e] =
            (axξ * Gm[i, j, k, 1, e] + axη * Gm[i, j, k, 2, e] + axζ * Gm[i, j, k, 3, e]) +
            (ayξ * Gm[i, j, k, 4, e] + ayη * Gm[i, j, k, 5, e] + ayζ * Gm[i, j, k, 6, e]) +
            (azξ * Gm[i, j, k, 7, e] + azη * Gm[i, j, k, 8, e] + azζ * Gm[i, j, k, 9, e])
    end
    return nothing
end

#-----------------------------------------------------------------------------
# setup: mesh-dependent data once per mesh; coefficients and factors per solve
#-----------------------------------------------------------------------------
function _schur_gpu_data(params, op, sch)
    mesh = params.mesh
    A  = _schur_ncmats(params)
    gc = _schur_geom(params)
    gc === nothing && error("schur_gpu: needs the element-contiguous geometry (JEXPRESSO_SCHUR_ELT=1)")
    sch.pc isa AlgSchurPrecond || error("schur_gpu: needs the algebraic Schur preconditioner (:imex_precond => :algebraic)")
    D = SCHUR_GPU_DATA[]
    if D !== nothing && D.conn === mesh.connijk && D.je === params.metrics.Je && D.ncm === A
        return D
    end
    lold = D !== nothing                      # new mesh (AMR): the old device arrays go with this GC
    lold && (SCHUR_GPU_DATA[] = nothing; D = nothing)
    # the previous mesh's host data is garbage by now: collect it (one full collection; it used to be
    # two) and hand the freed pages back to the OS (glibc keeps them otherwise; P60L2 grew ~3.5 GB/rank
    # per remesh until OOM-killed)
    tgc = time()
    GC.gc(true)
    lold && CUDA.reclaim()
    Sys.islinux() && ccall(:malloc_trim, Cint, (Csize_t,), 0)
    tgc = time() - tgc
    let rss = _je_rss_now_gb(), c = mesh.parts.comm
        # live Julia heap right after the full collection: separates objects still referenced (a
        # Julia-level leak) from RSS the allocator / C libraries (p4est, MPI, CUDA) keep
        live = Base.gc_live_bytes() / 1.0e9
        mx = MPI.Allreduce(rss, MPI.MAX, c); av = MPI.Allreduce(rss, MPI.SUM, c) / MPI.Comm_size(c)
        lmx = MPI.Allreduce(live, MPI.MAX, c); lav = MPI.Allreduce(live, MPI.SUM, c) / MPI.Comm_size(c)
        tg = MPI.Allreduce(tgc, MPI.MAX, c)
        MPI.Comm_rank(c) == 0 && @printf(" # [mem] new mesh (%d elements on rank 0): RSS now per rank max %.2f GB, avg %.2f GB; live Julia heap max %.2f GB, avg %.2f GB (after GC + malloc_trim, %.2f s)\n",
                                          Int(mesh.nelem), mx, av, lmx, lav, tg)
    end
    comm = mesh.parts.comm; nranks = MPI.Comm_size(comm); rank = MPI.Comm_rank(comm)
    t0 = time()
    npoin = Int(mesh.npoin); nelem = Int(mesh.nelem); ngl = Int(mesh.ngl)
    nh = length(A.Sh)
    S = A.S                      # the scatter CSC, built once with the other ncm maps
    z() = CUDA.zeros(TFloat, npoin)
    e4() = CUDA.zeros(TFloat, ngl, ngl, ngl, nelem)
    G3() = CUDA.zeros(TFloat, npoin, 3)
    R3M() = CUDA.zeros(TFloat, ngl * ngl * ngl * nelem, 3)
    b = sch.pc.base
    nu = b.nu
    m = sch.ws.m
    D = SchurGPUData(mesh.connijk, params.metrics.Je, A, npoin, nelem, ngl, nh, nu,
                     CuArray{Int32}(gc.cT), CuArray(gc.Gm), CuArray(gc.DT),
                     CuArray(Vector{TFloat}(params.Minv)),
                     _csr(A.Bin), _csr(A.Bout), _csr(S), CuArray{Int32}(A.Sh),
                     nranks == 1 ? _schur_gpu_seam(params, op) : nothing, CUDA.zeros(TFloat, npoin),
                     comm, nranks,
                     nranks > 1 ? GPUAssembler(op.dss_cache, 3) : nothing,
                     (nranks > 1 && b.vcache !== nothing) ? GPUAssembler(b.vcache, 1) : nothing,
                     (nranks > 1 && b.vcache !== nothing) ? CuArray(Vector{TFloat}(b.invmult)) : nothing,
                     size(A.Bin_g, 1) > 0 ? _csr(A.Bin_g) : nothing,
                     size(A.Bout_g, 1) > 0 ? _csr(A.Bout_g) : nothing,
                     size(A.Sg, 1) > 0 ? _csr(A.Sg) : nothing,
                     _gpu_gidx(mesh, A.glocal), _gpu_gidx(mesh, mesh.cgip_local),
                     size(A.Bin_g, 1) > 0 ? CUDA.zeros(TFloat, size(A.Bin_g, 1)) : nothing,
                     size(A.Sg, 1) > 0 ? CUDA.zeros(TFloat, size(A.Sg, 1)) : nothing,
                     zeros(length(A.bp)), zeros(length(A.bc)),
                     isempty(A.glocal) ? nothing : CUDA.zeros(TFloat, length(A.glocal)),
                     isempty(mesh.cgip_local) ? nothing : CUDA.zeros(TFloat, length(mesh.cgip_local)),
                     CuArray(Vector{Bool}(op.wallx)), CuArray(Vector{Bool}(op.wally)),
                     CuArray(Vector{Bool}(op.wall)),
                     z(), z(), z(), z(), z(), z(),
                     z(), CUDA.zeros(TFloat, max(nh, 1)), z(), (z(), z(), z()),
                     G3(), z(), z(), z(), z(), z(), z(), z(), z(), z(), z(),
                     R3M(), e4(),
                     nothing, CuArray{Int32}(b.rep), CuArray{Int32}(b.uid), nothing, nothing, nothing, nothing,
                     sch.pc.co === nothing ? nothing : GPUCO(sch.pc.co, nu),
                     CUDA.zeros(Int32, nu), CUDA.zeros(Int32, nu), CUDA.zeros(TFloat, nu),
                     CUDA.zeros(TFloat, nu), CUDA.zeros(TFloat, nu), CUDA.zeros(TFloat, nu),
                     z(),
                     m, CUDA.zeros(TFloat, npoin, m + 1), z(), z(), z(), z(), z(),
                     CuArray(sch.ws.inner.w), z(), CUDA.zeros(TFloat, m + 1),
                     CUDA.zeros(TFloat, npoin, 2), CUDA.zeros(TFloat, 2 * (m + 1)),
                     CUDA.zeros(TFloat, m + 1), CUDA.zeros(TFloat, m + 1),
                     zeros(5), zeros(Int, 5), nothing)
    _schur_gpu_bounds(D, A, b, sch.pc.co, rank)
    nranks > 1 && op.dss_cache !== nothing && _ncx_on() && (D.ncx = _gpu_ncx_build(params, op, A, comm))
    SCHUR_GPU_DATA[] = D
    get(ENV, "JEXPRESSO_SCHUR_GPU_CHECK", "0") == "2" && (SCHUR_GPU_CHECKED[] = false)   # 2: check every new mesh
    (rank == 0 || get(ENV, "JEXPRESSO_SCHUR_GPU_VERBOSE", "0") == "1") &&
        @printf(" # [schur gpu] rank %d of %d on %s (%s): %d points, %d elements, %d hanging rows, nnz Bin %d Bout %d; restart %d; set up in %.2f s\n",
                rank, nranks, CUDA.name(CUDA.device()), get(ENV, "CUDA_VISIBLE_DEVICES", "all"), npoin, nelem, nh,
                nnz(A.Bin), nnz(A.Bout), m, time() - t0)
    flush(stdout)
    get(ENV, "JEXPRESSO_SCHUR_GPU_MEM", "0") == "1" && _gpu_memline("setup", D)
    return D
end

#-----------------------------------------------------------------------------
# Rebuild the device operator from a dump written by _schur_dump (single rank,
# no MPI, no preconditioner).  Used by tools/schur_gpu_bench.jl to time _gpu_H!
# without paying the full case setup and driver JIT.  Only the fields _gpu_H!
# reads are filled; everything the preconditioner / GMRES / MPI needs is a
# dummy.  KEEP IN SYNC with the SchurGPUData constructor in _schur_gpu_data.
#-----------------------------------------------------------------------------
function _schur_gpu_data_from_dump(d; m::Int = 40)
    npoin = Int(d.npoin); nelem = Int(d.nelem); ngl = Int(d.ngl)
    nh = length(d.Sh); nu = length(d.rep)
    z() = CUDA.zeros(TFloat, npoin)
    e4() = CUDA.zeros(TFloat, ngl, ngl, ngl, nelem)
    G3() = CUDA.zeros(TFloat, npoin, 3)
    R3M() = CUDA.zeros(TFloat, ngl * ngl * ngl * nelem, 3)
    rows = Int[]; cols = Int[]; vals = TFloat[]
    for r = 1:nh, kk = d.Sptr[r]:d.Sptr[r + 1] - 1
        push!(rows, r); push!(cols, d.Scol[kk]); push!(vals, d.Sval[kk])
    end
    S = sparse(rows, cols, vals, max(nh, 1), npoin)
    grp = Dict{Int, Vector{Int}}()
    for ip = 1:npoin
        push!(get!(grp, Int(d.ip2gip[ip]), Int[]), ip)
    end
    qI = Int[]; qJ = Int[]
    for (_, ips) in grp, a in ips, b in ips
        push!(qI, a); push!(qJ, b)
    end
    Qseam = length(qI) > npoin ? _csr(sparse(qI, qJ, ones(length(qI)), npoin, npoin)) : nothing
    D = SchurGPUData(nothing, nothing, (plan = nothing,), npoin, nelem, ngl, nh, nu,
                     CuArray{Int32}(d.cT), CuArray(d.Gm), CuArray(d.DT),
                     CuArray(d.Minv),
                     _csr(d.Bin), _csr(d.Bout), _csr(S), CuArray{Int32}(d.Sh),
                     Qseam, CUDA.zeros(TFloat, npoin),
                     MPI.COMM_SELF, 1,
                     nothing, nothing, nothing, nothing, nothing, nothing,
                     nothing, nothing, nothing, nothing, zeros(TFloat, 0), zeros(TFloat, 0),
                     nothing, nothing,
                     CuArray(Vector{Bool}(d.wallx)), CuArray(Vector{Bool}(d.wally)),
                     CuArray(Vector{Bool}(d.wall)),
                     CuArray(d.beta), CuArray(d.ibt), CuArray(d.vx), CuArray(d.vy),
                     CuArray(d.vz), CuArray(d.den),
                     z(), CUDA.zeros(TFloat, max(nh, 1)), z(), (z(), z(), z()),
                     G3(), z(), z(), z(), z(), z(), z(), z(), z(), z(), z(),
                     R3M(), e4(),
                     nothing, CuArray{Int32}(d.rep), CuArray{Int32}(d.uid),
                     nothing, nothing, nothing, nothing,
                     nothing,
                     CUDA.zeros(Int32, nu), CUDA.zeros(Int32, nu), CUDA.zeros(TFloat, nu),
                     CUDA.zeros(TFloat, nu), CUDA.zeros(TFloat, nu), CUDA.zeros(TFloat, nu),
                     z(),
                     m, CUDA.zeros(TFloat, npoin, m + 1), z(), z(), z(), z(), z(),
                     CuArray(d.w), z(), CUDA.zeros(TFloat, m + 1),
                     CUDA.zeros(TFloat, npoin, 2), CUDA.zeros(TFloat, 2 * (m + 1)),
                     CUDA.zeros(TFloat, m + 1), CUDA.zeros(TFloat, m + 1),
                     zeros(5), zeros(Int, 5), nothing)
    copyto!(D.B, d.B)
    return D
end

# every index array the kernels use @inbounds, checked on the host once per mesh: under MPS
# an out-of-range access is a fatal GPU error that takes down every process on that device
function _schur_gpu_bounds(D, A, b, co, rank)
    chk(name, v, lo, hi) = (v === nothing || isempty(v) || all(x -> lo <= x <= hi, v)) ||
        error("schur_gpu (rank $rank): $name out of range [$lo, $hi]: min $(minimum(v)) max $(maximum(v))")
    np = D.npoin; nu = D.nu
    chk("Sh", A.Sh, 1, np); chk("Scol", A.Scol, 1, np)
    chk("gidx_p", D.gidx_p === nothing ? nothing : Array(D.gidx_p), 1, np)
    chk("gidx_c", D.gidx_c === nothing ? nothing : Array(D.gidx_c), 1, np)
    chk("rep", b.rep, 1, np); chk("uid", b.uid, 1, nu)
    chk("cT", Array(D.cT), 1, np)
    if co !== nothing
        chk("co.ownloc", co.ownloc, 0, co.nown)
        for us in co.send_u; chk("co.send_u", us, 1, nu); end
        for ks in co.recv_k; chk("co.recv_k", ks, 1, co.nown); end
    end
    return nothing
end

# local point index of each received ghost value (zip semantics of the host loops)
function _gpu_gidx(mesh, gips)
    isempty(gips) && return nothing
    return CuArray(Int32[Int32(mesh.gip2ip[g]) for g in gips])
end

# assemble_mpi!(x, op.dss_cache) on ONE rank: periodic images are separate local points
# with the same global id, merged by the assembler's sum. Q x = sum over the copies,
# checked against assemble_mpi! itself.
function _schur_gpu_seam(params, op)
    op.dss_cache === nothing && return nothing
    mesh = params.mesh; npoin = Int(mesh.npoin)
    grp = Dict{Int, Vector{Int}}()
    for ip = 1:npoin
        push!(get!(grp, Int(mesh.ip2gip[ip]), Int[]), ip)
    end
    I = Int[]; J = Int[]
    for (_, ips) in grp, a in ips, b in ips
        push!(I, a); push!(J, b)
    end
    Q = sparse(I, J, ones(length(I)), npoin, npoin)
    x = [sin(0.37 * ip) + 2.0 for ip = 1:npoin]
    y = reshape(copy(x), npoin, 1); assemble_mpi!(y, op.dss_cache)
    err = maximum(abs, Q * x .- vec(y)) / maximum(abs, y)
    ncp = count(v -> length(v) > 1, values(grp))
    @printf(" # [schur gpu] periodic copies: %d points in %d multi-copy groups; seam sum vs assemble_mpi! %.2e\n",
            sum(length(v) for v in values(grp) if length(v) > 1; init = 0), ncp, err)
    err < 1e-12 || error("schur_gpu: the seam sum does not reproduce assemble_mpi! (", err, ")")
    return _csr(Q)
end

# per solve: the state-dependent pointwise coefficients and, when it changed, the factors
function _schur_gpu_coeffs!(D::SchurGPUData, op, pc, λ::Real)
    npoin = D.npoin
    lqt = _sch_lqt(op)
    g = PhysicalConst{Float64}().g
    λ2g = λ^2 * g
    β = Vector{TFloat}(undef, npoin); ibt = similar(β); vx = similar(β); vy = similar(β)
    vz = similar(β); den = similar(β)
    _schur_gpu_fill_coeffs!(β, ibt, vx, vy, vz, den, op, lqt, λ2g)
    copyto!(D.beta, β); copyto!(D.ibt, ibt); copyto!(D.vx, vx); copyto!(D.vy, vy)
    copyto!(D.vz, vz); copyto!(D.den, den)
    # the preconditioner's factorisation (refactored on the host when lam changed)
    SCHUR_GPU_NOPC[] || λ == pc.gdt || _algschur_refactor!(pc, λ)
    D.gco === nothing || _gpu_co_factors!(D.gco)
    # JEXPRESSO_SCHUR_GPU_NOPC=1: the factors are never applied, so never uploaded either (their CSR
    # copies and SpSV buffers were most of the device memory: P60L2 ran out at 35751 elements)
    # JEXPRESSO_SCHUR_GPU_HOSTLU=1: the factors stay on the host (UMFPACK solve per apply, see
    # _gpu_precond!): no device CSR copies, no SpSV buffers (~15 GB per GPU on P60L2)
    SCHUR_GPU_HOSTLU[] && D.gco === nothing && (D.pcfac = pc.fac)
    if D.gco === nothing && D.pcfac !== pc.fac && !SCHUR_GPU_NOPC[] && !SCHUR_GPU_HOSTLU[]
        F = pc.fac
        D.L = _csr(F.L); D.U = _csr(F.U)
        copyto!(D.p, Int32.(F.p)); copyto!(D.q, Int32.(F.q)); copyto!(D.Rs, Vector{TFloat}(F.Rs))
        if get(ENV, "JEXPRESSO_SCHUR_GPU_SPSV", "1") == "1"
            D.Lplan = SpSVPlan(D.L, 'L', D.u1, D.u2)      # u2 = L \ u1
            D.Uplan = SpSVPlan(D.U, 'U', D.u2, D.u1)      # u1 = U \ u2
        else
            D.Lplan = nothing; D.Uplan = nothing
        end
        D.pcfac = F
    end
    return D
end

function _schur_gpu_fill_coeffs!(β, ibt, vx, vy, vz, den, op, lqt, λ2g)
    @inbounds for ip in eachindex(β)
        tpe = _sch_tpe(op, ip, lqt); Gx, Gy, Gz = _sch_G(op, ip, lqt)
        β[ip]  = op.beta[ip]
        ibt[ip] = 1.0 / (op.beta[ip] * tpe)
        vx[ip] = op.wallx[ip] ? 0.0 : Gx / tpe
        vy[ip] = op.wally[ip] ? 0.0 : Gy / tpe
        vz[ip] = op.wall[ip]  ? 0.0 : Gz / tpe
        den[ip] = 1.0 + λ2g * vz[ip]
        # JEXPRESSO_PREC=32: these are stored into TFloat arrays and then DIVIDED BY, so a
        # Float64-finite value can overflow to Inf (1/(beta*tpe) with beta*tpe -> 0) and an
        # Inf then passes `abs(den) < 1e-10` before being used as a divisor.  A NaN also
        # passes it.  Refuse both, and say where.
        if !(isfinite(ibt[ip]) && isfinite(vx[ip]) && isfinite(vy[ip]) && isfinite(vz[ip]) &&
             isfinite(den[ip]) && abs(den[ip]) > 64 * eps(TFloat))
            error("Schur (gpu): coefficient overflow/singularity at node ", ip,
                  " TFloat=", TFloat, " tpe=", tpe, " beta=", op.beta[ip],
                  " Gx=", Gx, " Gy=", Gy, " Gz=", Gz,
                  " -> ibt=", ibt[ip], " vx=", vx[ip], " vy=", vy[ip], " vz=", vz[ip],
                  " den=", den[ip])
        end
    end
    return nothing
end

#-----------------------------------------------------------------------------
# the operator
#-----------------------------------------------------------------------------
# hanging rows (local, from the pre-scatter values) then the points hanging on another
# rank's parent (overwritten), as DSS_nc_scatter_rhs! / _ncm_scatter!
function _gpu_scatter!(t, D::SchurGPUData)
    lg = D.nranks > 1
    t0 = _gtic()
    if lg && D.Sg !== nothing
        mul!(D.gbc, D.Sg, t)
        copyto!(D.hbc, 1, D.gbc, 1, length(D.gbc))
    end
    if D.nh > 0
        mul!(D.sh, D.S, t)
        t[D.Sh] = D.sh
    end
    _gtoc!(5, t0); t0 = _gtic()
    if lg
        cache = D_ghost_c[]
        send_and_receive!(cache, D.hbc)
        if D.gidx_c !== nothing
            length(cache.combined_recv_data) == length(D.gidx_c) ||
                error("schur_gpu: ghost scatter received $(length(cache.combined_recv_data)) values for $(length(D.gidx_c)) points")
            copyto!(D.grc, 1, cache.combined_recv_data, 1, length(D.gidx_c))
            t[D.gidx_c] = D.grc
        end
    end
    _gpu_orphan!((t,), D)
    _gtoc!(6, t0)
    return t
end

# orphan scatter (ncf_orphan_scatter! in Projection.jl) on device columns: the parents' final values
# go to the host, through the plan's exchange, and the interpolated values come back
const _GPU_ORPH = Ref{Any}(nothing)
function _gpu_orphan!(cols::Tuple, D::SchurGPUData)
    P = D.ncm.plan
    (P === nothing || !P.lx) && return cols
    c = _GPU_ORPH[]
    if c === nothing || c[1] !== P
        src = CuArray{Int32}(Int32.(P.osend_ip)); dst = CuArray{Int32}(Int32.(P.oip_u))
        pos = Dict(ip => u for (u, ip) in enumerate(P.oip_u))
        c = _GPU_ORPH[] = (P, src, dst, Int[pos[ip] for ip in P.orecv_ip])
    end
    _, src, dst, ru = c
    n = length(cols)
    X = get(P.obuf, n, nothing)
    if X === nothing
        X = zeros(TFloat, length(P.osend_ip), n); P.obuf[n] = X
    end
    if !isempty(P.osend_ip)
        for k = 1:n; X[:, k] .= Array(cols[k][src]); end
    end
    C = send_and_receive_cols!(P.ocache, X)
    isempty(P.oip_u) && return cols
    V = zeros(TFloat, length(P.oip_u))
    for k = 1:n
        fill!(V, 0.0)
        @inbounds for r in eachindex(ru)
            V[ru[r]] += P.orecv_w[r] * C[r, k]
        end
        cols[k][dst] = CuArray(V)
    end
    return cols
end

# what the other ranks' child faces send to this rank's parents (DSS_nc_gather_rhs!'s ghost part)
function _gpu_ghost_gather!(t, Bg, x, D::SchurGPUData)
    D.nranks > 1 || return t
    t0 = _gtic()
    if Bg !== nothing
        mul!(D.gbp, Bg, x)
        copyto!(D.hbp, 1, D.gbp, 1, length(D.gbp))
    end
    cache = D.ncm.gcache                      # cache_ghost_p, or the gather plan's cache with orphan rows
    send_and_receive!(cache, D.hbp)
    if D.gidx_p !== nothing
        length(cache.combined_recv_data) == length(D.gidx_p) ||
            error("schur_gpu: ghost gather received $(length(cache.combined_recv_data)) values for $(length(D.gidx_p)) points")
        copyto!(D.grp, 1, cache.combined_recv_data, 1, length(D.gidx_p))
        _gpu_atomic_add!(t, D.gidx_p, D.grp, length(D.gidx_p))
    end
    _gtoc!(2, t0)
    return t
end

# the halo sum: periodic copies on one rank, assemble_mpi! across ranks
function _gpu_dss!(cols, D::SchurGPUData)
    t0 = _gtic(); w0 = GPU_SUBT[4]
    if D.nranks > 1
        D.asm === nothing || gpu_assemble!(D.asm, cols)
    else
        for c in cols; _gpu_seam!(c, D); end
    end
    if hevi_prof_on()
        CUDA.synchronize(); GPU_SUBT[3] += (time_ns() - t0) * 1e-9 - (GPU_SUBT[4] - w0); GPU_SUBN[3] += 1
    end
    return cols
end

const D_ghost_p = Ref{Any}(nothing)
const D_ghost_c = Ref{Any}(nothing)

@inline function _gpu_seam!(t, D::SchurGPUData)
    D.Q === nothing && return t
    mul!(D.t2, D.Q, t); copyto!(t, D.t2)
    return t
end

function _gpu_project!(x, D::SchurGPUData; inplace::Bool = true)
    if D.ncx !== nothing
        t0 = _gtic(); mul!(D.t1, D.Bin, x); D.Bin_g === nothing || mul!(D.ncx.hb[1], D.Bin_g, x); _gtoc!(1, t0)
        _ncx_apply!((D.t1,), D.ncx, D)
        inplace && copyto!(x, D.t1)
        return inplace ? x : D.t1
    end
    t0 = _gtic(); mul!(D.t1, D.Bin, x); _gtoc!(1, t0)
    _gpu_ghost_gather!(D.t1, D.Bin_g, x, D)
    _gpu_dss!((D.t1,), D)
    D.t1 .*= D.Minv
    _gpu_scatter!(D.t1, D)
    inplace && copyto!(x, D.t1)
    return inplace ? x : D.t1
end

# Pi on 2-3 fields at once (one assemble_mpi! exchange for all of them)
function _gpu_project_n!(xs::Tuple, D::SchurGPUData; inplace::Bool = true)
    n = length(xs)
    if D.ncx !== nothing
        t0 = _gtic()
        for k = 1:n
            mul!(D.tb[k], D.Bin, xs[k]); D.Bin_g === nothing || mul!(D.ncx.hb[k], D.Bin_g, xs[k])
        end
        _gtoc!(1, t0)
        _ncx_apply!(ntuple(k -> D.tb[k], n), D.ncx, D)
        inplace && for k = 1:n; copyto!(xs[k], D.tb[k]); end
        return inplace ? xs : ntuple(k -> D.tb[k], n)
    end
    for k = 1:n
        t0 = _gtic(); mul!(D.tb[k], D.Bin, xs[k]); _gtoc!(1, t0)
        _gpu_ghost_gather!(D.tb[k], D.Bin_g, xs[k], D)
    end
    _gpu_dss!(ntuple(k -> D.tb[k], n), D)
    for k = 1:n
        D.tb[k] .*= D.Minv
        _gpu_scatter!(D.tb[k], D)
        inplace && copyto!(xs[k], D.tb[k])
    end
    return inplace ? xs : ntuple(k -> D.tb[k], n)
end

# the output of the 3-component gradient sweep, one exchange
function _gpu_assemble_n!(G::CuMatrix, R3::CuMatrix, D::SchurGPUData)
    n = size(G, 2)
    cols = ntuple(k -> view(G, :, k), n)
    if D.ncx !== nothing
        t0 = _gtic()
        for k = 1:n
            mul!(cols[k], D.Bout, view(R3, :, k)); D.Bout_g === nothing || mul!(D.ncx.hb[k], D.Bout_g, view(R3, :, k))
        end
        _gtoc!(1, t0)
        _ncx_apply!(cols, D.ncx, D)
        return G
    end
    # ONE batched sparse product: the matrix is read once for all 3 components
    t0 = _gtic(); mul!(G, D.Bout, R3); _gtoc!(1, t0)
    for k = 1:n
        _gpu_ghost_gather!(cols[k], D.Bout_g, view(R3, :, k), D)
    end
    _gpu_dss!(cols, D)
    for k = 1:n
        cols[k] .*= D.Minv
        _gpu_scatter!(cols[k], D)
    end
    return G
end

# tuple form, kept for the diagnostic / W2-budget / check paths (dispatch on the type)
function _gpu_assemble_n!(Rs::Tuple, relTs::Tuple, D::SchurGPUData)
    n = length(Rs)
    if D.ncx !== nothing
        t0 = _gtic()
        for k = 1:n
            mul!(Rs[k], D.Bout, vec(relTs[k])); D.Bout_g === nothing || mul!(D.ncx.hb[k], D.Bout_g, vec(relTs[k]))
        end
        _gtoc!(1, t0)
        _ncx_apply!(Rs, D.ncx, D)
        return Rs
    end
    for k = 1:n
        t0 = _gtic(); mul!(Rs[k], D.Bout, vec(relTs[k])); _gtoc!(1, t0)
        _gpu_ghost_gather!(Rs[k], D.Bout_g, vec(relTs[k]), D)
    end
    _gpu_dss!(Rs, D)
    for k = 1:n
        Rs[k] .*= D.Minv
        _gpu_scatter!(Rs[k], D)
    end
    return Rs
end

function _gpu_assemble!(R, relT, D::SchurGPUData)
    if D.ncx !== nothing
        t0 = _gtic(); mul!(R, D.Bout, vec(relT)); D.Bout_g === nothing || mul!(D.ncx.hb[1], D.Bout_g, vec(relT)); _gtoc!(1, t0)
        _ncx_apply!((R,), D.ncx, D)
        return R
    end
    t0 = _gtic(); mul!(R, D.Bout, vec(relT)); _gtoc!(1, t0)
    _gpu_ghost_gather!(R, D.Bout_g, vec(relT), D)
    _gpu_dss!((R,), D)
    R .*= D.Minv
    _gpu_scatter!(R, D)
    return R
end

function _gpu_H!(HP, P, D::SchurGPUData, λ::Real)
    g = PhysicalConst{Float64}().g
    N = D.ngl
    t0 = _gtic(); D.Pb .= P ./ D.beta; _gtoc!(8, t0)
    PbP = _gpu_project!(D.Pb, D; inplace = false)
    t0 = _gtic()
    PbP .*= D.beta
    @cuda threads = (N, N, N) blocks = D.nelem _kgrad!(D.R3, PbP,
                                                     D.cT, D.Gm, D.DT, Val(N))
    _gtoc!(7, t0)
    if get(ENV, "JEXPRESSO_SCHUR_GPU_BATCH", "1") == "1"
        _gpu_assemble_n!(D.G, D.R3, D)
    else
        _gpu_assemble!(view(D.G, :, 1), view(D.R3, :, 1), D)
        _gpu_assemble!(view(D.G, :, 2), view(D.R3, :, 2), D)
        _gpu_assemble!(view(D.G, :, 3), view(D.R3, :, 3), D)
    end
    t0 = _gtic()
    λg = λ * g; λ2g = λ^2 * g
    if HEVI_DIRICHLET_WALLS[]
        # the wall mask folded into the -λ scaling: same values, three broadcasts fewer
        D.rx .= -λ .* ifelse.(D.wallx, 0.0, view(D.G, :, 1))
        D.ry .= -λ .* ifelse.(D.wally, 0.0, view(D.G, :, 2))
        D.rz .= -λ .* ifelse.(D.wall, 0.0, view(D.G, :, 3)) .- λg .* (P .* D.ibt)
    else
        D.rx .= -λ .* view(D.G, :, 1)
        D.ry .= -λ .* view(D.G, :, 2)
        D.rz .= -λ .* view(D.G, :, 3) .- λg .* (P .* D.ibt)
    end
    D.mz .= D.rz .+ (-λ2g .* (D.vx .* D.rx .+ D.vy .* D.ry .+ D.vz .* D.rz)) ./ D.den
    _gtoc!(8, t0)
    local qx, qy, qz
    if get(ENV, "JEXPRESSO_SCHUR_GPU_BATCH", "1") == "1"
        qx, qy, qz = _gpu_project_n!((D.rx, D.ry, D.mz), D; inplace = false)
    else
        D.px .= D.rx; D.py .= D.ry; D.pz .= D.mz
        _gpu_project!(D.px, D); _gpu_project!(D.py, D); _gpu_project!(D.pz, D)
        qx, qy, qz = D.px, D.py, D.pz
    end
    t0 = _gtic()
    @cuda threads = (N, N, N) blocks = D.nelem _kdiv!(D.relT1, qx, qy, qz, D.wall, D.wallx, D.wally,
                                                    D.cT, D.Gm, D.DT, Val(N))
    _gtoc!(7, t0)
    _gpu_assemble!(D.d, D.relT1, D)
    t0 = _gtic()
    HP .= P .* D.ibt .+ λ .* (D.rx .* D.vx .+ D.ry .* D.vy .+ D.mz .* D.vz) .+ λ .* D.d
    _gtoc!(8, t0)
    return HP
end

# the algebraic vertical Schur preconditioner (imex_precond_apply!(::AlgSchurPrecond))
const SCHUR_GPU_NOPC = Ref(get(ENV, "JEXPRESSO_SCHUR_GPU_NOPC", "0") == "1")   # diagnostics: identity preconditioner
const SCHUR_GPU_HOSTLU = Ref(get(ENV, "JEXPRESSO_SCHUR_GPU_HOSTLU", "0") == "1") # LU solve on the host
const _HOSTLU_BUF = Ref{Tuple{Vector{TFloat}, Vector{TFloat}}}((TFloat[], TFloat[]))
function _hostlu_bufs(n::Int)
    b = _HOSTLU_BUF[]
    length(b[1]) == n || (b = _HOSTLU_BUF[] = (zeros(n), zeros(n)))
    return b
end
function _gpu_precond!(V, D::SchurGPUData, lscat::Bool)
    SCHUR_GPU_NOPC[] && return V
    lscat && copyto!(D.Rin, V)
    if D.gco !== nothing
        _gpu_co_precond!(V, D, D.gco)
        @goto slave
    end
    t0 = _gtic()
    D.u0 .= view(V, D.rep)                   # unknowns from points
    if SCHUR_GPU_HOSTLU[]                    # the rank's UMFPACK factors on the host
        hb, hx = _hostlu_bufs(length(D.u0))
        copyto!(hb, D.u0)
        ldiv!(hx, D.pcfac, hb)
        copyto!(D.u0, hx)
    else
    D.u2 .= D.Rs .* D.u0
    D.u1 .= view(D.u2, D.p)                  # (Rs .* b)[p]
    if D.Lplan !== nothing
        spsv_solve!(D.Lplan); spsv_solve!(D.Uplan)
    else
        ldiv!(D.u2, LowerTriangular(D.L), D.u1)
        ldiv!(D.u1, UpperTriangular(D.U), D.u2)
    end
    D.u0[D.q] = D.u1                         # x[q] = U \ (L \ (Rs .* b)[p])
    end
    V .= view(D.u0, D.uid)                   # points from unknowns
    _gtoc!(11, t0)
    if D.pcasm !== nothing                   # local solves differ at rank-shared points: average
        gpu_assemble!(D.pcasm, (V,))
        V .*= D.invmult
    end
    @label slave
    t0 = _gtic()
    if lscat
        V .= D.ibt .* V .- D.Rin
        _gpu_scatter!(V, D)
        V .= (V .+ D.Rin) ./ D.ibt
    end
    _gtoc!(12, t0)
    return V
end

#-----------------------------------------------------------------------------
# GMRES (krylov.jl's gmres_solve!, basis on the device)
#-----------------------------------------------------------------------------
@inline function _gpu_wdot(a, b, D::SchurGPUData)
    D.ww .= D.w .* b
    s = dot(a, D.ww)
    return D.nranks > 1 ? MPI.Allreduce(s, MPI.SUM, D.comm) : s
end
# out = V[:, 1:j]' (w .* W), summed over ranks, on the device
function _gpu_wdots!(hsj, Vj, W, D::SchurGPUData)
    D.ww .= D.w .* W
    mul!(hsj, transpose(Vj), D.ww)
    h = Array(hsj)
    if D.nranks > 1
        MPI.Allreduce!(h, MPI.SUM, D.comm)
        copyto!(hsj, h)
    end
    return h
end

function _gpu_gmres!(D::SchurGPUData, ws, λ::Real, lscat::Bool; warm::Bool = false)
    m = D.m
    V, W, Z, C, X, B = D.V, D.W, D.Z, D.C, D.X, D.B
    H = zeros(m + 1, m); cs = zeros(m); sn = zeros(m); gv = zeros(m + 1); y = zeros(m)
    prof = hevi_prof_on()
    tic() = (prof && CUDA.synchronize(); time_ns())
    toc!(k, t0) = (prof && (CUDA.synchronize(); D.tm[k] += (time_ns() - t0) * 1e-9; D.nm[k] += 1))
    warm || fill!(X, 0.0)
    bnorm = sqrt(max(_gpu_wdot(B, B, D), 0.0))
    ws.nsolve += 1
    # A NON-FINITE right-hand side is not a zero right-hand side. `!(NaN > 0)` used to
    # take the zero-RHS branch: the solve returned X = 0 and reported converged = true,
    # the recovery turned that into P = 0, and the state blew up one stage later --
    # silently, with no warning, because a "converged" solve is exactly what the caller
    # wants to hear (M0_AMR1sv3, t = 17,860). Report it as a failed solve instead, so
    # the !converged path warns and the failure is visible where it starts.
    if !isfinite(bnorm)
        fill!(X, 0.0); ws.last_iters = 0; ws.last_relres = NaN
        return (0, NaN, false)
    end
    if !(bnorm > 0.0)
        fill!(X, 0.0); ws.last_iters = 0; ws.last_relres = 0.0
        return (0, 0.0, true)
    end
    tol = max(ws.rtol * bnorm, ws.atol)
    total = 0; resid = bnorm; breakdown = false
    while true
        v1 = view(V, :, 1)
        if total == 0 && !warm
            copyto!(v1, B)
        else
            _gpu_H!(W, X, D, λ)
            v1 .= B .- W
        end
        β = sqrt(max(_gpu_wdot(v1, v1, D), 0.0))
        if β <= tol || total >= ws.maxiter
            resid = β; break
        end
        v1 .*= (1.0 / β)
        fill!(gv, 0.0); gv[1] = β; fill!(H, 0.0)
        j = 0; breakdown = false
        for jj = 1:m
            j = jj
            copyto!(Z, view(V, :, jj))
            t0 = tic(); _gpu_precond!(Z, D, lscat); toc!(2, t0)
            t0 = tic(); _gpu_H!(W, Z, D, λ); toc!(1, t0)
            t0 = tic()
            Vj = view(V, :, 1:jj)
            hsj = view(D.hs, 1:jj)
            h1 = _gpu_wdots!(hsj, Vj, W, D)
            mul!(W, Vj, hsj, -1.0, 1.0)
            h2 = _gpu_wdots!(hsj, Vj, W, D)
            mul!(W, Vj, hsj, -1.0, 1.0)
            @inbounds for i = 1:jj
                H[i, jj] = h1[i] + h2[i]
            end
            hnext = sqrt(max(_gpu_wdot(W, W, D), 0.0))
            toc!(3, t0)
            H[jj + 1, jj] = hnext
            @inbounds for i = 1:jj - 1
                t = cs[i] * H[i, jj] + sn[i] * H[i + 1, jj]
                H[i + 1, jj] = -sn[i] * H[i, jj] + cs[i] * H[i + 1, jj]
                H[i, jj] = t
            end
            ρ = hypot(H[jj, jj], H[jj + 1, jj])
            if ρ == 0.0
                cs[jj] = 1.0; sn[jj] = 0.0
            else
                cs[jj] = H[jj, jj] / ρ; sn[jj] = H[jj + 1, jj] / ρ
            end
            H[jj, jj] = ρ; H[jj + 1, jj] = 0.0
            gv[jj + 1] = -sn[jj] * gv[jj]
            gv[jj] = cs[jj] * gv[jj]
            total += 1
            resid = abs(gv[jj + 1])
            if hnext <= 1.0e-14 * max(β, 1.0)
                breakdown = true; break
            end
            view(V, :, jj + 1) .= W .* (1.0 / hnext)
            (resid <= tol || total >= ws.maxiter) && break
        end
        @inbounds for i = j:-1:1
            t = gv[i]
            for k = i + 1:j
                t -= H[i, k] * y[k]
            end
            y[i] = H[i, i] == 0.0 ? 0.0 : t / H[i, i]
        end
        mul!(C, view(V, :, 1:j), CuArray(y[1:j]))
        t0 = tic(); _gpu_precond!(C, D, lscat); toc!(2, t0)
        X .+= C
        (resid <= tol || total >= ws.maxiter || breakdown) && break
    end
    ws.niter += total
    ws.last_iters = total
    rel = resid / bnorm
    ws.last_relres = rel
    ws.worst_relres = max(ws.worst_relres, rel)
    converged = resid <= tol
    converged || (ws.nunconverged += 1)
    return (total, rel, converged)
end

#-----------------------------------------------------------------------------
# GMRES with ONE global reduction per Arnoldi step (DCGS2: the second CGS pass of a
# vector is delayed to the next step and fused with the projection of the next
# matvec; Bielich et al., Parallel Comput. 2022). Step j applies M^-1 then H to the
# provisional p = V[:,j], and ONE reduction gives
#     a = Q' p, alpha = p'p, b = Q' w, beta = p'w          (Q = V[:,1:j-1], w = H M^-1 p)
# Then
#     r = sqrt(alpha - a'a), q_j = (p - Q a)/r      -> column j-1: H[1:j-1,j-1] += a, H[j,j-1] = r
#     c = [b; (beta - a'b)/r],  H[1:j,j] = (c - H[1:j,1:j-1] a)/r,  p_next = (w - Q_j c)/r
# which is exact Arnoldi algebra (A M^-1 q_j = Q_j H[1:j,j] + p_next). The residual of
# column j-1 is known one step late, so a solve costs one extra matvec; a full cycle ends
# with one extra reduction that finalises column m.
#-----------------------------------------------------------------------------
function _gpu_gmres_ls!(D::SchurGPUData, ws, λ::Real, lscat::Bool; warm::Bool = false)
    m = D.m
    V, W, Z, C, X, B = D.V, D.W, D.Z, D.C, D.X, D.B
    H = zeros(m + 1, m); cs = zeros(m); sn = zeros(m); gv = zeros(m + 1); y = zeros(m)
    Hr = zeros(m + 1, m)            # the Arnoldi coefficients themselves (H is rotated in place)
    prof = hevi_prof_on()
    tic() = (prof && CUDA.synchronize(); time_ns())
    toc!(k, t0) = (prof && (CUDA.synchronize(); D.tm[k] += (time_ns() - t0) * 1e-9; D.nm[k] += 1))
    warm || fill!(X, 0.0)
    bnorm = sqrt(max(_gpu_wdot(B, B, D), 0.0))
    ws.nsolve += 1
    # A NON-FINITE right-hand side is not a zero right-hand side. `!(NaN > 0)` used to
    # take the zero-RHS branch: the solve returned X = 0 and reported converged = true,
    # the recovery turned that into P = 0, and the state blew up one stage later --
    # silently, with no warning, because a "converged" solve is exactly what the caller
    # wants to hear (M0_AMR1sv3, t = 17,860). Report it as a failed solve instead, so
    # the !converged path warns and the failure is visible where it starts.
    if !isfinite(bnorm)
        fill!(X, 0.0); ws.last_iters = 0; ws.last_relres = NaN
        return (0, NaN, false)
    end
    if !(bnorm > 0.0)
        fill!(X, 0.0); ws.last_iters = 0; ws.last_relres = 0.0
        return (0, 0.0, true)
    end
    tol = max(ws.rtol * bnorm, ws.atol)
    total = 0; resid = bnorm; breakdown = false
    # fused reduction: G = V[:,1:j]' [w.*p  w.*w], summed over ranks -> host (j x 2)
    # two transposed gemvs into the two halves of one contiguous buffer, ONE copy to the
    # host (a gemm with a 1e6 inner dimension and a j x 2 output parallelises badly, and
    # Array() of a strided device view copies element by element)
    function fused!(j, p, w)
        view(D.PW, :, 1) .= D.w .* p
        view(D.PW, :, 2) .= D.w .* w
        Vj = view(V, :, 1:j)
        mul!(view(D.Gd, 1:j), transpose(Vj), view(D.PW, :, 1))
        mul!(view(D.Gd, j + 1:2j), transpose(Vj), view(D.PW, :, 2))
        g = Array(view(D.Gd, 1:2j))
        D.nranks > 1 && MPI.Allreduce!(g, MPI.SUM, D.comm)
        return reshape(g, j, 2)
    end
    # apply the earlier rotations to column k, make rotation k, return |residual|
    function givens!(k)
        @inbounds for i = 1:k + 1; H[i, k] = Hr[i, k]; end
        @inbounds for i = 1:k - 1
            t = cs[i] * H[i, k] + sn[i] * H[i + 1, k]
            H[i + 1, k] = -sn[i] * H[i, k] + cs[i] * H[i + 1, k]
            H[i, k] = t
        end
        ρ = hypot(H[k, k], H[k + 1, k])
        if ρ == 0.0
            cs[k] = 1.0; sn[k] = 0.0
        else
            cs[k] = H[k, k] / ρ; sn[k] = H[k + 1, k] / ρ
        end
        H[k, k] = ρ; H[k + 1, k] = 0.0
        gv[k + 1] = -sn[k] * gv[k]
        gv[k] = cs[k] * gv[k]
        return abs(gv[k + 1])
    end
    while true
        v1 = view(V, :, 1)
        if total == 0 && !warm
            copyto!(v1, B)
        else
            _gpu_H!(W, X, D, λ)
            v1 .= B .- W
        end
        β = sqrt(max(_gpu_wdot(v1, v1, D), 0.0))
        if β <= tol || total >= ws.maxiter
            resid = β; break
        end
        v1 .*= (1.0 / β)
        fill!(gv, 0.0); gv[1] = β; fill!(H, 0.0); fill!(Hr, 0.0)
        k = 0                       # finalised columns
        breakdown = false; done = false
        for jj = 1:m
            p = view(V, :, jj)
            copyto!(Z, p)
            t0 = tic(); _gpu_precond!(Z, D, lscat); toc!(2, t0)
            t0 = tic(); _gpu_H!(W, Z, D, λ); toc!(1, t0)
            t0 = tic()
            G = fused!(jj, p, W)
            a = G[1:jj - 1, 1]; α = G[jj, 1]; bq = G[1:jj - 1, 2]; βq = G[jj, 2]
            r2 = α - dot(a, a)
            if !(r2 > 0.0)
                # p lies in span(Q): finalise column jj-1 with a zero subdiagonal and stop
                if jj > 1
                    @inbounds for i = 1:jj - 1; Hr[i, jj - 1] += a[i]; end
                    Hr[jj, jj - 1] = 0.0
                    k = jj - 1; total += 1; resid = givens!(k)
                end
                breakdown = true; toc!(3, t0); break
            end
            r = sqrt(r2)
            # q_jj = (p - Q a) / r
            if jj > 1
                copyto!(D.ad, 1, a, 1, jj - 1)
                mul!(p, view(V, :, 1:jj - 1), view(D.ad, 1:jj - 1), -1.0, 1.0)
            end
            p .*= (1.0 / r)
            # column jj-1 is complete now
            if jj > 1
                @inbounds for i = 1:jj - 1; Hr[i, jj - 1] += a[i]; end
                Hr[jj, jj - 1] = r
                k = jj - 1
                total += 1
                resid = givens!(k)
                if r <= 1.0e-14 * max(β, 1.0)
                    breakdown = true; toc!(3, t0); break
                end
                if resid <= tol || total >= ws.maxiter
                    done = true; toc!(3, t0); break
                end
            end
            # provisional column jj and the next provisional vector
            cvec = vcat(bq, (βq - dot(a, bq)) / r)
            h = copy(cvec)
            if jj > 1
                @inbounds for i = 1:jj, l = 1:jj - 1
                    h[i] -= Hr[i, l] * a[l]
                end
            end
            h ./= r
            @inbounds for i = 1:jj; Hr[i, jj] = h[i]; end
            copyto!(D.cd, 1, cvec, 1, jj)
            mul!(W, view(V, :, 1:jj), view(D.cd, 1:jj), -1.0, 1.0)
            view(V, :, jj + 1) .= W .* (1.0 / r)
            toc!(3, t0)
            if jj == m
                # finalise column m: one more reduction on p_next
                pn = view(V, :, m + 1)
                G2 = fused!(m + 1, pn, pn)
                a2 = G2[1:m, 1]; α2 = G2[m + 1, 1]
                r2b = α2 - dot(a2, a2)
                rr = r2b > 0.0 ? sqrt(r2b) : 0.0
                @inbounds for i = 1:m; Hr[i, m] += a2[i]; end
                Hr[m + 1, m] = rr
                k = m
                total += 1
                resid = givens!(k)
                (resid <= tol || total >= ws.maxiter) && (done = true)
            end
        end
        if k > 0
            @inbounds for i = k:-1:1
                t = gv[i]
                for l = i + 1:k
                    t -= H[i, l] * y[l]
                end
                y[i] = H[i, i] == 0.0 ? 0.0 : t / H[i, i]
            end
            mul!(C, view(V, :, 1:k), CuArray(y[1:k]))
            t0 = tic(); _gpu_precond!(C, D, lscat); toc!(2, t0)
            X .+= C
        end
        (done || breakdown || resid <= tol || total >= ws.maxiter) && break
    end
    ws.niter += total
    ws.last_iters = total
    rel = resid / bnorm
    ws.last_relres = rel
    ws.worst_relres = max(ws.worst_relres, rel)
    converged = resid <= tol
    converged || (ws.nunconverged += 1)
    return (total, rel, converged)
end

"""
    schur_gpu_solve!(sch, params, op, gdt, warm) -> (iters, relres, converged)

`sch.Pm = H^-1 sch.Rm` on the GPU (the drop-in for gmres_solve! in
imex3d_solve_schur!).
"""
function schur_gpu_solve!(sch, params, op, gdt::Real, warm::Bool)
    λ = Float64(gdt)
    t0 = time_ns()
    D_ghost_p[] = params.cache_ghost_p; D_ghost_c[] = params.cache_ghost_c
    D = _schur_gpu_data(params, op, sch)
    _schur_gpu_coeffs!(D, op, sch.pc, λ)
    copyto!(D.B, vec(sch.Rm))
    warm && copyto!(D.X, vec(sch.Pm))
    D.tm[4] += (time_ns() - t0) * 1e-9; D.nm[4] += 1
    lscat = get(params.inputs, :ladapt, false) == true
    if get(ENV, "JEXPRESSO_SCHUR_GPU_CHECK", "0") in ("1", "2") && !SCHUR_GPU_CHECKED[]
        _schur_gpu_check(D, sch, params, op, λ, lscat)
        SCHUR_GPU_CHECKED[] = true
    end
    ddir = get(ENV, "JEXPRESSO_SCHUR_DUMP", "")
    if !isempty(ddir) && !SCHUR_DUMPED[]
        SCHUR_DUMPED[] = true
        _schur_dump(D, sch, params, op, λ, lscat, ddir)
    end
    if get(ENV, "JEXPRESSO_PCX", "0") == "1" && !PCX_DONE[]
        PCX_DONE[] = true
        _schur_pc_experiments(D, sch, params, op, λ, lscat)
    end
    t1 = time_ns()
    res = get(ENV, "JEXPRESSO_SCHUR_GPU_LOWSYNCH", "1") == "1" ?
          _gpu_gmres_ls!(D, sch.ws, λ, lscat; warm = warm) :
          _gpu_gmres!(D, sch.ws, λ, lscat; warm = warm)
    res[3] || get(ENV, "JEXPRESSO_SCHUR_STALL_DIAG", "1") != "1" || _schur_stall_diag(D, params, op, λ, res[2])
    copyto!(vec(sch.Pm), D.X)
    D.tm[5] += (time_ns() - t1) * 1e-9; D.nm[5] += 1
    D.nm[5] % 30 == 0 && get(ENV, "JEXPRESSO_SCHUR_GPU_MEM", "0") == "1" && _gpu_memline("$(D.nm[5]) solves", D)
    if hevi_prof_on() && D.nm[5] % 30 == 0 && D.nm[1] > 0
        nmv = D.nm[1]; npc = max(D.nm[2], 1)
        io = IOBuffer()
        @printf(io, " [schur gpu split] rank %d, ms per matvec:", MPI.Comm_rank(D.comm))
        for k in (1:8..., 13:15...); @printf(io, " %s %.2f", GPU_SUBNAMES[k], 1e3 * GPU_SUBT[k] / nmv); end
        @printf(io, " | ms per precond:")
        for k = 9:12; @printf(io, " %s %.2f", GPU_SUBNAMES[k], 1e3 * GPU_SUBT[k] / npc); end
        println(String(take!(io))); flush(stdout)
    end
    if hevi_prof_on() && D.nm[5] % 30 == 0
        @printf(" [schur gpu] %d solves: %.3f s each (upload %.4f); per iteration: matvec %.2f ms, precond %.2f ms, orth %.2f ms\n",
                D.nm[5], D.tm[5] / D.nm[5], D.tm[4] / D.nm[4], 1e3 * D.tm[1] / max(D.nm[1], 1),
                1e3 * D.tm[2] / max(D.nm[2], 1), 1e3 * D.tm[3] / max(D.nm[3], 1))
        flush(stdout)
    end
    return res
end

# A solve that did not converge: where the final residual r = b - H x sits (hanging points
# of this rank's facets, points hanging on another rank's parent, walls, rank-shared points),
# and the worst points. Collective: every rank sees the same convergence flag.
#-----------------------------------------------------------------------------
# JEXPRESSO_PCX=1 (diagnostics): at the first solve, before the real one, on its rhs:
#   - Ritz values of H P^-1 (60 Arnoldi steps) with the preconditioner in use and with
#     none, and where the Ritz vectors of the smallest |theta| (and Re theta < 0) live;
#   - GMRES (classic, from zero, the solve's maxiter / rtol) with preconditioner variants.
# Everything is restored afterwards; the real solve then runs as usual.
#-----------------------------------------------------------------------------
const PCX_DONE = Ref(false)

# JEXPRESSO_SCHUR_DUMP=dir (diagnostics): at the first solve, every rank writes what the offline
# Schur test (tools/pcx_offline.jl) needs to rebuild H and the preconditioner without Jexpresso:
# coefficients, element geometry, the nc matrices with their ghost addressing, the gather plan's
# orphan rows, the preconditioner's blocks, and B with the device's H B and P^-1 B to check against.
const SCHUR_DUMPED = Ref(false)
function _schur_dump(D::SchurGPUData, sch, params, op, λ::Real, lscat::Bool, dir::AbstractString)
    comm = D.comm; rk = MPI.Comm_rank(comm); mesh = params.mesh
    A = _schur_ncmats(params); P = A.plan; pc = sch.pc; b = pc.base
    gc = _schur_geom(params)
    Bh = Array(D.B)
    HB = CUDA.zeros(TFloat, D.npoin); _gpu_H!(HB, D.B, D, λ)
    PB = copy(D.B); _gpu_precond!(PB, D, lscat)
    PiB = copy(D.B); _gpu_project!(PiB, D)
    lqt = _sch_lqt(op); nu = b.nu
    npg = length(mesh.non_conforming_facets_parents_ghost) * Int(mesh.ngl)^2
    orph = (P === nothing || !P.lx) ? (ip = Int[], w = TFloat[], gid = Int[], owner = Int[]) :
           (ip = P.orph_ip, w = P.orph_w, gid = P.gip_x[npg + 1:end], owner = P.targets_x[npg + 1:end])
    d = (rank = rk, nranks = D.nranks, λ = λ, lscat = lscat, dirichlet_walls = HEVI_DIRICHLET_WALLS[],
         g = PhysicalConst{Float64}().g, m = D.m, rtol = sch.ws.rtol, maxiter = sch.ws.maxiter,
         npoin = D.npoin, nelem = D.nelem, ngl = D.ngl,
         ip2gip = Vector{Int}(mesh.ip2gip[1:D.npoin]), gip2ip = Vector{Int32}(mesh.gip2ip),
         Minv = Vector{TFloat}(params.Minv[1:D.npoin]), w = Array(D.w), invmult = Vector{TFloat}(b.invmult),
         beta = Array(D.beta), ibt = Array(D.ibt), vx = Array(D.vx), vy = Array(D.vy), vz = Array(D.vz), den = Array(D.den),
         wall = Vector{Bool}(Array(D.wall)), wallx = Vector{Bool}(Array(D.wallx)), wally = Vector{Bool}(Array(D.wally)),
         cT = Array{Int32}(gc.cT), Gm = Array{TFloat}(gc.Gm), DT = Matrix{TFloat}(gc.DT),
         Bin = A.Bin, Bout = A.Bout, Bin_g = A.Bin_g, Bout_g = A.Bout_g, gtg = A.gtg, ggh = A.ggh,
         Sh = A.Sh, Sptr = A.Sptr, Scol = A.Scol, Sval = A.Sval, Sg = A.Sg,
         ctg = Vector{Int}(params.cache_ghost_c.send_targets), cgh = Vector{Int}(mesh.cgip_ghost),
         orph = orph,
         GzOp = pc.GzOp, DivOp = pc.DivOp, Hv = pc.Hv, Sseq = ALGSCHUR_SSEQ[], uid = b.uid, rep = b.rep,
         minv_probe = b.minv_probe, hang_u = Vector{Bool}(b.hang_u),
         beta_u = [Float64(op.beta[b.rep[u]]) for u = 1:nu], tpe_u = [_sch_tpe(op, b.rep[u], lqt) for u = 1:nu],
         WG_u = [op.wall[b.rep[u]] ? 0.0 : _sch_G(op, b.rep[u], lqt)[3] for u = 1:nu],
         drop = get(ENV, "JEXPRESSO_ALGSCHUR_DROP", "1.0e-3"),
         ad_lvl = Vector{Int}(mesh.ad_lvl[1:D.nelem]), coords = Matrix{TFloat}(mesh.coords[:, 1:D.npoin]),
         B = Bh, HB = Array(HB), PB = Array(PB), PiB = Array(PiB))
    mkpath(dir)
    fn = joinpath(dir, "schur_rank$(rk).jls")
    Serialization.serialize(fn, d)
    MPI.Barrier(comm)
    rk == 0 && @printf(" # [schur dump] %d ranks written to %s (lambda %.4f)\n", D.nranks, dir, λ)
    flush(stdout)
    return nothing
end
const _PCX_GHU = Ref{BitVector}(falses(0))     # ghost-hanging unknowns (for :ghdec)

# one point in detail on every rank holding it: masses, elements, and the diagonal of H_v split
# into 1/(beta tpe), the buoyancy part and the Div M_z part (before the slave fold)
function _pcx_point(pc, params, op, λ::Real, xyz, masks)
    comm = params.mesh.parts.comm; rk = MPI.Comm_rank(comm)
    b = pc.base; nu = b.nu; mesh = params.mesh; X = mesh.coords; ngl = Int(mesh.ngl); conn = mesh.connijk
    names, ms, lvl, _ = masks
    lqt = _sch_lqt(op); g = PhysicalConst{Float64}().g
    β = [Float64(op.beta[b.rep[u]]) for u = 1:nu]; tpe = [_sch_tpe(op, b.rep[u], lqt) for u = 1:nu]
    WG = [op.wall[b.rep[u]] ? 0.0 : _sch_G(op, b.rep[u], lqt)[3] for u = 1:nu]
    den = 1.0 .+ λ^2 * g .* WG ./ tpe
    for ip = 1:Int(mesh.npoin)
        (abs(X[1, ip] - xyz[1]) < 1.0 && abs(X[2, ip] - xyz[2]) < 1.0 && abs(X[3, ip] - xyz[3]) < 1.0) || continue
        u = b.uid[ip]
        Mz(k) = (-λ * pc.GzOp[k, u] - (k == u ? λ * g / (β[u] * tpe[u]) : 0.0)) / den[k]   # column u of M_z
        t1 = 1.0 / (β[u] * tpe[u]); t2 = λ * WG[u] / tpe[u] * Mz(u)
        dr = pc.DivOp[u, :]; t3 = 0.0
        for (k, v) in zip(findnz(dr)...); t3 += λ * v * Mz(k); end
        els = String[]
        for e = 1:Int(mesh.nelem), kk = 1:ngl, jj = 1:ngl, ii = 1:ngl
            conn[e, ii, jj, kk] == ip || continue
            zs = [X[3, conn[e, 1, 1, 1]], X[3, conn[e, ngl, ngl, ngl]]]
            push!(els, @sprintf("e%d L%d (%d,%d,%d) z %.0f-%.0f", e, Int(mesh.ad_lvl[e]), ii, jj, kk, minimum(zs), maximum(zs)))
        end
        @printf(" # [pcx point] (%.0f %.0f %.1f) rank %d ip %d u %d: %s | local mass %.4e, global %.4e | Hv diag %.3e = %.3e + %.3e + %.3e (Div M_z, Div row nnz %d) | %s\n",
                xyz[1], xyz[2], xyz[3], rk, ip, u, join([names[c] for c in eachindex(names) if ms[c][ip]], ","),
                1.0 / b.minv_probe[ip], 1.0 / params.Minv[ip], pc.Hv[u, u], t1, t2, t3, nnz(dr), join(els, "; "))
    end
    flush(stdout); MPI.Barrier(comm)
    return nothing
end

function _pcx_masks(D::SchurGPUData, params, op, negpt)
    npoin = D.npoin; mesh = params.mesh; A = _schur_ncmats(params); ngl = Int(mesh.ngl)
    hang = falses(npoin); hang[A.Sh] .= true
    ghang = falses(npoin); D.gidx_c === nothing || (ghang[Array(D.gidx_c)] .= true)
    orph = falses(npoin); P = A.plan; (P !== nothing && P.lx) && (orph[P.oip_u] .= true)
    wall = Bool.(collect(op.wall))
    shared = falses(npoin)
    if op.dss_cache !== nothing
        for v in op.dss_cache.send_i, i in v; shared[i] = true; end
        for v in op.dss_cache.recv_idx_buffers, i in v; shared[i] = true; end
    end
    lvl = zeros(Int, npoin)
    for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = mesh.connijk[e, i, j, k]; lvl[ip] = max(lvl[ip], Int(mesh.ad_lvl[e]))
    end
    names = ["lvl3", "lvl2", "lvl<=1", "hang", "ghost-hang", "orphan", "wall", "shared", "negdiag"]
    ms = [lvl .== 3, lvl .== 2, lvl .<= 1, hang, ghang, orph, wall, shared, negpt]
    return names, ms, lvl, mesh.coords
end

# the two probed blocks, or one of them replaced by the other's adjoint in the probe's (local)
# mass: in conforming CG-SEM the strong d/dz is skew-adjoint in the GLL mass (Div = -M^-1 Gz' M),
# so Div Gz is semi-definite; the composed nc / local rows break that at a few points
#   :symdiv   Div := -M^-1 Gz' M, Gz's wall rows (w = 0 there) zeroed first
#   :symdiv_w the same with the wall rows kept;   :symgz  Gz := -M^-1 Div' M
function _pcx_ops(pc, kind::Symbol)
    b = pc.base; nu = b.nu
    kind in (:symdiv, :symdiv_off, :symdiv_w, :symgz) || return pc.GzOp, pc.DivOp
    mu = [1.0 / b.minv_probe[b.rep[u]] for u = 1:nu]
    if kind == :symgz
        return -(Diagonal(1.0 ./ mu) * sparse(transpose(pc.DivOp)) * Diagonal(mu)), pc.DivOp
    end
    G = pc.GzOp
    kind == :symdiv_w || (G = Diagonal([pc.op.wall[b.rep[u]] ? 0.0 : 1.0 for u = 1:nu]) * G)
    return pc.GzOp, dropzeros!(-(Diagonal(1.0 ./ mu) * sparse(transpose(G)) * Diagonal(mu)))
end

# a variant of the rank's H_v and its LU (kind: :raw returns H_v without a factor)
function _pcx_variant(pc, λ::Real, kind::Symbol)
    b = pc.base; nu = b.nu; op = pc.op; lqt = _sch_lqt(op)
    β = [Float64(op.beta[b.rep[u]]) for u = 1:nu]
    tpe = [_sch_tpe(op, b.rep[u], lqt) for u = 1:nu]
    WG = [op.wall[b.rep[u]] ? 0.0 : _sch_G(op, b.rep[u], lqt)[3] for u = 1:nu]
    if kind == :pointwise
        H = sparse(Diagonal(1.0 ./ (β .* tpe))); return H, lu(H)
    end
    GzOp, DivOp = _pcx_ops(pc, kind)
    drop = get(ENV, "JEXPRESSO_ALGSCHUR_DROP", "1.0e-3")
    kind == :drop0 && (ENV["JEXPRESSO_ALGSCHUR_DROP"] = "0")
    Hv = try
        _algschur_hv(GzOp, DivOp, β, tpe, WG, λ)
    finally
        ENV["JEXPRESSO_ALGSCHUR_DROP"] = drop
    end
    S = ALGSCHUR_SSEQ[]
    kind != :noslave && S !== nothing && size(S, 1) == nu && (Hv = _algschur_slave(Hv, S))
    kind == :raw && return Hv, nothing
    if kind in (:ghdec, :ghneg)
        gh = _PCX_GHU[]; neg = diag(Hv) .< 0
        dec = kind == :ghdec ? gh : (gh .| neg)
        H = copy(Hv); rv = rowvals(H); nz = nonzeros(H)
        @inbounds for c = 1:size(H, 2), k in nzrange(H, c)
            r = rv[k]
            if r == c
                dec[r] && (nz[k] = abs(nz[k]) > 0 ? abs(nz[k]) : 1.0 / (β[r] * tpe[r]))
            elseif dec[r] || dec[c]
                nz[k] = 0.0
            end
        end
        Hv = dropzeros!(H)
    end
    if kind == :diag
        d = abs.(diag(Hv)); z = d .== 0; d[z] .= (1.0 ./ (β .* tpe))[z]
        H = sparse(Diagonal(d)); return H, lu(H)
    end
    mode = kind in (:off, :abs, :decouple) ? String(kind) : kind == :symdiv_off ? "off" : "auto"
    mold = get(ENV, "JEXPRESSO_ALGSCHUR_NEGDIAG", "auto")
    ENV["JEXPRESSO_ALGSCHUR_NEGDIAG"] = mode
    try
        return _algschur_factor(Hv)
    finally
        ENV["JEXPRESSO_ALGSCHUR_NEGDIAG"] = mold
    end
end

function _pcx_ritz(D::SchurGPUData, λ::Real, lscat::Bool, masks, label; m::Int = 60)
    comm = D.comm; rk = MPI.Comm_rank(comm); n = D.npoin
    m = min(m, length(D.hs))
    Vb = CUDA.zeros(TFloat, n, m + 1); Hm = zeros(m + 1, m)
    v1 = view(Vb, :, 1); copyto!(v1, D.B)
    β = sqrt(max(_gpu_wdot(v1, v1, D), 0.0)); v1 .*= 1.0 / β
    mm = m
    for j = 1:m
        copyto!(D.Z, view(Vb, :, j)); _gpu_precond!(D.Z, D, lscat); _gpu_H!(D.W, D.Z, D, λ)
        Vj = view(Vb, :, 1:j); hsj = view(D.hs, 1:j)
        h1 = _gpu_wdots!(hsj, Vj, D.W, D); mul!(D.W, Vj, hsj, -1.0, 1.0)
        h2 = _gpu_wdots!(hsj, Vj, D.W, D); mul!(D.W, Vj, hsj, -1.0, 1.0)
        Hm[1:j, j] .= h1 .+ h2
        hn = sqrt(max(_gpu_wdot(D.W, D.W, D), 0.0)); Hm[j + 1, j] = hn
        if hn <= 1.0e-14
            mm = j; break
        end
        view(Vb, :, j + 1) .= D.W .* (1.0 / hn)
    end
    E = eigen(Hm[1:mm, 1:mm])
    θ = E.values
    ord = sortperm(abs.(θ))
    if rk == 0
        @printf(" # [pcx ritz %s] %d steps: %d with Re < 0, |theta| min %.3e max %.3e; smallest: %s\n",
                label, mm, count(x -> real(x) < 0, θ), abs(θ[ord[1]]), maximum(abs, θ),
                join([@sprintf("%.3g%+.3gi", real(θ[k]), imag(θ[k])) for k in ord[1:min(8, mm)]], " "))
    end
    names, ms, lvl, X = masks
    sel = unique(vcat(ord[1:min(3, mm)], [k for k in sortperm(real.(θ))[1:min(2, mm)] if real(θ[k]) < 0]))
    for k in sel
        y = E.vectors[:, k]
        vr = Array(view(Vb, :, 1:mm) * CuArray(real.(y))); vi = Array(view(Vb, :, 1:mm) * CuArray(imag.(y)))
        a2 = vr .^ 2 .+ vi .^ 2
        tot = MPI.Allreduce(sum(a2), +, comm)
        sh = [MPI.Allreduce(sum(a2[mk]; init = 0.0), +, comm) / tot for mk in ms]
        gm = MPI.Allreduce(maximum(a2), MPI.MAX, comm)
        rk == 0 && @printf(" # [pcx ritz %s]   theta %.3e%+.3ei: shares %s\n", label, real(θ[k]), imag(θ[k]),
                           join(["$(names[c]) $(round(sh[c]; digits = 3))" for c in eachindex(names)], ", "))
        i = argmax(a2)
        if a2[i] >= 0.9 * gm
            @printf(" # [pcx ritz %s]   rank %d peak %.2f at x %.0f y %.0f z %.1f lvl %d %s\n", label, rk, a2[i] / gm,
                    X[1, i], X[2, i], X[3, i], lvl[i], join([names[c] for c in eachindex(names) if ms[c][i]], ","))
        end
        flush(stdout); MPI.Barrier(comm)
    end
    return nothing
end

function _schur_pc_experiments(D::SchurGPUData, sch, params, op, λ::Real, lscat::Bool)
    comm = D.comm; rk = MPI.Comm_rank(comm)
    pc = sch.pc; ws = sch.ws
    H0, F0 = pc.Hv, pc.fac
    Xh = Array(D.X); Bh = Array(D.B)
    snap = (ws.nsolve, ws.niter, ws.nunconverged, ws.last_iters, ws.last_relres, ws.worst_relres)
    Hraw, _ = _pcx_variant(pc, λ, :raw)
    negu = diag(Hraw) .< 0
    negpt = BitVector([negu[pc.base.uid[ip]] for ip = 1:D.npoin])
    masks = _pcx_masks(D, params, op, negpt)
    ghu = falses(pc.base.nu); for ip in findall(masks[2][5]); ghu[pc.base.uid[ip]] = true; end
    _PCX_GHU[] = ghu
    for spec in split(get(ENV, "JEXPRESSO_PCX_POINTS", ""), ";"; keepempty = false)
        _pcx_point(pc, params, op, λ, parse.(Float64, split(spec, ",")), masks)
    end
    nneg = MPI.Allreduce(count(negu), +, comm); nu = MPI.Allreduce(pc.base.nu, +, comm)
    rk == 0 && @printf(" # [pcx] lambda %.3f: %d of %d H_v diagonals negative (slave-folded); maxiter %d, rtol %.1e; column owners %s\n",
                       λ, nneg, nu, ws.maxiter, ws.rtol, D.gco === nothing ? "off" : "on")
    names, ms, _, _ = masks
    cn = [MPI.Allreduce(count(negpt .& mk), +, comm) for mk in ms]; ca = [MPI.Allreduce(count(mk), +, comm) for mk in ms]
    rk == 0 && @printf(" # [pcx] negative-diagonal points by kind (of all points of that kind): %s\n",
                       join(["$(names[c]) $(cn[c])/$(ca[c])" for c in eachindex(names)], ", "))
    flush(stdout)
    _, DS = _pcx_ops(pc, :symdiv)
    dd = [MPI.Allreduce(x, +, comm) for x in (norm(pc.DivOp - DS)^2, norm(pc.DivOp)^2)]
    rk == 0 && @printf(" # [pcx] |Div - (-M^-1 Gz' M)| / |Div| = %.3e (all ranks)\n", sqrt(dd[1] / dd[2]))
    pcxl = split(get(ENV, "JEXPRESSO_PCX_LIST", "auto,nopc,symdiv,symdiv_w,symdiv_off,symgz"), ",")
    if "ritz" in pcxl
        _pcx_ritz(D, λ, lscat, masks, "current")
    end
    lritz = "ritzall" in pcxl
    vlist = D.gco === nothing ? Tuple(Symbol(v) for v in pcxl if !(v in ("ritz", "ritzall"))) :
                                (:auto, :nopc, :noscat)          # the column-owner LU ignores pc.fac
    for v in vlist
        t0 = time(); ok = true
        if v in (:auto, :nopc, :noscat)
            pc.Hv, pc.fac = H0, F0
            v == :nopc && (SCHUR_GPU_NOPC[] = true)
        else
            res = try
                _pcx_variant(pc, λ, v)
            catch e
                @printf(" # [pcx] rank %d: variant %s failed: %s\n", rk, v, sprint(showerror, e)); nothing
            end
            ok = MPI.Allreduce(res === nothing ? 0 : 1, MPI.MIN, comm) == 1
            ok && ((pc.Hv, pc.fac) = res)
        end
        if ok
            _schur_gpu_coeffs!(D, op, pc, λ)
            fill!(D.X, 0.0); copyto!(D.B, Bh)
            it, rel, conv = _gpu_gmres!(D, ws, λ, v == :noscat ? false : lscat)
            mp = v == :nopc ? NaN : MPI.Allreduce(_algschur_minpivot(pc.fac), MPI.MIN, comm)
            rk == 0 && @printf(" # [pcx] %-10s %4d its, rel %.3e%s, min pivot %.2e, %.1f s\n",
                               v, it, rel, conv ? "" : " NOT converged", mp, time() - t0)
            flush(stdout)
            if lritz
                copyto!(D.B, Bh); _pcx_ritz(D, λ, v == :noscat ? false : lscat, masks, string(v))
            end
        else
            rk == 0 && @printf(" # [pcx] %-10s factorisation failed on some rank\n", v)
        end
        SCHUR_GPU_NOPC[] = false
        flush(stdout)
    end
    pc.Hv, pc.fac = H0, F0
    _schur_gpu_coeffs!(D, op, pc, λ)
    copyto!(D.B, Bh); copyto!(D.X, Xh)
    ws.nsolve, ws.niter, ws.nunconverged, ws.last_iters, ws.last_relres, ws.worst_relres = snap
    return nothing
end

const SCHUR_STALL_N = Ref(0)
function _schur_stall_diag(D::SchurGPUData, params, op, λ::Real, rel)
    SCHUR_STALL_N[] += 1; SCHUR_STALL_N[] > 3 && return nothing
    comm = D.comm; rk = MPI.Comm_rank(comm); npoin = D.npoin
    _gpu_H!(D.W, D.X, D, λ)
    b = Array(D.B); r = b .- Array(D.W); x = Array(D.X)
    mesh = params.mesh; A = _schur_ncmats(params); X = mesh.coords; ngl = Int(mesh.ngl)
    hang = falses(npoin); hang[A.Sh] .= true
    ghang = falses(npoin); D.gidx_c === nothing || (ghang[Array(D.gidx_c)] .= true)
    wall = Bool.(collect(op.wall))
    shared = falses(npoin)
    if op.dss_cache !== nothing
        for v in op.dss_cache.send_i, i in v; shared[i] = true; end
        for v in op.dss_cache.recv_idx_buffers, i in v; shared[i] = true; end
    end
    lvl = zeros(Int, npoin)
    for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = mesh.connijk[e, i, j, k]; lvl[ip] = max(lvl[ip], Int(mesh.ad_lvl[e]))
    end
    S2(v, m) = MPI.Allreduce(sum(abs2, v[m]; init = 0.0), +, comm)
    al = trues(npoin)
    cats = [("all", al), ("local hanging", hang), ("ghost hanging", ghang), ("wall", wall),
            ("rank-shared", shared), ("lvl3", lvl .== 3), ("other", .!(hang .| ghang .| wall .| shared))]
    rr = [S2(r, m) for (_, m) in cats]; bb = [S2(b, m) for (_, m) in cats]
    if rk == 0
        @printf(" # [stall] solve %d, GMRES rel %.3e; |b - H x|/|b| here %.3e\n", SCHUR_STALL_N[], rel, sqrt(rr[1] / bb[1]))
        for (k, (nm, _)) in enumerate(cats)
            @printf(" # [stall]   %-14s residual share %6.3f   rhs share %6.3f\n", nm, rr[k] / rr[1], bb[k] / bb[1])
        end
    end
    gm = MPI.Allreduce(maximum(abs, r), MPI.MAX, comm)
    i = argmax(abs.(r))
    if abs(r[i]) >= 0.3 * gm
        @printf(" # [stall] rank %d: |r| %.3e (max %.3e) at x %.0f y %.0f z %.1f lvl %d hang %d ghost-hang %d wall %d shared %d | b %.3e x %.3e\n",
                rk, abs(r[i]), gm, X[1, i], X[2, i], X[3, i], lvl[i], hang[i], ghang[i], wall[i], shared[i], b[i], x[i])
    end
    flush(stdout)
    SCHUR_STALL_N[] == 1 && _schur_point_probe(D, params, op, λ, x, hang, ghang, wall, shared, lvl)
    return nothing
end

# The points where the stalled iterate is largest (one per rank): which other points sit at
# the same coordinates (other ranks too), and how strongly H couples a unit pulse there.
function _schur_point_probe(D::SchurGPUData, params, op, λ::Real, x, hang, ghang, wall, shared, lvl)
    comm = D.comm; rk = MPI.Comm_rank(comm); nr = MPI.Comm_size(comm); npoin = D.npoin
    mesh = params.mesh; X = mesh.coords; gid = mesh.ip2gip; A = _schur_ncmats(params)
    i = argmax(abs.(x))
    cand = MPI.Allgather(Float64[gid[i], X[1, i], X[2, i], X[3, i], x[i]], comm)
    nc = length(cand) ÷ 5
    key(p) = (round(Int, X[1, p] * 10), round(Int, X[2, p] * 10), round(Int, X[3, p] * 10))
    loc = Dict{Tuple{Int, Int, Int}, Vector{Int}}()
    for p = 1:npoin; push!(get!(loc, key(p), Int[]), p); end
    inscol = falses(npoin); for c in A.Scol; inscol[c] = true; end
    insg = falses(npoin); for c = 1:size(A.Sg, 2); A.Sg.colptr[c + 1] > A.Sg.colptr[c] && (insg[c] = true); end
    ibt = Array(D.ibt)
    δ = CUDA.zeros(TFloat, npoin); HP = CUDA.zeros(TFloat, npoin)
    seen = Set{Int}()
    for k = 1:nc
        g = round(Int, cand[5k - 4]); g in seen && continue; push!(seen, g)
        kk = (round(Int, cand[5k - 3] * 10), round(Int, cand[5k - 2] * 10), round(Int, cand[5k - 1] * 10))
        here = get(loc, kk, Int[])
        same = [p for p in here if gid[p] == g]; diff = [p for p in here if gid[p] != g]
        cnt = Float64[length(same), length(diff), count(p -> hang[p] || ghang[p], diff), count(p -> inscol[p] || insg[p], diff),
                      count(p -> hang[p] || ghang[p], same), count(p -> inscol[p] || insg[p], same)]
        cnt = MPI.Allreduce(cnt, +, comm)
        dgids = MPI.Allgather(Float64(isempty(diff) ? -1 : gid[diff[1]]), comm)
        # unit pulse on every copy of g
        hδ = zeros(npoin); for p in same; hδ[p] = 1.0; end
        copyto!(δ, hδ); _gpu_H!(HP, δ, D, λ)
        h = Array(HP)
        self = isempty(same) ? 0.0 : maximum(abs, h[same]); diag0 = isempty(same) ? 0.0 : maximum(ibt[same])
        hmax = maximum(abs, h; init = 0.0)
        self = MPI.Allreduce(self, MPI.MAX, comm); diag0 = MPI.Allreduce(diag0, MPI.MAX, comm); hmax = MPI.Allreduce(hmax, MPI.MAX, comm)
        if rk == 0
            og = unique(filter(>=(0), dgids))
            @printf(" # [probe] gid %d (x %.0f y %.0f z %.1f, x-value %.2e): %d copies, %d other-gid points here %s (hanging %d, referenced by a hanging row %d); copies hanging %d, referenced %d | H(pulse): self %.3e (1/(beta tpe) %.3e), max %.3e\n",
                    g, cand[5k - 3], cand[5k - 2], cand[5k - 1], cand[5k], round(Int, cnt[1]), round(Int, cnt[2]), string(Int.(og)),
                    round(Int, cnt[3]), round(Int, cnt[4]), round(Int, cnt[5]), round(Int, cnt[6]), self, diag0, hmax)
        end
    end
    flush(stdout)
    return nothing
end

# the near-singular pivots of this rank's vertical Schur LU (per-rank preconditioner):
# smallest |U_ii| / max |U_ii|, mapped back to the point, its level and its row of H_v
function _algschur_pivot_report(pc, params, op, Z, Pt)
    comm = params.mesh.parts.comm; rank = MPI.Comm_rank(comm)
    pc.co === nothing || return nothing
    F = pc.fac; F === nothing && return nothing
    b = pc.base; mesh = params.mesh; X = mesh.coords; ngl = Int(mesh.ngl)
    lvl = zeros(Int, Int(mesh.npoin))
    for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = mesh.connijk[e, i, j, k]; lvl[ip] = max(lvl[ip], Int(mesh.ad_lvl[e]))
    end
    du = abs.(diag(F.U)); dmax = maximum(du; init = 0.0)
    ratio = isempty(du) ? 1.0 : minimum(du) / dmax
    zr = maximum(abs, Z) / max(maximum(abs, Pt), 1e-300)
    gmin = MPI.Allreduce(ratio, MPI.MIN, comm); gz = MPI.Allreduce(zr, MPI.MAX, comm)
    rank == 0 && @printf(" # [pivot] min |U_ii|/max over ranks %.3e; max |M^-1 x|/|x| %.3e\n", gmin, gz)
    if ratio < 1e-8 || zr > 1e4
        H = pc.Hv
        for i in sortperm(du)[1:min(4, length(du))]
            u = F.q[i]; ip = b.rep[u]; r = F.p[i]
            rv = H[:, u]; rrow = H[r, :]
            ncp = count(==(b.uid[ip]), b.uid)
            @printf(" # [pivot] rank %d: |U_ii|/max %.2e at unknown %d (row %d): x %.0f y %.0f z %.1f lvl %d hang %d wall %d copies %d | H_v[u,u] %.3e, col nnz %d sum|.| %.3e, row nnz %d sum|.| %.3e, beta %.3e\n",
                    rank, du[i] / dmax, u, r, X[1, ip], X[2, ip], X[3, ip], lvl[ip], b.hang_u[u], op.wall[ip], ncp,
                    H[u, u], nnz(rv), sum(abs, rv), nnz(rrow), sum(abs, rrow), op.beta[ip])
        end
        ddir = get(ENV, "JEXPRESSO_ALGSCHUR_DUMP", "")
        if !isempty(ddir) && ratio < 1e-6
            lqt = _sch_lqt(op); nu = b.nu
            β = [Float64(op.beta[b.rep[u]]) for u = 1:nu]; tpe = [_sch_tpe(op, b.rep[u], lqt) for u = 1:nu]
            WG = [op.wall[b.rep[u]] ? 0.0 : _sch_G(op, b.rep[u], lqt)[3] for u = 1:nu]
            xyz = [X[c, b.rep[u]] for c = 1:3, u = 1:nu]; lv = [lvl[b.rep[u]] for u = 1:nu]
            mkpath(ddir)
            fn = joinpath(ddir, "algschur_rank$(rank)_t$(round(Int, pc.gdt))_$(Int(mesh.nelem)).jls")
            Serialization.serialize(fn, (GzOp = pc.GzOp, DivOp = pc.DivOp, β = β, tpe = tpe, WG = WG, λ = pc.gdt,
                                         hang = collect(b.hang_u), xyz = xyz, lvl = lv, wall = [Bool(op.wall[b.rep[u]]) for u = 1:nu],
                                         drop = get(ENV, "JEXPRESSO_ALGSCHUR_DROP", "1.0e-3")))
            @printf(" # [pivot] rank %d: matrices saved to %s\n", rank, fn)
        end
        iz = argmax(abs.(Z)); u = b.uid[iz]
        @printf(" # [pivot] rank %d: max |M^-1 x| at x %.0f y %.0f z %.1f lvl %d hang %d wall %d (|Z| %.3e vs max |x| %.3e)\n",
                rank, X[1, iz], X[2, iz], X[3, iz], lvl[iz], b.hang_u[u], op.wall[iz], abs(Z[iz]), maximum(abs, Pt))
    end
    flush(stdout)
    return nothing
end

# device H and preconditioner against the host ones on one field
function _schur_gpu_check(D::SchurGPUData, sch, params, op, λ, lscat)
    npoin = D.npoin
    Pt = [sin(1.0e-3 * Float64(params.mesh.ip2gip[ip]) * 1.37) * 1.0e3 for ip = 1:npoin]
    H1 = zeros(npoin)
    schur_H!(H1, Pt, params, op, λ, sch.st)
    H2 = Array(_gpu_H!(CUDA.zeros(TFloat, npoin), CuArray(Pt), D, λ))
    Z1 = reshape(copy(Pt), npoin, 1)
    imex_precond_apply!(sch.pc, Z1, params, λ)
    Z2 = CuArray(Pt); _gpu_precond!(Z2, D, lscat)
    gmax(x) = MPI.Allreduce(x, MPI.MAX, D.comm)
    rH = gmax(maximum(abs, H1 .- H2)) / gmax(maximum(abs, H1))
    rP = gmax(maximum(abs, vec(Z1) .- Array(Z2))) / gmax(maximum(abs, Z1))
    _algschur_pivot_report(sch.pc, params, op, vec(Z1), Pt)
    # the projection alone, and where H differs most
    Wc = reshape(copy(Pt), npoin, 1); _ncm_project!(Wc, 1, _schur_ncmats(params), params, op)
    Wg = CuArray(Pt); _gpu_project!(Wg, D)
    rW = gmax(maximum(abs, vec(Wc) .- Array(Wg))) / gmax(maximum(abs, Wc))
    if D.ncx !== nothing
        # one round against the four, on input that differs between the copies of a point
        rk = MPI.Comm_rank(D.comm)
        xa = CuArray(Pt .* (1.0 .+ 1.0e-3 .* (rk + 1) .* cos.(0.7 .* (1:npoin))))
        X = D.ncx
        pa = copy(xa); _gpu_project!(pa, D)
        qa = (copy(xa), 2.0 .* xa, xa .+ 1.0); _gpu_project_n!(qa, D)
        re = (CUDA.rand(Float64, D.ngl, D.ngl, D.ngl, D.nelem), CUDA.rand(Float64, D.ngl, D.ngl, D.ngl, D.nelem),
              CUDA.rand(Float64, D.ngl, D.ngl, D.ngl, D.nelem))
        ra = (CUDA.zeros(TFloat, npoin), CUDA.zeros(TFloat, npoin), CUDA.zeros(TFloat, npoin)); _gpu_assemble_n!(ra, re, D)
        r1 = CUDA.zeros(TFloat, npoin); _gpu_assemble!(r1, re[2], D)
        D.ncx = nothing
        pb = copy(xa); _gpu_project!(pb, D)
        qb = (copy(xa), 2.0 .* xa, xa .+ 1.0); _gpu_project_n!(qb, D)
        rb = (CUDA.zeros(TFloat, npoin), CUDA.zeros(TFloat, npoin), CUDA.zeros(TFloat, npoin)); _gpu_assemble_n!(rb, re, D)
        r2 = CUDA.zeros(TFloat, npoin); _gpu_assemble!(r2, re[2], D)
        D.ncx = X
        rel(a, b) = gmax(maximum(abs, Array(a) .- Array(b))) / gmax(maximum(abs, Array(b)))
        e1 = rel(pa, pb); e3 = maximum(rel(qa[k], qb[k]) for k = 1:3)
        e4 = maximum(rel(ra[k], rb[k]) for k = 1:3); e5 = rel(r1, r2)
        rk == 0 && @printf(" # [schur gpu check] one round vs four (inconsistent input): project %.3e, project x3 %.3e, assemble x3 %.3e, assemble %.3e\n",
                           e1, e3, e4, e5)
    end
    im = argmax(abs.(H1 .- H2)); c = params.mesh.coords
    ngid = count(==(params.mesh.ip2gip[im]), params.mesh.ip2gip)
    MPI.Comm_rank(D.comm) == 0 && @printf(" # [schur gpu check] projection: max rel diff %.3e; H worst at ip %d (x %.0f y %.0f z %.0f, wall %d, copies %d): host %.4e gpu %.4e\n",
            rW, im, c[1, im], c[2, im], c[3, im], op.wall[im], ngid, H1[im], H2[im])
    CUDA.synchronize()
    t0 = time_ns(); for _ = 1:10; _gpu_H!(D.W, D.B, D, λ); end; CUDA.synchronize(); tH = (time_ns() - t0) * 1e-10
    t0 = time_ns(); for _ = 1:10; copyto!(D.Z, D.B); _gpu_precond!(D.Z, D, lscat); end; CUDA.synchronize(); tP = (time_ns() - t0) * 1e-10
    t0 = time_ns(); schur_H!(H1, Pt, params, op, λ, sch.st); tHc = (time_ns() - t0) * 1e-9
    MPI.Comm_rank(D.comm) == 0 && @printf(" # [schur gpu check] H: max rel diff %.3e (gpu %.2f ms, host %.1f ms); precond: max rel diff %.3e (gpu %.2f ms)\n",
            rH, 1e3 * tH, 1e3 * tHc, rP, 1e3 * tP)
    flush(stdout)
    return nothing
end

#=============================================================================
 f_imp and the Schur set-up / recovery on the device (JEXPRESSO_SCHUR_GPU_FIMP=1)

 f_imp = A (u - qe), the full linear acoustic-gravity operator of operator.jl
 (_hevi_A_elements_full! with theta_advective, no implicit vertical advection or
 diffusion), as: conformity projection of the 7 deviation fields (Pi_in), one
 element kernel for the 7 rows, the nc gather + DSS + M^-1 + scatter (Pi_out), and
 the Dirichlet wall rows. The buoyancy and the advective Theta/Q/R terms stay
 omega*J-weighted element contributions as on the host, so the assembly at nc faces
 is the host's to round-off. The set-up and the recovery of the Schur stage solve use
 the device gradient / divergence of the Schur operator (_gpu_H!'s two halves).

 NOT RESIDENT: the state, the rows, the element arrays and the coefficients are
 allocated per call and freed at its end; only omega*J (one element array) is kept
 with the mesh's device data. JEXPRESSO_SCHUR_GPU_FIMPCHECK=1 compares the first
 call of each against the host.
=============================================================================#
const SCHUR_GPU_FIMP = Ref(get(ENV, "JEXPRESSO_SCHUR_GPU_FIMP", "0") == "1")
const FIMP_CHECK = Ref(get(ENV, "JEXPRESSO_SCHUR_GPU_FIMPCHECK", "0") == "1")
const FIMP_CHECKED = Ref(false); const SETUP_CHECKED = Ref(false); const RECOVER_CHECKED = Ref(false)
const _FIMP_WJ = Ref{Any}(nothing)            # (D, omega*J on the device)

# Device copies of the operator's coefficient arrays.  These change only when the
# operator is refreshed from the state (:RSF, every :imex_update_freq steps, or a
# rebuild after AMR) -- NOT per f_imp call -- so re-uploading the 17 arrays four
# times per step is pure PCIe traffic (measured 20.8 ms of a 92.6 ms f_imp call on
# the 12-rank GIGALES case).  hevi_fill_coeffs!, ark_refresh_fluxes! and
# ark_relinearize! bump FIMP_COEF_GEN; the cache re-uploads only then.
const _FIMP_COEF = Ref{Any}(nothing)
const FIMP_COEF_GEN = Ref(0)

function _fimp_coefs(op, npoin::Int)
    c = _FIMP_COEF[]
    if c !== nothing && c.gen == FIMP_COEF_GEN[] && c.n == npoin && c.op === op
        return c
    end
    up(x) = CuArray(Vector{TFloat}(x))
    LQ = op.slot[6] > 0; LP = op.slot[7] > 0
    old = c
    c = (gen = FIMP_COEF_GEN[], n = npoin, op = op,
         cb = up(op.beta), cgr = up(op.gammarho), ctb = up(op.thetabar),
         cdt = (up(op.dtbdx), up(op.dtbdy), up(op.dtbdz)),
         cgq = LQ ? up(op.gq) : nothing, cqb = LQ ? up(op.qtbar) : nothing,
         cdq = LQ ? (up(op.dqbdx), up(op.dqbdy), up(op.dqbdz)) : nothing,
         cgp = LP ? up(op.gp) : nothing, cpb = LP ? up(op.qpbar) : nothing,
         cdp = LP ? (up(op.dpbdx), up(op.dpbdy), up(op.dpbdz)) : nothing)
    _FIMP_COEF[] = c
    old === nothing ||
        _free!(old.cb, old.cgr, old.ctb, old.cdt..., old.cgq, old.cqb, old.cdq...,
               old.cgp, old.cpb, old.cdp...)
    return c
end


# the device path covers the operator the production IMEX3D uses (fimp_gpu_ok, schur_stage.jl)
_fimp_gpu_ok(op, params) = SCHUR_GPU_FIMP[] && op.full && op.theta_advective &&
    op.vd === nothing && !HEVI_VADV_ON[] && !HEVI_LOCAL_ASSEMBLY[] && !HEVI_PROBE_NO_NC[] &&
    hasproperty(params, :imex) && params.imex !== nothing &&
    (op.slot[6] == 0 || length(op.dqbdx) == Int(params.mesh.npoin)) &&
    (op.slot[7] == 0 || length(op.dpbdx) == Int(params.mesh.npoin))

function _fimp_wJ(D::SchurGPUData, params)
    c = _FIMP_WJ[]
    (c !== nothing && c[1] === D) && return c[2]
    mesh = params.mesh; ω = params.ω; Je = params.metrics.Je; N = D.ngl
    w = zeros(TFloat, N, N, N, D.nelem)
    @inbounds for e = 1:D.nelem, k = 1:N, j = 1:N, i = 1:N
        w[i, j, k, e] = ω[i] * ω[j] * ω[k] * Je[e, i, j, k]
    end
    wd = CuArray(w)
    _FIMP_WJ[] = (D, wd)
    return wd
end

# rows rho, rho_u, rho_v, rho_w, Theta, Q, R of one element (omega*J-weighted, before Pi_out)
function _kfimp!(r1, r2, r3, r4, r5, r6, r7, Vr, Vu, Vv, Vw, Vt, Vq, Vp,
                 beta, grho, gq, gp, tb, qb, pb, dtx, dty, dtz, dqx, dqy, dqz, dpx, dpy, dpz,
                 wall, wallx, wally, wJ, cT, Gm, DT, g, ::Val{N}, ::Val{LQ}, ::Val{LP}) where {N, LQ, LP}
    i = Int(threadIdx().x); j = Int(threadIdx().y); k = Int(threadIdx().z); e = Int(blockIdx().x)
    Mx = CuStaticSharedArray(TSolve, (N, N, N))
    My = CuStaticSharedArray(TSolve, (N, N, N))
    Mz = CuStaticSharedArray(TSolve, (N, N, N))
    Pp = CuStaticSharedArray(TSolve, (N, N, N))
    D  = CuStaticSharedArray(TSolve, (N, N))
    @inbounds begin
        ip = cT[i, j, k, e]
        dp = beta[ip] * Vt[ip] + grho[ip] * Vr[ip]
        LQ && (dp += gq[ip] * Vq[ip])
        LP && (dp += gp[ip] * Vp[ip])
        Mx[i, j, k] = wallx[ip] ? zero(TSolve) : TSolve(Vu[ip])
        My[i, j, k] = wally[ip] ? zero(TSolve) : TSolve(Vv[ip])
        Mz[i, j, k] = wall[ip]  ? zero(TSolve) : TSolve(Vw[ip])
        Pp[i, j, k] = TSolve(dp)
        k == 1 && (D[i, j] = TSolve(DT[i, j]))
    end
    sync_threads()
    @inbounds begin
        axξ = zero(TSolve); axη = zero(TSolve); axζ = zero(TSolve); ayξ = zero(TSolve); ayη = zero(TSolve); ayζ = zero(TSolve)
        azξ = zero(TSolve); azη = zero(TSolve); azζ = zero(TSolve); pξ = zero(TSolve); pη = zero(TSolve); pζ = zero(TSolve)
        for m = 1:N
            dξ = D[i, m]; dη = D[j, m]; dζ = D[k, m]
            axξ += dξ * Mx[m, j, k]; axη += dη * Mx[i, m, k]; axζ += dζ * Mx[i, j, m]
            ayξ += dξ * My[m, j, k]; ayη += dη * My[i, m, k]; ayζ += dζ * My[i, j, m]
            azξ += dξ * Mz[m, j, k]; azη += dη * Mz[i, m, k]; azζ += dζ * Mz[i, j, m]
            pξ  += dξ * Pp[m, j, k]; pη  += dη * Pp[i, m, k]; pζ  += dζ * Pp[i, j, m]
        end
        G1 = Gm[i, j, k, 1, e]; G2 = Gm[i, j, k, 2, e]; G3 = Gm[i, j, k, 3, e]
        G4 = Gm[i, j, k, 4, e]; G5 = Gm[i, j, k, 5, e]; G6 = Gm[i, j, k, 6, e]
        G7 = Gm[i, j, k, 7, e]; G8 = Gm[i, j, k, 8, e]; G9 = Gm[i, j, k, 9, e]
        divm = (axξ * G1 + axη * G2 + axζ * G3) + (ayξ * G4 + ayη * G5 + ayζ * G6) +
               (azξ * G7 + azη * G8 + azζ * G9)
        w = wJ[i, j, k, e]
        mx = Mx[i, j, k]; my = My[i, j, k]; mz = Mz[i, j, k]
        r1[i, j, k, e] = -divm
        r2[i, j, k, e] = -(pξ * G1 + pη * G2 + pζ * G3)
        r3[i, j, k, e] = -(pξ * G4 + pη * G5 + pζ * G6)
        r4[i, j, k, e] = -((pξ * G7 + pη * G8 + pζ * G9) + w * g * Vr[ip])
        r5[i, j, k, e] = -(tb[ip] * divm + w * (mx * dtx[ip] + my * dty[ip] + mz * dtz[ip]))
        LQ && (r6[i, j, k, e] = -(qb[ip] * divm + w * (mx * dqx[ip] + my * dqy[ip] + mz * dqz[ip])))
        LP && (r7[i, j, k, e] = -(pb[ip] * divm + w * (mx * dpx[ip] + my * dpy[ip] + mz * dpz[ip])))
    end
    return nothing
end

# The per-mesh scratch buffers of the device rhs (rhs_device.jl) are reused by the
# next call, so they must survive the call sites that free what they consumed
# (_rhs_add_E!, _gpu_rhs_assemble! and _rhs_gpu_begin! all free the element arrays
# they were handed).  They are released only when the mesh changes.
# An IdSet, not an identity-tuple scan: the membership test is one hashed pointer
# comparison, so it is free (an Any-typed closure over a tuple costs ~1 KB per
# freed array, which showed up as +30 KB per rhs! call in the other sections).
const _RHS_KEEP = Base.IdSet{Any}()
@inline _rhs_keep(x) = (isempty(_RHS_KEEP) ? false : in(x, _RHS_KEEP))
_free!(xs...) = (for x in xs; x isa CuArray && !_rhs_keep(x) && CUDA.unsafe_free!(x); end; nothing)

# JEXPRESSO_SCHUR_GPU_FIMPTIME=1: per-phase seconds of _gpu_fimp! (synchronised), printed by rank 0
const FIMP_TIME = Ref(get(ENV, "JEXPRESSO_SCHUR_GPU_FIMPTIME", "0") == "1")
const _FT = zeros(7); const _FTN = Ref(0)
const _FT_NAMES = ("state up", "project", "coef up", "kernel", "assemble", "walls+down", "free")
function _ft!(k, t0)
    FIMP_TIME[] || return t0
    CUDA.synchronize(); t = time(); _FT[k] += t - t0
    return t
end
function _ft_report(D)
    (FIMP_TIME[] && (_FTN[] += 1) % 40 == 0 && MPI.Comm_rank(D.comm) == 0) || return
    n = _FTN[]
    @printf(" # [gpu fimp time] %d calls, ms each:", n)
    for k = 1:7; @printf("  %s %.2f", _FT_NAMES[k], 1e3 * _FT[k] / n); end
    @printf("  total %.2f\n", 1e3 * sum(_FT) / n)
end

# S3: device-resident state. `dev=true` takes u as a CuArray (flat 7*npoin) and
# writes du as a CuArray, so no H2D/D2H crosses the bus on the f_imp path.
@inline function _kv_sub!(V, u, qe, uoff, qoff, n)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    # mixed precision: V is TFloat, u/qe are the state (TFloat).  The store must be an explicit
    # convert or the device compiler emits a dynamic setindex! and the kernel fails to compile.
    i <= n && (@inbounds V[i] = TFloat(u[uoff + i - 1] - qe[qoff + i - 1]))
    return nothing
end
const _FIMP_QED = Ref{Any}(nothing)
function _fimp_qe_dev(params)
    qe = params.qp.qe; m = size(qe, 1)
    c = _FIMP_QED[]
    (c !== nothing && c.host === qe && c.m == m) && return c
    # column-major vec: [qe[:,1]; qe[:,2]; ...] -- one field after another, stride m
    c = (q = CuArray(vec(qe)), m = m, host = qe)
    _FIMP_QED[] = c
    return c
end

function _gpu_fimp!(du, u, params, op; dev::Bool = false)
    D = _schur_gpu_data(params, op, params.imex.schur)::SchurGPUData   # concrete: npoin etc. drive host loops
    npoin = D.npoin; N = D.ngl; nelem = D.nelem
    qe = params.qp.qe
    sρ, su, sv, sw, sθ, sq, sp = op.slot
    LQ = sq > 0; LP = sp > 0
    nimp = op.nimp; vars = op.vars
    V = op.V
    t = time()
    if dev
        qc = _fimp_qe_dev(params); qed = qc.q; mq = qc.m
        Vd = _imex_scratch(D).Vfimp[1:nimp]    # resident scratch, never freed
        for (q, ieq) in enumerate(vars)
            off = (ieq - 1) * npoin
            @cuda threads = 256 blocks = cld(npoin, 256) _kv_sub!(
                Vd[q], u, qed, off + 1, (ieq - 1) * mq + 1, npoin)
        end
    else
        @inbounds for (q, ieq) in enumerate(vars)
            off = (ieq - 1) * npoin
            for ip = 1:npoin
                V[ip, q] = u[off + ip] - qe[ip, ieq]
            end
        end
        Vd = _imex_scratch(D).Vfimp[1:nimp]
        for q = 1:nimp; copyto!(Vd[q], V[:, q]); end   # a SubArray source falls back to scalar indexing
    end
    t = _ft!(1, t)
    for grp in Iterators.partition(1:nimp, 3)
        _gpu_project_n!(Tuple(Vd[grp]), D)                 # conformity4ncf_q! of the copy
    end
    t = _ft!(2, t)
    cc = _fimp_coefs(op, npoin)
    cb = cc.cb; cgr = cc.cgr; ctb = cc.ctb; cdt = cc.cdt
    cgq = LQ ? cc.cgq : cb; cqb = LQ ? cc.cqb : cb
    cdq = LQ ? cc.cdq : cdt
    cgp = LP ? cc.cgp : cb; cpb = LP ? cc.cpb : cb
    cdp = LP ? cc.cdp : cdt
    E = _imex_scratch(D).Efimp[1:nimp]         # resident scratch, never freed
    wJ = _fimp_wJ(D, params)
    t = _ft!(3, t)
    dummyV = Vd[sρ]
    @cuda threads = (N, N, N) blocks = nelem _kfimp!(E[sρ], E[su], E[sv], E[sw], E[sθ],
        LQ ? E[sq] : E[sθ], LP ? E[sp] : E[sθ],
        Vd[sρ], Vd[su], Vd[sv], Vd[sw], Vd[sθ], LQ ? Vd[sq] : dummyV, LP ? Vd[sp] : dummyV,
        cb, cgr, cgq, cgp, ctb, cqb, cpb, cdt[1], cdt[2], cdt[3], cdq[1], cdq[2], cdq[3], cdp[1], cdp[2], cdp[3],
        D.wall, D.wallx, D.wally, wJ, D.cT, D.Gm, D.DT, TSolve(PhysicalConst{Float64}().g), Val(N), Val(LQ), Val(LP))
    t = _ft!(4, t)
    for grp in Iterators.partition(1:nimp, 3)                # rows into the (now free) state arrays
        _gpu_assemble_n!(Tuple(Vd[grp]), Tuple(E[grp]), D)
    end
    t = _ft!(5, t)
    if HEVI_DIRICHLET_WALLS[]
        Vd[sw] .= ifelse.(D.wall, 0.0, Vd[sw]); Vd[su] .= ifelse.(D.wallx, 0.0, Vd[su]); Vd[sv] .= ifelse.(D.wally, 0.0, Vd[sv])
    end
    fill!(du, 0.0)
    if dev
        @inbounds for (q, ieq) in enumerate(vars)
            copyto!(du, (ieq - 1) * npoin + 1, Vd[q], 1, npoin)
        end
    else
        @inbounds for (q, ieq) in enumerate(vars)
            copyto!(du, (ieq - 1) * npoin + 1, Array(Vd[q]), 1, npoin)
        end
    end
    t = _ft!(6, t)
    _ft!(7, t); _ft_report(D)
    return du
end

# m = A^-1 r on the device (D.rx, D.ry, D.rz -> D.mx, D.my, D.mz), as in _gpu_H!
function _gpu_ainv!(D::SchurGPUData, λ::Real)
    λ2g = λ^2 * PhysicalConst{Float64}().g
    D.mx .= D.rx; D.my .= D.ry
    D.mz .= D.rz .+ (-λ2g .* (D.vx .* D.rx .+ D.vy .* D.ry .+ D.vz .* D.rz)) ./ D.den
    return D
end

# schur_setup_rhs! with m_b = A^-1 c and Div[W m_b] on the device (the zero-pressure gradient
# the host computes for it is skipped: it is identically zero)
function _gpu_schur_setup_rhs!(rhs, st::SchurState, B::AbstractMatrix, params, op, lam::Real)
    λ = Float64(lam); g = PhysicalConst{Float64}().g
    sch = params.imex.schur
    D = _schur_gpu_data(params, op, sch)::SchurGPUData; _schur_gpu_coeffs!(D, op, sch.pc, λ)
    sρ, su, sv, sw, sθ, sq, sp = op.slot
    tb = op.thetabar; lqt = _sch_lqt(op); N = D.ngl
    @inbounds for ip in eachindex(rhs)
        st.qk[ip] = B[ip, sθ] - tb[ip] * B[ip, sρ]
        st.sk[ip] = (lqt & 1) != 0 ? B[ip, sq] - op.qtbar[ip] * B[ip, sρ] : 0.0
        st.pk[ip] = (lqt & 2) != 0 ? B[ip, sp] - op.qpbar[ip] * B[ip, sρ] : 0.0
        st.qb[ip] = st.qk[ip] + ((lqt & 1) != 0 ? op.gq[ip] / op.beta[ip] * st.sk[ip] : 0.0) +
                                ((lqt & 2) != 0 ? op.gp[ip] / op.beta[ip] * st.pk[ip] : 0.0)
        st.cx[ip] = B[ip, su]
        st.cy[ip] = B[ip, sv]
        st.cz[ip] = B[ip, sw] + λ * g * st.qb[ip] / _sch_tpe(op, ip, lqt)
    end
    copyto!(D.rx, st.cx); copyto!(D.ry, st.cy); copyto!(D.rz, st.cz)
    _gpu_ainv!(D, λ)
    D.px .= D.mx; D.py .= D.my; D.pz .= D.mz
    _gpu_project_n!((D.px, D.py, D.pz), D)
    @cuda threads = (N, N, N) blocks = D.nelem _kdiv!(D.relT1, D.px, D.py, D.pz, D.wall, D.wallx, D.wally,
                                                    D.cT, D.Gm, D.DT, Val(N))
    _gpu_assemble!(D.d, D.relT1, D)
    copyto!(st.mx, D.mx); copyto!(st.my, D.my); copyto!(st.mz, D.mz); copyto!(st.d, D.d)
    @inbounds for ip in eachindex(rhs)
        mx = op.wallx[ip] ? 0.0 : st.mx[ip]
        my = op.wally[ip] ? 0.0 : st.my[ip]
        mz = op.wall[ip]  ? 0.0 : st.mz[ip]
        Gx, Gy, Gz = _sch_G(op, ip, lqt)
        qb = st.qb[ip] - λ * (mx*Gx + my*Gy + mz*Gz)
        st.qb[ip] = qb
        st.mbx[ip] = st.mx[ip]; st.mby[ip] = st.my[ip]; st.mbz[ip] = st.mz[ip]
        rhs[ip] = B[ip, sρ] - λ * st.d[ip] + qb / _sch_tpe(op, ip, lqt)
    end
    return rhs
end

# the P-driven momentum of schur_recover! on the device, then the host's pointwise recovery
function _gpu_schur_momentum_P!(st::SchurState, P, params, op, λ::Real)
    sch = params.imex.schur
    D = _schur_gpu_data(params, op, sch)::SchurGPUData; _schur_gpu_coeffs!(D, op, sch.pc, λ)
    N = D.ngl; g = PhysicalConst{Float64}().g
    Pd = CuArray(Vector{TFloat}(P))
    D.Pb .= Pd ./ D.beta
    _gpu_project!(D.Pb, D)
    D.Pb .*= D.beta
    @cuda threads = (N, N, N) blocks = D.nelem _kgrad!(D.R3, D.Pb,
                                                     D.cT, D.Gm, D.DT, Val(N))
    _gpu_assemble_n!(D.G, D.R3, D)
    if HEVI_DIRICHLET_WALLS[]
        D.rx .= -λ .* ifelse.(D.wallx, 0.0, view(D.G, :, 1))
        D.ry .= -λ .* ifelse.(D.wally, 0.0, view(D.G, :, 2))
        D.rz .= -λ .* ifelse.(D.wall, 0.0, view(D.G, :, 3)) .- (λ * g) .* (Pd .* D.ibt)
    else
        D.rx .= -λ .* view(D.G, :, 1); D.ry .= -λ .* view(D.G, :, 2)
        D.rz .= -λ .* view(D.G, :, 3) .- (λ * g) .* (Pd .* D.ibt)
    end
    _gpu_ainv!(D, λ)
    copyto!(st.mx, D.mx); copyto!(st.my, D.my); copyto!(st.mz, D.mz)
    _free!(Pd)
    return st
end

# the Schur set-up / recovery on the device: same switch, and the same operator restrictions
# (schur_gpu_stage_on, schur_stage.jl)
_schur_gpu_stage_on(op, params) = SCHUR_GPU_FIMP[] && !HEVI_LOCAL_ASSEMBLY[] &&
    hasproperty(params, :imex) && params.imex !== nothing

# max |a - b| / max |b| over all ranks
function _fimp_compare(name, a, b, op, params)
    comm = params.mesh.parts.comm
    d = MPI.Allreduce(maximum(abs, a .- b; init = 0.0), MPI.MAX, comm)
    s = MPI.Allreduce(maximum(abs, b; init = 0.0), MPI.MAX, comm)
    MPI.Comm_rank(comm) == 0 && @printf(" # [gpu fimp check] %s: max |gpu - host| / max |host| = %.3e (max |host| %.3e)\n",
                                       name, d / max(s, 1e-300), s)
    flush(stdout)
    return nothing
end

#=============================================================================
 rhs! on the device, step 1 (JEXPRESSO_RHS_GPU=1): the AMR / DSS glue.
 The conformity projection of the stage state (_ncm_project!) and the output side
 (the element arrays gathered at nc faces, DSS, assemble_mpi!, M^-1, the nc scatter)
 run on the device with the Schur solve's nc matrices and one-round exchange (NCX);
 the physics kernels stay on the host for now. NOT RESIDENT: the state columns and
 the element arrays are uploaded per call and freed at its end.
 JEXPRESSO_RHS_GPU_CHECK=1 compares the first call of each against the host;
 JEXPRESSO_RHS_GPU_TIME=1 prints per-phase ms (synchronised) on rank 0.
=============================================================================#
RHS_GPU[] = get(ENV, "JEXPRESSO_RHS_GPU", "0") == "1"
const RHS_GPU_CHECK = Ref(get(ENV, "JEXPRESSO_RHS_GPU_CHECK", "0") == "1")
const RHS_PROJ_CHECKED = Ref(false); const RHS_ASM_CHECKED = Ref(false)
const RHS_GPU_TIME = Ref(get(ENV, "JEXPRESSO_RHS_GPU_TIME", "0") == "1")
const _RGT = zeros(16); const _RGN = Ref(0)
const _RGT_NAMES = ("proj up", "proj", "proj down", "asm up+perm", "asm", "asm down", "inv up", "inv kernels",
                    "visc up", "visc kernels", "sgs diag", "front up", "front proj", "front bc+micro", "front down", "most")
function _rg!(k, t0)
    RHS_GPU_TIME[] || return t0
    CUDA.synchronize(); t = time(); _RGT[k] += t - t0
    return t
end
function _rg_report(D)
    (RHS_GPU_TIME[] && (_RGN[] += 1) % 40 == 0 && MPI.Comm_rank(D.comm) == 0) || return
    n = _RGN[]
    @printf(" # [gpu rhs time] %d calls, ms each:", n)
    for k = 1:16; _RGT[k] > 0 && @printf("  %s %.2f", _RGT_NAMES[k], 1e3 * _RGT[k] / n); end
    @printf("  total %.2f\n", 1e3 * sum(_RGT) / n)
end

_rhs_gpu_data(params) = _schur_gpu_data(params, params.imex.op, params.imex.schur)::SchurGPUData

# W[:, 1:nq] <- _ncm_project!(W[:, 1:nq]) on the device
function _gpu_rhs_project!(W::Matrix{TFloat}, nq::Int, params)
    D = _rhs_gpu_data(params)
    npoin = D.npoin
    t = time()
    Wd = _imex_scratch(D).Wproj[1:nq]          # resident scratch, never freed
    for q = 1:nq; copyto!(Wd[q], 1, W, (q - 1) * npoin + 1, npoin); end
    t = _rg!(1, t)
    for grp in Iterators.partition(1:nq, 3)
        _gpu_project_n!(Tuple(Wd[grp]), D)
    end
    t = _rg!(2, t)
    for q = 1:nq; copyto!(W, (q - 1) * npoin + 1, Wd[q], 1, npoin); end
    _rg!(3, t)
    return W
end

# E[i,j,k,e] (+)= R[e,i,j,k,q]: Jexpresso's element layout into the element-contiguous one
function _kperm!(E, R, q, add::Bool)
    i = Int(threadIdx().x); j = Int(threadIdx().y); k = Int(threadIdx().z); e = Int(blockIdx().x)
    @inbounds E[i, j, k, e] = add ? E[i, j, k, e] + R[e, i, j, k, q] : R[e, i, j, k, q]
    return nothing
end

# RHS[:, 1:nq] = S Minv assemble(gather(rel)) for rhs!'s element array rel[iel,i,j,k,ieq]
function _gpu_rhs_assemble!(RHS, rel::Array{TFloat, 5}, nq::Int, params)
    D = _rhs_gpu_data(params)
    npoin = D.npoin; N = D.ngl; nelem = D.nelem
    size(rel, 1) == nelem || error("rhs gpu: element array has $(size(rel, 1)) elements, the device data $nelem")
    t = time()
    Ei = _RHS_INV_E[]                          # the device element terms of this call, if any: add to them
    add = Ei !== nothing
    Rd = nothing
    if add && RHS_GPU_SURF[] && rhs_gpu_hostfree(params)
        # the host's rhs_el holds only the surface integrals: add S_face on the device instead
        E = collect(Ei)
        params.inputs[:bdy_fluxes] == true && !rhs_gpu_most_on(params) && _gpu_add_surface!(E, params)
    else
        Rd = CuArray(rel)
        E = add ? collect(Ei) : [CuArray{TFloat}(undef, N, N, N, nelem) for _ = 1:nq]
        for q = 1:nq
            @cuda threads = (N, N, N) blocks = nelem _kperm!(E[q], Rd, q, add)
        end
    end
    _RHS_INV_E[] = nothing
    t = _rg!(4, t)
    Rs = _imex_scratch(D).Rasm[1:nq]           # resident scratch, never freed
    for grp in Iterators.partition(1:nq, 3)
        _gpu_assemble_n!(Tuple(Rs[grp]), Tuple(E[grp]), D)
    end
    t = _rg!(5, t)
    for q = 1:nq; copyto!(RHS, (q - 1) * npoin + 1, Rs[q], 1, npoin); end
    _rg!(6, t)
    _free!(Rd)                                 # E / Rs are the resident scratch
    _rg_report(D)
    return RHS
end

function _gpu_rhs_project_checked!(W, nq::Int, params)
    chk = RHS_GPU_CHECK[] && !RHS_PROJ_CHECKED[]
    Wh = chk ? copy(W) : nothing
    chk && _ncm_project!(Wh, nq, _schur_ncmats(params), params, params.g_dss_cache, params.vaux)
    _gpu_rhs_project!(W, nq, params)
    if chk
        for q = 1:nq
            _fimp_compare("rhs project eq $q", W[:, q], Wh[:, q], nothing, params)
        end
        RHS_PROJ_CHECKED[] = true
    end
    return W
end

function _gpu_rhs_assemble_checked!(RHS, rel, nq::Int, params)
    chk = RHS_GPU_CHECK[] && !RHS_ASM_CHECKED[]
    Rh = nothing
    if chk
        A = _schur_ncmats(params); npoin = Int(params.mesh.npoin)
        Rh = zeros(size(RHS))
        relh = rel
        Ei = _RHS_INV_E[]                      # the device element terms are part of what the device assembles
        if Ei !== nothing
            # with the surface on the device too, the host's rhs_el is not part of it
            relh = (RHS_GPU_SURF[] && rhs_gpu_hostfree(params) && rhs_gpu_most_on(params)) ? zero(rel) : copy(rel)
            for q = 1:nq
                relh[:, :, :, :, q] .+= permutedims(Array(Ei[q]), (4, 1, 2, 3))
            end
        end
        _ncm_accum_el!(Rh, relh, nq, A, params)
        DSS_global_RHS!(Rh, params.g_dss_cache, nq)
        for q = 1:nq
            t = @view(Rh[:, q])
            divide_by_mass_matrix!(t, params.vaux, params.Minv, nq, npoin, params.AD)
            _ncm_scatter!(t, A, params)
        end
    end
    _gpu_rhs_assemble!(RHS, rel, nq, params)
    if chk
        for q = 1:nq
            _fimp_compare("rhs assemble eq $q", RHS[:, q], Rh[:, q], nothing, params)
        end
        RHS_ASM_CHECKED[] = true
    end
    return RHS
end

include("rhs_device.jl")


# S3: the host's _ark_zero_wall_fE! on the device (momentum rows at wall nodes)
@inline function _kzero_wall_fE!(fE, wall, wallx, wally, npoin)
    ip = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if ip <= npoin
        @inbounds begin
            wall[ip]  && (fE[3 * npoin + ip] = 0.0)
            wallx[ip] && (fE[npoin + ip] = 0.0)
            wally[ip] && (fE[2 * npoin + ip] = 0.0)
        end
    end
    return nothing
end
function _ark_zero_wall_fE_dev!(fE, op, params)
    D = _schur_gpu_data(params, op, params.imex.schur)::SchurGPUData
    npoin = D.npoin
    @cuda threads = 256 blocks = cld(npoin, 256) _kzero_wall_fE!(fE, D.wall, D.wallx, D.wally, npoin)
    return fE
end
