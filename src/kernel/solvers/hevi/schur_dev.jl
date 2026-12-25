#=============================================================================
 schur_dev.jl -- the scalar Schur stage solve with BOTH ends on the device.

 `imex3d_solve_schur!` (schur_stage.jl) takes host arrays: it builds B on the
 host, does the five-field -> scalar reduction with host loops (through
 `_gpu_schur_setup_rhs!`), lets the device GMRES solve H P = rhs, and rebuilds
 the five fields with a second host loop. `_ark_step_dev!` (ark.jl) therefore
 had to bridge the stage solve with three D2H/H2D pairs per step.

 This file is the same solve with the two ends moved to the device:

   * B is built from the device state and the device copy of qe
     (`_fimp_qe_dev`), one kernel per implicit field;
   * `_schur_dev_setup_rhs!` is `_gpu_schur_setup_rhs!` with its three host
     loops turned into kernels -- the expressions are copied verbatim, so the
     floating-point operation order is the host's;
   * the GMRES is the SAME `_gpu_gmres_ls!`, entered with the device scalar
     right-hand side already in `D.B` and the device warm start in `D.X`, so
     the solve itself never touches the bus (it never did);
   * the recovery is `_gpu_schur_momentum_P!`'s device work plus one kernel
     for the pointwise rebuild that `schur_recover!` does on the host;
   * dst is written from the device answer (after the same
     `copyto!(dst, src)` the host routine does).

 The per-node coefficients the loops read (tpe, G = grad(tb) + ..., the
 reference state, the wall masks) are uploaded once per operator refresh
 (`FIMP_COEF_GEN`), not per solve. What still differs from the host path is
 FMA contraction inside the kernels (nvcc contracts a*b+c, Julia does not), so
 the answers agree to roundoff, not bit for bit.

 Loaded only with JEXPRESSO_SCHUR_GPU=1 (Jexpresso.jl), right after
 schur_gpu.jl, whose device data, projectors, element sweeps and GMRES this
 reuses. It is reached only from `_ark_step_dev!`, i.e. with
 JEXPRESSO_STATE_DEV=1 and `schur_gpu_stage_on`. `JEXPRESSO_SCHUR_DEV_SOLVE=0`
 puts the old host bridge back; `JEXPRESSO_SCHUR_DEV_CHECK=1` runs the host
 solve once on the first call and prints the differences.
=============================================================================#

#-----------------------------------------------------------------------------
# device work arrays: the five-field rhs/answer, the scalar rhs (D.B) and the
# per-node caches schur_setup_rhs! leaves for the recovery (st.qk/sk/pk/qb/mb*)
#-----------------------------------------------------------------------------
mutable struct SchurDevWork
    conn::Any; je::Any; ncm::Any; op::Any
    npoin::Int; nimp::Int
    Bf::Vector{CuVector{TFloat}}     # five-field rhs, one vector per implicit field
    Xf::Vector{CuVector{TFloat}}     # five-field answer
    P::CuVector{TFloat}              # pressure: warm start for the next solve
    qk::CuVector{TFloat}; sk::CuVector{TFloat}; pk::CuVector{TFloat}
    qb::CuVector{TFloat}
    mbx::CuVector{TFloat}; mby::CuVector{TFloat}; mbz::CuVector{TFloat}
end

const SCHUR_DEV_WORK = Ref{Any}(nothing)

function _schur_dev_work(params, op, sch)
    mesh = params.mesh
    A = _schur_ncmats(params)
    npoin = Int(mesh.npoin); nimp = op.nimp
    W = SCHUR_DEV_WORK[]
    if W !== nothing && W.conn === mesh.connijk && W.je === params.metrics.Je &&
       W.ncm === A && W.op === op && W.npoin == npoin && W.nimp == nimp
        return W
    end
    z() = CUDA.zeros(TFloat, npoin)
    W = SchurDevWork(mesh.connijk, params.metrics.Je, A, op, npoin, nimp,
                     [z() for _ = 1:nimp], [z() for _ = 1:nimp], z(),
                     z(), z(), z(), z(), z(), z(), z())
    SCHUR_DEV_WORK[] = W
    return W
end

#-----------------------------------------------------------------------------
# device copies of the per-node coefficients the two host loops read
#
# `tpe` and `G` are computed on the HOST with `_sch_tpe` / `_sch_G` themselves
# and uploaded, so the kernels consume exactly the values the host loops would
# (re-deriving them on the device would be a second, possibly last-bit
# different, definition of the same coefficient).
#-----------------------------------------------------------------------------
const SCHUR_DEV_COEF = Ref{Any}(nothing)

function _schur_dev_coefs(op, npoin::Int, lqt::Int)
    c = SCHUR_DEV_COEF[]
    if c !== nothing && c.op === op && c.gen == FIMP_COEF_GEN[] &&
       c.n == npoin && c.lqt == lqt
        return c
    end
    up(x) = CuArray(Vector{TFloat}(x))
    LQ = (lqt & 1) != 0; LP = (lqt & 2) != 0
    tpe = Vector{TFloat}(undef, npoin)
    Gx = similar(tpe); Gy = similar(tpe); Gz = similar(tpe)
    @inbounds for ip = 1:npoin
        tpe[ip] = _sch_tpe(op, ip, lqt)
        gx, gy, gz = _sch_G(op, ip, lqt)
        Gx[ip] = gx; Gy[ip] = gy; Gz[ip] = gz
    end
    c = (op = op, gen = FIMP_COEF_GEN[], n = npoin, lqt = lqt,
         tb = up(op.thetabar), β = up(op.beta), cgr = up(op.gammarho),
         tpe = up(tpe), Gx = up(Gx), Gy = up(Gy), Gz = up(Gz),
         cqb = LQ ? up(op.qtbar) : nothing, cgq = LQ ? up(op.gq) : nothing,
         cpb = LP ? up(op.qpbar) : nothing, cgp = LP ? up(op.gp) : nothing,
         dtx = up(op.dtbdx), dty = up(op.dtbdy), dtz = up(op.dtbdz),
         dqx = LQ ? up(op.dqbdx) : nothing, dqy = LQ ? up(op.dqbdy) : nothing,
         dqz = LQ ? up(op.dqbdz) : nothing,
         dpx = LP ? up(op.dpbdx) : nothing, dpy = LP ? up(op.dpbdy) : nothing,
         dpz = LP ? up(op.dpbdz) : nothing)
    SCHUR_DEV_COEF[] = c
    return c
end

#-----------------------------------------------------------------------------
# kernels -- each is one of the host loops, expression for expression
#-----------------------------------------------------------------------------
# schur_setup_rhs!, first loop: q_k, s_k, p_k, q_b and c = b_m + lam*g*zhat*q_b/tpe
@inline function _kdev_setup_a!(qk, sk, pk, qb, crx, cry, crz,
                                bρ, bu, bv, bw, bθ, bq, bp,
                                tb, β, qtbar, gq, qpbar, gp, tpe,
                                λ, g, ::Val{LQ}, ::Val{LP}, n) where {LQ, LP}
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    i <= n || return nothing
    @inbounds begin
        bρi = bρ[i]
        qki = bθ[i] - tb[i] * bρi
        ski = LQ ? bq[i] - qtbar[i] * bρi : 0.0
        pki = LP ? bp[i] - qpbar[i] * bρi : 0.0
        qbi = qki + (LQ ? gq[i] / β[i] * ski : 0.0) +
                    (LP ? gp[i] / β[i] * pki : 0.0)
        qk[i] = qki; sk[i] = ski; pk[i] = pki; qb[i] = qbi
        crx[i] = bu[i]
        cry[i] = bv[i]
        crz[i] = bw[i] + λ * g * qbi / tpe[i]
    end
    return nothing
end

# schur_setup_rhs!, last loop: q_b -= lam*(W m_b).G, cache m_b, rhs
@inline function _kdev_setup_b!(rhs, qb, mbx, mby, mbz, mx, my, mz, dd, bρ,
                                wall, wallx, wally, tpe, Gx, Gy, Gz, λ, n)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    i <= n || return nothing
    @inbounds begin
        mxv = wallx[i] ? 0.0 : mx[i]
        myv = wally[i] ? 0.0 : my[i]
        mzv = wall[i]  ? 0.0 : mz[i]
        qbi = qb[i] - λ * (mxv * Gx[i] + myv * Gy[i] + mzv * Gz[i])
        qb[i] = qbi
        mbx[i] = mx[i]; mby[i] = my[i]; mbz[i] = mz[i]
        rhs[i] = bρ[i] - λ * dd[i] + qbi / tpe[i]
    end
    return nothing
end

# schur_recover!'s host loop, after the P-driven momentum is in mx/my/mz
@inline function _kdev_recover!(Uρ, Uu, Uv, Uw, Uθ, Uq, Up,
                                P, bρ, bu, bv, bw,
                                mx, my, mz, mbx, mby, mbz, qb, qk, sk, pk,
                                tpe, Gx, Gy, Gz, tb, β, cgr, qtbar, gq, qpbar, gp,
                                dtx, dty, dtz, dqx, dqy, dqz, dpx, dpy, dpz,
                                wall, wallx, wally, λ,
                                ::Val{LQ}, ::Val{LP}, ::Val{DW}, n) where {LQ, LP, DW}
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    i <= n || return nothing
    @inbounds begin
        mxv = wallx[i] ? 0.0 : mx[i]
        myv = wally[i] ? 0.0 : my[i]
        mzv = wall[i]  ? 0.0 : mz[i]
        qev = qb[i] - λ * (mxv * Gx[i] + myv * Gy[i] + mzv * Gz[i])
        Pβ = P[i] / β[i]
        ρ = (Pβ - qev) / tpe[i]
        Uρ[i] = ρ
        # the Theta and Q parts apart, from the FULL momentum (P-driven + m_b)
        fx = wallx[i] ? 0.0 : mx[i] + mbx[i]
        fy = wally[i] ? 0.0 : my[i] + mby[i]
        fz = wall[i]  ? 0.0 : mz[i] + mbz[i]
        q = (LQ | LP) ? qk[i] - λ * (fx * dtx[i] + fy * dty[i] + fz * dtz[i]) : qev
        Θ = cgr[i] == 0.0 ? Pβ : q + tb[i] * ρ
        if LQ
            sres = sk[i] - λ * (fx * dqx[i] + fy * dqy[i] + fz * dqz[i])
            Uq[i] = sres + qtbar[i] * ρ
        end
        if LP
            ures = pk[i] - λ * (fx * dpx[i] + fy * dpy[i] + fz * dpz[i])
            Up[i] = ures + qpbar[i] * ρ
        end
        Uu[i] = mx[i] + mbx[i]
        Uv[i] = my[i] + mby[i]
        Uw[i] = mz[i] + mbz[i]
        # wall-normal momentum rows are identity rows under HEVI_DIRICHLET_WALLS
        if DW
            wall[i]  && (Uw[i] = bw[i])
            wallx[i] && (Uu[i] = bu[i])
            wally[i] && (Uv[i] = bv[i])
        end
        Uθ[i] = Θ
    end
    return nothing
end

# dst[off + ip] = X[ip, q] + qe[ip, ieq]
@inline function _kdev_dst!(dst, Xq, qed, doff, qoff, n)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    i <= n || return nothing
    # mixed precision: Xq is TFloat, dst is the state (TFloat) -- widen explicitly
    @inbounds dst[doff + i - 1] = TFloat(Xq[i] + qed[qoff + i - 1])
    return nothing
end

#-----------------------------------------------------------------------------
# the three phases
#-----------------------------------------------------------------------------
# `_gpu_schur_setup_rhs!` with the device five-field rhs
function _schur_dev_setup_rhs!(D::SchurGPUData, W::SchurDevWork, cc, op, params, λ::Real)
    sch = params.imex.schur
    _schur_gpu_coeffs!(D, op, sch.pc, λ)
    g = PhysicalConst{Float64}().g
    N = D.ngl; npoin = D.npoin
    sρ, su, sv, sw, sθ, sq, sp = op.slot
    lqt = _sch_lqt(op)
    LQ = (lqt & 1) != 0; LP = (lqt & 2) != 0
    nb = cld(npoin, 256)
    Bf = W.Bf
    @cuda threads = 256 blocks = nb _kdev_setup_a!(W.qk, W.sk, W.pk, W.qb, D.rx, D.ry, D.rz,
        Bf[sρ], Bf[su], Bf[sv], Bf[sw], Bf[sθ],
        LQ ? Bf[sq] : Bf[sθ], LP ? Bf[sp] : Bf[sθ],
        cc.tb, cc.β, LQ ? cc.cqb : cc.tb, LQ ? cc.cgq : cc.tb,
        LP ? cc.cpb : cc.tb, LP ? cc.cgp : cc.tb, cc.tpe,
        λ, g, Val(LQ), Val(LP), npoin)
    # m_b = A^-1 c  (P = 0, known = true), then Div[W m_b]
    _gpu_ainv!(D, λ)
    D.px .= D.mx; D.py .= D.my; D.pz .= D.mz
    _gpu_project_n!((D.px, D.py, D.pz), D)
    @cuda threads = (N, N, N) blocks = D.nelem _kdiv!(D.relT1, D.px, D.py, D.pz,
        D.wall, D.wallx, D.wally, D.cT, D.Gm, D.DT, Val(N))
    _gpu_assemble!(D.d, D.relT1, D)
    @cuda threads = 256 blocks = nb _kdev_setup_b!(D.B, W.qb, W.mbx, W.mby, W.mbz,
        D.mx, D.my, D.mz, D.d, Bf[sρ], D.wall, D.wallx, D.wally,
        cc.tpe, cc.Gx, cc.Gy, cc.Gz, λ, npoin)
    return D.B
end

# `_gpu_schur_momentum_P!` with the pressure already on the device
function _schur_dev_momentum_P!(D::SchurGPUData, P, λ::Real)
    g = PhysicalConst{Float64}().g
    N = D.ngl
    D.Pb .= P ./ D.beta
    _gpu_project!(D.Pb, D)
    D.Pb .*= D.beta
    @cuda threads = (N, N, N) blocks = D.nelem _kgrad!(D.R3,
        D.Pb, D.cT, D.Gm, D.DT, Val(N))
    _gpu_assemble_n!(D.G, D.R3, D)
    if HEVI_DIRICHLET_WALLS[]
        D.rx .= -λ .* ifelse.(D.wallx, 0.0, view(D.G, :, 1))
        D.ry .= -λ .* ifelse.(D.wally, 0.0, view(D.G, :, 2))
        D.rz .= -λ .* ifelse.(D.wall, 0.0, view(D.G, :, 3)) .- (λ * g) .* (P .* D.ibt)
    else
        D.rx .= -λ .* view(D.G, :, 1); D.ry .= -λ .* view(D.G, :, 2)
        D.rz .= -λ .* view(D.G, :, 3) .- (λ * g) .* (P .* D.ibt)
    end
    _gpu_ainv!(D, λ)
    return D
end

# schur_recover!'s second half, on the device
function _schur_dev_recover!(D::SchurGPUData, W::SchurDevWork, cc, op, λ::Real)
    N = D.ngl; npoin = D.npoin
    sρ, su, sv, sw, sθ, sq, sp = op.slot
    lqt = _sch_lqt(op)
    LQ = (lqt & 1) != 0; LP = (lqt & 2) != 0
    nb = cld(npoin, 256)
    _schur_dev_momentum_P!(D, D.X, λ)
    Xf = W.Xf
    @cuda threads = 256 blocks = nb _kdev_recover!(Xf[sρ], Xf[su], Xf[sv], Xf[sw], Xf[sθ],
        LQ ? Xf[sq] : Xf[sθ], LP ? Xf[sp] : Xf[sθ],
        D.X, W.Bf[sρ], W.Bf[su], W.Bf[sv], W.Bf[sw],
        D.mx, D.my, D.mz, W.mbx, W.mby, W.mbz, W.qb, W.qk, W.sk, W.pk,
        cc.tpe, cc.Gx, cc.Gy, cc.Gz, cc.tb, cc.β, cc.cgr,
        LQ ? cc.cqb : cc.tb, LQ ? cc.cgq : cc.tb,
        LP ? cc.cpb : cc.tb, LP ? cc.cgp : cc.tb,
        cc.dtx, cc.dty, cc.dtz,
        LQ ? cc.dqx : cc.dtx, LQ ? cc.dqy : cc.dty, LQ ? cc.dqz : cc.dtz,
        LP ? cc.dpx : cc.dtx, LP ? cc.dpy : cc.dty, LP ? cc.dpz : cc.dtz,
        D.wall, D.wallx, D.wally, λ, Val(LQ), Val(LP),
        Val(HEVI_DIRICHLET_WALLS[]), npoin)
    return Xf
end

const SCHUR_DEV_CHECKED = Ref(false)

const _DEV_T = zeros(2)      # (GMRES seconds, solves) on the device path

"""
    imex3d_solve_schur_dev!(d_dst, d_src, params, gdt) -> d_dst

`d_dst = qe + (I - gdt*A)^-1 (d_src - qe)` through the scalar Schur system,
with every point-sized loop on the device. The drop-in for
`imex3d_solve_schur!` on device-resident state (see schur_dev.jl's header).
"""
const _KP = Ref(0); const _KP_T = Ref(0.0)
function imex3d_solve_schur_dev!(d_dst::CuArray, d_src::CuArray, params, gdt::Real)

    imex  = params.imex
    sch   = imex.schur
    op    = imex.op
    npoin = Int(params.mesh.npoin)
    g     = Float64(gdt)
    lqt   = _sch_lqt(op)
    vars  = op.vars
    D = _schur_gpu_data(params, op, sch)::SchurGPUData
    W = _schur_dev_work(params, op, sch)::SchurDevWork
    cc = _schur_dev_coefs(op, npoin, lqt)
    qc = _fimp_qe_dev(params); qed = qc.q; mq = qc.m
    nb = cld(npoin, 256)

    if get(ENV, "JEXPR_FPROBE", "0") == "1"
        # JEXPRESSO_PREC=32 probe: is the vector ENTERING the scalar solve finite?
        _f = all(isfinite, d_src)
        println(" [fprobe/in] d_src finite=", _f, " max=", maximum(abs, d_src),
                " TFloat=", TFloat, " npoin=", npoin)
        flush(stdout)
        _f || (println(" [fprobe/in] BAD RHS -- the bug is UPSTREAM of the solve"); flush(stdout))
    end
    _p0 = _ph_tick()
    # five-field right-hand side, on the device
    for (q, ieq) in enumerate(vars)
        off = (ieq - 1) * npoin
        @cuda threads = 256 blocks = nb _kv_sub!(W.Bf[q], d_src, qed, off + 1,
                                                (ieq - 1) * mq + 1, npoin)
    end

    # five-field -> scalar right-hand side (D.B), caching q_b and m_b
    _tsr = hevi_tic()
    _schur_dev_setup_rhs!(D, W, cc, op, params, g)
    if hevi_prof_on()
        HEVI_PROFILE.t_srhs += (time_ns() - _tsr) * 1e-9; HEVI_PROFILE.n_srhs += 1
    end
    _p1 = _ph_tick()

    # GMRES: rhs in D.B, warm start in D.X, answer left in D.X
    D_ghost_p[] = params.cache_ghost_p; D_ghost_c[] = params.cache_ghost_c
    warm = imex.warm_start
    warm && copyto!(D.X, W.P)
    lscat = get(params.inputs, :ladapt, false) == true
    hevi_trace("    IMEX/Schur dev: entering GMRES on the scalar system, gdt=", g)
    _tg = hevi_tic()
    iters, rel, converged = get(ENV, "JEXPRESSO_SCHUR_GPU_LOWSYNCH", "1") == "1" ?
        _gpu_gmres_ls!(D, sch.ws, g, lscat; warm = warm) :
        _gpu_gmres!(D, sch.ws, g, lscat; warm = warm)
    _p2 = _ph_tick()
    if hevi_prof_on()
        _DEV_T[1] += (time_ns() - _tg) * 1e-9
        _DEV_T[2] += 1
        _dev_gmres_report(D, Int(_DEV_T[2]), _DEV_T[1])
    end
    copyto!(W.P, D.X)
    hevi_trace("    IMEX/Schur dev: GMRES done in ", iters, " iterations, rel. residual ", rel)
    if get(ENV, "JEXPR_KPROBE", "0") == "1"
        # JEXPRESSO_PREC probe: iteration count and wall time of the scalar solve
        _KP[] += 1
        _KP_T[] += (time_ns() - _tg) * 1e-9
        (_KP[] <= 6 || _KP[] % 100 == 0) && (println(" [kprobe] solve ", _KP[],
            " iters=", iters, " rel=", rel, " converged=", converged,
            " t=", round(1e3 * (time_ns() - _tg) * 1e-9; digits = 1), " ms"); flush(stdout))
    end
    # JEXPRESSO_PREC=32: on failure _gpu_gmres_* returns X = 0 (or garbage). Recovering the
    # five fields from that poisons the state for every later stage; leave d_dst untouched
    # so the FIRST bad stage is the one that shows up.
    if !converged && !(rel == rel)
        MPI.Comm_rank(imex.comm) == 0 &&
            @warn "IMEX3D/Schur (dev): solve returned a non-finite residual; skipping the recovery" maxlog = 5
        return d_dst
    end
    if !converged && MPI.Comm_rank(imex.comm) == 0
        @warn string("IMEX3D/Schur (dev): the scalar stage solve did not reach its ",
                     "tolerance -- ", iters, " iterations left a relative residual of ",
                     rel, " against :imex_rtol = ", sch.ws.rtol, ". Raise ",
                     ":imex_maxiter, raise :imex_restart, or lower Δt.") maxlog = 20
    end

    # rebuild the five fields from the pressure, on the device
    _trc = hevi_tic()
    _schur_dev_recover!(D, W, cc, op, g)
    if hevi_prof_on()
        HEVI_PROFILE.t_srec += (time_ns() - _trc) * 1e-9; HEVI_PROFILE.n_srec += 1
    end
    _p3 = _ph_tick()

    d_dst === d_src || copyto!(d_dst, d_src)
    for (q, ieq) in enumerate(vars)
        off = (ieq - 1) * npoin
        @cuda threads = 256 blocks = nb _kdev_dst!(d_dst, W.Xf[q], qed, off + 1,
                                                  (ieq - 1) * mq + 1, npoin)
    end
    _p4 = _ph_tick()
    if hevi_prof_on()
        _ph_add!(_PH_DEV, _PH_DEV_N, _p0, _p1, _p2, _p3, _p4)
        _ph_report!(_PH_DEV, _PH_DEV_N[], "dev", imex.comm)
    end

    if get(ENV, "JEXPRESSO_SCHUR_DEV_CHECK", "0") == "1" && !SCHUR_DEV_CHECKED[]
        SCHUR_DEV_CHECKED[] = true
        _schur_dev_check(d_dst, d_src, D, W, params, g)
    end

    if IMEX_MONITOR[] && sch.ws.nsolve % IMEX_MONITOR_EVERY[] == 0 &&
       MPI.Comm_rank(imex.comm) == 0
        @printf(" [imex/schur] %d solves, %.1f Krylov iterations each on average; last %d at %.2e, worst %.2e\n",
                sch.ws.nsolve, sch.ws.niter / max(sch.ws.nsolve, 1), sch.ws.last_iters,
                sch.ws.last_relres, sch.ws.worst_relres)
        flush(stdout)
    end
    return d_dst
end

# JEXPRESSO_SCHUR_DEV_CHECK=1: run the host solve once on the same input and
# report how far the device path is from it (B, the scalar rhs, the recovered
# five fields, and the final dst). Diagnostics only -- it perturbs the host
# `sch` workspace (its counters and its warm start), never the device state.
function _schur_dev_check(d_dst, d_src, D::SchurGPUData, W::SchurDevWork, params, gdt::Real)
    imex = params.imex; sch = imex.schur; op = imex.op
    # the device answers FIRST: the host solve below reuses D.B / D.X
    bdev = [Array(W.Bf[q]) for q = 1:op.nimp]
    rhsdev = Array(D.B)
    xdev = [Array(W.Xf[q]) for q = 1:op.nimp]
    dstdev = Array(d_dst)
    hb = copyto!(Vector{TFloat}(undef, length(d_src)), d_src)
    hd = similar(hb)
    imex3d_solve_schur!(hd, hb, params, gdt)
    comm = params.mesh.parts.comm
    cmp(name, a, b) = begin
        d = MPI.Allreduce(maximum(abs, a .- b; init = 0.0), MPI.MAX, comm)
        s = MPI.Allreduce(maximum(abs, b; init = 0.0), MPI.MAX, comm)
        MPI.Comm_rank(comm) == 0 &&
            @printf(" # [schur dev check] %s: max |dev - host| = %.3e (max |host| %.3e)\n",
                    name, d, s)
        flush(stdout)
    end
    for (q, ieq) in enumerate(op.vars)
        cmp("B[:, $q]", bdev[q], imex.B[:, q])
    end
    cmp("scalar rhs", rhsdev, sch.R)
    for (q, ieq) in enumerate(op.vars)
        cmp("X[:, $q]", xdev[q], imex.X[:, q])
    end
    cmp("dst", dstdev, hd)
    return nothing
end

# JEXPRESSO_SCHUR_DEV_SOLVE=0 keeps the old host bridge in _ark_step_dev!
SCHUR_DEV_ON[] = get(ENV, "JEXPRESSO_SCHUR_DEV_SOLVE", "1") == "1"
# the phase timer's sync hook (schur_stage.jl): CUDA is loaded on this path
_PH_SYNC[] = CUDA.synchronize
