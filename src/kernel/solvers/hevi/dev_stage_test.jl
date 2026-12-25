# src/kernel/solvers/hevi/dev_stage_test.jl
#
# JEXPRESSO_DEV_TEST=1: before the first step, run the stage-level device path against the
# host path on the SAME state and print a per-equation table.  Covers the stages that the
# synthetic kernel suite cannot (they need the whole params/Schur data):
#
#   rhs!    host _build_rhs!         vs  device rhs_dev!
#   f_imp   host-state _gpu_fimp!    vs  device-state _gpu_fimp!(dev=true)
#   solve   imex3d_solve_schur!      vs  imex3d_solve_schur_dev!
#
# JEXPRESSO_DEV_TEST_ABORT=1 exits right after the table (a setup-only run).
const DEV_STAGE_DONE = Ref(false)

function _dst_cmp(name::String, h::AbstractVector, d::AbstractVector, npoin::Int, neqs::Int)
    println(" -- ", name)
    for q = 1:neqs
        sl = (q - 1) * npoin + 1 : q * npoin
        m = maximum(abs.(view(h, sl) .- view(d, sl)))
        s = maximum(abs.(view(h, sl)))
        @printf("      eq%d  max|h-d|=%12.4e   rel=%10.3e   (|h|max=%10.3e)\n",
                q, m, m / max(s, 1e-300), s)
    end
    flush(stdout)
    return nothing
end


# ---- per-term bisect: which rhs term differs on the perturbed state? --------
function _term_reset!(p)
    fill!(p.rhs_el, 0.0)
    if _RHS_INV_E[] !== nothing
        _free!(_RHS_INV_E[]...)
        _RHS_INV_E[] = nothing
    end
    resetbdyfluxToZero!(p)
    return nothing
end

function _term_cmp(name::String, Eh::Array, Ed, neqs::Int)
    println(" -- ", name)
    for q = 1:neqs
        h = @view Eh[:, :, :, :, q]
        d = permutedims(Array(Ed[q]), (4, 1, 2, 3))
        m = maximum(abs.(h .- d)); sc = maximum(abs.(h))
        @printf("      eq%d  max|h-d|=%12.4e  rel=%10.3e  (|h|max=%10.3e)\n",
                q, m, m / max(sc, 1e-300), sc)
    end
    flush(stdout)
    return nothing
end

function run_term_bisect!(p, up, t)
    neqs = Int(p.neqs)
    rank = MPI.Comm_rank(p.mesh.parts.comm)
    rank == 0 && println("== per-term bisect on a perturbed state")
    # inviscid
    _term_reset!(p)
    inviscid_rhs_el!(up, p, p.mesh.connijk, p.qp.qe, p.mesh.coords, true,
                     p.mp.S_micro, p.mp.qn, p.mp.flux_lw, p.mp.flux_sw, p.SD)
    Eh = copy(p.rhs_el)
    _term_reset!(p)
    _gpu_rhs_inviscid_checked!(up, p, true)
    _RHS_INV_E[] === nothing || _term_cmp("inviscid (perturbed)", Eh, _RHS_INV_E[], neqs)
    # viscous / SGS
    _term_reset!(p)
    viscous_rhs_el!(up, p, p.mesh.connijk, p.qp.qe, p.SD)
    Ev = copy(p.rhs_el)
    _term_reset!(p)
    _gpu_rhs_viscous_checked!(up, p)
    _RHS_INV_E[] === nothing || _term_cmp("viscous/SGS (perturbed)", Ev, _RHS_INV_E[], neqs)
    _term_reset!(p)
    return nothing
end

function run_dev_stage_tests!(integrator, cache)
    DEV_STAGE_DONE[] && return nothing
    DEV_STAGE_DONE[] = true
    p     = integrator.p
    npoin = Int(p.mesh.npoin); neqs = Int(p.neqs); n = npoin * neqs
    u     = integrator.u
    t     = integrator.t
    dt    = integrator.dt
    comm  = p.mesh.parts.comm
    rank  = MPI.Comm_rank(comm)
    dv    = _ark_dev!(npoin)
    dv === nothing && (rank == 0 && println(" [dev test] no device buffer"); return nothing)
    # configuration-level bisect: dump the RHS of the FIRST f() call (computed by the
    # config's own pass flags) and stop.  Compare the dumps of the different flag sets.
    dump = get(ENV, "JEXPRESSO_DEV_TEST_DUMP", "")
    if !isempty(dump)
        path = string(dump, "_r", rank, ".bin")
        open(path, "w") do io; write(io, vec(copy(p.RHS))); end
        rank == 0 && println("== [dev test] dumped the first RHS to ", dump, "_r<rank>.bin",
                             "  (npoin=", npoin, " neqs=", neqs, " np=", MPI.Comm_size(comm), ")")
        flush(stdout)
        MPI.Barrier(comm); exit(0)
    end
    copyto!(dv.u, u)
    rank == 0 && println("== device stage tests: npoin=", npoin, " neqs=", neqs,
                         " dt=", dt, " np=", MPI.Comm_size(comm))

    # 1. rhs!
    Rd = CUDA.zeros(Float64, n)
    # the host reference must be the PURE HOST path: with JEXPRESSO_RHS_GPU=1 the
    # device branches run and write into params.RHS, leaving the argument untouched
    _saved = RHS_GPU[]
    RHS_GPU[] = false
    try
        _build_rhs!(p.RHS, u, p, t)      # the host path fills params.RHS (the argument is that view in rhs!)
    finally
        RHS_GPU[] = _saved
    end
    Rh = vec(copy(p.RHS))
    rhs_dev!(Rd, dv.u, p, t)
    _dst_cmp("rhs!  host _build_rhs!  vs  rhs_dev!  (initial state)", Rh, Array(Rd), npoin, neqs)

    # 1b. the same comparison on PERTURBED states: the initial field does not exercise
    #     every branch (supersaturated / subsaturated, sponge, wall), a multiplicative
    #     perturbation of 0.1 % and 5 % keeps the state physical and does
    for amp in (1.0e-3, 5.0e-2)
        up = u .* (1.0 .+ amp .* randn(length(u)))
        Rd2 = CUDA.zeros(Float64, n)
        _saved2 = RHS_GPU[]
        RHS_GPU[] = false
        try
            _build_rhs!(p.RHS, up, p, t)
        finally
            RHS_GPU[] = _saved2
        end
        Rh2 = vec(copy(p.RHS))      # capture BEFORE the device call (it zeroes params.RHS)
        copyto!(dv.u, up)
        rhs_dev!(Rd2, dv.u, p, t)
        _dst_cmp("rhs!  perturbed $(amp)", Rh2, Array(Rd2), npoin, neqs)
    end
    rank == 0 && println(" [dev test] per-term bisect ...")
    run_term_bisect!(p, u .* (1.0 .+ 1.0e-3 .* randn(length(u))), t)
    copyto!(dv.u, u)                      # restore the real state for the stages below

    # 2. f_imp
    op = p.imex.op
    fh = zeros(Float64, n); fd = CUDA.zeros(Float64, n)
    _gpu_fimp!(fh, u, p, op)
    _gpu_fimp!(fd, dv.u, p, op; dev = true)
    _dst_cmp("f_imp  host-state vs device-state", fh, Array(fd), npoin, neqs)

    # 3. Schur stage solve
    γ  = 0.5
    sh = zeros(Float64, n); sd = CUDA.zeros(Float64, n)
    src = copy(u); dsrc = CUDA.zeros(Float64, n); copyto!(dsrc, src)
    SCHUR_DEV_ON[] = true
    imex3d_solve_schur!(sh, src, p, dt * γ)
    imex3d_solve_schur_dev!(sd, dsrc, p, dt * γ)
    _dst_cmp("Schur solve  host vs device", sh, Array(sd), npoin, neqs)

    # 4. step filter: host filter! vs the device filter, on the REAL state
    if isdefined(@__MODULE__, :_filter_gpu_step!) && FILTER_GPU_IMPL[] !== nothing
        ladapt = get(p.inputs, :ladapt, false)
        uh = copy(u); ud = copy(u)
        filter!(uh, p, t, p.uaux, p.mesh.connijk, p.metrics.Je, p.SD, p.SOL_VARS_TYPE; ladapt = ladapt)
        ok = _filter_gpu_step!(ud, p, t; ladapt = ladapt, repeat = 1)
        if ok
            _dst_cmp("filter  host filter!  vs  device", uh, ud, npoin, neqs)
        else
            rank == 0 && println(" -- filter: device path not supported for this case (fell back)")
        end
    end
    rank == 0 && println("== device stage tests done")
    flush(stdout)
    if get(ENV, "JEXPRESSO_DEV_TEST_ABORT", "0") == "1"
        MPI.Barrier(comm); exit(0)
    end
    return nothing
end
