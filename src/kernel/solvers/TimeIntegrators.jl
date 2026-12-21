using Logging: with_logger, NullLogger, current_logger

"""
    alloc_summary_enabled(inputs) -> Bool

Decide whether the end-of-run per-function timing & allocation summary
table is printed at end of `time_loop!`. Precedence (highest first):

 1. ENV variable `JEXPRESSO_ALLOC_SUMMARY` — set from shell or REPL
    before running, e.g.
      `ENV["JEXPRESSO_ALLOC_SUMMARY"] = "1"`     (REPL, enable)
      `JEXPRESSO_ALLOC_SUMMARY=1 julia ...`      (shell, enable)
      `JEXPRESSO_ALLOC_SUMMARY=false julia ...`  (shell, disable)
    For coupled-mode mpirun, pass via mpirun's `-x`:
      `mpirun -np 2 ./AlyaProxy/Alya.x : \\`
      `       -x JEXPRESSO_COUPLED=1 -x JEXPRESSO_ALLOC_SUMMARY=1 \\`
      `       -np 2 julia --project=. ./src/Jexpresso.jl CompEuler 3dAlya`
 2. Command-line flag — pass `--no-alloc-summary` (or `no-alloc-summary`)
    in Julia's `ARGS`, e.g. `julia run.jl ... --no-alloc-summary`.
 3. `:lalloc_summary` in the case's `user_inputs.jl` (Bool).
 4. Default: `false` (off) — the summary adds an extra full-RHS warm-up
    call before the real solve, so it's opt-in for performance runs.

Accepted truthy ENV values: 1/true/yes/on; falsy: 0/false/no/off
(case-insensitive).

Ported from origin/sm/alyacouple-merge:src/kernel/solvers/TimeIntegrators.jl
after the giga_les wholesale swap dropped it.
"""
function alloc_summary_enabled(inputs)
    e = get(ENV, "JEXPRESSO_ALLOC_SUMMARY", nothing)
    if e !== nothing
        v = lowercase(strip(e))
        v in ("0", "false", "no", "off") && return false
        v in ("1", "true", "yes", "on")  && return true
    end
    if any(a -> a in ("--no-alloc-summary", "no-alloc-summary"), ARGS)
        return false
    end
    return get(inputs, :lalloc_summary, false) == true
end

"""
    precompile_warmup_enabled(inputs) -> Bool

Decide whether `time_loop!` runs a one-shot RHS warm-up call before
the real `solve(...)`. The warm-up triggers JIT compilation of
`rhs!`, `_build_rhs!`, and the rest of the per-step kernel chain on
an arbitrary (initial-condition) state, then the real run starts
already compiled.

Most useful when launching from the command line, where every run
incurs JIT-compile cost on the first timestep that REPL users avoid
by re-running inside the same session. Default: ON.

Precedence (highest first):

 1. ENV variable `JEXPRESSO_PRECOMPILE_WARMUP`. Examples:
      `JEXPRESSO_PRECOMPILE_WARMUP=0 julia ...`           (disable)
      `JEXPRESSO_PRECOMPILE_WARMUP=false julia ...`       (disable)
    For coupled-mode mpirun, pass via mpirun's `-x`:
      `mpirun -np 2 ./AlyaProxy/Alya.x : \\`
      `       -x JEXPRESSO_COUPLED=1 -x JEXPRESSO_PRECOMPILE_WARMUP=0 \\`
      `       -np 2 julia --project=. ./src/Jexpresso.jl CompEuler 3dAlya`
 2. Command-line flag — pass `--no-precompile-warmup` in Julia's `ARGS`.
 3. `:lprecompile_warmup` in the case's `user_inputs.jl` (Bool).
 4. Default: `true` (on).

Note: when `alloc_summary_enabled(inputs)` is true, the warm-up runs
unconditionally (the alloc summary needs the post-JIT measurement
window to be meaningful). The flag here only controls the
warm-up-without-alloc-summary case.

Accepted truthy ENV values: 1/true/yes/on; falsy: 0/false/no/off
(case-insensitive).
"""
function precompile_warmup_enabled(inputs)
    e = get(ENV, "JEXPRESSO_PRECOMPILE_WARMUP", nothing)
    if e !== nothing
        v = lowercase(strip(e))
        v in ("0", "false", "no", "off") && return false
        v in ("1", "true", "yes", "on")  && return true
    end
    if any(a -> a in ("--no-precompile-warmup", "no-precompile-warmup"), ARGS)
        return false
    end
    return get(inputs, :lprecompile_warmup, true) == true
end

# A warm-up `solve` that threw (err = (exception, backtrace), or nothing).
# It is reported OUTSIDE the NullLogger the warm-up runs under (inside it the
# warning was swallowed, so a failure left no trace at all), by every rank it
# happened on.
#
# With more than one rank it must not be stepped over: the solve exchanges
# halos and Allreduces in every RHS call, so a rank that throws leaves the
# others waiting in a collective it never joins, and the MPI.Barrier after
# the warm-up never completes: a hang with an empty error log (seen: a
# 256-rank MHD run sat at "# Precompile warm-up" for an hour). The run is
# aborted instead, with the error. A single rank continues uncompiled.
function _warmup_failure!(err, label, rank, comm)
    err === nothing && return nothing
    e, bt = err
    println(stderr, "\n # rank ", rank, ": ", label, " failed:\n",
            sprint(showerror, e, bt; context = :limit => true))
    flush(stderr)
    if MPI.Comm_size(comm) > 1
        println(stderr, " # rank ", rank, ": aborting all ranks (the others would wait forever in ",
                "a collective of the solve). The same error would stop the run itself; to ",
                "see it there, disable the warm-up: JEXPRESSO_PRECOMPILE_WARMUP=0 or ",
                ":lprecompile_warmup => false.")
        flush(stderr)
        MPI.Abort(comm, 1)
    end
    rank == 0 && @warn string(label, " failed; continuing without it") exception = e
    return nothing
end

"""
    precompile_warmup_run!(inputs, params, u, partitioned_model, is_coupled, coupling)

Run one timestep of the real solve as a JIT warm-up, snapshotting and
restoring mutable state so the actual time loop starts from a clean
initial condition. Returns `nothing`.

Called from drivers.jl BEFORE the `@time time_loop!(...)` wrapper so the
warm-up's JIT-compile allocations are NOT counted in the displayed
total. A 1-step `solve(...)` (not just an `rhs!` call) compiles the
SciML integrator's `step!`, the callback dispatch machinery, and
`save_*` paths in addition to the entire RHS chain - matches the
"REPL second run" warmth.

No-op when both `precompile_warmup_enabled(inputs) == false` AND
`alloc_summary_enabled(inputs) == false`.

Coupled-mode safety: the warm-up `solve` uses `CallbackSet()` (empty),
so the coupling exchange callback (`cb_coupling`) and the diagnostic
output callbacks are NOT registered for this 1-step run. Julia does
not exchange data with Alya during warm-up; only the local Julia
sub-comm is touched (via an `MPI.Barrier` at the end).

State preserved across warm-up: `u`, `params.qp.qnm1`, `params.qp.qnm2`.
Other params working arrays (RHS, uaux, fluxes, ...) get overwritten on
the real solve's first `rhs!` call.
"""
function precompile_warmup_run!(inputs, params, u,
                                partitioned_model, is_coupled, coupling)
    (precompile_warmup_enabled(inputs) || alloc_summary_enabled(inputs)) || return nothing

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    rank == 0 && (print(" # Precompile warm-up ......... "); flush(stdout))
    t0 = time_ns()

    # Snapshot mutable state that the warm-up step would advance.
    u_snapshot    = copy(u)
    qnm1_snapshot = copy(params.qp.qnm1)
    qnm2_snapshot = copy(params.qp.qnm2)
    # DynSGS-MHD carries its own step-cadenced history plus the time stamp
    # that gates it; the warm-up step would advance both.
    dsgs_qn_snapshot   = copy(params.dsgs_qn)
    dsgs_qnm1_snapshot = copy(params.dsgs_qnm1)
    dsgs_qnm2_snapshot = copy(params.dsgs_qnm2)
    dsgs_qhist_snapshot = [copy(a) for a in params.dsgs_qhist]   # qⁿ⁻³ … for :dsgs_bdf_order > 2
    dsgs_thist_snapshot = params.dsgs_thist[]
    # nhist counts the step-cadenced rotations and gates the startup hold
    # (rhs.jl, _dsgs_hold_steps). It was NOT restored, so the warm-up silently
    # spent part of the real run's hold.
    dsgs_nhist_snapshot = params.dsgs_nhist[]

    # HOW MANY STEPS, AND WHY IT IS NOT ONE UNDER DynSGS.
    #
    # dsgs_first_step_check below reads the coefficient this warm-up leaves in
    # μ_dsgs_pnode and warns when ν·Δt/Δx_min² is past what an explicit step
    # can carry. But DynSGS holds ν at exactly zero for the first
    # :dsgs_hold_steps steps (rhs.jl, _dsgs_hold_steps, default 2 → the
    # coefficient is live from the third rotation), so a ONE-step warm-up
    # always sampled ν = 0 and the check could not fire on any case. It was
    # added in September 2026 and the startup hold landed three days later:
    # from then until here it warned about nothing. CompEuler/thetaTracers ran
    # into a DomainError on (ρθ)^γ with no diagnostic in front of it, which is
    # the failure this check exists to name.
    #
    # Warming up past the hold costs a few steps of one extra solve and makes
    # the number the check reads the one the run will actually carry.
    ad_lvl_max   = MPI.Allreduce(maximum(params.mesh.ad_lvl; init=0), MPI.MAX, comm)
    Δt_warmup    = Float32(inputs[:Δt] / (2.0^ad_lvl_max))
    t0_warmup    = params.tspan[1]
    ldsgs_warmup = (params.VT == DSGS() || params.VT == DSGS_MHD() || params.VT == DSGS_SW()) &&
                   get(inputs, :lvisc, false) == true
    nstep_warmup = ldsgs_warmup ? max(1, _dsgs_hold_steps(params) + 1) : 1
    warmup_tspan = (t0_warmup, t0_warmup + nstep_warmup*Δt_warmup)
    warmup_prob  = ODEProblem{true, FullSpecialize}(rhs!, u, warmup_tspan, params)

    # Silence all log output during the warm-up step. Also silences the
    # SciMLBase "Using arrays or dicts..." warning so it doesn't appear
    # twice (warm-up + real solve).
    warmup_err = Ref{Any}(nothing)
    with_logger(NullLogger()) do
        try
            solve(warmup_prob,
                  inputs[:ode_solver], dt=Δt_warmup,
                  callback = CallbackSet(),
                  save_everystep = false,
                  save_start = false,
                  save_end = false,
                  adaptive = false)
        catch e
            warmup_err[] = (e, catch_backtrace())
        end
    end
    _warmup_failure!(warmup_err[], "precompile warm-up", rank, comm)

    # Restore u and the qnm1/qnm2 history slots so the real solve sees
    # the same initial condition the caller passed in.
    u .= u_snapshot
    params.qp.qnm1 .= qnm1_snapshot
    params.qp.qnm2 .= qnm2_snapshot
    params.dsgs_qn   .= dsgs_qn_snapshot
    params.dsgs_qnm1 .= dsgs_qnm1_snapshot
    params.dsgs_qnm2 .= dsgs_qnm2_snapshot
    foreach((a, b) -> (a .= b), params.dsgs_qhist, dsgs_qhist_snapshot)
    params.dsgs_thist[] = dsgs_thist_snapshot
    reset_shallow_water_limiter_diagnostics!(params.swe_limiter_diag;
                                              reset_step_counter=true)

    # The VTK write path is JIT-compiled on first use by the IC write in
    # time_loop! (when :lwrite_initial is true) or by the first diagnostic
    # callback (when false). No need for a separate throw-away write here.

    MPI.Barrier(comm)
    rank == 0 && @printf("%.2f s\n", (time_ns() - t0) / 1e9)

    # DynSGS: the warm-up step filled μ_dsgs_pnode with the coefficient of
    # the first step; warn now if the explicit step cannot carry it
    # (soundSpeed.jl), before the real solve dies on it.
    dsgs_first_step_check(params, inputs, params.SD)

    # restored only now: the check above has to read the coefficient the
    # warm-up produced, and that is only live once nhist is past the hold.
    params.dsgs_nhist[] = dsgs_nhist_snapshot

    # Reset JEXPRESSO_TIMER so the alloc summary table only reflects
    # steady-state allocations from the real solve. The
    # @timeit_debug compile-time gate is set at module load time in
    # src/auxiliary/timing.jl based on JEXPRESSO_ALLOC_SUMMARY - it
    # MUST happen before any rhs!-containing function is JIT-compiled
    # (calling enable_debug_timings here would be too late).
    if alloc_summary_enabled(inputs)
        TimerOutputs.reset_timer!(JEXPRESSO_TIMER)
    end
    return nothing
end

"""
    apply_modal_filter!(u, params, time)

Apply the configured modal filter to a solution state. This is shared by the
accepted-step callback. The RHS-stage path retains its existing inline call.
"""
function apply_modal_filter!(u, params, time)
    reset_filters!(params)
    if params.laguerre
        reset_laguerre_filters!(params)
        filter!(u, params, time, params.uaux, params.mesh.connijk,
                params.metrics.Je, params.SD, params.SOL_VARS_TYPE;
                connijk_lag = params.mesh.connijk_lag,
                Je_lag = params.metrics_lag.Je,
                ladapt = params.inputs[:ladapt])
    else
        filter!(u, params, time, params.uaux, params.mesh.connijk,
                params.metrics.Je, params.SD, params.SOL_VARS_TYPE;
                ladapt = params.inputs[:ladapt])
    end
    return nothing
end

# Discrete totals Σ_K Σ_ijk ω_i ω_j ω_k J q of the :conservation_slots over all elements and ranks.
function conservation_totals!(tot::Vector{Float64}, u, params)
    _conservation_sum!(tot, u, params.inputs[:conservation_slots], params.mesh.connijk, params.ω, params.metrics.Je,
                       Int(params.mesh.npoin), Int(params.mesh.nelem), Int(params.mesh.ngl))
    MPI.Allreduce!(tot, MPI.SUM, get_mpi_comm())
    return tot
end

function _conservation_sum!(tot::Vector{Float64}, u::AbstractVector{T}, slots::Vector{Int},
                            connijk::AbstractArray{<:Integer,4}, ω::AbstractVector{T}, Je::AbstractArray{T},
                            np::Int, nelem::Int, ngl::Int) where {T<:AbstractFloat}
    nj = min(size(connijk, 3), ngl); nk = min(size(connijk, 4), ngl)
    @inbounds for n in eachindex(slots)
        off = (slots[n] - 1)*np
        s = 0.0; c = 0.0                     # Neumaier-compensated sum: round-off of the sum stays O(eps)
        for ie = 1:nelem, k = 1:nk, j = 1:nj, i = 1:ngl
            x = Float64(ω[i]*(nj > 1 ? ω[j] : one(T))*(nk > 1 ? ω[k] : one(T))*Je[ie,i,j,k]*u[off + connijk[ie,i,j,k]])
            t = s + x
            c += abs(s) >= abs(x) ? (s - t) + x : (x - t) + s
            s = t
        end
        tot[n] = s + c
    end
    return tot
end

function _conservation_write(io::IOStream, t::Real, n::Integer, tot::Vector{Float64})
    @printf(io, "%.17e %d", t, n)
    for x in tot
        @printf(io, " %.17e", x)
    end
    println(io)
    flush(io)
end

# Use one RMS error for the entire solve. Shared nodes count once per rank.
function _ode_step_options(adaptive, comm)
    if !adaptive || MPI.Comm_size(comm) == 1
        return (; adaptive)
    end
    function mpi_internalnorm(u, t)
        u isa Number && return abs(u)
        sums = MPI.Allreduce([Float64(sum(abs2, u)), Float64(length(u))], +, comm)
        return sqrt(sums[1] / sums[2])
    end
    return (; adaptive, internalnorm = mpi_internalnorm)
end

function time_loop!(inputs, params, u, args...; amr_restart = inputs[:lrestart_amr])

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    step_options = _ode_step_options(inputs[:ode_adaptive_solver], comm)
    partitioned_model = args[1]
    # Optional coupled-mode positional args: args[2] = is_coupled::Bool,
    # args[3] = coupling::CouplingData. Both default to "off" when callers
    # use the historical 1-arg form (standalone non-coupled runs).
    is_coupled = length(args) >= 2 ? args[2] : false
    coupling   = length(args) >= 3 ? args[3] : nothing
    if inputs[:filter_schedule] == "accepted_step" && inputs[:backend] != CPU()
        error("accepted-step modal filtering is currently implemented for the CPU backend only.")
    end
    println_rank(" # Solving ODE  ................................ "; msg_rank = rank)

    # Install the shallow-water limiter independently of the chosen ODE
    # algorithm. Algorithms exposing a stage_limiter! hook get stage-level
    # protection; an accepted-step callback below supplies the universal
    # fallback. Sanitize the initial/restart state before the very first RHS.
    ode_alg, swe_stage_limiter_active, swe_step_limiter_active =
        configure_shallow_water_limiter(inputs[:ode_solver], inputs)
    validate_shallow_water_volume_option(inputs, params)
    if shallow_water_limiter_enabled(inputs)
        apply_shallow_water_limiter!(u, params, params.tspan[1])
        if shallow_water_limiter_diagnostic_enabled(inputs)
            # Report an invalid initial/restart state separately, rather than
            # mixing it into the first accepted timestep's stage statistics.
            report_shallow_water_limiter_diagnostics!(params, params.tspan[1])
        end
        rank == 0 && println(" # Shallow-water limiter: ",
                            inputs[:swe_limiter], " / ", inputs[:swe_limiter_schedule],
                            " (stage=", swe_stage_limiter_active,
                            ", accepted-step=", swe_step_limiter_active,
                            ", hmin=", inputs[:swe_hmin], ")")
    end
    
    # FullSpecialize: SciMLBase's default AutoSpecialize wraps rhs! in a
    # FunctionWrapper that type-erases `params` to ::Any. That defeats
    # type inference inside the entire RHS chain - every `params.field`
    # access in rhs!/_build_rhs!/inviscid_rhs_el!/viscous_rhs_el! boxes,
    # adding ~2 KiB / RK stage on this case. FullSpecialize keeps the
    # concrete params type all the way down. Paired with the typed
    # function barriers below in inviscid_rhs_el!/viscous_rhs_el!.
    prob = ODEProblem{true, FullSpecialize}(rhs!,
                      u,
                      params.tspan,
                      params);
    
    #------------------------------------------------------------------------
    # Runtime callbacks
    #------------------------------------------------------------------------
    dosetimes    = inputs[:diagnostics_at_times]
    les_stat_t   = inputs[:statistics_time]
    tstops_all   = sort(unique(vcat(collect(Float64, dosetimes), collect(Float64, les_stat_t))))
    idx_ref      = Ref{Int}(0)
    c            = Float64(0.0)
    restart_time = inputs[:restart_time]
    restart_active = Ref(true)
    if restart_time > 0
        # Land on checkpoint times even when Δt does not divide the cadence.
        first_restart = (floor(Int, params.tspan[1] / restart_time) + 1) * restart_time
        restart_times = first_restart:restart_time:params.tspan[end]
        tstops_all = sort(unique(vcat(tstops_all, collect(Float64, restart_times))))
    end
    Base.filter!(t -> params.tspan[1] <= t <= params.tspan[end], tstops_all)
    stats_online_start = get(inputs, :statistics_online_start, Inf)
    rad_time           = inputs[:radiation_time_step]
    lnew_mesh    = true   
    lwrite_time  = (inputs[:outformat] == VTK()) && (rank == 0)
    lwrite_init  = !(inputs[:lrestart] || inputs[:lrestart_vtk] || amr_restart)

    if (lwrite_time == true)
        pvd_path = joinpath(inputs[:output_dir], "simulation.pvd")
        if !lwrite_init && isfile(pvd_path)
            # VTK restart: preserve existing simulation.pvd; continue appending
        else
            init_pvd_file(pvd_path)
        end
    end

    #------------------------------------------------------------------------
    # Write the initial condition.
    #
    # This runs FIRST, before the integrator warm-up below: the warm-up
    # temporarily swaps inputs[:output_dir] to a throw-away tempdir, and the
    # IC write must never interact with that. It also doubles as the JIT
    # warm-up of the write_output/write_vtk path.
    #
    # File number: the slot of tinit in dosetimes (iter_k is always dosetimes[k],
    # which VTK restart relies on). When tinit is not in dosetimes the IC is
    # iter_0; it used to be iter_1, overwritten by the first diagnostic.
    #
    # When skipped, say so and why — never silently.
    #------------------------------------------------------------------------
    idx = something(findfirst(x -> x == inputs[:tinit], dosetimes), 0)
    if !lwrite_init
        println_rank(" # Skipping initial-condition write (restart run)"; msg_rank = rank)
    elseif get(inputs, :lwrite_initial, true) != true
        println_rank(" # Skipping initial-condition write (:lwrite_initial => false)"; msg_rank = rank)
    else
        println_rank(" # Write initial condition to ", typeof(inputs[:outformat]),
                     " in ", inputs[:output_dir], " ........."; msg_rank = rank)
        write_output(params.SD, u, params.uaux, inputs[:tinit], idx,
                     params.mesh, params.mp,
                     params.connijk_original, params.poin_in_bdy_face_original,
                     params.x_original, params.y_original, params.z_original,
                     inputs[:output_dir], inputs,
                     params.qp.qvars, params.qp.qoutvars,
                     inputs[:outformat];
                     nvar=params.qp.neqs, qexact=params.qp.qe,
                     # :lvisc is part of the test because params_setup only allocates
                     # the real npoin x neqs buffer when it is on; with a DSGS model and
                     # :lvisc => false (the natural way to run an unstabilized comparison)
                     # it is a 1x1 dummy, which the 2D PNG writer then sliced to npoin.
                     μ_dsgs_pnode = (inputs[:lvisc] == true &&
                                     (params.VT == DSGS() || params.VT == DSGS_MHD() || params.VT == DSGS_SW())) ?
                                    params.μ_dsgs_pnode : nothing,
                     schlieren = maybe_compute_schlieren(inputs, params, u),
                     Minv = params.Minv)
        if (lwrite_time == true)
            append_pvd_entry(pvd_path, inputs[:tinit], "iter_$(idx).pvtu")
        end
        println_rank(" # Write initial condition to ", typeof(inputs[:outformat]),
                     " ......... END"; msg_rank = rank)
    end

    function rad_condition(u, t, integrator)
        if (rem(t,rad_time) < 1e-3)
            return true
        else
            return false
        end
    end

    function do_radiation!(integrator)
        if (params.inputs[:RT_atmos_coupling])
            println(" doing full 3D RT solve + heat flux calculations at t=", integrator.t)
            get_RT_heat_fluxes!(params.uaux, params.qp.qe, params.mesh, params.mp, params.metrics, params.atmos_data, params, params.basis.dψ, params.basis.ψ, params.ω, PhysicalConst{TFloat}(), params.inputs)
        else
            println(" doing two stream radiation heat flux calculations at t=", integrator.t)
            compute_radiative_fluxes!(lnew_mesh, params.mesh, params.uaux, params.qp.qe, params.mp, params.phys_grid, params.inputs[:backend], params.SOL_VARS_TYPE)
        end
    end

    function restart_condition(u, t, integrator)
        if restart_active[] && restart_time > 0.0 &&
           isapprox(t, round(t / restart_time) * restart_time; atol=1e-3, rtol=0)
            return true
        else
            return false
        end
    end
    function do_restart!(integrator)
        idx         = idx_ref[]
        res_fortmat = HDF5()
        println_rank(" #  writing restart ........................", round(integrator.t,digits=2); msg_rank = rank)
        tmp_restart_path = joinpath(inputs[:output_dir],"tmp_restart")
        if (rank == 0)
            if !isdir(tmp_restart_path)
                mkpath(tmp_restart_path)
            end
        end
        MPI.Barrier(comm)
        write_output(integrator.p.SD, integrator.u, params.uaux, integrator.t, idx,
                        integrator.p.mesh, integrator.p.mp,
                        integrator.p.connijk_original, integrator.p.poin_in_bdy_face_original,
                        integrator.p.x_original, integrator.p.y_original, integrator.p.z_original,
                        tmp_restart_path, inputs,
                        integrator.p.qp.qvars,
                        integrator.p.qp.qoutvars,
                        res_fortmat;
                        nvar=integrator.p.qp.neqs, qexact=integrator.p.qp.qe)
        MPI.Barrier(comm)
        if rank == 0
            cp(tmp_restart_path, inputs[:restart_output_file_path]; force=true)
            rm(tmp_restart_path; recursive=true, force=true)
        end
        MPI.Barrier(comm)

        println_rank(" #  writing restart ........................ DONE"; msg_rank = rank)
    end


    # LES statistics callback:
    function les_stat_condition(u, t, integrator)
        # return les_stat_t ≠ 0.0 && rem(t, les_stat_t) < 1e-3
        idx  = findfirst(x -> x == t, les_stat_t)
        if idx !== nothing
            return true
        else
            return false
        end
    end
    function do_les_statistics!(integrator)
        println_rank(" # LES Statistics at t=", integrator.t; msg_rank = rank)
        les_statistics(integrator.u, integrator.p, integrator.t)
    end

    # Online statistics accumulation callback (Approach 2): fires every interval, no MPI
    stats_online_interval = Float64(get(inputs, :statistics_online_interval, inputs[:Δt]))
    online_last_t         = Ref{Float64}(-Inf)
    function les_online_condition(u, t, integrator)
        return !isnothing(integrator.p.les_stat_cache) &&
               t >= stats_online_start &&
               t - online_last_t[] >= stats_online_interval - eps(t)
    end
    function do_les_online!(integrator)
        online_last_t[] = integrator.t
        # println_rank(" # LES online accumulation at t=", integrator.t; msg_rank = rank)
        les_accumulate_online!(integrator.u, integrator.p)
    end

    
    # #------------------------------------------------------------------------
    # #  config
    # #------------------------------------------------------------------------
    ret_dosetime_ref  = Ref{Bool}(false)
    function condition(u, t, integrator)
        idx  = findfirst(x -> x == t, dosetimes)
        if idx !== nothing
            idx_ref[] = idx
            ret_dosetime_ref[] = true
        else
            ret_dosetime_ref[] = false
        end

        tol = 1e-6
        # ret_amrtime_ref = abs(mod(t, Δt_amr)) < tol
        # return (ret_dosetime_ref[] || ret_amrtime_ref[])
        return ret_dosetime_ref[]
    end
    function affect!(integrator)
        idx          = idx_ref[]
        ret_dosetime = ret_dosetime_ref[]
        if ret_dosetime == true
            println_rank(" #  t=", integrator.t; msg_rank = rank)

            #CFL
            # if inputs[:ladapt] == false

                ad_lvl_max = MPI.Allreduce(maximum(prob.p.mesh.ad_lvl; init=0), MPI.MAX, comm)
                dt         = Float32(_DT_NOW[] > 0.0 ? _DT_NOW[] : inputs[:Δt]/(2.0^(ad_lvl_max)))
                _DT_NOW[] > 0.0 && println_rank(@sprintf(" #  Δt (following CFL %.3g): %.6e", Float64(inputs[:cfl_dt]), _DT_NOW[]); msg_rank = rank)
                computeCFL(integrator.p.mesh.npoin, integrator.p.qp.neqs,
                        integrator.p.mp, integrator.p.uaux[:,end], Float32(dt),
                        integrator.p.mesh.Δeffective_s,
                        integrator,
                        integrator.p.SD; visc=inputs[:μ])
            # end
            write_output(integrator.p.SD, integrator.u, integrator.p.uaux, integrator.t, idx,
                         integrator.p.mesh, integrator.p.mp,
                         integrator.p.connijk_original, integrator.p.poin_in_bdy_face_original,
                         integrator.p.x_original, integrator.p.y_original, integrator.p.z_original,
                         inputs[:output_dir], inputs,
                         integrator.p.qp.qvars,
                         integrator.p.qp.qoutvars,
                         inputs[:outformat];
                         nvar=integrator.p.qp.neqs, qexact=integrator.p.qp.qe,
                         μ_dsgs_pnode = (inputs[:lvisc] == true &&
                                         (integrator.p.VT == DSGS() || integrator.p.VT == DSGS_MHD() || integrator.p.VT == DSGS_SW())) ?
                                        integrator.p.μ_dsgs_pnode : nothing,
                         schlieren = maybe_compute_schlieren(inputs, integrator.p, integrator.u),
                         Minv = integrator.p.Minv)
            # The DSGS viscosity panel is rendered by the 1D PNG writer
            # itself (write_output -> plot_results, fed by μ_dsgs_pnode
            # above) so that the whole output time is a single GR render:
            # a separate plot_dsgs_1d call here would either flash its own
            # gksqt window or, via the silent export path, close the GKS
            # session and with it the live plot-matrix window.
            if (lwrite_time == true)
                append_pvd_entry(pvd_path, integrator.t, "iter_$(idx).pvtu")
            end
            # Save the AMR forest checkpoint alongside the output.
            if get(inputs, :lamr, false)
                write_p4est_checkpoint(inputs[:output_dir], idx, partitioned_model)
            end
        end
    end
    #------------------------------------------------------------------------
    # POD.
    #
    # `nothing` unless the deck says :lpod => true, in which case this allocates
    # the snapshot buffers and prints what it will sample. The recorder is built
    # from what the CASE already declares — its variable names, its number of
    # space dimensions, whether it lives on a manifold — so that a problem opts
    # in with one line and supplies nothing else (src/kernel/rom/pod.jl).
    #
    # It carries its OWN sampling clock: the output cadence is chosen to keep a
    # movie small, a decomposition wants dense uniform sampling, and the two have
    # no reason to agree.
    #------------------------------------------------------------------------
    pod_rec = pod_recorder(inputs, params.mesh, inputs[:tinit], inputs[:tend];
                           verbose  = (rank == 0),
                           dt_step  = Float64(inputs[:Δt]),
                           qvars    = params.qp.qvars,
                           qoutvars = params.qp.qoutvars,
                           neqs     = params.qp.neqs,
                           nsd      = params.SD isa NSD_1D ? 1 :
                                      params.SD isa NSD_2D ? 2 : 3,
                           lshell   = get(inputs, :lspherical_shell, false) == true)
    #
    # The sampling times are added to `tstops` so that the integrator LANDS on
    # them. Without that a snapshot is taken at the first step at or after the
    # time asked for, which spreads the sample times by up to one Δt — harmless
    # for a picture, but it is exactly what splits the degenerate pairs of a
    # travelling structure, and those pairs are how such a structure is
    # recognised (problems/AdvDiff/PODbenchmark makes the point quantitatively).
    #
    if pod_rec !== nothing
        tstops_all = sort(unique(vcat(tstops_all,
                                      [pod_rec.set.tstart + k*pod_rec.dt
                                       for k = 0:pod_rec.nsnapmax-1])))
    end

    pod_condition(u, t, integrator) = pod_due(pod_rec, t, integrator.dt)
    do_pod!(integrator)             = pod_record_flat!(pod_rec, integrator.u, integrator.t, integrator.p)
    cb_pod = pod_rec === nothing ? nothing : DiscreteCallback(pod_condition, do_pod!;
                                                              save_positions = (false, false))

    cb_les_stat    = DiscreteCallback(les_stat_condition, do_les_statistics!)
    cb_les_online  = DiscreteCallback(les_online_condition, do_les_online!)

    cb_rad     = DiscreteCallback(rad_condition, do_radiation!)
    cb         = DiscreteCallback(condition, affect!)
    cb_amr     = DiscreteCallback(condition, affect!)
    cb_restart = DiscreteCallback(restart_condition, do_restart!)
    cb_swe_limiter = swe_step_limiter_active ?
        DiscreteCallback(shallow_water_step_limiter_condition,
                         shallow_water_step_limiter_affect!;
                         save_positions = (false, false)) :
        nothing

    # An accepted-step filter changes integrator.u outside the RK stages.
    # Count only in `affect!`, which runs once per accepted step; the time
    # condition prevents filtering the initial condition during callback init.
    filter_every_k = Int(get(inputs, :filter_every_k_steps, 1))
    filter_step_count = Ref(0)
    filter_step_condition(u, t, integrator) =
        t > integrator.p.tspan[1] && inputs[:lfilter] &&
        inputs[:filter_schedule] == "accepted_step"
    function filter_step_affect!(integrator)
        filter_step_count[] += 1
        if rem(filter_step_count[], filter_every_k) == 0
            apply_modal_filter!(integrator.u, integrator.p, integrator.t)
            # Invalidate FSAL and other cached derivatives after modifying u.
            u_modified!(integrator, true)
        end
        return nothing
    end
    cb_filter_step = inputs[:lfilter] && inputs[:filter_schedule] == "accepted_step" ?
        DiscreteCallback(filter_step_condition, filter_step_affect!;
                         save_positions = (false, false)) :
        nothing
    if cb_filter_step !== nothing && rank == 0
        println(" # Modal filter: accepted-step, every ", filter_every_k,
                " accepted timestep(s)")
    end
    cb_swe_limiter_diagnostic =
        shallow_water_limiter_enabled(inputs) &&
        shallow_water_limiter_diagnostic_enabled(inputs) ?
        DiscreteCallback(shallow_water_limiter_diagnostic_condition,
                         shallow_water_limiter_diagnostic_affect!;
                         save_positions = (false, false)) :
        nothing
    # Coupled-mode exchange callback: fires once per accepted timestep,
    # sends Julia's interpolated solution to Alya so its MPI.Waitall in
    # the time loop can advance. Without this Alya hangs and never
    # writes its VTS output.
    cb_coupling = is_coupled ? setup_coupling_callback(is_coupled, params, inputs) : nothing
    lrad = inputs[:RT_atmos_coupling] || inputs[:lphysics_grid]
    #------------------------------------------------------------------------
    # END runtime callbacks
    #------------------------------------------------------------------------

    #
    # Simulation
    #
    limex = false
    mass_diag = nothing
    cb_mass = nothing
    cb_min_h = nothing
    if limex
        ntime_steps = floor(Int32, inputs[:tend]/inputs[:Δt])
        
        # Basic usage
        u_final = imex_integration_simple_2d!(u, params, params.mesh.connijk, params.qp.qe, params.mesh.coords, 
                                           inputs[:Δt], ntime_steps, inputs[:lsource])
        
        # Or step-by-step
        for n = 1:ntime_steps
            imex_time_step_simple_2d!(u, params, params.mesh.connijk,  params.qp.qe,  params.mesh.coords, inputs[:Δt], inputs[:lsource])
        end
        println(" IMEX RAN IT SEEMS. IS IT CORRECT? WHO KNOWS?")
        @mystop()
    else
        ad_lvl_max = MPI.Allreduce(maximum(prob.p.mesh.ad_lvl; init=0), MPI.MAX, comm)
        dt         = Float32(inputs[:Δt]/(2.0^(ad_lvl_max)))
        # Include cb_coupling in coupled mode so Julia's per-timestep
        # send to Alya actually fires; without it Alya's MPI.Waitall
        # blocks and its VTS output never gets written.
        # :lstep_heartbeat => true prints steps 1-5, then every 100th (rank 0).
        # save_positions = (false, false): a firing must not store copies of u in sol.u.
        _step_count = Ref{Int}(0)
        function step_heartbeat_condition(u, t, integrator)
            _step_count[] += 1
            n = _step_count[]
            return n <= 5 || (n % 100 == 0)
        end
        function step_heartbeat_affect!(integrator)
            rank == 0 && (@printf(" #   step %d   t = %.6g s (%.2f %s)\n", _step_count[], integrator.t, time_unit(integrator.t)...); flush(stdout))
        end
        cb_heartbeat = get(inputs, :lstep_heartbeat, false) == true ?
            DiscreteCallback(step_heartbeat_condition, step_heartbeat_affect!; save_positions = (false, false)) :
            nothing
        # :conservation_every => n > 0: totals every n steps to <output_dir>/<:conservation_file>
        # (rank 0; conservation.dat unless the case names it).
        # The file is opened only after the warm-up step below, which calls this callback too.
        ncons    = Int(inputs[:conservation_every])
        cons_tot = zeros(Float64, length(inputs[:conservation_slots]))
        cons_io  = Ref{Union{IOStream,Nothing}}(nothing)
        function cons_affect!(integrator)
            conservation_totals!(cons_tot, integrator.u, params)
            (rank == 0 && cons_io[] !== nothing) && _conservation_write(cons_io[], integrator.t, integrator.iter, cons_tot)
        end
        cb_cons = ncons > 0 ?
            DiscreteCallback((u, t, integrator) -> integrator.iter % ncons == 0, cons_affect!; save_positions = (false, false)) :
            nothing

        # :cfl_dt => CFL > 0: a step that follows the fastest wave. Every :cfl_dt_every steps (10), and once
        # when the integration starts, Δt = CFL/r with r the largest (|u| + c_f)/Δx_i over all ranks and c_h/Δx_min
        # (cfl_rate, soundSpeed.jl), set with set_proposed_dt! on the fixed-step integrator (as Trixi.jl's
        # StepsizeCallback does): it shrinks at once and grows by at most :cfl_dt_growth (1.1) per update. The
        # DynSGS reads that step (rhs.jl, _dt_now: its history gate, stencil and stability cap). Off by default.
        cfl_target = Float64(get(inputs, :cfl_dt, 0.0))
        _DT_NOW[]  = 0.0
        cb_cfl     = nothing
        if cfl_target > 0.0
            get(inputs, :ode_adaptive_solver, false) == true &&
                error(" :cfl_dt sets the step of a fixed-step integration (:ode_adaptive_solver => false).")
            ad_lvl_cfl = MPI.Allreduce(maximum(prob.p.mesh.ad_lvl; init=0), MPI.MAX, comm)
            ad_lvl_cfl == 0 || error(" :cfl_dt is not implemented with AMR levels.")
            ncfl    = max(Int(get(inputs, :cfl_dt_every, 10)), 1)
            gcfl    = Float64(get(inputs, :cfl_dt_growth, 1.1))
            # :cfl_dt_min: a step below it means a wave no plasma of the model has (a near vacuum under a
            # strong field, or a blow-up the shrinking step only slows down): the run stops there, saying
            # where, instead of crawling on (0: never)
            dtmin   = Float64(get(inputs, :cfl_dt_min, 0.0))
            Δnode_c = Ref{Any}(nothing)
            function cfl_dt_affect!(integrator)
                Δnode_c[] === nothing && (Δnode_c[] = nodal_length_scale(integrator.p.mesh, integrator.p.SD))
                r = cfl_rate(integrator.p.mesh.npoin, integrator.p.qp.neqs, integrator.p.mp,
                             integrator.p.uaux[:,end], integrator, integrator.p.SD, Δnode_c[])
                dtn = (isfinite(r) && r > 0.0) ? cfl_target/r : Float64(inputs[:Δt])
                dto = _DT_NOW[]
                dto > 0.0 && (dtn = min(dtn, gcfl*dto))
                if dtmin > 0.0 && !(dtn >= dtmin)
                    msg = @sprintf(" # STOP at t = %.6g: the step that follows the CFL number %g is %.3e, below :cfl_dt_min = %.3e.",
                                   integrator.t, cfl_target, dtn, dtmin)
                    if positivity_is_mhd(integrator.p, Int(integrator.p.qp.neqs))
                        fn  = fastest_node_mhd(integrator.p.mesh.npoin, integrator, Δnode_c[])
                        msg *= @sprintf("\n #   The fastest wave is at (x, y) = (%.4g, %.4g), rank %d: |u| = %.4e, c_f = %.4e, ρ = %.4e, |B| = %.4e.",
                                        fn[6], fn[7], Int(fn[9]), fn[2], fn[3], fn[4], fn[5])
                    end
                    msg *= "\n #   The snapshots written so far are kept; a restart from one of them can lower :cfl_dt_min (0: no limit)."
                    println_rank(msg; msg_rank = MPI.Comm_rank(get_mpi_comm()))
                    terminate!(integrator)
                    return nothing
                end
                _DT_NOW[] = dtn
                set_proposed_dt!(integrator, dtn)
                u_modified!(integrator, false)
            end
            cb_cfl = DiscreteCallback((u, t, integrator) -> integrator.iter % ncfl == 0, cfl_dt_affect!;
                                      initialize = (c, u, t, integrator) -> cfl_dt_affect!(integrator),
                                      save_positions = (false, false))
        end

        # :dsgs_stages — the right-hand side is told where every step starts (rhs.jl,
        # _visc_lag_step!): the stage times alone do not say, since a step is shortened to land on
        # an output time. Nothing is added to the callback set unless the option is on.
        cb_visclag = nothing
        if get(inputs, :dsgs_stages, nothing) !== nothing && get(inputs, :lvisc, false) == true
            OrdinaryDiffEq.isfsal(inputs[:ode_solver]) &&
                error(" :dsgs_stages needs a Runge-Kutta scheme that evaluates the right-hand side at the start of every step (", nameof(typeof(inputs[:ode_solver])), " reuses the last stage of the step before).")
            get(inputs, :ode_adaptive_solver, false) == true &&
                error(" :dsgs_stages needs a fixed time step (:ode_adaptive_solver => false).")
            cb_visclag = DiscreteCallback((u, t, integrator) -> true,
                                          integrator -> (_visc_lag_step!(integrator.p, integrator.t); u_modified!(integrator, false));
                                          initialize = (c, u, t, integrator) -> _visc_lag_step!(integrator.p, t),
                                          save_positions = (false, false))
        end

        # DEBUG: report the MPI-global minimum of the first prognostic
        # variable after accepted timesteps.  For shallow-water cases the
        # first variable is H. Check every accepted timestep, but only print
        # when the global minimum is negative. Keep this opt-in: the MPI
        # reduction every step is intentionally an expensive debugging
        # operation.
        _min_h_step_count = Ref{Int}(0)
        _min_h_diagnostic_active = Ref{Bool}(true)
        _min_h_global = Ref{Float64}(Inf)
        _min_h_interval = max(1, Int(get(inputs, :min_h_diagnostic_interval, 1)))
        function min_h_condition(u, t, integrator)
            _min_h_diagnostic_active[] || return false
            _min_h_step_count[] += 1
            npoin = integrator.p.mesh.npoin
            local_min_h = minimum(@view integrator.u[1:npoin])
            global_min_h = MPI.Allreduce(local_min_h, MPI.MIN, comm)
            _min_h_global[] = global_min_h
            return global_min_h < zero(global_min_h) &&
                   _min_h_step_count[] % _min_h_interval == 0
        end
        function min_h_affect!(integrator)
            if rank == 0
                @printf(" #   min-H step %d   t = %.6g s (%.2f %s)   min(H) = %.16e\n",
                        _min_h_step_count[], integrator.t, time_unit(integrator.t)..., _min_h_global[])
                flush(stdout)
            end
        end
        cb_min_h = get(inputs, :lmin_h_diagnostic, false) == true ?
            DiscreteCallback(min_h_condition, min_h_affect!) :
            nothing

        # Mass-conservation writer (:lmass_diagnostic): activated right before
        # the real solve, after the integrator warm-up below.
        mass_diag = mass_diagnostic_enabled(inputs) ?
            MassDiagnostic(; interval = Int(get(inputs, :mass_diagnostic_interval, 1)),
                             lpert = (params.SOL_VARS_TYPE == PERT())) : nothing
        cb_mass = mass_diag === nothing ? nothing :
            DiscreteCallback((u, t, integrator) -> mass_diagnostic_condition(mass_diag),
                             integrator -> mass_diagnostic_affect!(mass_diag, integrator);
                             save_positions = (false, false))

        # Filter first, then apply the state limiter so diagnostics, output,
        # and coupling observe the filtered, realizable accepted solution.
        _cbs = Any[]
        cb_filter_step !== nothing && push!(_cbs, cb_filter_step)
        cb_swe_limiter !== nothing && push!(_cbs, cb_swe_limiter)
        cb_swe_limiter_diagnostic !== nothing &&
            push!(_cbs, cb_swe_limiter_diagnostic)
        append!(_cbs, (cb, cb_restart, cb_les_stat, cb_les_online))
        cb_visclag !== nothing                 && pushfirst!(_cbs, cb_visclag)
        # (first: the step that the next one takes is set before :dsgs_stages stamps its start)
        cb_cfl !== nothing                     && pushfirst!(_cbs, cb_cfl)
        cb_pod !== nothing                     && push!(_cbs, cb_pod)
        lrad                                  && push!(_cbs, cb_rad)
        is_coupled && cb_coupling !== nothing  && push!(_cbs, cb_coupling)
        cb_heartbeat !== nothing               && push!(_cbs, cb_heartbeat)
        cb_min_h !== nothing                   && push!(_cbs, cb_min_h)
        cb_mass !== nothing                    && push!(_cbs, cb_mass)
        cb_cons !== nothing                    && push!(_cbs, cb_cons)
        callbacks_main = CallbackSet(_cbs...)

        # PERF: SciML integrator warmup with the REAL callback set.
        #
        # The outer precompile_warmup_run! (called from drivers.jl) uses
        # `CallbackSet()` because it does not have access to `cb`, `cb_restart`,
        # … which are constructed inside time_loop!. That warmup pre-JITs
        # `rhs!` but the integrator's `step!` is specialised on the
        # CallbackSet *type*, and CallbackSet{Tuple{…}} ≠ CallbackSet{}, so
        # the first real `solve(…)` below was recompiling the entire
        # integrator on first hit — the user's "long wait after initial-VTK
        # END" wall.
        #
        # Run one throw-away step here with the same prob/callbacks_main type
        # the real solve uses, then snapshot/restore u and qnm1/qnm2 so the
        # production run sees the original IC. The throw-away step's
        # diagnostic-VTK output, if any, goes to a per-rank mktempdir that's
        # removed right after.
        # First scheduled output after t0, for the "next output at" line
        # printed when the warm-up below finishes.
        _t0_all     = params.tspan[1]
        _next_out_t = try
            _c = [t for t in tstops_all if t > _t0_all]
            isempty(_c) ? Float64(inputs[:tend]) : Float64(minimum(_c))
        catch
            Float64(inputs[:tend])
        end

        # Instability check that is COLLECTIVE. OrdinaryDiffEq's default
        # unstable_check is rank-local: a rank whose state goes non-finite
        # aborts its own solve (its warning silenced by the NullLogger below)
        # and proceeds to the barrier below, while every other rank keeps
        # integrating and blocks forever in the next halo exchange — the run
        # looks hung right after its last output. Every rank now reports its
        # own verdict, the failing rank says where (rank, time, node, field,
        # coordinates), and all ranks abort together.
        function mpi_unstable_check(dt_, u_, p_, t_)
            bad = !all(isfinite, u_)
            if bad
                #
                # HOW MANY, not just where. "first at node 1" on every rank
                # was read twice on the Mach-7.7 ramp as if it located the
                # failure; it does not. Local node 1 comes out of findfirst
                # whenever the whole local field is already non-finite, and
                # the low global indices in a gmsh mesh are the geometry
                # points and boundary curves, so the coordinate looks
                # meaningful — an inflow plane, an outflow plane, a block
                # junction — while carrying no information at all.
                #
                # nbad against the local total is what distinguishes the two
                # cases, so it is printed first and the coordinate is only
                # offered when it can still mean something.
                #
                nbad = count(x -> !isfinite(x), u_)
                k    = findfirst(x -> !isfinite(x), u_)
                np   = p_.mesh.npoin
                ip   = (k - 1) % np + 1
                ieq  = (k - 1) ÷ np + 1
                xs   = p_.mesh.coords[1, ip]
                ys   = p_.mesh.coords[2, ip]
                frac = 100.0*nbad/length(u_)
                print(" # rank ", rank, ": non-finite solution at t = ", t_,
                      " — ", nbad, " of ", length(u_), " local entries (",
                      round(frac, digits=1), "%)")
                if frac > 50.0
                    println("; the local field is GONE, so no node locates the"
                            * " cause — read the positivity report's GLOBAL"
                            * " first repair instead. Aborting on all ranks")
                else
                    println("; earliest local entry is field ", ieq,
                            " node ", ip, " at (x, y) = (", xs, ", ", ys,
                            "). Aborting on all ranks")
                end
                flush(stdout)
            end
            return MPI.Allreduce(bad, MPI.LOR, comm)
        end

        if precompile_warmup_enabled(inputs)
            rank == 0 && (print(YELLOW_FG(" # Integrator warm-up with real callbacks (PATIENCE: ONLY DONE ON 1st RUN!) ......... ")); flush(stdout))
            _t_wm = time_ns()
            u_snap    = copy(u)
            qnm1_snap = copy(params.qp.qnm1)
            qnm2_snap = copy(params.qp.qnm2)
            dsgs_qn_snap   = copy(params.dsgs_qn)
            dsgs_qnm1_snap = copy(params.dsgs_qnm1)
            dsgs_qnm2_snap = copy(params.dsgs_qnm2)
            dsgs_qhist_snap = [copy(a) for a in params.dsgs_qhist]
            dsgs_thist_snap = params.dsgs_thist[]
            dsgs_nhist_snap = params.dsgs_nhist[]
            # If a callback ends up actually writing during the warmup
            # (only possible for cases whose first dosetime falls inside
            # [t0, t0+Δt]), redirect that output to a per-rank tempdir.
            # When `inputs` is a NamedTuple (rare; user_inputs flag
            # :use_named_tuples) we can't mutate it — that's fine, only
            # a few cases hit the affect!() inside this single step,
            # and the temp redirect is best-effort anyway.
            warm_outdir  = mktempdir(; prefix = "jexpresso_intwarmup_")
            saved_outdir = inputs isa Dict ? inputs[:output_dir] : nothing
            inputs isa Dict && (inputs[:output_dir] = warm_outdir)
            t0_w = params.tspan[1]
            Δt_w = Float64(dt)
            # PERF: build the warmup problem with `remake(prob, …)` so it
            # has the IDENTICAL Julia type as `prob` — same `tspan`
            # container type (Vector vs Tuple was the previous mismatch),
            # same `u0` field type, same params type. SciML specialises
            # the integrator on the prob type + kwarg types, so any
            # type-level difference (even Vector vs Tuple for tspan) makes
            # the real solve recompile from scratch despite the warmup.
            warmup_prob = remake(prob; tspan = [t0_w, t0_w + Δt_w])
            # PERF: kwargs also match the real `solve(...)` exactly. The
            # only deviation is `tstops = [t0_w + Δt_w]` (just one point)
            # to keep the warmup cheap.
            warm_saveat = range(t0_w, t0_w + Δt_w, length = inputs[:ndiagnostics_outputs])
            _min_h_diagnostic_active[] = false
            restart_active[] = false
            # COUPLED RUNS: the warm-up step must not talk to Alya. Alya posts
            # exactly one receive per step of its own time loop, so an exchange
            # fired here is one message more than it will ever receive: every
            # later step then reaches Alya one step late, and the run's last
            # send has no receive at all — dropped while it is small enough to
            # go eagerly, a hang in Waitall (Alya already in its final barrier)
            # once it is not. The callback stays in the set, so the integrator
            # is still specialised on the real CallbackSet type.
            is_coupled && coupling !== nothing && (coupling.exchange_enabled = false)
            warm_err = Ref{Any}(nothing)
            with_logger(NullLogger()) do
                try
                    solve(warmup_prob,
                          ode_alg; dt = dt,
                          callback = callbacks_main,
                          tstops = [t0_w + Δt_w],
                          save_everystep = false,
                          step_options...,
                          unstable_check = mpi_unstable_check,   # same type as the real solve: no recompile
                          saveat = warm_saveat)
                catch e
                    warm_err[] = (e, catch_backtrace())
                end
            end
            _min_h_diagnostic_active[] = true
            restart_active[] = true
            _warmup_failure!(warm_err[], "integrator warm-up", rank, comm)
            is_coupled && coupling !== nothing && (coupling.exchange_enabled = true)
            u .= u_snap
            params.qp.qnm1 .= qnm1_snap
            params.qp.qnm2 .= qnm2_snap
            params.dsgs_qn   .= dsgs_qn_snap
            params.dsgs_qnm1 .= dsgs_qnm1_snap
            params.dsgs_qnm2 .= dsgs_qnm2_snap
            foreach((a, b) -> (a .= b), params.dsgs_qhist, dsgs_qhist_snap)
            params.dsgs_thist[] = dsgs_thist_snap
            params.dsgs_nhist[] = dsgs_nhist_snap
            inputs isa Dict && saved_outdir !== nothing && (inputs[:output_dir] = saved_outdir)
            try; rm(warm_outdir; recursive = true, force = true); catch; end
            # Reset the heartbeat counter so the real solve gets its
            # own first-5-steps detail (the warmup just consumed one).
            _step_count[] = 0
            # The throw-away integrator warmup must not consume a production
            # filter interval.
            filter_step_count[] = 0
            _min_h_step_count[] = 0
            reset_shallow_water_limiter_diagnostics!(params.swe_limiter_diag;
                                                      reset_step_counter=true)
            MPI.Barrier(comm)
            # Say when the warm-up is over. Without this the run prints
            # nothing between the "PATIENCE" line above and the first
            # diagnostic output — the step heartbeat is off by default — so
            # a long first step, a many-rank JIT or simply a small Δt makes a
            # perfectly healthy solve look hung.
            if rank == 0
                print(YELLOW_FG(@sprintf("DONE (%.2f s)\n", (time_ns() - _t_wm) / 1e9)))
                # State the heartbeat as it IS: the old fixed text ":lstep_heartbeat => true"
                # was read as "the heartbeat is on" by decks that had it off.
                # (:cfl_dt: the step that the warm-up's first update chose, which the run starts from)
                _dt_msg = _DT_NOW[] > 0.0 ? _DT_NOW[] : Float64(dt)
                @printf(" # Time loop running: next output at t = %.6g s (%.2f %s) (%d steps of Δt = %g%s). %s\n",
                        _next_out_t, time_unit(_next_out_t)..., max(1, ceil(Int, (_next_out_t - params.tspan[1])/_dt_msg)), _dt_msg,
                        _DT_NOW[] > 0.0 ? @sprintf(", following the CFL number %g", cfl_target) : "",
                        cb_heartbeat === nothing ?
                            "Step heartbeat OFF: nothing is printed until then (set :lstep_heartbeat => true for a line every 100 steps)" :
                            "Step heartbeat ON: a line at steps 1-5, then every 100 steps")
                flush(stdout)
            end
        end

        #
        # POD: the first snapshot, taken HERE rather than in the callback,
        # because a callback only runs after a step and the initial condition is
        # part of the sample. After the warm-up, and after a reset, because the
        # warm-up above runs a throw-away step with the REAL callback set — so
        # without the reset the first snapshot would be the warm-up's and the
        # sampling clock would already have advanced an interval.
        #
        # `pod_due` is what decides whether the initial time is sampled at all:
        # a deck whose POD window starts later than :tinit — to leave a transient
        # out of the decomposition — is not due yet and records nothing.
        #
        if pod_rec !== nothing
            pod_reset!(pod_rec)
            pod_due(pod_rec, inputs[:tinit], inputs[:Δt]) &&
                pod_record_flat!(pod_rec, u, inputs[:tinit], params)
        end

        if ncons > 0
            conservation_totals!(cons_tot, u, params)
            if rank == 0
                cname = inputs[:conservation_file] isa Function ? string(inputs[:conservation_file](inputs)) :
                                                                   string(inputs[:conservation_file])
                cons_io[] = open(joinpath(inputs[:output_dir], cname), "w")
                println(cons_io[], "# t step ", join(string.(params.qp.qvars[inputs[:conservation_slots]]), " "))
                println(cons_io[], "# totals sum_K sum_ij w_i w_j J_ij q_ij over all elements and ranks (= sum_I M_I q_I)")
                _conservation_write(cons_io[], params.tspan[1], 0, cons_tot)
            end
        end

        if alloc_summary_enabled(inputs)
            rank == 0 && println(" # Simulation timing and allocations (steady state; compile warm-up excluded):")
        end

        # Silence SciMLBase's per-call "Using arrays or dicts to store
        # parameters of different types can hurt performance" warning on
        # non-root ranks - the warning is identical from every rank so
        # printing it nparts times is pure noise.  Root rank still sees
        # the warning once, which is the right amount.
        solve_logger = rank == 0 ? current_logger() : NullLogger()

        # after the warm-up: u is the initial (or restart) state again
        mass_diag !== nothing && open_mass_diagnostic!(mass_diag, u, params, inputs, params.tspan[1])

        # The DSGS running maxima (SGS.jl, _DSGS_RUN_STATS) cover this solve
        # only: not the warm-up step, nor an earlier run of the same session.
        dsgs_run_stats_reset!()

        solution = with_logger(solve_logger) do
            solve(prob,
                  ode_alg; dt=dt,
                  #callback = CallbackSet(cb,cb_rad), tstops = dosetimes,
                  callback = callbacks_main, tstops = tstops_all,
                  save_everystep = false,
                  step_options...,
                  unstable_check = mpi_unstable_check,
                  saveat = range(inputs[:tinit],
                                 inputs[:tend],
                                 length=inputs[:ndiagnostics_outputs]))
        end
        cons_io[] === nothing || close(cons_io[])
        _DT_NOW[] = 0.0     # (:cfl_dt: a later run of the same session starts from its own Δt)

        # What DSGS did over the whole run (recorded by the DSGS_MHD kernels):
        # the largest normalized residual before the cutoff, and the largest
        # coefficient. μ = 0 with r below :dsgs_cutoff means the cutoff, not
        # the residual, kept the model off.
        if get(inputs, :lvisc, false) == true && params.VT == DSGS_MHD()
            st = dsgs_run_stats(comm)
            rank == 0 && @printf(" # DSGS over the run: max normalized residual r = %.3e (cutoff %.1e), max μ = %.3e\n",
                                 st[1], Float64(get(inputs, :dsgs_cutoff, 0.0)), st[2])
        end

        !inputs[:lamr] && mass_diag !== nothing && close_mass_diagnostic!(mass_diag)

        # One exchange per step is the whole contract with Alya, which receives
        # exactly its own step count ("Steps:" in its startup output). A
        # different number here means the two time loops disagree.
        if is_coupled && coupling !== nothing && rank == 0
            println(" # Coupling: ", coupling.nexchange, " exchanges sent to Alya")
            flush(stdout)
        end

        # End-of-simulation per-function timing & allocation summary.
        # Set ENV["JEXPRESSO_ALLOC_SUMMARY"]="1" or :lalloc_summary => true
        # to enable; see alloc_summary_enabled above for precedence.
        if rank == 0 && alloc_summary_enabled(inputs)
            println("\n # Per-function timing & allocation summary (set ENV[\"JEXPRESSO_ALLOC_SUMMARY\"]=\"0\" to disable):")
            show(stdout, JEXPRESSO_TIMER; allocations=true, sortby=:firstexec)
            println()
        end
    end
    
    #
    # THE DECOMPOSITION, once the run is over and the snapshots are all in.
    # Collective (the correlation matrix is reduced across ranks), so outside
    # any rank gate.
    #
    pod_finalize!(pod_rec, params.mesh, params.M, inputs[:output_dir]; verbose = (rank == 0))

    MPI.Barrier(comm)
    report_all_timers(params.timers)
    MPI.Barrier(comm)

    if inputs[:lamr] == true
        while solution.t[end] < inputs[:tend]
            @mpi_time prob, partitioned_model = amr_strategy!(inputs, prob.p, solution.u[end][:], solution.t[end], partitioned_model)
            ad_lvl_max = MPI.Allreduce(maximum(prob.p.mesh.ad_lvl; init=0), MPI.MAX, comm)
            dt         = Float32(inputs[:Δt]/(2.0^(ad_lvl_max)))
            println_rank(" #  dt=", dt; msg_rank = rank)
            _amr_cbs = Any[]
            cb_filter_step !== nothing && push!(_amr_cbs, cb_filter_step)
            cb_swe_limiter !== nothing && push!(_amr_cbs, cb_swe_limiter)
            cb_swe_limiter_diagnostic !== nothing &&
                push!(_amr_cbs, cb_swe_limiter_diagnostic)
            append!(_amr_cbs, (cb_amr, cb_restart))
            cb_min_h !== nothing && push!(_amr_cbs, cb_min_h)
            cb_mass !== nothing && push!(_amr_cbs, cb_mass)
            @mpi_time solution = solve(prob,
                                ode_alg; dt=Float32(dt),
                                callback = CallbackSet(_amr_cbs...),
                                tstops = dosetimes,
                                save_everystep = false,
                                step_options...,
                                saveat = []);
            MPI.Barrier(comm)
            report_all_timers(prob.p.timers)
            MPI.Barrier(comm)
        end
        mass_diag !== nothing && close_mass_diagnostic!(mass_diag)
    end

    # Finalize online statistics: single Allreduce + write output
    if stats_online_start < Inf
        les_finalize_online!(params, solution.t[end])
    end
    # Finalize Approach 1 statistics: write final time-and-space averages
    les_finalize!(params, solution.t[end])
    
    println_rank(" # Solving ODE  ................................ DONE"; msg_rank = rank)

    return solution
end
