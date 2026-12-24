#
# Comparison at equal error. Every method in :pp_methods runs the heated problem to
# :pp_tend with every time step and with the orders :pp_orders (1: backward Euler,
# 2: BDF2; the semi-implicit Euler and BDF2 steps for fft_imex), for every sample.
# The error is measured on the common evaluation points against one reference
# solution per sample, computed on a finer mesh with BDF2 and the small time step
# :pp_ref_dt (:pp_lreference with :pp_order => 2), so that it contains both the
# space and the time discretization error of the method. All steps are timed:
# setup is the time of the setups of the run (for order 2, the transform methods
# have a second one for the first step, see pp_march), steps the time of all steps. The cost of a given error follows from these
# rows by interpolation in the time step.
#
function pp_equal_error_runs(sem, inputs, nop, cases, samples, dts, nsteps, rtol, maxit, xe, ye, refdir, OUTPUT_DIR)
    orders  = Int.(get(inputs, :pp_orders, [1, 2]))
    methods = String.(get(inputs, :pp_methods, ["condensed", "fft", "fft_imex"]))
    refdt   = Float64(get(inputs, :pp_ref_dt, 2e-5))
    fname   = joinpath(OUTPUT_DIR, string("parametric_parabolic_nop", nop, "_equal_error.csv"))
    open(fname, "w") do io
        println(io, "nop,case,sample,contrast,order,dt,method,solver,rel_l2_error,max_error,setup,steps,nsteps,iterations,converged,ndof")
        for case in cases, sample in (case == "uniform" ? samples[1:1] : samples)
            file = pp_reference_file(refdir, case, sample, refdt; order = 2)
            isfile(file) || (println(" # no reference solution ", file, ": skipped"); continue)
            ref  = read!(file, zeros(length(xe), length(ye)))
            μ    = user_pp_parameters(case, sample)
            αs   = pp_diffusivity(sem.mesh, case, μ)
            list = filter(m -> m.method in methods, pp_methods(sem, inputs, case, μ, ["cholesky"], xe, ye))
            sem_method(m) = m.method in ("full", "condensed")
            setups(m, Δt, order) = order == 1 ? (m.setup(Δt), nothing) :
                                   (m.setup(2Δt/3, 2), sem_method(m) ? nothing : m.setup(Δt, 2))
            for order in orders, Δt in dts, m in list
                isinf(Δt) && continue
                if sample == samples[1]       # untimed warm-up for the JIT
                    S, S1 = setups(m, Δt, order)
                    pp_march(m, S, "heated", case, μ, Δt, min(3, nsteps(Δt)), rtol, maxit; order, S1)
                end
                GC.gc()
                t0 = time_ns()
                S, S1 = setups(m, Δt, order)
                ts = (time_ns() - t0)/1e9
                u, times, iters, ok = pp_march(m, S, "heated", case, μ, Δt, nsteps(Δt), rtol, maxit; order, S1)
                e  = m.eval(u) .- ref
                l2, linf = norm(e)/norm(ref), maximum(abs, e)/maximum(abs, ref)
                println(io, join((nop, case, sample, maximum(αs)/minimum(αs), order, Δt, m.method, m.solver, l2, linf, ts,
                                  sum(times), nsteps(Δt), sum(iters)/nsteps(Δt), ok, S.ndof), ","))
                flush(io)
                @printf(" # %-8s s%-2d order %d Δt=%-7.0e %-10s rel. L2 error %.3e  setup %8.5f s  steps %9.5f s %s\n",
                        case, sample, order, Δt, m.method, l2, ts, sum(times), ok ? "" : "NOT CONVERGED")
            end
        end
    end
    println(" # Equal-error comparison written to ", fname)
end
