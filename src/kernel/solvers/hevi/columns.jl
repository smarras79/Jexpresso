#=============================================================================
 columns.jl -- vertical column topology and the MPI redistribution that makes
 a column-local implicit solve possible under an arbitrary partition.

 THE PROBLEM
 -----------
 A HEVI split is only cheap because the implicit operator couples degrees of
 freedom exclusively within a vertical column: the Jacobian is block-banded
 per column and a direct banded LU costs nothing next to one explicit RHS.
 That argument holds only if each column lives entirely on one rank.

 Jexpresso's large LES runs do NOT satisfy that. They go through p4est
 precisely because the alternative -- reading the full 1.97M-element mesh on
 rank 0 and partitioning it in x-y with :lxy_partition -- is what ran the
 nodes out of memory. p4est orders leaves by (tree, Morton-within-tree) and
 partitions contiguous ranges of that order, so a rank's subdomain is a run
 of whole trees plus a Morton sub-cube at each end. Column locality therefore
 holds only at *tree-column* granularity, and only when the rank count
 divides the number of tree columns (see tools/pick_nranks.jl --columns).

 Rather than make HEVI conditional on a partition the production run cannot
 use, this module makes it work under any partition:

   * columns that happen to be rank-local are solved in place (fast path,
     no communication at all);
   * columns split across ranks are gathered onto an owner, solved, and
     scattered back.

 The owner is the rank holding the most levels of the column, so under a
 sensible partition the volume that actually moves is the two partial columns
 at each end of a rank's SFC range -- kilobytes, not megabytes. The report
 printed at setup states what fraction is split, so a partition that is
 accidentally terrible is visible rather than merely slow.

 HOW A COLUMN IS IDENTIFIED
 --------------------------
 By a *global structured index*, not by a floating-point hash, because two
 ranks holding the same node compute its coordinates from different elements
 and can disagree in the last bits.

   1. Every rank contributes its distinct x values; they are Allgathered and
      clustered with a tolerance into one global catalogue. Same for y. The
      clustering is deterministic given the same global multiset, so every
      rank builds a bit-identical catalogue. Column id = (ix, iy).
   2. Column bottom/top heights are reduced globally, and each node's
      normalised height (z - z_bot)/(z_top - z_bot) is clustered the same
      way into a level catalogue. Normalising rather than using z directly
      is what lets a terrain-following (warped) mesh work: the physical z of
      level k differs from column to column, the normalised height does not.

 Periodic images (x = 0 and x = xmax carry the same gip but different
 coordinates) come out as two distinct columns holding identical data. They
 are solved redundantly and give identical answers -- wasteful for the ~0.4%
 of columns on a periodic face, and not worth special-casing.
=============================================================================#

#-----------------------------------------------------------------------------
# Tracing
#
# "It hangs on the first step" is not a diagnosis: on a problem this size the
# first solve is also where Julia compiles perform_step!, the whole implicit
# chain and the integrator specialised on the real CallbackSet, which can take
# minutes and looks identical from outside. These probes make the difference
# visible in one run.
#
#     JEXPRESSO_HEVI_TRACE=1 julia --project=. ...
#
# Off by default and gated on a single Bool load, so the production path pays
# nothing. Only the first few steps are traced -- after that the interesting
# question is answered and the output would just be noise.
#-----------------------------------------------------------------------------
const HEVI_TRACE      = Ref(false)
const HEVI_TRACE_STEPS = Ref(3)
const HEVI_STEP_COUNT = Ref(0)
const _HEVI_T0        = Ref(0.0)

"""
    hevi_trace_init!(comm = nothing) -> Bool

Read `JEXPRESSO_HEVI_TRACE` and start the clock. Called once from `build_hevi`
and `build_imex3d`.

`comm` is used only to decide which rank prints the cost breakdown. Reading the
environment here rather than at module load matters under MPI: the variable has
to be set in each RANK's process, and this runs after `MPI.Init`.
"""
function hevi_trace_init!(comm = nothing)
    on(k) = lowercase(strip(get(ENV, k, "0"))) in ("1", "true", "yes", "on")
    HEVI_TRACE[] = on("JEXPRESSO_HEVI_TRACE")
    HEVI_PROF[]  = HEVI_TRACE[] || on("JEXPRESSO_HEVI_PROFILE")
    HEVI_PROF_EVERY[] = parse(Int, get(ENV, "JEXPRESSO_HEVI_PROFILE_EVERY", "50"))
    HEVI_PROF_SKIP[]  = parse(Int, get(ENV, "JEXPRESSO_HEVI_PROFILE_SKIP", "10"))
    HEVI_PROF_ALL[]   = on("JEXPRESSO_HEVI_PROFILE_ALLRANKS")
    HEVI_PROF_RANK[]  = comm === nothing ? 0 : MPI.Comm_rank(comm)
    HEVI_MONITOR[]    = on("JEXPRESSO_HEVI_MONITOR")
    HEVI_STEP_COUNT[] = 0
    hevi_profile_reset!()
    (HEVI_TRACE[] || HEVI_PROF[]) && (_HEVI_T0[] = time())
    return HEVI_TRACE[]
end

@inline function hevi_trace(msg...)
    HEVI_TRACE[] || return nothing
    Base.print("   [hevi +", lpad(string(round(time() - _HEVI_T0[]; digits = 2)), 8), " s] ",
               msg..., "\n")
    Base.flush(stdout)
    return nothing
end

#-----------------------------------------------------------------------------
# Cost breakdown
#
# The question a timing comparison actually raises is not "is HEVI slower" but
# "WHERE does a HEVI step spend its time". A step is 4 rhs! evaluations, 4
# applications of the implicit operator and 3 banded column solves; if those
# do not add up to the measured step time, the cost is somewhere else
# entirely, and no amount of tuning the column solver will touch it.
#
# So this accumulates each phase separately and, crucially, reports the GAP
# between their sum and the wall time of the step. A large gap is itself the
# finding.
#
#     JEXPRESSO_HEVI_PROFILE=1   (implied by JEXPRESSO_HEVI_TRACE=1)
#-----------------------------------------------------------------------------
mutable struct HEVIProfile
    t_fimp::Float64;  n_fimp::Int
    t_solve::Float64; n_solve::Int
    t_rhs::Float64;   n_rhs::Int
    t_refac::Float64; n_refac::Int
    t_step::Float64;  n_step::Int
    # INSIDE the stage solve, which for IMEX3D is ~90% of the step. Splitting
    # it is not curiosity: whether the Schur reduction (5 implicit fields -> 1)
    # can pay depends entirely on which of these dominates. The matvec, the
    # gather/scatter and the orthogonalisation all shrink with the field count;
    # the MPI reductions are latency and do not shrink at all. Measured on the
    # 64x64x60 deck the banded solve is only ~12% of the non-matvec cost, so
    # the answer was not guessable.
    t_mv::Float64;    n_mv::Int      # operator application inside GMRES
    t_pc::Float64;    n_pc::Int      # preconditioner: gather + gbtrs + scatter
    t_band::Float64;  n_band::Int    # ...of which the LAPACK banded solves
    t_orth::Float64;  n_orth::Int    # Gram-Schmidt: dots and axpys
    t_red::Float64;   n_red::Int     # MPI.Allreduce inside the inner products
    # The Schur reduction's own per-SOLVE cost, which the rows above cannot see
    # because it is not per-iteration: building the scalar right-hand side and
    # rebuilding the five fields from the pressure afterwards. Each costs full
    # operator applications (two and one), so on the reference form of H it is
    # not small -- measured at 1.27 s/step, 16% of the stage solve, on the
    # 20x20x80 bubble at 25 ranks, where it showed up only as the gap between
    # `sub-accounted` and the solve total.
    t_srhs::Float64;  n_srhs::Int    # schur_setup_rhs!
    t_srec::Float64;  n_srec::Int    # schur_recover!
    # The step filter, on the STATE_DEV path. There the filter runs on a device
    # state and is worth its own row: the pass is asynchronous, so it can only
    # be measured with a synchronise after it (_devprof! in ark.jl). Stays 0 on
    # the host path, which has sync points of its own and charges the filter to
    # the gap instead -- so the two never double count.
    t_filter::Float64; n_filter::Int
end
const HEVI_PROF       = Ref(false)
const HEVI_PROF_EVERY = Ref(50)
# Which rank prints the cost breakdown, and whether the others do too.
#
# The report is a TIMING SUMMARY, and on 16 ranks sixteen interleaved copies of
# an eight-line block every 50 steps is not a measurement, it is noise. Rank 0
# is representative: the work per step is identical across ranks by
# construction (same tableau, same stage count, same operator), and the pieces
# that are NOT identical -- the column gather/scatter for split columns -- are
# reported once at setup instead.
#
# Set JEXPRESSO_HEVI_PROFILE_ALLRANKS=1 to get every rank, which is what you
# want when you suspect one rank is doing more work than the others (an uneven
# column split, a straggler in the halo exchange).
const HEVI_PROF_RANK  = Ref(0)
const HEVI_PROF_ALL   = Ref(false)
# Steps skipped before accumulating. The first few steps are where Julia
# compiles the RHS chain, so counting them inflates every row -- and rhs! most
# of all, which is exactly the row the other numbers are judged against.
const HEVI_PROF_SKIP  = Ref(10)
# --- gap instrumentation (bench session): where the step time NOT spent inside
# rhs!/f_imp/column-solve goes. Filled by _ark_gap! in ark.jl under
# JEXPRESSO_HEVI_PROFILE=1; printed by hevi_profile_report! below.
const ARK_GAP_NAMES = ("filter", "f after filter (FSAL)", "stage combine axpy",
                       "monitor/tail", "wb begin", "wb stage", "wb combine/finish", "gc pause")
const ARK_GAPT = zeros(length(ARK_GAP_NAMES))
const ARK_GAPN = zeros(Int, length(ARK_GAP_NAMES))
# Positional, so it has to be kept in step with the field list above by hand --
# adding a counter and forgetting this line is a MethodError at load, which is
# how the schur setup/recover counters announced themselves.
const HEVI_PROFILE    = HEVIProfile(0.0, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 0,
                                    0.0, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 0,
                                    0.0, 0, 0.0, 0, 0.0, 0)

@inline hevi_prof_on() = HEVI_PROF[] && HEVI_STEP_COUNT[] > HEVI_PROF_SKIP[]
@inline hevi_tic() = hevi_prof_on() ? time_ns() : UInt64(0)

function hevi_profile_reset!()
    P = HEVI_PROFILE
    P.t_fimp = 0.0;  P.n_fimp = 0
    P.t_solve = 0.0; P.n_solve = 0
    P.t_rhs = 0.0;   P.n_rhs = 0
    P.t_refac = 0.0; P.n_refac = 0
    P.t_step = 0.0;  P.n_step = 0
    P.t_mv = 0.0;    P.n_mv = 0
    P.t_pc = 0.0;    P.n_pc = 0
    P.t_band = 0.0;  P.n_band = 0
    P.t_orth = 0.0;  P.n_orth = 0
    P.t_red = 0.0;   P.n_red = 0
    P.t_srhs = 0.0;  P.n_srhs = 0
    P.t_srec = 0.0;  P.n_srec = 0
    P.t_filter = 0.0; P.n_filter = 0
    fill!(ARK_GAPT, 0.0); fill!(ARK_GAPN, 0)
    return nothing
end

"""
    hevi_profile_report!()

Print the per-step cost breakdown and reset the counters.

The last two lines are the point. "accounted" is everything HEVI knows it
spent; "measured" is the wall time of the same steps. When they disagree, the
time is going somewhere outside the integrator's own work -- callbacks, saving,
allocation, GC -- and that is where to look next.
"""
function hevi_profile_report!()
    P = HEVI_PROFILE
    P.n_step == 0 && return nothing
    # Every rank still ACCUMULATES and resets, so the counters stay in step
    # across ranks and a later --allranks run measures the same window; only
    # the printing is restricted.
    if !(HEVI_PROF_ALL[] || HEVI_PROF_RANK[] == 0)
        hevi_profile_reset!()
        fill!(SCHUR_SUBT, 0.0); fill!(SCHUR_SUBN, 0); fill!(JE_MPI_WAIT, 0.0)
        return nothing
    end
    ns = P.n_step
    acc = (P.t_fimp + P.t_solve + P.t_rhs + P.t_refac + P.t_filter) / ns
    tot = P.t_step / ns
    row(name, t, n) = Base.print("   │ ", rpad(name, 16),
        lpad(string(round(n / ns; digits = 2)), 6), " /step ",
        lpad(string(round(n > 0 ? t / n : 0.0; digits = 5)), 10), " s each ",
        lpad(string(round(t / ns; digits = 4)), 9), " s/step ",
        lpad(string(round(100 * t / ns / max(tot, eps()); digits = 1)), 6), " %\n")
    Base.print("   ┌── HEVI cost breakdown over ", ns, " steps (first ",
               HEVI_PROF_SKIP[], " skipped: JIT)\n")
    row("rhs!",        P.t_rhs,   P.n_rhs)
    row("f_imp",       P.t_fimp,  P.n_fimp)
    row("column solve", P.t_solve, P.n_solve)
    row("refactorise", P.t_refac, P.n_refac)
    # Only the STATE_DEV path charges this row; the host path bills its filter
    # to the gap, so the line disappears there (n = 0) instead of printing 0.
    P.n_filter > 0 && row("filter", P.t_filter, P.n_filter)
    # The stage solve, broken out. These are INSIDE "column solve" above, so
    # they are printed indented and are NOT added to `accounted`.
    if P.n_mv > 0 || P.n_pc > 0
        Base.print("   │   -- inside the stage solve --\n")
        row("  matvec",     P.t_mv,   P.n_mv)
        row("  precond",    P.t_pc,   P.n_pc)
        row("    of which banded", P.t_band, P.n_band)
        row("  orthogonalise", P.t_orth, P.n_orth)
        row("  MPI reduce",  P.t_red,  P.n_red)
        # Only on the Schur path; the five-field solve leaves these at zero and
        # the block keeps exactly the shape it had.
        if P.n_srhs > 0 || P.n_srec > 0
            row("  schur setup",   P.t_srhs, P.n_srhs)
            row("  schur recover", P.t_srec, P.n_srec)
        end
        if any(>(0), SCHUR_SUBN)
            io = IOBuffer()
            Base.print(io, "   │   -- Schur sweeps, rank ", HEVI_PROF_RANK[], " (s/step, calls/step) --\n  ")
            for k in eachindex(SCHUR_SUBNAMES)
                SCHUR_SUBN[k] > 0 && Base.print(io, " ", SCHUR_SUBNAMES[k], " ",
                    round(SCHUR_SUBT[k] / ns; digits = 3), " (", round(SCHUR_SUBN[k] / ns; digits = 1), ")")
            end
            Base.print(io, "\n")
            Base.print(String(take!(io))); Base.flush(stdout)
            fill!(SCHUR_SUBT, 0.0); fill!(SCHUR_SUBN, 0)
        end
        sub = (P.t_mv + P.t_pc + P.t_orth + P.t_red + P.t_srhs + P.t_srec) / ns
        Base.print("   │ ", rpad("  sub-accounted", 16), " " ^ 30,
                   lpad(string(round(sub; digits = 4)), 9), " s/step  of ",
                   round(P.t_solve / ns; digits = 4), " in the solve\n")
    end
    Base.print("   │ ", rpad("accounted", 16), " " ^ 30,
               lpad(string(round(acc; digits = 4)), 9), " s/step\n")
    Base.print("   │ ", rpad("measured step", 16), " " ^ 30,
               lpad(string(round(tot; digits = 4)), 9), " s/step",
               "   gap ", round(tot - acc; digits = 4), " s\n")
    # the instrumented gap pieces (_ark_gap! in ark.jl); only printed when the
    # instrumented ark.jl is loaded and has run
    if sum(ARK_GAPN) > 0
        g = ARK_GAPT ./ ns
        Base.print("   │   -- gap breakdown (instrumented, synchronised) --\n")
        for k in eachindex(ARK_GAP_NAMES)
            ARK_GAPN[k] > 0 || continue
            Base.print("   │ ", rpad("  " * ARK_GAP_NAMES[k], 24),
                       lpad(string(round(g[k]; digits = 4)), 9), " s/step\n")
        end
        Base.print("   │ ", rpad("  sum of pieces", 24),
                   lpad(string(round(sum(g); digits = 4)), 9), " s/step\n")
    end
    # load balance: what this rank waits for in the halo exchanges and reductions
    let A = SCHUR_NC_MATS[], wa = JE_MPI_WAIT[1] / ns, ws = JE_MPI_WAIT[2] / ns, wr = P.t_red / ns
        Base.print(string("   │ [load] rank ", HEVI_PROF_RANK[],
                   A === nothing ? "" : string(": nE ", A.nE, " npoin ", A.npoin, " nc facets ", length(A.ncf),
                                                 " hanging rows ", length(A.Sh)),
                   " | wait assemble ", round(wa; digits = 3), " sendrecv ", round(ws; digits = 3),
                   " allreduce ", round(wr; digits = 3), " | busy ", round(tot - wa - ws - wr; digits = 3),
                   " of ", round(tot; digits = 3), " s/step\n"))
        Base.flush(stdout)
    end
    fill!(JE_MPI_WAIT, 0.0)
    # rhs!'s own @timeit_debug table for this window (JEXPRESSO_ALLOC_SUMMARY=1), on the
    # ranks in JEXPRESSO_TIMER_RANKS (default "0")
    if timeit_debug_enabled()
        rks = [parse(Int, x) for x in split(get(ENV, "JEXPRESSO_TIMER_RANKS", "0"), ",") if !isempty(strip(x))]
        if HEVI_PROF_RANK[] in rks
            io = IOBuffer()
            Base.print(io, "   │ [rhs timers] rank ", HEVI_PROF_RANK[], ", ", ns, " steps:\n")
            show(io, JEXPRESSO_TIMER; sortby = :time, compact = true,
                 allocations = get(ENV, "JEXPRESSO_TIMER_ALLOCS", "0") == "1")
            Base.print(io, "\n")
            Base.print(String(take!(io))); Base.flush(stdout)
        end
        TimerOutputs.reset_timer!(JEXPRESSO_TIMER)
    end
    Base.print("   └", "─" ^ 60, "\n")
    Base.flush(stdout)
    hevi_profile_reset!()
    return nothing
end

#-----------------------------------------------------------------------------
# Instability monitor
#
# "It blew up at t = 15 s" is not localising. WHERE it starts is: a mode that
# grows from the floor or the lid points at the boundary treatment, one that
# grows in the interior points at the step size, and one confined to a single
# column points at the redistribution. This reports the largest deviation from
# the reference state per implicit variable, and the height it sits at, so the
# growth has a location before it becomes a DomainError.
#
#     :hevi_monitor => true      (or JEXPRESSO_HEVI_MONITOR=1)
#-----------------------------------------------------------------------------
const HEVI_MONITOR       = Ref(false)
const HEVI_MONITOR_EVERY = Ref(50)

# Fraction of the neutral joint-stability limit a run should sit at. The limit
# itself is where |R| first exceeds 1, and AT it the scheme is exactly neutral:
# the explicit rate that goes into it is a node-spacing estimate calibrated
# against a single measured spectrum, it assumes the flow speeds at t = 0, and
# the assembly at rank-shared nodes is mildly partition-dependent -- so a few
# percent either way decides between neutral and growing. rtb_hevi shipped at
# 97% of the limit and was stable on 1 and 3 ranks and divergent on 10.
const HEVI_DT_SAFETY = Ref(0.70)

# Scratch for the single-valuedness check, built on first use because it needs
# a live operator and is only ever wanted when the monitor is on.
const _HEVI_MULT = Ref{Union{Nothing, Matrix{Float64}}}(nothing)
const _HEVI_SCR  = Ref{Union{Nothing, Matrix{Float64}}}(nothing)

"""
    hevi_single_valued_error(u, p) -> (relerr, ip_worst)

How far the implicit variables are from being single-valued at nodes that more
than one rank holds.

THE POINT OF THIS CHECK
-----------------------
Every other HEVI self-check is self-consistent: `hevi_verify_band` probes the
operator and compares against a matrix built from the same probes, and
`hevi_verify_solve` inverts the matrix it was just given. Both pass whatever
the gather election does, because both feed it a field that is single-valued
by construction. Neither can see the one failure that only exists in parallel:
the implicit stage writing *different* values into the two copies of a node
that sits on a rank interface. A continuous-Galerkin state that has gone
double-valued is not a small error -- the next explicit RHS differentiates
across the jump, and the jump grows.

The measurement needs no serial reference. `assemble_mpi!` leaves every holder
of a node with the SUM over all holders, so a field that is single-valued with
value v comes back as m*v where m is the multiplicity -- and m is measured
once by assembling a field of ones. Anything else is a genuine disagreement
between ranks, in the field's own units.

Returns the max relative disagreement over the implicit variables (already
reduced across ranks) and the local point where it occurred.
"""
function hevi_single_valued_error(u, p)

    op = p.hevi.op
    op.dss_cache === nothing && return (0.0, 0)

    npoin = Int(p.mesh.npoin)
    nimp  = op.nimp

    if _HEVI_MULT[] === nothing || size(_HEVI_MULT[]) != (npoin, nimp)
        m = ones(Float64, npoin, nimp)
        assemble_mpi!(m, op.dss_cache)
        _HEVI_MULT[] = m
        _HEVI_SCR[]  = zeros(Float64, npoin, nimp)
    end
    mult = _HEVI_MULT[]::Matrix{Float64}
    w    = _HEVI_SCR[]::Matrix{Float64}

    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            w[ip, q] = u[off + ip]
        end
    end
    assemble_mpi!(w, op.dss_cache)

    err = 0.0; ipw = 0; scl = 0.0
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            v = u[off + ip]
            scl = max(scl, abs(v))
            d = abs(w[ip, q] - mult[ip, q] * v)
            d > err && (err = d; ipw = ip)
        end
    end

    comm = p.hevi.cc.comm
    if MPI.Comm_size(comm) > 1
        err = MPI.Allreduce(err, MPI.MAX, comm)
        scl = MPI.Allreduce(scl, MPI.MAX, comm)
    end
    return (scl > 0 ? err / scl : err), ipw
end

"""
    hevi_monitor_step!(u, p)

Report max|u - qe| per implicit variable and the height where it occurs.

Printed every `HEVI_MONITOR_EVERY` steps, and immediately if any deviation is
non-finite or has grown past a plainly unphysical size -- which is the point:
the report lands BEFORE the equation of state throws, when the location still
means something.
"""
function hevi_monitor_step!(u, p)
    hevi  = p.hevi
    op    = hevi.op
    mesh  = p.mesh
    npoin = Int(mesh.npoin)
    qe    = p.qp.qe
    z     = @view mesh.coords[3, :]

    bad = false
    msg = IOBuffer()
    print(msg, "   [hevi monitor] ")
    @inbounds for (q, ieq) in enumerate(op.vars)
        off  = (ieq - 1) * npoin
        dmax = 0.0; ipmax = 1
        for ip = 1:npoin
            d = abs(u[off + ip] - qe[ip, ieq])
            (isfinite(d) && d <= dmax) && continue
            isfinite(d) || (bad = true)
            d > dmax && (dmax = d; ipmax = ip)
        end
        qref = 0.0
        for ip = 1:npoin
            qref = max(qref, abs(qe[ip, ieq]))
        end
        rel = qref > 0 ? dmax / qref : dmax
        rel > 0.5 && (bad = true)
        Base.print(msg, "eq", ieq, ": |δ|=", round(dmax; sigdigits = 3),
                   " (", round(100 * rel; sigdigits = 3), "% of qe) at z=",
                   round(z[ipmax]; digits = 1), "m   ")
    end
    # Parallel-only failure mode, invisible to every other self-check: the
    # implicit stage leaving the two copies of a rank-interface node holding
    # different values. Reported the moment it exceeds round-off, because by
    # the time it is visible in |u - qe| it has already been amplified.
    sv, ipsv = hevi_single_valued_error(u, p)
    if sv > 1.0e-12
        bad = true
        Base.print(msg, "|| CG state NOT single-valued across ranks: ",
                   round(sv; sigdigits = 3), " (rel) at z=",
                   round(z[min(max(ipsv, 1), npoin)]; digits = 1), "m ")
    end

    (bad || HEVI_STEP_COUNT[] % HEVI_MONITOR_EVERY[] == 0) &&
        (Base.println(String(take!(msg))); Base.flush(stdout))
    return bad
end

"""
    check_columnar_partition(inputs, comm, scheme)

Refuse to start unless the mesh was ACTUALLY partitioned by columns. Shared by
HEVI and IMEX3D, which are broken by the alternative in the same way.

WHY THIS IS NOT SIMPLY `inputs[:lxy_partition] == true`
-------------------------------------------------------
Because that flag is a REQUEST, not an outcome. mesh.jl only consults it when
there is no refinement:

    if ladaptive == false && linitial_refine == false      # mesh.jl
        partitioned_model = if inputs[:lxy_partition]

so a deck carrying `:linitial_refine => true` gets p4est's space-filling-curve
partition whatever the flag says. A guard that reads the flag alone therefore
passes a run that is executing on the one partition these schemes cannot
survive -- and that is not an exotic combination, it is the one a production
deck naturally reaches, because runtime refinement is precisely how the large
cases avoid reading a multi-million-element mesh on rank 0.

WHY THE SFC PARTITION IS FATAL, AND WHY IT DOES NOT LOOK IT
-----------------------------------------------------------
On that partition the assembled RHS and the mass matrix pick up DIFFERENT
ghost multiplicities at some rank-shared nodes -- measured on rtb at three
ranks, the lumped mass exactly 1.5x its serial value at 330 nodes per rank
where the assembled stiffness is 1.4965x -- so `M^-1 K` stops being skew and
the implicit operator acquires a positive real eigenvalue: +5.07e-02 relative
at four ranks, a growth rate of +3.5 1/s.

Nothing already in place catches that. `hevi_verify_band` compares the matrix
against the operator it was probed from and passes. `hevi_verify_solve`
inverts the matrix it was just handed and passes. `hevi_column_spectrum`
reports max(Re)/max|Im| = 5.07e-02, which is UNDER the 0.1 the report warns
at -- deliberately, because a few percent is expected on more than one rank.
rtb_hevi died at t ~ 12 with every self-check green. That is why this is a
hard refusal at setup and not a warning.

THE WAY OUT is to move the refinement offline: generate the refined mesh as a
single `.msh` and read it with `:linitial_refine => false` and
`:lxy_partition => true`, which costs one serial read and broadcast on rank 0
at startup. An explicit integrator is unaffected either way and keeps p4est.

`:ladapt` is refused separately by both schemes, for the stronger reason that
adaptation invalidates the column topology mid-run; it is not repeated here.
"""
function check_columnar_partition(inputs, comm, scheme::AbstractString)
    # diagnostics only: JEXPRESSO_ALLOW_SFC=1 lets a split scheme start on the p4est
    # space-filling-curve partition so the multiplicity defect can be measured
    get(ENV, "JEXPRESSO_ALLOW_SFC", "0") == "1" && return nothing
    # :algebraic needs no columns, and the operator is partition-independent once the
    # column topology only takes floor-to-lid columns as whole (A v checked equal on
    # 1/3/6 ranks of the p4est partition).
    Symbol(get(inputs, :imex_precond, :column)) === :algebraic && return nothing

    # One rank is one partition: there are no rank-shared nodes for the
    # multiplicities to disagree at, and no columns to split.
    MPI.Comm_size(comm) > 1 || return nothing

    get(inputs, :lxy_partition, true) == true ||
        error(scheme, " needs :lxy_partition => true on more than one rank; this deck ",
              "has it false, which selects the p4est space-filling-curve partition. On ",
              "that partition the assembled RHS and the mass matrix carry different ",
              "ghost multiplicities at some rank-shared nodes, the implicit operator ",
              "stops being skew, and the run grows at a few 1/s -- rtb_hevi diverges at ",
              "t ~ 12 with every self-check still passing. Remove :lxy_partition from ",
              "the deck (", scheme, " defaults it to true) or set it true. A fully ",
              "explicit run is unaffected and keeps p4est.")

    # The flag is true, but does the mesh code look at it?
    get(inputs, :linitial_refine, false) == true &&
        error(scheme, " cannot run with :linitial_refine => true on more than one rank, ",
              "even though :lxy_partition is set. mesh.jl consults :lxy_partition ONLY ",
              "when :linitial_refine and :ladapt are both false, so with refinement on ",
              "the decomposition comes from p4est's space-filling curve regardless of ",
              "the flag -- and that is the partition on which the assembled RHS and the ",
              "mass matrix carry different ghost multiplicities, the implicit operator ",
              "acquires a positive real eigenvalue (+5.07e-02 relative at four ranks, ",
              "+3.5 1/s), and the run diverges slowly with every self-check still ",
              "passing. Refine the mesh OFFLINE instead: write the refined grid as a ",
              "single .msh, point :gmsh_filename at it, and set :linitial_refine => ",
              "false with :lxy_partition => true. That trades runtime refinement for ",
              "one serial read and broadcast on rank 0 at startup. A fully explicit ",
              "integrator is unaffected and keeps the p4est path.")

    return nothing
end

"""
    ColumnTopology

The rank-local view of the global column structure.

  `nlev`      levels per column, uniform and global
  `ncol`      number of columns this rank touches at all
  `gcol`      `gcol[icol]` -> global column id
  `node`      `node[lev, icol]` -> local point index, or 0 where this rank
              does not hold that level
  `nheld`     `nheld[icol]` -> number of levels held locally
  `ncolg`     total number of global columns
  `nsplit`    number of local columns this rank holds only part of
"""
# Static non-conforming AMR (:imex_allow_static_amr): tolerate coincident nodes in
# build_column_topology and find the floor/lid wall nodes by z, not by column level.
const HEVI_RELAXED_TOPOLOGY = Ref(false)

struct ColumnTopology
    nlev::Int
    ncol::Int
    ncolg::Int
    gcol::Vector{Int}
    node::Matrix{Int}
    nheld::Vector{Int}
    nsplit::Int
end

#-----------------------------------------------------------------------------
# Global coordinate catalogues
#-----------------------------------------------------------------------------

"""
    _local_distinct(v, tol) -> Vector{Float64}

Sorted distinct values of `v`, merging anything closer together than `tol`.
"""
function _local_distinct(v::AbstractVector, tol::Real)
    s = sort!(collect(Float64, v))
    isempty(s) && return Float64[]
    out = Float64[s[1]]
    @inbounds for x in s
        if x - out[end] > tol
            push!(out, x)
        end
    end
    return out
end

"""
    global_catalogue(localvals, comm, tol; label, maxsize) -> Vector{Float64}

Build the globally-agreed sorted catalogue of distinct values.

Every rank contributes its own distinct values, they are Allgathered, and the
union is clustered once more with the same tolerance. Because the clustering
runs on the same global multiset with the same rule on every rank, the
resulting catalogue is bit-identical everywhere -- which is the whole point:
a column index derived from it is a genuine global identifier, not a
per-rank guess.

`maxsize` guards against being handed an unstructured mesh, where the number
of distinct horizontal positions is O(npoin) and this whole scheme is
inapplicable. Hitting it is a hard error with an explanation, not a silent
degradation.
"""
function global_catalogue(localvals::AbstractVector, comm, tol::Real;
                          label::AbstractString = "coordinate",
                          maxsize::Int = 100_000)

    loc = _local_distinct(localvals, tol)
    n   = length(loc)

    if MPI.Comm_size(comm) == 1
        cat = loc
    else
        counts = MPI.Allgather(Int32(n), comm)
        total  = sum(Int, counts)
        total > maxsize * MPI.Comm_size(comm) &&
            error("HEVI: rank-local distinct $label count is unmanageably large ($total). ",
                  "The column solver needs a vertically extruded mesh.")
        allv = Vector{Float64}(undef, total)
        MPI.Allgatherv!(loc, MPI.VBuffer(allv, counts), comm)
        cat = _local_distinct(allv, tol)
    end

    length(cat) > maxsize &&
        error("HEVI: found $(length(cat)) distinct $label values, more than the $maxsize limit. ",
              "This mesh does not look like a vertical extrusion of a horizontal grid; ",
              "the column-based implicit solver cannot be used on it.")
    return cat
end

"""
    catalogue_index(cat, x) -> Int

Index of the catalogue entry nearest to `x`. Binary search; `cat` is sorted.
"""
function catalogue_index(cat::Vector{Float64}, x::Real)
    i = searchsortedfirst(cat, x)
    i <= 1            && return 1
    i > length(cat)   && return length(cat)
    return (x - cat[i-1]) <= (cat[i] - x) ? i - 1 : i
end

#-----------------------------------------------------------------------------
# Topology construction
#-----------------------------------------------------------------------------

"""
    build_column_topology(mesh, comm; rtol = 1.0e-6) -> ColumnTopology

Group every local node into a (global column, level) slot.

`rtol` is relative to the domain extent and only has to separate genuinely
distinct grid positions from round-off between two ranks' evaluations of the
same node -- the gap between real neighbours is ~1e-3 of the extent, the
disagreement between ranks is ~1e-15, so anything in between works.
"""
function build_column_topology(mesh, comm; rtol::Real = 1.0e-6)

    npoin  = Int(mesh.npoin)
    coords = mesh.coords
    x = @view coords[1, 1:npoin]
    y = @view coords[2, 1:npoin]
    z = @view coords[3, 1:npoin]

    Lx = max(Float64(mesh.xmax - mesh.xmin), eps())
    Ly = max(Float64(mesh.ymax - mesh.ymin), eps())
    tolx = rtol * Lx
    toly = rtol * Ly

    xcat = global_catalogue(x, comm, tolx; label = "x")
    _amrt!("        columns: x catalogue")
    ycat = global_catalogue(y, comm, toly; label = "y")
    _amrt!("        columns: x/y catalogues")
    nx, ny = length(xcat), length(ycat)
    ncolg  = nx * ny

    # Global column id of every local node.
    gcol_of = Vector{Int}(undef, npoin)
    @inbounds for ip = 1:npoin
        ix = catalogue_index(xcat, x[ip])
        iy = catalogue_index(ycat, y[ip])
        gcol_of[ip] = (iy - 1) * nx + ix
    end

    # Column bottom and top, globally. A rank that holds only the upper part
    # of a column does not know its own column's ground level; the reduction
    # is what makes the normalised height below agree across the split.
    BIG  = 1.0e30
    zbot = fill( BIG, ncolg)
    ztop = fill(-BIG, ncolg)
    @inbounds for ip = 1:npoin
        c = gcol_of[ip]
        zz = z[ip]
        zz < zbot[c] && (zbot[c] = zz)
        zz > ztop[c] && (ztop[c] = zz)
    end
    if MPI.Comm_size(comm) > 1
        MPI.Allreduce!(zbot, MPI.MIN, comm)
        MPI.Allreduce!(ztop, MPI.MAX, comm)
    end

    # Local columns, in ascending global id so the ordering is reproducible.
    present = sort!(unique(gcol_of))
    ncol    = length(present)
    slot    = Dict{Int,Int}(g => i for (i, g) in enumerate(present))

    # Level of a node within its column. If every column is held WHOLE by one
    # rank (:lxy_partition), the level is simply the node's rank in z within
    # its column -- exact for any vertical extrusion, however the terrain warp
    # relaxes with height. Otherwise fall back to a global catalogue of the
    # normalised height (z - zbot)/(ztop - zbot), which lines up between
    # columns only when the warp is linear in the computational coordinate.
    members = [Int[] for _ = 1:ncol]
    @inbounds for ip = 1:npoin
        push!(members[slot[gcol_of[ip]]], ip)
    end
    nloc_max = isempty(members) ? 0 : maximum(length, members)
    nlev_g   = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(nloc_max, MPI.MAX, comm) : nloc_max
    # "Whole" must also mean floor-to-lid: on a p4est partition that cuts the mesh
    # into horizontal slabs every rank holds the SAME number of levels per column, and
    # without the extent test the slab's own bottom and top became levels 1 and nlev
    # -- i.e. the floor and lid -- so the operator put free-slip walls on the rank
    # boundaries (A v off by 99% next to them on 3 and 6 ranks, 10x2 GIGALES mesh).
    ztolw    = rtol * max(Float64(mesh.zmax - mesh.zmin), eps())
    spans(m) = begin
        c = gcol_of[m[1]]
        zl, zh = extrema(@view z[m])
        abs(zl - zbot[c]) <= ztolw && abs(zh - ztop[c]) <= ztolw
    end
    whole    = all(m -> length(m) == nlev_g && spans(m), members)
    whole    = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(Int(whole), MPI.MIN, comm) == 1 : whole

    if whole
        nlev = nlev_g
        node = zeros(Int, nlev, ncol)
        @inbounds for ic = 1:ncol
            m = members[ic]
            node[:, ic] .= m[sortperm(@view z[m])]
        end
    else
        ζ = Vector{Float64}(undef, npoin)
        @inbounds for ip = 1:npoin
            c = gcol_of[ip]
            span = ztop[c] - zbot[c]
            ζ[ip] = span > 0 ? (z[ip] - zbot[c]) / span : 0.0
        end
        _amrt!("        columns: column members, extents")
        ζcat = global_catalogue(ζ, comm, rtol; label = "normalised height")
        _amrt!("        columns: height catalogue")
        nlev = length(ζcat)

        node = zeros(Int, nlev, ncol)
        nskip = 0
        @inbounds for ip = 1:npoin
            ic = slot[gcol_of[ip]]
            il = catalogue_index(ζcat, ζ[ip])
            if node[il, ic] != 0 && node[il, ic] != ip
                # Static AMR (:imex_allow_static_amr): a hanging node can sit exactly on a
                # node of the coarse neighbour. Keep the first; the column operator then
                # ignores that coupling, which only makes the preconditioner approximate.
                if HEVI_RELAXED_TOPOLOGY[]
                    nskip += 1
                    continue
                end
                error("HEVI: two distinct local nodes ($(node[il,ic]) and $ip) landed in the same ",
                      "(column $(present[ic]), level $il) slot. The mesh is not a clean vertical ",
                      "extrusion, or rtol=$rtol is too coarse for its horizontal spacing.")
            end
            node[il, ic] = ip
        end
    end

    if HEVI_RELAXED_TOPOLOGY[] && !whole && MPI.Comm_rank(comm) == 0
        println(" # relaxed column topology (static AMR): ", nskip, " coincident node(s) left out of the columns")
    end
    nheld  = [count(!iszero, @view node[:, ic]) for ic = 1:ncol]
    nsplit = count(<(nlev), nheld)

    return ColumnTopology(nlev, ncol, ncolg, present, node, nheld, nsplit)
end

#-----------------------------------------------------------------------------
# Ownership and the gather/scatter plan
#-----------------------------------------------------------------------------

"""
    assign_column_owners(topo, comm) -> (owner::Vector{Int}, own::Vector{Int})

Decide which rank solves each column, and list the ones this rank owns.

The owner is the rank holding the most levels; ties go to the lowest rank, so
the assignment is deterministic and independent of message arrival order.
Both criteria ride in a single global MAX-reduction over one integer per
column: `nheld * nranks + (nranks - 1 - rank)` is monotone in `nheld` first
and in `-rank` second.

`owner` is indexed by global column id and is meaningful for every column,
not just local ones. `own` lists the global ids this rank owns.
"""
function assign_column_owners(topo::ColumnTopology, comm)

    rank   = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)

    score = zeros(Int, topo.ncolg)
    @inbounds for ic = 1:topo.ncol
        score[topo.gcol[ic]] = topo.nheld[ic] * nranks + (nranks - 1 - rank)
    end
    nranks > 1 && MPI.Allreduce!(score, MPI.MAX, comm)

    owner = Vector{Int}(undef, topo.ncolg)
    @inbounds for g = 1:topo.ncolg
        owner[g] = score[g] == 0 ? -1 : (nranks - 1 - (score[g] % nranks))
    end

    own = [g for g = 1:topo.ncolg if owner[g] == rank]
    return owner, own
end

"""
    ColumnComm

Everything needed to move the implicit variables between their home ranks and
the ranks that own the columns, and back.

The owner-side working array `X` is `(nimp*nlev, nown)` with the row index
running variables-fastest, `(il-1)*nimp + m`. That is exactly the ordering
that makes the vertical coupling banded with half-width `nimp*ngl - 1`, and
it makes `view(X, :, ic)` a contiguous vector -- the right-hand side LAPACK's
banded solver wants, with no copy.

Four index lists drive the two directions:

  gather  `g_send_ip[k]`   local points whose values are sent to `g_ranks[k]`
          `g_recv_slot[k]` owner-side slots filled from `g_ranks_in[k]`
  scatter `s_send_slot[k]` owner-side slots sent back to `s_ranks[k]`
          `s_recv_ip[k]`   local points written from `s_ranks_in[k]`

plus `self_*` for the part that never leaves the rank. The gather side is
*elected*: exactly one holder (the lowest-ranked one) contributes each node,
so the assembled column is bit-reproducible rather than depending on which
message landed last.
"""
struct ColumnComm
    comm::MPI.Comm
    rank::Int
    nimp::Int
    nlev::Int
    nown::Int
    X::Matrix{Float64}

    g_ranks::Vector{Int};    g_send_ip::Vector{Vector{Int}};    g_send_buf::Vector{Vector{Float64}}
    g_ranks_in::Vector{Int}; g_recv_slot::Vector{Vector{Int}};  g_recv_buf::Vector{Vector{Float64}}

    s_ranks::Vector{Int};    s_send_slot::Vector{Vector{Int}};  s_send_buf::Vector{Vector{Float64}}
    s_ranks_in::Vector{Int}; s_recv_ip::Vector{Vector{Int}};    s_recv_buf::Vector{Vector{Float64}}

    self_gather_ip::Vector{Int};  self_gather_slot::Vector{Int}
    self_scatter_ip::Vector{Int}; self_scatter_slot::Vector{Int}

    # column-local metadata, owner side
    own_gcol::Vector{Int}
    nsplit_global::Int
    nmoved_global::Int
end

# Slot index used by the gather/scatter plans. `Xf`, a reshape of X to
# (nimp, nlev*nown), addresses one node as Xf[m, slot]; the same memory is
# X[(il-1)*nimp + m, ic].
@inline _xslot(nlev, il, ic) = (ic - 1) * nlev + il

"""
    build_column_comm(topo, owner, own, comm, nimp) -> ColumnComm

Build the gather/scatter plan. One setup-time exchange of index lists; after
that every solve is two rounds of point-to-point messages with preallocated
buffers and no allocation.
"""
function build_column_comm(topo::ColumnTopology, owner::Vector{Int}, own::Vector{Int},
                           comm, nimp::Int)

    rank   = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)
    nlev   = topo.nlev
    nown   = length(own)
    own_slot = Dict{Int,Int}(g => i for (i, g) in enumerate(own))

    #--- What this rank holds, sorted by destination owner --------------------
    # Report format is a flat [gcol, lev, gcol, lev, ...] Int vector.
    report   = [Int[] for _ = 1:nranks]
    report_ip = [Int[] for _ = 1:nranks]
    self_ip   = Int[];  self_slot = Int[]

    @inbounds for ic = 1:topo.ncol
        g = topo.gcol[ic]
        o = owner[g]
        for il = 1:nlev
            ip = topo.node[il, ic]
            ip == 0 && continue
            if o == rank
                push!(self_ip, ip)
                push!(self_slot, _xslot(nlev, il, own_slot[g]))
            else
                push!(report[o+1], g, il)
                push!(report_ip[o+1], ip)
            end
        end
    end

    #--- Exchange the reports -------------------------------------------------
    send_sizes = Int32[length(report[r]) for r = 1:nranks]
    recv_sizes = MPI.Alltoall(MPI.UBuffer(send_sizes, 1), comm)
    recv = [Vector{Int}(undef, Int(recv_sizes[r])) for r = 1:nranks]

    reqs = MPI.Request[]
    for r = 0:nranks-1
        send_sizes[r+1] > 0 && push!(reqs, MPI.Isend(report[r+1], r, 11, comm))
        recv_sizes[r+1] > 0 && push!(reqs, MPI.Irecv!(recv[r+1], r, 11, comm))
    end
    !isempty(reqs) && MPI.Waitall(reqs)

    #--- Election: lowest-ranked holder contributes each (column, level) ------
    # Candidates are every reporting rank plus this rank's own copies.
    elected = Dict{Int,Int}()          # X-slot -> winning rank
    for r = 0:nranks-1
        v = recv[r+1]
        @inbounds for e = 1:2:length(v)
            g, il = v[e], v[e+1]
            s = _xslot(nlev, il, own_slot[g])
            w = get(elected, s, typemax(Int))
            r < w && (elected[s] = r)
        end
    end
    @inbounds for (k, s) in enumerate(self_slot)
        w = get(elected, s, typemax(Int))
        rank < w && (elected[s] = rank)
    end

    #--- Owner-side lists -----------------------------------------------------
    g_ranks_in = Int[];  g_recv_slot = Vector{Int}[]
    s_ranks    = Int[];  s_send_slot = Vector{Int}[]
    for r = 0:nranks-1
        v = recv[r+1]
        isempty(v) && continue
        take = Int[]; give = Int[]
        @inbounds for e = 1:2:length(v)
            g, il = v[e], v[e+1]
            s = _xslot(nlev, il, own_slot[g])
            push!(give, s)                    # everything reported goes back
            elected[s] == r && push!(take, s) # only the elected one comes in
        end
        if !isempty(take)
            push!(g_ranks_in, r); push!(g_recv_slot, take)
        end
        push!(s_ranks, r); push!(s_send_slot, give)
    end

    # The owner's own copies: it contributes only the elected ones, but it
    # writes back every one it holds.
    self_gather_ip = Int[];  self_gather_slot = Int[]
    @inbounds for (k, s) in enumerate(self_slot)
        if elected[s] == rank
            push!(self_gather_ip, self_ip[k]); push!(self_gather_slot, s)
        end
    end

    #--- Home-side lists ------------------------------------------------------
    # Symmetric to the owner side: this rank must be told, per destination,
    # which of its reported entries it actually has to send. The owner knows
    # the election result; rather than a second exchange, each rank recomputes
    # it -- it cannot, because election needs the global holder set. So the
    # owner replies with a per-entry take/skip mask.
    mask_send = [Int8[] for _ = 1:nranks]
    for (k, r) in enumerate(s_ranks)
        v = recv[r+1]
        m = Vector{Int8}(undef, length(v) >> 1)
        @inbounds for e = 1:2:length(v)
            g, il = v[e], v[e+1]
            s = _xslot(nlev, il, own_slot[g])
            m[(e+1) >> 1] = elected[s] == r ? Int8(1) : Int8(0)
        end
        mask_send[r+1] = m
    end
    mask_recv = [Vector{Int8}(undef, length(report_ip[r])) for r = 1:nranks]
    reqs2 = MPI.Request[]
    for r = 0:nranks-1
        !isempty(mask_send[r+1]) && push!(reqs2, MPI.Isend(mask_send[r+1], r, 12, comm))
        !isempty(mask_recv[r+1]) && push!(reqs2, MPI.Irecv!(mask_recv[r+1], r, 12, comm))
    end
    !isempty(reqs2) && MPI.Waitall(reqs2)

    g_ranks = Int[]; g_send_ip = Vector{Int}[]
    s_ranks_in = Int[]; s_recv_ip = Vector{Int}[]
    for r = 0:nranks-1
        ips = report_ip[r+1]
        isempty(ips) && continue
        push!(s_ranks_in, r); push!(s_recv_ip, copy(ips))   # all of them come back
        m = mask_recv[r+1]
        sel = [ips[k] for k = 1:length(ips) if m[k] == 1]
        if !isempty(sel)
            push!(g_ranks, r); push!(g_send_ip, sel)
        end
    end

    # Every (owned column, level) slot must have exactly one elected
    # contributor, or the gather would leave stale values in X and the
    # implicit solve would quietly use them. On a conforming vertical
    # extrusion this is guaranteed; the check is here because the failure is
    # otherwise silent and would look like a bad implicit operator.
    covered = length(self_gather_ip) + sum(length, g_recv_slot; init = 0)
    covered == nown * nlev ||
        error("HEVI: the gather plan covers $covered of the $(nown*nlev) (column, level) ",
              "slots this rank owns. Some level of some column is held by no rank at all, ",
              "which means the mesh is not a conforming vertical extrusion of its ",
              "horizontal grid.")

    mkbuf(lists) = [Vector{Float64}(undef, nimp * length(l)) for l in lists]

    nmoved = sum(length, g_send_ip; init = 0)
    nsplit_g = nranks > 1 ? MPI.Allreduce(topo.nsplit, MPI.SUM, comm) : topo.nsplit
    nmoved_g = nranks > 1 ? MPI.Allreduce(nmoved,      MPI.SUM, comm) : nmoved

    return ColumnComm(comm, rank, nimp, nlev, nown,
                      zeros(Float64, nimp * nlev, nown),
                      g_ranks, g_send_ip, mkbuf(g_send_ip),
                      g_ranks_in, g_recv_slot, mkbuf(g_recv_slot),
                      s_ranks, s_send_slot, mkbuf(s_send_slot),
                      s_ranks_in, s_recv_ip, mkbuf(s_recv_ip),
                      self_gather_ip, self_gather_slot,
                      self_ip, self_slot,
                      copy(own), nsplit_g, nmoved_g)
end

#-----------------------------------------------------------------------------
# Runtime data movement
#-----------------------------------------------------------------------------

"""
    column_gather!(cc, field, vars)

Fill `cc.X` from `field[ip, vars[m]]`, moving whatever is not rank-local.

`field` is any `npoin x ncols` array (u reshaped, an RHS, a state deviation);
`vars` selects which of its columns are the implicit variables.
"""
function column_gather!(cc::ColumnComm, field::AbstractMatrix, vars)

    nimp = cc.nimp
    X    = cc.X
    Xf   = reshape(X, nimp, cc.nlev * cc.nown)

    @inbounds for (k, ips) in enumerate(cc.g_send_ip)
        buf = cc.g_send_buf[k]
        for (e, ip) in enumerate(ips), m = 1:nimp
            buf[(e-1)*nimp + m] = field[ip, vars[m]]
        end
    end

    reqs = MPI.Request[]
    for (k, r) in enumerate(cc.g_ranks)
        push!(reqs, MPI.Isend(cc.g_send_buf[k], r, 21, cc.comm))
    end
    for (k, r) in enumerate(cc.g_ranks_in)
        push!(reqs, MPI.Irecv!(cc.g_recv_buf[k], r, 21, cc.comm))
    end

    # Local part overlaps with the messages in flight.
    @inbounds for (e, ip) in enumerate(cc.self_gather_ip)
        s = cc.self_gather_slot[e]
        for m = 1:nimp
            Xf[m, s] = field[ip, vars[m]]
        end
    end

    !isempty(reqs) && MPI.Waitall(reqs)

    @inbounds for (k, slots) in enumerate(cc.g_recv_slot)
        buf = cc.g_recv_buf[k]
        for (e, s) in enumerate(slots), m = 1:nimp
            Xf[m, s] = buf[(e-1)*nimp + m]
        end
    end
    return nothing
end

"""
    column_scatter!(cc, field, vars)

Write `cc.X` back into `field[ip, vars[m]]` on every rank that holds the node,
including the duplicated copies at rank interfaces -- which is what keeps the
continuous-Galerkin solution single-valued after the implicit stage.
"""
function column_scatter!(cc::ColumnComm, field::AbstractMatrix, vars)

    nimp = cc.nimp
    Xf   = reshape(cc.X, nimp, cc.nlev * cc.nown)

    @inbounds for (k, slots) in enumerate(cc.s_send_slot)
        buf = cc.s_send_buf[k]
        for (e, s) in enumerate(slots), m = 1:nimp
            buf[(e-1)*nimp + m] = Xf[m, s]
        end
    end

    reqs = MPI.Request[]
    for (k, r) in enumerate(cc.s_ranks)
        push!(reqs, MPI.Isend(cc.s_send_buf[k], r, 22, cc.comm))
    end
    for (k, r) in enumerate(cc.s_ranks_in)
        push!(reqs, MPI.Irecv!(cc.s_recv_buf[k], r, 22, cc.comm))
    end

    @inbounds for (e, ip) in enumerate(cc.self_scatter_ip)
        s = cc.self_scatter_slot[e]
        for m = 1:nimp
            field[ip, vars[m]] = Xf[m, s]
        end
    end

    !isempty(reqs) && MPI.Waitall(reqs)

    @inbounds for (k, ips) in enumerate(cc.s_recv_ip)
        buf = cc.s_recv_buf[k]
        for (e, ip) in enumerate(ips), m = 1:nimp
            field[ip, vars[m]] = buf[(e-1)*nimp + m]
        end
    end
    return nothing
end
