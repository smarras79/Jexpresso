#=============================================================================
 imex3d.jl -- a fully three-dimensional implicit-explicit (IMEX) time
 integrator: the complete linear acoustic-gravity subsystem is implicit, in
 all three directions, and everything else stays explicit.

 WHERE THIS SITS RELATIVE TO HEVI
 --------------------------------
 HEVI (hevi.jl) takes the VERTICAL acoustic terms implicitly. That removes one
 term from the explicit eigenvalue budget, so its gain is bounded by the grid's
 acoustic anisotropy -- on the LESICP2 target mesh about 0.9x on Δt, recovered
 to roughly 1.0-1.35x in wall-clock only through the cheaper step, and nothing
 at all on an isotropic mesh. The README in this directory names the two ways
 past that ceiling: acoustic substepping (substep.jl), and

     "a 3D implicit acoustic solve. Removes the constraint entirely, at the
      cost of a global elliptic solve per stage."

 This file is that. The step size stops being limited by sound in ANY
 direction and becomes limited by advection, which on an atmospheric mesh is
 slower by 1/Mach -- so the STEP grows by a factor of 20 to 30 rather than 2.
 Whether the WALL-CLOCK follows is a separate question with a different answer;
 see THE COST below, and do not assume it.

 WHAT IS IMPLICIT
 ----------------
 Exactly the operator acoustic.jl already builds and verifies:

     d(dρ)/dt   = -∇·(dρu, dρv, dρw)
     d(dρu)/dt  = -d/dx [ β · dρθ ]
     d(dρv)/dt  = -d/dy [ β · dρθ ]
     d(dρw)/dt  = -d/dz [ β · dρθ ]  -  g · dρ
     d(dρθ)/dt  = -∇·(θ̄ dρu, θ̄ dρv, θ̄ dρw)

 linearised about the reference state, acting on `u - qe`, with `β = c²/θ`.
 All five equations are implicit, because the horizontal pressure gradient and
 the horizontal mass flux live in the two HEVI leaves out. Advection stays
 explicit in every direction; so do the SGS closure, the sources, the sponge,
 the wall model and the boundary conditions, because `f_exp` is computed as
 `rhs!(u) - f_imp(u)` rather than re-derived.

 THE COST -- WHICH IS REAL, AND MEASURED
 ---------------------------------------
 `I - γΔt A` is no longer block-banded per column, so there is no direct
 factorisation and no "factorise once" -- every stage is a Krylov solve over
 the whole distributed domain. That is the entire price of the scheme, and it
 comes down to one number: the iteration count.

 The preconditioner is what keeps that number small, and it was already
 sitting next to this file. HEVI's `I - γΔt A_vertical` is exactly a
 line-relaxation smoother in the vertical -- the direction in which an
 atmospheric mesh is stiffest -- it is already factorised once per γΔt, and
 applying it is two triangular solves per column. What is left for the Krylov
 iteration is the horizontal acoustic coupling. This is the arrangement the
 HEVI README anticipated: "the column solver built here is exactly the
 line-relaxation smoother such a preconditioner wants in the vertical".

 Measured on two meshes over an 8x range of Δt, the result is

     iterations  ~  25 * CFL_h ,      CFL_h = γΔt * c / h_x

 -- the HORIZONTAL acoustic Courant number, independent of h_z. That is the
 preconditioner working exactly as designed, and it is also the bill. It is
 LINEAR in Δt, because the operator is skew and the spectrum of I - γΔt A is a
 line segment of that length; so the cost of a step grows with Δt and the cost
 per unit SIMULATED time approaches a floor rather than falling. Past the point
 where the four rhs! evaluations stop dominating, a larger Δt buys nothing.

 THAT LAW IS THE COLD-START ONE, and it is the right number to quote for the
 preconditioner because it depends on nothing but the operator's spectrum. The
 RUNNING cost is lower: `:imex_warm_start` (on by default) begins each stage
 solve from the previous stage's answer, and since consecutive stages differ by
 O(dt*f) while the right-hand side is the whole deviation u - qe, the iteration
 starts several orders down. Linear convergence turns those orders directly
 into iterations not taken -- measured end to end through the ARK stepper, 5.0
 iterations/solve against 21.7 cold, with the two states agreeing to 1.3e-10.
 The setup report prints the cold number (reproducible, comparable between
 decks); :imex_monitor prints the running one.

 BE CLEAR-EYED ABOUT WHAT THAT MEANS. One Krylov iteration measures 3.74x one
 HEVI vertical-operator application, which on the rtb_hevi case is about 1.8
 full rhs! evaluations. On a case whose rhs! is cheap -- rtb_imex's is a bare
 inviscid RHS -- this scheme removes the acoustic step-size restriction
 completely and is still SLOWER in wall-clock than either HEVI or the explicit
 scheme. It wins when rhs! is expensive relative to the linear acoustic
 operator, which is a property of the case and not of this file. README_IMEX3D.md
 states the break-even as an inequality; JEXPRESSO_HEVI_PROFILE=1 measures the
 two sides of it for any deck.

 WHY ARS343, WHEN HEVI REFUSES IT
 --------------------------------
 Not an oversight in either place -- see `ark_wedge_amplification`. HEVI
 splits the acoustics between the halves, so two INDEPENDENT wavenumbers load
 `zE` and `zI` and the whole rectangle is reachable; ARS343 amplifies over
 most of it. Here the acoustics are entirely implicit, the explicit half sees
 only advection, and one wavenumber sets both -- so the reachable set is the
 wedge `zE <= mach·zI`, on which ARS343 is neutral out to `zE = 2.83` --
 which is its full explicit imaginary radius, i.e. the acoustics cost it
 nothing -- against ARS443's 1.57 and ARS232's 1.15. The setup report measures
 this for the deck's own mesh and Δt rather than quoting it, and
 test/imex3d/test_wedge_stability.jl recomputes the table above.
=============================================================================#

#-----------------------------------------------------------------------------
# Monitoring
#-----------------------------------------------------------------------------
const IMEX_MONITOR       = Ref(false)
const IMEX_MONITOR_EVERY = Ref(50)

"""
    IMEX3DPrecond

The preconditioner: HEVI's vertically-implicit operator, factorised once per
γΔt into one banded LU per column.

`pvars` IS NOT ALWAYS ALL FIVE EQUATIONS, and that is the point. On a mesh
whose ζ lines are vertical the vertical operator's ρu and ρv rows are exactly
the identity — `dζ/dx` and `dζ/dy` vanish, so no horizontal momentum enters the
ζ flux divergence — and inverting them is inverting `I`. Preconditioning only
`(ρ, ρw, ρθ)` and leaving the horizontal momenta alone is therefore not an
approximation there; it is the same operator with the trivial rows dropped.

It is worth doing because the banded solve is one of the two costs per Krylov
iteration and it scales as `n·(kl+ku) ∝ nvar²`: three equations instead of five
is `(3/5)² = 0.36` of the arithmetic, `0.36` of the factor storage, and `3/5` of
the bytes moved by the gather/scatter for split columns.

On a terrain-following mesh those rows are not the identity, `hevi_choose_vars`
says so, and `pvars` widens to all five.

`opv` is a SEPARATE operator object from the 3D one even though the two share
their coefficients, because each carries its own element-loop scratch and the
stage solve applies both, interleaved, many times per step.
"""
struct IMEX3DPrecond{OPT}
    opv::OPT
    cc::ColumnComm
    fac::ColumnFactorization
    topo::ColumnTopology
    # Which columns of the packed 5-wide field this preconditions. The
    # remaining ones get the identity, which is what they deserve.
    pvars::Vector{Int}
end

"""
    imex3d_precond!(V, pc, params, gdt) -> V

Apply `(I - γΔt A_vertical)^-1` in place to a packed `npoin x 5` deviation
field.

Refactorises if γΔt has moved, for the same reason `hevi_column_solve!` does:
OrdinaryDiffEq shortens the step that lands on a `tstop` and Jexpresso passes
every diagnostic time as one. Solving with a stale factorisation would not be
wrong here -- a preconditioner is allowed to be approximate -- but it would
quietly cost iterations, which is the one currency this scheme runs on.
"""
function imex3d_precond!(V::AbstractMatrix, pc::IMEX3DPrecond, params, gdt::Real)

    fac = pc.fac
    if abs(fac.gdt[] - Float64(gdt)) > 1.0e-14 * max(abs(gdt), 1.0)
        hevi_trace("    IMEX: refactorising the column preconditioner: gdt ",
                   fac.gdt[], " -> ", Float64(gdt))
        _t = hevi_tic()
        refactorize!(fac, params, pc.opv, pc.cc, pc.topo, gdt)
        if hevi_prof_on()
            HEVI_PROFILE.t_refac += (time_ns() - _t) * 1e-9; HEVI_PROFILE.n_refac += 1
        end
    end

    # `pvars` selects which columns of the packed 5-wide field take part;
    # column_gather!/scatter! index `vars[m]` for m = 1:cc.nimp, so a
    # non-contiguous set like (1, 4, 5) works directly and the untouched
    # columns keep their values -- i.e. the identity on ρu and ρv.
    _tpc = hevi_tic()
    column_gather!(pc.cc, V, pc.pvars)
    _tb = hevi_tic()
    @inbounds for ic = 1:pc.cc.nown
        LAPACK.gbtrs!('N', fac.kl, fac.ku, fac.n, fac.AB[ic], fac.ipiv[ic],
                      view(pc.cc.X, :, ic))
    end
    if hevi_prof_on()
        HEVI_PROFILE.t_band += (time_ns() - _tb) * 1e-9; HEVI_PROFILE.n_band += 1
    end
    column_scatter!(pc.cc, V, pc.pvars)
    if hevi_prof_on()
        HEVI_PROFILE.t_pc += (time_ns() - _tpc) * 1e-9; HEVI_PROFILE.n_pc += 1
    end
    return V
end

#-----------------------------------------------------------------------------
# The generic preconditioner interface (precond_api.jl), for the built-in
# five-field column solve. Both stage solves reach EVERY preconditioner through
# these -- the two shipped here and anything a deck supplies via
# `:imex_precond => :custom` -- so there is one call path and no branch on
# which kind is in use.
#-----------------------------------------------------------------------------
imex_precond_apply!(pc::IMEX3DPrecond, V::AbstractMatrix, params, gdt::Real) =
    imex3d_precond!(V, pc, params, gdt)

imex_precond_describe(pc::IMEX3DPrecond) =
    string("HEVI column solve on ", pc.pvars, ", banded LU per column",
           length(pc.pvars) == 3 ?
             " (the omitted rows are exactly the identity here)" : "")

"""
    IMEX3DCache

Everything the 3D IMEX stage solve needs, assembled once at setup and reached
from `params.imex` by the integrator.

`fimp!` and `solve!` are the two hooks `IMEX_ARK` calls, and they carry the
same signatures HEVI's do -- which is why one stepper drives both.
"""
struct IMEX3DCache{OPT, PCT, SCT, F1, F2}
    topo::ColumnTopology
    op::OPT                     # the full 3D acoustic operator
    pc::PCT                     # IMEX3DPrecond, or nothing
    # The scalar Schur path (`:imex_schur`), or nothing. When it is present
    # `solve!` is imex3d_solve_schur! and `ws`/`B`/`X` below are still used --
    # B and X are the five-field right-hand side and answer either way, and only
    # the linear algebra between them changes. `ws` is then the UNUSED five-field
    # workspace; the scalar one lives in here. See schur_stage.jl.
    schur::SCT
    ws::GMRESWorkspace
    B::Matrix{Float64}          # packed right-hand side  (npoin x 5)
    X::Matrix{Float64}          # packed solution         (npoin x 5)
    fimp!::F1
    solve!::F2
    tableau::Symbol
    gdt::Float64
    linearization::Symbol
    update_freq::Int
    # Start each stage solve from the previous one's answer rather than from
    # zero (`:imex_warm_start`). See gmres_solve! for the measurement; the
    # short version is that consecutive ARK stages differ by O(Δt·f) while the
    # right-hand side is the whole deviation `u - qe`, so the guess arrives
    # nearly four orders down and this operator's LINEAR convergence turns
    # those orders directly into iterations not taken.
    warm_start::Bool
    comm::MPI.Comm
end

"""
    imex3d_fimp!(du, u, p, t)

The `f_imp` hook: the full 3D acoustic operator applied to `u - qe`, written
into the flat `du` layout. Zero in every equation beyond the fifth, which is
what leaves moisture and tracers entirely to the explicit half.
"""
imex3d_fimp!(du, u, p, t) = hevi_fast_rhs!(du, u, p, p.imex.op)

"""
    imex3d_solve!(dst, src, params, gdt) -> dst

The stage solve: `dst = qe + (I - γΔt A)^-1 (src - qe)`, by right-
preconditioned GMRES over the whole distributed domain.

EVERY RANK RUNS THE SAME NUMBER OF ITERATIONS. The iteration is driven
entirely by quantities that come out of `MPI.Allreduce`, and MPI guarantees
every process the identical result of a reduction, so the loop conditions are
bit-identical across ranks. That is not a nicety: the operator contains
`assemble_mpi!`, so a rank that decided to stop one iteration early would
leave the others blocked inside a halo exchange forever. Anything added to
this loop that branches on a rank-local quantity reintroduces that deadlock.
"""
function imex3d_solve!(dst, src, params, gdt::Real)

    imex  = params.imex
    op    = imex.op
    ws    = imex.ws
    pc    = imex.pc
    npoin = Int(params.mesh.npoin)
    qe    = params.qp.qe
    g     = Float64(gdt)

    B = imex.B
    X = imex.X
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            B[ip, q] = src[off + ip] - qe[ip, ieq]
        end
    end

    # Closures over concretely-typed locals: the bodies are ordinary calls into
    # functions that specialise on their arguments, so the per-solve closure
    # construction is four allocations a step and nothing inside the Arnoldi
    # loop is dynamic.
    matvec! = let params = params, op = op, g = g
        (W, V) -> begin
            hevi_apply_A!(W, V, params, op)
            @inbounds @. W = V - g * W
            return W
        end
    end
    precon! = pc === nothing ? (Z -> Z) :
              let pc = pc, params = params, g = g
                  Z -> imex_precond_apply!(pc, Z, params, g)
              end

    hevi_trace("    IMEX: entering GMRES, gdt=", g)
    iters, rel, converged = gmres_solve!(X, B, ws, matvec!, precon!;
                                         warm = imex.warm_start)
    hevi_trace("    IMEX: GMRES done in ", iters, " iterations, rel. residual ", rel)

    if !converged
        # Not fatal, and deliberately so: one loose stage solve degrades the
        # order of the step, it does not corrupt the state, and a run that is
        # 200 steps from a diagnostic dump is better finished than aborted.
        # But it IS reported every time it happens on rank 0, because a stage
        # solve that stops converging is the one failure mode of this scheme
        # that has no other symptom until the step size looks mysteriously
        # limited.
        if MPI.Comm_rank(imex.comm) == 0
            @warn string("IMEX3D: the stage solve did not reach its tolerance -- ",
                         iters, " iterations left a relative residual of ", rel,
                         " against :imex_rtol = ", ws.rtol, ". Raise :imex_maxiter, ",
                         "raise :imex_restart, or lower Δt.") maxlog = 20
        end
    end

    dst === src || copyto!(dst, src)
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            dst[off + ip] = X[ip, q] + qe[ip, ieq]
        end
    end

    if IMEX_MONITOR[] && ws.nsolve % IMEX_MONITOR_EVERY[] == 0 &&
       MPI.Comm_rank(imex.comm) == 0
        @printf(" [imex] %d solves, %.1f Krylov iterations each on average; last %d at %.2e, worst %.2e\n",
                ws.nsolve, ws.niter / max(ws.nsolve, 1), ws.last_iters,
                ws.last_relres, ws.worst_relres)
        flush(stdout)
    end
    return dst
end

"""
    imex3d_enabled(inputs) -> Bool

True when the deck asks for a fully 3D IMEX run, either by naming an
`IMEX_ARK` integrator or by setting `:limex`.
"""
function imex3d_enabled(inputs)
    get(inputs, :limex, false) == true && return true
    return haskey(inputs, :ode_solver) && inputs[:ode_solver] isa IMEX_ARK
end

"""
    imex_lateral_walls(params, mode) -> (wallx, wally)

Per-node free-slip flags for the lateral boundaries, where the implicit
horizontal mass flux has to vanish.

`mode`:

  `:auto`  use the deck's own boundary faces if the mesh carries them, and
           fall back to the domain bounding box if it does not (which is the
           case for the standalone test fixture). The default.
  `:bc`    boundary faces only; an error if they are not there.
  `:box`   bounding box only.
  `:none`  no lateral walls -- what a laterally periodic case wants, and what
           it gets automatically under `:bc`, since a periodic face is not a
           boundary face.

THE `:bc` PATH IS THE PRINCIPLED ONE. It walks exactly the faces that
`apply_boundary_conditions_dirichlet!` walks, skipping the same `periodic*`
tags it skips, and reads the same face normals -- so the implicit operator's
idea of where a wall is cannot drift from the one `rhs!` enforces. Deriving it
from the bounding box instead would call a periodic pair a wall, and mark
nodes on an open lateral boundary as reflecting.
"""
function imex_lateral_walls(params, mode::Symbol)

    mesh  = params.mesh
    npoin = Int(mesh.npoin)
    wx = falses(npoin)
    wy = falses(npoin)
    mode === :none && return (wx, wy, :none)

    mode in (:auto, :bc, :box, :none) ||
        error("IMEX3D: :imex_lateral_walls must be :auto, :bc, :box or :none; got $mode.")

    have_faces = hasproperty(mesh, :poin_in_bdy_face) && hasproperty(mesh, :bdy_face_type) &&
                 hasproperty(mesh, :nfaces_bdy) &&
                 hasproperty(params.metrics, :nx) && hasproperty(params.metrics, :ny)

    if (mode === :bc || mode === :auto) && have_faces
        met = params.metrics
        ngl = Int(mesh.ngl)
        @inbounds for iface = 1:Int(mesh.nfaces_bdy)
            tag = String(mesh.bdy_face_type[iface])
            startswith(tag, "periodic") && continue
            for j = 1:ngl, i = 1:ngl
                ip = Int(mesh.poin_in_bdy_face[iface, i, j])
                (ip < 1 || ip > npoin) && continue
                # 0.5 rather than a tolerance around 1: on a face that is not
                # axis-aligned the normal is shared between components, and
                # the component that dominates is the flux that has to go.
                abs(met.nx[iface, i, j]) > 0.5 && (wx[ip] = true)
                abs(met.ny[iface, i, j]) > 0.5 && (wy[ip] = true)
            end
        end
        return (wx, wy, :bc)
    end

    mode === :bc && error("IMEX3D: :imex_lateral_walls => :bc, but this mesh carries no ",
                          "boundary-face table (poin_in_bdy_face / bdy_face_type) or the ",
                          "metrics carry no face normals. Use :box or :none.")

    # Bounding box. mesh.xmin/xmax are already MPI-reduced over the whole mesh,
    # so this is the same set of nodes on every rank.
    tol = 1.0e-6 * max(mesh.xmax - mesh.xmin, mesh.ymax - mesh.ymin, eps())
    @inbounds for ip = 1:npoin
        x = mesh.coords[1, ip]; y = mesh.coords[2, ip]
        (abs(x - mesh.xmin) < tol || abs(x - mesh.xmax) < tol) && (wx[ip] = true)
        (abs(y - mesh.ymin) < tol || abs(y - mesh.ymax) < tol) && (wy[ip] = true)
    end
    return (wx, wy, :box)
end

"""
    imex_single_valued_error(V, op, comm) -> Float64

How far a packed field is from being single-valued at nodes more than one rank
holds, relative to its own size.

The stage solve is where this can go wrong and nowhere else can see it: every
other self-check here feeds the machinery a field that is single-valued by
construction. A continuous-Galerkin state that has gone double-valued is not a
small error -- the next explicit RHS differentiates across the jump.

Same measurement as `hevi_single_valued_error`, on the packed layout: assemble
a field of ones to get the multiplicity, assemble the field, and compare
against multiplicity times the local value.
"""
function imex_single_valued_error(V::AbstractMatrix, op, comm::MPI.Comm)

    op.dss_cache === nothing && return 0.0
    npoin, nimp = size(V)

    m = ones(Float64, npoin, nimp)
    assemble_mpi!(m, op.dss_cache)
    w = copy(V)
    assemble_mpi!(w, op.dss_cache)

    err = 0.0; scl = 0.0
    @inbounds for q = 1:nimp, ip = 1:npoin
        scl = max(scl, abs(V[ip, q]))
        err = max(err, abs(w[ip, q] - m[ip, q] * V[ip, q]))
    end
    if MPI.Comm_size(comm) > 1
        err = MPI.Allreduce(err, MPI.MAX, comm)
        scl = MPI.Allreduce(scl, MPI.MAX, comm)
    end
    return scl > 0 ? err / scl : err
end

"""
    imex_verify_solve(params, imex, gdt) -> (rel2, relinf, conc, iters, converged, sv)

Solve `(I - γΔt A) x = b` for a deterministic, DSS-consistent `b` and measure
what came back:

  `relres`  the residual `‖b - (x - γΔt A x)‖ / ‖b‖`, computed by APPLYING the
            operator to the answer rather than by trusting the number GMRES
            reported. The two differ if the Arnoldi recursion has drifted, and
            it is the applied one that the time integrator will feel.
  `iters`   Krylov iterations. This is the cost of the scheme; the setup
            report prints it because on a mesh where the preconditioner is
            weak it is the number that decides whether the run is affordable,
            and it is available here for one solve's worth of work.
  `sv`      how single-valued the answer is across ranks.

`b` is built from the GLOBAL point id, so it takes the same value on every
rank holding a shared node. A field of `rand()` would not, and the check would
fail for a reason that has nothing to do with the code under test.
"""
function imex_verify_solve(params, imex::IMEX3DCache, gdt::Real)

    npoin = Int(params.mesh.npoin)
    op    = imex.op
    nimp  = op.nimp
    gip   = params.mesh.ip2gip
    g     = Float64(gdt)

    B = zeros(Float64, npoin, nimp)
    @inbounds for q = 1:nimp, ip = 1:npoin
        B[ip, q] = sinpi(1.0e-3 * (Float64(gip[ip]) + 53.0 * q))
    end

    X = zeros(Float64, npoin, nimp)
    matvec! = let params = params, op = op, g = g
        (W, V) -> begin
            hevi_apply_A!(W, V, params, op)
            @inbounds @. W = V - g * W
            return W
        end
    end
    precon! = imex.pc === nothing ? (Z -> Z) :
              let pc = imex.pc, params = params, g = g
                  Z -> imex_precond_apply!(pc, Z, params, g)
              end

    iters, _, converged = gmres_solve!(X, B, imex.ws, matvec!, precon!)

    R = similar(X)
    matvec!(R, X)
    D = R .- B

    # TWO NORMS, AND THE 2-NORM IS THE ONE THAT DECIDES.
    #
    # GMRES minimises the 2-norm; this used to check the INFINITY norm against a
    # fixed 1e-6. Those differ by up to sqrt(N), so the check was mesh-size
    # dependent and got stricter the bigger the problem. On the 64x64x60 mesh
    # (15.9M points x 5 implicit fields = 79.6M dof) a solve converged to the
    # requested 2-norm rtol = 1e-8 still leaves
    #
    #     ||b||_2 = sqrt(N/2) = 6308,  so  ||r||_2 <= 6.3e-05
    #     ||r||_inf <= ||r||_2 = 6.3e-05,  against ||b||_inf = 1
    #
    # -- i.e. an inf-norm relative residual of up to 6e-5 is CORRECT there, and
    # the check failed at 2.6e-5. The same solve on the coarse 10x1x60 mesh
    # gives 3.5e-6 and passed, which is why this never showed up until the
    # production mesh. Measure what the solver optimises, with the same
    # distributed inner product it uses.
    inner = imex.ws.inner
    b2 = dnorm(inner, B)
    d2 = dnorm(inner, D)          # one collective, reused for `rms` below
    rel2 = b2 > 0 ? d2 / b2 : d2

    # The inf-norm is kept as a DIAGNOSTIC, not a criterion: a residual whose
    # worst node is far above its own RMS is localised, which points at one bad
    # node (a rank interface, a boundary column) rather than at an iteration
    # that merely stopped early. The two failures need different fixes and the
    # single number could not tell them apart.
    err = 0.0; scl = 0.0
    @inbounds for q = 1:nimp, ip = 1:npoin
        err = max(err, abs(D[ip, q]))
        scl = max(scl, abs(B[ip, q]))
    end
    ndof = Float64(nimp) * sum(inner.w)
    if MPI.Comm_size(imex.comm) > 1
        err  = MPI.Allreduce(err,  MPI.MAX, imex.comm)
        scl  = MPI.Allreduce(scl,  MPI.MAX, imex.comm)
        ndof = MPI.Allreduce(ndof, MPI.SUM, imex.comm)
    end
    relinf = scl > 0 ? err / scl : err
    # how many times the residual's own RMS the worst single node is; ~1-10 for
    # a spread-out residual, orders more for a localised one
    rms   = ndof > 0 ? d2 / sqrt(ndof) : 0.0
    conc  = rms > 0 ? err / rms : 0.0

    sv = imex_single_valued_error(X, op, imex.comm)
    return (rel2 = rel2, relinf = relinf, conc = conc, iters = iters,
            converged = converged, sv = sv)
end

"""
    imex_verify_wellbalanced(params, imex) -> Float64

`max |f_imp(qe)|`, which must be **exactly** zero.

The operator acts on `u - qe`, so this is zero by construction rather than
small -- which is the point of testing it. The reference state is an exact
steady state of the implicit half, whatever discrete hydrostatic imbalance the
case carries stays entirely inside the explicit part, and no amount of moving
terms between the halves can create or destroy balance. A non-zero here means
the packing has drifted from `qe`, not that the physics is off.
"""
function imex_verify_wellbalanced(params, imex::IMEX3DCache)
    npoin = Int(params.mesh.npoin)
    neqs  = Int(params.neqs)
    qe    = params.qp.qe
    u  = zeros(Float64, npoin * neqs)
    du = zeros(Float64, npoin * neqs)
    @inbounds for ieq = 1:neqs, ip = 1:npoin
        u[(ieq - 1) * npoin + ip] = qe[ip, ieq]
    end
    # Through the operator directly, not through `imex.fimp!`: this runs at
    # setup, and `params.imex` -- which the hook dereferences -- does not exist
    # until params_setup merges this cache in on return.
    hevi_fast_rhs!(du, u, params, imex.op)
    m = maximum(abs, du; init = 0.0)
    return MPI.Comm_size(imex.comm) > 1 ? MPI.Allreduce(m, MPI.MAX, imex.comm) : m
end

"""
    imex3d_rates(params, u, spec, umax_deck) -> NamedTuple

The eigenvalue magnitudes (1/s) the wedge stability analysis needs, on this
mesh and this state.

  `rate_exp`  what stays explicit: advection in all three directions plus the
              diffusive terms.
  `rate_imp`  what the implicit half takes: the acoustics, all three
              directions.
  `mach`      `|v|/c`, the wedge's opening.

THE SPECTRAL CORRECTION. `cfl_limits` reports node-spacing limits, and the
spectral radius of an SEM derivative grows like `N²/h`, not like `1/h_min`.
`spec` carries the ONE place that ratio is measured rather than estimated --
the assembled column operator's spectrum against `c/Δz_min` -- so `κ` is taken
from there and applied to the first-derivative terms (advection, acoustics)
and squared for the second-derivative ones (diffusion). It is a property of
the polynomial order, not of the direction, which is what makes reusing it
legitimate.

THE ONE INPUT THAT IS NOT MEASURABLE AT SETUP. Under HEVI the explicit half is
dominated by horizontal SOUND, which is a property of the mesh and the base
state and is therefore known at `t = 0`. Here it is dominated by ADVECTION,
which at `t = 0` on a bubble or a spin-up case is zero and which grows to
whatever the flow reaches. Estimating Δt from the initial state would say any
step is safe. So `umax_deck` (`:imex_umax`) is the deck's statement of the
largest flow speed it expects, and it is used when it exceeds the measured
one. The report says which of the two it used.
"""
function imex3d_rates(params, u, spec, umax_deck::Float64; vdiff_implicit::Bool = false)

    L = cfl_limits(params, u)
    _r(dt) = (isfinite(dt) && dt > 0 && dt < 1.0e29) ? 1.0 / dt : 0.0

    κ = (isfinite(spec[1]) && isfinite(spec[3]) && spec[3] > 0) ? spec[1] / spec[3] : 1.0

    # Advection at the speed the run will actually reach, not the one it starts
    # at. Rebuilt from the node spacings rather than taken from dt_advective_*,
    # because those are Inf on a state at rest and carry no scale to raise.
    uref = max(L.umax, L.wmax, umax_deck)
    rate_adv = uref * (_r(L.hmin_x) + _r(L.hmin_y) + _r(L.hmin_z))

    # :implicit_vdiff has already put d/dz(mu d/dz) into the column
    # preconditioner AND into the operator, so it is no longer explicit.
    # Charging it here refuses a Δt the scheme can actually take -- and on a
    # z-refined LES mesh it is the LARGEST of the three by two orders, because
    # 2nu/h^2 goes as 1/h^2 and h_z is the small one.
    rate_visc = _r(L.dt_viscous_x) + _r(L.dt_viscous_y) +
                (vdiff_implicit ? 0.0 : _r(L.dt_viscous_z))

    rate_exp = κ * rate_adv + κ * κ * rate_visc
    rate_imp = κ * (_r(L.dt_acoustic_x) + _r(L.dt_acoustic_y) + _r(L.dt_acoustic_z))

    cref = L.cmax > 0 ? L.cmax : sqrt(1.4 * 287.0 * 300.0)
    mach = uref / cref

    return (rate_exp = rate_exp, rate_imp = rate_imp, mach = mach,
            rate_adv = κ * rate_adv, rate_visc = κ * κ * rate_visc,
            uref = uref, umeasured = max(L.umax, L.wmax), cmax = cref, kappa = κ,
            limits = L)
end

"""
    ark_refresh_fluxes!(params, imex, u)

`:RSF`: keep the PRESSURE coefficients (beta, gammarho, gq) at the reference state and
take the FLUX coefficients -- what the linearised mass flux carries into E and rho*qt,
thetabar = hl and qtbar = qt -- from the current state; thetap = thetabar + gammarho/beta
and the advective-row gradients follow.

Why: in saturated air the EOS partials move far from an unsaturated reference (beta
halves, gq grows 4-5x, gammarho changes sign) while c^2 barely does. The explicit
remainder J - A then holds both a scalar -> momentum part (d beta, d gq) and a momentum
-> scalar part (d hl, d qt), and the two close into an EXPLICIT wave with
c_E^2 ~ d beta d hl + d gq d qt: 43 m/s in a qn = 2.7 g/kg updraft whose qt is 40% above
the reference, CFL 3.0 at dt 2 on 36 m (ARS343: 2.83) -- the t = 3032 level-2 blow-up.
With the fluxes from the state the momentum -> scalar part vanishes, E^2 = 0, and no
explicit wave is left (local Fourier analysis: stable at dt 2 at every node). Pointwise
and EOS-free, unlike :PS, whose finite-difference partials are noisy across the
saturation kink.
"""
function ark_refresh_fluxes!(params, imex::IMEX3DCache, u)
    op = imex.op; npoin = Int(params.mesh.npoin)
    lqt = 6 in op.vars && length(op.qtbar) == npoin
    lqp = 7 in op.vars && length(op.qpbar) == npoin
    @inbounds for ip = 1:npoin
        ρ = u[ip]
        (ρ > 0 && isfinite(ρ)) || continue
        hl = u[4 * npoin + ip] / ρ
        isfinite(hl) || continue
        op.thetabar[ip] = hl
        op.thetap[ip]   = hl + op.gammarho[ip] / op.beta[ip]
        lqt && (op.qtbar[ip] = max(u[5 * npoin + ip], 0.0) / ρ)
        lqp && (op.qpbar[ip] = max(u[6 * npoin + ip], 0.0) / ρ)
    end
    op.theta_advective && hevi_fill_gradthetabar!(op, params)
    isdefined(@__MODULE__, :FIMP_COEF_GEN) && (FIMP_COEF_GEN[] += 1)   # f_imp device cache
    return nothing
end

"""
    ark_relinearize!(params, imex, u)

The `:PS` linearisation for the 3D IMEX: refresh `β` and `θ̄` from the current
solution on BOTH operators -- the 3D one that is applied and the vertical one
that preconditions it -- and refactorise the preconditioner.

Refreshing only the 3D operator would leave the preconditioner approximating
an operator that no longer exists, which costs iterations rather than
correctness and is exactly the sort of drift that shows up as "the scheme got
slower and nobody changed anything".
"""
function ark_relinearize!(params, imex::IMEX3DCache, u)

    npoin = Int(params.mesh.npoin)

    op = imex.op
    # θ or energy coefficients from the current state (hevi_fill_coeffs!). A
    # broken node keeps its previous coefficients; that beats writing a NaN
    # into the operator and losing the error message.
    hevi_fill_coeffs!(op.beta, op.gammarho, op.thetabar, op.thetap, u, npoin, op.eos;
                      gq = 6 in op.vars ? op.gq : nothing, qtbar = 6 in op.vars ? op.qtbar : nothing,
                      gp = 7 in op.vars ? op.gp : nothing, qpbar = 7 in op.vars ? op.qpbar : nothing)

    # The eddy viscosity moves far more than beta and thetabar do -- from its
    # molecular floor to tens of m^2/s as the boundary layer spins up -- so on
    # a diffusion-carrying operator this refresh is the point of :PS, not a
    # refinement of it. The 3D operator and the preconditioner hold SEPARATE
    # coefficient arrays over different variable sets, so each is filled from
    # the state rather than copied from the other.
    op.vd === nothing || vdiff_refresh!(op.vd, params, op.vars, u)

    # grad(thetabar) is DERIVED from thetabar, so refreshing one without the
    # other leaves the advective Theta row reading a gradient of the state the
    # operator had at setup. That is silent: the row stays a plausible
    # advection, the solve still converges, and only the splitting is wrong.
    op.theta_advective && hevi_fill_gradthetabar!(op, params)

    # The Schur preconditioner holds its own vertical operator with its own
    # coefficients, and its band is assembled FROM them, so it has to be
    # refreshed and re-probed exactly as the five-field one is.
    if imex.schur !== nothing && imex.schur.pc isa SchurColumnPrecond
        spc = imex.schur.pc
        copyto!(spc.opv.beta,     op.beta)
        copyto!(spc.opv.thetabar, op.thetabar)
        copyto!(spc.opv.gammarho, op.gammarho)
        copyto!(spc.opv.thetap,   op.thetap)
        spc.opv.theta_advective && hevi_fill_gradthetabar!(spc.opv, params)
        refactorize_schur!(spc, params, spc.lam[])
    end

    if imex.pc isa IMEX3DPrecond
        copyto!(imex.pc.opv.beta,     op.beta)
        copyto!(imex.pc.opv.thetabar, op.thetabar)
        copyto!(imex.pc.opv.gammarho, op.gammarho)
        copyto!(imex.pc.opv.thetap,   op.thetap)
        if 6 in imex.pc.opv.vars
            copyto!(imex.pc.opv.gq, op.gq); copyto!(imex.pc.opv.qtbar, op.qtbar)
        end
        if 7 in imex.pc.opv.vars
            copyto!(imex.pc.opv.gp, op.gp); copyto!(imex.pc.opv.qpbar, op.qpbar)
        end
        imex.pc.opv.vd === nothing ||
            vdiff_refresh!(imex.pc.opv.vd, params, imex.pc.opv.vars, u)
        refactorize!(imex.pc.fac, params, imex.pc.opv, imex.pc.cc, imex.pc.topo,
                     imex.pc.fac.gdt[])
    end

    # `:imex_precond => :custom`. The two branches above reach INTO the built-in
    # preconditioners because they are this file's own objects and it knows what
    # they hold; a deck's is opaque, so it is told the coefficients moved and
    # refreshes itself. The default `imex_precond_refresh!` is a no-op, which is
    # correct for a preconditioner that reads `op.beta` and friends live and
    # WRONG for one that copied them at setup -- see precond_api.jl.
    if !(imex.pc === nothing || imex.pc isa IMEX3DPrecond)
        imex_precond_refresh!(imex.pc, params, imex.gdt)
    end
    if imex.schur !== nothing &&
       !(imex.schur.pc === nothing || imex.schur.pc isa SchurColumnPrecond)
        imex_precond_refresh!(imex.schur.pc, params, imex.gdt)
    end
    return imex
end

#-----------------------------------------------------------------------------
# THE ONE DECK CONTRADICTION THAT CANNOT BE LEFT TO THE USER
#-----------------------------------------------------------------------------

"""
Set when `imex_resolve_schur_vdiff!` has demoted `:imex_schur`, so
`imex3d_report` can repeat the adjustment where a reader of a long log will
see it -- the banner scrolls past in the first second of a run that then goes
on for days.
"""
const IMEX_SCHUR_DEMOTED = Ref(false)

# Bold orange, 256-colour. Written as a raw escape rather than through
# Crayons.Box because Box exports named constants only and there is no orange
# among them; 208 is the closest true orange in the xterm-256 cube.
#
# THE BANNER MUST STILL READ WITHOUT IT. A SLURM .out viewed with `cat` keeps
# the escapes, one viewed through a filter that strips them keeps only the
# text, and the block border and the blank lines around it are what make this
# impossible to miss in either. Colour is the decoration, not the signal.
const _IMEX_ORANGE = "\e[1;38;5;208m"
const _IMEX_RESET  = "\e[0m"

"""
    imex_banner(title, body; rank = 0)

A full-width orange block with `title` inside it and `body` beneath, framed by
blank lines. Rank 0 only, flushed, because the next thing that happens is
often a long silence while the operator builds.

A terminal has ONE font size, so "big" here is a 76-column block of solid
`█` rather than larger type -- that is as loud as stdout gets.
"""
function imex_banner(title::AbstractString, body::AbstractString; rank::Int = 0)
    rank == 0 || return nothing
    w = 76
    pad(s) = string("██  ", rpad(s, w - 8), "  ██")
    println()
    println(_IMEX_ORANGE, "  ", "█"^w)
    println("  ", pad(""))
    for line in split(title, '\n')
        println("  ", pad(line))
    end
    println("  ", pad(""))
    println("  ", "█"^w, _IMEX_RESET)
    println()
    for line in split(body, '\n')
        println("   ", line)
    end
    println()
    flush(stdout)
    return nothing
end

"""
    imex_resolve_schur_vdiff!(inputs, lschur, lvdiff, rank) -> lschur

Refuse the `:imex_schur` + `:implicit_vdiff` combination by REPAIRING it, not
by throwing: say loudly what is wrong, turn the Schur reduction off, and keep
the implicit diffusion.

WHY THE PAIR IS WRONG. The scalar Schur reduction eliminates the momentum and
Theta rows algebraically, and that elimination is only valid because their
coefficient on their own unknown is the IDENTITY (schur.jl, equations (1)-(3)):

    m + lam*Grad[P] + lam*g*zhat*rho = b_m

`:implicit_vdiff` makes that coefficient `(I - lam*d/dz(mu d/dz))`, so
`schur_momentum!`'s pointwise solve drops the diffusion operator entirely.
Nothing in schur.jl / schur_stage.jl / schur_precond.jl / schur_kernel.jl reads
`op.vd` -- the reduction cannot see it, and every probe it takes zeroes exactly
the slots the diffusion acts on, so `schur_H!` returns the diffusion-free
operator whether or not the deck asked for diffusion.

WHY THAT IS WORSE THAN LEAVING THE DIFFUSION EXPLICIT. The term is still in
`f_imp`, so the explicit half -- `f(u) - f_imp(u)`, ark.jl -- has it SUBTRACTED,
and the stage solve never puts it back. The stage equation is violated by
exactly `lam*D*U`, which is ~0 on a laminar initial state and grows with the
boundary layer: the run does not fail at t = 0, it fails tens of seconds in,
looking like a physics problem.

WHICH WAY THE REPAIR GOES, AND WHY IT IS NOT A COIN FLIP. Dropping
`:implicit_vdiff` and keeping Schur returns the deck to the configuration whose
explicit vertical viscous rate `2*mu[5]/Pr_t*nu_t/h_z^2` is what ARS343's
explicit tableau cannot carry once `nu_t` passes ~20-40 m^2/s -- a measured
failure, not a hypothetical one. Dropping Schur keeps the diffusion implicit and
routes it through the FIVE-FIELD stage solve, which is the arm that was wired
for it: `vdiff_vars` widens the preconditioned set, `build_hevi_operator` gets
`vdiff = true`, and `ark_relinearize!` refreshes the coefficients. So the repair
preserves STABILITY and pays in SPEED, which is the direction a run should fail.

`:imex_allow_schur_vdiff => true` runs the pair anyway. It exists for the same
reason `:imex_schur_kernel => false` does -- so the broken combination can be
measured without editing source -- and for no other.
"""
function imex_resolve_schur_vdiff!(inputs, lschur::Bool, lvdiff::Bool, rank::Int)

    (lschur && lvdiff) || return lschur

    if get(inputs, :imex_allow_schur_vdiff, false) == true
        imex_banner("WARNING: RUNNING :imex_schur WITH :implicit_vdiff ON PURPOSE",
                    string(
"The Schur reduction cannot see the vertical diffusion operator, so the\n",
"stage equation is violated by lam*D*U and the run is expected to lose\n",
"stability as nu_t grows. You asked for this with\n",
"\n",
"    :imex_allow_schur_vdiff => true\n",
"\n",
"which exists only so the failure can be measured. Remove it to get the\n",
"automatic repair (:imex_schur -> false)."); rank = rank)
        return lschur
    end

    IMEX_SCHUR_DEMOTED[] = true
    inputs[:imex_schur] = false
    imex_banner("INCOMPATIBLE SETTINGS -- :imex_schur + :implicit_vdiff\nADJUSTED AUTOMATICALLY: :imex_schur => false",
                string(
"THE CONTRADICTION\n",
"  The scalar Schur reduction eliminates the momentum and Theta rows by\n",
"  assuming their coefficient is the IDENTITY. :implicit_vdiff makes it\n",
"  (I - gamma*dt*d/dz(mu d/dz)), so the elimination silently DROPS the\n",
"  diffusion operator. The term still enters f_imp -- and is therefore\n",
"  subtracted from the explicit half -- but is never inverted, so every\n",
"  stage solve is wrong by lam*D*U.\n",
"\n",
"  That error is ~0 on a laminar initial state and grows with the boundary\n",
"  layer, so it does NOT show up at t = 0. It shows up tens of seconds in,\n",
"  as a blow-up that looks like a physics problem.\n",
"\n",
"WHAT WAS CHANGED, AND WHY THIS DIRECTION\n",
"  :imex_schur        true -> FALSE     five-field stage solve (5*Np unknowns)\n",
"  :implicit_vdiff    true -- KEPT      the vertical diffusion stays implicit\n",
"\n",
"  The five-field arm is the one wired for implicit diffusion: vdiff_vars\n",
"  widens the preconditioned variable set, the column preconditioner is built\n",
"  with vdiff = true, and ark_relinearize! refreshes its coefficients. Keeping\n",
"  Schur and dropping the diffusion instead would hand the explicit tableau a\n",
"  vertical viscous rate it cannot carry once nu_t passes ~20-40 m^2/s.\n",
"  The repair therefore costs SPEED and preserves STABILITY.\n",
"\n",
"WHAT IT COSTS\n",
"  The Schur reduction is worth roughly 3.5x on the stage solve (IMEX3D_MAP.md\n",
"  section 7). Expect the step time to rise by about that much. Nothing else\n",
"  about the run changes -- same physics, same tolerance, same answer.\n",
"\n",
"IF YOU WANT SCHUR BACK\n",
"  Set :implicit_vdiff => false (DBG_VDIFF=0 on the LESICP2 decks) and accept\n",
"  the explicit viscous limit, or set :imex_allow_schur_vdiff => true to run\n",
"  the incompatible pair as-is and measure it."); rank = rank)
    return false
end

"""
    build_imex3d(params, inputs) -> IMEX3DCache

Discover the column structure, build the full 3D acoustic operator and the
column preconditioner, allocate the Krylov workspace, run the self-checks and
report what it found.

The refusals below are the same set HEVI refuses on, for the same reasons, plus
one of its own (`:imex_precond => :column` needs the column machinery). They
are checks on the DECK, run before anything expensive, because each of them
otherwise presents as a slow divergence rather than as a mistake.
"""
function build_imex3d(params, inputs)

    mesh = params.mesh
    comm = mesh.parts.comm
    rank = MPI.Comm_rank(comm)
    t0   = time_ns()

    alg = inputs[:ode_solver]
    alg isa IMEX_ARK ||
        error("IMEX3D setup was asked for but :ode_solver is $(typeof(alg)). ",
              "Set :ode_solver => IMEX_ARK(:ARS343) (or drop :limex).")

    Int(params.neqs) >= 5 ||
        error("IMEX3D needs the five compressible Euler equations (ρ, ρu, ρv, ρw, ρθ); ",
              "this case has neqs = $(params.neqs). The implicit operator IS the ",
              "acoustic subsystem and has nowhere to read the momenta from.")

    # Same reason as HEVI: the operator acts on u - qe, which is the deviation
    # only when u holds TOTAL variables. Under PERT() the solution vector
    # already IS the deviation, so u - qe would be q - 2qe -- and wrong in a
    # way no self-check here would catch, because the operator would still be
    # applied faithfully.
    get(inputs, :SOL_VARS_TYPE, TOTAL()) isa TOTAL ||
        error("IMEX3D currently supports :SOL_VARS_TYPE => TOTAL() only; this case asks ",
              "for $(typeof(get(inputs, :SOL_VARS_TYPE, TOTAL()))). Under PERT() the ",
              "solution vector already holds the deviation from qe, so the implicit ",
              "operator would subtract the reference state a second time.")

    # The columnar partition is needed twice over here: the preconditioner
    # solves per column, and -- the reason HEVI refuses the alternative -- on
    # the p4est space-filling-curve partition the assembled RHS and the mass
    # matrix pick up different ghost multiplicities at some rank-shared nodes,
    # so M^-1 K stops being skew and the acoustic operator acquires a positive
    # real eigenvalue. A split scheme cannot survive that, and this one less
    # than HEVI: nothing is left explicit to absorb a growing mode.
    check_columnar_partition(inputs, comm, "IMEX3D")

    params.Minv isa AbstractVector ||
        error("IMEX3D needs a lumped (diagonal) mass matrix; this case has a dense Minv, ",
              "which comes from :QT => Exact() with :llump => false. Every Krylov ",
              "iteration applies the operator, so an O(npoin²) mass solve inside it ",
              "would dominate the run. Use inexact quadrature, or lump the mass matrix.")

    get(params, :laguerre, false) == true &&
        error("IMEX3D does not support the Laguerre semi-infinite elements: u carries ",
              "points beyond mesh.npoin, which the column topology does not cover.")

    # :ladapt is also switched on by :lpreadapt (refine once at setup, then keep the
    # mesh). That static non-conforming case is let through under
    # :imex_allow_static_amr (experimental); :lamr, which re-adapts mid-run, is not.
    # :imex_allow_amr: dynamic AMR as well -- amr_strategy! calls params_setup after
    # every adaptation, which rebuilds this whole cache on the new mesh.
    get(inputs, :ladapt, false) == true &&
        !(get(inputs, :imex_allow_static_amr, false) == true && get(inputs, :lamr, false) != true) &&
        get(inputs, :imex_allow_amr, false) != true &&
        error("IMEX3D does not support :ladapt. Adaptive mesh refinement changes the ",
              "column structure mid-run, and the preconditioner's column matrices, its ",
              "gather/scatter plan and the level catalogue would all be stale after the ",
              "first adaptation.")

    tab = alg.tab
    # The step size the integrator will actually be handed, computed exactly as
    # time_loop! computes it -- Float32, and divided down by the AMR level.
    # Deriving γΔt from inputs[:Δt] instead would be off in the last bits and
    # the first stage solve would refactorise the preconditioner for nothing.
    ad_lvl_max = MPI.Allreduce(maximum(mesh.ad_lvl; init = 0), MPI.MAX, comm)
    Δt  = Float64(Float32(inputs[:Δt] / amr_dt_divisor(inputs, ad_lvl_max)))
    gdt = tab.γ * Δt

    lin_mode = Symbol(get(inputs, :imex_linearization, :RS))
    lin_mode in (:RS, :PS, :RSF) ||
        error("IMEX3D: :imex_linearization must be :RS (reference state, the default), ",
              ":PS (previous solution) or :RSF (reference pressure coefficients, fluxes ",
              "from the solution); got $lin_mode.")
    update_freq = Int(get(inputs, :imex_update_freq, 5))
    lin_mode in (:PS, :RSF) && update_freq < 1 &&
        error("IMEX3D: :imex_update_freq must be >= 1 when :imex_linearization => :PS; ",
              "got $update_freq.")

    # Implicit vertical diffusion is opt-in and, under a dynamic closure, only
    # meaningful with :PS -- see vdiff_check_linearisation for why the wrong
    # combination is worse than not asking for it at all.
    vdiff_check_linearisation(inputs, params, "IMEX3D", lin_mode)

    hevi_trace_init!(comm)
    get(inputs, :imex_monitor, false) == true && (IMEX_MONITOR[] = true)
    # max(1, ...): the monitor takes `nsolve % every`, and a deck that set this
    # to 0 would take down the run with a DivideError from inside the stage
    # solve, which is a long way from where the mistake is.
    IMEX_MONITOR_EVERY[] = max(1, Int(get(inputs, :imex_monitor_every, 50)))
    hevi_trace("build_imex3d: start")

    # PER-PHASE WALL CLOCK, always on.
    #
    # Setup runs once per run, so this costs nothing, and without it "the setup
    # is slow" is unactionable: the phases below differ by orders of magnitude
    # in cost and in what you would do about each. On a first run most of the
    # total is Julia compiling `hevi_apply_A!` and the banded LAPACK path
    # against Jexpresso's real types -- that shows up as a large `operator` or
    # `precond` figure that does NOT scale with the mesh, and the fix is a
    # sysimage (create_Jexpresso_sysimage.jl), not a smaller problem.
    _tlap = Ref(time())
    function _lap()
        t = time(); d = t - _tlap[]; _tlap[] = t; return d
    end
    _say(msg) = rank == 0 && (print(msg); flush(stdout))

    _amrt!("    imex3d: preamble (checks, dt, trace init)")
    _say(" # IMEX3D setup:")
    HEVI_RELAXED_TOPOLOGY[] = (get(inputs, :imex_allow_static_amr, false) == true ||
                              get(inputs, :imex_allow_amr, false) == true) &&
                             get(inputs, :ladapt, false) == true
    topo = build_column_topology(mesh, comm)
    _say(@sprintf(" topology %.1fs", _lap()))
    _amrt!("    imex3d: column topology")
    hevi_trace("build_imex3d: topology done (", topo.ncol, " local columns, ",
               topo.nlev, " levels)")

    wallmode = Symbol(get(inputs, :imex_lateral_walls, :auto))
    wallx, wally, wallsrc = imex_lateral_walls(params, wallmode)
    nwall = count(wallx) + count(wally)
    nwall_g = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(nwall, MPI.SUM, comm) : nwall

    lwall  = get(inputs, :imex_wall_flux, true)
    lvdiff = vdiff_enabled(inputs)
    # `:imex_schur` IMPLIES the advective Theta row -- the reduction does not
    # close on one scalar without it (schur_stage.jl says why), so it is set
    # here rather than offered as a separate deck key that could contradict it.
    lschur = get(inputs, :imex_schur, false) == true
    # BEFORE the operator is built, because demoting `:imex_schur` also changes
    # the Theta row this call asks for -- the reduction needs the advective
    # form and the five-field solve does not.
    lschur = imex_resolve_schur_vdiff!(inputs, lschur, lvdiff, rank)
    # :imex_implicit_qt -- rho*qt joins the acoustics (see HEVIOperator.gq)
    limpqt = get(inputs, :imex_implicit_qt, false) == true
    # :imex_implicit_qp -- rho*qp too (see HEVIOperator.gp); implies rho*qt
    limpqp = get(inputs, :imex_implicit_qp, false) == true
    limpqp && (limpqt = true; inputs[:imex_implicit_qt] = true)
    op = build_hevi_fast_operator(params, topo; lwall_flux = lwall,
                                  wallx = wallx, wally = wally, vdiff = lvdiff,
                                  theta_advective = lschur || get(ENV, "JEXPRESSO_IMEX_THETA_ADV", "0") == "1",
                                  implicit_qt = limpqt, implicit_qp = limpqp)
    _say(@sprintf(" | 3D operator %.1fs", _lap()))
    _amrt!("    imex3d: 3D operator")

    #-------------------------------------------------------------------------
    # The preconditioner: HEVI's vertical operator over all five equations.
    #
    # Five rather than the three HEVI uses, so that it maps the same field the
    # 3D operator does and the two compose without a repacking step in the
    # inner loop. The extra two rows are the identity on a mesh whose ζ lines
    # are vertical (their vertical flux divergence vanishes), which costs band
    # width and buys the ability to precondition a terrain-following mesh
    # without a second code path.
    #-------------------------------------------------------------------------
    pcmode = Symbol(get(inputs, :imex_precond, :column))
    pcmode in (:column, :none, :custom, :algebraic) ||
        error("IMEX3D: :imex_precond must be :column (the default), :none, :algebraic, or ",
              ":custom; got $pcmode. `:custom` takes the preconditioner from ",
              ":imex_precond_build => f, a callable f(ctx) -> pc -- see ",
              "src/kernel/solvers/hevi/precond_api.jl.")

    verify = get(inputs, :imex_verify, true) == true
    spec   = (NaN, NaN, NaN)

    pc = nothing
    opv = nothing
    # The trivial rows of the vertical operator, dropped where they really are
    # trivial. hevi_choose_vars reads the metrics rather than a deck flag, so a
    # mesh warped by any route still gets all five. See IMEX3DPrecond.
    # NOT built when the Schur path is on: nothing applies it there, and it is
    # not free to keep -- the five-field band is nimp*ngl-1 wide against ngl-1
    # for the scalar one, it is `nimp` times longer, and ark_relinearize! would
    # re-probe and re-factorise it on every update for no reader. `:imex_precond`
    # keeps its meaning either way; with `:imex_schur` it selects the column
    # preconditioner for the SCALAR system, built inside build_imex3d_schur.
    build5 = pcmode === :column && !lschur
    pvars = build5 ? hevi_choose_vars(params.metrics, comm) : Int[]
    # Implicit diffusion is exactly what makes the dropped rows non-trivial:
    # the vertical operator is the identity on rho*u and rho*v only while it
    # carries acoustics alone. Preconditioning a diffusion-carrying operator
    # with one that ignores two of its four diffusing variables would leave
    # those two rows unpreconditioned, and the iteration count would go with
    # the viscous CFL of the horizontal momenta.
    build5 && (pvars = vdiff_vars(params, inputs, pvars))
    build5 && get(inputs, :imex_implicit_qt, false) == true && !(6 in pvars) && (pvars = vcat(pvars, 6))
    build5 && get(inputs, :imex_implicit_qp, false) == true && !(7 in pvars) && (pvars = vcat(pvars, 7))
    if build5
        opv = build_hevi_operator(params, topo, pvars; lwall_flux = lwall,
                                  full = false, vdiff = lvdiff)
        hevi_trace("build_imex3d: preconditioner operator built")
        owner, own = assign_column_owners(topo, comm)
        cc  = build_column_comm(topo, owner, own, comm, length(pvars))
        hevi_trace("build_imex3d: gather/scatter plan built (", cc.nown, " owned columns)")
        _say(@sprintf(" | precond setup %.1fs", _lap()))
        # The spectrum has to be taken through the factorisation's hook, not
        # afterwards: `gbtrf!` overwrites AB with the LU factors, so reading the
        # band once `fac` exists would diagonalise the factors rather than the
        # matrix. Same reason build_hevi passes its self-check the same way.
        #
        # The hook runs on EVERY rank -- hevi_column_spectrum reduces at the end
        # -- so no collective here sits behind a rank-local branch.
        # The spectrum is a DIAGNOSTIC (is this really a hyperbolic operator?),
        # and it costs a dense eigendecomposition of an n x n matrix per sampled
        # column -- O(n^3) with n = nvar * nlev. At 241 levels that is 723^3 and
        # takes under a second; at 2000 levels it is 6000^3 and takes minutes,
        # for a number that does not change the answer. Skip it above a size
        # where it stops being cheap, and say so rather than silently pausing.
        nspec = length(pvars) * topo.nlev
        specmax = Int(get(inputs, :imex_spectrum_maxdim, 1500))
        hook = if verify && nspec <= specmax
            (AB, kl, ku, n) -> begin
                spec = hevi_column_spectrum(AB, kl, ku, n, gdt, params, topo, opv)
                nothing
            end
        else
            verify && rank == 0 &&
                print(" (column spectrum skipped: ", nspec, " x ", nspec,
                      " eigensolve exceeds :imex_spectrum_maxdim = ", specmax, ")")
            nothing
        end
        hevi_trace("build_imex3d: probing the operator (", 2*(Int(mesh.ngl)-1)+1,
                   " x ", length(pvars), " applications) and factorising")
        fac = build_column_factorization(params, opv, cc, topo, gdt; verify_hook = hook)
        pc  = IMEX3DPrecond(opv, cc, fac, topo, copy(pvars))
        _say(@sprintf(" | factorise %.1fs", _lap()))
    end

    # `:imex_precond => :custom` -- the deck's own preconditioner for the
    # FIVE-FIELD system. On the Schur path the same key selects a custom
    # preconditioner for the SCALAR one instead, built with `schur = true` in
    # build_imex3d_schur, because there is no five-field solve left to
    # precondition. Everything the builder gets is in `ctx`; everything it has
    # to answer is in precond_api.jl.
    # :algebraic -- the vertical operator as one sparse LU, no column topology
    # (vprecond_algebraic.jl); the five-field path's preconditioner on AMR meshes.
    if pcmode === :algebraic && !lschur
        pc = build_alg_vert_precond(params, inputs, op, topo, comm, gdt;
                                    lwall_flux = lwall, lvdiff = lvdiff)
        _say(@sprintf(" | algebraic precond %.1fs", _lap()))
    end
    if pcmode === :custom && !lschur
        pc = build_custom_precond(
                 imex_precond_context(params = params, inputs = inputs, op = op,
                                      topo = topo, comm = comm, gdt = gdt,
                                      nimp = op.nimp, schur = false,
                                      lwall_flux = lwall))
        hevi_trace("build_imex3d: custom preconditioner built (", typeof(pc), ")")
        _say(@sprintf(" | custom precond %.1fs", _lap()))
    end

    #-------------------------------------------------------------------------
    # The Krylov workspace.
    #-------------------------------------------------------------------------
    npoin   = Int(mesh.npoin)
    inner   = build_distributed_inner(op.dss_cache, npoin, comm)
    _amrt!("    imex3d: distributed inner product")
    restart = Int(get(inputs, :imex_restart, 20))
    maxiter = Int(get(inputs, :imex_maxiter, 200))
    rtol    = Float64(get(inputs, :imex_rtol, 1.0e-8))
    atol    = Float64(get(inputs, :imex_atol, 1.0e-30))
    # On the Schur path nothing solves with the five-field workspace unless the
    # self-check runs (imex_verify_solve); it is (m+4)*npoin*nimp doubles, ~0.4 GB
    # per rank at m = 40 on the 60x60 L2 mesh, and allocating it after every AMR
    # step cost a full GC sweep. Keep a minimal one (its `inner` and settings are
    # still read) unless the check needs the real thing.
    ws = (lschur && !verify) ?
         GMRESWorkspace(npoin, op.nimp, inner; m = 1, maxiter = max(maxiter, 1),
                        rtol = rtol, atol = atol) :
         GMRESWorkspace(npoin, op.nimp, inner;
                        m = restart, maxiter = maxiter, rtol = rtol, atol = atol)

    schur = nothing
    if lschur
        hevi_trace("build_imex3d: building the scalar Schur stage solve")
        schur = build_imex3d_schur(params, topo, comm, inputs, op, gdt, inner;
                                   lwall_flux = lwall)
        _say(@sprintf(" | Schur setup %.1fs", _lap()))
    end
    _amrt!("    imex3d: precond / inner product / Schur setup")

    warm = get(inputs, :imex_warm_start, true) == true
    imex = IMEX3DCache(topo, op, pc, schur, ws,
                       zeros(Float64, npoin, op.nimp), zeros(Float64, npoin, op.nimp),
                       imex3d_fimp!, lschur ? imex3d_solve_schur! : imex3d_solve!,
                       tab.name, gdt, lin_mode, update_freq, warm, comm)

    #-------------------------------------------------------------------------
    # Self-checks.
    #
    # `params.imex` does not exist yet -- params_setup merges this cache in on
    # return -- so anything here that needs the hooks goes through `imex`
    # directly rather than through `params.imex`.
    #-------------------------------------------------------------------------
    vfast = nothing; sres = NaN; siter = 0; ssv = NaN; wb = NaN
    sinf = NaN; sconc = NaN; sconv = false
    # FAILURES ARE COLLECTED, NOT THROWN HERE.
    #
    # Every one of these checks is diagnosed by numbers that imex3d_report
    # prints -- the CFL_h, the iteration count, the column spectrum, the wedge
    # limit. Throwing on the spot meant the report never ran, so the one block
    # that explains the failure was unreachable from the failure itself. They
    # are raised together after it instead. All the values involved are already
    # MPI-reduced, so every rank takes the same branch and the deferral cannot
    # desynchronise the collectives in the report.
    failures = String[]
    if verify
        # 1. the 3D operator reduces to the vertical one on a horizontally
        #    uniform field, and moves the horizontal momenta on a field that
        #    varies in x. Needs a vertical operator; reuse the preconditioner's
        #    when it exists, build a throw-away one when it does not.
        opvchk = opv === nothing ?
                 build_hevi_operator(params, topo,
                                     vdiff_vars(params, inputs,
                                                hevi_choose_vars(params.metrics, comm));
                                     lwall_flux = lwall, full = false,
                                     vdiff = lvdiff) : opv
        vfast = hevi_verify_fast(params, op, opvchk, topo)

        # 1b. THE VERTICAL COLUMN SPECTRUM, on the path that has no five-field
        #     preconditioner to carry it.
        #
        # This is not a nicety. It supplies two things nothing else does:
        #
        #   * kappa = max|Im lambda| / (c/dz_min), the SEM correction to the
        #     analytic acoustic rate. imex3d_rates falls back to kappa = 1 when
        #     the spectrum is missing, and everything downstream -- the explicit
        #     and implicit rates, the wedge, "neutral up to dt = ..." -- is then
        #     OPTIMISTIC by that factor. Measured on the LES bubble it is 1.44,
        #     and the two stage solves reported 69% and 42% OF THE SAME LIMIT on
        #     the same mesh and state. A stability margin that flatters itself by
        #     44% is worse than none, because it will be believed.
        #
        #   * max(Re)/max|Im|, which is the only check that the implicit operator
        #     is hyperbolic at all. A positive real part is a growing mode inside
        #     the half the scheme trusts to be neutral.
        #
        # Assembled and thrown away: `assemble_column_band` without the
        # `gbtrf!`, so this costs the probe and one eigendecomposition, and none
        # of the factor storage the five-field path keeps for the whole run. It
        # is paid only under :imex_verify, and it is the same band that path
        # builds anyway.
        if opv === nothing && isnan(spec[1])
            _spmax = Int(get(inputs, :imex_spectrum_maxdim, 1500))
            _nspec = opvchk.nimp * topo.nlev
            if _nspec <= _spmax
                hevi_trace("build_imex3d: probing the vertical operator for the ",
                           "column spectrum (diagnostic only, discarded after)")
                _owner, _own = assign_column_owners(topo, comm)
                _ccs = build_column_comm(topo, _owner, _own, comm, opvchk.nimp)
                _ABs, _kls, _kus, _ns =
                    assemble_column_band(params, opvchk, _ccs, topo, gdt)
                spec = hevi_column_spectrum(_ABs, _kls, _kus, _ns, gdt, params,
                                            topo, opvchk)
                _ABs = nothing; _ccs = nothing
            elseif rank == 0
                print(" (column spectrum skipped: ", _nspec, " x ", _nspec,
                      " eigensolve exceeds :imex_spectrum_maxdim = ", _spmax,
                      "; kappa falls back to 1 and the stability limit below is ",
                      "OPTIMISTIC)")
            end
        end

        # 2. the stage solve itself.
        V = imex_verify_solve(params, imex, gdt)
        sres = V.rel2; siter = V.iters; ssv = V.sv
        sinf = V.relinf; sconc = V.conc; sconv = V.converged
        wb = imex_verify_wellbalanced(params, imex)

        # The bar scales with what was ASKED FOR, not with a constant. A true
        # residual a hundred times the requested rtol is generous for a
        # right-preconditioned restarted GMRES and still far too tight to hide a
        # real operator/preconditioner disagreement, which shows up orders out.
        stol = max(100.0 * ws.rtol, 1.0e-10)
        if !(sres < stol)
            push!(failures, string("IMEX3D self-check failed: the stage solve left a relative 2-norm ",
                  "residual of ", sres, " after ", siter, " Krylov iterations, against a ",
                  "bar of ", stol, " (= 100 x :imex_rtol). ",
                  sconv ?
                    string("GMRES REPORTED CONVERGENCE, so its own residual estimate and ",
                           "the true residual disagree. That is the signature of lost ",
                           "orthogonality in the Arnoldi basis, or of a preconditioner ",
                           "that is not a fixed linear operator. ") :
                    # THE ORDER OF THESE TWO IS THE WHOLE POINT, and it used to
                    # be the other way round. gmres_solve! returns early only on
                    # convergence, so reaching here ALWAYS means the iteration
                    # cap stopped it -- and "stopped by the cap" does not
                    # distinguish "would have converged in a few more" from
                    # "stalled and never will". Only one of the two cures is
                    # free: :imex_maxiter is a cap, not a cost, and changes
                    # nothing when the solve converges inside it, whereas
                    # :imex_restart costs m Krylov vectors of memory on every
                    # solve forever. So try the free one first. Measured on a
                    # 4:1 mesh at CFL_h 2.28, GMRES(20) converges in 354
                    # iterations: the old advice would have sent someone raising
                    # m against a solve that was already working.
                    string("GMRES DID NOT CONVERGE: it stopped after ", siter,
                           " of :imex_maxiter = ", ws.maxiter, " iterations at restart ",
                           "length ", ws.m, ", i.e. ",
                           round(siter / max(ws.m, 1); digits = 1), " restart cycles. ",
                           "IT RAN OUT OF ITERATIONS -- that is the only way to reach ",
                           "this message, and it does NOT by itself mean the restart ",
                           "length is too short. Raise :imex_maxiter FIRST: it is a cap, ",
                           "not a cost, so it changes nothing when the solve converges ",
                           "inside it. (Measured on a 4:1 mesh at CFL_h 2.28, GMRES(20) ",
                           "converges in 354 iterations, so a cap of 200 fails a solve ",
                           "that was working.) If it still will not converge with a ",
                           "generous cap, THEN raise :imex_restart -- restarting ",
                           "discards the Krylov subspace, so too short a cycle stalls ",
                           "rather than converges, and the horizontal acoustic CFL sets ",
                           "how long a cycle has to be. "),
                  "The worst single node is ", round(sconc; sigdigits = 3), "x the ",
                  "residual's own RMS (inf-norm relative residual ", sinf, "). ",
                  sconc > 1.0e3 ?
                    string("THAT IS LOCALISED: essentially all of the residual sits in a ",
                           "handful of nodes, which points at specific nodes -- a rank ",
                           "interface, a boundary column -- and not at the iteration. ",
                           "Check the single-valued and well-balanced numbers below it.") :
                    string("That is spread out, which is what an iteration stopping short ",
                           "looks like rather than a bad node.")))
        end
        if !(ssv < 1.0e-10)
            push!(failures, string("IMEX3D self-check failed: the stage solve left the state DOUBLE-VALUED ",
                  "across ranks by a relative ", ssv, ". A continuous-Galerkin field with ",
                  "different values in the two copies of a rank-interface node is ",
                  "differentiated across the jump by the next explicit RHS, and the jump ",
                  "grows. This points at the gather/scatter in the preconditioner, not at ",
                  "the Krylov iteration."))
        end
        if !(wb == 0.0)
            push!(failures, string("IMEX3D self-check failed: f_imp(qe) = ", wb, ", which must be EXACTLY ",
                  "zero -- the operator acts on u - qe, so the reference state is a steady ",
                  "state of the implicit half by construction. A non-zero here means the ",
                  "packing has drifted from qe."))
        end
        if vfast !== nothing && !vfast.ok
            push!(failures, string("IMEX3D self-check failed: the 3D acoustic operator does not reduce to ",
                  "the vertical one on a horizontally uniform field (relative ",
                  vfast.rel_vertical, "), or it produces no horizontal momentum response ",
                  "at all (", vfast.horiz_response, "). The first is a metric or index ",
                  "error in the ξ/η sweeps; the second means the operator has silently ",
                  "collapsed to HEVI's."))
        end
    end
    _say(verify ? @sprintf(" | self-check %.1fs\n", _lap()) : " | self-check skipped\n")

    #-------------------------------------------------------------------------
    # Stability, on the wedge rather than on the rectangle.
    #-------------------------------------------------------------------------
    u0 = zeros(Float64, npoin * Int(params.neqs))
    @inbounds for ieq = 1:Int(params.neqs), ip = 1:npoin
        u0[(ieq - 1) * npoin + ip] = params.qp.qn[ip, ieq]
    end
    umax_deck = Float64(get(inputs, :imex_umax, 0.0))
    _amrt!("    imex3d: cache, self-checks")
    R = imex3d_rates(params, u0, spec, umax_deck;
                     vdiff_implicit = opv !== nothing && opv.vd !== nothing)
    mach = Float64(get(inputs, :imex_mach, R.mach))
    # The wedge is remarkably insensitive to `mach` -- the sup is identical for
    # 0.05 and 0.3 on every tableau in the family -- but a degenerate value
    # would collapse it onto the zI axis and report a limit that is not one.
    mach = clamp(mach, 1.0e-3, 1.0)

    _amrt!("    imex3d: imex3d_rates")
    wamp = ark_wedge_amplification(tab, Δt * R.rate_exp, Δt * R.rate_imp, mach)
    _amrt!("    imex3d: wedge amplification")
    wdt  = ark_wedge_dt_max(tab, R.rate_exp, R.rate_imp, mach)
    _amrt!("    imex3d: wedge dt max")
    # The rectangle figure too, for contrast: it is what HEVI is judged on and
    # what would (wrongly) rule ARS343 out here.
    jamp = ark_joint_amplification(tab, Δt * R.rate_exp, Δt * R.rate_imp; n = 161)

    _amrt!("    imex3d: joint amplification (161x161)")
    hcfl = imex_horizontal_cfl(gdt, R.limits)
    _amrt!("    imex3d: horizontal CFL")
    # the report describes the solve that actually runs: the scalar one on the Schur path
    imex3d_report(params, topo, op, pc, schur === nothing ? ws : schur.ws, tab, Δt, gdt,
                  (vfast, sres, siter, ssv, wb, spec, sinf, sconc),
                  (R, mach, wamp, jamp, wdt),
                  (wallsrc, nwall_g), (time_ns() - t0) / 1e9;
                  lin = lin_mode, ufreq = update_freq, verify = verify, warm = warm,
                  hcfl = hcfl, schur = schur)

    # Now raise whatever the self-check found -- after the report, so the block
    # that explains it is above the message rather than lost with it.
    isempty(failures) ||
        error(length(failures) == 1 ? failures[1] :
              string(length(failures), " IMEX3D self-checks failed.\n\n",
                     join(failures, "\n\n")))

    get(ENV, "JEXPRESSO_PROBE_XYZ", "") != "" && imex_probe_point(params)
    get(ENV, "JEXPRESSO_EDGE_HANG", "0") == "1" && imex_edge_hanging_check(params)
    get(ENV, "JEXPRESSO_FACET_CHECK", "0") == "1" && imex_facet_geometry_check(params)
    if get(ENV, "JEXPRESSO_WALL_CHECK", "0") == "1"
        zc = @view params.mesh.coords[3, :]; comm_ = params.mesh.parts.comm
        zl = MPI.Allreduce(minimum(zc), MPI.MIN, comm_); zh = MPI.Allreduce(maximum(zc), MPI.MAX, comm_)
        nin = 0; nfl = 0; zs = Float64[]
        for ip = 1:length(op.wall)
            op.wall[ip] || continue
            if abs(zc[ip] - zl) > 1.0 && abs(zc[ip] - zh) > 1.0
                nin += 1; length(zs) < 5 && push!(zs, zc[ip])
            else
                nfl += 1
            end
        end
        @printf(" [wallcheck] rank %d: %d wall points on floor/lid, %d INTERIOR wall points %s; mesh.zmin %.1f zmax %.1f (global %.1f %.1f)\n",
                MPI.Comm_rank(comm_), nfl, nin, string(zs), Float64(params.mesh.zmin), Float64(params.mesh.zmax), zl, zh)
        flush(stdout)
    end
    # JEXPRESSO_IMEX_JACCHECK_SKIP=n: check the (n+1)-th build instead (n AMR rebuilds later)
    IMEX_JACCHECK_BUILDS[] += 1
    if get(ENV, "JEXPRESSO_IMEX_JACCHECK", "0") == "1" &&
       IMEX_JACCHECK_BUILDS[] > parse(Int, get(ENV, "JEXPRESSO_IMEX_JACCHECK_SKIP", "0"))
        imex_jacobian_check(params, op)
        MPI.Barrier(comm)
        MPI.Comm_rank(comm) == 0 && println(" [jaccheck] done -- exiting")
        flush(stdout); exit(0)
    end

    # THE COST GUARD. Distinct from the stability guard below: nothing here is
    # unstable, it is merely unaffordable, and unaffordable in a way that has no
    # symptom except the wall clock. A grid whose anisotropy has been reduced --
    # the same domain re-meshed isotropically, say -- moves CFL_h by exactly the
    # anisotropy ratio and can take the stage solve from 8 iterations to
    # non-convergence with nothing else in the deck changed.
    if rank == 0 && hcfl.cflh > 3.0
        @warn string("IMEX3D: CFL_h = ", round(hcfl.cflh; sigdigits = 3),
                     " (= γΔt·c/h_x, the HORIZONTAL acoustic Courant number). The column ",
                     "preconditioner removes the vertical acoustics and leaves the ",
                     "horizontal to the Krylov iteration, so this number alone sets the ",
                     "iteration count -- expect a few hundred per solve. This ",
                     "grid's acoustic anisotropy is ", round(hcfl.aniso; sigdigits = 3),
                     ":1, and this scheme's advantage is proportional to it. FIRST make ",
                     "sure :imex_maxiter is generous: a few hundred iterations per solve ",
                     "is normal here and the cap is what turns that into a failure ",
                     "(measured at CFL_h 2.28, GMRES(20) converges in 354). Raising ",
                     ":imex_restart to ~", hcfl.m_advised, " (costs ",
                     round((hcfl.m_advised - ws.m) * Int(params.mesh.npoin) * op.nimp * 8 /
                           1024^2; sigdigits = 2),
                     " MB/rank more) trades memory for iterations and measured ",
                     "SUB-LINEAR -- 4x the restart bought 1.33x fewer iterations and no ",
                     "wall-clock gain -- so reach for it only once the cap is ruled out. ",
                     "Otherwise lower Δt, or -- on a near-isotropic grid -- use ",
                     "an explicit scheme, which is what the cost model says wins there.")
    end

    guard = Symbol(get(inputs, :imex_stability_guard, :warn))
    guard in (:warn, :error, :off) ||
        error("IMEX3D: :imex_stability_guard must be :warn (the default), :error or :off; ",
              "got $guard.")
    if guard === :error && wamp[1] > 1 + 1.0e-6
        error("IMEX3D refuses to start: tableau $(String(tab.name)) amplifies by ",
              round(wamp[1]; sigdigits = 6), " per step at Δt = $Δt on this mesh, on the ",
              "WEDGE of (zE, zI) the split can actually reach. Drop Δt to ",
              round(HEVI_DT_SAFETY[] * wdt; sigdigits = 3), " s or below (the neutral ",
              "limit is ", round(wdt; sigdigits = 3), " s), lower :imex_umax if it is ",
              "pessimistic, or pick another tableau -- on the wedge the ranking is ",
              ":ARS343 (best), then :ARS443, then :ARS232, which is the reverse of the ",
              "HEVI ranking. Set :imex_stability_guard => :warn to run anyway.")
    end

    _amrt!("    imex3d: report, filter fold, rest")
    return imex
end

"""
    imex_horizontal_cfl(gdt, L) -> (cflh, aniso, m_advised)

`CFL_h = γΔt·c/h_x`, the number the stage solve's cost is actually governed by,
plus the grid anisotropy it comes from and the restart length it calls for.

WHY THIS IS THE NUMBER. The preconditioner is a solve down each COLUMN, so it
removes the vertical acoustic coupling exactly and leaves the horizontal
coupling to the Krylov iteration. What that iteration sees is therefore set by
the horizontal acoustic Courant number and by nothing else -- not by h_z, not
by the total acoustic CFL, not by the node count.

That single fact is what makes this scheme's advantage PROPORTIONAL TO THE
GRID'S ACOUSTIC ANISOTROPY, and it is worth stating in the strong form because
it is not obvious and the failure is silent. Measured on one domain at one
order, at a fixed acoustic CFL of 17, varying only the element SHAPE:

    h_x/h_z    CFL_h    iterations/solve at :imex_restart => 20
      32:1      0.23        8 cold /  4 warm
       4:1      1.85       52      / 30
       2:1      3.70      136      / 82
       1:1      7.41      does not converge -- needs m >= 80

The step size this scheme buys is the same on all four grids. The PRICE is not,
and on the last row it is unpayable. On an isotropic mesh neither this scheme
nor HEVI is the right tool: HEVI has no anisotropy to exploit and this one has
no cheap direction left to precondition.

Restarted GMRES(m) also degrades once the spectrum segment is long relative to
m -- on the mock, m = 5 suffices to CFL_h = 3, m = 8 at 5, and m = 80 at 7.5 --
so the advised restart grows with CFL_h rather than being a fixed 20.

TREAT BOTH TABLES ABOVE AS MOCK MEASUREMENTS, NOT AS PREDICTIONS. Measured on a
REAL mesh (rtb2d_schur, 20x1x80, the same 4:1 anisotropy, CFL_h 2.28, rtol
1e-8, cold start):

    :imex_restart    cold iterations    steady s/step
         20               354               5.33
         40               300               6.26
         80               266               5.63

Three things there contradict the framing above. GMRES(20) CONVERGES at a CFL_h
where the mock table's neighbouring row says 52 iterations -- it takes 354, near
7x more, so the mock's counts do not transfer. Quadrupling m buys 1.33x fewer
iterations, i.e. strongly sub-linear. And none of it shows up in the wall clock:
the three step times differ by less than the run-to-run noise on the machine
that produced them, because what m saves in iterations it spends in
orthogonalisation per iteration.

So `m_advised` is a memory-for-iterations trade, not a convergence fix, and at
this CFL_h it is not worth taking. It is left as it stands because ONE real
point is not enough to recalibrate a curve -- but a non-converging stage solve
is far more often :imex_maxiter than :imex_restart, and the self-check message
says so in that order.
"""
function imex_horizontal_cfl(gdt::Real, L)
    BIG   = 1.0e29
    dtx   = min(L.dt_acoustic_x, L.dt_acoustic_y)
    cflh  = dtx > BIG ? 0.0 : Float64(gdt) / dtx
    hz    = L.hmin_z > 0 ? L.hmin_z : 1.0
    aniso = min(L.hmin_x, L.hmin_y) / hz
    # From the measured table above: m = 20 is comfortable to CFL_h ~ 3 and
    # broken by 7.5. Ten per unit reproduces that and stays at the default for
    # any grid where the default was ever the right answer.
    return (cflh = cflh, aniso = aniso, m_advised = max(20, ceil(Int, 10 * cflh)))
end

"""
    imex3d_report(...)

One block on rank 0 stating what the setup found.

Three numbers here decide whether the run will behave: the Krylov iteration
count (the entire cost of the scheme over an explicit step), the wedge
amplification at the deck's Δt, and the flow speed the second of those was
computed with -- which is the one input that is a guess rather than a
measurement.
"""
function imex3d_report(params, topo, op, pc, ws, tab, Δt, gdt, checks, stab, walls, secs;
                       lin::Symbol = :RS, ufreq::Int = 0, verify::Bool = true,
                       warm::Bool = true, hcfl = nothing, schur = nothing)

    comm   = params.mesh.parts.comm
    rank   = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)

    npoin_g = MPI.Allreduce(Int(params.mesh.npoin), MPI.SUM, comm)
    kbytes  = sum(sizeof, ws.V; init = 0) + 3 * sizeof(ws.W)
    kb_max  = nranks > 1 ? MPI.Allreduce(kbytes, MPI.MAX, comm) : kbytes
    # Only the built-in column preconditioner has a band and a gather/scatter
    # plan to report; a custom one describes itself instead (imex_precond_describe).
    pbytes  = pc isa IMEX3DPrecond ?
              sum(sizeof, pc.fac.AB; init = 0) + sum(sizeof, pc.fac.ipiv; init = 0) : 0
    pb_max  = nranks > 1 ? MPI.Allreduce(pbytes, MPI.MAX, comm) : pbytes
    nsplit  = pc isa IMEX3DPrecond ? pc.cc.nsplit_global : 0
    ncol_g  = nranks > 1 ? MPI.Allreduce(topo.ncol, MPI.SUM, comm) : topo.ncol
    # COLLECTIVE, so it has to be above the early return below -- every rank
    # reaches it or none does. `mu` is rank-local and a max over it alone would
    # print whichever value this rank happened to hold.
    μmax    = op.vd === nothing ? 0.0 : maximum(op.vd.mu)
    μg      = nranks > 1 ? MPI.Allreduce(μmax, MPI.MAX, comm) : μmax
    rank == 0 || return nothing

    vfast, sres, siter, ssv, wb, spec, sinf, sconc = checks
    R, mach, wamp, jamp, wdt = stab
    wallsrc, nwall_g = walls

    radius = ark_imaginary_radius(tab)
    nrhs   = tab.stiffly_accurate ? tab.s - 1 : tab.s

    println()
    println(" ┌── IMEX3D (fully three-dimensional implicit acoustics) ───────────")
    @printf(" │  tableau %-8s  order %d   %d RHS/step   explicit imag. radius %.3f\n",
            String(tab.name), tab.order, nrhs, radius)
    @printf(" │  implicit: all of %s over %d global nodes; explicit: everything else\n",
            string(op.vars), npoin_g)
    @printf(" │  γΔt = %.6g   (γ = %.6g, Δt = %.6g)\n", gdt, tab.γ, Δt)
    @printf(" │  linearisation: %s\n",
            lin === :PS ?
              "PS -- coefficients refreshed from the solution every $(ufreq) steps" :
            lin === :RSF ?
              "RSF -- pressure coefficients at qe, flux coefficients (hl, qt) from the solution every $(ufreq) steps" :
              "RS -- coefficients frozen at the reference state qe")
    if op.vd !== nothing
        # What the operator carries is worth naming, because the deck key is a
        # single Bool and the consequence is the whole viscous row of the CFL
        # report moving into the implicit half.
        @printf(" │  vertical diffusion: IMPLICIT (:implicit_vdiff) on %s, max mu = %.3g\n",
                string(filter(v -> v != 1, op.vars)), μg)
        println(" │      the horizontal and cross terms stay explicit; they are dz/dx of this")
    end
    # Built before the @printf that uses it: a nested @sprintf inside a
    # ternary inside a @printf argument list parses, but only just.
    uwhere = R.uref > R.umeasured + 1.0e-12 ?
             @sprintf("(:imex_umax; the state at t=0 shows only %.1f)", R.umeasured) :
             "(measured on the initial state)"

    @printf(" │  lateral free-slip walls: %d nodes, from %s\n", nwall_g,
            wallsrc === :bc  ? "the deck's boundary faces (periodic faces skipped)" :
            wallsrc === :box ? "the domain bounding box" : "nothing (:none)")

    println(" │")
    # The banner is printed once, seconds into a run that then goes on for
    # days. Anyone reading the log later finds the report, not the banner, so
    # the adjustment is stated in both places.
    if IMEX_SCHUR_DEMOTED[]
        println(" │  ", _IMEX_ORANGE, ":imex_schur WAS TURNED OFF AUTOMATICALLY", _IMEX_RESET,
                " -- it is incompatible with")
        println(" │      :implicit_vdiff (the reduction cannot see the diffusion operator).")
        println(" │      See the orange block at the top of this log.")
        println(" │")
    end
    if schur === nothing
        println(" │  Stage solve: preconditioned GMRES on all 5 fields (5*Np unknowns)")
    else
        @printf(" │  Stage solve: preconditioned GMRES on the SCALAR SCHUR system\n")
        @printf(" │      (:imex_schur) -- Np unknowns in P = beta*Theta, the five\n")
        @printf(" │      fields recovered pointwise afterwards. The Theta row is\n")
        @printf(" │      ADVECTIVE, which the reduction requires.\n")
        # Worth a line of its own: with the kernel OFF the matvec is ~2x one
        # five-field application and the reduction LOSES on the matvec even
        # though it wins on every other term, so a profile read without knowing
        # which form is in use is uninterpretable.
        @printf(" │      matvec: %s\n",
                schur.st.w.kern !== nothing ?
                  "bespoke scalar sweeps (~0.36x one 5-field apply)" :
                  string("reference form -- two 5-field applies, ~2x one ",
                         "(:imex_schur_kernel => false)"))
    end
    # `pc === nothing` does NOT mean "unpreconditioned" once the Schur path is
    # on -- there the preconditioner lives on the scalar system instead, and
    # reporting NONE here would send a user chasing an iteration count that is
    # not there.
    #
    # The text comes from `imex_precond_describe`, so a custom preconditioner
    # names itself on the same line the built-in ones use. A report that says
    # something other than what the deck asked for is the first thing to check
    # when a new preconditioner appears to do nothing.
    @printf(" │      preconditioner: %s\n",
            schur !== nothing ?
              (schur.pc === nothing ?
                 "NONE (:imex_precond => :none) -- expect many iterations" :
                 imex_precond_describe(schur.pc)) :
            pc === nothing ? "NONE (:imex_precond => :none) -- expect many iterations" :
            imex_precond_describe(pc))
    if pc isa IMEX3DPrecond
        @printf(" │      columns: %d global x %d levels; %d of %d local instances split\n",
                topo.ncolg, topo.nlev, nsplit, max(ncol_g, 1))
        @printf(" │      banded factors %.1f MB, Krylov basis %.1f MB (busiest rank)\n",
                pb_max / 1024^2, kb_max / 1024^2)
    end
    if hcfl !== nothing
        # Printed BEFORE the restart line, because it is what the restart line
        # should be read against.
        @printf(" │      CFL_h = %.3g  (γΔt·c/h_x -- the horizontal acoustic Courant\n",
                hcfl.cflh)
        @printf(" │            number, and the ONLY thing the iteration count depends on)\n")
        @printf(" │      grid acoustic anisotropy h_x/h_z = %.3g:1 -- this scheme's\n",
                hcfl.aniso)
        @printf(" │            advantage is proportional to it; at 1:1 there is none\n")
        hcfl.cflh > 3.0 &&
            @printf(" │      ADVISED restart at this CFL_h: %d (see the warning above)\n",
                    hcfl.m_advised)
    end
    @printf(" │      restart %d, max %d iterations, rtol %.1e, %s\n",
            ws.m, ws.maxiter, ws.rtol,
            warm ? "warm start (from the previous stage)" :
                   "cold start (:imex_warm_start => false)")
    if verify
        # COLD-START count, deliberately: imex_verify_solve runs from zero, so
        # this number is reproducible and comparable between decks. The running
        # cost is the warm one, which :imex_monitor reports.
        @printf(" │      measured: %d iterations to %.1e from a COLD start on a full-spectrum RHS\n",
                siter, ws.rtol)
        # Both norms, labelled. The inf-norm is the one that LOOKS alarming on a
        # big mesh -- it can reach sqrt(N) times the 2-norm figure and still be
        # a converged solve -- so printing it unlabelled next to a tolerance
        # invites exactly the misreading that made the old check fire.
        @printf(" │      applied residual: %.2e in the 2-norm (what GMRES minimises),\n", sres)
        @printf(" │            %.2e in the inf-norm; worst node %.3g x the residual RMS\n",
                sinf, sconc)
        @printf(" │      state single-valued across ranks to %.2e\n", ssv)
        # The iteration count is the entire cost of the scheme, so say what
        # drives it rather than leaving the reader to guess. Measured on two
        # meshes over an 8x range of Δt, it is ~25 x the HORIZONTAL acoustic
        # Courant number that survives the vertical preconditioner -- linear,
        # because the operator is skew and its spectrum is a line segment whose
        # length is that number.
        println(" │      Cost per step is LINEAR in Δt for this reason, so cost per unit")
        println(" │      simulated time approaches a floor: past the point where the 4 rhs!")
        println(" │      evaluations stop dominating the step, a larger Δt buys nothing.")
        if siter > ws.m
            println(" │      (More than one restart cycle, which is fine here: a skew operator")
            println(" │      has no spectral clustering for a longer Krylov polynomial to")
            println(" │      exploit, so raising :imex_restart buys a few percent at most.)")
        end
    else
        println(" │      self-check SKIPPED (:imex_verify => false)")
    end

    if verify
        println(" │")
        println(" │  Operator self-check:")
        @printf(" │      f_imp(qe) = %.1e   (must be exactly 0: the split cannot disturb balance)\n", wb)
        if vfast !== nothing
            @printf(" │      reduces to the vertical operator on a horizontally uniform field: %.2e%s\n",
                    vfast.rel_vertical,
                    vfast.theta_compared ? "" :
                      "  (rho and rho_w only -- the vertical kernel has no advective Theta row)")
            @printf(" │      horizontal momentum response to a field varying in x: %.3g (must be > 0)\n",
                    vfast.horiz_response)
        end
        if !isnan(spec[1])
            @printf(" │      vertical spectrum: max|Im λ| = %.3g 1/s (c/Δz_min = %.3g, κ = %.2f)\n",
                    spec[1], spec[3], R.kappa)
            @printf(" │                        max(Re)/max|Im| = %+.2e (hyperbolic: expect ~0)\n",
                    spec[2])
        end
    end

    println(" │")
    println(" │  Stability on the reachable wedge (see ark_wedge_amplification):")
    @printf(" │      explicit half %.3g 1/s  = advection %.3g + diffusion %.3g\n",
            R.rate_exp, R.rate_adv, R.rate_visc)
    @printf(" │      implicit half %.3g 1/s  (acoustics, all three directions)\n", R.rate_imp)
    @printf(" │      |v| used: %.1f m/s %s;  Mach %.3g -> wedge opening\n",
            R.uref, uwhere, mach)
    @printf(" │      (zE, zI) = (%.3f, %.3f);  max|R| on the wedge = %.6f\n",
            Δt * R.rate_exp, Δt * R.rate_imp, wamp[1])
    @printf(" │      neutral up to Δt = %.4g s; this run is at %.0f%% of it\n",
            wdt, wdt > 0 ? 100 * Δt / wdt : Inf)
    @printf(" │      for contrast, over the full RECTANGLE: %.6f\n", jamp)
    if jamp > 1 + 1.0e-6 && wamp[1] <= 1 + 1.0e-6
        println(" │      -- i.e. this tableau WOULD be refused by HEVI's criterion and is")
        println(" │      fine here. That is not a relaxation of the test, it is a different")
        println(" │      set: HEVI's two halves are loaded by independent wavenumbers, this")
        println(" │      scheme's by the same one. See ark_wedge_amplification.")
    end
    if wamp[1] > 1 + 1.0e-6
        @printf(" │      WARNING: this amplifies %.4g%% per step (%.3g 1/s) at the largest\n",
                100 * (wamp[1] - 1), log(wamp[1]) / Δt)
        @printf(" │      point of the wedge, (zE,zI) = (%.3f, %.3f). Growth that slow presents\n",
                wamp[2], wamp[3])
        println(" │      as a blow-up at a fixed model time, nearly independent of Δt, that")
        println(" │      moves with the rank count. Drop Δt, or set :imex_stability_guard")
        println(" │      => :error to make this fatal.")
    elseif wdt > 0 && Δt / wdt > 0.85
        println(" │      WARNING: no margin. The advective rate this is built on assumes the")
        println(" │      flow speed above; if the run exceeds it, the limit moves down.")
    end

    @printf(" │  setup took %.2f s\n", secs)
    println(" └", "─"^66)
    flush(stdout)
    return nothing
end

"""
    imex_jacobian_check(params, op)

Diagnostic (JEXPRESSO_IMEX_JACCHECK=1): compare the implicit operator `A` with the
linearisation of the full `rhs!`, `J v = [rhs(u0 + v) - rhs(u0 - v)] / 2`, on a few
probe fields, at u0 = qe and at qe with the momenta zeroed (no advection by the
background wind). `f_exp = rhs - A` carries `J - A`, so a probe on which the two
disagree by O(1) is a mode the explicit half sees at acoustic rate.

Probes (all × s(z), s = sin(pi (z - 2 km)/(z_top - 2 km)) above 2 km, 0 below):
  smooth_w   rho*w  ~ sin(2 pi x / Lx)
  bumpP2_w   rho*w  ~ P2(xi_x) in every element (continuous: 1 on faces)
  bumpP2_u   rho*u  ~ P2(xi_x)
  bumpP2_E   E      ~ P2(xi_x)
  bumpP2_rho rho    ~ P2(xi_x)
Printed per row over 3 km < z < z_top - 3 km: |A v|, |J v - A v| / |A v|, and
sigma = <v_r0, (J - A) v>_r0 / <v_r0, v_r0> on the probed row r0 (1/s).
The in-rhs filter is switched off for the evaluations.
"""
const IMEX_JACCHECK_BUILDS = Ref(0)

# JEXPRESSO_FACET_CHECK=1: does every nc facet pair a child face with the parent face
# it actually lies on? For each facet: the largest distance of the child face points
# from the plane of the parent face points, and whether they fall inside its box.
# Ghost-parent facets: only parent points that exist on this rank can be checked.
function imex_facet_geometry_check(params)
    m = params.mesh; ngl = Int(m.ngl); ng2 = ngl^2; C = m.coords; comm = m.parts.comm
    rank = MPI.Comm_rank(comm)
    gid2ip = Dict{Int, Int}(Int(m.ip2gip[ip]) => ip for ip = 1:Int(m.npoin))
    function report(kind, f, cips, pips)
        P = hcat([C[:, p] for p in pips]...); Q = hcat([C[:, c] for c in cips]...)
        lo = minimum(P; dims = 2); hi = maximum(P; dims = 2); span = hi .- lo
        d = argmin(vec(span))                       # the face normal direction
        off = maximum(abs.(Q[d, :] .- 0.5 * (lo[d] + hi[d])))
        out = maximum(max.(lo .- Q, Q .- hi, 0.0))
        (off > 1.0 || out > 1.0) || return 0
        @printf(" [facetcheck] rank %d %s facet %d: child face off the parent plane by %.1f m, outside its box by %.1f m; parent %s..%s child z %.1f..%.1f\n",
                rank, kind, f, off, out, string(round.(vec(lo))), string(round.(vec(hi))), minimum(Q[3, :]), maximum(Q[3, :]))
        return 1
    end
    nbad = 0
    for f = 1:length(m.non_conforming_facets)
        nbad += report("local", f, m.IPc_list[:, f], m.IPp_list[:, f])
    end
    npg = 0; nbadpg = 0
    if hasproperty(m, :non_conforming_facets_parents_ghost)
        for f = 1:length(m.non_conforming_facets_parents_ghost)
            pips = [get(gid2ip, Int(m.pgip_ghost[(f - 1) * ng2 + j]), 0) for j = 1:ng2]
            have = filter(!iszero, pips); npg += 1
            length(have) >= 2 || continue
            # with only a few parent points known the plane test still applies along the normal
            cips = m.IPc_list_pg[:, f]
            Q = hcat([C[:, c] for c in cips]...); P = hcat([C[:, p] for p in have]...)
            spanQ = maximum(Q; dims = 2) .- minimum(Q; dims = 2); d = argmin(vec(spanQ))
            off = maximum(abs.(P[d, :] .- Q[d, 1]))
            if off > 1.0
                nbadpg += 1
                nbadpg <= 6 && @printf(" [facetcheck] rank %d ghost-parent facet %d: known parent points off the child plane (dir %d) by %.1f m; child plane at %.1f\n",
                                       rank, f, d, off, Q[d, 1])
            end
        end
    end
    tot = MPI.Allreduce([nbad, nbadpg, length(m.non_conforming_facets), npg], MPI.SUM, comm)
    rank == 0 && println(" [facetcheck] bad local facets ", tot[1], " of ", tot[3], ", bad ghost-parent facets ", tot[2], " of ", tot[4])
    flush(stdout)
    return nothing
end

# JEXPRESSO_EDGE_HANG=1: points that sit on an EDGE of a coarser element without being
# one of its nodes, and that no nc facet lists as hanging -- an element that touches a
# finer one only along an edge (2:1 across an edge, not a face) leaves them free
function imex_edge_hanging_check(params)
    m = params.mesh; ngl = Int(m.ngl); npoin = Int(m.npoin); comm = m.parts.comm
    C = m.coords; rank = MPI.Comm_rank(comm)
    key(x, y, z) = (round(Int, x * 100), round(Int, y * 100), round(Int, z * 100))
    pt = Dict{NTuple{3, Int}, Int}()
    for ip = 1:npoin; pt[key(C[1, ip], C[2, ip], C[3, ip])] = ip; end
    hang = falses(npoin)
    for f = 1:length(m.non_conforming_facets), i = 1:ngl^2
        c = m.IPc_list[i, f]; c != 0 && c != m.IPp_list[i, f] && (hang[c] = true)
    end
    if hasproperty(m, :non_conforming_facets_parents_ghost)
        for f = 1:length(m.non_conforming_facets_parents_ghost), i = 1:ngl^2
            c = m.IPc_list_pg[i, f]
            c != 0 && Int(m.ip2gip[c]) != Int(m.pgip_ghost[(f - 1) * ngl^2 + i]) && (hang[c] = true)
        end
    end
    ξ = _algvp_lgl_nodes(ngl)
    sub = sort(unique(vcat([(x - 1) / 2 for x in ξ], [(x + 1) / 2 for x in ξ])))   # child nodes on [-1, 1]
    sub = [x for x in sub if all(abs(x - y) > 1e-10 for y in ξ)]                  # not parent nodes
    corners = ((1, 1, 1), (ngl, 1, 1), (1, ngl, 1), (ngl, ngl, 1), (1, 1, ngl), (ngl, 1, ngl), (1, ngl, ngl), (ngl, ngl, ngl))
    edges = [(a, b) for a = 1:8, b = 1:8 if a < b && count(corners[a] .!= corners[b]) == 1]
    nfree = 0; shown = 0
    for e = 1:Int(m.nelem)
        eset = Set(m.connijk[e, i, j, k] for k = 1:ngl, j = 1:ngl, i = 1:ngl)
        for (a, b) in edges
            pa = m.connijk[e, corners[a]...]; pb = m.connijk[e, corners[b]...]
            for x in sub
                t = (x + 1) / 2
                q = key((1 - t) * C[1, pa] + t * C[1, pb], (1 - t) * C[2, pa] + t * C[2, pb], (1 - t) * C[3, pa] + t * C[3, pb])
                ip = get(pt, q, 0)
                (ip == 0 || ip in eset || hang[ip]) && continue
                nfree += 1
                if shown < 12
                    shown += 1
                    @printf(" [edgehang] rank %d elem %d lvl %d: point ip %d at x %.0f y %.0f z %.0f lies on its edge, not hanging in any facet\n",
                            rank, e, Int(m.ad_lvl[e]), ip, C[1, ip], C[2, ip], C[3, ip])
                end
            end
        end
    end
    nfree = MPI.Allreduce(nfree, MPI.SUM, comm)
    rank == 0 && println(" [edgehang] unconstrained edge points (counted per coarse edge): ", nfree)
    flush(stdout)
    return nothing
end

# JEXPRESSO_PROBE_XYZ="x,y,z": at every IMEX build, what the mesh looks like at that
# point -- the elements around it (level, box), every local point there (ip, gid), and
# every nc facet that lists one of them (child or parent side, hanging or not)
function imex_probe_point(params)
    xyz = parse.(Float64, split(ENV["JEXPRESSO_PROBE_XYZ"], ","))
    m = params.mesh; ngl = Int(m.ngl); npoin = Int(m.npoin); rank = MPI.Comm_rank(m.parts.comm)
    C = m.coords; tol = 1.0
    near(ip) = abs(C[1, ip] - xyz[1]) < tol && abs(C[2, ip] - xyz[2]) < tol && abs(C[3, ip] - xyz[3]) < tol
    ips = [ip for ip = 1:npoin if near(ip)]
    isempty(ips) && return nothing
    out = IOBuffer()
    println(out, " [probe] rank $rank point $(xyz): ips ", join(["$ip(gid $(Int(m.ip2gip[ip])))" for ip in ips], ", "))
    for e = 1:Int(m.nelem)
        lo = fill(Inf, 3); hi = fill(-Inf, 3)
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = m.connijk[e, i, j, k]
            for d = 1:3; lo[d] = min(lo[d], C[d, ip]); hi[d] = max(hi[d], C[d, ip]); end
        end
        all(lo[d] - tol <= xyz[d] <= hi[d] + tol for d = 1:3) || continue
        has = [ip for ip in ips if any(m.connijk[e, i, j, k] == ip for k = 1:ngl, j = 1:ngl, i = 1:ngl)]
        @printf(out, "   elem %5d lvl %d  x %.0f..%.0f y %.0f..%.0f z %.0f..%.0f  holds %s\n",
                e, Int(m.ad_lvl[e]), lo[1], hi[1], lo[2], hi[2], lo[3], hi[3], string(has))
    end
    for (f, ncf) in enumerate(m.non_conforming_facets), i = 1:ngl^2
        c = m.IPc_list[i, f]; p = m.IPp_list[i, f]
        (c in ips || p in ips) || continue
        println(out, "   facet $f (child $(ncf[1]) parent $(ncf[2]) lfid $(ncf[3])) slot $i: child ip $c parent ip $p", c == p ? "" : "  HANGING")
    end
    if hasproperty(m, :non_conforming_facets_parents_ghost)
        for (f, ncf) in enumerate(m.non_conforming_facets_parents_ghost), i = 1:ngl^2
            m.IPc_list_pg[i, f] in ips && println(out, "   ghost-parent facet $f (child $(ncf[1]) lfid $(ncf[2])) slot $i: child ip $(m.IPc_list_pg[i, f])")
        end
    end
    print(String(take!(out))); flush(stdout)
    return nothing
end

function imex_jacobian_check(params, op::HEVIOperator)
    npoin = Int(params.mesh.npoin); neqs = Int(params.neqs)
    nelem = Int(params.mesh.nelem); ngl = Int(params.mesh.ngl)
    qe = params.qp.qe; comm = params.mesh.parts.comm; rank = MPI.Comm_rank(comm)
    X = @view params.mesh.coords[1, :]; Z = @view params.mesh.coords[3, :]
    _ar(v, o) = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(v, o, comm) : v
    xmin = _ar(minimum(X), MPI.MIN); xmax = _ar(maximum(X), MPI.MAX)
    ztop = _ar(maximum(Z), MPI.MAX)
    Lx = xmax - xmin
    # P2 along x inside each element, from the element's own x extent
    p2 = zeros(Float64, npoin)
    conn = params.mesh.connijk
    @inbounds for e = 1:nelem
        x0 = Inf; x1 = -Inf
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = conn[e,i,j,k]; x0 = min(x0, X[ip]); x1 = max(x1, X[ip])
        end
        xc = 0.5 * (x0 + x1); hx = 0.5 * (x1 - x0)
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = conn[e,i,j,k]; ξ = (X[ip] - xc) / hx
            p2[ip] = 0.5 * (3ξ^2 - 1)
        end
    end
    s = [Z[ip] > 2000.0 ? sinpi((Z[ip] - 2000.0) / (ztop - 2000.0)) : 0.0 for ip = 1:npoin]
    win = [(Z[ip] > 3000.0 && Z[ip] < ztop - 3000.0) for ip = 1:npoin]
    ρs = _ar(maximum(abs, @view qe[:, 1]), MPI.MAX)
    Es = _ar(maximum(abs, @view qe[:, 5]), MPI.MAX)
    cs = 300.0
    ε = 1.0e-6
    probes = [("smooth_w",   4, [ε*ρs*cs*sinpi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]),
              ("bumpP2_w",   4, [ε*ρs*cs*p2[ip]*s[ip] for ip = 1:npoin]),
              ("bumpP2_u",   2, [ε*ρs*cs*p2[ip]*s[ip] for ip = 1:npoin]),
              ("bumpP2_E",   5, [ε*Es*p2[ip]*s[ip] for ip = 1:npoin]),
              ("bumpP2_rho", 1, [ε*ρs*p2[ip]*s[ip] for ip = 1:npoin]),
              # the same bumps modulated by the gravest x harmonic of the domain (Bloch K = 2pi/Lx)
              ("P2K1_w",     4, [ε*ρs*cs*p2[ip]*cospi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]),
              ("P2K1_u",     2, [ε*ρs*cs*p2[ip]*cospi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]),
              ("P2K1_E",     5, [ε*Es*p2[ip]*cospi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]),
              ("P2K1_rho",   1, [ε*ρs*p2[ip]*cospi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]),
              ("P2K3_E",     5, [ε*Es*p2[ip]*cospi(6(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin])]
    # JEXPRESSO_IMEX_JACFLOOR=1: probes that live at the floor (exp(-z/1500)), window z < 3 km
    if get(ENV, "JEXPRESSO_IMEX_JACFLOOR", "0") == "1"
        sf = [exp(-Z[ip] / 1500.0) for ip = 1:npoin]
        win .= [Z[ip] < 3000.0 for ip = 1:npoin]
        probes = [("floor_E",   5, [ε*Es*sinpi(2(X[ip]-xmin)/Lx)*sf[ip] for ip = 1:npoin]),
                  ("floor_rho", 1, [ε*ρs*sinpi(2(X[ip]-xmin)/Lx)*sf[ip] for ip = 1:npoin]),
                  ("floor_u",   2, [ε*ρs*cs*sinpi(2(X[ip]-xmin)/Lx)*sf[ip] for ip = 1:npoin]),
                  ("floor_w",   4, [ε*ρs*cs*sinpi(2(X[ip]-xmin)/Lx)*sf[ip]*min(1.0, Z[ip]/500.0) for ip = 1:npoin]),
                  ("floorP2_E", 5, [ε*Es*p2[ip]*sf[ip] for ip = 1:npoin]),
                  ("floorP2_u", 2, [ε*ρs*cs*p2[ip]*sf[ip] for ip = 1:npoin])]
    end
    ljacloc = get(ENV, "JEXPRESSO_IMEX_JACLOC", "0") == "1"
    ljacloc && get(ENV, "JEXPRESSO_IMEX_JACFLOOR", "0") != "1" && (probes = [probes[1], ("smooth_E", 5, [ε*Es*sinpi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]),
                          ("smooth_E0", 5, [ε*Es*s[ip] for ip = 1:npoin]), ("smooth_w0", 4, [ε*ρs*cs*s[ip] for ip = 1:npoin])])
    # JEXPRESSO_IMEX_JACLOC=1: where does J v - A v live? 0 away from nc facets,
    # 1 in an element of an nc facet, 2 parent-face point, 3 hanging point
    cls = zeros(Int8, npoin)
    if ljacloc && hasproperty(params.mesh, :non_conforming_facets)
        m = params.mesh
        for ncf in m.non_conforming_facets, e in (ncf[1], ncf[2]), k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = conn[e,i,j,k]; cls[ip] = max(cls[ip], Int8(1))
        end
        for idx = 1:length(m.non_conforming_facets), i = 1:ngl^2
            c = m.IPc_list[i, idx]; p = m.IPp_list[i, idx]
            cls[p] = max(cls[p], Int8(2)); c != p && (cls[c] = Int8(3))
        end
    end
    names = ("rho", "rho_u", "rho_v", "rho_w", "E", "rho_qt")
    nrow  = 6 in op.vars ? 6 : 5
    if 6 in op.vars
        Qs = _ar(maximum(abs, @view qe[:, 6]), MPI.MAX)
        push!(probes, ("smooth_qt", 6, [ε*Qs*sinpi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]))
        push!(probes, ("bumpP2_qt", 6, [ε*Qs*p2[ip]*s[ip] for ip = 1:npoin]))
    end
    saved = FILTER_IN_RHS[]; FILTER_IN_RHS[] = false
    # JACLOC: how far is rhs!'s projection (conformity4ncf_q!, mass-weighted) from the
    # identity on smooth fields, and from A's (scatter = interpolation at hanging points)?
    if ljacloc && get(params.inputs, :ladapt, false) == true
        m = params.mesh
        Q = zeros(Float64, npoin, neqs)
        Q[:, 1] .= @view qe[:, 1]; Q[:, 5] .= @view qe[:, 5]
        Q[:, 2] .= [sinpi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]
        Q[:, 3] .= [sinpi(2(X[ip]-xmin)/Lx) for ip = 1:npoin]
        Q[:, 4] .= [X[ip] for ip = 1:npoin]
        TQ = copy(Q)
        conformity4ncf_q!(TQ, params.rhs_el_tmp, @view(params.utmp[:,1:neqs]), params.vaux,
                          params.g_dss_cache, m.SD, params.QT, m.connijk, m, params.Minv,
                          params.metrics.Je, params.ω, params.AD, params.q_el, params.q_el_pro,
                          params.cache_ghost_p, params.q_ghost_p, params.cache_ghost_c, params.q_ghost_c,
                          params.interp; neqs = neqs)
        SQ = copy(Q)
        for q = 1:neqs
            DSS_nc_scatter_rhs!(@view(SQ[:, q]), params.SD, params.QT, m.non_conforming_facets,
                                m.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                params.q_el, params.q_el_pro, params.q_ghost_c,
                                m.IPc_list, m.IPp_list, m.IPp_list_cg, m.gip2ip, m.cgip_local, ngl-1, params.interp)
        end
        for (q, lab) in ((1, "rho_e"), (5, "E_e"), (2, "sin*s"), (3, "sin(x)"), (4, "x"))
            sc = maximum(abs, @view Q[:, q])
            for (R, rl) in ((TQ, "T"), (SQ, "S"))
                d = abs.(@view(R[:, q]) .- @view(Q[:, q])); ip = argmax(d)
                cm = zeros(4); for i = 1:npoin; cm[cls[i]+1] = max(cm[cls[i]+1], d[i]); end
                println(@sprintf("   [projchk] %-6s %s: max|Pq-q|/max|q| %.2e at x %8.1f y %8.1f z %8.1f cls %d | per cls %s",
                                 lab, rl, d[ip]/sc, X[ip], m.coords[2, ip], Z[ip], cls[ip],
                                 join([@sprintf("%.1e", cm[c]/sc) for c = 1:4], " ")))
            end
        end
        flush(stdout)
    end
    # nested non-conformity diagnostic (JEXPRESSO_IMEX_NCDIAG=1)
    if get(ENV, "JEXPRESSO_IMEX_NCDIAG", "0") == "1" && hasproperty(params.mesh, :non_conforming_facets)
        m = params.mesh; ngl_ = Int(m.ngl)
        hang = Dict{Int, Int}()            # hanging point -> first facet index that hangs it
        for (idx, ncf) in enumerate(m.non_conforming_facets)
            for i = 1:ngl_^2
                c = m.IPc_list[i, idx]; c != m.IPp_list[i, idx] && !haskey(hang, c) && (hang[c] = idx)
            end
        end
        nnest = 0; nbad = 0; lv = Int[]
        for (idx, ncf) in enumerate(m.non_conforming_facets)
            push!(lv, Int(m.ad_lvl[ncf[2]]))
            for j = 1:ngl_^2
                p = m.IPp_list[j, idx]
                if haskey(hang, p)
                    nnest += 1
                    hang[p] > idx && (nbad += 1)   # scatter: the parent is set by a LATER facet
                end
            end
        end
        cnt = Dict{Int,Int}(); for l in lv; cnt[l] = get(cnt, l, 0) + 1; end
        sorted = issorted(lv)
        println(" [ncdiag] rank ", rank, ": ", length(m.non_conforming_facets), " nc facets, parent levels ", cnt,
                ", sorted coarse->fine: ", sorted, ", parent points that are themselves hanging: ", nnest,
                " (set by a later facet: ", nbad, ")")
        flush(stdout)
    end
    # JEXPRESSO_IMEX_DUMPAV=1: per-rank dump keyed by global point id, to compare an
    # assembly across partitions: gip x y z M Minv and A v for a smooth probe
    if get(ENV, "JEXPRESSO_IMEX_DUMPAV", "0") == "1"
        v1 = probes[1][3]; vE = [ε*Es*sinpi(2(X[ip]-xmin)/Lx)*s[ip] for ip = 1:npoin]
        u0 = zeros(Float64, npoin * neqs)
        @inbounds for ieq = 1:neqs, ip = 1:npoin
            u0[(ieq - 1) * npoin + ip] = qe[ip, ieq]
        end
        up = copy(u0); @inbounds for ip = 1:npoin; up[3*npoin + ip] += v1[ip]; up[4*npoin + ip] += vE[ip]; end
        a0 = zeros(Float64, npoin * neqs); a1 = similar(a0)
        hevi_fast_rhs!(a0, u0, params, op); hevi_fast_rhs!(a1, up, params, op)
        Y = @view params.mesh.coords[2, :]
        fn = joinpath(params.inputs[:output_dir], "avdump_rank$(rank).txt")
        open(fn, "w") do io
            for ip = 1:npoin
                println(io, Int(params.mesh.ip2gip[ip]), " ", X[ip], " ", Y[ip], " ", Z[ip], " ",
                        params.M[ip], " ", params.Minv[ip], " ",
                        a1[ip] - a0[ip], " ", a1[3*npoin+ip] - a0[3*npoin+ip], " ", a1[4*npoin+ip] - a0[4*npoin+ip], " ",
                        Int(params.mesh.gip2owner[ip]))
            end
        end
        rank == 0 && println(" [jaccheck] dumped A v per rank to ", fn)
    end
    for (state, zero_mom) in (("qe", false), ("qe, momenta = 0", true))
        u0 = zeros(Float64, npoin * neqs)
        @inbounds for ieq = 1:neqs, ip = 1:npoin
            u0[(ieq - 1) * npoin + ip] = (zero_mom && 2 <= ieq <= 4) ? 0.0 : qe[ip, ieq]
        end
        rank == 0 && println("\n [jaccheck] u0 = ", state)
        for (pname, r0, vr) in probes
            up = copy(u0); um = copy(u0)
            off0 = (r0 - 1) * npoin
            @inbounds for ip = 1:npoin
                up[off0 + ip] += vr[ip]; um[off0 + ip] -= vr[ip]
            end
            fp = zeros(Float64, npoin * neqs); fm = similar(fp)
            rhs!(fp, copy(up), params, 0.0); rhs!(fm, copy(um), params, 0.0)
            # A v: the operator is linear in u - qe
            ap = zeros(Float64, npoin * neqs); am = similar(ap)
            hevi_fast_rhs!(ap, up, params, op); hevi_fast_rhs!(am, um, params, op)
            if ljacloc && !zero_mom
                for r in (get(ENV, "JEXPRESSO_IMEX_JACFLOOR", "0") == "1" ? (1, 2, 4, 5) : (r0 == 4 ? (1, 5) : (4, 2)))
                    off = (r - 1) * npoin
                    sAc = zeros(4); sDc = zeros(4); ncl = zeros(Int, 4); errs = Tuple{Float64,Int}[]
                    @inbounds for ip = 1:npoin
                        win[ip] || continue
                        a = 0.5 * (ap[off+ip] - am[off+ip]); jv = 0.5 * (fp[off+ip] - fm[off+ip])
                        c = cls[ip] + 1; sAc[c] += a^2; sDc[c] += (jv - a)^2; ncl[c] += 1
                        push!(errs, (abs(jv - a), ip))
                    end
                    println(@sprintf("   [jacloc] %-9s row %-5s", pname, names[r]),
                            join([@sprintf(" | cls%d n %6d |Av| %.2e |J-A| %.2e", c-1, ncl[c], sqrt(sAc[c]), sqrt(sDc[c])) for c = 1:4]))
                    sort!(errs; rev = true)
                    for (e_, ip) in errs[1:min(6, end)]
                        a = 0.5 * (ap[off+ip] - am[off+ip]); jv = 0.5 * (fp[off+ip] - fm[off+ip])
                        println(@sprintf("      ip %6d x %8.1f y %8.1f z %8.1f cls %d  Av %+.3e Jv %+.3e", ip, X[ip],
                                         params.mesh.coords[2, ip], Z[ip], cls[ip], a, jv))
                    end
                end
            end
            line = @sprintf("   %-11s", pname)
            for r = 1:nrow
                off = (r - 1) * npoin
                sA = 0.0; sD = 0.0
                @inbounds for ip = 1:npoin
                    win[ip] || continue
                    a = 0.5 * (ap[off+ip] - am[off+ip]); jv = 0.5 * (fp[off+ip] - fm[off+ip])
                    sA += a^2; sD += (jv - a)^2
                end
                sA = _ar(sA, MPI.SUM); sD = _ar(sD, MPI.SUM)
                line *= @sprintf(" | %s |Av| %.2e |Jv-Av|/|Av| %.3f", names[r], sqrt(sA), sA > 0 ? sqrt(sD / sA) : NaN)
            end
            num = 0.0; numA = 0.0; den = 0.0
            @inbounds for ip = 1:npoin
                win[ip] || continue
                a = 0.5 * (ap[off0+ip] - am[off0+ip]); jv = 0.5 * (fp[off0+ip] - fm[off0+ip])
                num += vr[ip] * (jv - a); numA += vr[ip] * a; den += vr[ip]^2
            end
            num = _ar(num, MPI.SUM); numA = _ar(numA, MPI.SUM); den = _ar(den, MPI.SUM)
            line *= @sprintf(" || sigma(J-A) %+.3e  sigma(A) %+.3e 1/s", num / den, numA / den)
            rank == 0 && println(line)
        end
    end
    FILTER_IN_RHS[] = saved
    flush(stdout)
    return nothing
end
