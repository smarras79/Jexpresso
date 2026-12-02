#=============================================================================
 ark.jl -- linearly-implicit additive Runge-Kutta (IMEX) integrators,
 registered as OrdinaryDiffEq algorithms.

 WHY NOT KenCarp4 / ARS343 OUT OF OrdinaryDiffEq
 -----------------------------------------------
 OrdinaryDiffEq's IMEX solvers assume the implicit part is nonlinear: they run
 a Newton iteration, form W = I - γΔt J, and hand W to a LinearSolve
 algorithm. Getting our column structure through that stack means teaching it
 about a Jacobian that is block-banded per column and distributed over MPI --
 fighting three layers of abstraction to arrive somewhere we can reach
 directly. Our implicit part is *linear by construction* (it is the acoustic
 operator linearised about the reference state), so each stage is one direct
 banded solve. No Newton, no convergence tuning, no W assembly.

 What we keep from OrdinaryDiffEq is everything else, and it is not small:
 `solve`, `init`/`step!`/`solve!`, the CallbackSet, tstops, saveat, the
 pre-compilation pass in TimeIntegrators.jl, and the restart/diagnostics/LES
 statistics callbacks all keep working untouched, because a HEVI run is still
 an ordinary `solve(prob, alg; ...)` -- only `alg` changes.

 THE CONTRACT WITH `p`
 ---------------------
 The algorithm reaches the implicit operator through the ODE parameter
 object, which in Jexpresso is `params`. `ark_hooks(alg, p)` resolves which
 field carries them -- `p.hevi` for HEVI_ARK, `p.imex` for IMEX_ARK -- once at
 `init`, and the stepper then only ever sees:

     hooks.fimp!(du, u, p, t)          f_imp evaluated at u
     hooks.solve!(dst, src, p, gdt)    dst = (I - gdt*A)^-1 (src - qref) + qref

 That is the whole interface, which is why the same stepper drives both the
 vertically-implicit split (whose solve is a banded LU per column) and the
 fully 3D one (whose solve is a preconditioned Krylov iteration). Anything
 supplying those two functions can be integrated by this file.

 `f_exp` is never written down: it is `f(u) - f_imp(u)`, evaluated as a
 subtraction. That is one extra (cheap) operator application per stage, in
 exchange for the guarantee that the two halves sum to the explicit RHS
 exactly -- no source term, boundary condition or closure can go missing in
 the split, whatever the deck turns on.

 CHOOSING A TABLEAU
 ------------------
 The instinct is to judge the explicit half on its own, by the imaginary-axis
 radius of its stability polynomial divided by the RHS evaluations per step.
 THAT IS THE WRONG NUMBER, and it is wrong in a way that is expensive to find
 out by running:

     scheme    order  RHS/step  imag. radius  radius/RHS   joint dt_max
     ARS111      1       1          0.00         0.00       unstable
     ARS121      1       2          1.00         0.50       0.038 s
     ARS222      2       2          0.00         0.00       unstable
     ARS232      2       3          1.73         0.58       0.052 s   <- default
     ARS343      3       4          2.83         0.71       0.0004 s
     ARS443      3       4          1.57         0.39       0.059 s

 The two right-hand columns rank the family DIFFERENTLY, and the second one is
 the one that decides whether a run survives. A HEVI acoustic mode with
 horizontal wavenumber kx and vertical wavenumber kz loads both halves at the
 same time -- zE = dt*c*kx on the explicit half, zI = dt*c*kz on the implicit
 one -- so what has to sit inside the unit disc is the joint amplification
 factor over the whole (zE, zI) rectangle the mesh can support, not the value
 on either axis. ark_joint_amplification measures it; ark_imaginary_radius
 measures the zI = 0 edge, which for HEVI is precisely the mode that does not
 matter.

 ARS343 has the best explicit radius in the family and is unusable here: once
 zI > 0, |R| > 1 for EVERY zE > 0. It was the default in this file until the
 joint region was measured, and the symptom was not obviously a tableau
 problem -- max|R| = 1.024 at dt = 0.03 is a 2.4% growth per step, slow enough
 that the run blew up at a fixed MODEL time (~15 s) almost independently of
 dt, and marginal enough that changing the rank count moved the blow-up by ten
 seconds. Both of those read as an MPI or formulation bug, not as a tableau.

 ARS222 is a second trap for a second reason: its explicit half is Heun's
 method, unstable everywhere on the imaginary axis. Fine for a
 diffusion-dominated test, wrong for advection.

 The joint numbers above are measured on the rtb_hevi mesh (explicit half
 26.6 /s, implicit half 69.5 /s) by ark_joint_dt_max, not quoted. Redo them
 for a new mesh: the ranking depends on the ratio of the two rates. The setup
 report does exactly this and refuses to run a combination that amplifies.

 For reference, CarpenterKennedy2N54 has radius 3.34 over 5 RHS and is stable
 at dt = 0.02 on that mesh; ARS232 at 0.052 s over 3 RHS is 3.5x its
 wall-clock.
=============================================================================#

# OrdinaryDiffEq v6.60+ split its internals into OrdinaryDiffEqCore. Resolve
# the module once so this file works against either layout.
const _ODEC = isdefined(OrdinaryDiffEq, :OrdinaryDiffEqCore) ?
              OrdinaryDiffEq.OrdinaryDiffEqCore : OrdinaryDiffEq

"""
    ARKTableau

An additive Runge-Kutta pair. `aE`/`bE`/`cE` drive the explicit half,
`aI`/`bI`/`cI` the implicit half; `aI` is lower triangular with a constant
diagonal `γ`, which is what lets one banded factorisation serve every stage
of every step.

`stiffly_accurate` records that both halves finish with `b == a[s, :]`, so
the last stage value *is* the step's answer. That saves one full RHS
evaluation per step, because the last stage's evaluation doubles as the next
step's first-same-as-last.
"""
struct ARKTableau
    name::Symbol
    s::Int
    order::Int
    γ::Float64
    aE::Matrix{Float64}
    aI::Matrix{Float64}
    bE::Vector{Float64}
    bI::Vector{Float64}
    cE::Vector{Float64}
    cI::Vector{Float64}
    stiffly_accurate::Bool
end

function _mk_tableau(name, order, aE, aI, bE, bI)
    s  = size(aE, 1)
    cE = vec(sum(aE, dims = 2))
    cI = vec(sum(aI, dims = 2))
    γ  = aI[s, s]
    sa = isapprox(bE, aE[s, :]; atol = 1e-14) &&
         isapprox(bI, aI[s, :]; atol = 1e-14) &&
         isapprox(cE[s], 1.0; atol = 1e-14)
    return ARKTableau(name, s, order, γ, aE, aI, bE, bI, cE, cI, sa)
end

"""
    ark_tableau(name::Symbol) -> ARKTableau

Ascher-Ruuth-Spiteri IMEX pairs (Appl. Numer. Math. 25, 1997). Naming follows
their ARS(s_explicit, s_implicit, order) convention.
"""
function ark_tableau(name::Symbol)
    if name === :ARS111
        aE = [0.0 0.0; 1.0 0.0]
        aI = [0.0 0.0; 0.0 1.0]
        return _mk_tableau(:ARS111, 1, aE, aI, [1.0, 0.0], [0.0, 1.0])

    elseif name === :ARS121
        aE = [0.0 0.0; 1.0 0.0]
        aI = [0.0 0.0; 0.0 1.0]
        return _mk_tableau(:ARS121, 1, aE, aI, [0.0, 1.0], [0.0, 1.0])

    elseif name === :ARS122
        aE = [0.0 0.0; 0.5 0.0]
        aI = [0.0 0.0; 0.0 0.5]
        return _mk_tableau(:ARS122, 2, aE, aI, [0.0, 1.0], [0.0, 1.0])

    elseif name === :ARS222
        γ = (2.0 - sqrt(2.0)) / 2.0
        δ = 1.0 - 1.0 / (2.0 * γ)
        aE = [0.0 0.0 0.0; γ 0.0 0.0; δ (1.0-δ) 0.0]
        aI = [0.0 0.0 0.0; 0.0 γ 0.0; 0.0 (1.0-γ) γ]
        return _mk_tableau(:ARS222, 2, aE, aI, [δ, 1.0-δ, 0.0], [0.0, 1.0-γ, γ])

    elseif name === :ARS232
        γ = (2.0 - sqrt(2.0)) / 2.0
        δ = -2.0 * sqrt(2.0) / 3.0
        aE = [0.0 0.0 0.0; γ 0.0 0.0; δ (1.0-δ) 0.0]
        aI = [0.0 0.0 0.0; 0.0 γ 0.0; 0.0 (1.0-γ) γ]
        return _mk_tableau(:ARS232, 2, aE, aI, [0.0, 1.0-γ, γ], [0.0, 1.0-γ, γ])

    elseif name === :ARS343
        γ  = 0.4358665215084590
        b1 = -1.5*γ*γ + 4.0*γ - 0.25
        b2 =  1.5*γ*γ - 5.0*γ + 1.25
        a31, a32 = 0.3212788860, 0.3966543747
        a41, a42, a43 = -0.105858296, 0.5529291479, 0.5529291479
        aE = [0.0 0.0 0.0 0.0
              γ   0.0 0.0 0.0
              a31 a32 0.0 0.0
              a41 a42 a43 0.0]
        aI = [0.0 0.0        0.0 0.0
              0.0 γ          0.0 0.0
              0.0 (1.0-γ)/2  γ   0.0
              0.0 b1         b2  γ]
        return _mk_tableau(:ARS343, 3, aE, aI, [0.0, b1, b2, γ], [0.0, b1, b2, γ])

    elseif name === :ARS443
        aE = [0.0     0.0     0.0  0.0  0.0
              0.5     0.0     0.0  0.0  0.0
              11/18   1/18    0.0  0.0  0.0
              5/6    -5/6     0.5  0.0  0.0
              0.25    1.75    0.75 -1.75 0.0]
        aI = [0.0  0.0   0.0   0.0  0.0
              0.0  0.5   0.0   0.0  0.0
              0.0  1/6   0.5   0.0  0.0
              0.0 -0.5   0.5   0.5  0.0
              0.0  1.5  -1.5   0.5  0.5]
        return _mk_tableau(:ARS443, 3, aE, aI,
                           [0.25, 1.75, 0.75, -1.75, 0.0], [0.0, 1.5, -1.5, 0.5, 0.5])
    end
    error("unknown ARK tableau :$name -- available: :ARS111 :ARS121 :ARS122 ",
          ":ARS222 :ARS232 :ARS343 :ARS443")
end

"""
    ark_stability_polynomial(tab) -> Vector{Float64}

Coefficients of the explicit half's stability function, `R(z) = Σ p[k] z^(k-1)`.
Used by `ark_imaginary_radius` and by the setup report, so the deck's choice
of tableau can be judged against the Δt it is being run at rather than
against a remembered rule of thumb.
"""
function ark_stability_polynomial(tab::ARKTableau)
    s = tab.s
    p = [1.0]
    v = ones(Float64, s)
    for _ = 1:s
        push!(p, dot(tab.bE, v))
        v = tab.aE * v
    end
    return p
end

"""
    ark_joint_amplification(tab, zEmax, zImax; n = 321) -> Float64

The IMEX figure of merit: `max |R(i·zE, i·zI)|` over the rectangle
`[0, zEmax] x [0, zImax]` of the imaginary axes.

WHY `ark_imaginary_radius` IS THE WRONG NUMBER FOR A SPLIT SCHEME
----------------------------------------------------------------
The explicit half's imaginary radius is what an explicit scheme's step size is
judged by, and it is silently misleading for an ARK pair. A HEVI acoustic mode
with horizontal wavenumber kx and vertical kz puts `zE = Δt·c·kx` on the
explicit half and `zI = Δt·c·kz` on the implicit one AT THE SAME TIME, and the
joint amplification factor is not the explicit one:

    ARS343   zI = 0:  zE stable to 2.828      <- the number that reads "best"
             zI > 0:  |R| > 1 for EVERY zE > 0

ARS343 is the best of the ARS family on the explicit axis and unusable for
HEVI. The mesh supports every (kx, kz) pair, so the whole rectangle has to be
inside the unit disc, not just its two edges.

The failure this catches is mild and slow, which is what makes it worth
automating: on the rtb_hevi case at Δt = 0.03, ARS343 gives max|R| = 1.024,
a 2.4% growth PER STEP that takes ~17 s of model time to reach amplitudes the
equation of state chokes on. It presents as a blow-up at a fixed physical
time, nearly independent of Δt, and it is marginal enough that round-off --
the rank count -- moves the blow-up by ten seconds. Nothing about that reads
as "wrong tableau" from the output.

The rectangle is sampled rather than solved because the stable set is not
simply connected in `zE` (ARS343 is stable, then unstable, then stable again),
so bisecting for a boundary reports a number that is not a limit.
"""
# |R(zE, zI)| at zE = i*e, zI = i*i with the s x s stage solve on the stack (StaticArrays): the
# setup report's wedge / joint scans do ~10^5 of these per mesh (the heap version took ~1.7 s per
# AMR rebuild). Same formula; the small LU may differ from LAPACK's in the last bits.
# JEXPRESSO_ARK_STATIC=0 keeps the heap version.
const ARK_STATIC = Ref(get(ENV, "JEXPRESSO_ARK_STATIC", "1") == "1")
_ark_static(tab::ARKTableau) = _ark_static(tab, Val(tab.s))
_ark_static(tab::ARKTableau, ::Val{S}) where {S} =
    (SMatrix{S, S, Float64}(tab.aE), SMatrix{S, S, Float64}(tab.aI), SVector{S, Float64}(tab.bE), SVector{S, Float64}(tab.bI))
@inline function _ark_amp_static(aE::SMatrix{S, S, Float64}, aI::SMatrix{S, S, Float64},
                                 bE::SVector{S, Float64}, bI::SVector{S, Float64}, e, i) where {S}
    zE = im * e
    zI = im * i
    A = SMatrix{S, S, ComplexF64}(I) - zE * aE - zI * aI
    Y = A \ ones(SVector{S, ComplexF64})
    return abs(1 + zE * sum(bE .* Y) + zI * sum(bI .* Y))
end
function _ark_joint_static(st, zEmax, zImax, n)
    r = 0.0
    for e in range(0.0, Float64(zEmax); length = n), i in range(0.0, Float64(zImax); length = n)
        r = max(r, _ark_amp_static(st..., e, i))
    end
    return r
end
function _ark_wedge_static(st, zEm, zIm, M, n)
    amp = 0.0; aE = 0.0; aI = 0.0
    for i in range(0.0, zIm; length = n)
        emax = min(M * i, zEm)
        ne = max(2, ceil(Int, n * emax / max(zEm, eps())))
        for e in range(0.0, emax; length = ne)
            r = _ark_amp_static(st..., e, i)
            r > amp && (amp = r; aE = e; aI = i)
        end
    end
    for e in range(0.0, zEm; length = n)
        r = _ark_amp_static(st..., e, 0.0)
        r > amp && (amp = r; aE = e; aI = 0.0)
    end
    return (amp, aE, aI)
end

function ark_joint_amplification(tab::ARKTableau, zEmax::Real, zImax::Real; n::Int = 321)
    ARK_STATIC[] && return _ark_joint_static(_ark_static(tab), zEmax, zImax, n)
    s = tab.s
    r = 0.0
    for e in range(0.0, Float64(zEmax); length = n), i in range(0.0, Float64(zImax); length = n)
        zE = im * e
        zI = im * i
        Y  = (I(s) - zE * tab.aE - zI * tab.aI) \ ones(ComplexF64, s)
        r  = max(r, abs(1 + zE * sum(tab.bE .* Y) + zI * sum(tab.bI .* Y)))
    end
    return r
end

"""
    ark_joint_dt_max(tab, rate_exp, rate_imp; rtol = 1e-4, hi = nothing) -> Float64

Largest Δt for which `ark_joint_amplification(tab, Δt·rate_exp, Δt·rate_imp)`
stays at 1. `rate_exp` and `rate_imp` are the largest eigenvalue magnitudes
(1/s) the explicit and implicit halves see on this mesh.
"""
function ark_joint_dt_max(tab::ARKTableau, rate_exp::Real, rate_imp::Real;
                          rtol::Real = 1.0e-4, hi::Union{Nothing,Real} = nothing,
                          n::Int = 161)
    ok(dt) = ark_joint_amplification(tab, dt * rate_exp, dt * rate_imp; n = n) <= 1 + 1.0e-9
    lo = 1.0e-8
    ok(lo) || return 0.0

    # BRACKET FIRST, then bisect. This used to take a fixed `hi = 0.5` and
    # bisect inside it, which silently returns the CAP rather than the limit
    # whenever the true limit is above it -- and 0.5 is not a large number
    # here: on hevi_10x1x50 the answer is 0.357, well inside it, but the same
    # tableau at rate_exp = 1 returns 0.4999 for both ARS232 and ARS443, which
    # is the cap and not a property of either method. A capped value is
    # indistinguishable from a real one in the setup report, and it errs
    # towards saying a Δt is safe.
    h = hi === nothing ? 1.0e-7 : Float64(hi)
    if hi === nothing
        while ok(h)
            h *= 2.0
            h > 1.0e8 && return h    # unconditionally stable in this direction
        end
        lo = 0.5 * h
    end

    # Relative tolerance: an absolute one is meaningless across limits that
    # span 1e-4 to 1e2 in the tableaux this is called on.
    while h - lo > rtol * max(lo, eps())
        m = 0.5 * (lo + h)
        ok(m) ? (lo = m) : (h = m)
    end
    return lo
end

"""
    ark_wedge_amplification(tab, zEmax, zImax, mach; n = 241) -> (amp, zE, zI)

The IMEX figure of merit for a split whose implicit half takes **all** of the
acoustics: `max |R(i·zE, i·zI)|` over the WEDGE

    { (zE, zI) : 0 <= zI <= zImax,  0 <= zE <= min(mach·zI, zEmax) }
    ∪  the zI = 0 edge, 0 <= zE <= zEmax

rather than over the full rectangle. Returns the amplification and where it
was attained.

WHY THE RECTANGLE IS THE WRONG SET ONCE THE SPLIT IS FULLY THREE-DIMENSIONAL
---------------------------------------------------------------------------
`ark_joint_amplification` scans the whole rectangle `[0,zEmax] x [0,zImax]`,
and for HEVI that is exactly right: there `zE` is the HORIZONTAL acoustic
rate `Δt·c·kx` and `zI` the VERTICAL one `Δt·c·kz`, the mesh supports every
`(kx, kz)` pair independently, so every corner of the rectangle is a mode the
run actually has.

Move all three directions of the acoustics to the implicit half and that stops
being true. What is left explicit is advection, `zE = Δt·|v|·k`, and the SAME
wavenumber `k` puts `zI = Δt·c·k` on the implicit half at the same time. The
two are locked together by the Mach number:

    zE / zI = |v| / c

so the reachable set is a wedge of opening `mach`, not a rectangle. Its one
detached piece is the `zI = 0` edge -- the entropy and vorticity modes, which
are advected and carry no acoustic partner.

This is not a technicality; it reverses the ranking of the family. Measured
here (see `test/imex3d/test_wedge_stability.jl`, which recomputes them):

    tableau   RHS/step   rectangle, sup over zI      wedge at mach <= 0.3
    ARS232        3      neutral                     zE <= 1.15
    ARS443        4      neutral                     zE <= 1.57
    ARS343        4      amplifies for zE > 0.07     zE <= 2.83

Per RHS evaluation -- which is what converts into wall-clock -- that is 0.38,
0.39 and 0.71. ARS343 is not marginally better here, it is nearly twice the
step per unit work, and its wedge limit is its full explicit imaginary radius:
at these Mach numbers the acoustic coupling costs it nothing at all.

ARS343 is unusable for HEVI and the best of the family here, for the same
reason in both cases: its unstable region sits at `zI` of order 1 with `zE`
of order 1 too. HEVI puts modes there. A fully 3D split cannot -- reaching
`zE = 1` costs `zI = 1/mach >= 3`, and by then the L-stable implicit half has
damped the mode by an order of magnitude.

`mach` should be an upper bound on `|v|/c` over the run, not its initial
value: it is the ONE input here that grows as the flow develops.
"""
function ark_wedge_amplification(tab::ARKTableau, zEmax::Real, zImax::Real,
                                 mach::Real; n::Int = 241)
    ARK_STATIC[] && return _ark_wedge_static(_ark_static(tab), Float64(zEmax), Float64(zImax), Float64(mach), n)
    s   = tab.s
    zEm = Float64(zEmax); zIm = Float64(zImax); M = Float64(mach)
    amp = 0.0; aE = 0.0; aI = 0.0

    @inline function _amp(e, i)
        zE = im * e
        zI = im * i
        Y  = (I(s) - zE * tab.aE - zI * tab.aI) \ ones(ComplexF64, s)
        return abs(1 + zE * sum(tab.bE .* Y) + zI * sum(tab.bI .* Y))
    end

    for i in range(0.0, zIm; length = n)
        emax = min(M * i, zEm)
        # `emax` shrinks to zero at the wedge apex, so a fixed sample count
        # there would spend the whole budget resolving nothing. Scale it, but
        # keep at least two points so the edge itself is always sampled.
        ne = max(2, ceil(Int, n * emax / max(zEm, eps())))
        for e in range(0.0, emax; length = ne)
            r = _amp(e, i)
            r > amp && (amp = r; aE = e; aI = i)
        end
    end
    # The advected, non-acoustic modes: zI = 0 is not in the wedge (it is its
    # apex) but the modes are real and this is where the explicit half stands
    # alone, so it is the edge that sets zEmax in the first place.
    for e in range(0.0, zEm; length = n)
        r = _amp(e, 0.0)
        r > amp && (amp = r; aE = e; aI = 0.0)
    end
    return (amp, aE, aI)
end

"""
    ark_wedge_dt_max(tab, rate_exp, rate_imp, mach; rtol = 1e-4) -> Float64

Largest Δt for which `ark_wedge_amplification(tab, Δt·rate_exp, Δt·rate_imp,
mach)` stays at 1. The wedge analogue of `ark_joint_dt_max`, and the number
the 3D IMEX setup report quotes.

Brackets before bisecting, for the reason spelled out in `ark_joint_dt_max`:
a fixed upper cap returns the cap rather than the limit whenever the limit is
above it, and a capped value is indistinguishable from a real one in a report
that a deck's Δt is then chosen against.
"""
function ark_wedge_dt_max(tab::ARKTableau, rate_exp::Real, rate_imp::Real, mach::Real;
                          rtol::Real = 1.0e-4, n::Int = 121)
    ok(dt) = ark_wedge_amplification(tab, dt * rate_exp, dt * rate_imp, mach; n = n)[1] <=
             1 + 1.0e-9
    ok(1.0e-8) || return 0.0

    h = 1.0e-7
    while ok(h)
        h *= 2.0
        h > 1.0e8 && return h        # unconditionally stable in this direction
    end
    lo = 0.5 * h

    while h - lo > rtol * max(lo, eps())
        m = 0.5 * (lo + h)
        ok(m) ? (lo = m) : (h = m)
    end
    return lo
end

"""
    ark_imaginary_radius(tab; tol = 1e-4) -> Float64

Largest `y` for which `|R(iy)| <= 1`: the pure-advection stability limit of
the explicit half, in units of `Δt·λ`.

This is the limit only when the implicit half sees nothing (`zI = 0`), which
for HEVI is exactly the mode that does not matter. Use
`ark_joint_amplification` to judge a tableau; this one is reported alongside
it because the difference between the two is the point.
"""
function ark_imaginary_radius(tab::ARKTableau; tol::Real = 1.0e-4)
    p = ark_stability_polynomial(tab)
    R(y) = abs(sum(c * (im*y)^(k-1) for (k, c) in enumerate(p)))
    R(tol) > 1.0 + 1e-12 && return 0.0
    lo, hi = 0.0, 1.0
    while R(hi) <= 1.0 && hi < 64.0
        lo = hi; hi *= 2.0
    end
    while hi - lo > tol
        mid = 0.5 * (lo + hi)
        R(mid) <= 1.0 ? (lo = mid) : (hi = mid)
    end
    return lo
end

#-----------------------------------------------------------------------------
# The OrdinaryDiffEq algorithm
#-----------------------------------------------------------------------------

"""
    HEVI_ARK(name::Symbol = :ARS232)

Horizontally-explicit / vertically-implicit additive Runge-Kutta.

Drop it into a deck exactly where an explicit integrator went:

    :ode_solver => HEVI_ARK(:ARS232),
    :Δt         => 0.05,

Fixed step only -- the tableaux carry no embedded error estimate, and an
adaptive controller on a turbulence run would chase the SGS noise anyway.
`:ode_adaptive_solver` already defaults to `false`.

WHICH TABLEAU
-------------
Judge one by `ark_joint_amplification`, never by the explicit half's imaginary
radius: a HEVI acoustic mode loads BOTH halves at once, and the two figures of
merit rank the family differently. Measured on the rtb_hevi mesh, where the
explicit half sees 26.6 /s and the implicit half 69.5 /s:

    tableau   RHS/step   explicit radius   joint Δt_max   wall-clock to t=700
    ARS232        3           1.732           0.052 s        1848 s  (measured)
    ARS443        4           1.570           0.059 s       ~2200 s  (projected)
    ARS343        4           2.828           0.0004 s       unusable
    (CarpenterKennedy2N54, fully explicit: 5 RHS, 0.02 s, 6475 s measured)

The two measured figures are single-rank runs of problems/CompEuler/rtb_hevi on
one machine: 0.185 s/step at Δt = 0.02 explicit against 0.132 s/step at
Δt = 0.05 under ARS232, so 35000 steps against 14000 -- 3.50x. ARS443's is
scaled from its RHS count and was not run.

ARS343 has the largest explicit radius in the family and is unusable here:
`|R| > 1` for every `zE > 0` once `zI > 0`. It was this package's default until
that was measured, and the symptom was a blow-up at a fixed model time (~15 s)
that barely moved with Δt and shifted with the rank count -- a 2.4% per-step
growth is slow enough to look like anything but a tableau choice.

ARS232 is the default: second order, three RHS evaluations, and the best
wall-clock of the family on an anisotropic mesh. Use :ARS443 when third-order
accuracy in time is wanted; it costs about 20% more for the same physics.
"""
struct HEVI_ARK <: _ODEC.OrdinaryDiffEqAlgorithm
    tab::ARKTableau
end
# ONE constructor, deliberately. A keyword form alongside this --
#
#     HEVI_ARK(; tableau::Symbol = :ARS232) = ...
#
# -- looks like a harmless convenience and is not: keyword arguments do not
# participate in dispatch, so both it and the default-argument form below
# define the SAME zero-argument positional method `HEVI_ARK()`, and the second
# silently replaces the first. Julia does not warn about that by default
# (--warn-overwrite=no), so it survives every include-based test and then
# fails the package outright:
#
#     ERROR: Method overwriting is not permitted during Module precompilation.
#
# Same trap as the duplicate assemble_mpi! documented in
# src/kernel/mpi/mpi_communications.jl. test/hevi/test_load.jl guards it.
HEVI_ARK(name::Symbol = :ARS232) = HEVI_ARK(ark_tableau(name))

Base.show(io::IO, alg::HEVI_ARK) = print(io, "HEVI_ARK(:", alg.tab.name, ")")

"""
    IMEX_ARK(name::Symbol = :ARS343)

Fully three-dimensional implicit-explicit additive Runge-Kutta: the **whole**
linear acoustic-gravity subsystem is implicit, in all three directions, and
what is left explicit is advection, diffusion, the sources and the closures.

Same place in a deck as any other integrator:

    :ode_solver => IMEX_ARK(:ARS343),
    :Δt         => 1.5,                 # limited by ADVECTION now, not sound

It runs the same stepper as `HEVI_ARK` -- same tableaux, same
`fimp!` / `solve!` contract, same FSAL and stiff-accuracy handling. The one
difference is where the stage solve goes: HEVI's implicit operator is
column-local and is inverted by a banded LU per column, while this one couples
the whole domain and is inverted by a preconditioned Krylov iteration, with
that very column solve as the preconditioner. See `imex3d.jl`.

WHICH TABLEAU, AND WHY IT IS THE OPPOSITE ANSWER TO HEVI'S
----------------------------------------------------------
`:ARS343`, and the reason is `ark_wedge_amplification`. HEVI leaves the
horizontal acoustics explicit, so the explicit and implicit halves are loaded
by two INDEPENDENT wavenumbers and the whole `(zE, zI)` rectangle is
reachable; ARS343 amplifies there for any `zE > 0.07` and is unusable. Here
the acoustics are entirely implicit, the explicit half sees only advection,
and the same wavenumber sets both -- so the reachable set is the wedge
`zE <= mach·zI` and ARS343 is neutral on it out to `zE = 2.83` -- its full
explicit imaginary radius, i.e. the acoustic coupling costs it nothing at all
-- against ARS443's 1.57 and ARS232's 1.15. Over four RHS evaluations rather
than three, that is still nearly twice the step per unit work.

Fixed step only, as `HEVI_ARK`: the tableaux carry no embedded error estimate,
and `rhs!` contains MPI collectives that an adaptive controller would reach a
different number of times on each rank.
"""
struct IMEX_ARK <: _ODEC.OrdinaryDiffEqAlgorithm
    tab::ARKTableau
end
# ONE constructor here too -- see the comment above HEVI_ARK's.
IMEX_ARK(name::Symbol = :ARS343) = IMEX_ARK(ark_tableau(name))

Base.show(io::IO, alg::IMEX_ARK) = print(io, "IMEX_ARK(:", alg.tab.name, ")")

"""
    ARK_ALG

The two algorithms that share this file's stepper. They differ only in which
object on `p` carries the `fimp!` / `solve!` hooks, which `ark_hooks` resolves
once per run rather than per step.
"""
const ARK_ALG = Union{HEVI_ARK, IMEX_ARK}

"""
    ark_hooks(alg, p)

The implicit-half hook object for this algorithm, off the ODE parameter
object. Resolved in `alg_cache` and stored, so `perform_step!` neither
searches `p` nor hard-codes a field name -- and so a deck that names the
integrator without `params_setup` having built the matching cache fails at
`init`, with a message, instead of on the first stage.
"""
ark_hooks(::HEVI_ARK, p) = hasproperty(p, :hevi) ? p.hevi :
    error("HEVI_ARK was selected but `params` carries no `hevi` cache. ",
          "params_setup builds it only when hevi_enabled(inputs) is true, so put ",
          ":ode_solver => HEVI_ARK(...) in user_inputs.jl rather than swapping the ",
          "integrator in afterwards.")
ark_hooks(::IMEX_ARK, p) = hasproperty(p, :imex) ? p.imex :
    error("IMEX_ARK was selected but `params` carries no `imex` cache. ",
          "params_setup builds it only when imex3d_enabled(inputs) is true, so put ",
          ":ode_solver => IMEX_ARK(...) in user_inputs.jl rather than swapping the ",
          "integrator in afterwards.")

"""
    ark_relinearize!(params, hooks, u)

Refresh the implicit operator's coefficients from the state `u` and refactorise
whatever the scheme factorises. The `:PS` half of the linearisation switch;
`:RS` never calls it. One method per hook type, in the file that defines it.
"""
function ark_relinearize! end

_ODEC.alg_order(alg::ARK_ALG)   = alg.tab.order
_ODEC.isfsal(::ARK_ALG)         = true
_ODEC.isadaptive(::ARK_ALG)     = false
_ODEC.alg_extrapolates(::ARK_ALG) = false

mutable struct HEVI_ARK_Cache{uType, rateType, TabType, HookType} <: _ODEC.OrdinaryDiffEqMutableCache
    u::uType
    uprev::uType
    tab::TabType
    fE::Vector{rateType}
    fI::Vector{rateType}
    U::uType
    tmp::uType
    ftmp::rateType
    fsalfirst::rateType
    k::rateType
    # The implicit half's hooks (`fimp!`, `solve!`, the linearisation policy),
    # resolved from `p` once at `init` by `ark_hooks`. Held here rather than
    # looked up per step so the stepper never names a field of `params` and
    # the same `perform_step!` serves HEVI and the 3D IMEX.
    hv::HookType
end

_ODEC.get_fsalfirstlast(cache::HEVI_ARK_Cache, u) = (cache.fsalfirst, cache.k)
_ODEC.full_cache(c::HEVI_ARK_Cache) = (c.u, c.uprev, c.U, c.tmp, c.ftmp, c.fsalfirst, c.k,
                                       c.fE..., c.fI...)

# Trailing `args...` absorbs the `verbose` argument that OrdinaryDiffEq v7
# added to this signature; v6 calls it without.
function _ODEC.alg_cache(alg::ARK_ALG, u, rate_prototype, ::Type{uEltypeNoUnits},
                         ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                         uprev, uprev2, f, t, dt, reltol, p, calck,
                         ::Val{true}, args...) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    s = alg.tab.s
    HEVI_ARK_Cache(u, uprev, alg.tab,
                   [zero(rate_prototype) for _ = 1:s],
                   [zero(rate_prototype) for _ = 1:s],
                   zero(u), zero(u),
                   zero(rate_prototype), zero(rate_prototype), zero(rate_prototype),
                   ark_hooks(alg, p))
end

function _ODEC.alg_cache(alg::ARK_ALG, u, rate_prototype, ::Type{uEltypeNoUnits},
                         ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                         uprev, uprev2, f, t, dt, reltol, p, calck,
                         ::Val{false}, args...) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    error(typeof(alg), " is in-place only. The state here is a large distributed ",
          "field; an out-of-place formulation would allocate a full copy per stage.")
end

# Free-slip walls under :imex_dirichlet_walls: the implicit rows of the wall-normal
# momentum are identity rows, so whatever f_exp carries there goes straight into the
# stage state. rhs! does not zero its own wall-normal tendency (it projects the STATE
# at its next call), so at dt = 2 a wall node's rho*w grows by ~dt (dp/dz + rho g)
# per stage. On a conforming mesh that projection removes it. On an AMR mesh rhs!
# makes the stage state conforming BEFORE it applies the wall BC, so the hanging
# points just above the floor interpolate that rho*w from their floor parents: a
# vertical level-2 | level-1 face reaching the floor went to rho < 0 within 20 s
# (1 and 5 ranks; explicit at dt 0.2 fine; :imex_dirichlet_walls off fine). Zero the
# wall-normal rows of f_exp so the state keeps rho*w = 0 there. AMR only for now
# (JEXPRESSO_IMEX_WALL_FE=1 forces it on a conforming mesh).
function _ark_zero_wall_fE!(fE, hv)
    op = hv.op
    npoin = length(op.wall)
    @inbounds for ip = 1:npoin
        op.wall[ip]  && (fE[3 * npoin + ip] = 0.0)
        op.wallx[ip] && (fE[npoin + ip] = 0.0)
        op.wally[ip] && (fE[2 * npoin + ip] = 0.0)
    end
    return fE
end

const ARK_STEPEIG_DONE = Ref(false)

# JEXPRESSO_IMEX_RESCHECK=1: after every stage solve, the TRUE residual of the full
# implicit system with a fresh A, |b - (I - gdt A) X| / |b| (a check on the Schur
# reduction and recovery: it should sit at the Krylov tolerance). Max over 20 solves.
const ARK_RESCHECK = Ref(get(ENV, "JEXPRESSO_IMEX_RESCHECK", "0") == "1")
const ARK_RES_ACC = Ref((0, 0.0))
function _ark_res_check(Ui, tmp, p, hv, gdt, t)
    mesh = p.mesh; npoin = Int(mesh.npoin); comm = mesh.parts.comm; qe = p.qp.qe
    fI = similar(Ui); hv.fimp!(fI, Ui, p, t)
    rr = 0.0; bb = 0.0; per = zeros(7); pbb = zeros(7)
    @inbounds for q in hv.op.vars, ip = 1:npoin
        k = (q - 1) * npoin + ip
        r = (tmp[k] - Ui[k]) + gdt * fI[k]; b2 = (tmp[k] - qe[ip, q])^2
        rr += r^2; bb += b2; per[q] += r^2; pbb[q] += b2
    end
    rr = MPI.Allreduce(rr, MPI.SUM, comm); bb = MPI.Allreduce(bb, MPI.SUM, comm)
    per = MPI.Allreduce(per, MPI.SUM, comm); pbb = MPI.Allreduce(pbb, MPI.SUM, comm)
    n, mx = ARK_RES_ACC[]; rel = sqrt(rr / bb)
    n += 1; mx = max(mx, rel)
    if n % 20 == 0 && MPI.Comm_rank(comm) == 0
        @printf(" [rescheck] t=%.1f max true residual over 20 solves %.3e; last per field %s\n", t, mx,
                string([round(sqrt(per[q] / max(pbb[q], 1e-300)); sigdigits = 2) for q in hv.op.vars]))
        flush(stdout); mx = 0.0
    end
    ARK_RES_ACC[] = (n, mx)
    return nothing
end
const ARK_QTC_DONE = Ref(false)

# JEXPRESSO_IMEX_QTSPEED=t0: how fast is the EXPLICIT rho_qt <-> rho_w coupling? With
# gq = dp/d(rho qt) from the model's EOS (saturation adjustment) at the current state,
# rho_w is pushed by -d/dz(gq d(rho qt)) and rho_qt carried by -d/dz(qt d(rho w)): a wave
# with c^2 = gq * qt. Compared with c^2 = beta*hl + gammarho of the implicit acoustics.
function _ark_qt_speed(u, p, hv, dt)
    mesh = p.mesh; npoin = Int(mesh.npoin); neqs = Int(p.neqs); comm = mesh.parts.comm
    rank = MPI.Comm_rank(comm); eos = hv.op.eos; ngl = Int(mesh.ngl)
    eos === nothing && return nothing
    # smallest vertical node spacing around each point (element-local, along zeta)
    dzmin = fill(Inf, npoin)
    for e = 1:Int(mesh.nelem), k = 1:ngl-1, j = 1:ngl, i = 1:ngl
        a = mesh.connijk[e, i, j, k]; b = mesh.connijk[e, i, j, k + 1]
        d = abs(mesh.coords[3, b] - mesh.coords[3, a])
        dzmin[a] = min(dzmin[a], d); dzmin[b] = min(dzmin[b], d)
    end
    U = zeros(neqs); best = (0.0, 0, 0.0, 0.0); bestc = (0.0, 0, 0.0); ncloud = 0
    for ip = 1:npoin
        for q = 1:neqs; U[q] = u[(q - 1) * npoin + ip]; end
        ρ = U[1]; ρq = U[6]; ρq > 0 || continue
        h = 1.0e-4 * ρq
        U[6] = ρq + h; pp = eos.p(ip, U); U[6] = ρq - h; pm = eos.p(ip, U); U[6] = ρq
        gq = (pp - pm) / (2h)
        c2 = gq * ρq / ρ
        cfl = sqrt(max(c2, 0.0)) * dt / dzmin[ip]
        p.mp.qn[ip] > 1.0e-6 && (ncloud += 1)
        cfl > best[1] && (best = (cfl, ip, c2, gq))
        if p.mp.qn[ip] <= 1.0e-6 && cfl > bestc[1]
            bestc = (cfl, ip, c2)
        end
    end
    ncloud = MPI.Allreduce(ncloud, MPI.SUM, comm)
    gb = MPI.Allreduce(best[1], MPI.MAX, comm); gc = MPI.Allreduce(bestc[1], MPI.MAX, comm)
    if best[1] == gb && best[2] > 0
        ip = best[2]
        @printf(" [qtspeed] max explicit qt-wave CFL %.2f (dt %.1f): c = %.1f m/s, dp/d(rho qt) = %.3g, qn %.2e, at x %.0f y %.0f z %.0f dzmin %.1f\n",
                best[1], dt, sqrt(max(best[3], 0.0)), best[4], p.mp.qn[ip], mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], dzmin[ip])
    end
    rank == 0 && @printf(" [qtspeed] cloudy points %d; max CFL in cloud-free air %.2f\n", ncloud, gc)
    flush(stdout); MPI.Barrier(comm)
    error("qtspeed done")
end

# JEXPRESSO_IMEX_QPSPEED=t0: every step from t0 on (not fatal), the explicit wave CFL of
# each moist tracer that the pressure depends on but the implicit set does not hold:
# p depends on rho*qp through T1 = T + (Lc/cp) qp and Tv = T1 (1 + 0.61 qt - qp), and
# rho*qp is carried by rho*w, so c^2 = gqp * qp exactly as for qt (see _ark_qt_speed).
const ARK_QP_DZ = Ref{Vector{Float64}}(Float64[])
function _ark_qp_speed(u, p, hv, dt, t)
    mesh = p.mesh; npoin = Int(mesh.npoin); neqs = Int(p.neqs); comm = mesh.parts.comm
    eos = hv.op.eos; ngl = Int(mesh.ngl)
    (eos === nothing || neqs < 7) && return nothing
    if length(ARK_QP_DZ[]) != npoin
        dzmin = fill(Inf, npoin)
        for e = 1:Int(mesh.nelem), k = 1:ngl-1, j = 1:ngl, i = 1:ngl
            a = mesh.connijk[e, i, j, k]; b = mesh.connijk[e, i, j, k + 1]
            d = abs(mesh.coords[3, b] - mesh.coords[3, a])
            dzmin[a] = min(dzmin[a], d); dzmin[b] = min(dzmin[b], d)
        end
        ARK_QP_DZ[] = dzmin
    end
    dzmin = ARK_QP_DZ[]
    lqt_imp = 6 in hv.op.vars
    U = zeros(neqs); best = (0.0, 0, 0.0, 0.0); nover = 0
    for ip = 1:npoin
        for q = 1:neqs; U[q] = u[(q - 1) * npoin + ip]; end
        ρ = U[1]; ρp = U[7]; ρp > 1.0e-9 || continue
        h = 1.0e-2 * ρp
        U[7] = ρp + h; pp = eos.p(ip, U); U[7] = ρp - h; pm = eos.p(ip, U); U[7] = ρp
        gp = (pp - pm) / (2h)
        c2 = gp * ρp / ρ
        if !lqt_imp && U[6] > 0
            hq = 5.0e-3 * U[6]
            U[6] += hq; pp = eos.p(ip, U); U[6] -= 2hq; pm = eos.p(ip, U); U[6] += hq
            c2 += (pp - pm) / (2hq) * U[6] / ρ
        end
        cfl = sqrt(max(c2, 0.0)) * dt / dzmin[ip]
        cfl > 2.8 && (nover += 1)
        cfl > best[1] && (best = (cfl, ip, c2, gp))
    end
    nover = MPI.Allreduce(nover, MPI.SUM, comm)
    gb = MPI.Allreduce(best[1], MPI.MAX, comm)
    if best[1] == gb && best[2] > 0
        ip = best[2]
        @printf(" [qpspeed] t=%.1f max explicit qp-wave CFL %.2f (dt %.1f, %d points > 2.8): c = %.1f m/s, dp/d(rho qp) = %.3g, qp %.2e, w %.2f at x %.0f y %.0f z %.0f dzmin %.1f\n",
                t, best[1], dt, nover, sqrt(max(best[3], 0.0)), best[4], u[6 * npoin + ip] / u[ip],
                u[3 * npoin + ip] / u[ip], mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], dzmin[ip])
        flush(stdout)
    end
    return nothing
end

# JEXPRESSO_IMEX_COEFDIAG=t0 (every JEXPRESSO_IMEX_COEFDIAG_EVERY steps): how far is the
# implicit acoustics from the true one? A carries c_A^2 = beta thetap + gq qtbar (+ gp qpbar)
# with its own (reference) coefficients; the state's own EOS gives c_u^2 the same way. The
# remainder dc2 = c_u^2 - c_A^2 is left to the EXPLICIT half as an acoustic-like coupling,
# so sqrt|dc2| dt / dzmin is its CFL (ARS343 explicit: ~2.8). Also the same with the moist
# coefficients alone frozen (gq at qe) to tell saturation from temperature. Probe point:
const ARK_CD = Ref{Any}(nothing)
const ARK_RSF_OP = Ref{Any}(nothing)
const ARK_CD_DUMPED = Ref(false)
function _ark_coef_diag(u, p, hv, dt, t)
    op = hv.op; eos = op.eos; eos === nothing && return nothing
    mesh = p.mesh; npoin = Int(mesh.npoin); comm = mesh.parts.comm; ngl = Int(mesh.ngl)
    if ARK_CD[] === nothing || length(ARK_CD[].β) != npoin
        dzmin = fill(Inf, npoin)
        for e = 1:Int(mesh.nelem), k = 1:ngl-1, j = 1:ngl, i = 1:ngl
            a = mesh.connijk[e, i, j, k]; b = mesh.connijk[e, i, j, k + 1]
            d = abs(mesh.coords[3, b] - mesh.coords[3, a])
            dzmin[a] = min(dzmin[a], d); dzmin[b] = min(dzmin[b], d)
        end
        z() = zeros(npoin)
        ARK_CD[] = (β = z(), γ = z(), tb = z(), tp = z(), gq = z(), qb = z(), gp = z(), pb = z(), dz = dzmin)
    end
    W = ARK_CD[]
    lqt = 6 in op.vars; lqp = 7 in op.vars
    hevi_fill_coeffs!(W.β, W.γ, W.tb, W.tp, u, npoin, eos; gq = W.gq, qtbar = W.qb,
                      gp = Int(p.neqs) >= 7 ? W.gp : nothing, qpbar = Int(p.neqs) >= 7 ? W.pb : nothing)
    # JEXPRESSO_IMEX_COEFDUMP=dir: write both coefficient sets per node once (CSV per rank)
    if get(ENV, "JEXPRESSO_IMEX_COEFDUMP", "") != "" && !ARK_CD_DUMPED[]
        ARK_CD_DUMPED[] = true
        fn = joinpath(ENV["JEXPRESSO_IMEX_COEFDUMP"], "coef_t$(round(Int, t))_r$(MPI.Comm_rank(comm)).csv")
        mkpath(dirname(fn))
        open(fn, "w") do io
            println(io, "x,y,z,dz,qn,rho,w,beta_A,gam_A,tp_A,gq_A,qb_A,beta_u,gam_u,tp_u,gq_u,qb_u")
            for ip = 1:npoin
                @printf(io, "%.1f,%.1f,%.1f,%.2f,%.4e,%.5f,%.4f,%.6e,%.6e,%.8e,%.6e,%.6e,%.6e,%.6e,%.8e,%.6e,%.6e\n",
                        mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], W.dz[ip], p.mp.qn[ip],
                        u[ip], u[3 * npoin + ip] / u[ip],
                        op.beta[ip], op.gammarho[ip], op.thetap[ip], lqt ? op.gq[ip] : 0.0, lqt ? op.qtbar[ip] : 0.0,
                        W.β[ip], W.γ[ip], W.tp[ip], W.gq[ip], W.qb[ip])
            end
        end
    end
    best = (0.0, 0, 0.0, 0.0, 0.0); nover = 0; nover1 = 0
    for ip = 1:npoin
        cA = op.beta[ip] * op.thetap[ip] + (lqt ? op.gq[ip] * op.qtbar[ip] : 0.0) + (lqp ? op.gp[ip] * op.qpbar[ip] : 0.0)
        cU = W.β[ip] * W.tp[ip] + W.gq[ip] * W.qb[ip] + W.gp[ip] * W.pb[ip]
        dc = cU - cA
        cfl = sqrt(abs(dc)) * dt / W.dz[ip]
        cfl > 2.8 && (nover += 1); cfl > 1.4 && (nover1 += 1)
        cfl > best[1] && (best = (cfl, ip, dc, cA, cU))
    end
    nover = MPI.Allreduce(nover, MPI.SUM, comm); nover1 = MPI.Allreduce(nover1, MPI.SUM, comm)
    gb = MPI.Allreduce(best[1], MPI.MAX, comm)
    if best[1] == gb && best[2] > 0
        ip = best[2]
        @printf(" [coefdiag] t=%.1f max remainder CFL %.2f (dt %.1f; %d nodes > 2.8, %d > 1.4): dc2 %.4g = c_u^2 %.4g - c_A^2 %.4g, qn %.2e, at x %.0f y %.0f z %.0f dzmin %.1f\n",
                t, best[1], dt, nover, nover1, best[3], best[5], best[4], p.mp.qn[ip],
                mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], W.dz[ip])
    end
    if get(ENV, "JEXPRESSO_PROBE_XYZ", "") != ""
        xyz = parse.(Float64, split(ENV["JEXPRESSO_PROBE_XYZ"], ","))
        d2 = [sum(abs2, mesh.coords[:, ip] .- xyz) for ip = 1:npoin]
        ip = argmin(d2); dmin = sqrt(d2[ip])
        gd = MPI.Allreduce(dmin, MPI.MIN, comm)
        if dmin == gd
            cA = op.beta[ip] * op.thetap[ip] + (lqt ? op.gq[ip] * op.qtbar[ip] : 0.0)
            cU = W.β[ip] * W.tp[ip] + W.gq[ip] * W.qb[ip] + W.gp[ip] * W.pb[ip]
            @printf(" [coefdiag] t=%.1f probe x %.0f y %.0f z %.0f qn %.2e: beta %.4g/%.4g gammarho %.4g/%.4g thetap %.5g/%.5g gq %.4g/%.4g qtbar %.4g/%.4g gp %.4g | c_A %.2f c_u %.2f m/s dc2 %.4g CFL(dt) %.2f\n",
                    t, mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], p.mp.qn[ip],
                    op.beta[ip], W.β[ip], op.gammarho[ip], W.γ[ip], op.thetap[ip], W.tp[ip],
                    lqt ? op.gq[ip] : 0.0, W.gq[ip], lqt ? op.qtbar[ip] : 0.0, W.qb[ip], W.gp[ip],
                    sqrt(max(cA, 0.0)), sqrt(max(cU, 0.0)), cU - cA, sqrt(abs(cU - cA)) * dt / W.dz[ip])
        end
    end
    flush(stdout)
    return nothing
end

# JEXPRESSO_IMEX_TCHECK=1: the dry temperature proxy (hl - g z)/cp, qt and qp at the end
# of every step -- min/max every 10 steps, and every step with the node once T < 180 K
# or > 400 K or qt < 0 (the microphysics takes fractional powers of T/273)
const ARK_TC_STEP = Ref(0)
function _ark_tcheck(u, p, t)
    ARK_TC_STEP[] += 1
    mesh = p.mesh; npoin = Int(mesh.npoin); comm = mesh.parts.comm; g = 9.81; cp = 1004.0
    tmin = (Inf, 0); tmax = (-Inf, 0); qmin = (Inf, 0)
    @inbounds for ip = 1:npoin
        ρ = u[ip]; T = (u[4 * npoin + ip] / ρ - g * mesh.coords[3, ip]) / cp; q = u[5 * npoin + ip] / ρ
        T < tmin[1] && (tmin = (T, ip)); T > tmax[1] && (tmax = (T, ip)); q < qmin[1] && (qmin = (q, ip))
    end
    gmin = MPI.Allreduce(tmin[1], MPI.MIN, comm); gmax = MPI.Allreduce(tmax[1], MPI.MAX, comm)
    gq = MPI.Allreduce(qmin[1], MPI.MIN, comm)
    alarm = gmin < 180.0 || gmax > 400.0 || gq < -1.0e-4
    (alarm || ARK_TC_STEP[] % 10 == 0) || return nothing
    for (lab, val, ip, gv) in (("Tmin", tmin[1], tmin[2], gmin), ("Tmax", tmax[1], tmax[2], gmax), ("qtmin", qmin[1], qmin[2], gq))
        if val == gv && ip > 0
            ρ = u[ip]
            @printf(" [tcheck] t=%.1f %s %.4g at x %.0f y %.0f z %.0f | rho %.4f w %.2f hl %.6g qt %.3e qp %.3e\n",
                    t, lab, val, mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], ρ,
                    u[3 * npoin + ip] / ρ, u[4 * npoin + ip] / ρ, u[5 * npoin + ip] / ρ, u[6 * npoin + ip] / ρ)
        end
    end
    flush(stdout)
    return nothing
end

# one ARK step u0 -> unew, exactly as perform_step! takes it (FSAL = f(u0)), on copies
function _ark_step_map!(unew, u0, p, hv, tab, f, t, dt, W)
    s = tab.s
    fE, fI, U, tmp, ftmp, uprev = W.fE, W.fI, W.U, W.tmp, W.ftmp, W.uprev
    lwallE = HEVI_DIRICHLET_WALLS[] && hasproperty(hv, :op) &&
             (get(p.inputs, :ladapt, false) == true || get(ENV, "JEXPRESSO_IMEX_WALL_FE", "0") == "1")
    copyto!(uprev, u0)
    f(ftmp, uprev, p, t)
    hv.fimp!(fI[1], uprev, p, t + tab.cI[1] * dt)
    @. fE[1] = ftmp - fI[1]
    lwallE && _ark_zero_wall_fE!(fE[1], hv)
    for i = 2:s
        copyto!(tmp, uprev)
        for j = 1:i-1
            aE = tab.aE[i, j]; aI = tab.aI[i, j]
            aE != 0.0 && (@. tmp += (dt * aE) * fE[j])
            aI != 0.0 && (@. tmp += (dt * aI) * fI[j])
        end
        γ = tab.aI[i, i]
        γ != 0.0 ? hv.solve!(U, tmp, p, dt * γ) : copyto!(U, tmp)
        f(ftmp, U, p, t + tab.cE[i] * dt)
        hv.fimp!(fI[i], U, p, t + tab.cI[i] * dt)
        @. fE[i] = ftmp - fI[i]
        lwallE && _ark_zero_wall_fE!(fE[i], hv)
    end
    if tab.stiffly_accurate
        copyto!(unew, U)
    else
        copyto!(unew, uprev)
        for i = 1:s
            tab.bE[i] != 0.0 && (@. unew += (dt * tab.bE[i]) * fE[i])
            tab.bI[i] != 0.0 && (@. unew += (dt * tab.bI[i]) * fI[i])
        end
    end
    ARK_FILTER_AT_STEP[] && ark_step_filter!(unew, p, t + dt; dt = dt)
    return unew
end

# JEXPRESSO_IMEX_STEPEIG=t0: power iteration on the LINEARISED one-step map at the
# first step at or after t0: G v = [Step(u + e v) - Step(u - e v)] / 2e. |G v| / |v|
# is the amplification per step of the dominant mode; then where it lives. Exits.
function _ark_step_eig(u0, p, hv, tab, f, t, dt)
    mesh = p.mesh; npoin = Int(mesh.npoin); neqs = Int(p.neqs); comm = mesh.parts.comm
    rank = MPI.Comm_rank(comm); n = length(u0); ngl = Int(mesh.ngl)
    flds = 1:min(6, neqs)
    sc = [MPI.Allreduce(maximum(abs, @view(p.qp.qe[:, q])), MPI.MAX, comm) for q = 1:neqs]
    sm = max(sc[2], sc[3], 10.0 * sc[1]); sc[2] = sc[3] = sc[4] = sm
    for q = 1:neqs; sc[q] > 0 || (sc[q] = 1.0); end
    nrm(x) = sqrt(MPI.Allreduce(sum(abs2, x[(q - 1) * npoin + ip] / sc[q] for q in flds, ip = 1:npoin), MPI.SUM, comm))
    W = (fE = [zeros(n) for _ = 1:tab.s], fI = [zeros(n) for _ = 1:tab.s], U = zeros(n), tmp = zeros(n),
         ftmp = zeros(n), uprev = zeros(n))
    v = zeros(n)
    for q in flds, ip = 1:npoin
        v[(q - 1) * npoin + ip] = sc[q] * sin(12.9898 * Float64(mesh.ip2gip[ip]) + 7.233 * q)
    end
    v ./= nrm(v)
    up = similar(u0); um = similar(u0); sp = similar(u0); sm_ = similar(u0); w = similar(u0)
    ε = parse(Float64, get(ENV, "JEXPRESSO_IMEX_STEPEIG_EPS", "1.0e-3"))
    μ = 0.0
    nit = parse(Int, get(ENV, "JEXPRESSO_IMEX_STEPEIG_IT", "16"))
    for it = 1:nit
        @. up = u0 + ε * v; @. um = u0 - ε * v
        _ark_step_map!(sp, up, p, hv, tab, f, t, dt, W)
        _ark_step_map!(sm_, um, p, hv, tab, f, t, dt, W)
        @. w = (sp - sm_) / (2ε)
        for q = 1:neqs; q in flds || (w[(q - 1) * npoin + 1:q * npoin] .= 0.0); end
        μ = nrm(w)
        v .= w ./ μ
        rank == 0 && @printf(" [stepeig] dt %.2f it %2d  |G v| / |v| = %.4f per step  (rate %.4f 1/s)\n", dt, it, μ, log(μ) / dt)
        flush(stdout)
    end
    # where the mode lives: field shares and the largest points
    share = [MPI.Allreduce(sum(abs2, v[(q - 1) * npoin + ip] / sc[q] for ip = 1:npoin), MPI.SUM, comm) for q in flds]
    rank == 0 && println(" [stepeig] field shares (rho, rhou, rhov, rhow, rhohl, rhoqt): ", round.(share ./ sum(share); digits = 3))
    hang = falses(npoin)
    for fa = 1:length(mesh.non_conforming_facets), i = 1:ngl^2
        c = mesh.IPc_list[i, fa]; c != 0 && c != mesh.IPp_list[i, fa] && (hang[c] = true)
    end
    lvl = zeros(Int, npoin)
    for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = mesh.connijk[e, i, j, k]; lvl[ip] = max(lvl[ip], Int(mesh.ad_lvl[e]))
    end
    cand = [(abs(v[(q - 1) * npoin + ip]) / sc[q], ip, q) for q in flds for ip = 1:npoin]
    sort!(cand; rev = true)
    gmax = MPI.Allreduce(cand[1][1], MPI.MAX, comm)
    for (a, ip, q) in cand[1:6]
        a > 0.3 * gmax || continue
        @printf(" [stepeig] rank %d |v| %.3g at x %.0f y %.0f z %.0f field %d lvl %d hang %d\n", rank, a,
                mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], q, lvl[ip], hang[ip])
    end
    flush(stdout); MPI.Barrier(comm)
    error("stepeig done")
end

const ARK_EXPEIG_DONE = Ref(false)
function _ark_explicit_eig(u0, p, hv, t, f)
    mesh = p.mesh; npoin = Int(mesh.npoin); neqs = Int(p.neqs); comm = mesh.parts.comm
    rank = MPI.Comm_rank(comm); n = length(u0)
    gdot(a, b) = MPI.Allreduce(dot(a, b), MPI.SUM, comm)
    # field scales so the iteration is not dominated by the units of E
    sc = [MPI.Allreduce(maximum(abs, @view(p.qp.qe[:, q])), MPI.MAX, comm) for q = 1:neqs]
    sm = max(sc[2], sc[3], 10.0 * sc[1]); sc[2] = sc[3] = sc[4] = sm        # qe has rho w = 0
    for q = 1:neqs; sc[q] > 0 || (sc[q] = 1.0); end
    v = zeros(n); w = zeros(n)
    for q = 1:neqs, ip = 1:npoin
        g = Float64(mesh.ip2gip[ip])
        v[(q - 1) * npoin + ip] = (q in hv.op.vars ? 1.0 : 0.0) * sc[q] * sin(12.9898 * g + 7.233 * q)
    end
    up = similar(u0); um = similar(u0); fp = similar(u0); fm = similar(u0); fI = similar(u0); fI0 = similar(u0)
    vars = collect(hv.op.vars)
    nrm(x) = sqrt(MPI.Allreduce(sum(abs2, x[(q - 1) * npoin + ip] / sc[q] for q in vars, ip = 1:npoin), MPI.SUM, comm))
    _ark_zero_wall_fE!(v, hv)
    v ./= nrm(v)
    lam = 0.0
    for it = 1:40
        ε = 1.0e-4
        @. up = u0 + ε * v; @. um = u0 - ε * v
        f(fp, copy(up), p, t); f(fm, copy(um), p, t)
        hv.fimp!(fI, up, p, t); hv.fimp!(fI0, um, p, t)
        @. w = ((fp - fm) - (fI - fI0)) / (2ε)
        for q = 1:neqs
            q in hv.op.vars || (w[(q - 1) * npoin + 1:q * npoin] .= 0.0)
        end
        # the wall-normal rows of f_exp are zeroed by the stepper (_ark_zero_wall_fE!)
        _ark_zero_wall_fE!(w, hv)
        lam = nrm(w)
        if it == 40
            rq = MPI.Allreduce(sum(v[(q - 1) * npoin + ip] * w[(q - 1) * npoin + ip] / sc[q]^2 for q in vars, ip = 1:npoin), MPI.SUM, comm)
            rank == 0 && @printf(" [expeig] Rayleigh <v, E v> / <v, v> = %.4g 1/s (real part estimate)\n", rq)
        end
        v .= w ./ lam
        if it % 10 == 0 && rank == 0
            @printf(" [expeig] it %d |E v| / |v| = %.4g 1/s  (x dt=2: %.3g, dt=1: %.3g)\n", it, lam, 2lam, lam)
            flush(stdout)
        end
    end
    # where the eigenvector lives
    vm = 0.0; im = 1; qm = 1
    for q in vars, ip = 1:npoin
        a = abs(v[(q - 1) * npoin + ip]) / sc[q]
        a > vm && (vm = a; im = ip; qm = q)
    end
    vg = MPI.Allreduce(vm, MPI.MAX, comm)
    if vm == vg
        @printf(" [expeig] eigvec max at rank %d x %.0f y %.0f z %.0f field %d\n", rank, mesh.coords[1, im],
                mesh.coords[2, im], mesh.coords[3, im], qm)
    end
    flush(stdout); MPI.Barrier(comm)
    error("expeig done")
end

function _ark_fill_vadv!(u, p)
    npoin = Int(p.mesh.npoin)
    c = HEVI_VADV_COEF[]
    if length(c[1]) != npoin
        c = HEVI_VADV_COEF[] = (zeros(npoin), zeros(npoin), zeros(npoin), zeros(npoin))
    end
    wb, ub, vb, hb = c
    @inbounds for ip = 1:npoin
        ρ = u[ip]
        ub[ip] = u[npoin + ip] / ρ; vb[ip] = u[2npoin + ip] / ρ
        wb[ip] = u[3npoin + ip] / ρ; hb[ip] = u[4npoin + ip] / ρ
    end
    return nothing
end

# hanging point = interpolation of its parents, every field of the flat state vector
function _ark_slave_hanging!(u, p)
    m = p.mesh; npoin = Int(m.npoin); ngl = Int(m.ngl)
    for q = 1:Int(p.neqs)
        DSS_nc_scatter_rhs!(@view(u[(q - 1) * npoin + 1:q * npoin]), p.SD, p.QT,
                            m.non_conforming_facets,
                            m.non_conforming_facets_children_ghost, p.cache_ghost_c,
                            p.q_el, p.q_el_pro, p.q_ghost_c,
                            m.IPc_list, m.IPp_list, m.IPp_list_cg,
                            m.gip2ip, m.cgip_local, ngl - 1, p.interp)
    end
    return u
end

# JEXPRESSO_IMEX_STAGECHECK=1: after every implicit solve, stop on rho <= 0 or a
# non-finite value and say where (the crash guard only looks at step ends, and an
# AMR blow-up can happen inside one step)
const ARK_STAGECHECK = Ref(get(ENV, "JEXPRESSO_IMEX_STAGECHECK", "0") == "1")
function _ark_stage_check(Ui, tmp, uprev, p, stage, t, hv, gdt)
    mesh = p.mesh; npoin = Int(mesh.npoin); neqs = Int(p.neqs); ngl = Int(mesh.ngl)
    bad = Int[]
    @inbounds for ip = 1:npoin
        ok = Ui[ip] > 0.0
        for q = 1:neqs
            isfinite(Ui[(q - 1) * npoin + ip]) || (ok = false)
        end
        ok || push!(bad, ip)
    end
    nb = MPI.Allreduce(length(bad), MPI.SUM, mesh.parts.comm)
    nb == 0 && return nothing
    # the TRUE residual of the stage solve, with a fresh A: (I - gdt A)(U - q) = tmp - q,
    # against what GMRES reported (shared points counted once per rank: a norm check only)
    fI = similar(Ui); hv.fimp!(fI, Ui, p, t)
    rr = 0.0; bb = 0.0; xx = 0.0
    qe = p.qp.qe
    @inbounds for q in hv.op.vars, ip = 1:npoin
        k = (q - 1) * npoin + ip
        r = (tmp[k] - Ui[k]) + gdt * fI[k]
        rr += r^2; bb += (tmp[k] - qe[ip, q])^2; xx += (Ui[k] - qe[ip, q])^2
    end
    rr = MPI.Allreduce(rr, MPI.SUM, mesh.parts.comm); bb = MPI.Allreduce(bb, MPI.SUM, mesh.parts.comm)
    xx = MPI.Allreduce(xx, MPI.SUM, mesh.parts.comm)
    if MPI.Comm_rank(mesh.parts.comm) == 0
        ws = hasproperty(hv, :ws) ? hv.ws : nothing
        @printf(" [stagecheck] true residual |b - (I - gdt A) X| / |b| = %.3e, |X| / |b| = %.3e; GMRES said %s\n",
                sqrt(rr / bb), sqrt(xx / bb),
                ws === nothing ? "?" : string(ws.last_iters, " its at ", ws.last_relres))
    end
    hang = falses(npoin)
    for f = 1:length(mesh.non_conforming_facets), i = 1:ngl^2
        c = mesh.IPc_list[i, f]; c != 0 && c != mesh.IPp_list[i, f] && (hang[c] = true)
    end
    rank = MPI.Comm_rank(mesh.parts.comm)
    sort!(bad; by = ip -> Ui[ip])
    for ip in bad[1:min(8, end)]
        lv = Int[]
        for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, ii = 1:ngl
            mesh.connijk[e, ii, j, k] == ip && push!(lv, Int(mesh.ad_lvl[e]))
        end
        @printf(" [stagecheck] t=%.1f stage %d rank %d ip %d x %.0f y %.0f z %.0f hang %d lvls %s | rho %.4g (tmp %.4g, prev %.4g) rhow %.4g (prev %.4g) E %.4g (prev %.4g)\n",
                t, stage, rank, ip, mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip], hang[ip], string(unique(lv)),
                Ui[ip], tmp[ip], uprev[ip], Ui[3 * npoin + ip], uprev[3 * npoin + ip], Ui[4 * npoin + ip], uprev[4 * npoin + ip])
    end
    flush(stdout)
    MPI.Barrier(mesh.parts.comm)
    error("stagecheck: $nb bad points after the stage-$stage solve at t = $t")
end

# JEXPRESSO_IMEX_MASSMON=1: total mass sum(M rho) (shared points once), every 10 steps
const ARK_MASS_MULT = Ref{Vector{Float64}}(Float64[])
const ARK_MASS_STEP = Ref(0)
function _ark_mass_monitor(u, p, t)
    ARK_MASS_STEP[] += 1
    ARK_MASS_STEP[] % 10 == 0 || return nothing
    mesh = p.mesh; npoin = Int(mesh.npoin); comm = mesh.parts.comm
    if length(ARK_MASS_MULT[]) != npoin
        m = ones(npoin)
        if MPI.Comm_size(comm) > 1
            vc = setup_assembler(mesh.SD, zeros(npoin), mesh.ip2gip, mesh.gip2owner)
            assemble_mpi!(m, vc)
        end
        ARK_MASS_MULT[] = m
    end
    mult = ARK_MASS_MULT[]
    mtot = 0.0
    @inbounds for ip = 1:npoin
        mtot += u[ip] / Float64(p.Minv[ip]) / mult[ip]
    end
    mtot = MPI.Allreduce(mtot, MPI.SUM, comm)
    MPI.Comm_rank(comm) == 0 && @printf(" [mass] t=%.1f total mass %.12e\n", t, mtot)
    return nothing
end

# with the stage check: every step, max |w| and where; one line per step once it
# passes 30 m/s (the onset of an AMR blow-up), plus every 50 steps
const ARK_WMAX_STEP = Ref(0)
function _ark_wmax_monitor(u, p, t)
    mesh = p.mesh; npoin = Int(mesh.npoin); comm = mesh.parts.comm
    wm = 0.0; im = 1
    @inbounds for ip = 1:npoin
        w = abs(u[3 * npoin + ip] / u[ip]); w > wm && (wm = w; im = ip)
    end
    wg = MPI.Allreduce(wm, MPI.MAX, comm)
    ARK_WMAX_STEP[] += 1
    if wg > 30.0 || ARK_WMAX_STEP[] % 50 == 0
        if wm == wg
            ngl = Int(mesh.ngl); lv = Int[]
            for e = 1:Int(mesh.nelem), k = 1:ngl, j = 1:ngl, i = 1:ngl
                mesh.connijk[e, i, j, k] == im && push!(lv, Int(mesh.ad_lvl[e]))
            end
            @printf(" [wmax] t=%.1f max|w| %.2f at x %.0f y %.0f z %.0f lvls %s rho %.4g (rank %d)\n",
                    t, wm, mesh.coords[1, im], mesh.coords[2, im], mesh.coords[3, im], string(unique(lv)), u[im],
                    MPI.Comm_rank(comm))
            flush(stdout)
        end
    end
    return nothing
end

# Filter once per STEP (default for the ARK schemes when :lfilter is on); see
# FILTER_IN_RHS in rhs.jl for why not once per stage. :imex_filter_mode =>
# :stage restores the old per-stage behaviour.
const ARK_FILTER_AT_STEP = Ref(false)
ark_filter_at_step(p) = hasproperty(p, :inputs) && get(p.inputs, :lfilter, false) == true &&
                        Symbol(get(p.inputs, :imex_filter_mode, :step)) === :step

# JEXPRESSO_IMEX_FILTER_REPEAT=n: apply the per-step filter n times (n = dt/dt_explicit
# keeps the filtering per unit TIME of the explicit run; the filter is a fixed-mu modal
# operator applied once per step, so a 10x larger step otherwise filters 10x less)
const ARK_FILTER_REPEAT = Ref(-1)

# JEXPRESSO_IMEX_FILTER_MATCH_DT=dt0: fold the per-step filter to f^n, n = round(nst*dt/(dt0/2^L))
# with L the current global max AMR level, so the grid-scale damping per unit TIME is that
# of the explicit run started at dt0 (which filters once per stage of its nst-stage scheme,
# JEXPRESSO_IMEX_FILTER_MATCH_STAGES, default 5 = CK54, at a dt halved per AMR level).
# A FIXED fold strong enough for the level-2 phase (50 at dt 2) is 4x the explicit rate on
# the level-0 mesh and smothers convective onset there (S5); too weak (1-10) lets 2dx qt/hl
# noise in level-2 updrafts run away (t 3198-3408). The base matrices are kept per params.
const ARK_FILT_BASE = IdDict{Any, Any}()
const ARK_FILT_N = IdDict{Any, Int}()
function _ark_fold_filter!(p, dt)
    dt0 = parse(Float64, get(ENV, "JEXPRESSO_IMEX_FILTER_MATCH_DT", "0"))
    (dt0 > 0 && dt !== nothing) || return nothing
    nst = parse(Int, get(ENV, "JEXPRESSO_IMEX_FILTER_MATCH_STAGES", "5"))
    L = MPI.Allreduce(Int(maximum(p.mesh.ad_lvl; init = 0)), MPI.MAX, p.mesh.parts.comm)
    n = max(1, round(Int, nst * Float64(dt) / (dt0 / 2.0^L)))
    key = p.fx
    if !haskey(ARK_FILT_BASE, key)
        # ONE generation only: the IdDict key is a strong reference, so an entry per
        # re-meshed params retained the old filter matrices for the life of the
        # process (18 MB per re-adaptation on M0_AMR1sv3).
        empty!(ARK_FILT_BASE); empty!(ARK_FILT_N)
        ARK_FILT_BASE[key] = (copy(p.fx), copy(p.fy_t), copy(p.fz_t))
    end
    fold_filter_xy!(n)                 # the per-element orthogonal_xy pair (filter.jl), same power
    get(ARK_FILT_N, key, 1) == n && return nothing
    b = ARK_FILT_BASE[key]
    p.fx .= b[1]^n; p.fy_t .= b[2]^n; p.fz_t .= b[3]^n
    ARK_FILT_N[key] = n
    MPI.Comm_rank(p.mesh.parts.comm) == 0 &&
        @printf(" # IMEX filter folded to power %d (max AMR level %d, dt %.3g = %.3g x the explicit %.3g, %d stages)\n",
                n, L, Float64(dt), Float64(dt) / (dt0 / 2.0^L), dt0 / 2.0^L, nst)
    return nothing
end

function ark_step_filter!(u, p, t; dt = nothing)
    _ark_fold_filter!(p, dt)
    ARK_FILTER_REPEAT[] < 0 && (ARK_FILTER_REPEAT[] = parse(Int, get(ENV, "JEXPRESSO_IMEX_FILTER_REPEAT", "1")))
    MOMENTUM_Z_FILTER[] !== nothing && ARK_FILTER_REPEAT[] != 1 &&
        error("momentum_z_filter requires JEXPRESSO_IMEX_FILTER_REPEAT=1")
    prepare_momentum_z_filter!(p, dt)
    # JEXPRESSO_FILTER_GPU=1: the whole filter (per-element tensor filter, element -> point
    # assembly, DSS halo assembly, mass divide, NCC gather/scatter, tail) on the device.  The
    # only host traffic left is the state itself plus the small not-CUDA-aware MPI payloads,
    # and reset_filters! (the 6.9 MB host memset of B) is not needed at all because the
    # device point array is zeroed on the device.  Returns false -- leaving the host path
    # below bit-for-bit untouched -- when the case uses an option the device path does not
    # implement (see _fg_supported in kernel/operators/filter_gpu_step.jl).
    if FILTER_GPU[] && FILTER_GPU_IMPL[] !== nothing &&
       FILTER_GPU_IMPL[](u, p, t; ladapt = get(p.inputs, :ladapt, false),
                         repeat = max(1, ARK_FILTER_REPEAT[]))
        return u
    end
    for _ = 1:max(1, ARK_FILTER_REPEAT[])
        reset_filters!(p)
        filter!(u, p, t, p.uaux, p.mesh.connijk, p.metrics.Je, p.SD, p.SOL_VARS_TYPE;
                ladapt = get(p.inputs, :ladapt, false))
    end
    return u
end

# Optional short-run diagnostics; disabled in production by default.
# JEXPRESSO_AMR_CACHE_AUDIT=N: print the cache/wmax line every N steps (0 = off, 1 = every
# step).  The wmax line costs a host sweep over every point plus an MPI.Allreduce, i.e. a
# collective that synchronises all ranks -- fine as a probe, wasteful on a 43200-step
# production run.  2026-11-11: it used to be a boolean; the count keeps the monitor while
# making it cheap.
const ARK_AMR_CACHE_AUDIT_N = Ref(parse(Int, get(ENV, "JEXPRESSO_AMR_CACHE_AUDIT", "0")))
const ARK_AMR_CACHE_AUDIT = Ref(ARK_AMR_CACHE_AUDIT_N[] > 0)
const ARK_AMR_CACHE_LAST = Ref{Any}(nothing)
const ARK_AMR_CACHE_STEP = Ref(0)
function _ark_amr_cache_init!(integrator)
    ARK_AMR_CACHE_AUDIT[] || return nothing
    p = integrator.p; mesh = p.mesh; old = ARK_AMR_CACHE_LAST[]
    previous = old === nothing ? -1 : old.npoin
    changed = old === nothing || old.conn !== mesh.connijk
    # Emit one string so MPI forwarding cannot interleave individual fields.
    line = " [amr/cache] rank=$(MPI.Comm_rank(mesh.parts.comm)) t=$(integrator.t)" *
           " npoin_before=$(previous) npoin_after=$(mesh.npoin) conn_changed=$(changed)\n"
    write(stdout, line)
    ARK_AMR_CACHE_LAST[] = (npoin=Int(mesh.npoin), conn=mesh.connijk)
    return nothing
end
function _ark_amr_cache_wmax!(u, p, t)
    ARK_AMR_CACHE_AUDIT[] || return nothing
    n = ARK_AMR_CACHE_AUDIT_N[]
    n <= 1 || (ARK_AMR_CACHE_STEP[] += 1) % n == 0 || return nothing
    np = Int(p.mesh.npoin); wm = 0.0
    @inbounds for ip=1:np
        wm = max(wm, abs(u[3*np+ip]/u[ip]))
    end
    wg = MPI.Allreduce(wm, MPI.MAX, p.mesh.parts.comm)
    MPI.Comm_rank(p.mesh.parts.comm) == 0 &&
        @printf(" [amr/cache-wmax] t=%.17g wmax=%.17e\n", t, wg)
    return nothing
end

function _ODEC.initialize!(integrator, cache::HEVI_ARK_Cache)
    ARK_FILTER_AT_STEP[] = ark_filter_at_step(integrator.p)
    isdefined(@__MODULE__, :FILTER_IN_RHS) && (FILTER_IN_RHS[] = !ARK_FILTER_AT_STEP[])
    integrator.kshortsize = 2
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = cache.fsalfirst
    integrator.k[2] = cache.k
    hevi_trace("initialize!: first rhs! evaluation (this is where the JIT of the ",
               "whole RHS chain happens)")
    integrator.f(cache.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    # Every new integrator owns a freshly evaluated RHS, including AMR and
    # warmup rollback with unchanged array sizes. Reseed its device mirror.
    _ARK_DEV_INIT[] = false
    _ark_amr_cache_init!(integrator)
    get(ENV, "JEXPRESSO_DEV_TEST", "0") == "1" && run_dev_stage_tests!(integrator, cache)
    hevi_trace("initialize!: first rhs! done")
    integrator.stats.nf += 1
    return nothing
end

# --- gap instrumentation (bench session) ------------------------------------
# Accumulate one gap segment (time the step spends OUTSIDE rhs!/f_imp/solve).
# CUDA.synchronize() first, so a segment ending in enqueued device work (the
# post-filter rhs!) is charged to itself and not to whatever runs next.
@inline function _ark_gap!(k::Int, t0::UInt64)
    hevi_prof_on() || return nothing
    CUDA.synchronize()
    ARK_GAPT[k] += (time_ns() - t0) * 1e-9; ARK_GAPN[k] += 1
    return nothing
end

# Charge one device pass to a named HEVI_PROFILE row, with the same
# synchronise _ark_gap! needs and for the same reason: the pass is a queue of
# kernels, so without it the piece is smeared into whatever runs next. On the
# STATE_DEV path that was the whole problem -- rhs_dev!, f_imp and the filter
# ran asynchronously and dropped into the profile's `gap` as one 0.39 s/step
# lump (60x12 km deck, 0.98 s/step). Returns f()'s value so a pass whose
# result is a predicate (the device filter) can be timed in place. A no-op
# when the profile is off: the un-instrumented step keeps the overlap
# between the RHS and the stage solve, which is part of why it is fast.
function _devprof!(f::F, tkey::Symbol, nkey::Symbol) where {F}
    hevi_prof_on() || return f()
    _t = time_ns()
    r = f()
    CUDA.synchronize()
    setfield!(HEVI_PROFILE, tkey, getfield(HEVI_PROFILE, tkey) + (time_ns() - _t) * 1e-9)
    setfield!(HEVI_PROFILE, nkey, getfield(HEVI_PROFILE, nkey) + 1)
    return r
end

#=----------------------------------------------------------------------------
 S3: state residency (JEXPRESSO_STATE_DEV=1).
 fE/fI/u/uprev/tmp/k/fsalfirst live on the device; the ARK stage arithmetic is
 device broadcasts; f_imp, rhs! and the Schur stage solve run
 device-in/device-out. The solve is `imex3d_solve_schur_dev!` (schur_dev.jl)
 when that is loaded (JEXPRESSO_SCHUR_GPU=1, JEXPRESSO_SCHUR_DEV_SOLVE=1);
 otherwise each implicit stage falls back to the old bridge through
 cache.tmp/U (3 x D2H + 3 x H2D per step). `u` still comes back once per step
 for the filter. Not used unless the env var is set, so the host path is
 untouched.
=#
const STATE_DEV = Ref(get(ENV, "JEXPRESSO_STATE_DEV", "0") == "1")
const _ARK_DEV = Ref{Any}(nothing)
const _ARK_DEV_INIT = Ref(false)
function _ark_dev!(npoin::Int, id_conn = nothing)
    c = _ARK_DEV[]
    (c !== nothing && c.id_conn === id_conn && length(c.u) == 7 * npoin) && return c
    n = 7 * npoin
    z() = CUDA.zeros(TFloat, n)   # JEXPRESSO_PREC=32: the ARK device state must follow TFloat
    c = (id_conn = id_conn, u = z(), uprev = z(), tmp = z(), k = z(), U = z(), fsalfirst = z(),
         fE = [z() for _ = 1:4], fI = [z() for _ = 1:4])
    _ARK_DEV[] = c; _ARK_DEV_INIT[] = false
    return c
end

function _ark_step_dev!(cache, tab, hv, p, t, dt, s, uprev, u)
    dv = _ark_dev!(Int(p.mesh.npoin), p.mesh.connijk)
    op = p.imex.op
    _ARK_DEV_INIT[] || (copyto!(dv.fsalfirst, cache.fsalfirst); _ARK_DEV_INIT[] = true)
    copyto!(dv.uprev, uprev)
    ldw = HEVI_DIRICHLET_WALLS[] && (get(p.inputs, :ladapt, false) == true ||
                                     get(ENV, "JEXPRESSO_IMEX_WALL_FE", "0") == "1")
    _devprof!(:t_fimp, :n_fimp) do
        _gpu_fimp!(dv.fI[1], dv.uprev, p, op; dev = true)
    end
    @. dv.fE[1] = dv.fsalfirst - dv.fI[1]
    ldw && _ark_zero_wall_fE_dev!(dv.fE[1], op, p)
    for i = 2:s
        @. dv.tmp = dv.uprev
        @inbounds for j = 1:i-1
            aE = tab.aE[i, j]; aI = tab.aI[i, j]
            aE != 0.0 && (@. dv.tmp += (dt * aE) * dv.fE[j])
            aI != 0.0 && (@. dv.tmp += (dt * aI) * dv.fI[j])
        end
        γ = tab.aI[i, i]
        if γ != 0.0
            # the same "column solve" accounting perform_step! does, so the
            # profile reports the stage solve of THIS path too (both branches)
            _t = hevi_tic()
            if SCHUR_DEV_ON[]
                # device-in / device-out: B, the GMRES and the recovery all stay
                # on the device, so nothing crosses the bus per stage (schur_dev.jl)
                imex3d_solve_schur_dev!(dv.U, dv.tmp, p, dt * γ)
            else
                copyto!(cache.tmp, dv.tmp)         # bridge: host-in solve
                hv.solve!(cache.U, cache.tmp, p, dt * γ)
                copyto!(dv.U, cache.U)             # bridge: device-out
            end
            if hevi_prof_on()
                CUDA.synchronize()                 # charge the enqueued kernels here
                HEVI_PROFILE.t_solve += (time_ns() - _t) * 1e-9
                HEVI_PROFILE.n_solve += 1
            end
        else
            copyto!(dv.U, dv.tmp)
        end
        _devprof!(:t_rhs, :n_rhs) do
            rhs_dev!(dv.k, dv.U, p, t + tab.cE[i] * dt)
        end
        _devprof!(:t_fimp, :n_fimp) do
            _gpu_fimp!(dv.fI[i], dv.U, p, op; dev = true)
        end
        @. dv.fE[i] = dv.k - dv.fI[i]
        ldw && _ark_zero_wall_fE_dev!(dv.fE[i], op, p)
    end
    @. dv.u = dv.uprev
    @inbounds for i = 1:s
        bE = tab.bE[i]; bI = tab.bI[i]
        bE != 0.0 && (@. dv.u += (dt * bE) * dv.fE[i])
        bI != 0.0 && (@. dv.u += (dt * bI) * dv.fI[i])
    end
    _devprof!(:t_rhs, :n_rhs) do
        rhs_dev!(dv.k, dv.u, p, t + dt)
    end
    # The device filter's verdict is also its return value, so it is timed in
    # place: _devprof! hands back what f() returned.
    lfdev = ARK_FILTER_AT_STEP[] && FILTER_GPU[] && FILTER_GPU_STATE_IMPL[] !== nothing
    if lfdev
        lfdev = _devprof!(:t_filter, :n_filter) do
            FILTER_GPU_STATE_IMPL[](dv.u, p, t + dt, dt; ladapt = get(p.inputs, :ladapt, false),
                                    repeat = -1)
        end
    end
    if lfdev
        # JEXPRESSO_FILTER_GPU=1: the whole filter ran on the device state `dv.u`, so the
        # step needs no H2D/D2H of the state around it.  The host mirror `u` is refreshed
        # once, for the dumps and the diagnostics, and the RHS's uaux context was fed on the
        # device (rhs_device.jl `_RHS_CTX`).
        copyto!(u, dv.u)
        _devprof!(:t_rhs, :n_rhs) do
            rhs_dev!(dv.k, dv.u, p, t + dt)
        end
    else
        copyto!(u, dv.u)                           # host filter input
        if ARK_FILTER_AT_STEP[]
            _devprof!(:t_filter, :n_filter) do
                ark_step_filter!(u, p, t + dt; dt = dt)
            end
            copyto!(dv.u, u)
            _devprof!(:t_rhs, :n_rhs) do
                rhs_dev!(dv.k, dv.u, p, t + dt)
            end
        end
    end
    # RHS projects/repairs its input in place. Commit AFTER its final call,
    # so the next host uprev and output callbacks see that same accepted state.
    _rhs_dev_commit!(u, dv.u, p)
    copyto!(dv.fsalfirst, dv.k)
    copyto!(cache.k, dv.k)                        # OrdinaryDiffEq fsallast
    return nothing
end

function _ODEC.perform_step!(integrator, cache::HEVI_ARK_Cache, repeat_step = false)

    t     = integrator.t
    dt    = integrator.dt
    uprev = integrator.uprev
    u     = integrator.u
    f     = integrator.f
    p     = integrator.p
    tab   = cache.tab
    s     = tab.s
    hv    = cache.hv

    _wbgc = Base.gc_num().pause
    _g0 = time_ns()
    wbon = isdefined(@__MODULE__, :_wb_begin!) && _wb_begin!(uprev, p, t, dt, tab)
    _ark_gap!(5, _g0)

    HEVI_STEP_COUNT[] += 1
    # JEXPRESSO_IMEX_EXPEIG=t0: at the first step at or after t0, power-iterate the
    # explicit operator E = J(u) - A (J by central differences of rhs!) and report
    # |lambda| and where its eigenvector lives; then exit
    if !ARK_QTC_DONE[] && get(ENV, "JEXPRESSO_IMEX_QTSPEED", "") != "" &&
       t >= parse(Float64, ENV["JEXPRESSO_IMEX_QTSPEED"])
        ARK_QTC_DONE[] = true
        _ark_qt_speed(uprev, p, hv, dt)
    end
    if get(ENV, "JEXPRESSO_IMEX_COEFDIAG", "") != "" && t >= parse(Float64, ENV["JEXPRESSO_IMEX_COEFDIAG"]) &&
       (HEVI_STEP_COUNT[] % parse(Int, get(ENV, "JEXPRESSO_IMEX_COEFDIAG_EVERY", "1")) == 0)
        _ark_coef_diag(uprev, p, hv, dt, t)
    end
    if get(ENV, "JEXPRESSO_IMEX_QPSPEED", "") != "" && t >= parse(Float64, ENV["JEXPRESSO_IMEX_QPSPEED"])
        _ark_qp_speed(uprev, p, hv, dt, t)
    end
    if !ARK_STEPEIG_DONE[] && get(ENV, "JEXPRESSO_IMEX_STEPEIG", "") != "" &&
       t >= parse(Float64, ENV["JEXPRESSO_IMEX_STEPEIG"])
        ARK_STEPEIG_DONE[] = true
        _ark_step_eig(uprev, p, hv, tab, f, t, dt)
    end
    if !ARK_EXPEIG_DONE[] && get(ENV, "JEXPRESSO_IMEX_EXPEIG", "") != "" &&
       t >= parse(Float64, ENV["JEXPRESSO_IMEX_EXPEIG"])
        ARK_EXPEIG_DONE[] = true
        # JEXPRESSO_IMEX_EXPEIG_PS=1: linearise A at the CURRENT state first (E = J - A_u)
        get(ENV, "JEXPRESSO_IMEX_EXPEIG_PS", "0") == "1" && ark_relinearize!(p, hv, uprev)
        _ark_explicit_eig(uprev, p, hv, t, f)
    end
    # step 2, not 1: the precompile warm-up runs step 1 and swallows exceptions
    if HEVI_STEP_COUNT[] == 2 && get(ENV, "JEXPRESSO_IMEX_LINEXP", "") != ""
        try
            imex_linear_experiment(p, cache.hv, tab, dt)
        catch err
            println(" [linexp] FAILED on rank ", MPI.Comm_rank(p.mesh.parts.comm), ": ")
            showerror(stdout, err, catch_backtrace()); println(); flush(stdout)
        end
        MPI.Barrier(p.mesh.parts.comm)
        MPI.Comm_rank(p.mesh.parts.comm) == 0 && println(" [linexp] done -- exiting")
        flush(stdout); exit(0)
    end

    # LHEVI-PS: refresh the operator's coefficients from the previous solution
    # and refactorise, every `update_freq` steps. Done HERE, before the stage
    # loop, so the whole step sees one consistent operator -- refreshing
    # mid-step would put different stages on different implicit operators and
    # break the ARK order conditions.
    #
    # Step 1 is skipped: the operator was just built from qe at setup, and the
    # state has not moved yet.
    if hv.linearization === :PS && HEVI_STEP_COUNT[] > 1 &&
       (HEVI_STEP_COUNT[] - 1) % hv.update_freq == 0
        ark_relinearize!(p, hv, uprev)
    end
    # :RSF: flux coefficients from the state, also on the first step of every new
    # operator (after an AMR rebuild the operator comes back built from qe)
    if hv.linearization === :RSF &&
       (hv.op !== ARK_RSF_OP[] || (HEVI_STEP_COUNT[] - 1) % hv.update_freq == 0)
        ARK_RSF_OP[] = hv.op
        ark_refresh_fluxes!(p, hv, uprev)
    end

    tracing = HEVI_TRACE[] && HEVI_STEP_COUNT[] <= HEVI_TRACE_STEPS[]
    tracing && hevi_trace("step ", HEVI_STEP_COUNT[], " begin: t=", t, " dt=", dt)
    # JEXPRESSO_IMEX_SLAVE=1 (AMR): hanging points are pure slaves of their parents in
    # the STATE too -- after every stage solve and at the step's end
    lslave = get(p.inputs, :ladapt, false) == true && get(ENV, "JEXPRESSO_IMEX_SLAVE", "0") == "1"
    lslave && _ark_slave_hanging!(uprev, p)
    # JEXPRESSO_IMEX_VADV=1: implicit vertical advection, coefficients from uprev
    if get(ENV, "JEXPRESSO_IMEX_VADV", "0") == "1"
        _ark_fill_vadv!(uprev, p)
        HEVI_VADV_ON[] = true
    end
    lwallE = HEVI_DIRICHLET_WALLS[] && hasproperty(hv, :op) &&
             (get(p.inputs, :ladapt, false) == true || get(ENV, "JEXPRESSO_IMEX_WALL_FE", "0") == "1")
    _tstep = hevi_tic()

    if STATE_DEV[] && schur_gpu_stage_on(hv.op, p)
        _ark_step_dev!(cache, tab, hv, p, t, dt, s, uprev, u)
        _ark_amr_cache_wmax!(u, p, t + dt)
        if hevi_prof_on()
            HEVI_PROFILE.t_step += (time_ns() - _tstep) * 1e-9; HEVI_PROFILE.n_step += 1
            HEVI_PROFILE.n_step >= HEVI_PROF_EVERY[] && hevi_profile_report!()
        end
        return nothing
    end

    #--- stage 1: U1 = uprev, and f(U1) is the FSAL from the previous step ----
    _t = hevi_tic()
    hv.fimp!(cache.fI[1], uprev, p, t + tab.cI[1] * dt)
    if hevi_prof_on()
        HEVI_PROFILE.t_fimp += (time_ns() - _t) * 1e-9; HEVI_PROFILE.n_fimp += 1
    end
    @inbounds @. cache.fE[1] = cache.fsalfirst - cache.fI[1]
    lwallE && _ark_zero_wall_fE!(cache.fE[1], hv)
    tracing && hevi_trace("  stage 1 done (f_imp on uprev)")

    #--- stages 2..s ----------------------------------------------------------
    for i = 2:s
        tmp = cache.tmp
        _g0 = time_ns()
        copyto!(tmp, uprev)
        @inbounds for j = 1:i-1
            aE = tab.aE[i, j]
            aI = tab.aI[i, j]
            aE != 0.0 && (@. tmp += (dt * aE) * cache.fE[j])
            aI != 0.0 && (@. tmp += (dt * aI) * cache.fI[j])
        end
        _ark_gap!(3, _g0)

        γ  = tab.aI[i, i]
        Ui = cache.U
        if γ != 0.0
            # (I - γΔt A)(U - qref) = tmp - qref. HEVI solves it column by
            # column with a banded LU; the 3D IMEX solves it with a
            # preconditioned Krylov iteration over the whole domain.
            tracing && hevi_trace("  stage ", i, ": entering implicit solve, gdt=", dt * γ)
            _t = hevi_tic()
            hv.solve!(Ui, tmp, p, dt * γ)
            if hevi_prof_on()
                HEVI_PROFILE.t_solve += (time_ns() - _t) * 1e-9; HEVI_PROFILE.n_solve += 1
            end
            lslave && _ark_slave_hanging!(Ui, p)
            ARK_RESCHECK[] && _ark_res_check(Ui, tmp, p, hv, dt * γ, t)
            ARK_STAGECHECK[] && _ark_stage_check(Ui, tmp, uprev, p, i, t, hv, dt * γ)
            tracing && hevi_trace("  stage ", i, ": implicit solve done")
        else
            copyto!(Ui, tmp)
        end

        # The final stage of a stiffly-accurate pair IS the step's answer, so
        # its RHS evaluation is written straight into the FSAL slot instead of
        # being recomputed after the update.
        last_is_answer = tab.stiffly_accurate && i == s
        dest = last_is_answer ? cache.k : cache.ftmp
        tracing && hevi_trace("  stage ", i, ": entering rhs!")
        _g0 = time_ns(); wbon && _wb_weight!(dt * tab.bE[i]); _ark_gap!(6, _g0)
        _t = hevi_tic()
        f(dest, Ui, p, t + tab.cE[i] * dt)
        if hevi_prof_on()
            HEVI_PROFILE.t_rhs += (time_ns() - _t) * 1e-9; HEVI_PROFILE.n_rhs += 1
        end
        tracing && hevi_trace("  stage ", i, ": rhs! done")
        integrator.stats.nf += 1
        _t = hevi_tic()
        hv.fimp!(cache.fI[i], Ui, p, t + tab.cI[i] * dt)
        if hevi_prof_on()
            HEVI_PROFILE.t_fimp += (time_ns() - _t) * 1e-9; HEVI_PROFILE.n_fimp += 1
        end
        @inbounds @. cache.fE[i] = dest - cache.fI[i]
        lwallE && _ark_zero_wall_fE!(cache.fE[i], hv)

        last_is_answer && copyto!(u, Ui)
    end

    #--- combine ---------------------------------------------------------------
    if !tab.stiffly_accurate
        copyto!(u, uprev)
        @inbounds for i = 1:s
            bE = tab.bE[i]
            bI = tab.bI[i]
            bE != 0.0 && (@. u += (dt * bE) * cache.fE[i])
            bI != 0.0 && (@. u += (dt * bI) * cache.fI[i])
        end
        _g0 = time_ns(); wbon && _wb_combined!(u, p); _ark_gap!(7, _g0)
        tracing && hevi_trace("  final rhs! (FSAL for the next step)")
        _t = hevi_tic()
        f(cache.k, u, p, t + dt)
        if hevi_prof_on()
            HEVI_PROFILE.t_rhs += (time_ns() - _t) * 1e-9; HEVI_PROFILE.n_rhs += 1
        end
        integrator.stats.nf += 1
    end

    if lslave
        _ark_slave_hanging!(u, p)
        ARK_FILTER_AT_STEP[] || f(cache.k, u, p, t + dt)     # the FSAL must see the slaved state
    end

    #--- filter once per step, at the step's answer, and refresh the FSAL ------
    # The next step's stage 1 uses f(u) - f_imp(u); both must see the same
    # (filtered) state, so f is re-evaluated after the filter.
    _g0 = time_ns(); wbon && _wb_before_filter!(u, p); _ark_gap!(5, _g0)
    if ARK_FILTER_AT_STEP[]
        _g0 = time_ns(); ark_step_filter!(u, p, t + dt; dt = dt); _ark_gap!(1, _g0)
        _g0 = time_ns(); wbon && _wb_after_filter!(u, p); _ark_gap!(5, _g0)
        _g0 = time_ns(); f(cache.k, u, p, t + dt); _ark_gap!(2, _g0)
        integrator.stats.nf += 1
    end

    _g0 = time_ns(); wbon && _wb_finish!(u, p); _ark_gap!(7, _g0)

    _ark_amr_cache_wmax!(u, p, t + dt)
    ARK_STAGECHECK[] && _ark_wmax_monitor(u, p, t + dt)
    get(ENV, "JEXPRESSO_IMEX_TCHECK", "0") == "1" && _ark_tcheck(u, p, t + dt)
    get(ENV, "JEXPRESSO_IMEX_MASSMON", "0") == "1" && _ark_mass_monitor(u, p, t + dt)
    tracing && hevi_trace("step ", HEVI_STEP_COUNT[], " end")
    _g0 = time_ns(); HEVI_MONITOR[] && hevi_monitor_step!(u, p); _ark_gap!(4, _g0)
    if hevi_prof_on()
        ARK_GAPT[8] += (Base.gc_num().pause - _wbgc) * 1e-9; ARK_GAPN[8] += 1
        HEVI_PROFILE.t_step += (time_ns() - _tstep) * 1e-9; HEVI_PROFILE.n_step += 1
        HEVI_PROFILE.n_step >= HEVI_PROF_EVERY[] && hevi_profile_report!()
    end
    return nothing
end

#=----------------------------------------------------------------------------
 Linear IMEX experiment (JEXPRESSO_IMEX_LINEXP=1, run at the first step, then exit).

 At rest the full rhs! linearises to the implicit operator A (imex_jacobian_check),
 so the model reduces to "integrate du/dt = A (u - qe) with the ARK, filter per
 stage". This integrates exactly that, with the model's own A (hv.fimp!), stage
 solve (hv.solve!) and filter!, and nothing else -- no rhs!, no physics, no BCs
 beyond what A carries -- from a deterministic seed in E above 10 km:

   DIRK : ARS343 implicit half only (aE terms vanish, f_exp = 0), filter on each
          stage value after its solve (as rhs! does in :stage mode)
   CK54 : Carpenter-Kennedy 2N54 on A, filter on the register before each stage
          (as rhs! does for the explicit run)
 filter "dev": every equation filtered as a deviation from qe (linear);
 filter "v2" : :filter_dev_eqs as the deck sets it (rho, E as totals -> affine);
 filter "off": no filter.
 Printed every JEXPRESSO_IMEX_LINEXP_EVERY steps, over nodes with z > 10 km:
 |rho w|max and the horizontal-anomaly |rho w'|max (per-level mean removed),
 and |E'|max, with the growth rate of the anomaly since the previous print.
----------------------------------------------------------------------------=#
function imex_linear_experiment(p, hv, tab, dt)
    npoin = Int(p.mesh.npoin); neqs = Int(p.neqs); qe = p.qp.qe
    comm = p.mesh.parts.comm; rank = MPI.Comm_rank(comm)
    _ar(v, o) = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(v, o, comm) : v
    X = @view p.mesh.coords[1, :]; Y = @view p.mesh.coords[2, :]; Z = @view p.mesh.coords[3, :]
    lev = level_of_node(hv.topo, npoin); nlev = hv.topo.nlev
    up = [Z[ip] > 10000.0 for ip = 1:npoin]
    nsteps = parse(Int, get(ENV, "JEXPRESSO_IMEX_LINEXP_STEPS", "11250"))
    every  = parse(Int, get(ENV, "JEXPRESSO_IMEX_LINEXP_EVERY", "250"))
    variants = split(get(ENV, "JEXPRESSO_IMEX_LINEXP", "DIRK:dev,CK54:dev,DIRK:v2,CK54:v2,DIRK:off,CK54:off"), ",")
    Es = _ar(maximum(abs, @view qe[:, 5]), MPI.MAX)
    devsave = get(p.inputs, :filter_dev_eqs, 1:neqs)
    off(ieq) = (ieq - 1) * npoin
    function seed!(u)
        @inbounds for ieq = 1:neqs, ip = 1:npoin
            u[off(ieq) + ip] = qe[ip, ieq]
        end
        @inbounds for ip = 1:npoin
            z = Z[ip]
            (10000.0 <= z <= 24000.0) || continue
            h = sin(X[ip]*12.9898e-3 + Y[ip]*78.233e-3 + z*37.719e-3) * 43758.5453
            u[off(5) + ip] += 1.0e-9 * Es * (2.0*(h - floor(h)) - 1.0)
        end
        return u
    end
    function stats(u)
        lsum = zeros(nlev); lcnt = zeros(nlev)
        @inbounds for ip = 1:npoin
            l = lev[ip]; l == 0 && continue
            lsum[l] += u[off(4)+ip] - qe[ip,4]; lcnt[l] += 1.0
        end
        lsum = _ar(lsum, MPI.SUM); lcnt = _ar(lcnt, MPI.SUM)
        m = lsum ./ max.(lcnt, 1.0)
        wmax = 0.0; wan = 0.0; emax = 0.0
        @inbounds for ip = 1:npoin
            up[ip] || continue
            d = u[off(4)+ip] - qe[ip,4]; l = lev[ip]
            wmax = max(wmax, abs(d)); l > 0 && (wan = max(wan, abs(d - m[l])))
            emax = max(emax, abs(u[off(5)+ip] - qe[ip,5]))
        end
        return _ar(wmax, MPI.MAX), _ar(wan, MPI.MAX), _ar(emax, MPI.MAX)
    end
    # devH / devV: deviation filter in xi,eta only / zeta only (the other 1D
    # filter matrices temporarily set to the identity; fy_t, fz_t wrap fy, fz)
    fx0 = copy(p.fx); fy0 = copy(p.fy); fz0 = copy(p.fz)
    Id  = Matrix{Float64}(I, size(fx0)...)
    # devO: the same erf weights and mu, built on the ORTHOGONAL Legendre basis
    # (f = mu*L*W*inv(L) + (1-mu)*I) instead of init_filter's hierarchical one,
    # whose top mode P4 - P2 moves mu*c4 into P2 on every application.
    ngl = size(fx0, 1)
    xg = ngl == 5 ? [-1.0, -sqrt(3/7), 0.0, sqrt(3/7), 1.0] : error("devO: ngl = 5 only")
    wg = ngl == 5 ? [0.1, 49/90, 32/45, 49/90, 0.1] : nothing
    L = zeros(ngl, ngl); L[:,1] .= 1.0; L[:,2] .= xg
    for n = 1:ngl-2
        L[:,n+2] .= ((2n+1) .* xg .* L[:,n+1] .- n .* L[:,n]) ./ (n+1)
    end
    wk = [Float64(vandeven_modal(k, ngl, 12)) for k = 1:ngl]
    mkO(μ) = μ .* (L * Diagonal(wk) / L) .+ (1 - μ) .* Matrix{Float64}(I, ngl, ngl)
    fOx = mkO(Float64(p.inputs[:mu_x])); fOy = mkO(Float64(p.inputs[:mu_y])); fOz = mkO(Float64(p.inputs[:mu_z]))
    if rank == 0
        Wh = Diagonal(sqrt.(wg)); Wi = Diagonal(1 ./ sqrt.(wg))
        @printf(" [linexp] erf weights %s\n", string(round.(wk; digits = 4)))
        @printf(" [linexp] max sing. value, nodal / LGL-mass norm: hierarchical fx %.4f / %.4f ; orthogonal %.4f / %.4f\n",
                opnorm(fx0), opnorm(Wh * fx0 * Wi), opnorm(fOx), opnorm(Wh * fOx * Wi))
        println(" [linexp] hierarchical fx in Legendre coefficients (rows out P0..P4, cols in):")
        display(round.(L \ fx0 * L; digits = 4)); println()
    end
    function filt!(u, mode)
        mode == "off" && return u
        if mode == "devO"
            p.inputs[:filter_dev_eqs] = 1:neqs
            copyto!(p.fx, fOx); copyto!(p.fy, fOy); copyto!(p.fz, fOz)
            reset_filters!(p)
            filter!(u, p, 0.0, p.uaux, p.mesh.connijk, p.metrics.Je, p.SD, p.SOL_VARS_TYPE;
                    ladapt = get(p.inputs, :ladapt, false))
            copyto!(p.fx, fx0); copyto!(p.fy, fy0); copyto!(p.fz, fz0)
            p.inputs[:filter_dev_eqs] = devsave
            return u
        end
        p.inputs[:filter_dev_eqs] = startswith(mode, "dev") ? (1:neqs) : devsave
        if mode == "devH"
            copyto!(p.fz, Id)
        elseif mode == "devV"
            copyto!(p.fx, Id); copyto!(p.fy, Id)
        end
        reset_filters!(p)
        filter!(u, p, 0.0, p.uaux, p.mesh.connijk, p.metrics.Je, p.SD, p.SOL_VARS_TYPE;
                ladapt = get(p.inputs, :ladapt, false))
        copyto!(p.fx, fx0); copyto!(p.fy, fy0); copyto!(p.fz, fz0)
        p.inputs[:filter_dev_eqs] = devsave
        return u
    end
    ns = tab.s
    fI = [zeros(npoin*neqs) for _ = 1:ns]
    tmp = zeros(npoin*neqs); U = zeros(npoin*neqs); du = zeros(npoin*neqs); k = zeros(npoin*neqs)
    A2 = (0.0, -567301805773/1357537059087, -2404267990393/2016746695238,
          -3550918686646/2091501179385, -1275806237668/842570457699)
    B2 = (1432997174477/9575080441755, 5161836677717/13612068292357, 1720146321549/2090206949498,
          3134564353537/4481467310338, 2277821191437/14882151754819)
    for v in variants
        scheme, fmode = split(v, ":")
        u = seed!(zeros(npoin*neqs))
        rank == 0 && println("\n [linexp] ", scheme, " filter=", fmode, " dt=", dt, " tableau=", tab.name)
        _, a0, _ = stats(u); t0 = 0.0
        for n = 1:nsteps
            if scheme == "DIRK" || scheme == "DIRKs"
                hv.fimp!(fI[1], u, p, 0.0)
                for i = 2:ns
                    copyto!(tmp, u)
                    for j = 1:i-1
                        aI = tab.aI[i, j]; aI != 0.0 && (@. tmp += (dt * aI) * fI[j])
                    end
                    hv.solve!(U, tmp, p, dt * tab.aI[i, i])
                    scheme == "DIRK" && filt!(U, fmode)     # DIRKs: once per step, below
                    hv.fimp!(fI[i], U, p, 0.0)
                end
                copyto!(u, U)                          # ARS343 is stiffly accurate
                scheme == "DIRKs" && filt!(u, fmode)
            else
                fill!(du, 0.0)
                for st = 1:5
                    filt!(u, fmode)
                    hv.fimp!(k, u, p, 0.0)
                    @. du = A2[st] * du + dt * k
                    @. u += B2[st] * du
                end
            end
            if n % every == 0 || n == nsteps
                wm, wa, em = stats(u)
                if !isfinite(wa) || wa > 1.0e6
                    rank == 0 && @printf("   step %6d t=%8.1f  non-finite / blown up\n", n, n*dt)
                    break
                end
                σ = (wa > 0 && a0 > 0) ? log(wa / a0) / (n*dt - t0) : NaN
                rank == 0 && @printf("   step %6d t=%8.1f  |rho w|max %.3e  anomaly %.3e  |E'|max %.3e  growth %+.3e 1/s\n",
                                     n, n*dt, wm, wa, em, σ)
                a0 = wa; t0 = n*dt
            end
        end
        flush(stdout)
    end
    return nothing
end
