#=============================================================================
 operator.jl -- the linear vertical acoustic-gravity operator A, and its
 assembly into one banded matrix per vertical column.

 WHAT IS TREATED IMPLICITLY
 --------------------------
 Only the terms that carry the vertical sound wave, linearised about the
 reference state qe:

     d(dρ)/dt   = -d/dz [ d(ρw) ]
     d(dρw)/dt  = -d/dz [ beta * d(ρθ) ]  -  g * dρ
     d(dρθ)/dt  = -d/dz [ θbar * d(ρw) ]

 with beta = dp/d(ρθ) evaluated on the reference state. Since p = C0 (ρθ)^γ,
 beta = γ p / (ρθ), which is c²/θ. Vertical *advection* stays explicit: on
 this grid |w|/Δz is ~1/800 of c/Δz, so making it implicit would buy nothing
 and would cost a refactorisation every step.

 The operator is affine-free by construction: it acts on the deviation
 (u - qe), so f_imp(qe) = 0 exactly. The reference state is therefore an
 exact steady state of the implicit part, and whatever discrete hydrostatic
 imbalance the code already has stays entirely inside the explicit part,
 untouched. Nothing about the split can create or destroy balance.

 The explicit part is then, by definition,

     f_exp(u) = rhs!(u) - f_imp(u)

 computed as a subtraction rather than as a second, separately-written RHS.
 That costs one extra (cheap) A-application per stage and buys the guarantee
 that no physics can be lost or double-counted in the split -- every source,
 every boundary condition, the SGS closure, the wall model and the sponge
 all remain exactly as the explicit code computes them.

 WHY THE MATRIX IS ASSEMBLED BY PROBING
 --------------------------------------
 The banded matrix is not derived on paper and transcribed. It is extracted
 by applying the operator to a set of structured probe vectors, which is
 possible because A couples a node only to nodes within +-(ngl-1) levels of
 it in the same column. Colouring the levels modulo S = 2(ngl-1)+1 makes each
 probe pick out exactly one band entry per row, so S * nimp applications of
 the (cheap) operator recover the matrix exactly.

 This matters more than it looks. The assembled matrix is then guaranteed to
 be the matrix OF THE OPERATOR THAT IS ACTUALLY APPLIED -- including the DSS
 sum, the inverse mass matrix, the metric terms on a warped mesh and the
 boundary flux treatment. A hand-derived matrix that disagrees with the
 operator in any of those would not be caught by a convergence test; it would
 quietly degrade the implicit solve into a mediocre preconditioner and show
 up only as an unexplained step-size limit.
=============================================================================#

"""
    HEVIOperator

Everything the vertical implicit operator needs, built once at setup.

  `vars`     which solution components are implicit: `(1,4,5)` on a mesh whose
             ζ lines are vertical, `(1,2,3,4,5)` when the mesh is warped and
             dζ/dx, dζ/dy do not vanish
  `beta`     dp/d(ρθ) on the reference state, per node
  `thetabar` reference θ, per node
  `wtop`     per-node flag: node sits on the domain floor or lid, where the
             implicit vertical mass flux is set to zero
  `wallx`    per-node flag: node sits on a free-slip boundary whose normal is
             x, where the implicit x mass flux is set to zero. Only the FULL
             operator reads it -- the vertical one carries no x flux to zero.
  `wally`    the same for y
  `V`, `R`   work arrays, npoin x nimp: operator input (deviation) and output
  `vd`       implicit vertical diffusion coefficients, or `nothing` when
             diffusion is left explicit. See vdiffusion.jl.
"""
# Probing a rank-LOCAL operator (vprecond_algebraic.jl, several ranks): no MPI sum and
# the rank's own mass, so the probed rows are this rank's subdomain operator.
const HEVI_LOCAL_ASSEMBLY = Ref(false)
# Probing the preconditioner WITHOUT the non-conforming gather/scatter: a hanging
# node's row couples to a whole parent face (hundreds of points), which costs
# thousands of probe colours; without it the pattern is the zeta lines alone.
const HEVI_PROBE_NO_NC    = Ref(false)
const HEVI_NC_SCRATCH     = Ref{Matrix{Float64}}(zeros(0, 0))
const HEVI_NC_QEL         = Ref{Array{Float64, 5}}(zeros(0, 0, 0, 0, 0))
const HEVI_PROBE_NCLOCAL  = Ref{Union{Nothing, Array{Float64, 3}}}(nothing)
const HEVI_PROBE_NCFACETS = Ref{Vector{Tuple{Int, Int}}}(Tuple{Int, Int}[])   # (child element, parent facet id) per slot
# Implicit vertical advection (JEXPRESSO_IMEX_VADV=1, full operator only): the
# vertical flux Q w linearised about the current state ubar, beyond what the
# acoustic part already holds, with (wb, ub, vb, hb) = (w, u, v, hl) at ubar.
# Refreshed every step by the ARK stepper; frozen within a step.
const HEVI_VADV_ON   = Ref(false)
const HEVI_VADV_COEF = Ref{NTuple{4, Vector{Float64}}}((Float64[], Float64[], Float64[], Float64[]))
const HEVI_NC_QTMP        = Ref{Matrix{Float64}}(zeros(0, 0))
const HEVI_LOCAL_MINV     = Ref{Vector{Float64}}(Float64[])

struct HEVIOperator{TF <: AbstractFloat, CT}
    vars::Vector{Int}
    nimp::Int
    # slot[ieq] is the position of equation ieq inside the packed nimp-wide
    # layout, or 0 when that equation is not implicit. Resolved once, here,
    # rather than by findfirst inside hevi_apply_A! -- findfirst returns
    # Union{Nothing,Int}, which makes the whole inner loop type-unstable and
    # would box on every node.
    slot::NTuple{7, Int}
    beta::Vector{TF}
    thetabar::Vector{TF}
    # ENERGY FORMULATION (see hevi_fill_coeffs!). With the θ equation the
    # pressure depends on ρθ alone, so δp = beta*δΘ, gammarho = 0 and
    # thetap = thetabar, and every path below is bit-identical to the
    # θ-only code. With E = ρ hl the pressure also depends on ρ:
    #     δp = beta*δE + gammarho*δρ,      thetap = thetabar + gammarho/beta
    # thetabar stays the ADVECTED quantity (hl), thetap is what multiplies δρ
    # in the pressure relation P/beta = q + thetap*ρ that the Schur
    # elimination inverts. c^2 = beta*thetap.
    gammarho::Vector{TF}
    thetap::Vector{TF}
    # the equation of state the coefficients were computed from: `nothing`
    # for θ, else a NamedTuple (p = (ip, U) -> pressure, neqs) -- kept so that
    # a :PS relinearisation can recompute them from the current state
    eos::Any
    wall::Vector{Bool}
    wallx::Vector{Bool}
    wally::Vector{Bool}
    V::Matrix{TF}
    R::Matrix{TF}
    rhs_el::Array{TF,5}
    RHS::Matrix{TF}
    vaux::Vector{TF}
    # per-ζ-line flux scratch, hoisted out of the element loop
    Fv::Matrix{TF}
    Gv::Matrix{TF}
    Hv::Matrix{TF}
    dss_cache::CT
    lwall_flux::Bool
    # `full = false` is the HEVI operator proper: only the ζ-derivative part of
    # the flux divergence, which is what makes it column-local and bandable.
    # `full = true` keeps the ξ and η sweeps as well, giving the COMPLETE
    # linear acoustic-gravity operator in all three directions. That one is not
    # column-local and is never factorised -- it exists to be APPLIED, as the
    # fast operator of an acoustic-substepping split, where the outer step sees
    # no sound at all. Same fluxes, same reference state, same wall treatment,
    # same DSS and mass division; only the derivative sweeps differ.
    full::Bool
    # element-wide flux scratch, allocated only when `full` (ngl^3 x nimp)
    F3::Array{TF,4}
    G3::Array{TF,4}
    H3::Array{TF,4}
    # Implicit vertical diffusion, or `nothing` when the deck leaves diffusion
    # explicit. It rides on the operator rather than beside it because every
    # consumer -- the matrix probing in factorize.jl, the Krylov matvec, the
    # column preconditioner -- has to see ONE operator. A diffusion term that
    # the band did not know about would turn the exact column solve into a
    # mediocre preconditioner and show up only as an iteration count.
    vd::Union{Nothing, VerticalDiffusion{TF}}
    # ADVECTIVE FORM OF THE THETA ROW.
    #
    # Flux form is  A_Theta = -Div[thetabar .* W m].
    # Advective is  A_Theta = -( thetabar .* Div[W m] + (W m) . grad(thetabar) ).
    #
    # The two are IDENTICAL in the continuum -- Div(tb*m) = tb*Div(m) + m.grad(tb)
    # -- and differ only in how the discrete operator is assembled, i.e. by the
    # aliasing of the LGL quadrature on the product. They are NOT the same
    # matrix, and the difference stays explicit in f_exp = rhs! - f_imp, so it
    # has to be measured rather than assumed harmless: see
    # test/hevi/test_theta_advective.jl.
    #
    # Why bother: with the flux form, eliminating Theta introduces Div OF THE
    # UNKNOWN momentum, so the Schur reduction does not close on one scalar and
    # rho survives it. With the advective form the coupling is POINTWISE
    # (grad(thetabar) is a known coefficient), which is exactly what lets
    # Giraldo's reduction collapse to a single pressure unknown.
    #
    # ONLY THE `full` KERNEL HONOURS THIS. `_hevi_A_elements_full!` takes the
    # flag and the gradient arrays; the vertical `_hevi_A_elements!` does not
    # and always applies the FLUX row. So on a `full = false` operator this flag
    # changes nothing about the operator -- its whole effect is to fill
    # `dtbd*` below. That is not a bug to route around: schur_precond.jl WANTS
    # exactly that, because it builds the scalar Helmholtz out of the
    # continuity and momentum rows plus grad(thetabar) and never reads the
    # Theta row at all. It is recorded here because the flag looks like it
    # should change the operator, and silently does not.
    theta_advective::Bool
    # grad(thetabar), per node, computed once at setup. Zero-length when the
    # flux form is in use.
    dtbdx::Vector{TF}
    dtbdy::Vector{TF}
    dtbdz::Vector{TF}
    # MOISTURE IN THE ACOUSTICS (equation 6, :imex_implicit_qt). The pressure of
    # the moist energy set depends on rho*qt -- virtual temperature, and in
    # saturated air the latent heat of what condenses -- so with rho*qt explicit
    # the pair rho*w <-> rho*qt is an explicit "moist sound wave" with
    # c^2 = gq*qt (30-60 m/s): CFL 3.3-3.5 at dt 2 on a 36 m AMR level-2 grid,
    # where ARS343's explicit half is stable to 2.8 (it blew up 25 s after
    # every level-2 refinement). gq = dp/d(rho qt), qtbar = qt the flux carries.
    gq::Vector{TF}
    qtbar::Vector{TF}
    # grad(qtbar) for the ADVECTIVE rho*qt row (theta_advective with equation 6):
    # the Schur reduction needs that row pointwise in m, exactly as the Theta row
    dqbdx::Vector{TF}
    dqbdy::Vector{TF}
    dqbdz::Vector{TF}
    # PRECIPITATION IN THE ACOUSTICS (equation 7, :imex_implicit_qp), the same way.
    # hl excludes the latent heat of precipitation, so T = T(hl) + (Lc/cp) qp and
    # Tv = T (1 + 0.61 qt - qp): dp/d(rho qp) ~ 6e5, twice gq, and the explicit
    # rho*w <-> rho*qp pair has c^2 = gp*qp. In a rain shaft on the level-2 grid
    # that crossed ARS343's 2.8 and blew up 30 s after a refinement (t = 3032).
    gp::Vector{TF}
    qpbar::Vector{TF}
    dpbdx::Vector{TF}
    dpbdy::Vector{TF}
    dpbdz::Vector{TF}
end

"""
    hevi_choose_vars(metrics, nelem, ngl, comm) -> Vector{Int}

Decide whether the horizontal momenta have to join the implicit set.

The ζ-direction flux divergence is `dF/dζ dζ/dx + dG/dζ dζ/dy + dH/dζ dζ/dz`.
On a mesh whose ζ lines are truly vertical the first two vanish and the sound
wave along a column only involves (ρ, ρw, ρθ). On a terrain-following mesh
they do not, the ζ-direction acoustic operator picks up ρu and ρv, and
leaving them out would make the implicit operator an approximation rather
than the exact Jacobian of the split.

Deciding this from the metrics rather than from `:lwarp` means a mesh that is
warped by any other route still gets the right operator.
"""
function hevi_choose_vars(metrics, comm)
    mx = maximum(abs, metrics.dζdx)
    my = maximum(abs, metrics.dζdy)
    mz = maximum(abs, metrics.dζdz)
    if MPI.Comm_size(comm) > 1
        mx = MPI.Allreduce(mx, MPI.MAX, comm)
        my = MPI.Allreduce(my, MPI.MAX, comm)
        mz = MPI.Allreduce(mz, MPI.MAX, comm)
    end
    return (max(mx, my) <= 1.0e-10 * max(mz, eps())) ? [1, 4, 5] : [1, 2, 3, 4, 5]
end

#=============================================================================
 REFERENCE COEFFICIENTS: θ OR ENERGY
 -----------------------------------
 θ equation (p = C0 (ρθ)^γ):  beta = dp/d(ρθ) = γp/ρθ,  thetabar = θ,
                               gammarho = 0,             thetap = thetabar.

 Energy equation (E = ρ hl, hl = cp T + g z - L(qn + qp), p = ρ Rd Tv, no
 pressure-work term -- the GIGALES set):
     beta     = ∂p/∂E |ρ,ρqt,ρqp
     gammarho = ∂p/∂ρ |E,ρqt,ρqp
     thetabar = hl                       (what the energy row advects)
     thetap   = hl + gammarho/beta       (P/beta = q + thetap*ρ)
 Unsaturated these are beta = Rd ε/cp, gammarho = -beta g z - Rd T (0.61 qt - qp),
 ε = 1 + 0.61 qt - qp, and c^2 = beta*thetap ≈ Rd T: the ISOTHERMAL sound
 speed, because the energy equation carries no pressure work. They are taken
 here by central differences of the model's OWN equation of state rather than
 from those formulae, so that saturated nodes (where compression condenses
 and releases latent heat) and the Tv details come out consistent with the
 pressure rhs! actually uses. The derivation is in
 imex_rhohl_linearization.md.
=============================================================================#

# :imex_dirichlet_walls => true makes the implicit operator honour the free-slip
# walls the explicit rhs! imposes: the NORMAL-momentum row is zeroed at floor/lid
# (and lateral-wall) nodes, so the stage solve itself keeps the normal velocity
# there instead of rhs! projecting it away afterwards. Without it the implicit
# solve leaves w != 0 on the lid, rhs! zeroes it in place, and f_imp is re-evaluated
# at the projected state -- a boundary-local inconsistency that blew up the
# 25 km lid of GIGALES (rho ~1/40 of the surface) under IMEX. The rows coupling
# the wall-normal momentum into mass/energy are already masked (:imex_wall_flux),
# so A applied to a wall-normal-velocity-only field is then exactly zero.
const HEVI_DIRICHLET_WALLS = Ref(false)

@inline _hevi_q(s::AbstractMatrix, ip, ieq, npoin) = s[ip, ieq]
@inline _hevi_q(s::AbstractVector, ip, ieq, npoin) = s[(ieq - 1) * npoin + ip]

"""
    hevi_default_eos(params) -> nothing | (p = (ip, U) -> pressure, neqs)

`nothing` selects the θ coefficients. For `:energy_equation => "energy"` with
moisture, see `hevi_energy_eos`. Anything else is refused: an operator built
from θ coefficients on an energy state is not the acoustic subsystem of that
state, and the IMEX split would be consistent but unstable at the step sizes
it exists for.
"""
function hevi_default_eos(params)
    hasproperty(params, :inputs) || return nothing
    eq = get(params.inputs, :energy_equation, "theta")
    eq == "theta" && return nothing
    eq == "energy" ||
        error("HEVI/IMEX: :energy_equation => \"$eq\" has no implicit acoustic ",
              "linearisation; only \"theta\" and \"energy\" (with :lmoist) are supported.")
    get(params.inputs, :lmoist, false) == true ||
        error("HEVI/IMEX: :energy_equation => \"energy\" without :lmoist has no ",
              "equation of state here (the energy pressure comes from the moist ",
              "saturation adjustment).")
    neqs = Int(params.neqs)
    neqs >= 7 ||
        error("HEVI/IMEX: the moist energy set needs ρ, ρu, ρv, ρw, ρhl, ρqt, ρqp; neqs = $neqs.")
    return hevi_energy_eos(neqs, params.mesh.coords, MicrophysicalConst{Float64}(),
                           PhysicalConst{Float64}())
end

"""
    hevi_energy_eos(neqs, coords, MicroConst, PhysConst) -> (p = (ip, U) -> pressure, neqs)

The pressure of the TOTAL conserved state `U` (length `neqs`) at node `ip`,
computed by the SAME routine that fills `uaux[:,end]` on the CPU path --
`saturation_adjustment_sam_microphysics!` (SAM's saturation adjustment, then
p = ρ Rd Tv) -- applied to a one-point copy. Deliberately not
`saturation_adjustment_sam_microphysics_gpu`: that one's final pressure call
passes `Temp =` to `moistPressure`, which has no such keyword, and uses T where
the CPU path uses Tv.
"""
function hevi_energy_eos(neqs::Int, coords, MicroConst, PhysConst)
    ua  = zeros(Float64, 1, neqs + 1)
    qe1 = zeros(Float64, 1, neqs + 1)          # only read under PERT, which HEVI refuses
    T1, qn1, qi1, qc1, qr1, qs1, qg1, qsat1, z1 = (zeros(Float64, 1) for _ = 1:9)
    function p(ip, U)
        @inbounds for ieq = 1:neqs
            ua[1, ieq] = U[ieq]
        end
        z1[1] = coords[3, ip]
        saturation_adjustment_sam_microphysics!(ua, qe1, T1, qn1, qi1, qc1, qr1, qs1, qg1, qsat1,
                                                z1, 1, MicroConst, PhysConst, NSD_3D(), false)
        return ua[1, end]
    end
    return (p = p, neqs = neqs)
end

"""
    hevi_fill_coeffs!(beta, gammarho, thetabar, thetap, state, npoin, eos) -> nbad

Fill the reference coefficients from `state` (`npoin x neqs` like `qe`, or the
flat ODE vector `u`). Nodes with a non-positive ρ (or ρθ / E), or where the
energy linearisation is not acoustic (beta <= 0 or c^2 <= 0), keep their
previous values; their count is returned so the caller can refuse or warn.

The relative difference step 1e-4 is chosen against the saturation
adjustment's Newton tolerance (|dT| < 1e-4 K): a pressure difference of
O(10) Pa keeps that noise below 1e-3 relative, while the truncation error of
the central difference stays O(1e-8).
"""
function hevi_fill_coeffs!(beta, gammarho, thetabar, thetap, state, npoin::Int, eos;
                           gq = nothing, qtbar = nothing, gp = nothing, qpbar = nothing)
    if eos === nothing
        PhysConst = PhysicalConst{Float64}()
        γ = PhysConst.γ
        nbad = 0
        @inbounds for ip = 1:npoin
            ρ  = _hevi_q(state, ip, 1, npoin)
            ρθ = _hevi_q(state, ip, 5, npoin)
            if ρ > 0 && ρθ > 0
                p = perfectGasLaw_ρθtoP(PhysConst, ρ, ρθ / ρ)
                beta[ip]     = γ * p / ρθ         # dp/d(ρθ) = c^2/θ
                thetabar[ip] = ρθ / ρ
                gammarho[ip] = 0.0
                thetap[ip]   = thetabar[ip]
            else
                nbad += 1
            end
        end
        isdefined(@__MODULE__, :FIMP_COEF_GEN) && (FIMP_COEF_GEN[] += 1)   # f_imp device cache
        return nbad
    end
    neqs = Int(eos.neqs)
    U = zeros(Float64, neqs)
    nbad = 0
    rel = 1.0e-4
    @inbounds for ip = 1:npoin
        for ieq = 1:neqs
            U[ieq] = _hevi_q(state, ip, ieq, npoin)
        end
        ρ = U[1]; E = U[5]
        if !(ρ > 0 && E > 0)
            nbad += 1; continue
        end
        hE = rel * E
        U[5] = E + hE; pp = eos.p(ip, U)
        U[5] = E - hE; pm = eos.p(ip, U)
        U[5] = E
        α = (pp - pm) / (2hE)
        hρ = rel * ρ
        U[1] = ρ + hρ; pp = eos.p(ip, U)
        U[1] = ρ - hρ; pm = eos.p(ip, U)
        U[1] = ρ
        γρ = (pp - pm) / (2hρ)
        hl = E / ρ
        c2 = α * hl + γρ
        if !(α > 0 && c2 > 0 && isfinite(α) && isfinite(γρ))
            nbad += 1; continue
        end
        if gq !== nothing && neqs >= 6
            # dp/d(rho qt) at fixed rho, E: central where rho*qt allows it, else one-sided
            ρq = U[6]
            # a larger step than for E: dp/d(rho qt) is ~5e4 Pa per kg/m^3, so 1e-4 rho*qt
            # moves p by ~0.1 Pa, the size of the saturation adjustment's own noise
            hq = max(5.0e-3 * abs(ρq), 1.0e-6 * ρ)
            U[6] = ρq + hq; pp = eos.p(ip, U)
            if ρq > 2hq
                U[6] = ρq - hq; pm = eos.p(ip, U); gq[ip] = (pp - pm) / (2hq)
            else
                U[6] = ρq; pm = eos.p(ip, U); gq[ip] = (pp - pm) / hq
            end
            U[6] = ρq
            qtbar[ip] = ρq / ρ
        end
        if gp !== nothing && neqs >= 7
            # dp/d(rho qp): T carries (Lc/cp) qp directly, so ~6e5 Pa per kg/m^3; the
            # floor keeps the step's pressure change ~1 Pa where it does not rain
            ρp = U[7]
            hp = max(5.0e-3 * abs(ρp), 2.0e-6 * ρ)
            U[7] = ρp + hp; pp = eos.p(ip, U)
            if ρp > 2hp
                U[7] = ρp - hp; pm = eos.p(ip, U); gp[ip] = (pp - pm) / (2hp)
            else
                U[7] = ρp; pm = eos.p(ip, U); gp[ip] = (pp - pm) / hp
            end
            U[7] = ρp
            qpbar[ip] = max(ρp, 0.0) / ρ
        end
        beta[ip]     = α
        gammarho[ip] = γρ
        thetabar[ip] = hl
        thetap[ip]   = c2 / α
    end
    isdefined(@__MODULE__, :FIMP_COEF_GEN) && (FIMP_COEF_GEN[] += 1)       # f_imp device cache
    return nbad
end

"""
    build_hevi_operator(params, topo, vars; lwall_flux = true, full = false,
                        wallx = nothing, wally = nothing) -> HEVIOperator

`wallx` / `wally` are per-node free-slip flags for the lateral boundaries.
They are only meaningful for the FULL operator -- the vertical one carries no
horizontal mass flux to zero -- and default to "no lateral wall", which is
what a laterally periodic case wants. See `imex_lateral_walls`.
"""
function build_hevi_operator(params, topo::ColumnTopology, vars::Vector{Int};
                             lwall_flux::Bool = true, full::Bool = false,
                             wallx::Union{Nothing, AbstractVector{Bool}} = nothing,
                             wally::Union{Nothing, AbstractVector{Bool}} = nothing,
                             vdiff::Bool = false, theta_advective::Bool = false,
                             eos = hevi_default_eos(params))

    mesh  = params.mesh
    npoin = Int(mesh.npoin)
    nelem = Int(mesh.nelem)
    ngl   = Int(mesh.ngl)
    nimp  = length(vars)
    TF    = Float64

    # ρ, ρw and ρθ are what carry the vertical sound wave; without all three
    # the operator is not the acoustic subsystem and the buoyancy coupling has
    # nowhere to read δρ from.
    issubset([1, 4, 5], vars) ||
        error("HEVI: the implicit variable set must contain 1 (ρ), 4 (ρw) and 5 (ρθ); ",
              "got $vars. Check :hevi_vars in the deck.")
    all(v -> 1 <= v <= 7, vars) ||
        error("HEVI: :hevi_vars entries must be equation indices in 1:7; got $vars.")
    (6 in vars && (eos === nothing || Int(params.neqs) < 6)) &&
        error("HEVI/IMEX: rho*qt (equation 6) in the implicit set needs the moist energy set.")
    (7 in vars && (eos === nothing || Int(params.neqs) < 7 || !(6 in vars))) &&
        error("HEVI/IMEX: rho*qp (equation 7) in the implicit set needs the moist energy set ",
              "with precipitation and rho*qt (equation 6) implicit as well.")
    HEVI_DIRICHLET_WALLS[] = hasproperty(params, :inputs) &&
                             get(params.inputs, :imex_dirichlet_walls, false) == true
    qe = params.qp.qe
    beta     = zeros(TF, npoin)
    thetabar = zeros(TF, npoin)
    gammarho = zeros(TF, npoin)
    thetap   = zeros(TF, npoin)
    gq    = zeros(TF, 6 in vars ? npoin : 0)
    qtbar = zeros(TF, 6 in vars ? npoin : 0)
    gp    = zeros(TF, 7 in vars ? npoin : 0)
    qpbar = zeros(TF, 7 in vars ? npoin : 0)
    _amrt!("        operator: setup, allocations")
    nbad = hevi_fill_coeffs!(beta, gammarho, thetabar, thetap, qe, npoin, eos;
                             gq = 6 in vars ? gq : nothing, qtbar = 6 in vars ? qtbar : nothing,
                             gp = 7 in vars ? gp : nothing, qpbar = 7 in vars ? qpbar : nothing)
    # θ keeps its historical behaviour (zero coefficients where the reference
    # is non-positive, e.g. a Laguerre layer); an energy reference that is not
    # acoustic somewhere is a setup error, not something to run through.
    eos === nothing || nbad == 0 ||
        error("HEVI/IMEX energy linearisation: $nbad reference node(s) with ",
              "non-positive ρ or E, or with dp/dE <= 0 or c^2 <= 0.")

    # Floor and lid nodes, from the column topology: level 1 is the global
    # ground, level nlev the global lid. Everything in between is interior
    # even where it sits on a rank boundary.
    _amrt!("        operator: coefficients from qe (eos)")
    wall = falses(npoin)
    if lwall_flux && HEVI_RELAXED_TOPOLOGY[]
        # columns end at refinement interfaces under static AMR: use the flat floor/lid
        zc = @view mesh.coords[3, :]
        zlo = Float64(mesh.zmin); zhi = Float64(mesh.zmax); tolz = 1.0e-6 * (zhi - zlo)
        @inbounds for ip = 1:npoin
            (abs(zc[ip] - zlo) < tolz || abs(zc[ip] - zhi) < tolz) && (wall[ip] = true)
        end
    elseif lwall_flux
        @inbounds for ic = 1:topo.ncol
            for il in (1, topo.nlev)
                ip = topo.node[il, ic]
                ip != 0 && (wall[ip] = true)
            end
        end
    end

    V   = zeros(TF, npoin, nimp)
    R   = zeros(TF, npoin, nimp)
    rhs_el = zeros(TF, nelem, ngl, ngl, ngl, nimp)
    RHS = zeros(TF, npoin, nimp)
    vaux = zeros(TF, npoin)
    _amrt!("        operator: walls, RSF fields")
    cache = setup_assembler(mesh.SD, RHS, mesh.ip2gip, mesh.gip2owner)
    _amrt!("        operator: assembler")

    slot = ntuple(ieq -> something(findfirst(==(ieq), vars), 0), 7)

    # The full operator carries the horizontal acoustic terms, so it needs the
    # horizontal momenta in its variable set; refusing here beats producing an
    # operator that silently drops half the sound wave.
    if full && !issubset([1, 2, 3, 4, 5], vars)
        error("The full acoustic operator needs all five equations in its ",
              "variable set (it carries the horizontal pressure gradient and ",
              "mass flux); got $vars.")
    end

    # Lateral free-slip flags. Length-checked here rather than trusted: a
    # caller handing over a vector built against a different npoin would
    # otherwise silently index out of a neighbouring node's flag.
    wx = wallx === nothing ? falses(npoin) : Vector{Bool}(wallx)
    wy = wally === nothing ? falses(npoin) : Vector{Bool}(wally)
    (length(wx) == npoin && length(wy) == npoin) ||
        error("HEVI/IMEX: the lateral wall flags must be npoin = $npoin long; got ",
              "$(length(wx)) and $(length(wy)).")

    # The implicit variable set has to be able to hold what diffusion acts on
    # before the coefficients are built against it; `vdiff_vars` is what widens
    # it, and a caller that skipped that step would get an operator whose
    # diffusion silently covers only some of the stiff terms.
    vd = nothing
    if vdiff
        missing_v = filter(ieq -> ieq ∉ vars, (2, 3, 4, 5))
        isempty(missing_v) ||
            error("HEVI/IMEX: implicit vertical diffusion needs equations 2, 3, 4 and 5 ",
                  "in the implicit variable set (diffusion acts on u, v, w and theta); ",
                  "got $vars, missing $(collect(missing_v)). Pass the set through ",
                  "vdiff_vars(params, inputs, vars) before building the operator.")
        vd = build_vertical_diffusion(params, copy(vars))
    end

    z4(n) = zeros(TF, n, n, n, nimp)
    op = HEVIOperator{TF, typeof(cache)}(
        copy(vars), nimp, slot, beta, thetabar, gammarho, thetap, eos,
        Vector(wall), wx, wy,
        V, R, rhs_el, RHS, vaux,
        zeros(TF, ngl, nimp), zeros(TF, ngl, nimp), zeros(TF, ngl, nimp),
        cache, lwall_flux, full,
        full ? z4(ngl) : z4(0), full ? z4(ngl) : z4(0), full ? z4(ngl) : z4(0),
        vd, theta_advective,
        theta_advective ? zeros(TF, npoin) : TF[],
        theta_advective ? zeros(TF, npoin) : TF[],
        theta_advective ? zeros(TF, npoin) : TF[],
        gq, qtbar,
        (theta_advective && 6 in vars) ? zeros(TF, npoin) : TF[],
        (theta_advective && 6 in vars) ? zeros(TF, npoin) : TF[],
        (theta_advective && 6 in vars) ? zeros(TF, npoin) : TF[],
        gp, qpbar,
        (theta_advective && 7 in vars) ? zeros(TF, npoin) : TF[],
        (theta_advective && 7 in vars) ? zeros(TF, npoin) : TF[],
        (theta_advective && 7 in vars) ? zeros(TF, npoin) : TF[])
    theta_advective && hevi_fill_gradthetabar!(op, params)
    return op
end

"""
    hevi_fill_gradthetabar!(op, params)

`grad(thetabar)` at every node, for the advective Theta row.

Computed by APPLYING THE OPERATOR ITSELF rather than by a second derivative
kernel: block row 2 is `A_rho_u = -Gradx[P]` with `P = beta.*Theta` (pinned in
test_schur_blocks.jl), so feeding a state whose only non-zero is
`Theta = thetabar./beta` makes the momentum slots exactly `-grad(thetabar)`.

That reuses the metric handling, the DSS and the mass division that are
already verified, and guarantees the gradient is the SAME discrete gradient
the rest of the operator uses. A second implementation could disagree with it
in a way that no self-check would catch, because both would be internally
consistent.

The flux term must be OFF while this runs (`theta_advective` is set but the
gradient is still zero, so the advective branch would read zeros); it is called
with the operator's own Theta row inactive because the momentum rows do not
depend on it.
"""
function hevi_fill_gradthetabar!(op::HEVIOperator, params)
    npoin = length(op.thetabar)
    V = zeros(Float64, npoin, op.nimp)
    W = zeros(Float64, npoin, op.nimp)
    sθ = op.slot[5]
    @inbounds for ip = 1:npoin
        V[ip, sθ] = op.thetabar[ip] / op.beta[ip]      # so that beta*Theta == thetabar
    end
    hevi_apply_A!(W, V, params, op)
    su, sv, sw = op.slot[2], op.slot[3], op.slot[4]
    @inbounds for ip = 1:npoin
        op.dtbdx[ip] = -W[ip, su]
        op.dtbdy[ip] = -W[ip, sv]
        op.dtbdz[ip] = -W[ip, sw]
    end
    # grad(qtbar) the same way: the same discrete gradient, nc treatment included
    if length(op.dqbdx) == npoin
        fill!(V, 0.0)
        @inbounds for ip = 1:npoin
            V[ip, sθ] = op.qtbar[ip] / op.beta[ip]
        end
        hevi_apply_A!(W, V, params, op)
        @inbounds for ip = 1:npoin
            op.dqbdx[ip] = -W[ip, su]
            op.dqbdy[ip] = -W[ip, sv]
            op.dqbdz[ip] = -W[ip, sw]
        end
    end
    if length(op.dpbdx) == npoin
        fill!(V, 0.0)
        @inbounds for ip = 1:npoin
            V[ip, sθ] = op.qpbar[ip] / op.beta[ip]
        end
        hevi_apply_A!(W, V, params, op)
        @inbounds for ip = 1:npoin
            op.dpbdx[ip] = -W[ip, su]
            op.dpbdy[ip] = -W[ip, sv]
            op.dpbdz[ip] = -W[ip, sw]
        end
    end
    return op
end


"""
    _hevi_A_elements!(rhs_el, V, beta, thetabar, wall, Fv, Gv, Hv,
                      conn, dψ, ω, Je, dζdx, dζdy, dζdz,
                      nelem, ngl, nimp, slot, g)

The element loop of the vertical acoustic operator, behind a typed function
barrier. Every array arrives as a positional argument so this specialises on
its concrete type -- see the comment at the call site for why that matters
enough to be worth a separate function.
"""
function _hevi_A_elements!(rhs_el, V, beta, thetabar, gammarho, wall, Fv, Gv, Hv,
                           conn, dψ, ω, Je, dζdx, dζdy, dζdz,
                           nelem::Int, ngl::Int, nimp::Int,
                           slot::NTuple{7,Int}, g::Float64, gq = Float64[], qtbar = Float64[],
                           gp = Float64[], qpbar = Float64[])

    sρ, sρu, sρv, sρw, sρθ, sρq, sρp = slot
    have_h = sρu != 0

    @inbounds for iel = 1:nelem, j = 1:ngl, i = 1:ngl

        # --- linearised fluxes along this ζ line -----------------------------
        for m = 1:ngl
            ip  = conn[iel, i, j, m]
            β   = beta[ip]
            θb  = thetabar[ip]
            dρθ = V[ip, sρθ]
            dρw = V[ip, sρw]
            # pressure perturbation: beta*δΘ for θ, beta*δE + gammarho*δρ for energy
            dp  = β * dρθ + gammarho[ip] * V[ip, sρ]
            sρq > 0 && (dp += gq[ip] * V[ip, sρq])
            sρp > 0 && (dp += gp[ip] * V[ip, sρp])
            noflux = wall[ip]

            for q = 1:nimp
                Fv[m, q] = 0.0; Gv[m, q] = 0.0; Hv[m, q] = 0.0
            end
            # vertical: mass flux, pressure gradient, potential-temperature flux
            Hv[m, sρ]  = noflux ? 0.0 : dρw
            Hv[m, sρw] = dp
            Hv[m, sρθ] = noflux ? 0.0 : θb * dρw
            sρq > 0 && (Hv[m, sρq] = noflux ? 0.0 : qtbar[ip] * dρw)
            sρp > 0 && (Hv[m, sρp] = noflux ? 0.0 : qpbar[ip] * dρw)
            if have_h
                dρu = V[ip, sρu]; dρv = V[ip, sρv]
                Fv[m, sρ]  = dρu;  Fv[m, sρu] = dp;  Fv[m, sρθ] = θb * dρu
                Gv[m, sρ]  = dρv;  Gv[m, sρv] = dp;  Gv[m, sρθ] = θb * dρv
                if sρq > 0
                    Fv[m, sρq] = qtbar[ip] * dρu; Gv[m, sρq] = qtbar[ip] * dρv
                end
                if sρp > 0
                    Fv[m, sρp] = qpbar[ip] * dρu; Gv[m, sρp] = qpbar[ip] * dρv
                end
            end
        end

        # --- ζ derivative and the buoyancy source ----------------------------
        for k = 1:ngl
            ip   = conn[iel, i, j, k]
            ωJac = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k]
            dzx  = have_h ? dζdx[iel, i, j, k] : 0.0
            dzy  = have_h ? dζdy[iel, i, j, k] : 0.0
            dzz  = dζdz[iel, i, j, k]

            for q = 1:nimp
                dF = 0.0; dG = 0.0; dH = 0.0
                for m = 1:ngl
                    d   = dψ[m, k]
                    dF += d * Fv[m, q]
                    dG += d * Gv[m, q]
                    dH += d * Hv[m, q]
                end
                div = dF * dzx + dG * dzy + dH * dzz
                S   = (q == sρw) ? -g * V[ip, sρ] : 0.0
                rhs_el[iel, i, j, k, q] -= ωJac * (div - S)
            end
        end
    end
    return nothing
end

"""
    _hevi_A_elements_full!(rhs_el, V, beta, thetabar, wall, wallx, wally, F, G, H,
                           conn, dψ, ω, Je,
                           dξdx, dξdy, dξdz, dηdx, dηdy, dηdz, dζdx, dζdy, dζdz,
                           nelem, ngl, nimp, slot, g)

The element loop of the COMPLETE linear acoustic-gravity operator: the same
linearised fluxes as `_hevi_A_elements!`, but contracted with all three
derivative sweeps instead of ζ alone.

It is the term-for-term linearisation of `_expansion_inviscid!` (NSD_3D,
ContGal) restricted to the acoustic subsystem, which is what it has to be --
a fast operator that is not the exact acoustic part of the explicit
discretisation leaves a residual fast mode in the slow part, and the outer
step stays pinned by sound with nothing in the output to say why.

THE LATERAL WALLS ARE PART OF THE OPERATOR, NOT A DETAIL
--------------------------------------------------------
At a free-slip boundary the normal mass flux vanishes, so the normal
component of the linearised momentum must not enter the continuity or the
potential-temperature flux -- exactly the condition the vertical kernel
already imposes at the floor and the lid through `wall`. The pressure term in
the *momentum* flux stays: `p` at a wall is not zero, it is what pushes back.

The vertical kernel never needed the horizontal version because it carries no
horizontal flux. This one does, and leaving it out is not a small error on a
walled domain: the implicit half would let sound run out through the side
walls, the difference would land in `f_exp = rhs! - f_imp` as a stiff
residual at exactly the nodes where `rhs!` projects the normal momentum out,
and the horizontal acoustic step-size limit this whole scheme exists to
remove would come back along the boundary with nothing in the output to say
so.

Behind the same typed function barrier as the vertical kernel, and for the
same reason (see the comment in `hevi_apply_A!`).
"""
function _hevi_A_elements_full!(rhs_el, V, beta, thetabar, gammarho, wall, wallx, wally, F, G, H,
                                conn, dψ, ω, Je,
                                dξdx, dξdy, dξdz,
                                dηdx, dηdy, dηdz,
                                dζdx, dζdy, dζdz,
                                nelem::Int, ngl::Int, nimp::Int,
                                slot::NTuple{7,Int}, g::Float64,
                                theta_adv::Bool, dtbdx, dtbdy, dtbdz,
                                lvadv::Bool = false, wb = Float64[], ub = Float64[], vb = Float64[], hb = Float64[],
                                gq = Float64[], qtbar = Float64[],
                                dqbdx = Float64[], dqbdy = Float64[], dqbdz = Float64[],
                                gp = Float64[], qpbar = Float64[],
                                dpbdx = Float64[], dpbdy = Float64[], dpbdz = Float64[])

    sρ, sρu, sρv, sρw, sρθ, sρq, sρp = slot
    qadv = theta_adv && sρq > 0 && length(dqbdx) > 0
    padv = theta_adv && sρp > 0 && length(dpbdx) > 0

    @inbounds for iel = 1:nelem

        # --- linearised acoustic fluxes over the whole element ---------------
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip  = conn[iel, i, j, k]
            β   = beta[ip]
            θb  = thetabar[ip]
            dρθ = V[ip, sρθ]
            dρu = V[ip, sρu]
            dρv = V[ip, sρv]
            dρw = V[ip, sρw]
            dp  = β * dρθ + gammarho[ip] * V[ip, sρ]
            sρq > 0 && (dp += gq[ip] * V[ip, sρq])
            sρp > 0 && (dp += gp[ip] * V[ip, sρp])
            # Free-slip: the normal MASS flux vanishes, the pressure term in
            # the normal MOMENTUM flux does not.
            mx = wallx[ip] ? 0.0 : dρu
            my = wally[ip] ? 0.0 : dρv
            mz = wall[ip]  ? 0.0 : dρw

            for q = 1:nimp
                F[i, j, k, q] = 0.0; G[i, j, k, q] = 0.0; H[i, j, k, q] = 0.0
            end
            # x flux
            F[i, j, k, sρ]  = mx
            F[i, j, k, sρu] = dp
            F[i, j, k, sρθ] = θb * mx
            # y flux
            G[i, j, k, sρ]  = my
            G[i, j, k, sρv] = dp
            G[i, j, k, sρθ] = θb * my
            # z flux -- the vertical mass and heat fluxes vanish at floor/lid
            H[i, j, k, sρ]  = mz
            H[i, j, k, sρw] = dp
            H[i, j, k, sρθ] = θb * mz
            if sρq > 0
                qb = qtbar[ip]
                F[i, j, k, sρq] = qb * mx; G[i, j, k, sρq] = qb * my; H[i, j, k, sρq] = qb * mz
            end
            if sρp > 0
                pb = qpbar[ip]
                F[i, j, k, sρp] = pb * mx; G[i, j, k, sρp] = pb * my; H[i, j, k, sρp] = pb * mz
            end
            if lvadv
                # Jacobian of the vertical flux Q w at ubar (dw = (d(rho w) - wbar drho)/rhobar),
                # minus the part the acoustic rows above already carry (theta_b * d(rho w))
                w̄ = wb[ip]; dρ = V[ip, sρ]
                dwm = mz - w̄ * dρ                                   # rhobar * dw
                H[i, j, k, sρu] += w̄ * dρu + ub[ip] * dwm
                H[i, j, k, sρv] += w̄ * dρv + vb[ip] * dwm
                H[i, j, k, sρw] += 2.0 * w̄ * mz - w̄ * w̄ * dρ
                H[i, j, k, sρθ] += w̄ * (dρθ - hb[ip] * dρ) + (hb[ip] - θb) * mz
            end
        end

        # --- all three derivative sweeps, plus the buoyancy source -----------
        for q = 1:nimp, k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip   = conn[iel, i, j, k]
            ωJac = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k]

            dFξ = 0.0; dFη = 0.0; dFζ = 0.0
            dGξ = 0.0; dGη = 0.0; dGζ = 0.0
            dHξ = 0.0; dHη = 0.0; dHζ = 0.0
            for m = 1:ngl
                dξm = dψ[m, i]; dηm = dψ[m, j]; dζm = dψ[m, k]
                dFξ += dξm * F[m, j, k, q]
                dFη += dηm * F[i, m, k, q]
                dFζ += dζm * F[i, j, m, q]
                dGξ += dξm * G[m, j, k, q]
                dGη += dηm * G[i, m, k, q]
                dGζ += dζm * G[i, j, m, q]
                dHξ += dξm * H[m, j, k, q]
                dHη += dηm * H[i, m, k, q]
                dHζ += dζm * H[i, j, m, q]
            end

            # NOT WORTH SKIPPING THE ZERO FLUXES. F is zero for rho_v/rho_w, G
            # for rho_u/rho_w, H for rho_u/rho_v -- 18 of these 45 chains per
            # node, 40% of the arithmetic, differentiate identically zero data.
            # Branching them out is bitwise-identical and measured 1.03x on a
            # 4x4x20 p=4 mesh: the loop is bound by the strided F[i,m,k,q] and
            # F[i,j,m,q] reads, not by the multiply-adds, so removing flops
            # buys nothing and the branches cost clarity. Left as it is
            # deliberately; the way to speed this up is less memory traffic
            # (fewer implicit fields), not fewer operations.
            dFdx = dFξ * dξdx[iel,i,j,k] + dFη * dηdx[iel,i,j,k] + dFζ * dζdx[iel,i,j,k]
            dGdy = dGξ * dξdy[iel,i,j,k] + dGη * dηdy[iel,i,j,k] + dGζ * dζdy[iel,i,j,k]
            dHdz = dHξ * dξdz[iel,i,j,k] + dHη * dηdz[iel,i,j,k] + dHζ * dζdz[iel,i,j,k]

            S = (q == sρw) ? -g * V[ip, sρ] : 0.0
            rhs_el[iel, i, j, k, q] -= ωJac * ((dFdx + dGdy + dHdz) - S)
        end

        # --- ADVECTIVE THETA ROW, replacing the flux one --------------------
        #
        #   flux:       A_Theta = -Div[ tb .* W m ]
        #   advective:  A_Theta = -( tb .* Div[W m] + (W m) . grad(tb) )
        #
        # The second sweep is over the MASS fluxes (F[..,srho] = mx etc.), so
        # `divm` here is the same divergence the continuity row takes -- which
        # is the point: it makes the Theta row a POINTWISE multiple of the
        # continuity row plus a pointwise advection, and that is what lets the
        # Schur elimination close on one scalar.
        #
        # tb multiplies BEFORE the DSS and the mass division, which is exact:
        # thetabar is a continuous nodal field, so it takes the same value in
        # every element contribution at a node and commutes with the assembly
        # sum. Same identity that makes the buoyancy source exactly -g*rho
        # (verified to 1.8e-16 in test_schur_blocks.jl).
        if theta_adv
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip   = conn[iel, i, j, k]
            ωJac = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k]
            dFξ = 0.0; dFη = 0.0; dFζ = 0.0
            dGξ = 0.0; dGη = 0.0; dGζ = 0.0
            dHξ = 0.0; dHη = 0.0; dHζ = 0.0
            for m = 1:ngl
                dξm = dψ[m, i]; dηm = dψ[m, j]; dζm = dψ[m, k]
                dFξ += dξm * F[m, j, k, sρ]; dFη += dηm * F[i, m, k, sρ]; dFζ += dζm * F[i, j, m, sρ]
                dGξ += dξm * G[m, j, k, sρ]; dGη += dηm * G[i, m, k, sρ]; dGζ += dζm * G[i, j, m, sρ]
                dHξ += dξm * H[m, j, k, sρ]; dHη += dηm * H[i, m, k, sρ]; dHζ += dζm * H[i, j, m, sρ]
            end
            divm = (dFξ * dξdx[iel,i,j,k] + dFη * dηdx[iel,i,j,k] + dFζ * dζdx[iel,i,j,k]) +
                   (dGξ * dξdy[iel,i,j,k] + dGη * dηdy[iel,i,j,k] + dGζ * dζdy[iel,i,j,k]) +
                   (dHξ * dξdz[iel,i,j,k] + dHη * dηdz[iel,i,j,k] + dHζ * dζdz[iel,i,j,k])
            adv = F[i,j,k,sρ]*dtbdx[ip] + G[i,j,k,sρ]*dtbdy[ip] + H[i,j,k,sρ]*dtbdz[ip]
            # overwrite what the flux sweep just wrote into the Theta row
            rhs_el[iel, i, j, k, sρθ] = -ωJac * (thetabar[ip] * divm + adv)
            if qadv
                advq = F[i,j,k,sρ]*dqbdx[ip] + G[i,j,k,sρ]*dqbdy[ip] + H[i,j,k,sρ]*dqbdz[ip]
                rhs_el[iel, i, j, k, sρq] = -ωJac * (qtbar[ip] * divm + advq)
            end
            if padv
                advp = F[i,j,k,sρ]*dpbdx[ip] + G[i,j,k,sρ]*dpbdy[ip] + H[i,j,k,sρ]*dpbdz[ip]
                rhs_el[iel, i, j, k, sρp] = -ωJac * (qpbar[ip] * divm + advp)
            end
        end
        end
    end
    return nothing
end

"""
    hevi_apply_A!(out, V, params, op)

Apply the linear vertical acoustic operator to the deviation field `V`
(`npoin x nimp`, columns ordered as `op.vars`) and write the result into
`out` (same shape).

The discretisation mirrors `_expansion_inviscid!` term for term -- strong
form, collocation differentiation along ζ, `-ωJ (div - S)` accumulated into
the element RHS, then DSS, the MPI assembly and the inverse mass matrix. It
has to: an implicit operator that is not the exact ζ part of the explicit
discretisation would leave a residual fast mode behind, and the step size
would stay pinned for no visible reason.
"""
function hevi_apply_A!(out::AbstractMatrix, V::AbstractMatrix, params, op::HEVIOperator)

    mesh  = params.mesh
    nelem = Int(mesh.nelem)
    ngl   = Int(mesh.ngl)
    npoin = Int(mesh.npoin)
    nimp  = op.nimp
    met   = params.metrics

    rhs_el = op.rhs_el
    fill!(rhs_el, 0.0)

    # Non-conforming (AMR) mesh: rhs! makes its input conforming with
    # conformity4ncf_q! (mass-weighted: M, gather, DSS, M^-1, scatter) before
    # differentiating, so A must apply the SAME projection. Interpolating only the
    # hanging points is not enough: on a smooth field the two differ by ~4e-3 at the
    # parent face, which a vertical derivative turns into a 1.6% (smooth probe) to
    # 18% (P2 probe) mismatch at level 2, and a preconditioned Krylov vector that was
    # not exactly conforming was amplified instead of solved for. Project a COPY:
    # V is a Krylov vector.
    lnc = get(params.inputs, :ladapt, false) == true && !HEVI_PROBE_NO_NC[]
    if lnc
        W = HEVI_NC_SCRATCH[]
        size(W) == size(V) || (W = HEVI_NC_SCRATCH[] = zeros(Float64, size(V)...))
        copyto!(W, V)
        nq = size(W, 2)
        qel = HEVI_NC_QEL[]
        size(qel) == (nelem, ngl, ngl, ngl, nq) || (qel = HEVI_NC_QEL[] = zeros(Float64, nelem, ngl, ngl, ngl, nq))
        qtmp = HEVI_NC_QTMP[]
        size(qtmp) == size(V) || (qtmp = HEVI_NC_QTMP[] = zeros(Float64, size(V)...))
        conformity4ncf_q!(W, qel, qtmp, op.vaux, op.dss_cache, params.SD, params.QT, mesh.connijk,
                          mesh, params.Minv, met.Je, params.ω, params.AD,
                          params.q_el, params.q_el_pro, params.cache_ghost_p, params.q_ghost_p,
                          params.cache_ghost_c, params.q_ghost_c, params.interp; neqs = nq)
        V = W
    end

    #-------------------------------------------------------------------------
    # TYPED FUNCTION BARRIER -- not optional, and not a micro-optimisation.
    #
    # St_metrics and St_mesh are `Base.@kwdef mutable struct`s whose fields
    # carry NO type annotation, so `metrics.dζdz` and `mesh.connijk` are
    # inferred `::Any`. Reading them inside the element loop makes every single
    # index a boxed dynamic dispatch. Hoisting them into local variables does
    # not help: the local is still `::Any`.
    #
    # Measured on the rtb_hevi case: 0.0929 s per application, 3.3x the cost of
    # a full nonlinear rhs! evaluation, and 60x what the same code costs
    # against concretely-typed structs. It made a HEVI step 3.7x an explicit
    # one and turned a 2.5x win into a 1.5x loss.
    #
    # Passing the arrays positionally lets Julia specialise this callee on
    # their concrete runtime types, and the loop compiles as it should. Same
    # device rhs.jl uses for _inviscid_rhs_el_3d! -- see the comment there.
    #-------------------------------------------------------------------------
    if op.full
        lv = HEVI_VADV_ON[] && length(HEVI_VADV_COEF[][1]) == npoin
        cv = HEVI_VADV_COEF[]
        _hevi_A_elements_full!(rhs_el, V, op.beta, op.thetabar, op.gammarho,
                               op.wall, op.wallx, op.wally,
                               op.F3, op.G3, op.H3,
                               mesh.connijk, params.basis.dψ, params.ω, met.Je,
                               met.dξdx, met.dξdy, met.dξdz,
                               met.dηdx, met.dηdy, met.dηdz,
                               met.dζdx, met.dζdy, met.dζdz,
                               nelem, ngl, nimp, op.slot, PhysicalConst{Float64}().g,
                               op.theta_advective, op.dtbdx, op.dtbdy, op.dtbdz,
                               lv, cv[1], cv[2], cv[3], cv[4], op.gq, op.qtbar,
                               op.dqbdx, op.dqbdy, op.dqbdz,
                               op.gp, op.qpbar, op.dpbdx, op.dpbdy, op.dpbdz)
    else
        _hevi_A_elements!(rhs_el, V, op.beta, op.thetabar, op.gammarho, op.wall,
                          op.Fv, op.Gv, op.Hv,
                          mesh.connijk, params.basis.dψ, params.ω,
                          met.Je, met.dζdx, met.dζdy, met.dζdz,
                          nelem, ngl, nimp, op.slot, PhysicalConst{Float64}().g, op.gq, op.qtbar,
                          op.gp, op.qpbar)
    end

    # Implicit vertical diffusion accumulates into the SAME rhs_el, before the
    # single DSS / mass division below, so that the two halves of the implicit
    # operator go through exactly the tail the explicit code applies to
    # RHS + RHS_visc. Same barrier discipline as the acoustic kernels above.
    if op.vd !== nothing
        vd = op.vd
        _hevi_D_elements!(rhs_el, V, vd.mu, vd.sc,
                          mesh.connijk, params.basis.dψ, params.ω,
                          met.Je, met.dζdz, nelem, ngl, nimp)
    end

    # algebraic precond probe: keep the child elements' own (unassembled) values on
    # every nc facet, which is what DSS_nc_gather_rhs! distributes to the parents
    HEVI_PROBE_NCLOCAL[] !== nothing && _hevi_capture_nc_local!(HEVI_PROBE_NCLOCAL[], rhs_el, mesh, ngl, nimp)

    RHS = op.RHS
    fill!(RHS, 0.0)
    # Non-conforming (AMR) mesh: the same gather before the DSS and scatter after the
    # mass division that rhs! applies, so A stays the linearisation of rhs!.
    if lnc
        DSS_nc_gather_rhs!(RHS, params.SD, params.QT, rhs_el,
                           mesh.non_conforming_facets,
                           mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                           params.q_el, params.q_el_pro, params.q_ghost_p,
                           mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                           mesh.ip2gip, mesh.gip2ip, mesh.pgip_ghost,
                           mesh.pgip_local, ngl-1, nimp, params.interp)
    end
    DSS_rhs!(RHS, rhs_el, mesh.connijk, nelem, ngl, nimp, params.SD, params.AD)
    op.dss_cache !== nothing && !HEVI_LOCAL_ASSEMBLY[] && assemble_mpi!(RHS, op.dss_cache)
    Minv_use = HEVI_LOCAL_ASSEMBLY[] ? HEVI_LOCAL_MINV[] : params.Minv

    for q = 1:nimp
        divide_by_mass_matrix!(@view(RHS[:, q]), op.vaux, Minv_use, nimp, npoin, params.AD)
        if lnc
            DSS_nc_scatter_rhs!(@view(RHS[:, q]), params.SD, params.QT,
                                mesh.non_conforming_facets,
                                mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                params.q_el, params.q_el_pro, params.q_ghost_c,
                                mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                                mesh.gip2ip, mesh.cgip_local, ngl-1, params.interp)
        end
    end
    HEVI_DIRICHLET_WALLS[] && _hevi_zero_wall_rows!(RHS, op)
    out === RHS || copyto!(out, RHS)
    return out
end

# B[f, i, q] = rhs_el of facet f's child element at its i-th face point (the
# order DSS_nc_gather_rhs! reads them in)
function _hevi_capture_nc_local!(B, rhs_el, mesh, ngl, nimp)
    @inbounds for (f, (child, lfid)) in enumerate(HEVI_PROBE_NCFACETS[])
        for (cnt, (i, j, k)) in enumerate(_algvp_face_nodes(lfid, ngl)), q = 1:nimp
            B[f, cnt, q] = rhs_el[child, i, j, k, q]
        end
    end
    return B
end

# Zero the wall-normal momentum rows (flat floor/lid: rho*w; lateral walls:
# rho*u / rho*v). See HEVI_DIRICHLET_WALLS.
function _hevi_zero_wall_rows!(R, op::HEVIOperator)
    su, sv, sw = op.slot[2], op.slot[3], op.slot[4]
    @inbounds for ip in axes(R, 1)
        sw != 0 && op.wall[ip]  && (R[ip, sw] = 0.0)
        su != 0 && op.wallx[ip] && (R[ip, su] = 0.0)
        sv != 0 && op.wally[ip] && (R[ip, sv] = 0.0)
    end
    return R
end

"""
    hevi_implicit_rhs!(du, u, params, hevi)

`f_imp` in the ARK sense: the implicit part evaluated at the current state,
written into the flat `du` layout the rest of the code uses.

`du` is zero in every equation that is not implicit, which is what makes
`f_exp = rhs! - f_imp` leave those equations exactly as the explicit code
computed them.
"""
function hevi_implicit_rhs!(du, u, params, hevi)

    op    = hevi.op
    npoin = Int(params.mesh.npoin)
    neqs  = Int(params.neqs)
    qe    = params.qp.qe

    V = op.V
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            V[ip, q] = u[off + ip] - qe[ip, ieq]
        end
    end

    hevi_apply_A!(op.R, V, params, op)

    fill!(du, 0.0)
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            du[off + ip] = op.R[ip, q]
        end
    end
    return du
end
