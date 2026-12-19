# Every setting is a literal entry of the Dict below. These environment
# variables used to override some of them and are no longer read: a run that
# still sets one stops, instead of silently running the deck's value.
const OT_ENV_REMOVED = ("JEXPRESSO_OT_TEND", "JEXPRESSO_OT_DT", "JEXPRESSO_OT_HOLD",
                        "JEXPRESSO_OT_REL", "JEXPRESSO_OT_NORMS")

# user_inputs() is the paper's run. ot_inputs(true) is the coarse version, which problems/MHDcoarse/orszagTangBormanis2024
# runs: the same deck on a coarser mesh with the matching time step.
user_inputs() = ot_inputs(false)

function ot_inputs(coarse::Bool)
    for v in OT_ENV_REMOVED
        haskey(ENV, v) && error(" problems/MHD/orszagTangBormanis2024: ", v, " is no longer read; set it in user_inputs.jl.")
    end

    # p4est refinements of the 32×32 mesh: 2 = 128×128 elements, Δt = 1e-4 (the paper's Fig. 8); 3 = 256×256, 5e-5
    # (Fig. 9); 4 = 512×512, 2.5e-5 (Fig. 10). Coarse: 0 = 32×32, Δt = 4e-4.
    lvl = coarse ? 0 : 2
    inputs = Dict(
        #---------------------------------------------------------------------------
        # 2D Orszag-Tang vortex, ideal GLM-MHD.
        #
        # A. Bormanis, C. A. Leon, A. Scheinker,
        # "Solving the Orszag-Tang vortex magnetohydrodynamics problem with
        #  physics-constrained convolutional neural networks",
        # Phys. Plasmas 31, 012101 (2024), Sec. I A (Eqs. 6-9) and Sec. III.
        #
        # Run with:
        #   julia --project=. src/Jexpresso.jl MHD orszagTangBormanis2024
        #---------------------------------------------------------------------------
        :ode_solver           => CarpenterKennedy2N54(),
        # Δt = 5e-4 is CFL ≈ 0.24 for this grid: the initial maximum wave
        # speed (= the GLM cleaning speed) is c_h ≈ 2.603 and the smallest
        # LGL spacing at :nop => 4 on a 1/32 element is ≈ 5.4e-3. The margin
        # is deliberate — the vortex steepens into shocks by t ≈ 0.5 and the
        # local wave speeds grow. The reference simulation of the paper used
        # Δt = 8e-4 on its 128² finite-volume grid
        #:Δt                   =>  2.5e-5,  #512 nop4
        #:Δt                   =>  5.0e-5,  #256 nop4
        :Δt                   => 4.0e-4/2^lvl,  # 4e-4 on 32×32, halved with each level
        :tinit                => 0.0,
        :tend                 => 1.0,   # the paper's t ∈ [0, 1] interval
        :diagnostics_at_times => (0.0:0.25:1.0),
        :conservation_every   => 1,        # mass and energy totals every step: conservation.dat
        :conservation_slots   => [1, 4],
        :restart_time         => 0.0,
        :lrestart             => false,
        :lsource              => true,   # GLM ψ-damping source (Dedner mixed cleaning; see user_source.jl)
        :SOL_VARS_TYPE        => TOTAL(),
        :ode_adaptive_solver  => false,
        #---------------------------------------------------------------------------
        # Integration and quadrature properties
        #
        # :nop => 4 on the 32×32 element grid below gives 32*4 = 128 unique
        # points per direction, i.e. exactly the 128 × 128 resolution of the
        # reference data set of the paper.
        #---------------------------------------------------------------------------
        :interpolation_nodes => "lgl",
        :nop                 => 4,
        #---------------------------------------------------------------------------
        # Physical parameters/constants:
        #
        # The paper solves IDEAL MHD (no viscosity, no resistivity) with a
        # finite-volume scheme whose Riemann solver supplies the numerical
        # dissipation. A collocated continuous-Galerkin SEM has none, so the
        # Orszag-Tang shocks must be regularized explicitly.
        #
        # Marras-Nazarov DynSGS: the eddy viscosity is set by the LOCAL
        # RESIDUAL of the governing equations rather than by a tuned
        # constant, so it appears at the shocks and stays near zero in the
        # smooth 90% of the domain. That is exactly the failure mode of the
        # Smagorinsky alternative here: ρ Cs² Δ² |S| cannot tell "resolved"
        # from "unresolved", so it had to be scaled up 8x globally to survive
        # the shocks, which over-damped everything else.
        #
        # STABILIZED FORM: the conserved Laplacian (:dsgs_conserved => true).
        # One kinematic ν per element, from the max of the normalized
        # residuals (Dao & Nazarov 2022, JSC 92:77, eq. 4.8; :dsgs_C1 and
        # :dsgs_Cmax are their C_R and C_max), and the same operator
        # ∇·(ν∇q) on every conserved variable q = (ρ, ρu, ρv, ρE, ρw, Bx,
        # By, Bz, ψ): user_primitives.jl hands the assembly q itself.
        # :μ are per-equation multipliers on ν, all 1, so ρ is diffused too.
        # There is no stress tensor τ, no ∇T conduction, no ρ̄ν scaling, and
        # no τ·u or ηB·∇B work term: E is diffused directly, so the total
        # energy is conserved without them (SGS.jl, lconserved; rhs.jl,
        # _expansion_visc!). The VTK output carries a single field, mu_dsgs.
        #
        # This is the "monolithic parabolic regularization": εΔ applied to
        # every conserved variable with one coefficient. Each slot on its own
        # is a heat operator and obeys a maximum principle. Coupled to the
        # MHD fluxes there is no maximum principle on q, but at the PDE level
        # (constant ε > 0) the regularized system keeps ρ > 0, satisfies the
        # minimum entropy principle, and therefore keeps the internal energy
        # positive. Guermond & Popov (SIAM J. Appl. Math. 74(2):284-305,
        # 2014, Prop. 5.1) show this for Euler; Dao & Nazarov (CMAME 2022,
        # 115269) for ideal MHD with ∇·B = 0. Pasquetti, Guermond & Popov
        # (ICOSAHOM 2014, LNCSE 106:397-404, 2015) use the same choice in a
        # spectral-element entropy-viscosity method for Saint-Venant,
        # diffusing h and hu rather than u. These are continuous-level results.
        # With a per-element ν and high-order SEM they are not guaranteed
        # discretely.
        #
        # Until Dec 2026 this deck ran the physical form (:dsgs_conserved =>
        # false): the dynamic ρ̄ν in the momentum stress τ, κ∇T with T = p/ρ,
        # and the τ·u and ηB·∇B work terms. It now matches the rotor, blast,
        # shock-cloud and jet decks.
        #---------------------------------------------------------------------------
        :lvisc            => true,
        :μ                => [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        # DynSGS sensor "residual": each element's own strong residual,
        # BDF2(qⁿ, qⁿ⁻¹, qⁿ⁻²) − RHS_e/M_e, with the coefficient computed once
        # per step at tⁿ (:dsgs_freeze_stage, on by default with this sensor).
        # Until Nov 2026 this deck ran "legacy" (the assembled RHS against a
        # BDF2 of the stage state, in effect a |∂ₜq| sensor).
        :visc_model       => DSGS_MHD(),
        :dsgs_sensor      => "residual",
        # :dsgs_rel — how far below its own physical scale a variable's spread
        # may fall before that scale normalizes its residual. 1 is the current
        # rule; 1e-3 (before September 2026) amplified the continuity residual
        # here by up to 1000 (ρ is uniform at t = 0, so the floor WAS its scale).
        :dsgs_rel         => 1.0,
        # Steps the coefficient is held at zero at the start (:dsgs_hold_steps): what a longer hold costs on a case whose shocks
        # form OUT of smooth data, as opposed to Brio-Wu's discontinuous start.
        :dsgs_hold_steps  => 2,
        # NORMALIZATION SCOPE: each element Ωe. The residual of an element is
        # divided by the spread of the variable over that element, floored at
        # the element's own scales (:dsgs_local_rel, default 1). Until Dec 2026
        # this deck normalized over the whole domain Ω ("domain"). Both are
        # independent of the partition; "rank" is not: it normalizes each rank
        # by ITS OWN subdomain's spread, which on this case at 120² elements
        # over 128 ranks drew the partition into the coefficient as vertical
        # banding.
        :dsgs_norms       => "element",
        :dsgs_C1          => 1.0,
        :dsgs_Cmax        => 0.5,
        :dsgs_gamma       => 5.0/3.0,
        :dsgs_Prt         => 1.0,
        :dsgs_conserved   => true,       # ∇·(μ∇q) on every conserved variable (user_primitives.jl)
        :dsgs_nazarov_energy => false,
        :lrichardson      => false,      # no gravity/stratification in this problem
        # Slot 4 carries the TOTAL ENERGY ρE. With :dsgs_conserved the kernel
        # adds no τ·u work term: E itself is diffused.
        :energy_equation  => "energy",
        #---------------------------------------------------------------------------
        # No entropy-stable / kinetic-energy-preserving machinery:
        #---------------------------------------------------------------------------
        :lkep              => false,
        :entropy_variables => false,
        #---------------------------------------------------------------------------
        # Mesh parameters and files:
        #
        # Doubly periodic UNIT SQUARE [0,1]², 32×32 quads. The mesh ships with
        # the case so that it runs out of the box; regenerate (or relocate it
        # to the JexpressoMeshes tree) with
        #
        #   gmsh -2 problems/MHD/orszagTangBormanis2024/OT_32x32_periodic.geo \
        #        -o meshes/gmsh_grids/OT_32x32_periodic.msh
        #---------------------------------------------------------------------------
        :lread_gmsh          => true,
        :gmsh_filename       => "./problems/MHD/orszagTangBormanis2024/OT_32x32_periodic.msh",
        #:gmsh_filename       => "./problems/MHD/orszagTangBormanis2024/OT_56x56_periodic.msh",
        #---------------------------------------------------------------------------
        # Filter parameters.
        #
        # OFF on purpose. The Boyd-Vandeven "erf" filter is Jexpresso's other
        # stabilization mechanism, but it filters the CONSERVATIVE variables
        # independently, and filtering ρ, ρu and ρE separately can drive
        # ρE - ½ρ|v|² - ½|B|² negative even where the unfiltered state was
        # fine. Measured here: :mu_x = :mu_y = 0.1 (with :μ = 1) does reach
        # t = 1, but only just — min p = 5.1e-4, a 0.4% margin — and turning
        # it UP to 0.2 aborts at t ≈ 0.55 with sqrt(negative). Scaling the
        # Smagorinsky coefficient above is both safer and better targeted:
        # it adds dissipation in proportion to the local strain rate, i.e.
        # at the shocks and nowhere else.
        #---------------------------------------------------------------------------
        :lfilter             => false,
        #---------------------------------------------------------------------------
        # Plotting parameters
        #---------------------------------------------------------------------------
        :outformat           => "vtk",   # ParaView: the output variables plus the DynSGS coefficient fields
        :loverwrite_output   => false,
        :lwrite_initial      => true,
        :output_dir          => "./output/",
        :loutput_pert        => false,
        #---------------------------------------------------------------------------
        # AMR (off)
        #---------------------------------------------------------------------------
        :linitial_refine     => lvl>0,
        :init_refine_lvl     => lvl,
        :ladapt              => false,
        #---------------------------------------------------------------------------
    ) #Dict

    return inputs
end
