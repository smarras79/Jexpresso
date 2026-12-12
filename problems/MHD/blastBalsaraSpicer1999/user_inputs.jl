#---------------------------------------------------------------------------------
# MHD blast wave (Balsara & Spicer 1999b; Balsara 2004 §7.3): (0, 1)², periodic, t = 0.01, γ = 1.4.
# The paper's run: 256×256 elements of degree 4 (Fig. 16), Δt = 2e-6; 128×128 (Fig. 15) is :init_refine_lvl => 2 with
# Δt = 4e-6. Coarse (problems/MHDcoarse): 64×64 elements, Δt = 8e-6.
# Positivity as in rotorDaoNazarov2022.
#   julia --project=. src/Jexpresso.jl MHD blastBalsaraSpicer1999
#---------------------------------------------------------------------------------
# user_inputs() is the paper's run. blast_inputs(true) is the coarse version, which problems/MHDcoarse/blastBalsaraSpicer1999
# runs: the same deck on a coarser mesh with the matching time step.
user_inputs() = blast_inputs(false)

function blast_inputs(coarse::Bool)

    inputs = Dict(
        :ode_solver           => CarpenterKennedy2N54(),
        :Δt                   => coarse ? 8.0e-6 : 2.0e-6,   # ∝ the element size
        :tinit                => 0.0,
        :tend                 => 0.01,
        :diagnostics_at_times => (0.0:0.001:0.01),
        :conservation_every   => 1,        # mass and energy totals every step: conservation.dat
        :conservation_slots   => [1, 4],
        :blast_B0             => 100.0/sqrt(4.0*π),   # ambient |B|: β = 0.2/B0² = 2.51e-4 (README: β sweep)
        :restart_time         => 0.0,
        :lrestart             => false,
        :lsource              => true,     # GLM ψ damping (user_source.jl)
        :SOL_VARS_TYPE        => TOTAL(),
        :ode_adaptive_solver  => false,
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        #---------------------------------------------------------------------------
        # DynSGS in its conserved form: one ν per element and ∇·(ν∇q) on every conserved variable, with the
        # residual sensor (each element's own residual, the coefficient computed once per step) normalized
        # per element (Table I of the paper); ρ or p that still undershoot are fixed by the conservative element limiter.
        # As problems/MHD/rotorDaoNazarov2022, plus fast-speed floors, the thermal-energy residual and no
        # startup hold. Until Nov 2026 this deck ran the legacy sensor, with element norms as now (README.md,
        # "Sensor: legacy, not residual", compares the two sensors with element norms).
        #---------------------------------------------------------------------------
        :lvisc                => true,
        :μ                    => [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        :visc_model           => DSGS_MHD(),
        :dsgs_sensor          => "residual",
        :dsgs_rel             => 1.0,
        :dsgs_fast_floors     => true,     # floors on c_f = √((γp + |B|²)/ρ): ambient β = 2.5e-4, c_f/c = 75
        :dsgs_thermal_residual => true,    # R of ρe: catches the B ripple at the fast front that empties p (README)
        :dsgs_hold_steps      => 0,        # ν from the first step: the initial jump is the most violent instant
        :dsgs_norms           => "element",
        :dsgs_C1              => 1.0,
        :dsgs_Cmax            => 0.5,
        :dsgs_gamma           => 1.4,
        :dsgs_Prt             => 1.0,
        :dsgs_conserved       => true,
        :dsgs_nazarov_energy  => false,
        :lpositivity          => true,
        :positivity_method    => "conservative",   # elements scaled toward their mean: ρ, ρv, E conserved
        :positivity_rho_min   => 1.0e-6,           # 1e-6 of the ambient ρ = 1
        :positivity_p_min     => 1.0e-7,           # 1e-6 of the ambient p = 0.1
        :lrichardson          => false,
        :energy_equation      => "energy",
        :lkep                 => false,
        :entropy_variables    => false,
        #---------------------------------------------------------------------------
        # Mesh: the Orszag-Tang 32×32 periodic square refined by p4est: three times, 256×256 (coarse: once, 64×64).
        #---------------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/MHD/orszagTangBormanis2024/OT_32x32_periodic.msh",
        :linitial_refine      => true,
        :init_refine_lvl      => coarse ? 1 : 3,
        :ladapt               => false,
        :lfilter              => false,
        :outformat            => "vtk",
        :loverwrite_output    => false,
        :lwrite_initial       => true,
        :output_dir           => "./output/",
        :loutput_pert         => false,
    ) #Dict

    return inputs
end
