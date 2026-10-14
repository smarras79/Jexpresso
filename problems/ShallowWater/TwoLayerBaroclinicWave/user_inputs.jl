function user_inputs()
    # Optional overrides for timestep-convergence and longer/shorter runs.
    dt        = parse(Float64, get(ENV, "JEXPRESSO_BCW_DT", "1.0"))
    tend      = parse(Float64, get(ENV, "JEXPRESSO_BCW_TEND", "4200.0"))
    output_dt = parse(Float64, get(ENV, "JEXPRESSO_BCW_OUTPUT_DT", "300.0"))

    inputs = Dict(
        #---------------------------------------------------------------------------
        # TwoLayerBaroclinicWave: propagation of a small interface perturbation
        # from Section 5.2 of Gahounzo et al. (2026), J. Comput. Phys. 545,
        # 114496. This case uses the unsplit two-layer shallow-water equations;
        # there is no barotropic/baroclinic time splitting.
        #
        # Conservative variables:
        #   q = [h1, h1u1, h1v1, h2, h2u2, h2v2]
        # where layers 1 and 2 are ordered from top to bottom.
        #---------------------------------------------------------------------------
        :ode_solver           => SSPRK54(),
        :Δt                   => dt,
        :tinit                => 0.0,
        :tend                 => tend,
        :diagnostics_at_times => 0.0:output_dt:tend,
        :case                 => "two_layer_baroclinic_wave_jcp_5_2",
        :lsource              => true,
        # Cross-layer hydrostatic pressure products require element gradients.
        :lgradient_source     => true,
        :multilayer_swe_nlayers => 2,
        :multilayer_swe_g     => _BCW_G,
        :SOL_VARS_TYPE        => TOTAL(),
        #---------------------------------------------------------------------------
        # Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        #---------------------------------------------------------------------------
        # Physical parameters and stabilization.
        # The paper's test neglects viscosity, wind stress, bottom friction,
        # and Coriolis forcing. The smooth perturbation needs no modal filter.
        # Gravity and layer densities are defined in user_flux.jl.
        #---------------------------------------------------------------------------
        :lvisc                => false,
        :lfilter              => false,
        # Both layers remain about 20 m deep, so no wet/dry limiter is needed.
        :swe_layer_depth_indices => (1, 4),
        :swe_limiter             => "none",
        :swe_limiter_schedule    => "none",
        :lmin_h_diagnostic       => false,
        #---------------------------------------------------------------------------
        # Mesh
        # Generate with:
        #   gmsh -2 problems/ShallowWater/TwoLayerBaroclinicWave/BaroclinicWave.geo \
        #        -o problems/ShallowWater/TwoLayerBaroclinicWave/BaroclinicWave.msh
        #---------------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/ShallowWater/TwoLayerBaroclinicWave/BaroclinicWave.msh",
        #---------------------------------------------------------------------------
        # VTK output for wave-speed measurement. The analysis script subtracts
        # the 20 m resting depth before locating the outward h2 crest.
        #---------------------------------------------------------------------------
        :outformat            => "vtk",
        :loverwrite_output    => true,
        :lwrite_initial       => true,
        :output_dir           => "./output",
        :loutput_pert         => false,
        #---------------------------------------------------------------------------
    ) # Dict

    return inputs
end
