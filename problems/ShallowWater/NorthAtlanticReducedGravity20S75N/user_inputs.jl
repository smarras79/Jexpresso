function user_inputs()

    day = 86400.0 # seconds in a day
    year = 360.0 * day # seconds in a 360-day model year
    lvl = 0 #initial mesh refinement. lvl=1 means it will be split once. etc.
    
    adaptive = false
    max_level = lvl + 1
    dt = 500.0 / 2^(adaptive ? max_level : lvl)

    inputs = Dict(
        #-----------------------------------------------------------------------
        # NorthAtlanticReducedGravity20S75N: one-active-layer, nonlinear
        # shallow-water equations on a spherical North Atlantic basin.
        #
        # The active layer has an initially uniform thickness of 400 m and rests
        # above a deep, motionless layer. It is forced by the monthly
        # Hellerman--Rosenstein wind-stress climatology.
        #
        # Conservative variables:
        #   q = [phi, phi*u_x, phi*u_y, phi*u_z],  phi = g' * H
        #-----------------------------------------------------------------------
        :case                 => "north_atlantic_reduced_gravity",
        :SOL_VARS_TYPE        => TOTAL(),
        :lsource              => true,
        :initial_layer_depth  => 400.0,

        #-----------------------------------------------------------------------
        # Time integration: 40-year spin-up with monthly output.
        #-----------------------------------------------------------------------
        :ode_solver           => SSPRK54(),
        :lcfl_dt              => false,
        :cfl                  => 0.5,
        :Δt                   => dt,
        :tinit                => 0.0,
        :tend                 => 40.0 * year,
        :max_steps            => ceil(Int, 40.0 * year / dt),
        :ndiagnostics_outputs => 960,
        :ndiagnostics_prints  => 200,
        :lmin_h_diagnostic    => true,

        #-----------------------------------------------------------------------
        # Monthly wind stress. Monthly means are centred 30 days apart and
        # repeat every 360 days. Stress is interpolated once onto all SEM nodes;
        # the source then interpolates between adjacent months in time.
        #-----------------------------------------------------------------------
        :lseasonal_wind               => true,
        :seasonal_wind_file           => joinpath(@__DIR__, "data", "raw", "m01.12"),
        :seasonal_wind_gprime         => 0.015,
        :seasonal_wind_density        => 1000.0,
        :seasonal_wind_month_days     => 30.0,
        :seasonal_wind_time_origin    => 0.0,
        :seasonal_wind_wet_depth      => 150.0,
        :seasonal_wind_dry_relaxation => 0.25 / 1200.0,

        #-----------------------------------------------------------------------
        # Wet/dry stabilization. The floor is applied after every SSPRK stage;
        # any added volume is removed globally from water above the floor.
        #-----------------------------------------------------------------------
        :swe_limiter          => "conservative",
        :swe_hmin             => 1.0e-3,
        :swe_conserve_volume  => true,
        :sphere_gravity       => 0.015,

        #-----------------------------------------------------------------------
        # Spherical-shell geometry and solid basin walls.
        #-----------------------------------------------------------------------
        :lspherical_shell      => true,
        :ljacc                 => false,  # one GPU per MPI rank on fixed or adaptive meshes
        :sphere_radius         => 6.37122e6,
        :lproject_to_sphere    => true,
        :cubed_sphere_map      => :none,
        :sphere_metrics        => :curl_invariant,
        :llagrange_projection  => true,
        :lcheck_grid           => true,
        :lstop_on_bad_grid     => true,
        :sphere_area           => 5.773921523901833e13, # m², great-circle edges and 75°N arc
        :lsphere_walls         => true,
        :sphere_wall_normals   => :consistent,
        # The northern wall of this mesh is the 75N parallel. Snap its
        # high-order nodes from great-circle edge arcs onto that parallel.
        :exact_geometry        => Dict("north" => (:latitude, 75.0)),
        :lxy_partition         => false,

        #-----------------------------------------------------------------------
        # Integration and quadrature properties.
        #-----------------------------------------------------------------------
        :interpolation_nodes  => "lgl",
        :nop                  => 4,

        #-----------------------------------------------------------------------
        # North Atlantic variable-resolution 20--100 km, 20S--75N mesh.
        #-----------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => joinpath(@__DIR__,
                                          "north_atlantic_20-100km_20S-75N.msh"),

        #-----------------------------------------------------------------------
        # Momentum viscosity and modal filtering.
        #-----------------------------------------------------------------------
        :lvisc                => true,
	:visc_model           => DSGS_SW(),
        :μ                    => [1.0, 1.0, 1.0, 1.0],
        :ivisc_equations      => [1, 2, 3, 4],
        :dsgs_C1              => 1.0,
        :dsgs_Cmax            => 0.5,
        :dsgs_swe_hmin        => 0.1,     # = ATLANTIC_HWET of user_flux.jl
        # ν_e Δt/Δx_e² ≤ 0.15, Δx_e the element's viscous length: the most
        # sheared elements of this mesh have Δx_e 3x below their node spacing
        :dsgs_stab_cap        => 0.15,
        :lfilter              => false,

        #:μ                    => 300.0,
        #:ivisc_equations      => [2, 3, 4],
        #:lfilter              => true,
        #:filter_alpha         => 0.05,
        #:filter_order         => 8,
        #:filter_kcut          => 2 / 3,

        #-----------------------------------------------------------------------
        # Fresh start. Set lrestart_sphere_vtk to true and supply the three
        # restart_sphere_* values below only when intentionally restarting.
        #-----------------------------------------------------------------------
        :lrestart_sphere_vtk      => false,
        :restart_sphere_input_dir => "",
        :restart_sphere_iout      => 0,
        :restart_sphere_time      => 0.0,
        #---------------------------------------------------------------------------
        # init_refinement
        #---------------------------------------------------------------------------
        :linitial_refine     => lvl>0,
        :init_refine_lvl     => lvl,
        :lamr                => adaptive,
        :amr_max_level       => max_level,
        :amr_freq            => 100,
        :amr_depth_range     => 1.0,  # refine at this depth range (m)
        #-----------------------------------------------------------------------
        # Output.
        #-----------------------------------------------------------------------
        :lpod                 => false,
        :outformat            => "vtk",
        :lwrite_initial       => true,
        :lgrid_only           => false,
        :linit_only           => false,
        :loverwrite_output    => false,
        :output_dir           => "./output",
        :loutput_pert         => false,
        #-----------------------------------------------------------------------
    ) # Dict

    return inputs

end
