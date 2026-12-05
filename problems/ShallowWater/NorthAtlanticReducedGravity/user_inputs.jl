function user_inputs()

    day = 86400.0 # seconds in a day
    year = 360.0 * day # seconds in a 360-day model year

    inputs = Dict(
        #-----------------------------------------------------------------------
        # NorthAtlanticReducedGravity: one-active-layer, nonlinear shallow-water
        # equations on a spherical North Atlantic basin.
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
        :ode_solver           => SSPRK33(),
        :lcfl_dt              => false,
        :cfl                  => 0.5,
        :Δt                   => 300.0,
        :tinit                => 0.0,
        :tend                 => 40.0 * year,
        :max_steps            => 2_073_600,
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
        # No velocity cap (:swe_umax unset, i.e. off): the dissipation where
        # the flow is under-resolved, thin layers included, is the DynSGS below.
        #-----------------------------------------------------------------------
        :swe_limiter          => "conservative",  # element limiter; the clip floor is its fallback
        :swe_hmin             => 1.0e-3,
        :swe_conserve_volume  => true,
        # Below 0.1 m the flux advects with the desingularized velocity
        # (user_flux.jl, ATLANTIC_HWET): the diagnostics report that one.
        :swe_velocity_wet_depth => 0.1,
        :sphere_gravity       => 0.015,

        #-----------------------------------------------------------------------
        # Spherical-shell geometry and solid basin walls.
        #-----------------------------------------------------------------------
        :lspherical_shell      => true,
        :sphere_radius         => 6.37122e6,
        :lproject_to_sphere    => true,
        :cubed_sphere_map      => :none,
        :sphere_metrics        => :curl_invariant,
        :llagrange_projection  => true,
        :lcheck_grid           => true,
        :lstop_on_bad_grid     => false, # M4 assumes a full sphere, not this basin
        :lsphere_walls         => true,
        :sphere_wall_normals   => :consistent,
        # The 65N wall is a parallel, a small circle: projected radially, its
        # high-order nodes sit on great-circle arcs that bow up to 454 m
        # poleward of it. Snap them onto the parallel. The equator ("south") is
        # a great circle and the coast a data polyline: neither needs an entry.
        :exact_geometry        => Dict("north" => (:latitude, 65.0)),
        # false: p4est partition (Morton curve, equal blocks): balanced on this
        # basin. true: x-y columns, 2x the ideal load on one rank at 8 ranks.
        :lxy_partition         => false,

        #-----------------------------------------------------------------------
        # Integration and quadrature properties.
        #-----------------------------------------------------------------------
        :interpolation_nodes  => "lgl",
        :nop                  => 4,

        #-----------------------------------------------------------------------
        # North Atlantic 100 km mesh.
        #-----------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => joinpath(@__DIR__, "..", "NorthAtlanticTsunami",
                                          "north_atlantic_100km.msh"),

        #-----------------------------------------------------------------------
        # Shell DynSGS (src/kernel/operators/sphere_dsgs.jl): a residual-based
        # viscosity ν_e per element, set once per step, on the continuity and
        # the momentum equations (:μ are multipliers of ν_e). No modal filter.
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

        #-----------------------------------------------------------------------
        # Fresh start. Set lrestart_sphere_vtk to true and supply the three
        # restart_sphere_* values below only when intentionally restarting.
        #-----------------------------------------------------------------------
        :lrestart_sphere_vtk      => false,
        :restart_sphere_input_dir => "",
        :restart_sphere_iout      => 0,
        :restart_sphere_time      => 0.0,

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
