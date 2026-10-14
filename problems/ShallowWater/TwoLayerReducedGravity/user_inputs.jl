function user_inputs()
    day = 86400.0
    year = 360day
    quick = get(ENV, "JEXPRESSO_MULTILAYER_QUICK", "0") == "1"
    quick_dt = parse(Float64, get(ENV, "JEXPRESSO_MULTILAYER_QUICK_DT", "20.0"))
    quick_outformat = get(ENV, "JEXPRESSO_MULTILAYER_QUICK_OUTFORMAT", "hdf5")

    inputs = Dict(
        #---------------------------------------------------------------------------
        # Two-layer double gyre from Section 5.3 of Gahounzo et al. (2026),
        # J. Comput. Phys. 545, 114496. This is the 20 km, free-slip,
        # AH=500 m2/s configuration, advanced here with the unsplit equations.
        #
        # Conservative variables:
        #   q = [h1, h1u1, h1v1, h2, h2u2, h2v2]
        #---------------------------------------------------------------------------
        :ode_solver           => SSPRK54(),
        # The unsplit system resolves the fast external gravity wave.  This is
        # intentionally smaller than the paper's split 600/30 s timesteps.
        :Δt                   => quick ? quick_dt : 20.0,
        :tinit                => 0.0,
        :tend                 => quick ? 200.0 : 20year,
        :diagnostics_at_times => quick ? (0.0, 200.0) : (0:30day:20year),
        :case                 => "two_layer_double_gyre_jcp_5_3",
        :lsource              => true,
        :lgradient_source     => true,
        # Identifies the field layout to generic CFL diagnostics. Without
        # this, a six-field 2-D state is mistaken for compressible Euler and
        # h2 is interpreted as total energy.
        :multilayer_swe_nlayers => 2,
        :multilayer_swe_g     => _ML_G,
        :SOL_VARS_TYPE        => TOTAL(),
        #---------------------------------------------------------------------------
        # Integration and quadrature: nop=4 on the 80 km element mesh gives
        # the paper's nominal 20 km average nodal resolution.
        #---------------------------------------------------------------------------
        :interpolation_nodes => "lgl",
        :nop                 => 4,
        #---------------------------------------------------------------------------
        # Constant horizontal viscosity AH=500 m2/s. Continuity is not
        # diffused; both momentum components in both layers are.
        #---------------------------------------------------------------------------
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 500.0, 500.0, 0.0, 500.0, 500.0],
        :lfilter              => false,
        :swe_layer_depth_indices => (1, 4),
        # Both layers start far from dry, so clipping is deliberately disabled
        # for this smooth validation. The limiter now understands both blocks
        # and can be enabled for later outcropping experiments.
        :swe_limiter          => "none",
        :swe_limiter_schedule => "none",
        :lmin_h_diagnostic    => false,
        #---------------------------------------------------------------------------
        # 2000 km square basin. user_bc.jl imposes free-slip walls by removing
        # normal momentum and retaining tangential momentum.
        #---------------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/ShallowWater/ReducedGravity/DoubleGyre.msh",
        # Quick mode writes initial/final HDF5 states so the smoke run can be
        # checked quantitatively rather than merely observed to exit cleanly.
        :outformat            => quick ? quick_outformat : "vtk",
        :loverwrite_output    => quick,
        :lwrite_initial       => true,
        :output_dir           => "./output",
        :loutput_pert         => true,
        #---------------------------------------------------------------------------
    ) # Dict

    return inputs
end
