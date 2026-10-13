function user_inputs()
    day = 86400.0
    year = 360day
    quick = get(ENV, "JEXPRESSO_MULTILAYER_QUICK", "0") == "1"
    quick_dt = parse(Float64, get(ENV, "JEXPRESSO_MULTILAYER_QUICK_DT", "20.0"))
    quick_outformat = get(ENV, "JEXPRESSO_MULTILAYER_QUICK_OUTFORMAT", "hdf5")

    return Dict(
        :ode_solver => SSPRK54(),
        # The unsplit system resolves the fast external gravity wave.  This is
        # intentionally much smaller than the 600 s 1.5-layer timestep.
        :Δt => quick ? quick_dt : 20.0,
        :tinit => 0.0,
        :tend => quick ? 200.0 : 6year,
        :diagnostics_at_times => quick ? (0.0, 200.0) : (0:30day:6year),
        :case => "two_layer_reduced_gravity_double_gyre",
        :lsource => true,
        :lgradient_source => true,
        # Identifies the field layout to generic CFL diagnostics. Without
        # this, a six-field 2-D state is mistaken for compressible Euler and
        # h2 is interpreted as total energy.
        :multilayer_swe_nlayers => 2,
        :multilayer_swe_g => 9.81,
        :SOL_VARS_TYPE => TOTAL(),
        :interpolation_nodes => "lgl",
        :nop => 4,
        :lvisc => true,
        :visc_model => AV(),
        :μ => [0.0, 300.0, 300.0, 0.0, 300.0, 300.0],
        :lfilter => false,
        :swe_layer_depth_indices => (1, 4),
        # Both layers start far from dry, so clipping is deliberately disabled
        # for this smooth validation. The limiter now understands both blocks
        # and can be enabled for later outcropping experiments.
        :swe_limiter => "none",
        :swe_limiter_schedule => "none",
        :lmin_h_diagnostic => false,
        :lread_gmsh => true,
        :gmsh_filename => "./problems/ShallowWater/ReducedGravity/DoubleGyre.msh",
        # Quick mode writes initial/final HDF5 states so the smoke run can be
        # checked quantitatively rather than merely observed to exit cleanly.
        :outformat => quick ? quick_outformat : "vtk",
        :loverwrite_output => quick,
        :lwrite_initial => true,
        :output_dir => "./output",
        :loutput_pert => true,
    )
end
