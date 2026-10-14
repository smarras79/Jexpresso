function user_inputs()
    dt = parse(Float64, get(ENV, "JEXPRESSO_BCW_DT", "1.0"))
    tend = parse(Float64, get(ENV, "JEXPRESSO_BCW_TEND", "4200.0"))
    output_dt = parse(Float64, get(ENV, "JEXPRESSO_BCW_OUTPUT_DT", "300.0"))

    return Dict(
        :ode_solver => SSPRK54(),
        :Δt => dt,
        :tinit => 0.0,
        :tend => tend,
        :diagnostics_at_times => 0.0:output_dt:tend,
        :case => "two_layer_baroclinic_wave_jcp_5_2",
        :lsource => true,
        :lgradient_source => true,
        :multilayer_swe_nlayers => 2,
        :multilayer_swe_g => _BCW_G,
        :SOL_VARS_TYPE => TOTAL(),
        :interpolation_nodes => "lgl",
        :nop => 4,
        :lvisc => false,
        :lfilter => false,
        :swe_layer_depth_indices => (1, 4),
        :swe_limiter => "none",
        :swe_limiter_schedule => "none",
        :lmin_h_diagnostic => false,
        :lread_gmsh => true,
        :gmsh_filename => "./problems/ShallowWater/TwoLayerBaroclinicWave/BaroclinicWave.msh",
        :outformat => "vtk",
        :loverwrite_output => true,
        :lwrite_initial => true,
        :output_dir => "./output",
        :loutput_pert => false,
    )
end
