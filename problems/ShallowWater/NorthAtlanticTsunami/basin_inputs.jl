function north_atlantic_inputs()
    return Dict{Symbol,Any}(
        :lspherical_shell => true, :sphere_radius => 6.37122e6,
        :lproject_to_sphere => true, :cubed_sphere_map => :none,
        :sphere_metrics => :curl_invariant, :llagrange_projection => true,
        :lcheck_grid => true, :lstop_on_bad_grid => false, # M4 compares against a full sphere
        :lsphere_walls => true, :sphere_wall_normals => :consistent,
        :lread_gmsh => true,
        :gmsh_filename => joinpath(@__DIR__, "north_atlantic_100km.msh"),
        :nop => 5, :interpolation_nodes => "lgl",
        :ode_solver => SSPRK33(), :lcfl_dt => true, :cfl => 0.5,
        :SOL_VARS_TYPE => TOTAL(), :lsource => true,
        :lvisc => true, :μ => 1.5e5, :ivisc_equations => [2,3,4],
        :lfilter => true, :filter_alpha => 0.05, :filter_order => 8, :filter_kcut => 2/3,
        :case => "north_atlantic_tsunami", :tinit => 0.0, :tend => 12*3600.0,
        :ndiagnostics_outputs => 24, :ndiagnostics_prints => 200,
        :lpod => false, :outformat => "vtk", :lwrite_initial => true,
        :lgrid_only => false, :linit_only => false,
        :loverwrite_output => false, :output_dir => "./output", :loutput_pert => false,
    )
end
