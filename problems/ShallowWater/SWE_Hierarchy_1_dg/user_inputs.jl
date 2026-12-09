# SWE_Hierarchy_1_dg: the flat-bottom Gaussian wave of SWE_Hierarchy_1,
# solved with the discontinuous Galerkin discretization.
#
# Every file of this case is a copy of SWE_Hierarchy_1 except this one,
# which differs in four keys:
#   :AD              DiscGal() in place of ContGal().
#   :numerical_flux  rusanov_flux(), the interface flux. It takes the wave
#                    speed |u.n| + sqrt(g h) from user_max_wave_speed.
#   :lvisc           false. The viscous operator has no DiscGal method, and
#                    mu is zero in SWE_Hierarchy_1 as well.
#   :gmsh_filename   the copy of the mesh kept in this directory.
#
# The free-slip walls of user_bc.jl are imposed weakly under DG: each
# boundary face pairs the interior trace with its mirror state through the
# same numerical flux.
function user_inputs()
    Dict{Symbol,Any}(
        :ode_solver           => SSPRK54(),
        :Δt                   => 0.25,
        :tinit                => 0.0,
        :tend                 => 90.0,
        :diagnostics_at_times => (0.0:1.0:90.0),
        :case                 => "swe_hierarchy_1_gaussian",
        :lsource              => true,
        :SOL_VARS_TYPE        => TOTAL(),
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        :AD                   => DiscGal(),
        :numerical_flux       => rusanov_flux(),
        :lvisc                => false,
        :visc_model           => AV(),
        :swe_velocity_viscosity => true,
        :μ                    => [0.0, 0.0, 0.0],
        :lfilter              => false,
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/ShallowWater/SWE_Hierarchy_1_dg/SWE_Hierarchy_1.msh",
        :outformat            => "vtk",
        :loverwrite_output    => true,
        :lwrite_initial       => true,
        :output_dir           => "./output",
        :loutput_pert         => false,
        :linitial_refine      => false,
        :init_refine_lvl      => 1,
    )
end
