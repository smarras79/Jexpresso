#---------------------------------------------------------------------------------
# CompEuler/shock_circle_ibm — Mach-3 flow past a cylinder with an IMMERSED
# BOUNDARY on a Cartesian grid.
#
# The same problem as CompEuler/shock_circle (tunnel [0,3] x [-1,1], cylinder
# of radius 0.2 at (1, 0), DynSGS shock capturing), but the cylinder is not in
# the mesh: the grid is the uniform Cartesian cartesian_tunnel.msh and the
# body is the signed distance given by :ibm_geometry. See
# src/kernel/boundaryconditions/immersed_boundary.jl for the method.
#
# The mesh file is generated from the .geo next to this deck:
#
#   gmsh -2 problems/CompEuler/shock_circle_ibm/cartesian_tunnel.geo \
#        -o problems/CompEuler/shock_circle_ibm/cartesian_tunnel.msh
#
# FREE-STREAM CHECK: with :libm => false this deck is a uniform Mach-3 stream
# in an empty tunnel, and the solution must stay the free stream to round-off.
#---------------------------------------------------------------------------------
function user_inputs()

    inputs = Dict(
        :ode_solver           => CarpenterKennedy2N54(),
        :tinit                => 0.0,
        :tend                 => 2.0e-2,
        :lrestart             => false,
        :restart_time         => 0.0,
        # Effective grid: h = 0.025 m at :nop => 4, tightest LGL gap 4.3e-3 m.
        # CompEuler/ffs_step runs the same DynSGS settings at Δt = 1e-7 on a
        # grid twice as fine, so this is on the safe side; it has not been
        # tuned for this case yet.
        :Δt                   => 1.0e-7,
        :diagnostics_at_times => (0:5.0e-5:2.0e-2),
        :lsource              => false,
        :SOL_VARS_TYPE        => TOTAL(),
        #---------------------------------------------------------------------------
        # Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes  => "lgl",
        :nop                  => 4,               # polynomial order
        #---------------------------------------------------------------------------
        # Physical parameters / constants: as CompEuler/shock_circle
        #---------------------------------------------------------------------------
        :energy_equation      => "energy",        # slot 4 is ρE
        :lvisc                => true,
        :visc_model           => DSGS(),          # residual-based shock capturing
        :dsgs_sensor          => "legacy",
        :μ                    => [1.0, 4.0, 4.0, 4.0],
        :Pr                   => 0.1,
        #---------------------------------------------------------------------------
        # Immersed boundary: the cylinder of shock_circle
        #---------------------------------------------------------------------------
        :libm                 => true,
        :ibm_method           => "penalization",
        :ibm_geometry         => (:circle, 1.0, 0.0, 0.2),   # (xc, yc, R)
        :ibm_eta              => 0.0,             # penalization time [s]; 0 = projection
        :ibm_eps              => 0.0,             # mask smoothing width [m]; 0 = sharp
        :ibm_solid_depth      => -1.0,            # < 0: two node spacings
        #---------------------------------------------------------------------------
        # Mesh: Cartesian, 60 x 40 elements, refined once at start-up
        #---------------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/CompEuler/shock_circle_ibm/cartesian_tunnel.msh",
        :linitial_refine      => true,
        :init_refine_lvl      => 1,
        :ladapt               => false,
        #---------------------------------------------------------------------------
        # Plotting
        #---------------------------------------------------------------------------
        :outformat            => "vtk",
        :loverwrite_output    => true,
        :lwrite_initial       => true,
        :output_dir           => "./output",
        :loutput_pert         => false,
        :lschlieren           => true,
        :schlieren_k          => 20.0,
    ) #Dict

    return inputs

end
