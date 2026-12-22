#
# 3D Poisson problem of docs/ElementLearning/systematic_condensation_report.pdf:
#
#   -∇²u = 3π² sin(πx) sin(πy) sin(πz)  on (0,1)³,   u = 0 on the boundary,
#
# 4 x 4 x 4 hexahedra, nodal LGL basis of order p = 4, 6, 8 (default 4).
# The Full and the statically Condensed solves are timed side by side
# (see src/kernel/solvers/static_condensation.jl).
#
# The order, the solver and the number of timed repetitions can be changed
# without editing this file (used by tools/static_condensation_sweep.jl):
#   SC_NOP=8 SC_SOLVER=cholesky|jacobi|amg SC_NREPS=3
#
function user_inputs()
    inputs = Dict(
        #---------------------------------------------------------------------------
        # User define your inputs below: the order doesn't matter
        #---------------------------------------------------------------------------
        :tend                 => 1.0,
        :ode_solver           => "BICGSTABLE",
        :ndiagnostics_outputs => 1,
        :lsource              => true,
        :llinsolve            => true,
        :ldss_laplace         => false,  # 3D: the benchmark assembles the Laplace matrix itself
        :lsparse              => true,
        :rconst               => [0.0],
        #---------------------------------------------------------------------------
        # Static condensation benchmark
        #---------------------------------------------------------------------------
        :lstatic_condensation => true,
        :sc_solver            => get(ENV, "SC_SOLVER", "cholesky"),
        :sc_nreps             => parse(Int, get(ENV, "SC_NREPS", "3")),
        :sc_spectral          => true,   # also solve with the FFT and the fast Chebyshev transform
        #---------------------------------------------------------------------------
        # Mesh paramters and files:
        #---------------------------------------------------------------------------
        :lread_gmsh          => true,
        :gmsh_filename       => "./problems/Elliptic/staticCondensation3d/unit_cube_4x4x4.msh",
        #---------------------------------------------------------------------------
        # Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes => "lgl",
        :nop                 => parse(Int, get(ENV, "SC_NOP", "4")),  # Polynomial order
        #---------------------------------------------------------------------------
        # Plotting parameters
        #---------------------------------------------------------------------------
        :outformat           => "vtk",
        :output_dir          => "./output/",
        :loverwrite_output   => true,
        #---------------------------------------------------------------------------
    ) #Dict
    #---------------------------------------------------------------------------
    # END User define your inputs below: the order doesn't matter
    #---------------------------------------------------------------------------

    return inputs

end
