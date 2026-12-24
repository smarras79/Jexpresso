#
# Transient heat conduction in a block with uneven conductivity: comparison of the
# full and statically condensed spectral elements, FFT and Chebyshev solvers with
# backward Euler (see src/kernel/solvers/parametric_parabolic.jl).
#
# Run it through tools/parametric_parabolic_sweep.jl, which sets these variables:
#   PP_NOP          polynomial order                      (default 4)
#   PP_MESH         mesh file in this folder              (default unit_square_16x16.msh)
#   PP_CASES        uniform,smooth,blocks                 (default all)
#   PP_SOLVERS      cholesky,jacobi,amg                   (default all)
#   PP_DTS          time steps, Inf for the steady problem (default 1e-2,1e-3,1e-4)
#   PP_SAMPLES      number of samples of the parameters   (default 1)
#   PP_NREPS        timed repetitions for sample 1        (default 3)
#   PP_TIMED_STEPS  steps in a timed run                  (default 20)
#   PP_ERRORS       also measure the errors               (default true)
#   PP_REFERENCE    only compute the reference solutions  (default false)
#   PP_REF_DIR      folder of the reference solutions
#   PP_ORDER        1 (backward Euler) or 2 (BDF2) for the reference solutions (default 1)
#   PP_EQUAL_ERROR  only run the comparison at equal error (default false), with
#   PP_ORDERS       orders in time                        (default 1,2)
#   PP_METHODS      condensed,full,fft,fft_imex,chebyshev (default condensed,fft,fft_imex)
#   PP_REF_DT       time step of the reference solution   (default 2e-5)
#   PP_SNAPSHOTS    times at which the temperature is written for plots; if set,
#                   only these runs are made             (default none)
#
function user_inputs()
    list(name, default) = String.(split(get(ENV, name, default), ","))
    inputs = Dict(
        #---------------------------------------------------------------------------
        # User define your inputs below: the order doesn't matter
        #---------------------------------------------------------------------------
        :tend                 => 0.1,
        :ode_solver           => "BICGSTABLE",
        :ndiagnostics_outputs => 1,
        :lsource              => true,
        :llinsolve            => true,
        :ldss_laplace         => true,
        :lsparse              => true,
        :rconst               => [0.0],
        #---------------------------------------------------------------------------
        # Parametric parabolic benchmark
        #---------------------------------------------------------------------------
        :lparametric_parabolic => true,
        :pp_solvers           => list("PP_SOLVERS", "cholesky,jacobi,amg"),
        :pp_cases             => list("PP_CASES", "uniform,smooth,blocks"),
        :pp_samples           => 1:parse(Int, get(ENV, "PP_SAMPLES", "1")),
        :pp_dts               => parse.(Float64, list("PP_DTS", "1e-2,1e-3,1e-4")),
        :pp_tend              => 0.1,
        :pp_nreps             => parse(Int, get(ENV, "PP_NREPS", "3")),
        :pp_timed_steps       => parse(Int, get(ENV, "PP_TIMED_STEPS", "20")),
        :pp_lerrors           => parse(Bool, get(ENV, "PP_ERRORS", "true")),
        :pp_lreference        => parse(Bool, get(ENV, "PP_REFERENCE", "false")),
        :pp_ref_dir           => get(ENV, "PP_REF_DIR", "./output/Parabolic/heatParametric2d/reference"),
        :pp_order             => parse(Int, get(ENV, "PP_ORDER", "1")),
        :pp_lequal_error      => parse(Bool, get(ENV, "PP_EQUAL_ERROR", "false")),
        :pp_orders            => parse.(Int, list("PP_ORDERS", "1,2")),
        :pp_methods           => list("PP_METHODS", "condensed,fft,fft_imex"),
        :pp_ref_dt            => parse(Float64, get(ENV, "PP_REF_DT", "2e-5")),
        :pp_snapshots         => haskey(ENV, "PP_SNAPSHOTS") ? parse.(Float64, list("PP_SNAPSHOTS", "")) : Float64[],
        #---------------------------------------------------------------------------
        # Mesh paramters and files:
        #---------------------------------------------------------------------------
        :lread_gmsh          => true,
        :gmsh_filename       => string("./problems/Parabolic/heatParametric2d/", get(ENV, "PP_MESH", "unit_square_16x16.msh")),
        #---------------------------------------------------------------------------
        # Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes => "lgl",
        :nop                 => parse(Int, get(ENV, "PP_NOP", "4")),
        #---------------------------------------------------------------------------
        # Plotting parameters
        #---------------------------------------------------------------------------
        :outformat           => "vtk",
        :output_dir          => "./output/",
        :loverwrite_output   => true,
        #---------------------------------------------------------------------------
    ) #Dict

    return inputs

end
