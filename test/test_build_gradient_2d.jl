# Standalone analytic check for the 2D build_gradient overload.
# Run from the repository root with:
#   julia --project=. test/test_build_gradient_2d.jl

using Test, Jexpresso, MPI

const CASE_DIR = joinpath(@__DIR__, "..", "problems", "ShallowWater", "SWE_Hierarchy_1")
const DOMAIN_LENGTH = 40000.0
const LENGTH_SCALE = DOMAIN_LENGTH / 2
const CENTER = DOMAIN_LENGTH / 2
const GRADIENT_TOL = 1e-10

@eval Jexpresso begin
    ENERGY_EQUATION_THETA = Ref(false)
    parsed_equations = "ShallowWater"
    parsed_equations_case_name = "SWE_Hierarchy_1"
    user_input_file = $(joinpath(CASE_DIR, "user_inputs.jl"))
end

for file in ("user_inputs.jl", "user_flux.jl", "user_source.jl", "user_bc.jl",
             "user_primitives.jl", "initialize.jl")
    Base.include(Jexpresso, joinpath(CASE_DIR, file))
end

MPI.Initialized() || MPI.Init()
const COMM = MPI.COMM_WORLD
const RANK = MPI.Comm_rank(COMM)
const OUTPUT_ROOT = MPI.bcast(RANK == 0 ? mktempdir(; prefix="build_gradient_2d_") : "", 0, COMM)

function analytic_quantities(x, y)
    X = (x - CENTER) / LENGTH_SCALE
    Y = (y - CENTER) / LENGTH_SCALE

    # Two independent quadratic fields, both exactly representable at nop=4.
    f1 = 2X^2 + 3X*Y - 4Y^2 + 5X - 2Y
    f2 = -X^2 + 2X*Y + 0.5Y^2 - 3X + 4Y
    df1dx = (4X + 3Y + 5) / LENGTH_SCALE
    df1dy = (3X - 8Y - 2) / LENGTH_SCALE
    df2dx = (-2X + 2Y - 3) / LENGTH_SCALE
    df2dy = (2X + Y + 4) / LENGTH_SCALE

    return (f1, f2), ((df1dx, df1dy), (df2dx, df2dy))
end

@testset "2D build_gradient against analytic polynomials" begin
    let distribute = Jexpresso.je_partition(MPI.COMM_WORLD)
        inputs = Jexpresso.user_inputs()
        merge!(inputs, Dict(
            :output_dir => OUTPUT_ROOT,
            :outformat => "none",
            :lwrite_initial => false,
            :lprecompile_warmup => false,
        ))
        Jexpresso.mod_inputs_user_inputs!(inputs, RANK)
        inputs[:gmsh_filename] = joinpath(CASE_DIR, "SWE_Hierarchy_1.msh")
        inputs[:output_dir] = OUTPUT_ROOT
        @eval Jexpresso inputs = $inputs

        sem, _ = Jexpresso.sem_setup(inputs, MPI.Comm_size(COMM), distribute)
        mesh = sem.mesh
        npoin = mesh.npoin
        q = zeros(Float64, npoin, 2)
        analytic = Array{Float64}(undef, 2, npoin, 2)

        for ip in 1:npoin
            (f1, f2), grads = analytic_quantities(mesh.coords[1, ip], mesh.coords[2, ip])
            q[ip, 1] = f1
            q[ip, 2] = f2
            analytic[1, ip, 1], analytic[2, ip, 1] = grads[1]
            analytic[1, ip, 2], analytic[2, ip, 2] = grads[2]
        end

        computed = fill(NaN, 2, npoin, 2)
        Jexpresso.build_gradient(mesh.SD, sem.QT, q, sem.basis.ψ, sem.basis.dψ,
                                 sem.ω, mesh, sem.metrics, computed, 2)

        @test all(isfinite, computed)
        for var in 1:2, component in 1:2
            local_error = maximum(abs.(LENGTH_SCALE .*
                (computed[component, :, var] .- analytic[component, :, var])))
            global_error = MPI.Allreduce(local_error, MPI.MAX, COMM)
            RANK == 0 && println("quantity $var, component $component: scaled max error = $global_error")
            @test global_error <= GRADIENT_TOL
        end
    end
end
