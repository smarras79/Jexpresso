# Standalone analytic checks for the 1D and 3D build_gradient overloads.
# Run from the repository root with:
#   julia --project=. test/test_build_gradient_1d_3d.jl

using Test, Jexpresso, MPI

MPI.Initialized() || MPI.Init()
const COMM = MPI.COMM_WORLD
const RANK = MPI.Comm_rank(COMM)
const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))
const THETA_CASE_DIR = joinpath(PROJECT_ROOT, "problems", "CompEuler", "theta")
const MESH_3D = joinpath(PROJECT_ROOT, "problems", "RadiativeTransfer",
                         "3d_extra_coords", "hexa_TFI_3d_rad.msh")
const OUTPUT_ROOT = MPI.bcast(RANK == 0 ? mktempdir(; prefix="build_gradient_1d_3d_") : "", 0, COMM)

@eval Jexpresso begin
    parsed_equations = "CompEuler"
    parsed_equations_case_name = "theta"
    user_input_file = "test/test_build_gradient_1d_3d.jl"
end

function setup_sem(distribute, rank; nsd, read_gmsh, mesh_file="")
    inputs = Dict{Symbol,Any}(
        :nsd => nsd,
        :nop => 4,
        :interpolation_nodes => "lgl",
        :backend => Jexpresso.CPU(),
        :lread_gmsh => read_gmsh,
        :gmsh_filename => mesh_file,
        :nelx => 8,
        :xmin => -1.0,
        :xmax => 1.0,
        :outformat => "none",
        :output_dir => OUTPUT_ROOT,
        :lwrite_initial => false,
        :lprecompile_warmup => false,
        :lperiodic_1d => false,
    )
    Jexpresso.mod_inputs_user_inputs!(inputs, rank)
    inputs[:nsd] = nsd
    inputs[:lread_gmsh] = read_gmsh
    inputs[:gmsh_filename] = mesh_file
    inputs[:output_dir] = OUTPUT_ROOT
    inputs[:nop] = 4
    inputs[:backend] = Jexpresso.CPU()
    @eval Jexpresso inputs = $inputs
    sem, _ = Jexpresso.sem_setup(inputs, MPI.Comm_size(MPI.COMM_WORLD), distribute)
    return sem
end

function compare_gradient(sem, dimension)
    mesh = sem.mesh
    npoin = mesh.npoin
    nvars = 2
    qn = zeros(Float64, npoin, nvars)

    if dimension == 1
        x0 = (minimum(mesh.coords[1, 1:npoin]) + maximum(mesh.coords[1, 1:npoin])) / 2
        scale = maximum(mesh.coords[1, 1:npoin]) - minimum(mesh.coords[1, 1:npoin])
        expected = zeros(Float64, 1, npoin, nvars)
        for ip in 1:npoin
            X = (mesh.coords[1, ip] - x0) / scale
            qn[ip, 1] = 2X^2 + 5X
            qn[ip, 2] = -X^2 + 3X
            expected[1, ip, 1] = (4X + 5) / scale
            expected[1, ip, 2] = (-2X + 3) / scale
        end
    elseif dimension == 3
        centers = [
            (minimum(mesh.coords[d, 1:npoin]) + maximum(mesh.coords[d, 1:npoin])) / 2
            for d in 1:3
        ]
        scale = maximum(maximum(mesh.coords[d, 1:npoin]) - minimum(mesh.coords[d, 1:npoin])
                        for d in 1:3)
        expected = zeros(Float64, 3, npoin, nvars)
        for ip in 1:npoin
            X, Y, Z = ((mesh.coords[d, ip] - centers[d]) / scale for d in 1:3)
            qn[ip, 1] = X^2 + 2X*Y + 3Y*Z - 0.5Z^2 + 2X - Y + 0.25Z
            qn[ip, 2] = -2X^2 + X*Y + 0.5Y^2 - 2X*Z + 4Z^2 + 0.5X + 3Y - Z
            expected[:, ip, 1] .= ((2X + 2Y + 2) / scale,
                                    (2X + 3Z - 1) / scale,
                                    (3Y - Z + 0.25) / scale)
            expected[:, ip, 2] .= ((-4X + Y - 2Z + 0.5) / scale,
                                    (X + Y + 3) / scale,
                                    (-2X + 8Z - 1) / scale)
        end
    else
        error("unsupported test dimension $dimension")
    end

    qp = (qn=qn, nvars=nvars)
    computed = Jexpresso.build_gradient(mesh.SD, sem.QT, qp, sem.basis.ψ,
                                        sem.basis.dψ, sem.ω, mesh, sem.metrics)
    errors = zeros(Float64, dimension, nvars)
    for var in 1:nvars, component in 1:dimension
        local_error = maximum(abs.(scale .*
            (computed[component, :, var] .- expected[component, :, var])))
        errors[component, var] = MPI.Allreduce(local_error, MPI.MAX, MPI.COMM_WORLD)
    end
    return errors
end

let distribute = Jexpresso.je_partition(MPI.COMM_WORLD)
    @testset "1D build_gradient against analytic polynomials" begin
        sem = setup_sem(distribute, RANK; nsd=1, read_gmsh=false)
        errors = compare_gradient(sem, 1)
        for var in 1:2, component in 1:1
            RANK == 0 && println("1D quantity $var, component $component: scaled max error = ", errors[component, var])
            @test errors[component, var] <= 1e-10
        end
    end

    @testset "3D build_gradient against analytic polynomials" begin
        sem = setup_sem(distribute, RANK; nsd=3, read_gmsh=true, mesh_file=MESH_3D)
        @test sem.mesh.SD == Jexpresso.NSD_3D()
        errors = compare_gradient(sem, 3)
        for var in 1:2, component in 1:3
            RANK == 0 && println("3D quantity $var, component $component: scaled max error = ", errors[component, var])
            @test errors[component, var] <= 1e-10
        end
    end
end
