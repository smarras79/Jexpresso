# Run with mpiexecjl -n 2 julia --project=. test/test_amr_conservation.jl to exercise repartitioning.
using Test, LinearAlgebra, MPI
import Jexpresso as JE

const deck = joinpath(@__DIR__, "CI-runs", "CompEuler", "3d_amr")
MPI.Initialized() || MPI.Init()
@eval JE begin
    global comm = MPI.COMM_WORLD
    global rank = MPI.Comm_rank(comm)
    global nparts = MPI.Comm_size(comm)
    parsed_equations = "CompEuler"
    parsed_equations_case_name = "3d_amr"
    user_input_file = joinpath($deck, "user_inputs.jl")
end
for file in ("user_inputs", "user_flux", "user_source", "user_bc", "initialize", "user_primitives")
    Base.include(JE, joinpath(deck, file * ".jl"))
end

function element_weights(p)
    # Use element weights once, before the hanging-node gather.
    mesh = p.mesh
    n = Int(mesh.ngl)
    Me = zeros(n^3, n^3, mesh.nelem)
    JE.build_mass_matrix!(Me, mesh.SD, p.QT, p.basis.ψ, p.ω, mesh.nelem,
                          p.metrics.Je, mesh.Δx, n-1, n-1, Float64)
    w = zeros(mesh.npoin)
    JE.DSS_mass!(w, mesh.SD, p.QT, Me, mesh.connijk, mesh.nelem, mesh.npoin, n-1, Float64)
    return w
end

function mass_budget(p, u, w)
    local_totals = [sum(w), dot(w, view(u, 1:p.mesh.npoin)), p.mesh.nelem]
    return MPI.Allreduce(local_totals, +, JE.get_mpi_comm())
end

function projection_budget(p, w)
    # A constant field hides double counting at shared periodic corners.
    q = reshape(1.0 .+ 0.5 .* sin.(p.mesh.ip2gip), :, 1)
    before = dot(w, vec(q))
    JE._ncm_project!(q, 1, JE._schur_ncmats(p), p, p.g_dss_cache, p.vaux)
    return MPI.Allreduce([before, dot(w, vec(q))], +, JE.get_mpi_comm())
end

function run_amr(distribute, output)
    comm = JE.get_mpi_comm()
    inputs = JE.user_inputs()
    inputs[:_case_dir] = deck
    inputs[:output_dir] = output
    inputs[:outformat] = "hdf5"
    inputs[:diagnostics_at_times] = Float64[]  # Check the returned state without writing checkpoints.
    inputs[:lwrite_initial] = false
    # Matrix assembly and regridding use the case globals set by run.jl.
    @eval JE begin
        global inputs = $inputs
        global OUTPUT_DIR = $output
    end
    JE.mod_inputs_user_inputs!(inputs, MPI.Comm_rank(comm))
    @assert inputs[:SOL_VARS_TYPE] isa JE.TOTAL
    sem, model = JE.sem_setup(inputs, MPI.Comm_size(comm), distribute)
    qp = JE.initialize(sem.mesh.SD, 0, sem.mesh, inputs, output, Float64)
    p, u = JE.params_setup(sem, qp, inputs, output, Float64, JE.build_tspan(inputs, Float64))
    before = mass_budget(p, u, element_weights(p))
    sol = JE.time_loop!(inputs, p, u, model)
    weights = element_weights(sol.prob.p)
    after = mass_budget(sol.prob.p, last(sol.u), weights)
    projected = projection_budget(sol.prob.p, weights)
    if MPI.Comm_rank(comm) == 0
        projection_drift = (projected[2]-projected[1])/projected[1]
        @info "AMR mass balance" before after relative_drift=(after[2]-before[2])/before[2] projection_drift
    end
    return before, after, last(sol.t), inputs[:tend], projected
end

cd(dirname(@__DIR__)) do
    JE.with_mpi() do distribute
        mktempdir() do output
            before, after, t, tend, projected = run_amr(distribute, output)
            @testset "3D AMR mass conservation" begin
                @test t ≈ tend
                @test after[3] > before[3]
                @test before[1] > 0 && before[2] > 0
                @test after[1] ≈ before[1] rtol=1e-12
                @test after[2] ≈ before[2] rtol=1e-12
                @test projected[2] ≈ projected[1] rtol=1e-12
            end
        end
    end
end
