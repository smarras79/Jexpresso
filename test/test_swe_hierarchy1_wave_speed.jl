# Gaussian-bell propagation-speed regression for SWE_Hierarchy_1.
# Run from the repository root, normally through test/runtests.jl.
using Test, Jexpresso, MPI

const CASE_DIR = joinpath(@__DIR__, "..", "problems", "ShallowWater", "SWE_Hierarchy_1")
include(joinpath(CASE_DIR, "wave_speed_analysis.jl"))
using .SWE_H1WaveSpeedAnalysis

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
const comm = MPI.COMM_WORLD
const rank = MPI.Comm_rank(comm)
const project_root = normpath(joinpath(@__DIR__, ".."))
const output_root = MPI.bcast(rank == 0 ? mktempdir(; prefix="swe_h1_wave_speed_") : "", 0, comm)

const H0 = 1000.0
const GRAVITY = 9.81
const EXPECTED_SPEED = sqrt(GRAVITY * H0)
const SAMPLE_TIMES = collect(45.0:1.0:90.0)
const SECTION_Y = 20000.0
const LEFT_HALF_X_BOUNDS = (0.0, 20000.0)

function discrete_mass(h, params)
    local_mass = 0.0
    ngl = params.mesh.ngl
    for elem in 1:params.mesh.nelem, j in 1:ngl, i in 1:ngl
        ip = params.mesh.connijk[elem, i, j]
        local_mass += params.ω[i] * params.ω[j] * params.metrics.Je[elem, i, j] * h[ip]
    end
    return MPI.Allreduce(local_mass, MPI.SUM, comm)
end

@testset "SWE_Hierarchy_1 cross-section wave speed" begin
    cd(project_root) do
        let distribute = Jexpresso.je_partition(MPI.COMM_WORLD)
            inputs = Jexpresso.user_inputs()
            merge!(inputs, Dict(
                :tend => last(SAMPLE_TIMES),
                # These scheduled times make solver states available at the
                # exact one-second samples used by the cross-section fit.
                :diagnostics_at_times => collect(0.0:1.0:90.0),
                :output_dir => output_root,
                :outformat => "none",
                :lwrite_initial => false,
                :lprecompile_warmup => false,
                :lmin_h_diagnostic => false,
            ))
            Jexpresso.mod_inputs_user_inputs!(inputs, rank)
            inputs[:gmsh_filename] = joinpath(CASE_DIR, "SWE_Hierarchy_1.msh")
            inputs[:output_dir] = output_root
            @eval Jexpresso inputs = $inputs

            sem, model = Jexpresso.sem_setup(inputs, MPI.Comm_size(comm), distribute)
            q = Jexpresso.initialize(sem.mesh.SD, 0, sem.mesh, inputs,
                                     output_root, Float64)
            params, u = Jexpresso.params_setup(sem, q, inputs, output_root, Float64)
            initial_mass = discrete_mass(@view(q.qn[:, 1]), params)
            sol = Jexpresso.time_loop!(inputs, params, u, model)

            @test Jexpresso.successful_retcode(sol)
            final_state = sol.u[end]
            npoin = params.mesh.npoin
            hfinal = @view final_state[1:npoin]
            min_depth = MPI.Allreduce(minimum(hfinal), MPI.MIN, comm)
            @test min_depth > 0.0
            final_mass = discrete_mass(hfinal, params)
            @test isapprox(final_mass, initial_mass; rtol=1e-9, atol=1e-6)

            peak_positions = Float64[]
            for t in SAMPLE_TIMES
                peak = SWE_H1WaveSpeedAnalysis.cross_section_peak(
                    sol(t), params, comm;
                    section_y=SECTION_Y,
                    x_min=LEFT_HALF_X_BOUNDS[1],
                    x_max=LEFT_HALF_X_BOUNDS[2],
                    h_reference=H0,
                )
                push!(peak_positions, peak.x)
            end

            fit = SWE_H1WaveSpeedAnalysis.fit_wave_speed(SAMPLE_TIMES, peak_positions)
            relative_error = abs(fit.speed - EXPECTED_SPEED) / EXPECTED_SPEED

            rank == 0 && println("SWE_Hierarchy_1 left-half cross-section fitted speed = ",
                                 fit.speed, " m/s; signed slope = ", fit.slope,
                                 " m/s; expected = ", EXPECTED_SPEED,
                                 " m/s; R² = ", fit.r_squared,
                                 "; relative error = ", relative_error)
            @test relative_error <= 0.05
        end
    end
end
