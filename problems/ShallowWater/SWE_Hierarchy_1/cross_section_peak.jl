# Run from the repository root, optionally under MPI:
#   mpiexec -n 4 julia --project=. problems/ShallowWater/SWE_Hierarchy_1/cross_section_peak.jl
#
# Solves SWE_Hierarchy_1, samples the largest depth on the left half of the
# y = 20 km section
# at every integer second, writes one-second VTK output, and saves a CSV/plot.

using Jexpresso, MPI, Plots

const CASE_DIR = @__DIR__
include(joinpath(CASE_DIR, "wave_speed_analysis.jl"))
using .SWE_H1WaveSpeedAnalysis
const PROJECT_ROOT = normpath(joinpath(CASE_DIR, "../../.."))
const OUTPUT_DIR = joinpath(PROJECT_ROOT, "output", "ShallowWater",
                            "SWE_Hierarchy_1", "cross_section_analysis")
const H0 = 1000.0
const DOMAIN_LENGTH = 40000.0
const SECTION_Y = 0.5 * DOMAIN_LENGTH
const SAMPLE_TIMES = collect(0.0:1.0:90.0)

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

let distribute = Jexpresso.je_partition(MPI.COMM_WORLD)
    RANK == 0 && mkpath(OUTPUT_DIR)
    MPI.Barrier(COMM)

    inputs = Jexpresso.user_inputs()
    merge!(inputs, Dict(
        :tinit => first(SAMPLE_TIMES),
        :tend => last(SAMPLE_TIMES),
        :diagnostics_at_times => SAMPLE_TIMES,
        :output_dir => OUTPUT_DIR,
        :lwrite_initial => true,
        :lprecompile_warmup => false,
        :lmin_h_diagnostic => false,
    ))
    Jexpresso.mod_inputs_user_inputs!(inputs, RANK)
    inputs[:gmsh_filename] = joinpath(CASE_DIR, "SWE_Hierarchy_1.msh")
    inputs[:output_dir] = OUTPUT_DIR
    @eval Jexpresso inputs = $inputs

    sem, model = Jexpresso.sem_setup(inputs, MPI.Comm_size(COMM), distribute)
    q = Jexpresso.initialize(sem.mesh.SD, 0, sem.mesh, inputs, OUTPUT_DIR, Float64)
    params, u = Jexpresso.params_setup(sem, q, inputs, OUTPUT_DIR, Float64)
    sol = Jexpresso.time_loop!(inputs, params, u, model)
    Jexpresso.successful_retcode(sol) || error("SWE_Hierarchy_1 solve did not complete successfully")

    peak_x = Vector{Float64}(undef, length(SAMPLE_TIMES))
    peak_eta = similar(peak_x)
    for (i, t) in enumerate(SAMPLE_TIMES)
        peak = SWE_H1WaveSpeedAnalysis.cross_section_peak(
            sol(t), params, COMM;
            section_y=SECTION_Y,
            x_min=0.0,
            x_max=SECTION_Y,
            h_reference=H0,
        )
        peak_x[i] = peak.x
        peak_eta[i] = peak.height
    end

    if RANK == 0
        csv_path = joinpath(OUTPUT_DIR, "cross_section_peak_position.csv")
        open(csv_path, "w") do io
            println(io, "time_s,peak_x_m,peak_surface_perturbation_m")
            for i in eachindex(SAMPLE_TIMES)
                println(io, "$(SAMPLE_TIMES[i]),$(peak_x[i]),$(peak_eta[i])")
            end
        end

        fig = plot(SAMPLE_TIMES, peak_x ./ 1000;
            xlabel="Time (s)", ylabel="x-location of maximum depth (km)",
            title="SWE_Hierarchy_1: left-half cross-section peak",
            label="y = 20 km, x ≤ 20 km", marker=:circle, markersize=3,
            linewidth=2, xlims=(0, 90), ylims=(0, 20),
            legend=:best, size=(900, 560), dpi=160)
        savefig(fig, joinpath(OUTPUT_DIR, "cross_section_peak_position.png"))
        savefig(fig, joinpath(OUTPUT_DIR, "cross_section_peak_position.svg"))
        println("Peak-location CSV and plots written to ", OUTPUT_DIR)
        println("One-second ParaView output indexed by ", joinpath(OUTPUT_DIR, "simulation.pvd"))
    end
end
