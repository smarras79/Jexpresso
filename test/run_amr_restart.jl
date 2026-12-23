# julia --project=. test/run_amr_restart.jl [3d_amr | 3d_periodic | theta_amr]
using MPI

const ROOT = dirname(@__DIR__)
const CASES = (("CompEuler", "3d_amr"), ("AdvDiff", "3d_periodic"), ("CompEuler", "theta_amr"))
const JULIA = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project())`

function simulate(work, eqs, name, ranks; checkpoint=nothing)
    dir = joinpath(work, isnothing(checkpoint) ? "saved4" : "resumed$ranks")
    deck = joinpath(dir, "problems", eqs, name)
    mkpath(dirname(deck))
    mkpath(joinpath(dir, "src"))
    cp(joinpath(ROOT, "src", "run.jl"), joinpath(dir, "src", "run.jl"))
    cp(joinpath(ROOT, "problems", "drivers.jl"), joinpath(dir, "problems", "drivers.jl"))
    symlink(joinpath(ROOT, "meshes"), joinpath(dir, "meshes"); dir_target=true)
    source = joinpath(ROOT, "problems", eqs, name)
    mkpath(deck)
    for file in ("user_flux.jl", "user_bc.jl", "user_primitives.jl", "user_source.jl", "initialize.jl")
        cp(joinpath(source, file), joinpath(deck, file))
    end

    # Keep the production inputs and change only the checkpoint selection.
    write(joinpath(deck, "user_inputs.jl"), """
        include($(repr(joinpath(source, "user_inputs.jl"))))
        @assert MPI.Comm_size(MPI.COMM_WORLD) == $ranks
        const restart_inputs = user_inputs()
        restart_inputs[:lrestart_amr] = $(!isnothing(checkpoint))
        if restart_inputs[:lrestart_amr]
            restart_inputs[:restart_vtk_iout] = 5
            restart_inputs[:restart_vtk_input_dir] = $(repr(checkpoint))
        end
        user_inputs() = copy(restart_inputs)
        """)

    script = "using Jexpresso; Base.include(Jexpresso, abspath(\"src/run.jl\"))"
    cmd = Cmd(`$(MPI.mpiexec()) -n $ranks $JULIA -e $script $eqs $name`; dir=dir)
    log = joinpath(dir, "run.log")
    println("Running $eqs/$name on $ranks ranks. Log in $log")
    flush(stdout)
    open(log, "w") do io
        run(pipeline(cmd; stdout=io, stderr=io))
    end
    output = joinpath(dir, "output", eqs, name, "output")
    if !isnothing(checkpoint) && isdir(joinpath(output, "iter_5"))
        error("The resumed run rewrote the checkpoint in $output")
    end
    last_frame = name == "3d_amr" ? 6 : name == "theta_amr" ? 11 : 10
    for i in (isnothing(checkpoint) ? 5 : 6):last_frame
        frame = joinpath(output, "iter_$i")
        isfile(joinpath(frame, "iter_$i.p4est")) || error("Missing forest in $frame")
        count(endswith(".vtu"), readdir(frame)) == ranks || error("Wrong piece count in $frame")
    end
    return output
end

function regression(eqs, name)
    work = mktempdir(; prefix="jexpresso_$(name)_", cleanup=false)
    saved = simulate(work, eqs, name, 4)
    ranks = name == "theta_amr" ? (1, 4, 8) : (1, 8)
    dirs = [saved; [simulate(work, eqs, name, n; checkpoint=saved) for n in ranks]]
    args = name == "3d_amr" ? joinpath.(dirs, "iter_6") :
           [name == "theta_amr" ? "--theta" : "--periodic"; dirs]
    run(`$JULIA $(joinpath(@__DIR__, "test_amr_restart.jl")) $args`)
end

length(ARGS) <= 1 && (isempty(ARGS) || only(ARGS) in last.(CASES)) ||
    error("Expected no arguments, 3d_amr, theta_amr or 3d_periodic")
for (eqs, name) in CASES
    isempty(ARGS) || only(ARGS) == name || continue
    regression(eqs, name)
end
