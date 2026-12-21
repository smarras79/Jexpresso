# Standalone MPI test. Run in an empty working directory with the GPU overlay.
using MPI, Test

const gpu = !("--cpu" in ARGS)
if gpu
    import CUDA, JACC
    CUDA.allowscalar(false)
end
using Jexpresso

MPI.Init()
const comm = MPI.COMM_WORLD
const rank = MPI.Comm_rank(comm)
const calls = zeros(Int, 2)
const allocs = zeros(Int, 2)
const bytes = zeros(Int, 2)
const root = dirname(dirname(pathof(Jexpresso)))
const basin = "NorthAtlanticReducedGravity20S75N"
const source = joinpath(root, "problems", "ShallowWater", basin)
const steps = parse(Int, get(ENV, "SPHERE_STEPS", "100"))
@assert steps >= 4 && steps % 4 == 0

# Count both the first stage with DynSGS and the four stages that reuse it.
if gpu
    function Jexpresso._sphere_ode_rhs!(du::CUDA.CuArray, u::CUDA.CuArray,
                                        p::Jexpresso.St_sphere_jacc, t)
        idx = p.host.dsgs.due ? 1 : 2
        calls[idx] += 1
        CUDA.synchronize()
        before = copy(CUDA.alloc_stats)
        invoke(Jexpresso._sphere_ode_rhs!, Tuple{Any,Any,Jexpresso.St_sphere_jacc,Any}, du, u, p, t)
        CUDA.synchronize()
        diff = CUDA.alloc_stats - before
        if calls[idx] > (idx == 1 ? 1 : 4)
            allocs[idx] += diff.alloc_count
            bytes[idx] += diff.alloc_bytes
        end
        return nothing
    end
end

if rank == 0
    deck = joinpath("problems", "ShallowWater", basin)
    mkpath(deck)
    mkpath("src")
    cp(joinpath(root, "src", "run.jl"), joinpath("src", "run.jl"))
    cp(joinpath(root, "problems", "drivers.jl"), joinpath("problems", "drivers.jl"))
    symlink(joinpath(dirname(source), "SWsphere"), joinpath(dirname(deck), "SWsphere"))
    for name in ("user_flux.jl", "user_bc.jl", "user_primitives.jl", "user_source.jl", "initialize.jl")
        cp(joinpath(source,name), joinpath(deck,name))
    end
    write(joinpath(deck, "user_inputs.jl"), """
        include($(repr(joinpath(source, "user_inputs.jl"))))
        const fixed = user_inputs()
        @assert !fixed[:lamr] && !fixed[:linitial_refine] && !fixed[:lcfl_dt]
        @assert fixed[:Δt] == 500.0 && fixed[:tinit] == 0.0
        fixed[:ljacc] = $gpu
        fixed[:tend] = $(500.0*steps)
        fixed[:ndiagnostics_outputs] = 4
        fixed[:ndiagnostics_prints] = $(steps ÷ 4)
        user_inputs() = copy(fixed)
    """)
end
MPI.Barrier(comm)
empty!(ARGS)
append!(ARGS, ["ShallowWater", basin])
mesh, q = Base.include(Jexpresso, abspath("src/run.jl"))
if gpu
    before = copy(CUDA.alloc_stats)
    control = JACC.zeros(Float64, 131072)
    CUDA.synchronize()
    detected = (CUDA.alloc_stats - before).alloc_bytes
    println("JACC_TEST rank=$rank uuid=$(CUDA.uuid(CUDA.device())) calls=$calls allocs=$allocs bytes=$bytes control=$detected")
    @test calls == [steps, 4*steps]
    @test control isa CUDA.CuArray && detected >= 1048576
    @test all(iszero, allocs) && all(iszero, bytes)
end
@test all(isfinite, q.qn)
@test minimum(q.qn[:,1]) > 0
@test maximum(abs, q.qn[:,2:4]) > 0
@test all(iszero, q.qn[:,5])
