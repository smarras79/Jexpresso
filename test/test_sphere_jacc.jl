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
const level2 = "--amr-l2" in ARGS
const adaptive = level2 || "--amr" in ARGS
const initial_level = level2 ? 1 : 0
const max_level = initial_level + 1
const steps = adaptive ? 8 : parse(Int, get(ENV, "SPHERE_STEPS", "100"))
const sizes = Int[]
const constrained = Ref(0)
const remote = Ref(0)
@assert steps >= 4 && steps % 4 == 0

# Count both the first stage with DynSGS and the four stages that reuse it.
if gpu
    function Jexpresso._sphere_ode_rhs!(du::CUDA.CuArray, u::CUDA.CuArray,
                                        p::Jexpresso.St_sphere_jacc, t)
        idx = p.host.dsgs.due ? 1 : 2
        calls[idx] += 1
        nc = p.cache.nc
        if idx == 1
            push!(sizes, p.host.mesh.gnelem)
            rows = nc === nothing ? 0 : length(nc.source)
            halo = nc === nothing || nc.exchange === nothing ? 0 : length(nc.exchange.ids)
            println("JACC_STEP rank=$rank t=$t elements=$(last(sizes)) slots=$rows halo=$halo")
            remote[] = max(remote[], halo)
        end
        nc === nothing || (constrained[] += 1)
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
        const trial = user_inputs()
        @assert !trial[:lamr] && !trial[:linitial_refine] && !trial[:lcfl_dt]
        @assert trial[:Δt] == 500.0 && trial[:tinit] == 0.0
        trial[:ljacc] = $gpu
        if $adaptive
            trial[:lamr] = true
            trial[:amr_freq] = 2
            trial[:amr_depth_range] = 0.001
            trial[:linitial_refine] = $(initial_level > 0)
            trial[:init_refine_lvl] = $initial_level
            trial[:amr_max_level] = $max_level
            trial[:Δt] = $(level2 ? 50.0 : 100.0)
        end
        trial[:tend] = trial[:Δt]*$steps
        trial[:ndiagnostics_outputs] = $(adaptive ? steps : 4)
        trial[:ndiagnostics_prints] = $(adaptive ? 1 : steps ÷ 4)
        user_inputs() = copy(trial)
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
    if adaptive
        @test length(unique(sizes)) == 4
        @test MPI.Allreduce(constrained[], MPI.MAX, comm) == 5*(steps - 2)
        if MPI.Comm_size(comm) > 1
            @test MPI.Allreduce(remote[], MPI.MAX, comm) > 0
        end
    end
    @test control isa CUDA.CuArray && detected >= 1048576
    @test all(iszero, allocs) && all(iszero, bytes)
end
if adaptive
    @test mesh.gnelem > 26968 * 4^initial_level
    @test MPI.Allreduce(maximum(mesh.ad_lvl), MPI.MAX, comm) == max_level
end
@test all(isfinite, q.qn)
@test minimum(q.qn[:,1]) > 0
@test maximum(abs, q.qn[:,2:4]) > 0
@test all(iszero, q.qn[:,5])
