# mpiexecjl -n 4 julia --project=. test/test_mpi_adaptive.jl
using Test, MPI
using OrdinaryDiffEq: ODEProblem, Tsit5, solve
using Jexpresso: _ode_step_options

MPI.Initialized() || MPI.Init()
comm = MPI.COMM_WORLD
nranks = MPI.Comm_size(comm)
rank = MPI.Comm_rank(comm)

@testset "Adaptive MPI time steps" begin
    @test _ode_step_options(false, comm) == (; adaptive=false)
    @test _ode_step_options(true, MPI.COMM_SELF) == (; adaptive=true)
    options = _ode_step_options(true, comm)

    # Different local sizes and decay rates produce different local errors.
    u0 = fill(Float64(rank + 1), rank + 2)
    rate = 1.0 + 4rank
    if nranks > 1
        expected = sqrt(sum((r+2)*(r+1)^2 for r in 0:nranks-1) / sum(2:nranks+1))
        @test options.internalnorm(u0, 0.) ≈ expected
        @test options.internalnorm(-3., 0.) == 3.
    end

    decay!(du, u, λ, t) = (@. du = -λ * u)
    prob = ODEProblem(decay!, u0, (0., 1.), rate)
    run_decay(opts) = solve(prob, Tsit5(); dt=0.2, abstol=1e-11, reltol=1e-9, opts...)
    local_sol = run_decay((; adaptive=true))
    counts = MPI.Allgather(local_sol.stats.naccept, comm)
    if nranks > 1
        @test !allequal(counts)
    end
    sol = run_decay(options)
    times = MPI.bcast(sol.t, 0, comm)
    @test sol.t == times
    @test allequal(MPI.Allgather(sol.stats.nreject, comm))
    @test sol.t[end] == 1.
    @test sol.u[end] ≈ u0 .* exp(-rate) atol=1e-9
    rank == 0 && @info "Accepted steps" local_counts=counts global_count=sol.stats.naccept rejected=sol.stats.nreject
end
