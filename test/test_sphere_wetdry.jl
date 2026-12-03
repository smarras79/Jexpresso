# Focused unit test for the spherical port of the mk/playground wet/dry
# limiter. Run: julia --project=. --startup-file=no test/test_sphere_wetdry.jl

using Test
using MPI
using Jexpresso

MPI.Initialized() || MPI.Init()

@testset "spherical conservative wet/dry limiter" begin
    g = 0.015
    hmin = 1.0e-3
    M = [1.0, 2.0, 1.5, 0.5]
    mesh = (npoin=4, gip2owner=zeros(Int, 4))
    metrics = (M=M,)
    inputs = Dict{Symbol,Any}(:swe_limiter => "clip",
                              :swe_hmin => hmin,
                              :swe_umax => 2.0,
                              :swe_conserve_volume => true,
                              :sphere_gravity => g)
    limiter = Jexpresso.build_sphere_wetdry(inputs, Float64; verbose=false)

    h = [0.5hmin, 1.0, 2.0, 3.0]
    u = zeros(4,4)
    u[:,1] .= g .* h
    u[:,2] .= u[:,1] .* [0.4, 0.5, 4.0, 0.25]
    u[:,3] .= u[:,1] .* [0.3, 0.0, 0.0, 0.0]
    mass0 = sum(M .* u[:,1])

    Jexpresso.sphere_wetdry_limit!(u, limiter, mesh, metrics, 0.0)

    @test minimum(u[:,1]) >= g*hmin
    @test sum(M .* u[:,1]) ≈ mass0 atol=20eps(mass0)
    @test all(iszero, u[1,2:4])
    speed = [sqrt(sum(abs2, u[ip,2:4]))/u[ip,1] for ip in 1:4]
    @test maximum(speed) <= 2.0 + 10eps()
    @test speed[2] ≈ 0.5
    @test speed[4] ≈ 0.25
    @test limiter.corrected_nodes == 1
    @test limiter.capped_nodes == 1

    # Applying it to an already admissible state is mass-neutral and leaves the
    # state bitwise unchanged.
    before = copy(u)
    Jexpresso.sphere_wetdry_limit!(u, limiter, mesh, metrics, 1.0)
    @test u == before
end
