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

@testset "spherical conservative element limiter" begin
    # Two 3x3-node elements sharing an edge (15 nodes), unit Jacobian.
    g = 0.015; hmin = 1.0e-3; ngl = 3
    ω = [1/3, 4/3, 1/3]
    connijk = zeros(Int, 2, ngl, ngl)
    for j in 1:ngl, i in 1:ngl
        connijk[1,i,j] = (j-1)*5 + i
        connijk[2,i,j] = (j-1)*5 + i + 2
    end
    Je = ones(2, ngl, ngl)
    M = zeros(15)
    for ie in 1:2, j in 1:ngl, i in 1:ngl
        M[connijk[ie,i,j]] += ω[i]*ω[j]
    end
    mesh = (npoin=15, nelem=2, ngl=ngl, connijk=connijk, gip2owner=zeros(Int, 15))
    metrics = (M=M, Minv=1 ./ M, ω=ω, Je=Je)
    sp = (acc=zeros(15, 4), dss=nothing)
    inputs = Dict{Symbol,Any}(:swe_limiter => "conservative", :swe_hmin => hmin,
                              :swe_limiter_froude => 2.0,
                              :swe_conserve_volume => true, :sphere_gravity => g)
    limiter = Jexpresso.build_sphere_wetdry(inputs, Float64; verbose=false)

    u = zeros(15, 5)
    u[:,1] .= g*10.0
    u[:,2] .= u[:,1] .* 0.1
    u[3,1]  = -g*0.5                 # a dry node on the shared edge
    u[10,1] = g*0.01                 # a thin film in element 2 ...
    u[10,3] = u[10,1]*50.0           # ... moving at 50 m/s
    before = copy(u)
    tot0 = [sum(M .* u[:,q]) for q in 1:4]

    Jexpresso.sphere_wetdry_limit!(u, limiter, mesh, metrics, 0.0, sp)

    @test minimum(u[:,1]) >= g*hmin
    for q in 1:4
        @test sum(M .* u[:,q]) ≈ tot0[q] atol=1e-13
    end
    @test limiter.limited_elems == 2
    @test limiter.failed_elems == 0
    @test limiter.corrected_nodes == 0          # the clip fallback had nothing to do
    speed = [sqrt(sum(abs2, u[ip,2:4]))/u[ip,1] for ip in 1:15]
    @test maximum(speed) <= 0.1 + 2*sqrt(g*10.0)
    @test all(iszero, u[:,5])

    # Applying it again still conserves and keeps the floor. (It may contract a
    # little more: the element means, and with them the velocity bounds, moved.)
    Jexpresso.sphere_wetdry_limit!(u, limiter, mesh, metrics, 1.0, sp)
    @test minimum(u[:,1]) >= g*hmin
    for q in 1:4
        @test sum(M .* u[:,q]) ≈ tot0[q] atol=1e-13
    end

    # An admissible state is left bitwise unchanged.
    u .= 0.0
    u[:,1] .= g .* range(5.0, 10.0; length=15)
    u[:,2] .= u[:,1] .* 0.1
    before = copy(u)
    n0 = limiter.limited_elems
    Jexpresso.sphere_wetdry_limit!(u, limiter, mesh, metrics, 2.0, sp)
    @test u == before
    @test limiter.limited_elems == n0
end
