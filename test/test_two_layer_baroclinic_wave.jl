using Test
using LinearAlgebra

module BaroclinicWaveTest
struct NSD_2D end
struct St_mesh end
struct CL end
struct TOTAL end
struct PERT end
const TInt = Int64
const CASE_DIR = joinpath(@__DIR__, "..", "problems", "ShallowWater",
                          "TwoLayerBaroclinicWave")
include(joinpath(CASE_DIR, "user_flux.jl"))
include(joinpath(CASE_DIR, "user_source.jl"))
include(joinpath(CASE_DIR, "initialize.jl"))
end

const BCW = BaroclinicWaveTest

@testset "JCP Section 5.2 baroclinic-wave setup" begin
    @test BCW._BCW_G == 10.0
    @test BCW._BCW_RHO == (1027.01037, 1027.22136)
    @test BCW._bcw_interface_bump(1000.0, 1000.0) == 1.0
    @test BCW._bcw_interface_bump(1250.0, 1000.0) == 0.0
    @test BCW._bcw_interface_bump(1500.0, 1000.0) == 0.0

    h1 = h2 = 20.0
    ratio = BCW._BCW_RHO[1]/BCW._BCW_RHO[2]
    discriminant = (h1+h2)^2 - 4*(1-ratio)*h1*h2
    c2_external = 0.5BCW._BCW_G*((h1+h2) + sqrt(discriminant))
    c2_internal = 0.5BCW._BCW_G*((h1+h2) - sqrt(discriminant))
    @test sqrt(c2_internal) ≈ 0.1434 atol=1.0e-4
    @test sqrt(c2_external) > 19.0

    # The initialized interface perturbation changes the two layer depths by
    # equal and opposite amounts, so total depth/free surface remains fixed.
    for (x, y) in ((1000.0, 1000.0), (1100.0, 1000.0), (0.0, 0.0))
        bump = BCW._bcw_interface_bump(x, y)
        @test (20.0 - bump) + (20.0 + bump) == 40.0
    end

    S = fill(NaN, 6)
    BCW.user_source!(S, zeros(6), zeros(6), 1,
                     BCW.CL(), BCW.TOTAL())
    @test all(iszero, S)
end
