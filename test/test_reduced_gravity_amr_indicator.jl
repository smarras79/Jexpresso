using Test

module IndicatorTest
struct NSD_2D end
struct St_mesh end
struct CL end
struct TOTAL end
struct PERT end
const TInt = Int64
const refine_flag = 1
const coarsen_flag = -1
const nothing_flag = 0
include(joinpath(@__DIR__, "..", "problems", "ShallowWater", "ReducedGravity", "user_flux.jl"))
include(joinpath(@__DIR__, "..", "problems", "ShallowWater", "ReducedGravity_working_amr", "initialize.jl"))
end

@testset "AMR speed indicator" begin
    q = [150.0 0.0 0.0; 150.0 60.1 0.0; 150.0 30.0 0.0; 0.001 0.0 0.0]
    conn = reshape(1:4, 4, 1, 1)
    flags = zeros(Int, 4)
    function mark!(levels)
        IndicatorTest.user_get_adapt_flags!(flags, Dict(), levels, q, q,
            nothing, nothing, nothing, nothing, nothing, nothing, nothing,
            nothing, nothing, nothing, nothing, nothing, conn, 4, 1, nothing, 1)
    end
    mark!([0, 0, 1, 1])
    @test flags == [0, 1, 0, -1]
    mark!([0, 1, 0, 0])
    @test flags == [0, 0, 0, 0]
end
