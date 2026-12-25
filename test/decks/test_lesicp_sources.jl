using Test
using Jexpresso: CL, TOTAL

@testset "LESICP$i sponge and wind forcing" for i in (1, 2, 4, 5, 6)
    deck = Module(Symbol("LESICP", i))
    Core.eval(deck, :(using Jexpresso: CL, TOTAL, PhysicalConst))
    Core.eval(deck, :(const inputs = Dict{Symbol,Any}(:lsponge => false, :zsponge => 3000.0)))
    Base.include(deck, joinpath(@__DIR__, "..", "..", "problems", "CompEuler", "LESICP$i", "user_source.jl"))

    q = [1.0, 2.0, 3.0, 0.0, 301.0]
    qe = [1.0, 0.0, 0.0, 0.0, 300.0]
    source(z) = Base.invokelatest(deck.user_source!, zeros(5), q, qe, 1, CL(), TOTAL(); z, zmax=5000.0)
    wind = source(4000.0)
    ugeo = i in (1, 5) ? 0.0 : 10.0
    @test wind[2:3] ≈ 1e-4 .* [3.0, ugeo - 2.0]
    @test wind[5] == 0.0

    deck.inputs[:lsponge] = true
    @test source(2000.0) ≈ wind
    @test source(4000.0)[5] < 0.0
end
