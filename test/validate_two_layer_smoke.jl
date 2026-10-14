# Quantitative checks for the end-to-end quick run documented in
# problems/ShallowWater/TwoLayerReducedGravity/README.md.
#
# Run the case first, then:
#   julia --project=. test/validate_two_layer_smoke.jl
using Test
using HDF5
using Statistics

const OUT = isempty(ARGS) ?
    joinpath(@__DIR__, "..", "output", "ShallowWater",
             "TwoLayerReducedGravity", "output") : abspath(first(ARGS))

readfield(i, name="q") = h5read(joinpath(OUT, "var_$(i)_0.h5"), name)

@testset "two-layer end-to-end double-gyre smoke output" begin
    @test isdir(OUT)
    @test h5read(joinpath(OUT, "t.h5"), "time") ≈ 200.0

    fields = [readfield(i) for i in 1:6]
    refs = [readfield(i, "qe") for i in 1:6]
    @test all(q -> all(isfinite, q), fields)
    @test minimum(fields[1]) > 0.0
    @test minimum(fields[4]) > 0.0

    # Both continuity equations remain conservative to the accuracy visible
    # in an unweighted nodal mean on this symmetric structured grid.
    @test abs(mean(fields[1] - refs[1])) < 1e-8
    @test abs(mean(fields[4] - refs[4])) < 1e-8

    # At 200 s the upper-layer zonal momentum remains close to the imposed
    # cosine wind acceleration tau/rho_1 integrated over time. A one-percent
    # allowance includes the already-active Coriolis and pressure coupling.
    rho1 = 1027.01037
    expected_peak = 0.1/rho1*200.0
    @test maximum(fields[2]) ≈ expected_peak rtol=1e-2
    @test -minimum(fields[2]) ≈ expected_peak rtol=1e-2

    # The lower layer is dynamically active: pressure coupling must move it,
    # while surface wind is not applied to it directly.
    @test maximum(abs, fields[5]) > 1e-3
    @test maximum(abs, fields[5]) < maximum(abs, fields[2])
end
