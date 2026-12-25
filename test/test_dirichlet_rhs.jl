# Run with julia --project=. test/test_dirichlet_rhs.jl
using Test
include("ci_compare.jl")
using .CICompare

@testset "Dirichlet value after a full Runge-Kutta update" begin
    c = only(CICompare.CICases.select_cases("AdvDiff/1d_radiation"))
    run_ci_case(c)
    output = CICompare.CICases.output_dir(c)
    q = CICompare.read_h5(joinpath(output, "var_1_0.h5"))["q"]

    # The left endpoint is fixed while the radiating end cools.
    @test first(q) ≈ 2.0 atol=1e-12 rtol=0
    @test minimum(q) < 2.0
end
