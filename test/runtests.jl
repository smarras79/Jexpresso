#==============================================================================
 test/runtests.jl — entry point of `Pkg.test()` and of the CI workflow.

 Every case listed in test/ci_cases.jl is run with CI_MODE=true and its HDF5
 output is compared against the reference solution committed in
 test/CI-ref/. Adding a test to this suite means adding one line to
 test/ci_cases.jl. The full suite also runs AMR and MPI tests.

 Run the whole suite locally with

     julia --project=. -e 'using Pkg; Pkg.test()'

 or a single case with

     julia --project=. test/runtests.jl CompEuler/theta

 Add --vtk to also check the VTK writer for the selected cases:

     julia --project=. test/runtests.jl --vtk CompEuler/theta

 (that runs each case a second time writing VTK instead of HDF5, and checks
 the writer produced non-empty files — see test/CIdescription.md).
==============================================================================#
module JexpressoRunTests

using Test

include(joinpath(@__DIR__, "ci_compare.jl"))
using .CICompare
using .CICompare.CICases

# --vtk forces the VTK writer check for every selected case, whatever the
# registry says; without it, only cases with `vtk_smoke = true` get it.
const FORCE_VTK = "--vtk" in ARGS
const SELECTION = let names = filter(a -> !startswith(a, "-"), ARGS)
    isempty(names) ? "all" : join(names, ",")
end
const CASES = select_cases(SELECTION)

# The orphan-reference check (a case with a committed reference that is not in
# CI_CASES, and so is never run) is a statement about the whole registry, not
# about the selection — so it belongs to a full-suite run, which is what CI
# does. A developer narrowing to one case is not asking to be stopped by an
# unrelated one.
const FULL_SUITE = length(CASES) == length(CI_CASES)
problems = validate(cases = CASES, orphans = FULL_SUITE)
isempty(problems) || error("test/ci_cases.jl is inconsistent with the " *
                           "repository:\n  " * join(problems, "\n  "))

# `verbose = true` at each level, because Julia prints a nested testset only
# when it fails. A green suite therefore collapsed to a single
#
#     Jexpresso CI suite |   15     15  9m35.6s
#
# which says how many assertions passed but not WHICH cases ran — the one
# question worth asking of a suite whose whole history is cases that silently
# were not running. The per-case rows also carry per-case times, so a case
# that has quietly grown to dominate the suite is visible.
@testset verbose = true "Jexpresso CI suite" begin
    FULL_SUITE && include("ci_amr.jl")
    if isempty(CASES)
        @warn "no CI cases selected — nothing to test"
    end
    for c in CASES
        @testset verbose = true "$(case_name(c))" begin
            run_ci_case(c)
            compare_case(c)
            (FORCE_VTK || c.vtk_smoke) && vtk_smoke_case(c)
        end
    end
end

# This physics regression measures a Gaussian wave's propagation speed rather
# than comparing output fields to a stored reference. Run it in a fresh Julia
# process because problem callbacks are included into Jexpresso's module.
@testset verbose = true "ShallowWater/SWE_Hierarchy_1 wave speed" begin
    script = joinpath(@__DIR__, "test_swe_hierarchy1_wave_speed.jl")
    project = CICases.project_root()
    cmd = Cmd(`$(Base.julia_cmd()) --project=$project $script`; dir=project)
    @test success(pipeline(cmd; stdout=stdout, stderr=stderr))
end

end # module JexpressoRunTests
