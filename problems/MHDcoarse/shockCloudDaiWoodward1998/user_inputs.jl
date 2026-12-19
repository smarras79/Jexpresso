#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/shockCloudDaiWoodward1998: 64×48 elements, Δt = 2e-5 (the paper's run: 128×96, Δt = 1e-5).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse shockCloudDaiWoodward1998
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "shockCloudDaiWoodward1998", "user_inputs.jl"))

user_inputs() = sc_letters_inputs(true)
