#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/shockCloudMach15DaiWoodward1998: 48×32 elements, Δt = 4e-5 (the full run: 96×64, Δt = 2e-5).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse shockCloudMach15DaiWoodward1998
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "shockCloudMach15DaiWoodward1998", "user_inputs.jl"))

user_inputs() = sc_cloud_inputs(true)
