#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/blastBalsaraSpicer1999: 64×64 elements, Δt = 8e-6 (the paper's run: 256×256, Δt = 2e-6).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse blastBalsaraSpicer1999
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "blastBalsaraSpicer1999", "user_inputs.jl"))

user_inputs() = blast_inputs(true)
