#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/astroJetWuShu2018: 20×60 elements on the half domain, Δt = 5e-7 (the paper's run: 80×240, Δt = 1.25e-7).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse astroJetWuShu2018
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "astroJetWuShu2018", "user_inputs.jl"))

user_inputs() = jet_inputs(true)
