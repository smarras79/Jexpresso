#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/fluxEmergenceSon2025DSGS: 80×35 elements, Δt = 1e-2 (the paper's run: 160×70, Δt = 5e-3).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse fluxEmergenceSon2025DSGS
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "fluxEmergenceSon2025DSGS", "user_inputs.jl"))

user_inputs() = fe_dsgs_inputs(true)
