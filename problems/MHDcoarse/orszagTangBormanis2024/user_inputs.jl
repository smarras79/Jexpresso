#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/orszagTangBormanis2024: 32×32 elements, Δt = 4e-4 (the paper's run: 128×128, Δt = 1e-4).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse orszagTangBormanis2024
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "orszagTangBormanis2024", "user_inputs.jl"))

user_inputs() = ot_inputs(true)
