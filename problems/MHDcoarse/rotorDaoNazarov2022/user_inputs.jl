#---------------------------------------------------------------------------------
# The coarse version of problems/MHD/rotorDaoNazarov2022: 64×64 elements, Δt = 2.5e-4 (the paper's run: 256×256, Δt = 6.25e-5).
# Everything else is that case's deck; see its README.md.
#   julia --project=. src/Jexpresso.jl MHDcoarse rotorDaoNazarov2022
#---------------------------------------------------------------------------------
include(joinpath(@__DIR__, "..", "..", "MHD", "rotorDaoNazarov2022", "user_inputs.jl"))

user_inputs() = rotor_inputs(true)
