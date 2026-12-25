# Run Jexpresso.run_case("CompEuler", "LESICP-imex").
# Leave one choice active, or set LESICP_PRESET in a batch job.
include("lesicp_inputs.jl")
const LESICP_CONFIG = let
    choices = (
        # "LESICP1",  # flat,       0 m/s,  64x64x60
          "LESICP2",  # flat,      10 m/s, 128x128x60
        # "LESICP3",  # 100 m ridge, 0 m/s, 64x64x60
        # "LESICP4",  # 100 m ridge, 10 m/s, 64x64x60
        # "LESICP5",  # 1 km ridge,  0 m/s, 64x64x60
        # "LESICP6",  # 1 km ridge, 10 m/s, 64x64x60 (64C)
    )
    length(choices) == 1 || error("Uncomment exactly one LESICP preset")
    lesicp_config(get(ENV, "LESICP_PRESET", only(choices)))
end

# For the archived runs set DBG_RESTART_VTK=true, DBG_RESTART_DIR and
# DBG_RESTART_IOUT (LESICP2: 3 at 6000 s, LESICP4: 9 at 8000 s).
user_inputs() = lesicp_inputs(LESICP_CONFIG)
