include(joinpath(@__DIR__, "..", "NorthAtlanticTsunami", "basin_inputs.jl"))

function user_inputs()
    # The standard deck remains the daily-output 30-day spin-up.
    days = parse(Int, get(ENV, "NORTH_ATLANTIC_DAYS", "30"))
    output_days = parse(Int, get(ENV, "NORTH_ATLANTIC_OUTPUT_DAYS", "1"))
    days > 0 && output_days > 0 && rem(days, output_days) == 0 ||
        error("Output interval must divide the positive run length in model days")
    dt = parse(Float64, get(ENV, "NORTH_ATLANTIC_DT", "600"))
    isfinite(dt) && dt > 0 || error("Timestep must be finite and positive")
    h0 = parse(Float64, get(ENV, "NORTH_ATLANTIC_H0", "150"))
    isfinite(h0) && h0 > 0 || error("Initial active-layer thickness must be finite and positive")
    inputs = north_atlantic_inputs()
    merge!(inputs, Dict(
        :case => "north_atlantic_reduced_gravity",
        :initial_layer_depth => h0,
        :nop => 4, :tend => days*86400.0, :ndiagnostics_outputs => days ÷ output_days,
        :max_steps => max(500_000, ceil(Int, days*86400/dt)),
        :lmin_h_diagnostic => true, :sphere_gravity => ATLANTIC_GPRIME,
        :lcfl_dt => false, :Δt => dt, :μ => 300.0,
    ))
    return inputs
end
