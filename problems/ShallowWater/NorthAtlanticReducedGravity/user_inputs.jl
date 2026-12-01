include(joinpath(@__DIR__, "..", "NorthAtlanticTsunami", "basin_inputs.jl"))

function user_inputs()
    inputs = north_atlantic_inputs()
    merge!(inputs, Dict(
        :case => "north_atlantic_reduced_gravity",
        :nop => 4, :tend => 30*86400.0, :ndiagnostics_outputs => 30,
        :lcfl_dt => false, :Δt => 600.0, :μ => 300.0,
    ))
    return inputs
end
