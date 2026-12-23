include("../../../../problems/CompEuler/LESICP-imex/lesicp_inputs.jl")

# Five IMEX steps on a flat MOST mesh, independent of batch-job overrides.
const LESICP_CONFIG = lesicp_config("LESICP2", Dict{String,String}())

function user_inputs()
    inputs = lesicp_inputs(LESICP_CONFIG)
    delete!(inputs, :les_projection)
    delete!(inputs, :statistics_time)
    merge!(inputs, Dict(
        :lread_gmsh => true,
        :gmsh_filename => "./test/CI-runs/CompEuler/LESICP-imex-coarse/LESICP_10x1x60_6400mX1600mX5000m.msh",
        :first_zelement_size => 40.0,
        :lesicp_seed => 1234,
        :tend => 1.0,
        :diagnostics_at_times => (1.0,),
        :lwrite_initial => false,
        :lstep_heartbeat => false,
        :outformat => "hdf5",
        :output_dir => "none",
    ))
    return inputs
end
