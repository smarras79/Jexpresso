function initialize(sd::NSD_2D, pt, mesh::St_mesh, inputs, output_dir::String, TFloat)
    q = define_q(sd, mesh.nelem, mesh.npoin, mesh.ngl, ["phi","phiu","phiv","phiw"],
                 TFloat, inputs[:backend]; neqs=4, qoutvars=["h","u","v","w"])
    h0 = inputs[:initial_layer_depth]
    q.qn[:,1] .= ATLANTIC_GPRIME*h0
    q.qe[:,1] .= ATLANTIC_GPRIME*h0
    q.qout[:,1] .= h0
    if get(inputs, :lrestart_sphere_vtk, false) == true
        read_sphere_shallow_water_vtk_restart!(q, mesh, inputs;
                                               output_dir=output_dir)
    end
    return q
end
