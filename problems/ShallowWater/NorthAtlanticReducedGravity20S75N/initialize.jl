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

function user_sphere_adapt_flags!(flags, mesh, q, inputs, t)
    threshold = ATLANTIC_GPRIME * inputs[:amr_depth_range]
    threshold > 0 || error(":amr_depth_range must be positive")
    floor_level = inputs[:linitial_refine] ? inputs[:init_refine_lvl] : 0
    for e in eachindex(flags)
        lo, hi = extrema(view(q.qn, view(mesh.connijk,e,:,:,1), 1))
        if hi - lo > threshold && mesh.ad_lvl[e] < inputs[:amr_max_level]
            flags[e] = refine_flag
        elseif hi - lo < threshold/4 && mesh.ad_lvl[e] > floor_level
            flags[e] = coarsen_flag
        end
    end
end
