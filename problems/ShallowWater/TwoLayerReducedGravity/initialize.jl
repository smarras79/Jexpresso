function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars = ["h1", "h1u1", "h1v1", "h2", "h2u2", "h2v2"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat,
                 inputs[:backend]; neqs=length(qvars), qoutvars=copy(qvars))

    # The 150 m active upper layer is the Choi et al. reduced-gravity
    # double-gyre setup.  A 3850 m lower layer makes the internal mode close
    # to its deep, motionless-layer limit while retaining both layer momenta.
    hrest = (150.0, 3850.0)
    if inputs[:backend] == CPU()
        for ip in 1:mesh.npoin
            for k in 1:_ML_NLAYERS
                ih, ix, iy = _ml_hidx(k), _ml_xidx(k), _ml_yidx(k)
                q.qn[ip, ih] = hrest[k]
                q.qn[ip, ix] = 0.0
                q.qn[ip, iy] = 0.0
                q.qe[ip, ih] = hrest[k]
                q.qe[ip, ix] = 0.0
                q.qe[ip, iy] = 0.0
            end
        end
    end
    return q
end
