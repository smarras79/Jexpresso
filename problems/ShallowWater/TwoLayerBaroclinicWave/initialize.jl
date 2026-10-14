@inline function _bcw_interface_bump(x, y)
    r = hypot(x - 1000.0, y - 1000.0)
    return r < 250.0 ? 0.5*(1.0 + cospi(r/250.0)) : 0.0
end

function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars = ["h1", "h1u1", "h1v1", "h2", "h2u2", "h2v2"]
    qoutvars = copy(qvars)
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat,
                 inputs[:backend]; neqs=length(qvars), qoutvars=qoutvars)

    # Paper notation: z0=0, z1=-20+bump, z2=-40 m. Therefore
    # h1=20-bump and h2=20+bump, with an exactly flat free surface.
    if inputs[:backend] == CPU()
        for ip in 1:mesh.npoin
            bump = _bcw_interface_bump(mesh.coords[1, ip], mesh.coords[2, ip])
            q.qn[ip, 1] = 20.0 - bump
            q.qn[ip, 2] = 0.0
            q.qn[ip, 3] = 0.0
            q.qn[ip, 4] = 20.0 + bump
            q.qn[ip, 5] = 0.0
            q.qn[ip, 6] = 0.0
            q.qe[ip, 1] = 20.0
            q.qe[ip, 2] = 0.0
            q.qe[ip, 3] = 0.0
            q.qe[ip, 4] = 20.0
            q.qe[ip, 5] = 0.0
            q.qe[ip, 6] = 0.0
        end
    end
    return q
end
