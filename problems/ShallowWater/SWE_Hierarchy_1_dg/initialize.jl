const _SWE_H1_H0 = 1000.0
const _SWE_H1_AMPLITUDE = 1.0
const _SWE_H1_SIGMA = 3000.0
const _SWE_H1_DOMAIN_LENGTH = 40000.0

function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs,
                    OUTPUT_DIR::String, TFloat)
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    rank == 0 && println(" Initialize SWE_Hierarchy_1 Gaussian wave ...")

    qvars = ["h", "hu", "hv"]
    qoutvars = copy(qvars)
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat,
                 inputs[:backend]; neqs=3, qoutvars=qoutvars)

    if inputs[:backend] == CPU()
        x0 = 0.5 * _SWE_H1_DOMAIN_LENGTH
        y0 = x0
        σ2 = _SWE_H1_SIGMA^2
        for ip in 1:mesh.npoin
            x = mesh.coords[1, ip]
            y = mesh.coords[2, ip]
            r2 = (x - x0)^2 + (y - y0)^2
            h = _SWE_H1_H0 + _SWE_H1_AMPLITUDE * exp(-r2 / (2σ2))
            q.qn[ip, 1] = h
            q.qn[ip, 2] = 0.0
            q.qn[ip, 3] = 0.0
        end
        copyto!(q.qe, q.qn)
    else
        error("SWE_Hierarchy_1 currently supports the CPU backend only.")
    end

    rank == 0 && println(" Initialize SWE_Hierarchy_1 Gaussian wave ... DONE")
    return q
end
