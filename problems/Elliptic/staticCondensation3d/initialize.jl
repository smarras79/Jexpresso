function initialize(SD::NSD_3D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)

    println(" # Initialize fields for the 3D Poisson static-condensation benchmark ........................ ")

    qvars = ["u"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))

    #
    # qe holds the exact solution u = sin(πx) sin(πy) sin(πz); qn starts from zero.
    #
    for ip = 1:mesh.npoin
        x = mesh.coords[1,ip]
        y = mesh.coords[2,ip]
        z = mesh.coords[3,ip]
        q.qn[ip,1] = 0.0
        q.qe[ip,1] = sin(π*x)*sin(π*y)*sin(π*z)
    end

    println(" # Initialize fields for the 3D Poisson static-condensation benchmark ........................ DONE ")

    return q
end
