function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)

    println(" # Initialize fields for the 2D Poisson static-condensation benchmark ........................ ")

    qvars = ["u"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))

    #
    # qe holds the exact solution u = sin(πx) sin(πy); qn starts from zero.
    #
    for ip = 1:mesh.npoin
        x = mesh.coords[1,ip]
        y = mesh.coords[2,ip]
        q.qn[ip,1] = 0.0
        q.qe[ip,1] = sin(π*x)*sin(π*y)
    end

    println(" # Initialize fields for the 2D Poisson static-condensation benchmark ........................ DONE ")

    return q
end
