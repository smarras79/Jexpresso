function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)

    println(" # Initialize fields for the 2D parametric heat equation ........................ ")

    # The benchmark sets its own initial condition (user_pp_solution in user_source.jl).
    qvars = ["u"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))

    println(" # Initialize fields for the 2D parametric heat equation ........................ DONE ")

    return q
end
