#---------------------------------------------------------------------------------
# Mach-3 flow past a cylinder, immersed-boundary version of
# CompEuler/shock_circle.
#
# The grid is the whole tunnel [0,3] x [-1,1]; the cylinder (centre (1, 0),
# radius 0.2) is the region where the signed distance of :ibm_geometry is
# negative. Free stream as in shock_circle and ffs_step (Loci/STREAM "2D
# Supersonic Forward Step" conditions):
#
#     p = 101325 Pa,  T = 293 K,  M = 3  (|u| ≈ 1029 m/s),  v = 0.
#
# Total energy is the prognostic energy variable: ρθ is not conserved across
# a shock.
#---------------------------------------------------------------------------------

#
# Free-stream state, shared by initialize() and by the supersonic-inflow
# boundary condition in user_bc.jl. Returns (ρ, u, v, p, ρE) in SI units.
#
function shock_circle_ibm_freestream()

    PhysConst = PhysicalConst{Float64}()

    M∞ = 3.0                    # inflow Mach number
    p∞ = 101325.0               # Pa
    T∞ = 293.0                  # K

    ρ∞ = p∞/(PhysConst.Rair*T∞)          # kg/m³
    c∞ = sqrt(PhysConst.γ*p∞/ρ∞)         # m/s
    u∞ = M∞*c∞
    v∞ = 0.0

    ρE∞ = p∞/PhysConst.γm1 + 0.5*ρ∞*(u∞*u∞ + v∞*v∞)

    return ρ∞, u∞, v∞, p∞, ρE∞
end


function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)

    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    if rank == 0
        println(" Initialize fields for 2D CompEuler (shock_circle_ibm: Mach-3 cylinder, immersed boundary) ... ")
    end

    #---------------------------------------------------------------------------------
    # Solution variables: the length of qvars defines neqs; qoutvars can hold
    # at most neqs+1 entries.
    #---------------------------------------------------------------------------------
    qvars    = ["ρ", "ρu", "ρv", "ρE"]
    qoutvars = ["ρ", "u", "v", "p", "T"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs=length(qvars), qoutvars=qoutvars)
    #---------------------------------------------------------------------------------

    ρ∞, u∞, v∞, p∞, ρE∞ = shock_circle_ibm_freestream()

    if rank == 0
        M∞ = sqrt(u∞*u∞ + v∞*v∞)/sqrt(PhysicalConst{Float64}().γ*p∞/ρ∞)
        @printf("    free stream: ρ = %.5f kg/m³, u = %.2f m/s, p = %.1f Pa, M = %.3f\n",
                ρ∞, u∞, p∞, M∞)
    end

    #
    # Free stream in the fluid. Inside the body (signed distance ≤ 0) the gas
    # is at rest at the free-stream density and pressure: the immersed
    # boundary would remove that momentum at the first RHS evaluation anyway,
    # and starting from rest keeps the initial state consistent with it.
    # With :libm => false the body is absent and every node is free stream.
    #
    libm = get(inputs, :libm, false) == true
    ρE0  = p∞/PhysicalConst{Float64}().γm1

    for ip = 1:mesh.npoin
        insolid = false
        if libm
            φ, _, _ = ibm_signed_distance(inputs[:ibm_geometry],
                                            mesh.coords[1,ip], mesh.coords[2,ip])
            insolid = φ <= 0
        end

        if insolid
            q.qn[ip,1]   = ρ∞
            q.qn[ip,2]   = 0.0
            q.qn[ip,3]   = 0.0
            q.qn[ip,4]   = ρE0
        else
            q.qn[ip,1]   = ρ∞
            q.qn[ip,2]   = ρ∞*u∞
            q.qn[ip,3]   = ρ∞*v∞
            q.qn[ip,4]   = ρE∞
        end
        q.qn[ip,end] = p∞

        # Reference state = the free stream (read by the PERT() branches and
        # the perturbation output; this case runs in TOTAL()).
        q.qe[ip,1]   = ρ∞
        q.qe[ip,2]   = ρ∞*u∞
        q.qe[ip,3]   = ρ∞*v∞
        q.qe[ip,4]   = ρE∞
        q.qe[ip,end] = p∞
    end

    if rank == 0
        println(" Initialize fields for 2D CompEuler (shock_circle_ibm: Mach-3 cylinder, immersed boundary) ... DONE ")
    end

    return q
end
