#---------------------------------------------------------------------------------
# Boundary conditions of the TUNNEL for the immersed-boundary Mach-3 cylinder.
#
# The `tag` argument is the gmsh physical-curve name of the edge, as declared
# in cartesian_tunnel.geo:
#
#   "inflow"          x = 0        supersonic inflow: the whole state is the
#                                  free stream
#   "outflow"         x = 3        supersonic outflow: nothing is imposed
#                                  (qbdy keeps its sentinel)
#   "top", "bottom"   y = ±1       free slip: the wall-normal momentum is
#                                  removed, ρ and ρE are left alone
#
# The CYLINDER is not a mesh boundary and has no tag: its wall condition is
# applied by the immersed boundary (:libm, :ibm_geometry in user_inputs.jl;
# src/kernel/boundaryconditions/immersed_boundary.jl), not here.
#---------------------------------------------------------------------------------

function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String,
                            qbdy::AbstractArray, nx, ny, qe, ::TOTAL)

    if tag == "inflow"
        ρ∞, u∞, v∞, p∞, ρE∞ = shock_circle_ibm_freestream()
        qbdy[1] = ρ∞
        qbdy[2] = ρ∞*u∞
        qbdy[3] = ρ∞*v∞
        qbdy[4] = ρE∞

    elseif tag == "outflow"
        # Supersonic outflow: impose nothing.

    else
        # "top"/"bottom": free slip.
        qnl     = nx*q[2] + ny*q[3]
        qbdy[2] = q[2] - qnl*nx
        qbdy[3] = q[3] - qnl*ny
    end

    return nothing
end

function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String,
                            qbdy::AbstractArray, nx::AbstractFloat, ny::AbstractFloat,
                            qe, ::PERT)
    # This case runs in TOTAL(); the PERT() method completes the dispatch
    # with free slip on the total momentum.
    qnl     = nx*(q[2] + qe[2]) + ny*(q[3] + qe[3])
    qbdy[2] = (q[2] + qe[2] - qnl*nx) - qe[2]
    qbdy[3] = (q[3] + qe[3] - qnl*ny) - qe[3]

end

function user_bc_neumann(q::AbstractArray, gradq::AbstractArray, coords,
                         t::AbstractFloat, tag::String, inputs)
    flux = zeros(size(q,2),1)
    return flux
end

function user_bc_neumann(q::AbstractArray, gradq::AbstractArray, coords,
                         t::AbstractFloat, inputs)
    flux = zeros(size(q,2),1)
    return flux
end

function user_bc_dirichlet_gpu(q, qe, coords, t, nx, ny, qbdy, lpert)
    T = eltype(q)
    qnl = nx*q[2] + ny*q[3]
    u   = q[2] - qnl*nx
    v   = q[3] - qnl*ny
    return T(qbdy[1]), T(u), T(v), T(qbdy[4])
end
