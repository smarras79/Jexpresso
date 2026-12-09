# Impermeable, free-slip reflective walls for conservative momentum.
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String,
                            qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    hu, hv = q[2], q[3]
    qn = hu * nx + hv * ny
    qbdy[1] = q[1]
    qbdy[2] = hu - qn * nx
    qbdy[3] = hv - qn * ny
    return nothing
end

function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String,
                            qbdy::AbstractArray, nx::AbstractFloat, ny::AbstractFloat,
                            qe, ::PERT)
    user_bc_dirichlet!(q, coords, t, tag, qbdy, nx, ny, qe, TOTAL())
end

function user_bc_neumann(q::AbstractArray, gradq::AbstractArray, coords,
                         t::AbstractFloat, tag::String, inputs)
    zeros(size(q, 2), 1)
end

function user_bc_neumann(q::AbstractArray, gradq::AbstractArray, coords,
                         t::AbstractFloat, inputs)
    zeros(size(q, 2), 1)
end

function user_bc_dirichlet_gpu(q, qe, coords, t, nx, ny, qbdy, lpert)
    T = eltype(q)
    qn = q[2] * nx + q[3] * ny
    return T(qbdy[1]), T(q[2] - qn * nx), T(q[3] - qn * ny)
end
