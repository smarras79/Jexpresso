#
# Homogeneous Dirichlet data on the whole boundary.
#
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)

    qbdy[1] = 0.0

end
