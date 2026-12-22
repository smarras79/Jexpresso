#
# Homogeneous Dirichlet data on the whole boundary.
#
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag, qbdy::AbstractArray,
                            nx, ny, nz,
                            xmin, xmax, ymin, ymax, zmin, zmax,
                            qe, ::TOTAL)

    qbdy[1] = 0.0

end
