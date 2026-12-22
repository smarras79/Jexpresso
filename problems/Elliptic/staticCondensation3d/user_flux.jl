#
# Not used by the Lx = RHS benchmark; present because every case defines it.
#
function user_flux!(F, G, H,
                    q,
                    qe,
                    mesh::St_mesh,
                    ::CL, ::TOTAL; neqs=1, ip=1)
    F[1] = 0.0
    G[1] = 0.0
    H[1] = 0.0
end
