#
# Not used by the parametric parabolic benchmark; present because every case defines it.
#
function user_flux!(F, G, SD::NSD_2D,
                    q,
                    qe,
                    mesh::St_mesh,
                    ::CL, ::TOTAL; neqs=1, ip=1)
    F[1] = 0.0
    G[1] = 0.0
end
