#
# The shell shallow-water flux of SWsphere/user_flux.jl, q = [φ, φu, φv, φw],
# with the advecting velocity desingularized below a wet threshold (Kurganov &
# Petrova 2007, the _swe_uvel of the planar ReducedGravity cases):
#
#   u = √2 φ (φu) / √(φ⁴ + max(φ, φ_wet)⁴) ,   φ_wet = g' h_wet .
#
# It is φu/φ from h_wet up and goes to zero with φ below it. Where the layer
# outcrops, a film node holds almost no momentum, but φu/φ over a 1 mm film
# reaches 100 m/s there and that velocity advects the momentum of its
# neighbours. The mass flux φu and the pressure φ²/2 are unchanged, so mass is
# conserved as before. The same velocity is the one written to the output
# files (user_primitives.jl) and reported by the diagnostics
# (:swe_velocity_wet_depth in user_inputs.jl, which must hold the same h_wet).
#
const ATLANTIC_HWET   = 0.1                    # m
const ATLANTIC_PHIWET = 0.015*ATLANTIC_HWET    # g' h_wet, g' = ATLANTIC_GPRIME

@inline function _atlantic_uvel(φ, φu)
    φ4 = max(φ, ATLANTIC_PHIWET)
    return sqrt(2.0)*φ*φu/sqrt(φ^4 + φ4^4)
end

function user_flux!(F, G, H, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::TOTAL; neqs=4, ip=1)

    φ  = q[1]
    φu = q[2]
    φv = q[3]
    φw = q[4]

    u = _atlantic_uvel(φ, φu)
    v = _atlantic_uvel(φ, φv)
    w = _atlantic_uvel(φ, φw)
    p = 0.5*φ*φ

    F[1] = φu
    G[1] = φv
    H[1] = φw

    F[2] = φu*u + p
    G[2] = φu*v
    H[2] = φu*w

    F[3] = φv*u
    G[3] = φv*v + p
    H[3] = φv*w

    F[4] = φw*u
    G[4] = φw*v
    H[4] = φw*w + p
end

function user_flux!(F, G, H, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::PERT; neqs=4, ip=1)
    user_flux!(F, G, H, SD, q, qe, mesh, CL(), TOTAL(); neqs=neqs, ip=ip)
end
