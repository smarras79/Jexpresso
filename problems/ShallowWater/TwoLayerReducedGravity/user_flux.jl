# Unsplit hydrostatic multilayer shallow-water equations.
#
# Layers are ordered from top to bottom and each uses one contiguous block
#     [h_k, h_k*u_k, h_k*v_k].
# The h-NUMO mass variables phi_k=rho_k*h_k are equivalent to these depth
# variables because every layer density is constant.  Keeping h_k prognostic
# makes this case compatible with Jexpresso's shallow-water infrastructure.

const _ML_NLAYERS = 2
const _ML_G = 9.81
const _ML_RHO = (998.4709480122324, 1000.0)
const _ML_H_WET = 1.0e-3

@inline _ml_hidx(k) = 3k - 2
@inline _ml_xidx(k) = 3k - 1
@inline _ml_yidx(k) = 3k

@inline function _ml_velocity(h, momentum)
    hc = max(h, zero(h))
    h4 = max(hc, oftype(hc, _ML_H_WET))
    return sqrt(oftype(hc, 2)) * hc * momentum / sqrt(hc^4 + h4^4)
end

function user_flux!(F, G, ::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::TOTAL; neqs=3*_ML_NLAYERS, ip=1)
    @inbounds for k in 1:_ML_NLAYERS
        ih = _ml_hidx(k)
        ix = _ml_xidx(k)
        iy = _ml_yidx(k)
        h = max(q[ih], zero(q[ih]))
        he = qe[ih]
        u = _ml_velocity(h, q[ix])
        v = _ml_velocity(h, q[iy])

        # The self-pressure term is conservative. Cross-layer hydrostatic
        # pressure products h_k*grad(h_l) are added by
        # user_gradient_source! in user_source.jl.
        p = oftype(h, 0.5*_ML_G) * (h*h - he*he)

        F[ih] = h*u
        F[ix] = h*u*u + p
        F[iy] = h*u*v

        G[ih] = h*v
        G[ix] = h*v*u
        G[iy] = h*v*v + p
    end
    return nothing
end

function user_flux!(F, G, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::PERT; neqs=3*_ML_NLAYERS, ip=1)
    user_flux!(F, G, SD, q, qe, mesh, CL(), TOTAL(); neqs=neqs, ip=ip)
end

function user_flux_gpu(q, qe, PhysConst, lpert)
    error("TwoLayerReducedGravity currently supports the CPU backend only")
end
