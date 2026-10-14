# Unsplit two-layer shallow-water equations for the JCP 545 (2026), Section
# 5.2 baroclinic-wave benchmark. Layers are ordered top to bottom as
# [h_k, h_k*u_k, h_k*v_k].

const _BCW_NLAYERS = 2
const _BCW_G = 10.0
const _BCW_RHO = (1027.01037, 1027.22136)
const _BCW_H_WET = 1.0e-6

@inline _bcw_hidx(k) = 3k - 2
@inline _bcw_xidx(k) = 3k - 1
@inline _bcw_yidx(k) = 3k

@inline function _bcw_velocity(h, momentum)
    hc = max(h, zero(h))
    h4 = max(hc, oftype(hc, _BCW_H_WET))
    return sqrt(oftype(hc, 2)) * hc * momentum / sqrt(hc^4 + h4^4)
end

function user_flux!(F, G, ::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::TOTAL; neqs=3*_BCW_NLAYERS, ip=1)
    @inbounds for k in 1:_BCW_NLAYERS
        ih, ix, iy = _bcw_hidx(k), _bcw_xidx(k), _bcw_yidx(k)
        h = max(q[ih], zero(q[ih]))
        he = qe[ih]
        u = _bcw_velocity(h, q[ix])
        v = _bcw_velocity(h, q[iy])
        p = oftype(h, 0.5*_BCW_G) * (h*h - he*he)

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
                    mesh::St_mesh, ::CL, ::PERT; neqs=3*_BCW_NLAYERS, ip=1)
    user_flux!(F, G, SD, q, qe, mesh, CL(), TOTAL(); neqs=neqs, ip=ip)
end

function user_flux_gpu(q, qe, PhysConst, lpert)
    error("TwoLayerBaroclinicWave currently supports the CPU backend only")
end
