# Local and gradient-dependent sources for the unsplit multilayer system.

const _ML_F0 = 8.37e-5
const _ML_BETA = 1.8e-11
const _ML_TAU0 = 0.03
const _ML_BOTTOM_DRAG = 1.0e-8
const _ML_DRY_RATE = 0.25 / 1200

@inline function _ml_coriolis(y, ymin, ymax)
    return _ML_F0 + _ML_BETA*(y - 0.5*(ymin + ymax))
end

@inline function _ml_wind(y, ymin, ymax)
    Ly = ymax - ymin
    Ly > 0 || throw(ArgumentError("invalid y bounds: [$ymin, $ymax]"))
    yn = (y - ymin)/Ly
    return -_ML_TAU0*cospi(2*yn), 0.0
end

@inline function _ml_wind_fraction(h)
    hdry = oftype(h, _ML_H_WET)
    hfull = oftype(h, 2*_ML_H_WET)
    return clamp((h - hdry)/(hfull - hdry), zero(h), one(h))
end

function user_source!(S, q, qe, npoin::TInt, ::CL, ::TOTAL;
                      neqs=3*_ML_NLAYERS, x=0.0, y=0.0,
                      ymin=0.0, ymax=0.0, xmin=0.0, xmax=0.0)
    fill!(S, zero(eltype(S)))
    f = _ml_coriolis(y, ymin, ymax)

    @inbounds for k in 1:_ML_NLAYERS
        ih, ix, iy = _ml_hidx(k), _ml_xidx(k), _ml_yidx(k)
        h, mx, my = q[ih], q[ix], q[iy]
        S[ix] += f*my
        S[iy] -= f*mx
        dry = one(h) - _ml_wind_fraction(h)
        S[ix] -= dry*_ML_DRY_RATE*mx
        S[iy] -= dry*_ML_DRY_RATE*my
    end

    # Surface stress acts only on the upper layer.
    tau_x, tau_y = _ml_wind(y, ymin, ymax)
    wet_top = _ml_wind_fraction(q[_ml_hidx(1)])
    S[_ml_xidx(1)] += wet_top*tau_x/_ML_RHO[1]
    S[_ml_yidx(1)] += wet_top*tau_y/_ML_RHO[1]

    # Seabed drag acts only on the bottom layer. Interfacial drag is zero in
    # this first unsplit implementation.
    S[_ml_xidx(_ML_NLAYERS)] -= _ML_BOTTOM_DRAG*q[_ml_xidx(_ML_NLAYERS)]
    S[_ml_yidx(_ML_NLAYERS)] -= _ML_BOTTOM_DRAG*q[_ml_yidx(_ML_NLAYERS)]
    return nothing
end

function user_source!(S, q, qe, npoin::Int64, ::CL, ::PERT; kwargs...)
    user_source!(S, q, qe, npoin, CL(), TOTAL(); kwargs...)
end

"""
    user_gradient_source!(S, uaux, qe, connijk, iel, dpsi,
                          dxidx, dxidy, detadx, detady, solution_type)

Add the nonconservative hydrostatic coupling

    -g h_k grad(B_k - B_ke),
    B_k = sum(i<k, rho_i/rho_k h_i) + sum(i>k, h_i)

for a flat bottom and constant reference depths.  Written as loops over layers
so extending the state from two to N layers only changes `_ML_NLAYERS` and
`_ML_RHO` (plus the initialization/input arrays).
"""
function user_gradient_source!(S, uaux, qe, connijk, iel, dpsi,
                               dxidx, dxidy, detadx, detady, ::TOTAL)
    ngl = size(S, 1)
    @inbounds for j in 1:ngl, i in 1:ngl
        ip = connijk[iel, i, j]
        for k in 1:_ML_NLAYERS
            dB_dxi = zero(eltype(S))
            dB_deta = zero(eltype(S))

            for layer in 1:_ML_NLAYERS
                layer == k && continue
                coefficient = layer < k ? _ML_RHO[layer]/_ML_RHO[k] : 1.0
                ih = _ml_hidx(layer)
                for n in 1:ngl
                    ip_xi = connijk[iel, n, j]
                    ip_eta = connijk[iel, i, n]
                    dB_dxi += coefficient*dpsi[n, i]*(uaux[ip_xi, ih] - qe[ip_xi, ih])
                    dB_deta += coefficient*dpsi[n, j]*(uaux[ip_eta, ih] - qe[ip_eta, ih])
                end
            end

            dBdx = dB_dxi*dxidx[iel, i, j] + dB_deta*detadx[iel, i, j]
            dBdy = dB_dxi*dxidy[iel, i, j] + dB_deta*detady[iel, i, j]
            h = max(uaux[ip, _ml_hidx(k)], zero(eltype(S)))
            S[i, j, _ml_xidx(k)] -= _ML_G*h*dBdx
            S[i, j, _ml_yidx(k)] -= _ML_G*h*dBdy
        end
    end
    return nothing
end

function user_gradient_source!(S, uaux, qe, connijk, iel, dpsi,
                               dxidx, dxidy, detadx, detady, ::PERT)
    user_gradient_source!(S, uaux, qe, connijk, iel, dpsi,
                          dxidx, dxidy, detadx, detady, TOTAL())
end

function user_source_gpu(q, qe, x, y, PhysConst, xmax, xmin, ymax, ymin, lpert)
    error("TwoLayerReducedGravity currently supports the CPU backend only")
end
