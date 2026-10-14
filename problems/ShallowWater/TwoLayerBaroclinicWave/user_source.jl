# There is no Coriolis force, wind, viscosity, or bottom friction in this test.
function user_source!(S, q, qe, npoin::TInt, ::CL, ::TOTAL;
                      neqs=3*_BCW_NLAYERS, kwargs...)
    fill!(S, zero(eltype(S)))
    return nothing
end

function user_source!(S, q, qe, npoin::Int64, ::CL, ::PERT; kwargs...)
    user_source!(S, q, qe, npoin, CL(), TOTAL(); kwargs...)
end

# Nonconservative cross-layer hydrostatic pressure coupling:
#   -g h_k grad(B_k-B_ke),
#   B_k = sum(i<k, rho_i/rho_k h_i) + sum(i>k, h_i).
function user_gradient_source!(S, uaux, qe, connijk, iel, dpsi,
                               dxidx, dxidy, detadx, detady, ::TOTAL)
    ngl = size(S, 1)
    @inbounds for j in 1:ngl, i in 1:ngl
        ip = connijk[iel, i, j]
        for k in 1:_BCW_NLAYERS
            dB_dxi = zero(eltype(S))
            dB_deta = zero(eltype(S))
            for layer in 1:_BCW_NLAYERS
                layer == k && continue
                coefficient = layer < k ? _BCW_RHO[layer]/_BCW_RHO[k] : 1.0
                ih = _bcw_hidx(layer)
                for n in 1:ngl
                    ip_xi = connijk[iel, n, j]
                    ip_eta = connijk[iel, i, n]
                    dB_dxi += coefficient*dpsi[n, i]*(uaux[ip_xi, ih] - qe[ip_xi, ih])
                    dB_deta += coefficient*dpsi[n, j]*(uaux[ip_eta, ih] - qe[ip_eta, ih])
                end
            end
            dBdx = dB_dxi*dxidx[iel, i, j] + dB_deta*detadx[iel, i, j]
            dBdy = dB_dxi*dxidy[iel, i, j] + dB_deta*detady[iel, i, j]
            h = max(uaux[ip, _bcw_hidx(k)], zero(eltype(S)))
            S[i, j, _bcw_xidx(k)] -= _BCW_G*h*dBdx
            S[i, j, _bcw_yidx(k)] -= _BCW_G*h*dBdy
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
    error("TwoLayerBaroclinicWave currently supports the CPU backend only")
end
