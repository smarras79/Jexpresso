function user_primitives!(u, qe, primitive, ::TOTAL)
    @inbounds for k in 1:_ML_NLAYERS
        ih, ix, iy = _ml_hidx(k), _ml_xidx(k), _ml_yidx(k)
        primitive[ih] = u[ih] - qe[ih]
        primitive[ix] = u[ix]
        primitive[iy] = u[iy]
    end
    return nothing
end

function user_primitives!(u, qe, primitive, ::PERT)
    user_primitives!(u, qe, primitive, TOTAL())
end

function user_primitives_gpu(u, qe, lpert)
    return ntuple(i -> isone((i - 1) % 3 + 1) ? u[i] - qe[i] : u[i], Val(6))
end

function user_uout!(ip, ::TOTAL, uout, u, qe; kwargs...)
    copyto!(uout, u)
end

function user_uout!(ip, ::PERT, uout, u, qe; kwargs...)
    @inbounds for k in 1:_ML_NLAYERS
        ih, ix, iy = _ml_hidx(k), _ml_xidx(k), _ml_yidx(k)
        uout[ih] = u[ih] - qe[ih]
        uout[ix] = u[ix]
        uout[iy] = u[iy]
    end
end
