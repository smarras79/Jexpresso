# Velocity primitives support Jexpresso's depth-weighted SWE viscosity path.
# The continuity coefficient is zero in this case, so h itself is not diffused.
function user_primitives!(u, qe, uprimitive, ::TOTAL)
    h = u[1]
    uprimitive[1] = h - _SWE_H1_H0
    uprimitive[2] = u[2] / h
    uprimitive[3] = u[3] / h
    return nothing
end

function user_primitives!(u, qe, uprimitive, ::PERT)
    user_primitives!(u, qe, uprimitive, TOTAL())
end

function user_primitives_gpu(u, qe, lpert)
    T = eltype(u)
    h = u[1]
    return T(h - _SWE_H1_H0), T(u[2] / h), T(u[3] / h)
end

function user_uout!(ip, ::TOTAL, uout, u, qe; kwargs...)
    uout[1] = u[1]
    uout[2] = u[2]
    uout[3] = u[3]
end

function user_uout!(ip, ::PERT, uout, u, qe; kwargs...)
    user_uout!(ip, TOTAL(), uout, u, qe; kwargs...)
end
