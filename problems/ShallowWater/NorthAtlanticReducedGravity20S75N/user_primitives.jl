user_primitives!(u, qe, prim, svt::TOTAL) = AtlanticShell.user_primitives!(u, qe, prim, svt)

function user_uout!(ip, svt::TOTAL, out, u, qe; kwargs...)
    AtlanticShell.user_uout!(ip, svt, out, u, qe; kwargs...)
    out[1] = u[1]/ATLANTIC_GPRIME # active-layer thickness [m]
    return nothing
end
