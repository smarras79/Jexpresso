user_primitives!(u, qe, prim, svt::TOTAL) = AtlanticShell.user_primitives!(u, qe, prim, svt)

# Output: the layer thickness in metres, and the velocity the flux advects
# with (user_flux.jl): φu/φ from ATLANTIC_HWET up, desingularized below it.
# The shared hook divides by φ; scaling the momentum by s gives s·φu/φ.
function user_uout!(ip, svt::TOTAL, out, u, qe; kwargs...)
    φ = u[1]
    s = φ > 0 ? _atlantic_uvel(φ, 1.0)*φ : 0.0
    AtlanticShell.user_uout!(ip, svt, out, (φ, s*u[2], s*u[3], s*u[4]), qe; kwargs...)
    out[1] = φ/ATLANTIC_GPRIME # active-layer thickness [m]
    return nothing
end
