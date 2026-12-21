# Keep the existing case hooks in their own namespaces. The shell uses four
# geopotential variables, while the planar source uses three depth variables.
module AtlanticShell
using ..Jexpresso: CL, TOTAL, PERT, TInt
include(joinpath(@__DIR__, "..", "SWsphere", "user_source.jl"))
include(joinpath(@__DIR__, "..", "SWsphere", "user_primitives.jl"))
end

const ATLANTIC_GPRIME = 0.015 # m/s²
const ATLANTIC_DENSITY = 1000.0 # kg/m³
const ATLANTIC_DRAG = 1.0e-8 # s^-1

function user_source!(S, q, qe, npoin::TInt, cl::CL, svt::TOTAL;
                      x=0.0, y=0.0, z=0.0, kwargs...)
    AtlanticShell.user_source!(S, q, qe, npoin, cl, svt; x=x, y=y, z=z)
    # The time-dependent Hellerman-Rosenstein stress is sampled at mesh setup
    # and applied to the assembled tendency by seasonal_wind_stress.jl. Keep
    # the local source hook for spherical Coriolis and linear drag only.
    S[2] -= ATLANTIC_DRAG*q[2]
    S[3] -= ATLANTIC_DRAG*q[3]
    S[4] -= ATLANTIC_DRAG*q[4]
    return nothing
end

@inline function user_source_gpu(q, qe, x, y, z, constants, lpert)
    a, b, c, d = AtlanticShell.user_source_gpu(q, qe, x, y, z, constants, lpert)
    return a, b - ATLANTIC_DRAG*q[2], c - ATLANTIC_DRAG*q[3], d - ATLANTIC_DRAG*q[4]
end
