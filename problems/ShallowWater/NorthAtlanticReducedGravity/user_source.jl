# Keep the existing case hooks in their own namespaces. The shell uses four
# geopotential variables, while the planar source uses three depth variables.
module AtlanticShell
using ..Jexpresso: CL, TOTAL, PERT, TInt
include(joinpath(@__DIR__, "..", "SWsphere", "user_source.jl"))
include(joinpath(@__DIR__, "..", "SWsphere", "user_primitives.jl"))
end

module AtlanticDoubleGyre
using ..Jexpresso: CL, TOTAL, PERT, TInt
include(joinpath(@__DIR__, "..", "ReducedGravity_working", "user_source.jl"))
end

const ATLANTIC_GPRIME = 0.015 # m/s²
const ATLANTIC_NORTH = deg2rad(65.0)

function user_source!(S, q, qe, npoin::TInt, cl::CL, svt::TOTAL;
                      x=0.0, y=0.0, z=0.0, kwargs...)
    AtlanticShell.user_source!(S, q, qe, npoin, cl, svt; x=x, y=y, z=z)
    # Map the planar double-gyre profile onto latitude. The local east unit
    # vector is (-y,x,0)/rxy everywhere on this equator-to-65°N grid.
    rxy = hypot(x,y)
    lat = atan(z,rxy)
    tau, _ = AtlanticDoubleGyre._swe_wind_stress(lat, 0.0, ATLANTIC_NORTH)
    share = AtlanticDoubleGyre._swe_wind_fraction(q[1]/ATLANTIC_GPRIME)
    force = ATLANTIC_GPRIME * share * tau / AtlanticDoubleGyre._RHO_SWE
    drag = AtlanticDoubleGyre._KAPPA_SWE
    S[2] += -y/rxy * force - drag*q[2]
    S[3] +=  x/rxy * force - drag*q[3]
    S[4] -= drag*q[4]
    return nothing
end
