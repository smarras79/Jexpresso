#
# Transient heat conduction in a solid block with uneven conductivity,
#
#   u_t = ∇·(α(x;μ)∇u) + q   on (0,1)²,   u = 0 on the boundary,
#
# with u the scaled excess temperature over the walls, α the conductivity relative
# to a reference value, and μ the parameters that describe the material:
#
#   "uniform"   α = 1, no parameters
#   "smooth"    α = exp(Σ μ_mn cos(mπx) cos(nπy)/√(m²+n²)), m,n = 0 … 3, (m,n) ≠ (0,0):
#               15 amplitudes, uniform in [-1,1]
#   "blocks"    α = μ_ij on the blocks of a 4 × 4 partition: 16 values, log-uniform
#               in [0.1,10]
#
# See src/kernel/solvers/parametric_parabolic.jl for the use of the functions below.
#

const PP_MODES = [(m, n) for m = 0:3 for n = 0:3 if m + n > 0]

# n pseudo-random numbers in [0,1) with the SplitMix64 generator, written out so that
# a sample number means the same parameters in every Julia version.
function pp_random(seed, n)
    s = UInt64(seed)
    r = zeros(n)
    for i = 1:n
        s += 0x9e3779b97f4a7c15
        z  = (s ⊻ (s >> 30))*0xbf58476d1ce4e5b9
        z  = (z ⊻ (z >> 27))*0x94d049bb133111eb
        r[i] = ((z ⊻ (z >> 31)) >> 11)*2.0^-53
    end
    return r
end

function user_pp_parameters(case, sample)
    case == "uniform" && return Float64[]
    case == "smooth"  && return 2 .* pp_random(sample, length(PP_MODES)) .- 1
    case == "blocks"  && return 10.0 .^ (2 .* pp_random(sample, 16) .- 1)
    error(" heatParametric2d: unknown diffusivity case \"$case\"")
end

# α at (x,y) as seen from a cell centred at (xc,yc), which selects the block.
function user_pp_diffusivity(case, μ, x, y, xc, yc)
    case == "uniform" && return 1.0
    if case == "smooth"
        return exp(sum(a*cospi(m*x)*cospi(n*y)/sqrt(m^2 + n^2) for (a, (m, n)) in zip(μ, PP_MODES)))
    end
    i = clamp(floor(Int, 4*xc), 0, 3)
    j = clamp(floor(Int, 4*yc), 0, 3)
    return μ[1 + i + 4*j]
end

#
# "heated":       the physical problem. The block starts at the wall temperature and
#                 is heated uniformly, q = 1. No exact solution.
# "manufactured": u = e^{-t} X(x) Y(y), X = sin(πx) exp(cos(πx)), Y = sin(πy) exp(cos(πy)/2).
#                 q contains the backward Euler difference of u instead of u_t, so
#                 that u solves the time-discrete equations exactly. Only for the
#                 cases with a differentiable α.
#
pp_profile(a, s)   = sinpi(s)*exp(a*cospi(s))
pp_profile_x(a, s) = π*exp(a*cospi(s))*(cospi(s) - a*sinpi(s)^2)
pp_profile_xx(a, s) = π^2*sinpi(s)*exp(a*cospi(s))*(-1 - 3a*cospi(s) + a^2*sinpi(s)^2)

function user_pp_solution(problem, x, y, t)
    problem == "manufactured" && return exp(-t)*pp_profile(1.0, x)*pp_profile(0.5, y)
    return nothing
end

function user_pp_source(problem, case, μ, x, y, t, Δt)
    problem == "heated" && return 1.0
    case == "blocks" && return nothing
    X, Xx, Xxx = pp_profile(1.0, x), pp_profile_x(1.0, x), pp_profile_xx(1.0, x)
    Y, Yy, Yyy = pp_profile(0.5, y), pp_profile_x(0.5, y), pp_profile_xx(0.5, y)
    α, gx, gy  = 1.0, 0.0, 0.0                       # α and ∇(log α)
    if case == "smooth"
        α = user_pp_diffusivity(case, μ, x, y, x, y)
        for (a, (m, n)) in zip(μ, PP_MODES)
            r   = a*π/sqrt(m^2 + n^2)
            gx -= r*m*sinpi(m*x)*cospi(n*y)
            gy -= r*n*cospi(m*x)*sinpi(n*y)
        end
    end
    div = α*(Xxx*Y + X*Yyy + gx*Xx*Y + gy*X*Yy)      # ∇·(α∇(XY))
    ut  = (exp(-t) - exp(-(t - Δt)))/Δt
    return ut*X*Y - exp(-t)*div
end

# Not used by the benchmark; present because every case defines it.
user_source!(S, q, qe, npoin::Int64, ::CL, ::TOTAL; neqs=1, x=0.0, y=0.0, kwargs...) = 0.0
