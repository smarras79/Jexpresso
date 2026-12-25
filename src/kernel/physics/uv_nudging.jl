#=============================================================================
 uv_nudging.jl -- SAM's donudging_uv (nudging.f90, nudge_to_sounding_winds): the
 horizontally averaged wind is relaxed towards the sounding wind with time scale tau,
     d(rho u)/dt += -rho (<u>(z) - u_e(z)) / tau,      the same for v,
 one tendency per level, applied at every point of it (the eddies are left alone).
 Khairoutdinov et al. (2009) GATE: no Coriolis, tau = 2 h ("relaxed towards the
 prescribed profile with a 2-hour timescale").

 <u>(z): exact layer integrals of u = (rho u)/rho on the qn-profile layer plan
 (src/io/qn_profile.jl; its own plan, layers of :uv_nudge_dz), linear between layer
 centres. u_e = qe[2]/qe[1] at the node, the sounding wind the reference state carries.
 The profile is refreshed in rhs! once the time has moved by :uv_nudge_interval (default
 2 s: once per step at dt 2; tau is hours) or the mesh changed. rhs! is collective and
 every rank sees the same times, so every rank takes the same Allreduce.

 INPUT (user_inputs.jl): :uv_nudge_tau [s] (0 = off, default), :uv_nudge_dz [m] (100),
 :uv_nudge_interval [s] (2). Applied by the GIGALES user_source! (host) and
 _jk_inv_point! (device, rhs_device.jl).
=============================================================================#
mutable struct UVNudgeState
    on       ::Bool
    τinv     ::Float64
    dz       ::Float64
    interval ::Float64
    zmin     ::Float64
    nz       ::Int
    um       ::Vector{Float64}
    vm       ::Vector{Float64}
    last_t   ::Float64
    plan     ::Any                  # QnProfilePlan of the current mesh
end

const UV_NUDGE = UVNudgeState(false, 0.0, 100.0, 2.0, 0.0, 1, zeros(1), zeros(1), -Inf, nothing)

function uv_nudge_setup!(inputs)
    τ = Float64(get(inputs, :uv_nudge_tau, 0.0))
    τ >= 0.0 || error(" # ERROR uv_nudging.jl: :uv_nudge_tau must be >= 0 (0 = off); got ", τ)
    S = UV_NUDGE
    S.on       = τ > 0.0
    S.τinv     = τ > 0.0 ? 1.0 / τ : 0.0
    S.dz       = Float64(get(inputs, :uv_nudge_dz, 100.0))
    S.interval = Float64(get(inputs, :uv_nudge_interval, 2.0))
    S.last_t   = -Inf
    if !UV_NUDGE_ANNOUNCED[] && MPI.Initialized() && MPI.Comm_rank(MPI.COMM_WORLD) == 0
        println(" [sfc/nudge] surface flux ", MOST_SFC_CCM[] ? "SAM CCM ocean flux" : "MOST (z0 2e-4)",
                "; uv nudging ", S.on ? "tau = $(τ) s, layers $(S.dz) m, every $(S.interval) s" : "off")
        UV_NUDGE_ANNOUNCED[] = true
    end
    return nothing
end
const UV_NUDGE_ANNOUNCED = Ref(false)

# <m>(zz), linear between layer centres, constant beyond the end ones (as _gstat_interp)
@inline function uv_nudge_interp(m, zz, zmin, dz, nz)
    r = (zz - zmin) / dz - 0.5
    k = floor(Int, r)
    k < 0 && return @inbounds m[1]
    k >= nz - 1 && return @inbounds m[nz]
    f = r - k
    return @inbounds (1 - f) * m[k+1] + f * m[k+2]
end

# rho-weighted tendency per unit mass at height zz: -(<u> - u_e)/tau, -(<v> - v_e)/tau
@inline function uv_nudge_tendency(zz, ue, ve)
    S = UV_NUDGE
    um = uv_nudge_interp(S.um, zz, S.zmin, S.dz, S.nz)
    vm = uv_nudge_interp(S.vm, zz, S.zmin, S.dz, S.nz)
    return -(um - ue) * S.τinv, -(vm - ve) * S.τinv
end

function uv_nudge_maybe!(params, u, t; host_state = identity)
    S = UV_NUDGE
    S.on || return nothing
    mesh = params.mesh
    fresh = S.plan === nothing || S.plan.mesh !== mesh
    (fresh || t < S.last_t || t >= S.last_t + S.interval - 1e-9) || return nothing
    # Keep the existing host quadrature/MPI reduction for both RHS entrypoints.
    # Defer any device-to-host transfer until the same refresh predicate passes.
    u = host_state(u)
    if fresh
        S.plan = build_qn_profile_plan(params, S.dz)
    end
    p = S.plan
    npoin = Int(mesh.npoin); nz = length(p.zedges) - 1
    ρ  = view(u, 1:npoin)
    uv = view(u, npoin+1:2npoin) ./ ρ
    vv = view(u, 2npoin+1:3npoin) ./ ρ
    s = zeros(2nz)
    _qn_layer_sums!(view(s, 1:nz), p.elem, p.layer, p.w, uv, mesh.connijk, Int(mesh.ngl))
    _qn_layer_sums!(view(s, nz+1:2nz), p.elem, p.layer, p.w, vv, mesh.connijk, Int(mesh.ngl))
    MPI.Allreduce!(s, MPI.SUM, MPI.COMM_WORLD)
    for k in 1:nz
        a = p.area * (p.zedges[k+1] - p.zedges[k])
        s[k] /= a; s[nz+k] /= a
    end
    S.um = s[1:nz]; S.vm = s[nz+1:2nz]
    S.zmin = p.zedges[1]; S.nz = nz
    S.last_t = t
    return nothing
end
