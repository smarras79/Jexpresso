#---------------------------------------------------------------------------------
# sphere_time_loop.jl
#
# Time integration of the shallow water equations on the spherical shell.
#
# The scheme is whatever `inputs[:ode_solver]` names: this file builds an
# ODEProblem and hands it to OrdinaryDiffEq like every other Jexpresso case.
# The default deck asks for SSPRK33(), which is the Shu-Osher SSP-RK3 of
# Marras, Kopera & Giraldo (2015), QJRMS 141: 1727-1739, section 4.2:
#
#   q⁽¹⁾ = qⁿ + Δt R(qⁿ)
#   q⁽²⁾ = ¾ qⁿ + ¼ [ q⁽¹⁾ + Δt R(q⁽¹⁾) ]
#   qⁿ⁺¹ = ⅓ qⁿ + ⅔ [ q⁽²⁾ + Δt R(q⁽²⁾) ]
#
# THE LAGRANGE PROJECTION IS APPLIED AFTER EVERY STAGE, not only at the end of
# the step. Each stage is a full Euler update, so each one can push momentum off
# the shell; projecting only at the end would feed an off-manifold state into
# the next stage's flux evaluation. This is the discrete half of the constraint
# — the continuous half is the μx term in user_source.jl.
#
# HOW THE PER-STAGE HOOK IS OBTAINED
# ----------------------------------
# Every SSPRK integrator in OrdinaryDiffEq takes a `stage_limiter!` and a
# `step_limiter!`, and calls them at exactly the points this scheme needs. From
# OrdinaryDiffEqSSPRK's perform_step! for SSPRK33Cache:
#
#   u = uprev + dt*f(uprev)   ; stage_limiter!(u, integrator, p, t+dt)
#   u = (3uprev + u + dt*k)/4 ; stage_limiter!(u, integrator, p, t+dt/2)
#   u = (uprev + 2u + 2dt*k)/3; stage_limiter!(u, integrator, p, t+dt)
#                               step_limiter!(u, integrator, p, t+dt)
#
# So the mapping is exact and needs no hand-rolled loop:
#
#   stage_limiter! = the Lagrange projection P = I - xxᵀ/r²   (after each stage)
#   step_limiter!  = the modal filter, then one more projection (once per step)
#
# This is why `inputs[:ode_solver]` must name a limiter-capable integrator: the
# projection is part of the discretization, not an optional post-process, so an
# algorithm with nowhere to hang it is an error rather than a silent fallback.
#
# DIAGNOSTICS, printed every :ndiagnostics_prints steps:
#
#   mass     ∫φ dΩ = Σ M[ip] φ[ip]   — must be conserved to round-off; the
#                                      scheme is conservative and the closed
#                                      manifold has no boundary flux
#   energy   ∫(½φ|u|² + ½φ²) dΩ      — decays slowly with the filter on
#   drift    max|(φu)·x̂|             — what the projection removes each stage.
#                                      If it grows, the discretization is
#                                      leaving the manifold
#   dh       max|h - h(t=0)|         — for the balanced jet this IS the error
#
# S. Marras & contributors
#---------------------------------------------------------------------------------

export sphere_time_loop!
export sphere_cfl_dt
export sphere_diagnostics


#---------------------------------------------------------------------------------
# Δt from the CFL condition.
#
#   Δt = CFL min( Δmin / max(|u| + √φ) ,  Δmin² / ν )
#
# √φ = √(gh) is the gravity-wave speed, |u| the advective speed; Δmin is the
# smallest LGL node spacing, which for a spectral element clusters like 1/nop²
# towards the edges and is what actually limits the step.
#
# The SECOND branch is the diffusive limit of the artificial viscosity: it is a
# second derivative, so it is explicit-stable only for Δt ~ Δ²/ν and not Δ/u.
# For the Galewsky test at the shipped resolution the two are 1e2 s and 1e5 s,
# so the wave speed wins by three orders of magnitude and ν = 1e5 m²/s costs
# nothing — but ν is a free parameter, and raising it far enough silently turns
# a stable run into an exponentially growing one. Taking the min is what makes
# "the step is too big for this ν" impossible rather than mysterious.
#---------------------------------------------------------------------------------
function sphere_cfl_dt(q::AbstractMatrix{TF}, mesh::St_mesh,
                       metrics::St_sphere_metrics{TF}; cfl = 0.35, μmax = 0.0) where {TF}

    cmax = zero(TF)
    #
    # `npoin::Int`, not `npoin = Int(...)`. mesh.npoin is an ::Any field, so
    # `Int(mesh.npoin)` is a dynamic call and INFERS ::Any — which makes the
    # loop bound dynamic, widens cmax, and left this function returning ::Any.
    # Δt is what that ::Any became at the call site. The declaration forces the
    # conversion and hands the caller a Float64.
    #
    npoin::Int = Int(mesh.npoin)
    @inbounds for ip = 1:npoin
        φ = q[ip,1]
        φ > 0 || error(string(" # ERROR sphere_time_loop.jl: non-positive geopotential φ = ", φ,
                              " at node ", ip, ". The state has gone unphysical."))
        umag = sqrt(q[ip,2]^2 + q[ip,3]^2 + q[ip,4]^2)/φ
        cmax = max(cmax, umag + sqrt(φ))
    end

    # The step has to be the SAME on every rank: cmax is a maximum over this
    # rank's nodes only, and ranks that disagree on Δt would march the same
    # equation at different speeds and exchange states from different times.
    comm = get_mpi_comm()
    MPI.Comm_size(comm) > 1 && (cmax = MPI.Allreduce(cmax, MPI.MAX, comm))

    Δt::TF = cfl*metrics.Δmin/cmax

    ν::TF = TF(μmax)
    if ν > zero(TF)
        Δt = min(Δt, cfl*metrics.Δmin*metrics.Δmin/ν)
    end

    return Δt
end

#
# |u| of a node from φ and |φu|. With φwet = g h_wet > 0 (:swe_velocity_wet_depth
# => h_wet, for a case whose flux advects with the desingularized velocity of
# Kurganov & Petrova, e.g. NorthAtlanticReducedGravity/user_flux.jl) it is
# √2 φ |φu|/√(φ⁴ + max(φ, φwet)⁴): |φu|/φ from φwet up, going to zero with φ
# below it. With φwet = 0 it is |φu|/|φ|, as it always was.
#
@inline sphere_speed(φ::T, m::T, φwet::T) where {T} =
    φwet > zero(T) ? sqrt(T(2))*abs(φ)*m/sqrt(φ^4 + max(φ, φwet)^4) : m/abs(φ)

#
# The advective Courant number Δt max(|u| + √φ)/Δmin of a state: what the step
# is actually running at, by the definition sphere_cfl_dt chooses Δt with. For
# the diagnostics, so unlike sphere_cfl_dt it never stops the run: a node with
# φ ≤ 0 makes it Inf (and a non-finite state NaN). Collective. φwet > 0: the
# speed is the desingularized one of sphere_speed.
#
function sphere_cfl_number(q::AbstractMatrix{TF}, mesh::St_mesh,
                           metrics::St_sphere_metrics{TF}, Δt::Real;
                           φwet::Real = 0.0) where {TF}
    npoin::Int = Int(mesh.npoin)
    cmax = zero(TF)
    φw = TF(φwet)
    @inbounds for ip = 1:npoin
        φ = q[ip,1]
        c = φ > 0 ? sphere_speed(φ, sqrt(q[ip,2]^2 + q[ip,3]^2 + q[ip,4]^2), φw) + sqrt(φ) :
                    (isnan(φ) ? φ : TF(Inf))
        cmax = max(cmax, c)
    end
    comm = get_mpi_comm()
    MPI.Comm_size(comm) > 1 && (cmax = MPI.Allreduce(cmax, MPI.MAX, comm))
    return Float64(Δt*cmax/metrics.Δmin)
end


#---------------------------------------------------------------------------------
# Conserved quantities and the constraint drift.
#---------------------------------------------------------------------------------
function sphere_diagnostics(q::AbstractMatrix{TF}, mesh::St_mesh,
                            metrics::St_sphere_metrics{TF}) where {TF}

    comm   = get_mpi_comm()
    rank   = MPI.Comm_rank(comm)
    nparts = MPI.Comm_size(comm)

    # ∫φ and ∫E are sums over the OWNED nodes only. M carries the fully
    # assembled mass (build_sphere_metrics completes it across ranks), so a node
    # mirrored on three ranks would otherwise contribute three times and the
    # "conserved" mass would depend on the partition.
    mass, ener = _sphere_integrals(q, metrics.M, mesh.gip2owner, rank, Int(mesh.npoin))

    # ::TF for the same reason: mesh.x/y/z are ::Any, so the call inside
    # sphere_normal_momentum is dynamic and its result infers ::Any. A max needs
    # no ownership test — a mirrored node has the same value on both ranks.
    drift::TF = sphere_normal_momentum(q, mesh; ivar = 2)

    if nparts > 1
        mass  = MPI.Allreduce(mass,  MPI.SUM, comm)
        ener  = MPI.Allreduce(ener,  MPI.SUM, comm)
        drift = MPI.Allreduce(drift, MPI.MAX, comm)
    end

    return mass, ener, drift
end


#
# ∫φ dΩ and ∫(½φ|u|² + ½φ²) dΩ over this rank's own nodes. Typed barrier:
# mesh.gip2owner is an ::Any field and the loop would box on every node.
#
function _sphere_integrals(q::AbstractMatrix{TF}, M::AbstractVector{TF},
                           gip2owner, rank::Int, npoin::Int) where {TF}
    mass = zero(TF)
    correction = zero(TF)
    ener = zero(TF)
    @inbounds for ip = 1:npoin
        gip2owner[ip] == rank || continue
        φ  = q[ip,1]
        m2 = q[ip,2]^2 + q[ip,3]^2 + q[ip,4]^2
        # AMR rescales the depth by the ratio of two global masses.
        # Compensate the local sum before reducing across partitions.
        term = M[ip]*φ - correction
        total = mass + term
        correction = (total - mass) - term
        mass = total
        ener += M[ip]*(0.5*m2/φ + 0.5*φ*φ)
    end
    return mass, ener
end


#---------------------------------------------------------------------------------
# What the RHS and the limiters get as OrdinaryDiffEq's `p`.
#
# CONCRETELY TYPED ON PURPOSE. `inputs` is a Dict{Symbol,Any}, so anything read
# out of it is inferred ::Any; every value the per-stage code touches is pulled
# out once here and stored in a parameterised field, which is what lets
# _sphere_ode_rhs! and the two limiters specialise instead of compiling against
# Any. This is the same function-barrier trick the shell kernels use, moved up
# to the integrator boundary.
#---------------------------------------------------------------------------------
"State and accumulated diagnostics for the spherical shallow-water wet/dry limiter."
mutable struct St_sphere_wetdry{T}
    phimin::T
    g::T
    umax::T
    conserve_volume::Bool
    corrected_nodes::Int
    capped_nodes::Int
    min_h_before::T
    volume_redistributed::T
    max_u_before::T
    # :swe_limiter => "conservative" — the element limiter below.
    conservative::Bool
    froude::T
    limited_elems::Int
    failed_elems::Int
    theta_h_min::T
    theta_u_min::T
end

function build_sphere_wetdry(inputs, ::Type{T}; verbose::Bool=true) where {T}
    strategy = lowercase(string(get(inputs, :swe_limiter, "none")))
    strategy == "none" && return nothing
    strategy in ("clip", "conservative") ||
        error("Spherical shallow water supports :swe_limiter = \"none\", \"clip\" or \"conservative\".")
    lcons = strategy == "conservative"
    froude = T(get(inputs, :swe_limiter_froude, 2.0))
    froude > zero(T) || error(":swe_limiter_froude must be positive")
    g = T(get(inputs, :sphere_gravity, get(inputs, :seasonal_wind_gprime, 9.80616)))
    hmin = T(get(inputs, :swe_hmin, 0.0))
    umax = T(get(inputs, :swe_umax, 0.0))
    g > zero(T) || error(":sphere_gravity must be positive")
    hmin >= zero(T) || error(":swe_hmin must be nonnegative")
    umax >= zero(T) || error(":swe_umax must be nonnegative")
    conserve = get(inputs, :swe_conserve_volume, false) == true
    verbose && @printf(" #   wet/dry limiter: h >= %g m, %s, volume conservation %s\n",
                       hmin, umax > zero(T) ? @sprintf("|u| <= %g m/s", umax) : "no velocity cap",
                       conserve ? "ON" : "OFF")
    verbose && lcons &&
        @printf(" #   conservative element limiter: h >= %g m and |u| <= |u_e| + %g sqrt(g h_e) in every element\n",
                hmin, froude)
    return St_sphere_wetdry(T(g*hmin), g, umax, conserve, 0, 0,
                            T(Inf), zero(T), zero(T),
                            lcons, froude, 0, 0, one(T), one(T))
end

@inline sphere_wetdry_limit!(u, ::Nothing, mesh, metrics, t, sp = nothing) = nothing


#---------------------------------------------------------------------------------
# THE CONSERVATIVE ELEMENT LIMITER (:swe_limiter => "conservative")
#
# The shell counterpart of the conservative CG positivity limiter of the GLM-MHD
# solver (Positivity.cpos_element_pass!, :positivity_method => "conservative"),
# with the water level in the place of the density and a velocity bound in the
# place of the pressure. The admissible set of an element e is the convex cone
#
#   G_e = { (φ, m) :  φ ≥ φ_min ,  |m| ≤ U_e φ } ,   U_e = |m̄_e|/φ̄_e + Fr √φ̄_e ,
#
# with φ̄_e, m̄_e the lumped-mass means (weights w = ω_i ω_j J). U_e is the
# speed of the element mean plus Fr gravity-wave speeds of its mean depth
# (:swe_limiter_froude, default 2): a LOCAL bound with no absolute velocity in
# it, and one the mean satisfies by construction. An element with a node
# outside G_e is contracted towards its mean (Zhang & Shu),
#
#   φ ← φ̄ + θ_u θ_φ (φ − φ̄) ,   m ← m̄ + θ_u (m − m̄) ,
#
# θ_φ = (φ̄ − φ_min)/(φ̄ − min φ) and θ_u the largest θ ≤ 1 that keeps every
# node inside the velocity cone (a quadratic per node). The contraction leaves
# the element's ∫φ and ∫m untouched. On a continuous space a node belongs to
# several elements, so what is accumulated is the INCREMENT w (θ−1)(q − q̄) of
# each one, assembled like a right-hand side (DSS across ranks, then M⁻¹): the
# node ends up at the w/M-weighted — convex — combination of what its elements
# wanted, which is inside the cones, and Σ M q is unchanged. Mass and momentum
# are therefore conserved exactly and locally, unlike the "clip" floor, which
# zeroes the momentum of a dry node and takes the water it adds from the whole
# basin.
#
# What it cannot repair is an element whose MEAN is below the floor. Those are
# counted (`mean below floor` on the wet/dry line) and left to the clip floor
# that follows, as the MHD limiter leaves its own to cpos_floor!.
#---------------------------------------------------------------------------------
@inline function _sphere_cpos_factors(ie, u, connijk, ω, Je, ngl, φmin::T, Fr) where {T}
    s = T(64)
    @inbounds begin
        W = zero(T); Sφ = zero(T); S1 = zero(T); S2 = zero(T); S3 = zero(T)
        φlo = T(Inf); R = zero(T)
        for j = 1:ngl, i = 1:ngl
            ip = Int(connijk[ie,i,j])
            w  = ω[i]*ω[j]*Je[ie,i,j]
            φ  = u[ip,1]
            W += w; Sφ += w*φ; S1 += w*u[ip,2]; S2 += w*u[ip,3]; S3 += w*u[ip,4]
            φlo = min(φlo, φ); R = max(R, abs(φ))
        end
        φ̄ = Sφ/W; m̄1 = S1/W; m̄2 = S2/W; m̄3 = S3/W
        if !(isfinite(φ̄) && φ̄ > zero(T))
            return false, one(T), one(T), φ̄, m̄1, m̄2, m̄3
        end
        # the floor the element is contracted to, a roundoff above the one that
        # triggers it, so the assembled node does not land a bit below φ_min
        φfl = φmin + s*eps(max(R, φ̄))
        θφ  = one(T)
        if φlo < φmin
            if !(φ̄ > φfl)
                return false, one(T), one(T), φ̄, m̄1, m̄2, m̄3
            end
            θφ = clamp((φ̄ - φfl)/(φ̄ - φlo), zero(T), one(T))
        end
        U  = sqrt(m̄1*m̄1 + m̄2*m̄2 + m̄3*m̄3)/φ̄ + Fr*sqrt(φ̄)
        U2 = U*U
        c  = U2*φ̄*φ̄ - (m̄1*m̄1 + m̄2*m̄2 + m̄3*m̄3)
        θu = one(T)
        for j = 1:ngl, i = 1:ngl
            ip = Int(connijk[ie,i,j])
            φt = φ̄ + θφ*(u[ip,1] - φ̄)
            m1 = u[ip,2]; m2 = u[ip,3]; m3 = u[ip,4]
            m1*m1 + m2*m2 + m3*m3 > U2*φt*φt || continue
            dφ = φt - φ̄; d1 = m1 - m̄1; d2 = m2 - m̄2; d3 = m3 - m̄3
            # g(θ) = U²(φ̄ + θ dφ)² − |m̄ + θ d|² = a θ² + b θ + c, g(0) = c > 0
            # and g(1) < 0: the first root, in the form that does not cancel.
            a = U2*dφ*dφ - (d1*d1 + d2*d2 + d3*d3)
            b = 2*(U2*φ̄*dφ - (m̄1*d1 + m̄2*d2 + m̄3*d3))
            D = sqrt(max(b*b - 4*a*c, zero(T)))
            t = 2c/(D - b)
            θu = min(θu, (isfinite(t) && t >= zero(T)) ? min(t, one(T)) : zero(T))
        end
    end
    return true, θφ, θu, φ̄, m̄1, m̄2, m̄3
end

function _sphere_cpos_elements!(A::AbstractMatrix{T}, u::AbstractMatrix{T},
                                connijk, ω, Je, nelem::Int, ngl::Int,
                                φmin::T, Fr::T) where {T}
    nlim = 0; nfail = 0; θφmin = one(T); θumin = one(T)
    @inbounds for ie = 1:nelem
        ok, θφ, θu, φ̄, m̄1, m̄2, m̄3 = _sphere_cpos_factors(ie, u, connijk, ω, Je, ngl, φmin, Fr)
        if !ok
            nfail += 1
            continue
        end
        (θφ < one(T) || θu < one(T)) || continue
        nlim += 1
        θφmin = min(θφmin, θφ); θumin = min(θumin, θu)
        fφ = θu*θφ - one(T); fm = θu - one(T)
        for j = 1:ngl, i = 1:ngl
            ip = Int(connijk[ie,i,j])
            w  = ω[i]*ω[j]*Je[ie,i,j]
            A[ip,1] += w*fφ*(u[ip,1] - φ̄)
            A[ip,2] += w*fm*(u[ip,2] - m̄1)
            A[ip,3] += w*fm*(u[ip,3] - m̄2)
            A[ip,4] += w*fm*(u[ip,4] - m̄3)
        end
    end
    return nlim, nfail, θφmin, θumin
end

function _sphere_cpos_limit!(u::AbstractMatrix{T}, wetdry, mesh, metrics, sp) where {T}
    npoin = Int(mesh.npoin)
    A = sp.acc                       # the filter's accumulator, free between its uses
    fill!(A, zero(T))
    nlim, nfail, θφ, θu = _sphere_cpos_elements!(A, u, mesh.connijk, metrics.ω, metrics.Je,
                                                 Int(mesh.nelem), Int(mesh.ngl),
                                                 wetdry.phimin, wetdry.froude)
    wetdry.limited_elems += nlim
    wetdry.failed_elems  += nfail
    wetdry.theta_h_min = min(wetdry.theta_h_min, θφ)
    wetdry.theta_u_min = min(wetdry.theta_u_min, θu)
    # The assembly is collective: every rank takes part as soon as one limited.
    comm = get_mpi_comm()
    nany = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(nlim, MPI.SUM, comm) : nlim
    nany > 0 || return nothing
    _sphere_dss_scale!(A, metrics.Minv, npoin, 4, sp.dss, sp.nc)
    @inbounds for q = 1:4, ip = 1:npoin
        u[ip,q] += A[ip,q]
    end
    return nothing
end

"""
    sphere_wetdry_limit!(u, wetdry, mesh, metrics, t)

Port of the `mk/playground` shallow-water stage limiter to the spherical state
`[phi, phi*u_x, phi*u_y, phi*u_z]`. Nodes below the dry-film floor have their
momentum removed. With `:swe_conserve_volume`, the added geopotential volume is
removed by scaling the global excess above the floor, which preserves
positivity and the MPI-global integral of `phi` simultaneously. Momentum at
donor nodes is scaled by the same factor, preserving their velocity, and the
optional velocity cap then changes momentum only.
"""
function sphere_wetdry_limit!(u::AbstractMatrix{T}, wetdry::St_sphere_wetdry{T},
                              mesh, metrics, t, sp = nothing) where {T}
    npoin = Int(mesh.npoin)
    phimin = wetdry.phimin
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    # The conservative element limiter first; the global floor below is then
    # only what is left for the elements whose mean it could not use.
    if wetdry.conservative
        sp === nothing && error(":swe_limiter => \"conservative\" needs the shell operator parameters")
        _sphere_cpos_limit!(u, wetdry, mesh, metrics, sp)
    end

    local_min = minimum(@view u[1:npoin,1])
    global_min = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(local_min, MPI.MIN, comm) : local_min
    wetdry.min_h_before = min(wetdry.min_h_before, global_min/wetdry.g)

    if global_min < phimin
        deficit = zero(T)
        excess = zero(T)
        corrected = 0
        @inbounds for ip in 1:npoin
            mesh.gip2owner[ip] == rank || continue
            phi = u[ip,1]
            if phi < phimin
                deficit += metrics.M[ip]*(phimin - phi)
                corrected += 1
            else
                excess += metrics.M[ip]*(phi - phimin)
            end
        end
        if MPI.Comm_size(comm) > 1
            buf = T[deficit, excess]
            MPI.Allreduce!(buf, MPI.SUM, comm)
            deficit, excess = buf
        end
        scale = one(T)
        if wetdry.conserve_volume
            deficit <= excess || error("Wet/dry floor cannot conserve volume: dry deficit exceeds wet reserve")
            scale = one(T) - deficit/excess
        end
        @inbounds for ip in 1:npoin
            phi = u[ip,1]
            if phi < phimin
                u[ip,1] = phimin
                u[ip,2] = zero(T)
                u[ip,3] = zero(T)
                u[ip,4] = zero(T)
            elseif wetdry.conserve_volume
                newphi = phimin + scale*(phi - phimin)
                ratio = newphi/phi
                u[ip,1] = newphi
                u[ip,2] *= ratio
                u[ip,3] *= ratio
                u[ip,4] *= ratio
            end
        end
        wetdry.corrected_nodes += corrected
        wetdry.volume_redistributed += deficit/wetdry.g
    end

    if wetdry.umax > zero(T)
        capped = 0
        maxu = zero(T)
        @inbounds for ip in 1:npoin
            phi = u[ip,1]
            momentum = sqrt(u[ip,2]^2 + u[ip,3]^2 + u[ip,4]^2)
            speed = momentum/max(phi, floatmin(T))
            if speed > wetdry.umax
                ratio = wetdry.umax/speed
                u[ip,2] *= ratio
                u[ip,3] *= ratio
                u[ip,4] *= ratio
                if mesh.gip2owner[ip] == rank
                    capped += 1
                    maxu = max(maxu, speed)
                end
            end
        end
        wetdry.capped_nodes += capped
        wetdry.max_u_before = max(wetdry.max_u_before, maxu)
    end
    return nothing
end

function report_sphere_wetdry!(wetdry::St_sphere_wetdry, verbose::Bool)
    comm = get_mpi_comm()
    corrected = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.corrected_nodes, MPI.SUM, comm) : wetdry.corrected_nodes
    capped = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.capped_nodes, MPI.SUM, comm) : wetdry.capped_nodes
    maxu = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.max_u_before, MPI.MAX, comm) : wetdry.max_u_before
    if verbose && (corrected > 0 || capped > 0)
        @printf(" #   wet/dry actions: floor corrections=%d, velocity caps=%d, redistributed volume=%.6e m^3, max|u| before cap=%.6g m/s\n",
                corrected, capped, wetdry.volume_redistributed, maxu)
    end
    if wetdry.conservative
        nlim  = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.limited_elems, MPI.SUM, comm) : wetdry.limited_elems
        nfail = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.failed_elems, MPI.SUM, comm) : wetdry.failed_elems
        θh    = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.theta_h_min, MPI.MIN, comm) : wetdry.theta_h_min
        θu    = MPI.Comm_size(comm) > 1 ? MPI.Allreduce(wetdry.theta_u_min, MPI.MIN, comm) : wetdry.theta_u_min
        if verbose && (nlim > 0 || nfail > 0)
            @printf(" #   conservative limiter: elements limited=%d, mean below floor=%d, min theta_h=%.3g, min theta_u=%.3g\n",
                    nlim, nfail, θh, θu)
        end
        wetdry.limited_elems = 0
        wetdry.failed_elems = 0
        wetdry.theta_h_min = one(θh)
        wetdry.theta_u_min = one(θu)
    end
    wetdry.corrected_nodes = 0
    wetdry.capped_nodes = 0
    wetdry.min_h_before = typeof(wetdry.min_h_before)(Inf)
    wetdry.volume_redistributed = zero(wetdry.volume_redistributed)
    wetdry.max_u_before = zero(wetdry.max_u_before)
    return nothing
end

@inline report_sphere_wetdry!(::Nothing, verbose::Bool) = nothing

struct St_sphere_ode_params{TMesh, TMetrics, TParams, TQe, TSVT, TForcing, TWind, TWalls, TWetDry, TDsgs}
    mesh::TMesh
    metrics::TMetrics
    sp::TParams
    qe::TQe
    SVT::TSVT
    lproject::Bool
    driftmax::Base.RefValue{Float64}
    #
    # The Scott & Polvani stochastic forcing, or `nothing` — which is what every
    # case but that one has. Parameterised rather than Union{Nothing,...} so the
    # RHS and the step limiter specialise on it and a case without forcing pays
    # nothing: sphere_forcing_apply!(..., ::Nothing, ...) inlines to a no-op.
    # Kept next to the other assembled forcings so the constructor stays clear.
    #
    forcing::TForcing
    # A deterministic monthly wind-stress climatology, sampled onto this mesh,
    # or `nothing`.  Parameterised for the same zero-cost disabled path.
    seasonal_wind::TWind
    #
    # Coastline walls (sphere_walls.jl), or `nothing` on a closed shell.
    #
    walls::TWalls
    # Positivity floor, velocity cap, and conservative volume redistribution.
    wetdry::TWetDry
    # The shell DynSGS (sphere_dsgs.jl), or `nothing` (constant ν, the default).
    dsgs::TDsgs
end


#
# R(q). OrdinaryDiffEq calls this once per stage.
#
function _sphere_ode_rhs!(du, u, p::St_sphere_ode_params, t)
    #
    # Shell DynSGS: the first call of a step (the step limiter marked it due) is
    # the one on the step's own state, and sets ν_e for the whole step — from
    # the forcing below as well, which is evaluated once more for it here.
    #
    ds = p.dsgs
    ds === nothing ||
        sphere_dsgs_prepare!(ds, u, p.qe, p.forcing, p.seasonal_wind, t,
                             p.metrics.M, p.mesh.gip2owner, Int(p.mesh.npoin))
    sphere_rhs!(du, u, p.qe, p.mesh, p.metrics, p.sp, p.SVT, ds)
    ds === nothing || (ds.due = false)
    #
    # The forcing and the large-scale dissipation are added to the ASSEMBLED
    # tendency, after the DSS and the M⁻¹ scaling that sphere_rhs! ends with —
    # they are nodal fields, not weak-form integrals. See sphere_forcing.jl.
    # A no-op when the case asked for no forcing.
    #
    sphere_forcing_apply!(du, u, p.qe, p.forcing, Int(p.mesh.npoin))
    seasonal_wind_apply!(du, u, p.seasonal_wind, t, Int(p.mesh.npoin))
    return nothing
end


#
# STAGE LIMITER — the Lagrange projection, after every stage.
#
# Also accumulates max|(φu)·x̂| over the whole run, which is the "how far did the
# discretization try to leave the shell" diagnostic reported at the end.
#
function _sphere_stage_limiter!(u, integrator, p::St_sphere_ode_params, t)
    sphere_wetdry_limit!(u, p.wetdry, p.mesh, p.metrics, t, p.sp)
    if p.lproject
        d = project_momentum_to_sphere!(u, p.mesh; ivar = 2)
        p.driftmax[] = max(p.driftmax[], d)
    end
    apply_sphere_walls!(u, p.walls; ivar = 2)
    _sphere_conform_state!(u, p.sp, p.mesh, p.lproject)
    return nothing
end


#
# STEP LIMITER — the modal filter, then one more projection.
#
# The filter is an L² projection back onto the continuous space and so conserves
# mass exactly, but it does NOT preserve the tangency constraint, hence the
# second projection behind it.
#
function _sphere_step_limiter!(u, integrator, p::St_sphere_ode_params, t)
    sphere_filter!(u, p.mesh, p.metrics, p.sp)
    # The modal projection can undershoot even when every RK stage was positive.
    sphere_wetdry_limit!(u, p.wetdry, p.mesh, p.metrics, t, p.sp)
    p.lproject && project_momentum_to_sphere!(u, p.mesh; ivar = 2)
    apply_sphere_walls!(u, p.walls; ivar = 2)
    _sphere_conform_state!(u, p.sp, p.mesh, p.lproject)
    #
    # Redraw the forcing for the NEXT step, on the state this one just finished
    # — which is the state the next one starts from, so the amplitude of Eq. (5)
    # is normalised against exactly the u the forcing will act on. Once per
    # step, deliberately: the RK stages must all see the same random field.
    #
    sphere_forcing_step!(p.forcing, u, p.mesh, p.metrics, p.sp)
    #
    # The DynSGS stores the state this step ends with — after every limiter, so
    # that its BDF2 sees what the next step really starts from — and marks the
    # next RHS call as the one that sets ν_e.
    #
    sphere_dsgs_step!(p.dsgs, u)
    return nothing
end


#
# Rebuild whatever `inputs[:ode_solver]` names, with our two limiters installed.
#
# The deck stores an already-constructed algorithm (`SSPRK33()`), and the
# limiters are constructor arguments, so the only way to inject them is to
# reconstruct from the type. Every SSPRK integrator takes them positionally as
# `Alg(stage_limiter!, step_limiter!)`.
#
function _sphere_alg_with_limiters(alg)

    hasfield(typeof(alg), :stage_limiter!) && hasfield(typeof(alg), :step_limiter!) ||
        error(string(" # ERROR sphere_time_loop.jl: :ode_solver => ", nameof(typeof(alg)),
                     " has no stage_limiter!/step_limiter!, and the shell needs one.\n",
                     " #   The Lagrange projection P = I - xxᵀ/r² has to run after EVERY RK\n",
                     " #   stage or the next stage evaluates fluxes on an off-manifold state.\n",
                     " #   Use an SSPRK integrator (SSPRK33, SSPRK43, SSPRK54, ...), which is\n",
                     " #   also what the SSP property of the scheme requires."))

    Alg = Base.typename(typeof(alg)).wrapper
    return Alg(_sphere_stage_limiter!, _sphere_step_limiter!)
end


#---------------------------------------------------------------------------------
# The per-step monitor: diagnostics lines and VTK output.
#
# A callable struct rather than a closure so the callback is concretely typed
# and its buffers (ζ, ζ0) are allocated once. The GATING lives in the
# DiscreteCallback's condition (St_sphere_monitor_due below) so that the affect!
# body is entered only on the ~35 print steps and 24 output steps instead of all
# 6913 — the conditions themselves are the old hand-written loop's, unchanged.
#---------------------------------------------------------------------------------
mutable struct St_sphere_monitor{TQ, TMesh, TMetrics, TParams, TIn, TSVT, TPod, TForcing, TWetDry, TDsgs}
    q::TQ
    mesh::TMesh
    metrics::TMetrics
    sp::TParams
    inputs::TIn
    SVT::TSVT
    OUTPUT_DIR::String
    ζ::Vector{Float64}
    ζ0::Vector{Float64}
    mass0::Float64
    ener0::Float64
    npoin::Int
    nsteps::Int
    nprint::Int
    nout::Int
    outdt::Float64
    tnext::Float64
    iout::Int
    verbose::Bool
    #
    # The POD snapshot recorder, or `nothing` when :lpod is off. It carries its
    # OWN sampling clock (src/kernel/rom/pod.jl): the VTK cadence is chosen to
    # keep a movie small, while a decomposition wants snapshots spaced uniformly
    # and densely enough to resolve what it is decomposing, and the two have no
    # reason to agree.
    #
    pod::TPod
    #
    # The stochastic forcing, or `nothing`. Read-only here: the monitor reports
    # the energy input rate it realised, which is the one number that says
    # whether the forcing is doing what the deck asked for. LAST field, after
    # pod, so the positional constructor calls read in wiring order.
    #
    forcing::TForcing
    wetdry::TWetDry
    # the shell DynSGS or `nothing`: a report line, and mu_dsgs in the output
    dsgs::TDsgs
end

#
# Is this step a print step or an output step? Called once per step; keeping the
# test here rather than inside affect! is what stops the integrator from
# entering the callback body 6913 times to do nothing.
#
struct St_sphere_monitor_due{TMon}
    mon::TMon
end

#
# NOTE `mon.verbose` is deliberately NOT part of this test, although only rank 0
# ever prints. The body below reduces the diagnostics across ranks, so it is
# collective, and a condition that was true on rank 0 alone would leave that rank
# waiting inside MPI for ranks that never entered the callback. Whether a step is
# a print step is a property of the STEP, identical everywhere; who prints is
# decided inside.
#
function (due::St_sphere_monitor_due)(u, t, integrator)
    mon   = due.mon
    istep = integrator.stats.naccept
    return (istep % mon.nprint == 0 || istep >= mon.nsteps) ||
           (mon.iout < mon.nout && t >= mon.tnext - 1.0e-9*integrator.dt) ||
           pod_due(mon.pod, t, integrator.dt)
end

_sphere_monitor_state!(mon, u, ::St_sphere_ode_params) = u

function (mon::St_sphere_monitor)(integrator)

    u     = _sphere_monitor_state!(mon, integrator.u, integrator.p)
    t     = integrator.t
    istep = integrator.stats.naccept

    #--- diagnostics. Collective on every rank; printed by whichever one was
    #    handed verbose = true.
    if istep % mon.nprint == 0 || istep >= mon.nsteps
        mass, ener, drift = sphere_diagnostics(u, mon.mesh, mon.metrics)
        # max|ζ| is the instability indicator: for the Galewsky test the
        # height field barely moves while the perturbation grows, so |ζ|
        # rising by orders of magnitude is how the barotropic instability
        # announces itself long before it is visible in h.
        sphere_relative_vorticity!(mon.ζ, u, mon.mesh, mon.metrics, mon.sp)
        ζmax = maximum(abs, mon.ζ)
        dζ   = 0.0
        for ip = 1:mon.npoin
            dζ = max(dζ, abs(mon.ζ[ip] - mon.ζ0[ip]))
        end
        comm = get_mpi_comm()
        if MPI.Comm_size(comm) > 1
            ζmax = MPI.Allreduce(ζmax, MPI.MAX, comm)
            dζ   = MPI.Allreduce(dζ,   MPI.MAX, comm)
        end
        if get(mon.inputs, :lmin_h_diagnostic, false)
            # The shell state stores geopotential and Cartesian geopotential momentum.
            g = get(mon.inputs, :sphere_gravity, get(mon.inputs, :galewsky_gravity, 9.80616))
            hmin = minimum(@view u[1:mon.npoin, 1])/g
            # the velocity the case advects with (sphere_speed)
            φw = eltype(u)(g*get(mon.inputs, :swe_velocity_wet_depth, 0.0))
            umax = maximum(sphere_speed(u[ip,1], sqrt(u[ip,2]^2 + u[ip,3]^2 + u[ip,4]^2), φw)
                           for ip in 1:mon.npoin)
            if MPI.Comm_size(comm) > 1
                hmin = MPI.Allreduce(hmin, min, comm)
                umax = MPI.Allreduce(umax, max, comm)
            end
            # the Courant number the step is running at now (collective)
            cflnow = sphere_cfl_number(u, mon.mesh, mon.metrics, integrator.dt; φwet = φw)
            mon.verbose && @printf(" #   t = %.1f s (%.3f d): min(h) = %.8g m, max|u| = %.8g m/s, CFL = %.3f\n",
                                   t, t/86400, hmin, umax, cflnow)
        end
        if mon.verbose
            @printf(" #   step %6d  t = %10.1f s (%6.3f d)  δmass/mass = %9.2e  δE/E = %9.2e  |(φu)·x̂| = %9.2e  max|ζ| = %9.3e  max|ζ-ζ₀| = %9.3e%s\n",
                    istep, t, t/86400, (mass-mon.mass0)/mon.mass0, (ener-mon.ener0)/mon.ener0,
                    drift, ζmax, dζ, sphere_forcing_report(mon.forcing))
            flush(stdout)
        end
        report_sphere_wetdry!(mon.wetdry, mon.verbose)
        sphere_dsgs_report!(mon.dsgs, mon.verbose)
        # mass is a reduced quantity, so this fires on every rank at once.
        isfinite(mass) || error(" # ERROR sphere_time_loop.jl: the solution has gone non-finite. Reduce :cfl, or switch on :lfilter and/or :lvisc (with :μ > 0).")
    end

    #--- output
    if t >= mon.tnext - 1.0e-9*integrator.dt && mon.iout < mon.nout
        mon.iout += 1
        # _sphere_write! reads q.qn (through user_uout!), and the integrator
        # works on its own copy of the state, so refresh it first.
        copyto!(mon.q.qn, u)
        sphere_relative_vorticity!(mon.ζ, u, mon.mesh, mon.metrics, mon.sp)
        extra = mon.dsgs === nothing ? ("vorticity" => mon.ζ,) :
                ("vorticity" => mon.ζ,
                 "mu_dsgs" => sphere_dsgs_nodal!(mon.dsgs, mon.mesh.connijk,
                                                 Int(mon.mesh.nelem), Int(mon.mesh.ngl),
                                                 mon.sp.dss1))
        _sphere_write!(mon.q, mon.mesh, mon.inputs, mon.OUTPUT_DIR, mon.iout, t, mon.SVT;
                       verbose = mon.verbose, extra = extra, dsgs = mon.dsgs)
        mon.tnext += mon.outdt
    end

    #--- POD snapshot. Nothing is written: the snapshots are held in memory and
    #    decomposed once, after the last step (pod_finalize! below).
    if mon.pod !== nothing && pod_due(mon.pod, t, integrator.dt)
        # mon.ζ holds the vorticity of whichever earlier step last needed it, so
        # it has to be refreshed here even though the branches above may have
        # just done so — this step is not necessarily one of theirs.
        mon.pod.lvort && sphere_relative_vorticity!(mon.ζ, u, mon.mesh, mon.metrics, mon.sp)
        pod_record!(mon.pod, u, t, mon.mesh; ζ = mon.ζ)
    end

    return nothing
end


#---------------------------------------------------------------------------------
# sphere_time_loop!(mesh, metrics, sp, q, inputs, OUTPUT_DIR)
#
# Advances q from :tinit to :tend and writes VTK output. Returns the final time.
#---------------------------------------------------------------------------------
function sphere_time_loop!(mesh::St_mesh,
                           metrics::St_sphere_metrics,
                           sp::St_sphere_params,
                           q,
                           inputs,
                           OUTPUT_DIR::String;
                           verbose = true)
    #
    # FUNCTION BARRIER. `inputs` is a Dict{Symbol,Any} (or a NamedTuple), so
    # inputs[:SOL_VARS_TYPE] is inferred as Any; passing it positionally into
    # _sphere_march! specializes the marching code on its concrete type instead
    # of compiling the whole loop against Any.
    #
    return _sphere_march!(mesh, metrics, sp, q, inputs, OUTPUT_DIR,
                          inputs[:SOL_VARS_TYPE]; verbose = verbose)
end


function _sphere_march!(mesh::St_mesh,
                        metrics::St_sphere_metrics,
                        sp::St_sphere_params,
                        q,
                        inputs,
                        OUTPUT_DIR::String,
                        SVT;
                        verbose = true)

    neqs::Int  = Int(sp.neqs)
    npoin::Int = Int(mesh.npoin)

    #
    # Read out of `inputs` ONCE, into DECLARED locals. `inputs` is a
    # Dict{Symbol,Any}, so `Float64(inputs[:tend])` is a dynamic call and infers
    # ::Any all by itself — the `::Float64` declaration is what actually pins it
    # down, not the conversion. Δt matters most: it multiplies the RHS in every
    # stage of every step, so an ::Any Δt boxes each of those products.
    #
    t::Float64    = Float64(get(inputs, :tinit, 0.0))
    tend::Float64 = Float64(inputs[:tend])

    lproject = get(inputs, :llagrange_projection, true) == true

    #--- time step
    #
    # :lcfl_dt (default true) selects the CFL step; set it false to use the
    # deck's :Δt. This is an EXPLICIT switch rather than "omit :Δt and you get
    # the CFL step", because mod_inputs_user_inputs! fills a missing :Δt with
    # 0.1 s (mod_inputs.jl) — so an absent :Δt is indistinguishable from a
    # deliberate 0.1, and taking it literally here silently turns a one-day run
    # into 864 000 steps.
    #
    cfl::Float64 = Float64(get(inputs, :cfl, 0.35))
    lcfl         = get(inputs, :lcfl_dt, true) == true

    # the largest artificial viscosity in play, for the diffusive branch of the
    # CFL condition (0 when :lvisc is off, and then that branch is skipped).
    # With the shell DynSGS :μ holds multipliers, not m²/s, and the coefficient
    # is held below the explicit limit element by element instead, by
    # :dsgs_stab_cap (on by default on the shell; sphere_dsgs.jl), so that
    # branch is skipped too.
    ldsgs = sp.lvisc && get(inputs, :visc_model, nothing) isa DSGS_SW
    μmax::Float64 = ldsgs ? 0.0 : Float64(maximum(sp.μ))

    local Δt::Float64
    if lcfl
        Δt = sphere_cfl_dt(q.qn, mesh, metrics; cfl = cfl, μmax = μmax)
    else
        haskey(inputs, :Δt) && Float64(inputs[:Δt]) > 0 ||
            error(" # ERROR sphere_time_loop.jl: :lcfl_dt => false requires a positive :Δt in user_inputs.jl.")
        Δt = Float64(inputs[:Δt])
    end

    step_count = (tend - t)/Δt
    nsteps::Int = max(1, haskey(inputs, :_sphere_forest) ? round(Int, step_count) : ceil(Int, step_count))
    Δt          = (tend - t)/nsteps     # land exactly on tend

    #
    # A guard, not a limit: an accidental Δt (see above) turns into hours of
    # silent grinding, which is far worse than an error that says what to do.
    #
    maxsteps = Int(get(inputs, :max_steps, 500_000))
    nsteps <= maxsteps ||
        error(string(" # ERROR sphere_time_loop.jl: ", nsteps, " steps requested (Δt = ", Δt,
                     " s to t = ", tend, " s), above :max_steps = ", maxsteps, ".\n",
                     " #   Set :lcfl_dt => true to take the CFL step (",
                     @sprintf("%.2f", sphere_cfl_dt(q.qn, mesh, metrics; cfl = cfl, μmax = μmax)),
                     " s here), or raise :max_steps if you really mean it."))

    history = haskey(inputs, :_sphere_dsgs_history) ? pop!(inputs, :_sphere_dsgs_history) : nothing
    if history !== nothing && !isapprox(Δt, history.h; rtol=1e-12, atol=0)
        error("DynSGS BDF2 restart requires the saved step $(history.h) s, got $Δt s")
    end

    #--- the integrator, with the projection and the filter installed
    haskey(inputs, :ode_solver) ||
        error(" # ERROR sphere_time_loop.jl: :ode_solver is missing from user_inputs.jl.")
    alg = _sphere_alg_with_limiters(inputs[:ode_solver])

    #
    # Fixed-step, always. The SSPRK schemes carry no embedded error estimate, and
    # Δt here is the CFL step of an explicit scheme rather than an accuracy
    # choice, so there is nothing for a step controller to control.
    #
    get(inputs, :ode_adaptive_solver, false) == true &&
        @warn " # sphere_time_loop.jl: :ode_adaptive_solver is ignored on the shell; the CFL step is fixed."

    #--- output times
    nout   = Int(get(inputs, :ndiagnostics_outputs, 10))
    outdt  = get(inputs, :_sphere_outdt, nout > 0 ? (tend - t)/nout : Inf)
    tnext  = get(inputs, :_sphere_tnext, t + outdt)
    iout   = get(inputs, :_sphere_iout, 0)
    nprint = Int(get(inputs, :ndiagnostics_prints, max(1, nsteps ÷ 20)))

    # With a fixed Δt (:lcfl_dt => false) :cfl plays no part: report the Courant
    # number that Δt gives on the starting state instead (collective).
    cfl0 = lcfl ? cfl : sphere_cfl_number(q.qn, mesh, metrics, Δt)

    if verbose
        println(" # ")
        println(" # TIME INTEGRATION (", nameof(typeof(alg)), ", projection every stage) ..........")
        @printf(" #   Δt = %.4f s%s ; %d steps to t = %.1f s (%.3f days) ; CFL = %.3f%s\n",
                Δt, lcfl ? "" : " (fixed, :lcfl_dt => false)", nsteps, tend, tend/86400, cfl0,
                lcfl ? "" : @sprintf(" at the start (Δt max(|u| + √φ)/Δmin, Δmin = %.4g m)", metrics.Δmin))
        println(" #   filter: ", sp.lfilter ? "ON" : "OFF")
        if ldsgs
            @printf(" #   artificial viscosity: ON, shell DynSGS (DSGS_SW): ν_e per element times [%s] per equation\n",
                    join((@sprintf("%.3g", ν) for ν in sp.μ), ", "))
        elseif sp.lvisc
            @printf(" #   artificial viscosity: ON, ν = [%s] m²/s per equation\n",
                    join((@sprintf("%.3g", ν) for ν in sp.μ), ", "))
        else
            println(" #   artificial viscosity: OFF")
        end
        sp.lfilter || sp.lvisc ||
            @warn " # sphere_time_loop.jl: BOTH :lfilter and :lvisc are off. The inviscid unfiltered shell solution grows grid-scale modes and is expected to blow up (Marras/Kopera/Giraldo 2015, section 4.2)."
    end

    # relative vorticity: the field the Galewsky test is judged on. h barely
    # moves while the instability develops, so a height plot makes the roll-up
    # nearly invisible; ζ shows it.
    ζ  = zeros(Float64, npoin)
    # ζ at t=0, so the diagnostics can report the PERTURBATION vorticity.
    # max|ζ| alone is dominated by the jet's own shear (~1e-4 everywhere in the
    # band from the start) and barely moves; max|ζ-ζ₀| isolates what the
    # instability is actually doing and grows by orders of magnitude.
    ζ0 = zeros(Float64, npoin)

    wetdry = build_sphere_wetdry(inputs, eltype(q.qn); verbose = verbose)
    sphere_wetdry_limit!(q.qn, wetdry, mesh, metrics, t, sp)
    mass0, ener0, _ = sphere_diagnostics(q.qn, mesh, metrics)

    #
    # POD. `nothing` unless the deck sets :lpod => true, in which case this
    # allocates the snapshot buffers and reports what it will sample.
    #
    pod = pod_recorder(inputs, mesh, t, tend;
                       verbose = verbose, dt_step = Δt,
                       qvars = q.qvars, qoutvars = q.qoutvars, neqs = neqs,
                       nsd = 2, lshell = true)

    # the initial condition
    sphere_relative_vorticity!(ζ, q.qn, mesh, metrics, sp)
    copyto!(ζ0, ζ)
    initial = ldsgs && history === nothing ?
              (qnm1=q.qn, qnm2=q.qn, nhist=1, h=Δt) : history
    _sphere_write!(q, mesh, inputs, OUTPUT_DIR, 0, t, SVT; verbose = verbose, dsgs = initial,
                   lwrite = get(inputs, :lwrite_initial, true) == true,
                   extra = ("vorticity" => ζ,))

    # The first snapshot, taken here rather than in the callback because the
    # callback only runs after a step. `pod_due` is what decides: a deck that
    # asked for a POD window starting later than :tinit — to leave a transient
    # out of the decomposition — is not due yet and records nothing.
    pod_due(pod, t, Δt) && pod_record!(pod, q.qn, t, mesh; ζ = ζ)

    #
    # The stochastic forcing, if the deck asked for one. Built here because it
    # normalises its amplitude over Δt (Eq. 5 of sphere_forcing.jl), which is
    # only known once the CFL step above has been taken. `nothing` otherwise.
    #
    forcing = build_sphere_forcing(mesh, metrics, sp, inputs; Δt = Δt, verbose = verbose)
    seasonal_wind = build_seasonal_wind(mesh, inputs; verbose = verbose)

    #
    # Coastline walls, if the deck asked for them and the grid has a boundary.
    # Applied to the initial state too, so the first stage starts with no flow
    # into the coast.
    #
    walls = build_sphere_walls(mesh, inputs; verbose = verbose, metrics = metrics)
    apply_sphere_walls!(q.qn, walls; ivar = 2)

    #
    # The shell DynSGS (sphere_dsgs.jl), or `nothing`. After the walls: its
    # residual leaves out the wall reaction, and its history starts from the
    # state the first step starts from.
    #
    dsgs = build_sphere_dsgs(mesh, metrics, inputs, q.qn, Δt, walls;
                             TF = eltype(q.qn), neqs = neqs, verbose = verbose)
    _restore_sphere_history!(dsgs, history; verbose=verbose)
    dsgs === nothing || dsgs_run_stats_reset!()

    params = St_sphere_ode_params(mesh, metrics, sp, q.qe, SVT, lproject, Ref(0.0),
                                  forcing, seasonal_wind, walls, wetdry, dsgs)

    #
    # Build the FIRST forcing field here. The step limiter prepares the field for
    # the next step, so without this the first step would be forced by the zeros
    # the struct was allocated with — on a case that starts from rest, a wasted
    # step and a discontinuity in the injection rate at step 2.
    #
    sphere_forcing_step!(forcing, q.qn, mesh, metrics, sp)

    monitor = St_sphere_monitor(q, mesh, metrics, sp, inputs, SVT, OUTPUT_DIR,
                                ζ, ζ0, mass0, ener0, npoin, nsteps, nprint,
                                nout, outdt, tnext, iout, verbose, pod, forcing,
                                wetdry, dsgs)

    # save_positions = (false,false): the monitor only reads the state, so there
    # is no need to snapshot it around the callback.
    cb = DiscreteCallback(St_sphere_monitor_due(monitor), monitor;
                          save_positions = (false, false))

    u0, ode_params = if get(inputs, :ljacc, false)
        _sphere_jacc_setup(params, q.qn, inputs)
    else
        copy(q.qn), params
    end
    prob = ODEProblem{true, FullSpecialize}(_sphere_ode_rhs!, u0, (t, tend), ode_params)

    solution = solve(prob, alg;
                     dt             = Δt,
                     adaptive       = false,
                     callback       = cb,
                     save_everystep = false,
                     save_start     = false,
                     saveat         = Float64[])

    walls === nothing || !verbose ||
        @printf(" #   coast walls: largest wall-normal momentum removed in one stage = %.3e\n", walls.removed[])
    if dsgs !== nothing
        # collective: the running maxima of SGS.jl, reduced over the ranks
        st = dsgs_run_stats(get_mpi_comm())
        verbose && @printf(" #   shell DynSGS over the run: max normalized residual r = %.3g 1/s, max ν_e = %.4g m²/s\n",
                           st[1], st[2])
    end

    if haskey(inputs, :_sphere_forest)
        inputs[:_sphere_iout] = monitor.iout
        inputs[:_sphere_tnext] = monitor.tnext
        if dsgs !== nothing
            inputs[:_sphere_dsgs_history] = (qnm1=dsgs.qnm1, qnm2=dsgs.qnm2, nhist=dsgs.nhist, h=dsgs.h)
        end
    end
    copyto!(q.qn, solution.u[end])
    tfinal = Float64(solution.t[end])

    #
    # DID IT ACTUALLY GET THERE?
    #
    # When the solution blows up, OrdinaryDiffEq does not throw: it stops early
    # and RETURNS, with a retcode saying why (:DtNaN, :Unstable, :MaxIters …).
    # Without this check the run then printed
    #
    #   # TIME INTEGRATION ......... DONE
    #   #   final: t = 173274.9 s ; δmass/mass = -6.643e+144 ; δE/E = NaN
    #
    # — the word DONE on a solution that had gone to NaN a day short of :tend.
    # The diagnostics callback only catches it if a print step happens to fall
    # after the blow-up and before the integrator gives up, which is a race:
    # here the last print was at 1.736 d, the run died at 2.005 d, and nothing
    # said so. An early stop is a FAILURE and has to be reported as one.
    #
    if !successful_retcode(solution)
        error(string(" # ERROR sphere_time_loop.jl: the integration stopped at t = ",
                     @sprintf("%.1f", tfinal), " s of the requested ", @sprintf("%.1f", tend),
                     " s (retcode :", solution.retcode, ").\n",
                     " #   The solution blew up. On the shell that almost always means too\n",
                     " #   little stabilisation rather than too large a step, so try, in order:\n",
                     " #     * :lfilter => true — the modal filter damps ALL the fields;\n",
                     " #     * :ivisc_equations => [1,2,3,4] — with the filter off, leaving the\n",
                     " #       continuity equation out gives φ no dissipation at all, and CG\n",
                     " #       has no upwinding to supply any;\n",
                     " #     * a larger :μ, or a smaller :cfl if the step really is the problem."))
    end

    #
    # THE DECOMPOSITION, once the run is over and the snapshots are all in.
    # After the retcode check above on purpose: a run that blew up has a
    # snapshot set that ends in whatever the blow-up looked like, and a POD of
    # that describes the failure rather than the flow.
    #
    pod_finalize!(pod, mesh, metrics.M, OUTPUT_DIR; verbose = verbose)

    # Collective, so outside the verbose gate: sphere_diagnostics reduces across
    # ranks and calling it on rank 0 alone would hang the others.
    mass, ener, drift = sphere_diagnostics(q.qn, mesh, metrics)
    driftmax = params.driftmax[]
    MPI.Comm_size(get_mpi_comm()) > 1 &&
        (driftmax = MPI.Allreduce(driftmax, MPI.MAX, get_mpi_comm()))

    if verbose
        println(" # TIME INTEGRATION ............................................ DONE")
        @printf(" #   final: t = %.1f s ; δmass/mass = %.3e ; δE/E = %.3e ; max drift removed = %.3e\n",
                tfinal, (mass-mass0)/mass0, (ener-ener0)/ener0, driftmax)
        # Where the results are. Repeated here so the location is on screen at
        # the end of the run instead of only next to the individual writes.
        println(" # Output written to: ", abspath(OUTPUT_DIR))
        ext = MPI.Comm_size(get_mpi_comm()) > 1 ? ".pvtu" : ".vtu"
        get(inputs, :lwrite_initial, true) == true &&
            println(" #   sphere_grid_ho", ext, "   grid + initial condition")
        @printf(" #   sphere_0001..%04d%s   %d output time%s\n",
                monitor.iout, ext, monitor.iout, monitor.iout == 1 ? "" : "s")
    end

    return tfinal
end


#
# Refresh the primitive output fields through the case's own user_uout! and
# write one VTK file. Numbered files, one per output time, as the flat cases do.
#
function _sphere_write!(q, mesh::St_mesh, inputs, OUTPUT_DIR::String,
                        iout::Int, t::Float64, SVT; verbose = true, lwrite = true,
                        extra = nothing, dsgs = nothing)

    lwrite || return nothing

    # λ and φ let user_uout! write the velocity PROJECTED ONTO THE SHELL
    # (zonal, meridional, radial) instead of raw Cartesian components.
    for ip = 1:mesh.npoin
        user_uout!(ip, SVT, @view(q.qout[ip,:]), @view(q.qn[ip,:]), @view(q.qe[ip,:]);
                   lon = mesh.lon[ip], lat = mesh.lat[ip])
    end

    fname = iout == 0 ? "sphere_grid_ho" : @sprintf("sphere_%04d", iout)
    if haskey(inputs, :_sphere_forest)
        JeGeom.save_forest(inputs[:_sphere_forest], joinpath(OUTPUT_DIR, fname * ".p4est"))
    end
    write_vtk_sphere_grid(mesh, fname, OUTPUT_DIR; q = q, extra = extra,
                          time = t, dsgs = dsgs, verbose = false)

    # Print the FULL path, as the flat cases do in write_output (" # writing
    # <OUTPUT_DIR>/iter_N.pvtu ... DONE"). `abspath` because :output_dir is
    # typically relative ("./output"), so the bare string does not tell you
    # where the file actually landed.
    verbose && @printf(" #   writing %s%s at t = %.1f s ... DONE\n",
                       joinpath(abspath(OUTPUT_DIR), fname),
                       MPI.Comm_size(get_mpi_comm()) > 1 ? ".pvtu" : ".vtu", t)
    return nothing
end
