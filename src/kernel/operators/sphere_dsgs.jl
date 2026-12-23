#---------------------------------------------------------------------------------
# sphere_dsgs.jl
#
# Residual-based DynSGS viscosity for the shallow-water equations on the
# spherical shell, q = [φ, φu_x, φu_y, φu_z], φ = g h. Selected on a shell case
# with
#
#   :lvisc           => true,
#   :visc_model      => DSGS_SW(),
#   :μ               => [1.0, 1.0, 1.0, 1.0],   # per-equation multipliers of ν_e
#   :ivisc_equations => [1, 2, 3, 4],          # which equations are diffused
#
# With :visc_model => DSGS_SW() the :μ entries are dimensionless multipliers of
# the element coefficient ν_e below, as in the flat DSGS_SW cases; with any other
# model they stay the constant viscosities in m²/s that sphere_rhs.jl always took.
#
# It is the coefficient of the flat shallow-water kernel
# (compute_dsgs_viscosity!(::DSGS_SW, ::NSD_2D) in src/kernel/physics/SGS.jl,
# DSGS.md §1), carried to the shell's own right-hand side:
#
#   ν_e = max( C_min Δ λ ,  min( C_max Δ λ ,  C_1 Δ² cut( max_{i∈e} r_i ) ) ),
#   μ_k ν_e ≤ stab Δx_e²/Δt           (:dsgs_stab_cap => stab, default 0.15; 0: off)
#
#   Δ    the shortest corner-to-corner chord of the element divided by N + 1
#        (the flat kernels' Δelem/ngl, from the 3-D coordinates);
#   Δx_e the element's viscous length, Δx_e² = c_ref/ρ_e: ρ_e is the largest
#        eigenvalue of the element's own viscous operator for ν = 1 (the weak
#        Laplace-Beltrami form of sphere_rhs.jl over the element's share of the
#        lumped mass) and c_ref the same ρ·gap² of a flat square element, so Δx_e
#        is the smallest LGL gap of a square element and shorter on a sheared or
#        tapered one. ν Δt/Δx_e² is the element's viscous number, the stab of
#        the flat kernels' stab·Δx²/Δt, and since the element shares of the mass
#        add up to the assembled mass, the assembled viscous operator's spectral
#        radius is at most max_e c_ref ν_e/Δx_e². At degree 4 c_ref = 10.93, and
#        SSPRK33 integrates a diffusion up to a viscous number of 0.23 on the real
#        axis; at 0.15 it keeps the whole interval |Im z| ≤ √3 of the inviscid
#        scheme (0.2 cuts it to 0.95), hence the default. The cap is not a
#        formality: C_max Δ λ ignores the shape of the element, and on the 100 km
#        North Atlantic mesh the most sheared coastal element (Bay of Campeche)
#        has Δx_e = 5.6 km for a smallest gap of 17 km, an SSPRK33 limit of
#        1.6e4 m²/s at Δt = 600 s, which C_max Δ λ passes at λ = 1.7 m/s.
#        The cap holds for the viscosity applied, μ_k ν_e with μ_k the largest
#        :μ multiplier of the diffused equations;
#   λ    max_{i∈e} ( |m_i|/max(φ_i, φ_wet) + √φ_i ), the wave speed with the
#        velocity desingularized at φ_wet = g h_wet (:dsgs_swe_hmin, g the
#        shell's :sphere_gravity), so that a film node with a large |m|/φ does
#        not set the cap;
#   r_i  the normalized element residual at node i,
#
#        r_i = max( |R_φ,i| / n_φ ,  |P R_m,i| / n_m ),
#        R_i = ∂ₜq_i + (∇ₛ·F − S)_i^e − f_i ,
#
#        with ∂ₜq the BDF2 of the step states (qⁿ, qⁿ⁻¹, qⁿ⁻²), (∇ₛ·F − S)^e
#        the strong surface divergence and source of THIS element at its node
#        (the element's weak RHS over its own lumped mass, DSGS.md §1.2), and f
#        the nodal forcing the time loop adds after the assembly (wind stress,
#        dry relaxation, stochastic forcing), so that a steadily forced flow is
#        not read as unresolved.
#
#        P keeps the part of the momentum residual the equations constrain
#        nothing about. The Cartesian momentum flux of the moving fluid has a
#        RADIAL divergence, the centripetal term φ|u|²/R, that the Lagrange
#        projection removes after every stage: it is the constraint force that
#        keeps the momentum on the shell, not an error. P removes it, and at a
#        free-slip coast node also the wall-normal part (removed by the wall
#        condition after every stage); at a no-slip corner it removes all of
#        R_m. R_φ is kept everywhere: an outcrop is a mass problem, and
#        on a coast is where it forms. R_m is ONE vector with one norm: its
#        Cartesian components are arbitrary on the shell.
#
#   n_φ, n_m  the L∞ spreads of the departures δφ = φ − φe and δm = m − me from
#        the case's reference state qe, over the domain (:dsgs_norms =>
#        "domain", the default, reduced over the ranks; "rank" without the
#        reduction) or over the element ("element"), floored at the
#        still-water scales φ_s and φ_s √φ_s (φ_s the mean geopotential, at
#        least φ_wet) times 10⁻³·_DSGS_RELMUL — that is, at φ_s and φ_s√φ_s
#        themselves with the default :dsgs_rel => 1 (SGS.jl).
#
# THE COEFFICIENT IS COMPUTED ONCE PER STEP. The step limiter stores the state
# it leaves behind (sphere_dsgs_step!) and marks the next RHS call as due. With
# OrdinaryDiffEq's SSPRK integrators that next call is the first one of the
# following step, on that same state at τ = 0 (perform_step! starts with
# f(uprev, t)), so the BDF2 is taken on step-level states only and its error
# is O(Δt²) — the :dsgs_freeze_stage of the flat kernels. The other stages of
# the step reuse ν_e. Until 1 + max(2, :dsgs_hold_steps) states are stored
# (after a start or a restart) the residual is held at zero and ν_e is the
# C_min floor.
#
# WHERE ν_e IS APPLIED. In _sphere_visc_el! (sphere_rhs.jl), which scales the
# per-equation multiplier μ[ieq] by ν_e of the element: the weak
# Laplace-Beltrami term -∫∇ₛψ·(μ[ieq] ν_e ∇ₛq). Within the element loop of
# _sphere_rhs_kernel!, ν_e is computed (on a due call) right after the
# element's own divergence and before its viscous term, so the assembly stays
# a single pass and needs no exchange: the residual is element-local.
#---------------------------------------------------------------------------------

export St_sphere_dsgs, build_sphere_dsgs, sphere_dsgs_step!, sphere_dsgs_report!

mutable struct St_sphere_dsgs{TF}
    C1     ::TF
    Cmax   ::TF
    Cmin   ::TF
    cutoff ::TF
    lelement ::Bool                # :dsgs_norms == "element"
    lglobal  ::Bool                # domain norms reduced over the ranks
    rank   ::Int                   # this rank, for the owned-node sums
    hold   ::Int                   # states needed before the residual counts
    φwet   ::TF                    # g h_wet
    h      ::TF                    # Δt of the BDF2
    Δ      ::Vector{TF}            # nelem
    μstab  ::Vector{TF}            # nelem: stab Δx_e²/(Δt μ_k) (Inf when off)
    ν      ::Vector{TF}            # nelem: the coefficient of the current step
    qn     ::Matrix{TF}            # npoin × 4 step states
    qnm1   ::Matrix{TF}
    qnm2   ::Matrix{TF}
    nhist  ::Int
    due    ::Bool
    fnod   ::Matrix{TF}            # npoin × 4 nodal forcing at the due call
    del    ::Array{TF,3}           # ngl × ngl × 4 element (∇ₛ·F − S) scratch
    xhat   ::Matrix{TF}            # 3 × npoin unit radial vector
    wn     ::Matrix{TF}            # 3 × npoin unit wall normal (0 off the wall)
    corner ::Vector{Bool}          # npoin: no-slip corner node
    nφ     ::TF                    # domain norms of the current evaluation
    nm     ::TF
    νnode  ::Vector{TF}            # npoin, for output
    # running diagnostics between two reports (rank-local)
    νmax   ::TF
    rmax   ::TF
    νsum   ::TF
    ncap   ::Int
    nstab  ::Int
    nel    ::Int
end

# Corner-chord element scale and smallest LGL gap, from the 3-D coordinates
# (mesh.Δelem and _dsgs_elem_gap of rhs.jl use x and y only).
function _sphere_dsgs_geometry(connijk, crd, nelem::Int, ngl::Int, ::Type{TF}) where {TF}
    Δ   = zeros(TF, nelem)
    gap = fill(TF(Inf), nelem)
    d(a, b) = TF(sqrt((crd[1,a]-crd[1,b])^2 + (crd[2,a]-crd[2,b])^2 + (crd[3,a]-crd[3,b])^2))
    @inbounds for iel = 1:nelem
        c1 = connijk[iel,1,1]; c2 = connijk[iel,ngl,1]
        c3 = connijk[iel,ngl,ngl]; c4 = connijk[iel,1,ngl]
        Δ[iel] = min(d(c1,c2), d(c2,c3), d(c3,c4), d(c4,c1))/ngl
        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j]
            i < ngl && (gap[iel] = min(gap[iel], d(ip, connijk[iel,i+1,j])))
            j < ngl && (gap[iel] = min(gap[iel], d(ip, connijk[iel,i,j+1])))
        end
    end
    return Δ, gap
end

# ρ_e, the largest eigenvalue of the element's own viscous operator for ν = 1:
# M_e⁻¹K_e, with K_e[a,b] = Σ_n ω_n J_n ∇ₛψ_a·∇ₛψ_b the weak Laplace-Beltrami
# form of _sphere_visc_el! and M_e = diag(ω_n J_n) the element's share of the
# lumped mass. The assembled mass is the sum of those shares, so
# vᵀKv = Σ_e ν_e v_eᵀK_e v_e ≤ max_e(ν_e ρ_e) vᵀMv: the spectral radius of the
# assembled M⁻¹K is at most max_e ν_e ρ_e, whatever the shape of the elements.
function _sphere_visc_rho(Je, dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                          dψ, ω, nelem::Int, ngl::Int, ::Type{TF}) where {TF}
    n  = ngl*ngl
    K  = zeros(Float64, n, n)
    gx = zeros(Float64, n); gy = zeros(Float64, n); gz = zeros(Float64, n)
    d  = zeros(Float64, n)
    ρ  = zeros(TF, nelem)
    @inbounds for iel = 1:nelem
        fill!(K, 0.0)
        for l = 1:ngl, k = 1:ngl                    # quadrature node (k, l)
            a1x = dξdx[iel,k,l]; a1y = dξdy[iel,k,l]; a1z = dξdz[iel,k,l]
            a2x = dηdx[iel,k,l]; a2y = dηdy[iel,k,l]; a2z = dηdz[iel,k,l]
            w = Float64(ω[k]*ω[l]*Je[iel,k,l])
            d[k + (l-1)*ngl] = w
            fill!(gx, 0.0); fill!(gy, 0.0); fill!(gz, 0.0)
            for i = 1:ngl                           # ∂ξψ_(i,l) at (k, l)
                a = i + (l-1)*ngl
                gx[a] += dψ[i,k]*a1x; gy[a] += dψ[i,k]*a1y; gz[a] += dψ[i,k]*a1z
            end
            for j = 1:ngl                           # ∂ηψ_(k,j) at (k, l)
                a = k + (j-1)*ngl
                gx[a] += dψ[j,l]*a2x; gy[a] += dψ[j,l]*a2y; gz[a] += dψ[j,l]*a2z
            end
            for b = 1:n, a = 1:n
                K[a,b] += w*(gx[a]*gx[b] + gy[a]*gy[b] + gz[a]*gz[b])
            end
        end
        for b = 1:n, a = 1:n
            K[a,b] /= sqrt(d[a]*d[b])
        end
        ρ[iel] = TF(eigmax(Symmetric(K)))
    end
    return ρ
end

"""
    build_sphere_dsgs(mesh, metrics, inputs, q0, Δt, walls; TF, verbose) -> St_sphere_dsgs or nothing

The shell DynSGS of a case with `:lvisc => true` and `:visc_model => DSGS_SW()`,
or `nothing` (the constant-ν path of sphere_rhs.jl, unchanged). `q0` is the state
the run starts from, `walls` the St_sphere_walls of the case or `nothing`.
"""
function build_sphere_dsgs(mesh, metrics, inputs, q0::AbstractMatrix, Δt::Real, walls;
                           TF = Float64, neqs::Int = 4, verbose::Bool = true)
    get(inputs, :lvisc, false) == true || return nothing
    get(inputs, :visc_model, nothing) isa DSGS_SW || return nothing

    lowercase(string(get(inputs, :dsgs_sensor, "residual"))) == "residual" ||
        error(" # ERROR sphere_dsgs.jl: the shell DynSGS has the residual sensor only (:dsgs_sensor => \"residual\").")
    Int(get(inputs, :dsgs_bdf_order, 2)) == 2 ||
        error(" # ERROR sphere_dsgs.jl: the shell DynSGS takes the BDF2 time difference only (:dsgs_bdf_order => 2).")
    get(inputs, :ldsgs_nodal, false) == true &&
        error(" # ERROR sphere_dsgs.jl: the shell DynSGS has the element form only (:ldsgs_nodal => false).")
    # :dsgs_freeze_stage does not apply: the coefficient is always computed once
    # per step here (see the header), whatever the flat default for DSGS_SW is.
    neqs == 4 ||
        error(" # ERROR sphere_dsgs.jl: the shell DynSGS is for the 4-equation shallow-water state [φ, φu, φv, φw] (this case has ", neqs, ").")

    norms = lowercase(string(get(inputs, :dsgs_norms, "domain")))
    norms in ("domain", "rank", "element") ||
        error(" # ERROR sphere_dsgs.jl: :dsgs_norms must be \"domain\", \"rank\" or \"element\".")

    g     = TF(get(inputs, :sphere_gravity, 9.80616))
    hwet  = TF(get(inputs, :dsgs_swe_hmin, 1.0e-3))
    C1    = TF(get(inputs, :dsgs_C1, 1.0))
    Cmax  = TF(get(inputs, :dsgs_Cmax, 0.5))
    Cmin  = TF(get(inputs, :dsgs_Cmin, 0.0))
    cut   = TF(get(inputs, :dsgs_cutoff, 0.0))
    stab  = TF(get(inputs, :dsgs_stab_cap, 0.15))
    hold  = max(2, Int(get(inputs, :dsgs_hold_steps, 2))) + 1
    min(C1, Cmax, Cmin, cut, stab, hwet) >= 0 ||
        error(" # ERROR sphere_dsgs.jl: the DynSGS constants must be non-negative.")
    # the floor factor of the normalization (SGS.jl, _dsgs_denom); the flat
    # kernels set it once per RHS call from the same key
    _DSGS_RELMUL[] = 1.0e3*Float64(get(inputs, :dsgs_rel, 1.0))

    nelem = Int(mesh.nelem); ngl = Int(mesh.ngl); npoin = Int(mesh.npoin)
    crd = mesh.coords
    Δ, gap = _sphere_dsgs_geometry(mesh.connijk, crd, nelem, ngl, TF)
    # The stability cap, stab·Δx_e²/Δt with Δx_e the element's viscous length
    # (see the header): Δx_e² = c_ref/ρ_e, c_ref = ρ·gap² of the flat square
    # element of the same degree.
    ρ = _sphere_visc_rho(metrics.Je, metrics.dξdx, metrics.dξdy, metrics.dξdz,
                         metrics.dηdx, metrics.dηdy, metrics.dηdz, metrics.dψ, metrics.ω,
                         nelem, ngl, TF)
    o1 = ones(TF, 1, ngl, ngl); o0 = zeros(TF, 1, ngl, ngl)
    cref = _sphere_visc_rho(o1, o1, o0, o0, o0, o1, o0,
                            metrics.dψ, metrics.ω, 1, ngl, TF)[1]*(metrics.ξ[2] - metrics.ξ[1])^2
    Δx = [sqrt(cref/r) for r in ρ]
    # on ν_e, so that the largest multiplier μ_k ν_e applied stays below it
    μk = max(maximum(build_sphere_viscosity(inputs, neqs, TF)), floatmin(TF))
    μstab = stab > 0 ? [stab*x*x/(TF(Δt)*μk) for x in Δx] : fill(TF(Inf), nelem)

    xhat = zeros(TF, 3, npoin)
    @inbounds for ip = 1:npoin
        r = sqrt(crd[1,ip]^2 + crd[2,ip]^2 + crd[3,ip]^2)
        xhat[1,ip] = crd[1,ip]/r; xhat[2,ip] = crd[2,ip]/r; xhat[3,ip] = crd[3,ip]/r
    end
    wn = zeros(TF, 3, npoin); corner = fill(false, npoin)
    if walls !== nothing
        for (k, ip) in enumerate(walls.nodes)
            wn[1,ip] = walls.normal[1,k]; wn[2,ip] = walls.normal[2,k]; wn[3,ip] = walls.normal[3,k]
        end
        for ip in walls.corners
            corner[ip] = true
        end
    end

    q = Matrix{TF}(q0[1:npoin, 1:4])
    ds = St_sphere_dsgs{TF}(C1, Cmax, Cmin, cut, norms == "element", norms == "domain",
                            Int(MPI.Comm_rank(get_mpi_comm())), hold,
                            g*hwet, TF(Δt), Δ, μstab, zeros(TF, nelem),
                            copy(q), copy(q), copy(q), 1, true,
                            zeros(TF, npoin, 4), zeros(TF, ngl, ngl, 4), xhat, wn, corner,
                            one(TF), one(TF), zeros(TF, npoin),
                            zero(TF), zero(TF), zero(TF), 0, 0, 0)

    # collective, so on every rank; only `verbose` prints
    comm = get_mpi_comm()
    lo = minimum(Δ; init = TF(Inf)); hi = maximum(Δ; init = zero(TF))
    glo = minimum(gap; init = TF(Inf))
    xlo = minimum(Δx; init = TF(Inf))
    κ = maximum(gap[e]/Δx[e] for e = 1:nelem; init = zero(TF))   # shape stiffening
    if MPI.Comm_size(comm) > 1
        lo = MPI.Allreduce(lo, MPI.MIN, comm); hi = MPI.Allreduce(hi, MPI.MAX, comm)
        glo = MPI.Allreduce(glo, MPI.MIN, comm); xlo = MPI.Allreduce(xlo, MPI.MIN, comm)
        κ = MPI.Allreduce(κ, MPI.MAX, comm)
    end
    if verbose
        @printf(" #   shell DynSGS: C1 = %g, Cmax = %g, Cmin = %g, cutoff = %g, norms %s, h_wet = %g m, stab cap %s\n",
                C1, Cmax, Cmin, cut, norms, hwet, stab > 0 ? @sprintf("%g", stab) : "off")
        @printf(" #     Δ = corner chord/(N+1) ∈ [%.4g, %.4g] m, smallest node gap %.4g m; ν_e computed once per step, held %d steps after a start\n",
                lo, hi, glo, hold - 1)
        @printf(" #     viscous length Δx_e (the element's operator: ν Δt/Δx_e² is its viscous number) ≥ %.4g m; up to %.3g× shorter than the element's smallest gap\n",
                xlo, κ)
    end
    return ds
end

# Step limiter: store the state the step ends with; the next RHS call computes ν.
sphere_dsgs_step!(::Nothing, u) = nothing
function sphere_dsgs_step!(ds::St_sphere_dsgs{TF}, u) where {TF}
    npoin = size(ds.qn, 1)
    @inbounds for j = 1:4, ip = 1:npoin
        ds.qnm2[ip,j] = ds.qnm1[ip,j]
        ds.qnm1[ip,j] = ds.qn[ip,j]
        ds.qn[ip,j]   = u[ip,j]
    end
    ds.nhist = min(ds.nhist + 1, 1000)
    ds.due = true
    return nothing
end

# On a due call, before the element loop: the nodal forcing the time loop adds
# after the assembly (the same calls, on zeros) and the domain (or rank)
# normalization. Collective with :dsgs_norms => "domain".
sphere_dsgs_prepare!(::Nothing, args...) = nothing
function sphere_dsgs_prepare!(ds::St_sphere_dsgs{TF}, u, qe, forcing, wind, t,
                              M, gip2owner, npoin::Int) where {TF}
    ds.due || return nothing
    fill!(ds.fnod, zero(TF))
    sphere_forcing_apply!(ds.fnod, u, qe, forcing, npoin)
    seasonal_wind_apply!(ds.fnod, u, wind, t, npoin)
    ds.lelement || _sphere_dsgs_norms!(ds, u, qe, M, gip2owner, ds.rank, npoin)
    return nothing
end

# Domain (or rank) L∞ spreads of the departures δφ and δm, floored at the
# still-water scales.
function _sphere_dsgs_norms!(ds::St_sphere_dsgs{TF}, q, qe, M, gip2owner, rank::Int, npoin::Int) where {TF}
    comm = get_mpi_comm()
    W = zero(TF); sφ = zero(TF); sd = zero(TF); sx = zero(TF); sy = zero(TF); sz = zero(TF)
    @inbounds for ip = 1:npoin
        gip2owner[ip] == rank || continue
        w = M[ip]
        W  += w
        sφ += w*q[ip,1]
        sd += w*(q[ip,1] - qe[ip,1])
        sx += w*(q[ip,2] - qe[ip,2]); sy += w*(q[ip,3] - qe[ip,3]); sz += w*(q[ip,4] - qe[ip,4])
    end
    if ds.lglobal && MPI.Comm_size(comm) > 1
        b = TF[W, sφ, sd, sx, sy, sz]; MPI.Allreduce!(b, MPI.SUM, comm)
        W, sφ, sd, sx, sy, sz = b[1], b[2], b[3], b[4], b[5], b[6]
    end
    iW = one(TF)/max(W, floatmin(TF))
    φ̄ = sφ*iW; d̄ = sd*iW; mx = sx*iW; my = sy*iW; mz = sz*iW
    dφ = zero(TF); dm = zero(TF)
    @inbounds for ip = 1:npoin
        dφ = max(dφ, abs(q[ip,1] - qe[ip,1] - d̄))
        dm = max(dm, sqrt((q[ip,2] - qe[ip,2] - mx)^2 + (q[ip,3] - qe[ip,3] - my)^2 +
                          (q[ip,4] - qe[ip,4] - mz)^2))
    end
    if ds.lglobal && MPI.Comm_size(comm) > 1
        b = TF[dφ, dm]; MPI.Allreduce!(b, MPI.MAX, comm); dφ, dm = b[1], b[2]
    end
    _sphere_dsgs_denominators!(ds, φ̄, dφ, dm)
end

function _sphere_dsgs_denominators!(ds::St_sphere_dsgs{TF}, φ̄, dφ, dm) where {TF}
    φs  = max(φ̄, ds.φwet)
    rel = TF(1.0e-3)
    ds.nφ = _dsgs_denom(dφ, rel*φs) + TF(1.0e-16)
    ds.nm = _dsgs_denom(dm, rel*φs*sqrt(φs)) + TF(1.0e-16)
    return nothing
end

# ν_e of one element, from ds.del (its own ∇ₛ·F − S at its nodes), the step
# history and the nodal forcing. Called inside the element loop of the RHS
# kernel on a due call, after the element's divergence and before its
# viscous term.
@inline function _sphere_dsgs_element!(ds::St_sphere_dsgs{TF}, iel::Int, q, qe, connijk, ngl::Int) where {TF}
    φwet = ds.φwet
    nφ = ds.nφ; nm = ds.nm
    @inbounds if ds.lelement
        # element norms: the same statistics over the element's own nodes
        n = 0; sφ = zero(TF); sd = zero(TF); sx = zero(TF); sy = zero(TF); sz = zero(TF)
        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j]
            sφ += q[ip,1]; sd += q[ip,1] - qe[ip,1]
            sx += q[ip,2] - qe[ip,2]; sy += q[ip,3] - qe[ip,3]; sz += q[ip,4] - qe[ip,4]
            n += 1
        end
        φ̄ = sφ/n; d̄ = sd/n; mx = sx/n; my = sy/n; mz = sz/n
        dφ = zero(TF); dm = zero(TF)
        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j]
            dφ = max(dφ, abs(q[ip,1] - qe[ip,1] - d̄))
            dm = max(dm, sqrt((q[ip,2] - qe[ip,2] - mx)^2 + (q[ip,3] - qe[ip,3] - my)^2 +
                              (q[ip,4] - qe[ip,4] - mz)^2))
        end
        φs  = max(φ̄, φwet)
        rel = TF(1.0e-3)
        nφ = _dsgs_denom(dφ, rel*φs) + TF(1.0e-16)
        nm = _dsgs_denom(dm, rel*φs*sqrt(φs)) + TF(1.0e-16)
    end
    ν, νres, νcap, ratio = _sphere_dsgs_coefficient(ds, iel, q, connijk, ngl, nφ, nm)
    if ν > ds.μstab[iel]
        _dsgs_stab_report(ν, ds.μstab[iel], νcap)
        ν = ds.μstab[iel]
        ds.nstab += 1
    end
    ds.ν[iel] = ν
    # diagnostics
    ds.νmax = max(ds.νmax, ν); ds.rmax = max(ds.rmax, ratio); ds.νsum += ν
    νres >= νcap && νcap > zero(TF) && (ds.ncap += 1)
    ds.nel += 1
    _dsgs_record!(ratio, ν)
    return ν
end

# Shared by the CPU element loop and the JACC element kernel.
@inline function _sphere_dsgs_coefficient(ds, iel, q, connijk, ngl, nφ::TF, nm) where {TF}
    hold   = ds.nhist < ds.hold
    i2h    = one(TF)/ds.h
    w1 = TF(1.5)*i2h; w2 = -TF(2)*i2h; w3 = TF(0.5)*i2h
    φwet = ds.φwet
    ratio = zero(TF); λ = zero(TF)
    @inbounds for j = 1:ngl, i = 1:ngl
        ip = connijk[iel,i,j]
        φ  = q[ip,1]
        mm = sqrt(q[ip,2]^2 + q[ip,3]^2 + q[ip,4]^2)
        λ  = max(λ, mm/max(φ, φwet) + sqrt(max(φ, zero(TF))))
        hold && continue
        Rφ = w1*q[ip,1] + w2*ds.qnm1[ip,1] + w3*ds.qnm2[ip,1] + ds.del[i,j,1] - ds.fnod[ip,1]
        Rx = w1*q[ip,2] + w2*ds.qnm1[ip,2] + w3*ds.qnm2[ip,2] + ds.del[i,j,2] - ds.fnod[ip,2]
        Ry = w1*q[ip,3] + w2*ds.qnm1[ip,3] + w3*ds.qnm2[ip,3] + ds.del[i,j,3] - ds.fnod[ip,3]
        Rz = w1*q[ip,4] + w2*ds.qnm1[ip,4] + w3*ds.qnm2[ip,4] + ds.del[i,j,4] - ds.fnod[ip,4]
        if ds.corner[ip]
            Rx = zero(TF); Ry = zero(TF); Rz = zero(TF)
        else
            # the radial constraint force (Lagrange projection) ...
            xx = ds.xhat[1,ip]; xy = ds.xhat[2,ip]; xz = ds.xhat[3,ip]
            rr = Rx*xx + Ry*xy + Rz*xz
            Rx -= rr*xx; Ry -= rr*xy; Rz -= rr*xz
            # ... and the wall reaction (0 off the coast; n̂_b is tangent, ⟂ x̂)
            nx = ds.wn[1,ip]; ny = ds.wn[2,ip]; nz = ds.wn[3,ip]
            rn = Rx*nx + Ry*ny + Rz*nz
            Rx -= rn*nx; Ry -= rn*ny; Rz -= rn*nz
        end
        ratio = max(ratio, abs(Rφ)/nφ, sqrt(Rx*Rx + Ry*Ry + Rz*Rz)/nm)
    end
    Δ    = ds.Δ[iel]
    νres = ds.C1*Δ*Δ*_dsgs_cut(ratio, ds.cutoff)
    νcap = ds.Cmax*Δ*λ
    ν    = max(zero(TF), min(νcap, νres))
    ds.Cmin > zero(TF) && (ν = max(ν, ds.Cmin*Δ*λ))
    return ν, νres, νcap, ratio
end

# Nodal output uses the largest incident element coefficient across partitions.
sphere_dsgs_nodal!(::Nothing, args...) = nothing
function sphere_dsgs_nodal!(ds::St_sphere_dsgs{TF}, connijk, nelem::Int, ngl::Int, dss1=nothing) where {TF}
    fill!(ds.νnode, zero(TF))
    @inbounds for iel = 1:nelem, j = 1:ngl, i = 1:ngl
        ip = connijk[iel,i,j]
        ds.νnode[ip] = max(ds.νnode[ip], ds.ν[iel])
    end
    dss1 === nothing || assemble_mpi!(ds.νnode, dss1; operator=max)
    return ds.νnode
end

# Diagnostics line, collective. The largest ν_e and normalized residual since
# the last report, the mean ν_e, and the fraction of element evaluations at the
# first-order cap and at the stability cap.
sphere_dsgs_report!(::Nothing, verbose::Bool) = nothing
function sphere_dsgs_report!(ds::St_sphere_dsgs{TF}, verbose::Bool) where {TF}
    comm = get_mpi_comm()
    mx = [Float64(ds.νmax), Float64(ds.rmax)]
    sm = [Float64(ds.νsum), Float64(ds.ncap), Float64(ds.nstab), Float64(ds.nel)]
    if MPI.Comm_size(comm) > 1
        MPI.Allreduce!(mx, MPI.MAX, comm); MPI.Allreduce!(sm, MPI.SUM, comm)
    end
    if verbose && sm[4] > 0
        @printf(" #   DynSGS: max ν = %.4g m²/s, mean ν = %.4g m²/s, at first-order cap %.3g %%, at stability cap %.3g %%, max r = %.3g 1/s\n",
                mx[1], sm[1]/sm[4], 100*sm[2]/sm[4], 100*sm[3]/sm[4], mx[2])
        flush(stdout)
    end
    ds.νmax = zero(TF); ds.rmax = zero(TF); ds.νsum = zero(TF)
    ds.ncap = 0; ds.nstab = 0; ds.nel = 0
    return nothing
end
