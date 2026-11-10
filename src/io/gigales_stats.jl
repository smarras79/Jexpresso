#=============================================================================
 gigales_stats.jl -- SAM-style horizontally averaged statistics for the
 GIGALES deep-convection case (Khairoutdinov et al. 2009, JAMES 1:15), on a
 fixed vertical grid independent of the AMR level.

 INPUT (user_inputs.jl)
 ----------------------
     :gstat_start    => 43200.0  # first sample time [s]; Inf (default) = off
     :gstat_interval => 60.0     # seconds between samples (a multiple of :qn_profile_interval)
     :gstat_dz       => 100.0    # layer thickness [m]
 Samples are taken from the qn-profile callback, so :qn_profile_interval > 0 is required.

 OUTPUT (rank 0, appended; continues across AMR windows and restarts)
 ------
     <output_dir>/gstats/<NAME>.dat   one file per profile: "# z_bottom", "# z_top", then
                                      one row per sample: t  v_1 ... v_nz
     <output_dir>/gstats/timeseries.dat   one row per sample, named columns
 Every row is an INSTANTANEOUS sample (horizontal and in-layer mean at time t). Time means
 (e.g. hours 12-24, as in the paper), and SAM's pooled conditional means, are formed in post-
 processing: a conditional mean is mean_t(<I f>) / mean_t(<I>). A restart from an earlier dump
 appends rows with times already in the file; keep the last row for each time.

 METHOD
 ------
 Layer means use the exact element/layer quadrature of qn_profile.jl (volume-weighted, add up to
 the exact column integral at any AMR level). Variances, fluxes and third moments are layer means of
 products of deviations a' = a - <a>(z_node), the horizontal mean taken AT THE NODE'S HEIGHT (linear
 between layer centres), as SAM takes deviations from the level mean: a plain <ab> - <a><b> over a
 100 m layer would also count the variation of the mean profile across the layer. SGS fluxes
 use the model's own eddy viscosity mu_t = rho nu_t and element-local vertical derivatives:
 F_qt = -(mu_t/Sc_t) dqt/dz, F_hl = -(mu_t/Pr_t) dhl/dz, uw_sgs = -(mu_t/rho)(du/dz + dw/dx).
 Surface fluxes are the ones the MOST wall model applied (params.WM), averaged over the "MOST"
 faces with the face LGL rule; surface precipitation is (Pr+Ps+Pg) on the same faces.

 Definitions follow SAM 6.10.9 (statistics.f90, MICRO_SAM1MOM):
   TL = hl/cp (liquid-ice static energy / cp, SAM's t); RELH = 100 <qv/qsatw(T,p)> (over liquid);
   THETAV = T (1000/p)^(R/cp) (1 + 0.61 qv - qn - qp);
   cloudy (CEM) = qn > min(1e-5, 0.01 qsatw);  cloudy (LES) = qn > 0;
   MCUP = <I rho w | w > 0>, MCDNS = <I rho w | w <= 0>, MCDNU = <(1-I)[qp > 1e-4][w < 0] rho w>;
   HYDRO = <[I or qp > 1e-4]>; COR (CEM) = theta_v > <theta_v> and w > 1 m/s;
   paper Fig. 12 core = cloudy and w > 1 m/s (CORE*, with both cloudy thresholds).
=============================================================================#

struct GStatPlan
    mesh   ::Any
    dz     ::Float64
    zedges ::Vector{Float64}
    area   ::Float64
    elem   ::Vector{Int32}
    layer  ::Vector{Int32}
    w      ::Matrix{Float64}    # exact polynomial weights (can be negative on partial overlaps)
    ws     ::Matrix{Float64}    # positive weights: each node owns the z-segment between the midpoints
                                # to its vertical neighbours (indicators, conditionals, moments)
    ax     ::Matrix{Int8}       # 3 × nelem: local index direction of x, y, z
    h      ::Matrix{Float64}    # 3 × nelem: signed element extent along x, y, z (last minus first node)
    sface  ::Vector{Int32}      # local "MOST" bottom faces
    sw     ::Matrix{Float64}    # ngl² × length(sface): face LGL area weights
    sarea  ::Float64            # global area of the MOST faces
end

const GSTAT_PLAN = Ref{Union{Nothing, GStatPlan}}(nothing)

# profile names, in output order
const GSTAT_P1 = ("RHO", "TABS", "QT", "QV", "QN", "QC", "QI", "QP", "QR", "QS", "QG", "TL",
                  "U", "V", "W", "THETAV", "RELH", "QSAT", "PRES", "PRECIP", "NUT",
                  # rho-weighted water (for the water paths; not written)
                  "_RQV", "_RQC", "_RQI", "_RQR", "_RQS", "_RQG",
                  # SGS fluxes
                  "QTFLUXS", "TLFLUXS", "UWSB", "VWSB",
                  # cloud and conditional sums (pooled means formed in post-processing)
                  "CLD", "CLDLES", "WCLD_S", "QTCLD_S", "TLCLD_S", "TVCLD_S", "QNCLD_S",
                  "MCUP", "MCDNS", "MCDNU", "HYDRO",
                  "CORE", "CORE_W", "CORE_QT", "CORE_TV", "CORE_RW",
                  "CORELES", "CORELES_W", "CORELES_QT")
# pass 2: moments of deviations from the horizontal mean AT THE NODE'S HEIGHT (SAM: deviations from
# the level mean), the mean being interpolated linearly between layer centres; plus SAM COR
const GSTAT_P2 = ("U2", "V2", "W2", "W3", "_QT2", "TL2", "TQ", "_WQT", "_WTL", "_WQP", "UW", "VW", "_WTV",
                  "COR", "MCRUP")
const GSTAT_OUT_DERIVED = ("WSKEW", "TKE", "QT2", "QTFLUX", "TLFLUX", "QPFLUX", "TVFLUX")

function _gstat_axes(mesh, e, ngl)
    conn = mesh.connijk; x, y, z = mesh.x, mesh.y, mesh.z
    idx(d, l) = d == 1 ? conn[e,l,1,1] : d == 2 ? conn[e,1,l,1] : conn[e,1,1,l]
    ext(c, d) = abs(c[idx(d,ngl)] - c[idx(d,1)])
    dz = argmax((ext(z,1), ext(z,2), ext(z,3)))
    dx = argmax((ext(x,1), ext(x,2), ext(x,3)))
    dy = 6 - dz - dx
    hx = x[idx(dx,ngl)] - x[idx(dx,1)]; hy = y[idx(dy,ngl)] - y[idx(dy,1)]; hz = z[idx(dz,ngl)] - z[idx(dz,1)]
    return dx, dy, dz, hx, hy, hz
end

function build_gstat_plan(params, dz)
    mesh = params.mesh; ngl = Int(mesh.ngl); comm = MPI.COMM_WORLD
    p = build_qn_profile_plan(params, dz)
    ne = Int(mesh.nelem)
    ax = zeros(Int8, 3, ne); h = zeros(3, ne)
    for e in 1:ne
        dx, dy, dzv, hx, hy, hz = _gstat_axes(mesh, e, ngl)
        ax[1,e] = dx; ax[2,e] = dy; ax[3,e] = dzv; h[1,e] = hx; h[2,e] = hy; h[3,e] = hz
    end
    # MOST bottom faces and their area weights
    ω = params.ω; zmin = p.zedges[1]
    sface = Int32[]; sw = Float64[]
    for f in 1:Int(mesh.nfaces_bdy)
        mesh.bdy_face_type[f] == "MOST" || continue
        ips = [mesh.poin_in_bdy_face[f, i, j] for i in 1:ngl, j in 1:ngl]
        all(ip -> abs(mesh.z[ip] - zmin) < 1e-6 * max(1.0, abs(zmin)) + 1e-6, ips) || continue
        xs = [mesh.x[ip] for ip in ips]; ys = [mesh.y[ip] for ip in ips]
        fx = maximum(xs) - minimum(xs); fy = maximum(ys) - minimum(ys)
        push!(sface, f)
        for j in 1:ngl, i in 1:ngl
            push!(sw, ω[i] * ω[j] * fx * fy / 4)
        end
    end
    sarea = MPI.Allreduce(sum(sw; init = 0.0), MPI.SUM, comm)
    # positive segment weights on the same overlaps
    ws = zeros(ngl^3, length(p.elem))
    conn = mesh.connijk
    for x in eachindex(p.elem)
        e = p.elem[x]; kl = p.layer[x]; a = p.zedges[kl]; b = p.zedges[kl+1]
        dxv, dyv, dzv = ax[1,e], ax[2,e], ax[3,e]
        zl = [mesh.z[dzv == 1 ? conn[e,l,1,1] : dzv == 2 ? conn[e,1,l,1] : conn[e,1,1,l]] for l in 1:ngl]
        ord = sortperm(zl); zs = zl[ord]
        lo = similar(zs); hi = similar(zs)
        for r in 1:ngl
            lo[r] = r == 1 ? zs[1] : 0.5 * (zs[r-1] + zs[r])
            hi[r] = r == ngl ? zs[ngl] : 0.5 * (zs[r] + zs[r+1])
        end
        seg = zeros(ngl)
        for r in 1:ngl
            seg[ord[r]] = max(0.0, min(b, hi[r]) - max(a, lo[r]))
        end
        hx = abs(h[1,e]); hy = abs(h[2,e])
        n = 0
        for k in 1:ngl, j in 1:ngl, i in 1:ngl
            n += 1
            ijk = (i, j, k)
            ws[n, x] = ω[ijk[dxv]] * ω[ijk[dyv]] * (hx / 2) * (hy / 2) * seg[ijk[dzv]]
        end
    end
    return GStatPlan(mesh, Float64(dz), p.zedges, p.area, p.elem, p.layer, p.w, ws, ax, h,
                     sface, reshape(sw, ngl * ngl, :), sarea)
end

@inline _gsat_coef(qs) = min(1.0e-5, 0.01 * qs)

# element-local derivative of the nodal field a along the local index direction d, at node (i,j,k)
@inline function _gdloc(a, conn, e, i, j, k, d, dψ, ngl)
    s = 0.0
    @inbounds for l in 1:ngl
        ip = d == 1 ? conn[e,l,j,k] : d == 2 ? conn[e,i,l,k] : conn[e,i,j,l]
        m  = d == 1 ? i : d == 2 ? j : k
        s += a[ip] * dψ[l, m]
    end
    return s
end

# pass 1: all node-local quantities, the moments and the SGS fluxes; S is nvar × nlayer
function _gstat_pass1!(S, plan, pos, conn, ngl, dψ, ρv, uv, vv, wv, hlv, qtv, qpv, T, qn, qc, qi, qr, qs, qg,
                       P, Pr, Ps, Pg, μt, μ2, μ5, μ6, Pr_t, Sc_t, cp, Lc)
    nv = size(S, 1)
    vals = zeros(nv)
    @inbounds for x in eachindex(plan.elem)
        e = plan.elem[x]; lay = plan.layer[x]
        dxv = plan.ax[1,e]; dzv = plan.ax[3,e]
        hx = plan.h[1,e]; hz = plan.h[3,e]
        n = 0
        fill!(vals, 0.0)
        for k in 1:ngl, j in 1:ngl, i in 1:ngl
            n += 1
            wq = plan.w[n, x]; wp = plan.ws[n, x]
            (wq == 0.0 && wp == 0.0) && continue
            ip = conn[e,i,j,k]
            ρ = ρv[ip]; u = uv[ip]; v = vv[ip]; w = wv[ip]
            tl = hlv[ip] / cp; qt = qtv[ip]; qp = qpv[ip]
            Tn = T[ip]; qnn = qn[ip]; qv = qt - qnn
            p_mb = P[ip] / 100.0
            qsw = qsatw(Tn, p_mb)
            θv = Tn * (1000.0 / p_mb)^(287.0 / 1004.0) * (1.0 + 0.61 * qv - qnn - qp)
            prec = 86400.0 * (Pr[ip] + Ps[ip] + Pg[ip])
            νt = μt[ip] / ρ
            # SGS vertical fluxes (element-local derivatives)
            dqtdz = _gdloc(qtv, conn, e, i, j, k, dzv, dψ, ngl) * 2 / hz
            dhldz = _gdloc(hlv, conn, e, i, j, k, dzv, dψ, ngl) * 2 / hz
            dudz  = _gdloc(uv,  conn, e, i, j, k, dzv, dψ, ngl) * 2 / hz
            dvdz  = _gdloc(vv,  conn, e, i, j, k, dzv, dψ, ngl) * 2 / hz
            dwdx  = _gdloc(wv,  conn, e, i, j, k, dxv, dψ, ngl) * 2 / hx
            dwdy  = _gdloc(wv,  conn, e, i, j, k, plan.ax[2,e], dψ, ngl) * 2 / plan.h[2,e]
            Fqt = -μ6 * μt[ip] / Sc_t * dqtdz * Lc            # W/m2
            Fhl = -μ5 * μt[ip] / Pr_t * dhldz                 # W/m2 (hl in J/kg)
            uws = -μ2 * νt * (dudz + dwdx)
            vws = -μ2 * νt * (dvdz + dwdy)
            Icem = qnn > _gsat_coef(qsw) ? 1.0 : 0.0
            Iles = qnn > 0.0 ? 1.0 : 0.0
            wetp = qp > 1.0e-4 ? 1.0 : 0.0
            Ic   = (Icem > 0 && w > 1.0) ? 1.0 : 0.0
            Icl  = (Iles > 0 && w > 1.0) ? 1.0 : 0.0
            q = (ρ, Tn, qt, qv, qnn, qc[ip], qi[ip], qp, qr[ip], qs[ip], qg[ip], tl,
                 u, v, w, θv, 100.0 * qv / qsw, qsw, p_mb, prec, νt,
                 ρ*qv, ρ*qc[ip], ρ*qi[ip], ρ*qr[ip], ρ*qs[ip], ρ*qg[ip],
                 Fqt, Fhl, uws, vws,
                 Icem, Iles, Icem*w, Icem*qt, Icem*tl, Icem*θv, Icem*qnn,
                 (Icem > 0 && w > 0) ? ρ*w : 0.0, (Icem > 0 && w <= 0) ? ρ*w : 0.0,
                 (Icem == 0 && wetp > 0 && w < 0) ? ρ*w : 0.0, (Icem > 0 || wetp > 0) ? 1.0 : 0.0,
                 Ic, Ic*w, Ic*qt, Ic*θv, Ic*ρ*w, Icl, Icl*w, Icl*qt)
            for m in 1:nv
                vals[m] += (pos[m] ? wp : wq) * q[m]
            end
        end
        for m in 1:nv
            S[m, lay] += vals[m]
        end
    end
    return S
end

# horizontal mean at height zz, linear between layer centres (constant beyond the end centres)
@inline function _gstat_interp(m, zz, zmin, dz, nz)
    r = (zz - zmin) / dz - 0.5
    k = floor(Int, r)
    k < 0 && return m[1]
    k >= nz - 1 && return m[nz]
    f = r - k
    return (1 - f) * m[k+1] + f * m[k+2]
end

# pass 2: moments of the deviations from the horizontal mean at the node's own height, and SAM COR
function _gstat_pass2!(S, plan, conn, ngl, ρv, uv, vv, wv, hlv, qtv, qpv, T, qn, P, zc,
                       um, vm, wm, tlm, qtm, qpm, tvm, zmin, dz, cp)
    nz = size(S, 2); nv = size(S, 1)
    vals = zeros(nv)
    @inbounds for x in eachindex(plan.elem)
        e = plan.elem[x]; lay = plan.layer[x]
        n = 0
        fill!(vals, 0.0)
        for k in 1:ngl, j in 1:ngl, i in 1:ngl
            n += 1
            wq = plan.ws[n, x]          # positive weights: variances >= 0, fractions in [0, 1]
            wq == 0.0 && continue
            ip = conn[e,i,j,k]
            zz = zc[ip]
            w = wv[ip]
            p_mb = P[ip] / 100.0; qnn = qn[ip]
            θv = T[ip] * (1000.0 / p_mb)^(287.0 / 1004.0) * (1.0 + 0.61 * (qtv[ip] - qnn) - qnn - qpv[ip])
            du = uv[ip] - _gstat_interp(um, zz, zmin, dz, nz)
            dv = vv[ip] - _gstat_interp(vm, zz, zmin, dz, nz)
            dw = w - _gstat_interp(wm, zz, zmin, dz, nz)
            dt = hlv[ip] / cp - _gstat_interp(tlm, zz, zmin, dz, nz)
            dq = qtv[ip] - _gstat_interp(qtm, zz, zmin, dz, nz)
            dp = qpv[ip] - _gstat_interp(qpm, zz, zmin, dz, nz)
            tvbar = _gstat_interp(tvm, zz, zmin, dz, nz)
            dtv = θv - tvbar
            cor = (w > 1.0 && θv > tvbar) ? 1.0 : 0.0
            q = (du*du, dv*dv, dw*dw, dw*dw*dw, dq*dq, dt*dt, dt*dq, dw*dq, dw*dt, dw*dp, du*dw, dv*dw, dw*dtv,
                 cor, cor * ρv[ip] * w)
            for m in 1:nv
                vals[m] += wq * q[m]
            end
        end
        for m in 1:nv
            S[m, lay] += vals[m]
        end
    end
    return S
end

function _gstat_surface(plan, mesh, ngl, ρv, WM, Pr, Ps, Pg, cp, Lc)
    shf = 0.0; lhf = 0.0; tx = 0.0; ty = 0.0; pr = 0.0
    lq = size(WM.wqv, 1) == Int(mesh.nfaces_bdy)
    @inbounds for (s, f) in enumerate(plan.sface)
        n = 0
        for j in 1:ngl, i in 1:ngl
            n += 1
            wq = plan.sw[n, s]
            ip = mesh.poin_in_bdy_face[f, i, j]
            ρ = ρv[ip]
            shf += wq * ρ * cp * WM.wθ[f, i, j, 1]
            lq && (lhf += wq * ρ * Lc * WM.wqv[f, i, j, 1])
            tx += wq * WM.τ_f[f, i, j, 1]; ty += wq * WM.τ_f[f, i, j, 2]
            pr += wq * 86400.0 * (Pr[ip] + Ps[ip] + Pg[ip])
        end
    end
    return [shf, lhf, tx, ty, pr]
end

function _gstat_write_profile(dir, name, t, zedges, prof)
    fname = joinpath(dir, name * ".dat")
    newfile = !isfile(fname) || filesize(fname) == 0
    open(fname, "a") do io
        if newfile
            println(io, "# ", name, " (gigales_stats.jl, SAM-style; see the file header for units); one row per sample: t [s], then layers 1..", length(prof))
            println(io, "# z_bottom ", join(zedges[1:end-1], " "))
            println(io, "# z_top ", join(zedges[2:end], " "))
        end
        print(io, t)
        for v in prof
            print(io, " ", v)
        end
        println(io)
    end
end

function write_gigales_stats(params, t, u, inputs)
    comm = MPI.COMM_WORLD; rank = MPI.Comm_rank(comm)
    mesh = params.mesh; npoin = Int(mesh.npoin); ngl = Int(mesh.ngl)
    dz = Float64(get(inputs, :gstat_dz, 100.0))
    plan = GSTAT_PLAN[]
    if plan === nothing || plan.mesh !== mesh || plan.dz != dz
        plan = build_gstat_plan(params, dz)
        GSTAT_PLAN[] = plan
    end
    nz = length(plan.zedges) - 1
    PC = PhysicalConst{Float64}()
    cp = PC.cp; Lc = PC.Lc
    # primitive state from the conserved u (TOTAL variables: rho, rho u, rho v, rho w, rho hl, rho qt, rho qp)
    ρv  = u[1:npoin]
    uv  = u[npoin+1:2npoin] ./ ρv;  vv = u[2npoin+1:3npoin] ./ ρv; wv = u[3npoin+1:4npoin] ./ ρv
    hlv = u[4npoin+1:5npoin] ./ ρv; qtv = u[5npoin+1:6npoin] ./ ρv; qpv = u[6npoin+1:7npoin] ./ ρv
    mp = params.mp
    # JEXPRESSO_DEV_STORAGE=1: the microphysics fields live on the device and every
    # routine below (<- _gstat_pass1!/_gstat_pass2!/_gstat_surface) scalar-indexes
    # them on the host.  This runs once per :gstat_interval (60 s of sim time), so
    # one D2H per field is free.
    _h = x -> x isa Array ? x : Array(x)
    Tabs = _h(mp.Tabs); qn = _h(mp.qn); qc = _h(mp.qc); qi = _h(mp.qi)
    qr = _h(mp.qr); qs = _h(mp.qs); qg = _h(mp.qg)
    Prv = _h(mp.Pr); Psv = _h(mp.Ps); Pgv = _h(mp.Pg)
    P  = view(params.uaux, :, size(params.uaux, 2))      # pressure [Pa] left by rhs!
    μt = params.sgs.μ_turb
    μc = params.inputs[:μ]
    Pr_t = Float64(params.sgs.Pr_t); Sc_t = Float64(params.sgs.Sc_t)
    nv1 = length(GSTAT_P1)
    S1 = zeros(nv1, nz)
    pos = [i >= findfirst(==("CLD"), GSTAT_P1) for i in 1:nv1]   # cloud/conditional sums: positive weights
    _gstat_pass1!(S1, plan, pos, mesh.connijk, ngl, params.basis.dψ, ρv, uv, vv, wv, hlv, qtv, qpv,
                  Tabs, qn, qc, qi, qr, qs, qg, P, Prv, Psv, Pgv,
                  μt, Float64(μc[2]), Float64(μc[5]), Float64(length(μc) >= 6 ? μc[6] : 1.0), Pr_t, Sc_t, cp, Lc)
    MPI.Allreduce!(S1, MPI.SUM, comm)
    for k in 1:nz
        S1[:, k] ./= plan.area * (plan.zedges[k+1] - plan.zedges[k])
    end
    col(name) = S1[findfirst(==(name), GSTAT_P1), :]
    S2 = zeros(length(GSTAT_P2), nz)
    _gstat_pass2!(S2, plan, mesh.connijk, ngl, ρv, uv, vv, wv, hlv, qtv, qpv, Tabs, qn, P, mesh.z,
                  col("U"), col("V"), col("W"), col("TL"), col("QT"), col("QP"), col("THETAV"),
                  plan.zedges[1], dz, cp)
    MPI.Allreduce!(S2, MPI.SUM, comm)
    for k in 1:nz
        S2[:, k] ./= plan.area * (plan.zedges[k+1] - plan.zedges[k])
    end
    sfc = _gstat_surface(plan, mesh, ngl, ρv, params.WM, Prv, Psv, Pgv, cp, Lc)
    MPI.Allreduce!(sfc, MPI.SUM, comm)
    sfc ./= max(plan.sarea, eps())
    wmax = MPI.Allreduce(maximum(abs, wv; init = 0.0), MPI.MAX, comm)
    umax = MPI.Allreduce(maximum(abs, uv; init = 0.0), MPI.MAX, comm)
    rank == 0 || return nothing
    # rank 0 only from here (no collectives): an output failure must not take down the run
    try
        _gstat_write_all(inputs, t, plan, S1, S2, sfc, wmax, umax, cp, Lc)
    catch err
        @warn "gigales_stats: writing the sample at t=$t failed; skipped" exception = (err, catch_backtrace())
    end
    return nothing
end

function _gstat_write_all(inputs, t, plan, S1, S2, sfc, wmax, umax, cp, Lc)
    col(name) = S1[findfirst(==(name), GSTAT_P1), :]
    dir = joinpath(inputs[:output_dir], "gstats"); mkpath(dir)
    ρm = col("RHO")
    c2(name) = S2[findfirst(==(name), GSTAT_P2), :]
    W2 = c2("W2"); W3 = c2("W3")
    derived = Dict(
        # the layer quadrature has negative weights where an element straddles a layer, so a
        # near-zero variance can come out slightly negative: clip before the 3/2 power
        "WSKEW" => W3 ./ (max.(W2, 0.0) .+ 1e-5) .^ 1.5,
        "TKE" => 0.5 .* (c2("U2") .+ c2("V2") .+ W2),
        "QT2" => 1e6 .* c2("_QT2"),
        "QTFLUX" => Lc .* ρm .* c2("_WQT"), "TLFLUX" => cp .* ρm .* c2("_WTL"),
        "QPFLUX" => Lc .* ρm .* c2("_WQP"), "TVFLUX" => cp .* ρm .* c2("_WTV"))
    for (m, name) in enumerate(GSTAT_P1)
        startswith(name, "_") && continue
        _gstat_write_profile(dir, name, t, plan.zedges, S1[m, :])
    end
    for name in GSTAT_OUT_DERIVED
        _gstat_write_profile(dir, name, t, plan.zedges, derived[name])
    end
    for (m, name) in enumerate(GSTAT_P2)
        startswith(name, "_") && continue
        _gstat_write_profile(dir, name, t, plan.zedges, S2[m, :])
    end
    # time series: surface, water paths [g/m2] (PW in mm), extremes
    dzk = diff(plan.zedges)
    path(name) = sum(col(name) .* dzk)
    ts = (t, sfc[5], sfc[1], sfc[2], sfc[3], sfc[4], wmax, umax,
          1e3 * (path("_RQC") + path("_RQI")), 1e3 * path("_RQC"), 1e3 * path("_RQI"),
          1e3 * path("_RQR"), 1e3 * path("_RQS"), 1e3 * path("_RQG"), path("_RQV"))
    fname = joinpath(dir, "timeseries.dat")
    newfile = !isfile(fname) || filesize(fname) == 0
    open(fname, "a") do io
        newfile && println(io, "# t[s] PREC[mm/day] SHF[W/m2] LHF[W/m2] TAUX[N/m2] TAUY[N/m2] WMAX[m/s] UMAX[m/s] LWP(qn)[g/m2] CWP(qc)[g/m2] IWP[g/m2] RWP[g/m2] SWP[g/m2] GWP[g/m2] PW[mm]")
        println(io, join(ts, " "))
    end
    return nothing
end

"""
    gstats_maybe!(params, t, u, inputs)

Called from the qn-profile callback: samples when t >= :gstat_start and t is on the
:gstat_interval grid.
"""
function gstats_maybe!(params, t, u, inputs)
    t0 = Float64(get(inputs, :gstat_start, Inf))
    isfinite(t0) || return nothing
    t >= t0 - 1e-6 || return nothing
    dt = Float64(get(inputs, :gstat_interval, 60.0))
    r = (t - t0) / dt
    abs(r - round(r)) < 1e-6 || return nothing
    water_positivity_maybe!(params, t, inputs)
    write_gigales_stats(params, t, u, inputs)
    return nothing
end
