#=============================================================================
 rhs! on the device, step 2: the inviscid element kernel, written in JACC so that
 it runs on any JACC backend (JEXPRESSO_JACC_BACKEND = cuda (default), amdgpu,
 threads). JEXPRESSO_RHS_GPU_INV=1, on top of JEXPRESSO_RHS_GPU=1.

 What it reproduces (GIGALES deck, TOTAL variables, CL, Inexact, ContGal):
   user_flux!                 F, G, H of (rho, rho u, rho v, rho w, rho hl, rho qt, rho qp),
                              the pressure in uaux[:, end]
   user_source!               gravity, the sponge above 19 km (conserved form, or the
                              primitive one under DBG_SPONGE_FORM=primitive), Coriolis
                              with the geostrophic wind of qe, the uv nudging to the
                              sounding wind (:uv_nudge_tau > 0, uv_nudging.jl)
   add_micro_precip_sources!  moist buoyancy, radiative heating, -/+ rho S_micro
   large_scale_source!        LST heating / moistening (only with lmoist, as on the host)
   _expansion_inviscid!       rhs_el -= omega J (dF/dx + dG/dy + dH/dz - S)

 Two passes, no block-local scratch (JACC has none): pass A per GLOBAL point (the
 fluxes and sources are pointwise in the state) into npoin x 21 and npoin x 7 arrays,
 pass B per element node: the tensor-product derivatives through the Schur device
 data's connectivity cT, metric Gm = omega J d(xi)/dx (9 components) and DT, plus
 omega J S. The 7 element arrays (element-contiguous [i,j,k,iel]) stay on the device
 until _gpu_rhs_assemble! adds the host's element terms and assembles.
 NOT RESIDENT: the state, qe, z, the micro / LST fields and the flux arrays are
 uploaded / allocated per call and freed when the call ends.
 JEXPRESSO_RHS_GPU_CHECK=1 also compares the first device inviscid term with the host's.
=============================================================================#
const RHS_GPU_INV = Ref(get(ENV, "JEXPRESSO_RHS_GPU_INV", "0") == "1")
const RHS_INV_CHECKED = Ref(false)
const _RHS_INV_E = Ref{Any}(nothing)          # the device element arrays (inviscid + viscous) of the current call
const _RHS_CTX = Ref{Any}(nothing)            # the current call's uploaded state & fields, shared by the passes

#-------------------------------------------------------------------------------------------
# Per-MESH device scratch: every temporary the explicit RHS and the implicit half need,
# allocated once per mesh instead of on every call.
#
# WHY.  Five rhs! calls plus four f_imp calls per step used to allocate and free ~100 MB
# (60x12 km) to ~370 MB (60x60 km L2) of device arrays each time.  That churn costs only
# ~0.1% of the step time -- the real cost is MEMORY.  After an AMR remesh the mesh grows while
# the allocator's pool still holds the old, wrong-sized blocks, and the 60x60 km L2 case died
# three times on exactly those allocations: 71.061 MiB in _gpu_rhs_inviscid! (Fl), 41.389 MiB
# inside _fg_setup!, 59.223 MiB inside _schur_gpu_data.  Resident buffers make the footprint a
# constant that can be budgeted before the run instead of discovered by crashing.
#
# SHAPE.  Same role and shape as _ViscScratch below, and the same reason the St_* structs in
# globalStructs.jl keep their sizes in fields rather than type parameters: a remesh must not
# change the type, or every kernel recompiles (the 2026-10-24 lesson, 67 s per remesh).
#
# OWNERSHIP.  Nothing here may reach _free!.  The element arrays are handed to _RHS_INV_E[] and
# consumed by _gpu_rhs_assemble! within the same call; the front's Mf is aliased by the RHS
# context (Tabs / qn / smic / mp), so the context's free list must not include it either.
# _jk_inv_point! OVERWRITES every entry it touches, so reusing a buffer cannot leak stale data.
mutable struct _ImexScratch
    D::Any                                    # the SchurGPUData this was built for (identity)
    npoin::Int; nelem::Int
    Fl::Any; Sr::Any                          # inviscid: point fluxes (npoin x 21) and sources (x7)
    Einv::Any                                 # inviscid element arrays (7 x ngl^3 x nelem)
    Wf::Any; Mf::Any; Eprec::Any              # front: projection copies, micro fields, precip
    Wproj::Any; Rasm::Any                     # column workspaces of _gpu_project_n! / _gpu_rhs_assemble!
    Vfimp::Any; Efimp::Any                    # f_imp: deviation columns and element arrays
end
const _IMEX_SCRATCH = Ref{Any}(nothing)

function _imex_scratch(D)
    S = _IMEX_SCRATCH[]
    S !== nothing && S.D === D && return S
    if S !== nothing
        # new mesh (AMR): drop the reference, collect, and hand the pool's pages back BEFORE
        # the new generation is allocated -- the same order _schur_gpu_data uses.
        _IMEX_SCRATCH[] = nothing
        S = nothing
        GC.gc(true)
        CUDA.reclaim()
    end
    npoin = D.npoin; nelem = D.nelem; N = D.ngl
    elt() = JACC.zeros(_jb(), TFloat, N, N, N, nelem)
    col() = JACC.zeros(_jb(), TFloat, npoin)
    S = _ImexScratch(D, npoin, nelem,
                     JACC.zeros(_jb(), TFloat, npoin, 21),
                     JACC.zeros(_jb(), TFloat, npoin, 7),
                     ntuple(_ -> elt(), 7),
                     ntuple(_ -> col(), 7),
                     ntuple(_ -> col(), length(_MP_FIELDS)),
                     ntuple(_ -> elt(), 7),
                     ntuple(_ -> col(), 7),
                     ntuple(_ -> col(), 7),
                     ntuple(_ -> col(), 7),      # f_imp columns: sized to neqs, never to nimp
                     ntuple(_ -> elt(), 7))      # f_imp element arrays: same
    _IMEX_SCRATCH[] = S
    return S
end

# bound here, not only by mass_assembly_jacc.jl (included later): JACC.@atomic (_jk_surf_add!) is a
# macro, expanded when this file is included
import JACC
const _JB = Ref{Any}(nothing)
_jb() = (_JB[] === nothing && (_JB[] = JACC.get_backend(Symbol(get(ENV, "JEXPRESSO_JACC_BACKEND", "cuda")))); _JB[])
_jarr(x) = JACC.array(_jb(), x)
_jfor(f, n::Integer, args...) = JACC.parallel_for(f, _jb(), n, args...)

# --- device-resident mirrors of the static per-call fields -------------------
# `_jarr` on a HOST array is a pageable H2D upload, the slow path: the LST profiles
# and the nudging targets used to cross the bus on every single rhs! call, although
# they are read once at setup and never written again.  Keep one device copy per
# host array (identity check) for the life of the mesh.  Under
# JEXPRESSO_DEV_STORAGE=1 the array is already a CuArray and this is a no-op.
# Bounded and cleared on a new generation: an IdDict here would pin every
# re-meshed params' arrays for the life of the process (the leak ARK_FILT_BASE had).
const _RHS_RESIDENT = Ref{Vector{Tuple{Any, Any}}}(Tuple{Any, Any}[])
function _resident(x)
    x isa CUDA.CuArray && return x
    c = _RHS_RESIDENT[]
    @inbounds for (h, d) in c
        h === x && return d
    end
    d = _jarr(x)
    length(c) >= 16 && empty!(c)              # new mesh generation: drop the old copies
    push!(c, (x, d))
    return d
end

struct _InvPar
    g::TFloat; cp::TFloat
    zs::TFloat; zmax::TFloat; α::TFloat; fcor::TFloat
    lsponge::Bool; lprim::Bool; lcor::Bool; lmoist::Bool; llst::Bool; lrad::Bool
    np::Int                                   # the pressure column of uaux
    lnud::Bool; τinv::TFloat; nzmin::TFloat; ndz::TFloat; nnz::Int   # uv nudging (uv_nudging.jl)
    xbuoy::Bool                               # MOIST_XBUOY: the old extra moist buoyancy in S4 (double counted)
end

# pass A: fluxes Fl[ip, 1:7 | 8:14 | 15:21] = F | G | H and sources Sr[ip, 1:7]
function _jk_inv_point!(ip, Fl, Sr, Q, qe, z, smic, qn, flw, fsw, rc, ta, qa, num, nvm, P::_InvPar)
    @inbounds begin
        ρ = Q[ip, 1]; ρu = Q[ip, 2]; ρv = Q[ip, 3]; ρw = Q[ip, 4]
        ρh = Q[ip, 5]; ρq = Q[ip, 6]; ρp = Q[ip, 7]; pr = Q[ip, P.np]
        u = ρu / ρ; v = ρv / ρ; w = ρw / ρ
        Fl[ip, 1] = ρu;  Fl[ip, 2] = ρu * u + pr; Fl[ip, 3] = ρu * v; Fl[ip, 4] = ρu * w
        Fl[ip, 5] = ρh * u; Fl[ip, 6] = ρq * u; Fl[ip, 7] = ρp * u
        Fl[ip, 8] = ρv;  Fl[ip, 9] = ρv * u; Fl[ip, 10] = ρv * v + pr; Fl[ip, 11] = ρv * w
        Fl[ip, 12] = ρh * v; Fl[ip, 13] = ρq * v; Fl[ip, 14] = ρp * v
        Fl[ip, 15] = ρw; Fl[ip, 16] = ρw * u; Fl[ip, 17] = ρw * v; Fl[ip, 18] = ρw * w + pr
        Fl[ip, 19] = ρh * w; Fl[ip, 20] = ρq * w; Fl[ip, 21] = ρp * w

        S2 = 0.0; S3 = 0.0; S4 = -ρ * P.g; S5 = 0.0; S6 = 0.0; S7 = 0.0
        if P.lsponge
            zz = z[ip]
            ctop = zz >= P.zs ? P.α * sinpi(0.5 * (zz - P.zs) / (P.zmax - P.zs))^2 : 0.0
            cs = 1.0 - (1.0 - ctop)
            if P.lprim
                ρe = qe[ip, 1]
                S2 -= cs * ρ * (ρu / ρ - qe[ip, 2] / ρe)
                S3 -= cs * ρ * (ρv / ρ - qe[ip, 3] / ρe)
                S4 -= cs * ρ * (ρw / ρ - qe[ip, 4] / ρe)
            else
                S2 -= cs * (ρu - qe[ip, 2])
                S3 -= cs * (ρv - qe[ip, 3])
                S4 -= cs * (ρw - qe[ip, 4])
            end
        end
        if P.lcor
            S2 += P.fcor * ρv
            S3 -= P.fcor * ρu
            Ug = qe[ip, 2] / qe[ip, 1]; Vg = qe[ip, 3] / qe[ip, 1]
            S2 -= ρ * P.fcor * Vg
            S3 += ρ * P.fcor * Ug
        end
        if P.lnud
            zz = z[ip]
            S2 -= ρ * (uv_nudge_interp(num, zz, P.nzmin, P.ndz, P.nnz) - qe[ip, 2] / qe[ip, 1]) * P.τinv
            S3 -= ρ * (uv_nudge_interp(nvm, zz, P.nzmin, P.ndz, P.nnz) - qe[ip, 3] / qe[ip, 1]) * P.τinv
        end
        if P.lmoist
            qnp = qn[ip]; sm = smic[ip]
            qt = ρq / ρ; qp = ρp / ρ
            qv = qt - qnp
            ρqv_pert = ρ * qv - qe[ip, 6]
            # p = ρ Rd T (1 + 0.61 qv - qn - qp) with the total ρ and -ρ g already carry the virtual and
            # loading buoyancy; this term counts them a second time (kept only behind DBG_XBUOY=true)
            P.xbuoy && (S4 += P.g * (0.61 * ρqv_pert - ρ * (qnp + qp)))
            P.lrad && (S5 += ρ * (flw[ip] + fsw[ip]))
            S6 += -ρ * sm
            S7 += ρ * sm
            if P.llst
                S5 += ρ * (ta[ip] + rc[ip]) * P.cp / 86400.0
                S6 += ρ * (qa[ip] / 86400.0) / 1000
            end
        end
        Sr[ip, 1] = 0.0; Sr[ip, 2] = S2; Sr[ip, 3] = S3; Sr[ip, 4] = S4
        Sr[ip, 5] = S5; Sr[ip, 6] = S6; Sr[ip, 7] = S7
    end
    return nothing
end

# one equation of pass B at element node (i,j,k,e)
@inline function _inv_q(q, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, ::Val{N}) where {N}
    aF1 = 0.0; aF2 = 0.0; aF3 = 0.0; aG1 = 0.0; aG2 = 0.0; aG3 = 0.0; aH1 = 0.0; aH2 = 0.0; aH3 = 0.0
    @inbounds for m = 1:N
        dξ = DT[i, m]; dη = DT[j, m]; dζ = DT[k, m]
        p1 = cT[m, j, k, e]; p2 = cT[i, m, k, e]; p3 = cT[i, j, m, e]
        aF1 += dξ * Fl[p1, q];      aF2 += dη * Fl[p2, q];      aF3 += dζ * Fl[p3, q]
        aG1 += dξ * Fl[p1, 7 + q];  aG2 += dη * Fl[p2, 7 + q];  aG3 += dζ * Fl[p3, 7 + q]
        aH1 += dξ * Fl[p1, 14 + q]; aH2 += dη * Fl[p2, 14 + q]; aH3 += dζ * Fl[p3, 14 + q]
    end
    div = (aF1 * G1 + aF2 * G2 + aF3 * G3) + (aG1 * G4 + aG2 * G5 + aG3 * G6) + (aH1 * G7 + aH2 * G8 + aH3 * G9)
    return -div + w * (@inbounds Sr[ip, q])
end

# pass B: E_q[i,j,k,e] = -omega J div(F_q) + omega J S_q (G = omega J * metric)
function _jk_inv_elem!(t, E1, E2, E3, E4, E5, E6, E7, Fl, Sr, cT, Gm, DT, wJ, vN::Val{N}) where {N}
    @inbounds begin
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        ip = cT[i, j, k, e]; w = wJ[i, j, k, e]
        G1 = Gm[i, j, k, 1, e]; G2 = Gm[i, j, k, 2, e]; G3 = Gm[i, j, k, 3, e]
        G4 = Gm[i, j, k, 4, e]; G5 = Gm[i, j, k, 5, e]; G6 = Gm[i, j, k, 6, e]
        G7 = Gm[i, j, k, 7, e]; G8 = Gm[i, j, k, 8, e]; G9 = Gm[i, j, k, 9, e]
        E1[i, j, k, e] = _inv_q(1, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
        E2[i, j, k, e] = _inv_q(2, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
        E3[i, j, k, e] = _inv_q(3, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
        E4[i, j, k, e] = _inv_q(4, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
        E5[i, j, k, e] = _inv_q(5, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
        E6[i, j, k, e] = _inv_q(6, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
        E7[i, j, k, e] = _inv_q(7, i, j, k, e, ip, w, G1, G2, G3, G4, G5, G6, G7, G8, G9, Fl, Sr, cT, DT, vN)
    end
    return nothing
end

_gigales_const(name::Symbol) = isdefined(@__MODULE__, name) ? getfield(@__MODULE__, name)::Bool :
    error("rhs gpu inviscid: only the GIGALES user_source! is ported ($name not defined)")

rhs_gpu_inv_on(params) = RHS_GPU_INV[] && params.SOL_VARS_TYPE == TOTAL() && params.CL == CL() &&
                         Int(params.neqs) == 7 && params.inputs[:lsource] == true

# the device inviscid element arrays for the current rhs! call -> _RHS_INV_E[]
function _gpu_rhs_inviscid!(params)
    D = _rhs_gpu_data(params)
    npoin = D.npoin; N = D.ngl; nelem = D.nelem
    uaux = params.uaux; qe = params.qp.qe; mp = params.mp
    lmoist = params.inputs[:lmoist]::Bool
    llst = lmoist && params.inputs[:LST]::Bool
    lrad = lmoist && (any(!iszero, mp.flux_lw) || any(!iszero, mp.flux_sw))
    PC = PhysicalConst{TFloat}()
    NU = UV_NUDGE
    P = _InvPar(PC.g, PC.cp, 19000.0, Float64(params.zmax), 1 / 120.0, 1.0e-4,
                _gigales_const(:GIGALES_SPONGE), _gigales_const(:GIGALES_SPONGE_PRIMITIVE),
                _gigales_const(:GIGALES_CORIOLIS), lmoist, llst, lrad, size(uaux, 2),
                NU.on, NU.τinv, NU.zmin, NU.dz, NU.nz, MOIST_XBUOY[])
    t = time()
    c = _rhs_ctx!(params)
    Q = c.Q; qd = c.qe; zd = c.z
    dummy = zd
    own = Any[]                                # what this pass uploads itself (freed at its end)
    up!(x) = (d = _jarr(x); push!(own, d); d)
    smic = lmoist ? (hasproperty(c, :smic) ? c.smic : up!(mp.S_micro)) : dummy; qnd = lmoist ? c.qn : dummy
    # DEV_STORAGE: the forcing / nudging profiles are *static* (read at setup, never
    # written again).  `up!` re-uploaded them on every rhs! call; `_resident` keeps
    # one device copy for the life of the mesh (and is a no-op when the array is
    # already on the device, i.e. under JEXPRESSO_DEV_STORAGE=1).
    flw = lrad ? _resident(mp.flux_lw) : dummy; fsw = lrad ? _resident(mp.flux_sw) : dummy
    rc = llst ? _resident(params.LST.Rad_cool) : dummy; ta = llst ? _resident(params.LST.T_adv) : dummy
    qa = llst ? _resident(params.LST.q_adv) : dummy
    num = NU.on ? _resident(NU.um) : dummy; nvm = NU.on ? _resident(NU.vm) : dummy
    S = _imex_scratch(D)
    Fl = S.Fl; Sr = S.Sr
    t = _rg!(7, t)
    _jfor(_jk_inv_point!, npoin, Fl, Sr, Q, qd, zd, smic, qnd, flw, fsw, rc, ta, qa, num, nvm, P)
    E = S.Einv
    for q = 1:length(E); fill!(E[q], 0); end      # resident: the assembler ACCUMULATES into it
    wJ = _fimp_wJ(D, params)
    _jfor(_jk_inv_elem!, N * N * N * nelem, E..., Fl, Sr, D.cT, D.Gm, D.DT, wJ, Val(N))
    _wb_capturing() && _wb_capture_inviscid!(params, D, E, Fl, Sr, Q, wJ, P.g)
    t = _rg!(8, t)
    _free!(own...)                              # Fl/Sr are the persistent scratch, see _rhs_inv_scratch
    return E                                   # the caller adds it to the call's element arrays
end

# at the start of every device rhs! call: what an interrupted call left behind (an exception in a pass,
# e.g. inside the integrator's warm-up, which swallows it) is freed, with a warning
const _RHS_LEFTOVER_WARNED = Ref(false)
function _rhs_gpu_begin!()
    _RHS_INV_E[] = nothing                   # the element arrays are the resident scratch
    _RHS_CTX_FRESH[] = false          # the next _rhs_ctx! re-uploads uaux once
    return nothing
end

# the call's context: uaux, qe, z (and Tabs, qn when moist).  PERSISTENT across rhs!
# calls (see the header note); qe/z/Tabs/qn are static for a mesh, only uaux changes,
# so a call costs one 8 MB upload instead of three passes uploading it again.
const _RHS_CTX_FRESH = Ref(false)
function _rhs_ctx!(params)
    c = _RHS_CTX[]
    if c !== nothing && length(c.Q) == length(params.uaux) &&
       c.id_conn === params.mesh.connijk && c.id_qe === params.qp.qe &&
       c.id_coords === params.mesh.coords && c.id_tabs === params.mp.Tabs &&
       c.id_qn === params.mp.qn
        _RHS_CTX_FRESH[] || (copyto!(c.Q, params.uaux); _RHS_CTX_FRESH[] = true)
        return c
    end
    c === nothing || _rhs_ctx_free!()          # mesh changed (AMR): rebuild
    mp = params.mp
    moist = size(mp.Tabs, 1) > 1
    Q = _jarr(params.uaux); qd = _jarr(params.qp.qe); zd = _jarr(params.mesh.coords[3, :])
    c = (Q = Q, qe = qd, z = zd, Tabs = moist ? _jarr(mp.Tabs) : zd, qn = moist ? _jarr(mp.qn) : zd,
         id_conn = params.mesh.connijk, id_qe = params.qp.qe,
         id_coords = params.mesh.coords, id_tabs = mp.Tabs, id_qn = mp.qn)
    _RHS_CTX[] = c
    _RHS_CTX_FRESH[] = true
    return c
end
function _rhs_ctx_free!()
    c = _RHS_CTX[]
    c === nothing && return
    # only the context's OWN arrays: Tabs / qn / smic / mp alias the resident scratch (S.Mf)
    _free!(unique(objectid, Any[c.Q, c.qe, c.z])...)
    _RHS_CTX[] = nothing
    return
end

# add element terms E (a tuple of 7 device arrays) into the call's device element arrays
function _rhs_add_E!(E)
    Ei = _RHS_INV_E[]
    if Ei === nothing
        _RHS_INV_E[] = E
    else
        for q = 1:length(E)
            Ei[q] .+= E[q]
        end
        # E is resident scratch (S.Eprec / S.Einv): never freed
    end
    return _RHS_INV_E[]
end

# JEXPRESSO_RHS_GPU_CHECK=1: the first call against inviscid_rhs_el! (its increment of rhs_el)
function _gpu_rhs_inviscid_checked!(u, params, lsource)
    chk = RHS_GPU_CHECK[] && !RHS_INV_CHECKED[]
    if !(u isa CUDA.CuArray)   # S3: the device state is already in the ctx
        u2uaux!(@view(params.uaux[:, :]), u, params.neqs, params.mesh.npoin)
    end
    E = _gpu_rhs_inviscid!(params)
    if chk
        R0 = copy(params.rhs_el)
        inviscid_rhs_el!(u, params, params.mesh.connijk, params.qp.qe, params.mesh.coords, lsource,
                         params.mp.S_micro, params.mp.qn, params.mp.flux_lw, params.mp.flux_sw, params.SD)
        Δ = params.rhs_el .- R0
        copyto!(params.rhs_el, R0)
        for q = 1:7
            Eh = permutedims(Δ[:, :, :, :, q], (2, 3, 4, 1))
            _fimp_compare("rhs inviscid eq $q", Array(E[q]), Eh, nothing, params)
        end
        RHS_INV_CHECKED[] = true
    end
    _rhs_add_E!(E)
    return nothing
end

#=============================================================================
 rhs! on the device, step 3: the viscous element kernel (JACC), JEXPRESSO_RHS_GPU_VISC=1.
 Reproduces _viscous_rhs_el_3d! with SGS_SMAG (compute_sgs_cache! + _expansion_visc!,
 TOTAL, Inexact, ContGal): the element-local strain S_ij, N^2 (dry from theta, moist from
 T, qn and the saturation curves, Shi et al. 2019), Lilly's f_Ri = sqrt(max(0, 1 - Ri/Pr_t)),
 mu_t = rho l^2 |S| f_Ri, the stress tensor for rho u, rho v, rho w, kappa grad s for the
 scalars (Pr_t on hl, Sc_t on the others), and the weak form
     rhs_diff(i,j,k) = - sum_m [dpsi_i(m) C_xi(m,j,k) + dpsi_j(m) C_eta(i,m,k) + dpsi_k(m) C_zeta(i,j,m)],
 C = omega J (contravariant flux). Passes: primitives per global point; V1 per element
 node (gradients, SGS, fluxes -> C, 21 element arrays); V2 per element node (the transposed
 derivative). The SGS diagnostics (mu_turb, f_Ri, N2, S_ij at each point, as the host leaves
 them: the value of the LAST element holding the point) are written back to params.sgs
 (JEXPRESSO_RHS_GPU_SGSDIAG=0 skips that).
=============================================================================#
const RHS_GPU_VISC = Ref(get(ENV, "JEXPRESSO_RHS_GPU_VISC", "0") == "1")
const RHS_VISC_CHECKED = Ref(false)
const RHS_GPU_SGSDIAG = Ref(get(ENV, "JEXPRESSO_RHS_GPU_SGSDIAG", "1") == "1")
const _SGS_OWN = Ref{Any}(nothing)            # (connijk, owner element-node of each point), host

struct _ViscPar
    C_s2::TFloat; Pr_t::TFloat; Sc_t::TFloat; μ_mol::TFloat; κ_mol::TFloat
    g::TFloat; cp::TFloat; Lc::TFloat; Ls::TFloat; Rvap::TFloat; Rair::TFloat; ε::TFloat
    karman::TFloat
    lrich::Bool; ltheta::Bool; lwall::Bool; moist::Bool; diag::Bool
    n2v::Bool                                 # :sgs_n2_virtual, water-vapour buoyancy in the clear-air N2
    n2w::Bool                                 # :sgs_n2_dqw, Durran-Klemp -g/(1+qw) dqw/dz (qw = qt) in the cloudy N2
    v1::TFloat; v2::TFloat; v3::TFloat; v4::TFloat; v5::TFloat; v6::TFloat; v7::TFloat
    np::Int
    mom_dir::Bool
    scalar_dir::Bool
end

rhs_gpu_visc_on(params) = RHS_GPU_VISC[] && params.sgs isa SGS_SMAG && !params.sgs.lpert &&
                          params.SOL_VARS_TYPE == TOTAL() && Int(params.neqs) == 7 &&
                          params.inputs[:lvisc] == true

function _jk_prim!(ip, Up, Q)
    @inbounds begin
        ρ = Q[ip, 1]
        Up[ip, 1] = ρ
        for c = 2:7
            Up[ip, c] = Q[ip, c] / ρ
        end
    end
    return nothing
end

# d/d(xi,eta,zeta) of a point field at element node (i,j,k,e)
@inline function _grad3(A, c, i, j, k, e, cT, DT, ::Val{N}) where {N}
    a = 0.0; b = 0.0; d = 0.0
    @inbounds for m = 1:N
        a += DT[i, m] * A[cT[m, j, k, e], c]
        b += DT[j, m] * A[cT[i, m, k, e], c]
        d += DT[k, m] * A[cT[i, j, m, e], c]
    end
    return a, b, d
end
@inline function _grad3v(A, i, j, k, e, cT, DT, ::Val{N}) where {N}
    a = 0.0; b = 0.0; d = 0.0
    @inbounds for m = 1:N
        a += DT[i, m] * A[cT[m, j, k, e]]
        b += DT[j, m] * A[cT[i, m, k, e]]
        d += DT[k, m] * A[cT[i, j, m, e]]
    end
    return a, b, d
end

@inline function _vstore!(Cx, Cy, Cz, i, j, k, e, q, fx, fy, fz, G1, G2, G3, G4, G5, G6, G7, G8, G9)
    @inbounds begin
        Cx[i, j, k, e, q] = G1 * fx + G4 * fy + G7 * fz
        Cy[i, j, k, e, q] = G2 * fx + G5 * fy + G8 * fz
        Cz[i, j, k, e, q] = G3 * fx + G6 * fy + G9 * fz
    end
    return nothing
end

# V1: SGS + fluxes at element node t -> contravariant fluxes C (x omega J), SGS diagnostics SD
function _jk_visc_v1!(t, Cx, Cy, Cz, SD, Up, Q, Tabs, qn, zwall, Δ2e, Fx, Fy, cT, Gm, wJ, DT, P::_ViscPar, vN::Val{N}) where {N}
    @inbounds begin
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        ip = cT[i, j, k, e]
        grx = P.mom_dir ? Fx[e] : 1.0; gry = P.mom_dir ? Fy[e] : 1.0
        G1 = Gm[i, j, k, 1, e]; G2 = Gm[i, j, k, 2, e]; G3 = Gm[i, j, k, 3, e]
        G4 = Gm[i, j, k, 4, e]; G5 = Gm[i, j, k, 5, e]; G6 = Gm[i, j, k, 6, e]
        G7 = Gm[i, j, k, 7, e]; G8 = Gm[i, j, k, 8, e]; G9 = Gm[i, j, k, 9, e]
        iw = 1.0 / wJ[i, j, k, e]
        ξx = G1 * iw; ηx = G2 * iw; ζx = G3 * iw
        ξy = G4 * iw; ηy = G5 * iw; ζy = G6 * iw
        ξz = G7 * iw; ηz = G8 * iw; ζz = G9 * iw

        a, b, d = _grad3(Up, 2, i, j, k, e, cT, DT, vN)
        dudx = a * ξx + b * ηx + d * ζx; dudy = a * ξy + b * ηy + d * ζy; dudz = a * ξz + b * ηz + d * ζz
        a, b, d = _grad3(Up, 3, i, j, k, e, cT, DT, vN)
        dvdx = a * ξx + b * ηx + d * ζx; dvdy = a * ξy + b * ηy + d * ζy; dvdz = a * ξz + b * ηz + d * ζz
        a, b, d = _grad3(Up, 4, i, j, k, e, cT, DT, vN)
        dwdx = a * ξx + b * ηx + d * ζx; dwdy = a * ξy + b * ηy + d * ζy; dwdz = a * ξz + b * ηz + d * ζz

        S11 = dudx; S22 = dvdy; S33 = dwdz
        S12 = 0.5 * (dudy + dvdx); S13 = 0.5 * (dudz + dwdx); S23 = 0.5 * (dvdz + dwdy)
        SS = S11 * S11 + S22 * S22 + S33 * S33 + 2.0 * (S12 * S12 + S13 * S13 + S23 * S23)
        Sij2 = 2.0 * SS
        Sij = sqrt(Sij2)

        N2 = 0.0
        if P.lrich
            if !P.moist
                a, b, d = _grad3(Up, 5, i, j, k, e, cT, DT, vN)
                θr = Up[ip, 5]
                dθdz = a * ξz + b * ηz + d * ζz
                N2 = abs(θr) > SGS_THETA_FLOOR ? (P.g / θr) * dθdz : 0.0
            else
                T = Tabs[ip]; pr = Q[ip, P.np] / 100.0
                a, b, d = _grad3v(Tabs, i, j, k, e, cT, DT, vN)
                dTdz = a * ξz + b * ηz + d * ζz
                a, b, d = _grad3v(qn, i, j, k, e, cT, DT, vN)
                dqndz = a * ξz + b * ηz + d * ζz
                β = T >= 273.15 ? 1.0 : T > 233.15 ? (T - 233.15) / 40.0 : 0.0
                qs_w = qsatw(T, pr); qs_i = qsati(T, pr)
                qs_bl = β * qs_w + (1.0 - β) * qs_i
                if qn[ip] > 0.0
                    dqsdT = β * dtqsatw(T, pr) + (1.0 - β) * dtqsati(T, pr)
                    Γw = (P.g / P.cp) * (1.0 + P.Lc * qs_w / (P.Rair * T)) / (1.0 + P.Lc^2 * qs_w / (P.cp * P.Rvap * T^2))
                    Γi = (P.g / P.cp) * (1.0 + P.Ls * qs_i / (P.Rair * T)) / (1.0 + P.Ls^2 * qs_i / (P.cp * P.Rvap * T^2))
                    Γ = β * Γw + (1.0 - β) * Γi
                    if P.n2w
                        # Durran & Klemp (1982): - g/(1+qw) dqw/dz with qw = qs + qn = qt at a saturated point
                        # (dqn/dz alone drops dqs/dz: a saturated moist adiabat came out unstable by g dqs/dz)
                        a, b, d = _grad3(Up, 6, i, j, k, e, cT, DT, vN)
                        dqwdz = a * ξz + b * ηz + d * ζz
                        N2 = (P.g / T) * (dTdz + Γ) * (1.0 + T / (P.ε + qs_bl) * dqsdT) - P.g / (1.0 + Up[ip, 6]) * dqwdz
                    else
                        N2 = (P.g / T) * (dTdz + Γ) * (1.0 + T / (P.ε + qs_bl) * dqsdT) - P.g / (1.0 + qn[ip]) * dqndz
                    end
                else
                    N2 = (P.g / T) * (dTdz + P.g / P.cp)
                    if P.n2v
                        # + the water-vapour (virtual temperature) buoyancy, as SAM's buoy_sgs (epsv T dqv/dz):
                        # N2 = (g/theta_v) dtheta_v/dz. The moist surface layer of the maritime case is
                        # unstable in theta_v while neutral in theta (Bowen ratio ~0.1)
                        a, b, d = _grad3(Up, 6, i, j, k, e, cT, DT, vN)
                        dqvdz = (a * ξz + b * ηz + d * ζz) - dqndz
                        N2 += P.g * 0.608 * dqvdz / (1.0 + 0.608 * (Up[ip, 6] - qn[ip]))
                    end
                end
            end
        end
        fRi = 1.0
        if P.lrich
            Ri = Sij2 > 1e-12 ? N2 / Sij2 : 0.0
            fRi = sgs_stability_function(Ri, P.Pr_t)
        end
        ρ = Up[ip, 1]
        ℓ2 = sgs_mixing_length2(P.C_s2, Δ2e[e], P.lwall ? zwall[ip] : 0.0, P.karman, P.lwall)
        μt = ρ * ℓ2 * Sij * fRi
        if P.diag
            SD[i, j, k, e, 1] = μt; SD[i, j, k, e, 2] = fRi; SD[i, j, k, e, 3] = N2
            SD[i, j, k, e, 4] = S11; SD[i, j, k, e, 5] = S22; SD[i, j, k, e, 6] = S33
            SD[i, j, k, e, 7] = S12; SD[i, j, k, e, 8] = S13; SD[i, j, k, e, 9] = S23
        end

        div_u = dudx + dvdy + dwdz
        # rho u, rho v, rho w: SAM-CEM factors act on physical x/y fluxes only.
        μe = (P.μ_mol + μt) * P.v2
        _vstore!(Cx, Cy, Cz, i, j, k, e, 2, (2.0 * μe * dudx - (2.0 / 3.0) * μe * div_u) * grx, μe * (dudy + dvdx) * gry, μe * (dudz + dwdx),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        μe = (P.μ_mol + μt) * P.v3
        _vstore!(Cx, Cy, Cz, i, j, k, e, 3, μe * (dudy + dvdx) * grx, (2.0 * μe * dvdy - (2.0 / 3.0) * μe * div_u) * gry, μe * (dvdz + dwdy),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        μe = (P.μ_mol + μt) * P.v4
        _vstore!(Cx, Cy, Cz, i, j, k, e, 4, μe * (dudz + dwdx) * grx, μe * (dvdz + dwdy) * gry, 2.0 * μe * dwdz - (2.0 / 3.0) * μe * div_u,
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        # scalars: hl with Pr_t (dynamic), the others with Sc_t
        grx = P.scalar_dir ? Fx[e] : 1.0; gry = P.scalar_dir ? Fy[e] : 1.0
        κt = μt / P.Pr_t
        κ = P.ltheta ? κt * P.v5 : (ρ * P.κ_mol + κt) * P.v5
        a, b, d = _grad3(Up, 5, i, j, k, e, cT, DT, vN)
        _vstore!(Cx, Cy, Cz, i, j, k, e, 5, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        κs = μt / P.Sc_t
        κ = (ρ * P.κ_mol + κs) * P.v6
        a, b, d = _grad3(Up, 6, i, j, k, e, cT, DT, vN)
        _vstore!(Cx, Cy, Cz, i, j, k, e, 6, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        κ = (ρ * P.κ_mol + κs) * P.v7
        a, b, d = _grad3(Up, 7, i, j, k, e, cT, DT, vN)
        _vstore!(Cx, Cy, Cz, i, j, k, e, 7, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                 G1, G2, G3, G4, G5, G6, G7, G8, G9)
        κ = (ρ * P.κ_mol + κs) * P.v1
        if κ != 0.0
            a, b, d = _grad3(Up, 1, i, j, k, e, cT, DT, vN)
            _vstore!(Cx, Cy, Cz, i, j, k, e, 1, κ * (a * ξx + b * ηx + d * ζx) * grx, κ * (a * ξy + b * ηy + d * ζy) * gry, κ * (a * ξz + b * ηz + d * ζz),
                     G1, G2, G3, G4, G5, G6, G7, G8, G9)
        else
            Cx[i, j, k, e, 1] = 0.0; Cy[i, j, k, e, 1] = 0.0; Cz[i, j, k, e, 1] = 0.0
        end
    end
    return nothing
end

@inline function _visc_q(q, i, j, k, e, Cx, Cy, Cz, DT, ::Val{N}) where {N}
    s = 0.0
    @inbounds for m = 1:N
        s += DT[m, i] * Cx[m, j, k, e, q] + DT[m, j] * Cy[i, m, k, e, q] + DT[m, k] * Cz[i, j, m, e, q]
    end
    return -s
end

# V2: the weak-form (transposed) derivative of C into the 7 element arrays
function _jk_visc_v2!(t, E1, E2, E3, E4, E5, E6, E7, Cx, Cy, Cz, DT, vN::Val{N}) where {N}
    @inbounds begin
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        E1[i, j, k, e] = _visc_q(1, i, j, k, e, Cx, Cy, Cz, DT, vN)
        E2[i, j, k, e] = _visc_q(2, i, j, k, e, Cx, Cy, Cz, DT, vN)
        E3[i, j, k, e] = _visc_q(3, i, j, k, e, Cx, Cy, Cz, DT, vN)
        E4[i, j, k, e] = _visc_q(4, i, j, k, e, Cx, Cy, Cz, DT, vN)
        E5[i, j, k, e] = _visc_q(5, i, j, k, e, Cx, Cy, Cz, DT, vN)
        E6[i, j, k, e] = _visc_q(6, i, j, k, e, Cx, Cy, Cz, DT, vN)
        E7[i, j, k, e] = _visc_q(7, i, j, k, e, Cx, Cy, Cz, DT, vN)
    end
    return nothing
end

# the SGS diagnostics at each point from its owner element node
function _jk_sgs_own!(ip, Out, SD, own, ::Val{N}) where {N}
    @inbounds begin
        t = Int(own[ip])
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        for c = 1:9
            Out[ip, c] = SD[i, j, k, e, c]
        end
    end
    return nothing
end

# owner element node of each point in the host's loop order (iel ascending: the last element wins)
function _sgs_owner(params)
    conn = params.mesh.connijk
    c = _SGS_OWN[]
    (c !== nothing && c[1] === conn) && return c[2]
    nelem = Int(params.mesh.nelem); N = Int(params.mesh.ngl); npoin = Int(params.mesh.npoin)
    own = zeros(Int32, npoin)
    @inbounds for iel = 1:nelem, m = 1:N, l = 1:N, k = 1:N
        own[conn[iel, k, l, m]] = Int32(k + (l - 1) * N + (m - 1) * N * N + (iel - 1) * N * N * N)
    end
    _SGS_OWN[] = (conn, own)
    return own
end

# --- the viscous kernel's per-mesh scratch -----------------------------------
# Two kinds of per-call work here were pure overhead. The static element fields
# (Δ2, the SAM directional factors Fx/Fy and the wall distance) are functions of
# the mesh only, yet they were rebuilt as host vectors and uploaded on every
# call; and the element scratch (Up, the three contravariant flux arrays, the SGS
# diagnostics SD and the 7 element term arrays E) was allocated and freed on
# every call. Both live for the life of the mesh now, keyed on the SchurGPUData
# instance D -- _schur_gpu_data compares the host conn/metrics identity and builds
# a new D on every remesh, so a new mesh rebuilds all of this.
# Every array below is pure scratch: Up at every point (all 7 columns), Cx/Cy/Cz
# at every element node for every one of the 7 equations, SD at every element node
# for all 9 diagnostics, E at every element node -- each element is written before
# it is read, so reusing them cannot change a result. (The device copies of the
# static host vectors come from _resident, which keeps one copy per host array.)
mutable struct _ViscScratch
    D::Any                                    # the SchurGPUData this was built for (identity)
    id_zwall::Any                             # sgs.zwall identity
    lwall::Bool; dir::Bool; diag::Bool
    Δ2::Vector{TFloat}; Fx::Vector{TFloat}; Fy::Vector{TFloat}; zw::Vector{TFloat}
    Up::Any; Cx::Any; Cy::Any; Cz::Any; SD::Any; E::Any; Out::Any; own::Any
    H::Matrix{TFloat}
end
const _VISC_SCRATCH = Ref{Any}(nothing)

# drop the device mirrors of the scratch's host arrays (a remesh drops them; the
# arrays themselves go when the scratch struct does)
function _resident_drop!(xs...)
    c = _RHS_RESIDENT[]
    for h in xs
        while (i = findfirst(t -> t[1] === h, c)) !== nothing
            deleteat!(c, i)
        end
    end
    return nothing
end

# build / refresh the per-mesh scratch of _gpu_rhs_viscous!
function _visc_scratch(D, params, P::_ViscPar, diag::Bool)
    nelem = D.nelem; N = D.ngl; npoin = D.npoin
    mesh = params.mesh; sgs = params.sgs
    dir = P.mom_dir || P.scalar_dir
    S = _VISC_SCRATCH[]
    if S !== nothing && S.D === D && S.id_zwall === sgs.zwall && S.lwall === P.lwall &&
       S.dir === dir && S.diag === diag
        return S
    end
    if S !== nothing
        _resident_drop!(S.Δ2, S.Fx, S.Fy, S.zw)
        empty!(_RHS_KEEP)                      # the old buffers may go back to the pool now
        _free!(unique(objectid, Any[S.Up, S.Cx, S.Cy, S.Cz, S.SD, S.E..., S.Out, S.own])...)
        _VISC_SCRATCH[] = nothing
    end
    # the filter width per element, as _viscous_rhs_el_3d!
    nop = Int(mesh.nop); Δf = mesh.Δelem_filter
    luse = length(Δf) == nelem && nop > 0
    Δ2 = Vector{TFloat}(undef, nelem)
    @inbounds for iel = 1:nelem
        Δe = luse ? Δf[iel] / nop : calculate_effective_delta(Float64(mesh.Δeffective_l), mesh.ad_lvl[iel])
        Δ2[iel] = Δe^2
    end
    # the SAM directional factors: one unless the directional splitting is on, and
    # then still rebuilt on the current mesh so AMR cannot leave stale factors
    Fx = ones(TFloat, nelem); Fy = ones(TFloat, nelem)
    if dir || get(ENV, "DBG_SGS_SPLIT_CHECK", "false") == "true"
        conn = mesh.connijk
        @inbounds for e = 1:nelem
            x0 = mesh.x[conn[e, 1, 1, 1]]; y0 = mesh.y[conn[e, 1, 1, 1]]; z0 = mesh.z[conn[e, 1, 1, 1]]
            hx = max(abs(mesh.x[conn[e, N, 1, 1]] - x0), abs(mesh.x[conn[e, 1, N, 1]] - x0), abs(mesh.x[conn[e, 1, 1, N]] - x0))
            hy = max(abs(mesh.y[conn[e, N, 1, 1]] - y0), abs(mesh.y[conn[e, 1, N, 1]] - y0), abs(mesh.y[conn[e, 1, 1, N]] - y0))
            hz = max(abs(mesh.z[conn[e, N, 1, 1]] - z0), abs(mesh.z[conn[e, 1, N, 1]] - z0), abs(mesh.z[conn[e, 1, 1, N]] - z0))
            Fx[e] = min(16.0, (hx / max(hz, 1.0e-12))^2)
            Fy[e] = min(16.0, (hy / max(hz, 1.0e-12))^2)
        end
    end
    zw = P.lwall ? Vector{TFloat}(sgs.zwall) : Δ2
    Up = JACC.zeros(_jb(), TFloat, npoin, 7)
    Cx = JACC.zeros(_jb(), TFloat, N, N, N, nelem, 7); Cy = JACC.zeros(_jb(), TFloat, N, N, N, nelem, 7)
    Cz = JACC.zeros(_jb(), TFloat, N, N, N, nelem, 7)
    SD = diag ? JACC.zeros(_jb(), TFloat, N, N, N, nelem, 9) : Cx
    E = ntuple(_ -> JACC.zeros(_jb(), TFloat, N, N, N, nelem), 7)
    Out = diag ? JACC.zeros(_jb(), TFloat, npoin, 9) : Cx
    own = _jarr(_sgs_owner(params))
    H = diag ? Matrix{TFloat}(undef, npoin, 9) : Matrix{TFloat}(undef, 0, 0)
    S = _ViscScratch(D, sgs.zwall, P.lwall, dir, diag, Δ2, Fx, Fy, zw,
                     Up, Cx, Cy, Cz, SD, E, Out, own, H)
    # never handed back to the pool: _rhs_add_E! / _gpu_rhs_assemble! / _rhs_gpu_begin!
    # free what they consumed, and these are reused by the next call
    for x in (Up, Cx, Cy, Cz, SD, E..., Out, own); push!(_RHS_KEEP, x); end
    _VISC_SCRATCH[] = S
    return S
end

function _gpu_rhs_viscous!(params)
    D = _rhs_gpu_data(params)
    npoin = D.npoin; N = D.ngl; nelem = D.nelem
    sgs = params.sgs; mp = params.mp; mesh = params.mesh
    moist = size(mp.Tabs, 1) > 1
    vc = params.visc_coeff
    diag = RHS_GPU_SGSDIAG[]
    P = _ViscPar(sgs.C_s2, sgs.Pr_t, sgs.Sc_t, sgs.μ_mol, sgs.κ_mol, sgs.g, sgs.cp, sgs.Lc, sgs.Ls, sgs.Rvap, sgs.Rair,
                 sgs.ε_ratio, sgs.karman, sgs.lrichardson, sgs.ltheta_eqn, sgs.lwall_damping, moist, diag, SGS_N2_VIRTUAL[], SGS_N2_DQW[],
                 vc[1], vc[2], vc[3], vc[4], vc[5], vc[6], vc[7], size(params.uaux, 2),
                 get(params.inputs, :sgs_sam_direction_momentum, get(params.inputs, :sgs_sam_direction, false)),
                 get(params.inputs, :sgs_sam_direction_scalar, get(params.inputs, :sgs_sam_direction, false)))
    S = _visc_scratch(D, params, P, diag)
    Up = S.Up; Cx = S.Cx; Cy = S.Cy; Cz = S.Cz; SD = S.SD; E = S.E
    t = time()
    c = _rhs_ctx!(params)
    Δ2d = _resident(S.Δ2); Fxd = _resident(S.Fx); Fyd = _resident(S.Fy)
    zw = P.lwall ? _resident(S.zw) : Δ2d
    t = _rg!(9, t)
    _jfor(_jk_prim!, npoin, Up, c.Q)
    wJ = _fimp_wJ(D, params)
    _jfor(_jk_visc_v1!, N * N * N * nelem, Cx, Cy, Cz, SD, Up, c.Q, c.Tabs, c.qn, zw, Δ2d, Fxd, Fyd, D.cT, D.Gm, wJ, D.DT, P, Val(N))
    _wb_split_check!(params, D, Cx, Cy, Cz, Up, c, zw, Δ2d, Fxd, Fyd, wJ, P)
    _jfor(_jk_visc_v2!, N * N * N * nelem, E..., Cx, Cy, Cz, D.DT, Val(N))
    _wb_capturing() && _wb_capture_viscous!(params, D, Cx, Cy, Cz)
    t = _rg!(10, t)
    if diag
        Out = S.Out; own = S.own; H = S.H
        _jfor(_jk_sgs_own!, npoin, Out, SD, own, Val(N))
        copyto!(H, 1, Out, 1, length(H))
        copyto!(sgs.μ_turb, view(H, :, 1)); copyto!(sgs.f_Ri, view(H, :, 2)); copyto!(sgs.N2, view(H, :, 3))
        copyto!(sgs.S11, view(H, :, 4)); copyto!(sgs.S22, view(H, :, 5)); copyto!(sgs.S33, view(H, :, 6))
        copyto!(sgs.S12, view(H, :, 7)); copyto!(sgs.S13, view(H, :, 8)); copyto!(sgs.S23, view(H, :, 9))
        t = _rg!(11, t)
    end
    return E
end

# JEXPRESSO_RHS_GPU_CHECK=1: the first call against viscous_rhs_el! (rhs_diff_el and the SGS cache)
function _gpu_rhs_viscous_checked!(u, params)
    chk = RHS_GPU_CHECK[] && !RHS_VISC_CHECKED[]
    E = _gpu_rhs_viscous!(params)
    if chk
        sgs = params.sgs
        dg = RHS_GPU_SGSDIAG[] ? (copy(sgs.μ_turb), copy(sgs.N2), copy(sgs.S13)) : nothing
        resetRHSToZero_viscous!(params, params.SD)
        viscous_rhs_el!(u, params, params.mesh.connijk, params.qp.qe, params.SD)
        for q = 1:7
            Eh = permutedims(params.rhs_diff_el[:, :, :, :, q], (2, 3, 4, 1))
            _fimp_compare("rhs viscous eq $q", Array(E[q]), Eh, nothing, params)
        end
        if dg !== nothing
            _fimp_compare("rhs viscous mu_turb", dg[1], sgs.μ_turb, nothing, params)
            _fimp_compare("rhs viscous N2", dg[2], sgs.N2, nothing, params)
            _fimp_compare("rhs viscous S13", dg[3], sgs.S13, nothing, params)
        end
        resetRHSToZero_viscous!(params, params.SD)
        RHS_VISC_CHECKED[] = true
    end
    _rhs_add_E!(E)
    return nothing
end

#=============================================================================
 rhs! on the device, step 4: the front end (JEXPRESSO_RHS_GPU_FRONT=1). One upload of the
 stage state; on the device: the conformity projection (_ncm_project!), the Dirichlet walls
 (user_bc_dirichlet!: the normal momentum removed at the non-periodic boundary nodes, with the
 host's AlmostEqual test and face order), the SAM microphysics (saturation adjustment, Pm,
 dqp/dt; TOTAL, 3D) and the precipitation / ice-sedimentation terms (micro2rhs!). The state
 and the microphysics fields go back to the host (u, uaux and params.mp, which the MOST
 surface fluxes and the output read) and stay in the call's context for the inviscid and
 viscous passes.
=============================================================================#
const RHS_GPU_FRONT = Ref(get(ENV, "JEXPRESSO_RHS_GPU_FRONT", "0") == "1")
const RHS_FRONT_CHECKED = Ref(false)
const _BDY_CACHE = Ref{Any}(nothing)
const _MP_FIELDS = (:Tabs, :qn, :qc, :qi, :qr, :qs, :qg, :Pr, :Ps, :Pg, :S_micro, :qsatt)

rhs_gpu_front_on(params) = RHS_GPU_FRONT[] && params.SOL_VARS_TYPE == TOTAL() && Int(params.neqs) == 7 &&
    params.inputs[:lmoist] == true && size(params.mp.Tabs, 1) > 1 && size(params.uaux, 2) == 8

# the non-periodic boundary face nodes, grouped by point, each with its normals in the host's face order

function _bdy_nodes(params)
    mesh = params.mesh; m = params.metrics
    c = _BDY_CACHE[]
    (c !== nothing && c[1] === mesh.poin_in_bdy_face) && return c[2]
    N = Int(mesh.ngl)
    per = ("periodicx", "periodic1", "periodicz", "periodic2", "periodicy", "periodic3")
    lists = Dict{Int, Vector{NTuple{3, Float64}}}()
    order = Int[]
    for iface = 1:Int(mesh.nfaces_bdy)
        mesh.bdy_face_type[iface] in per && continue
        for i = 1:N, j = 1:N
            ip = mesh.poin_in_bdy_face[iface, i, j]
            haskey(lists, ip) || (lists[ip] = NTuple{3, Float64}[]; push!(order, ip))
            push!(lists[ip], (m.nx[iface, i, j], m.ny[iface, i, j], m.nz[iface, i, j]))
        end
    end
    ptr = Int32[1]; ips = Int32[]; nrm = TFloat[]
    for ip in order
        push!(ips, ip)
        for n in lists[ip]; append!(nrm, n); end
        push!(ptr, ptr[end] + length(lists[ip]))
    end
    r = (ips = ips, ptr = ptr, nrm = reshape(nrm, 3, :))
    _BDY_CACHE[] = (mesh.poin_in_bdy_face, r)
    return r
end

# Kopriva's AlmostEqual (Kopriva_functions.jl), eps 1e-6
@inline function _almost_equal(a, b)
    ϵ = 0.000001
    if (a == 0) || (b == 0) || (a <= ϵ) || (b <= ϵ)
        return abs(a - b) <= 2 * ϵ
    else
        return (abs(a - b) <= ϵ * abs(a)) && (abs(a - b) <= ϵ * abs(b))
    end
end

function _jk_bc_dir!(n, Q, ips, ptr, nrm)
    @inbounds begin
        ip = Int(ips[n])
        for s = Int(ptr[n]):Int(ptr[n + 1]) - 1
            nx = nrm[1, s]; ny = nrm[2, s]; nz = nrm[3, s]
            q2 = Q[ip, 2]; q3 = Q[ip, 3]; q4 = Q[ip, 4]
            qnl = nx * q2 + ny * q3 + nz * q4
            b2 = q2 - qnl * nx; b3 = q3 - qnl * ny; b4 = q4 - qnl * nz
            (!_almost_equal(b2, q2) && !_almost_equal(b2, 4325789.0)) && (Q[ip, 2] = b2)
            (!_almost_equal(b3, q3) && !_almost_equal(b3, 4325789.0)) && (Q[ip, 3] = b3)
            (!_almost_equal(b4, q4) && !_almost_equal(b4, 4325789.0)) && (Q[ip, 4] = b4)
        end
    end
    return nothing
end

# saturation_adjustment_sam_microphysics! + compute_Pm! + compute_dqpdt_sam_micro! at one point (TOTAL, 3D)
# JEXPRESSO_PREC: the saturation-adjustment Newton loop converges on |dT| < tol (Kelvin).
# `fff` is O(lstarn*(qt-qsat) + lstarp*qp) ~ O(100), so Float32 round-off (~1.2e-7 relative)
# already perturbs dT by ~1e-5 K through dfff.  A 1e-4 K tolerance therefore sits ON the
# Float32 noise floor: the loop never exits except through the 50-step cap, and the linear
# extrapolation that follows (qsat += dT*dqsat) then pushes qsat negative, which makes
# qnv = qt - qsat explode and blows the enthalpy flux up by that factor in one stage.
# Float64 keeps exactly the tolerance it has always had.
const MICRO_DT_TOL = TFloat === Float32 ? 1.0e-3 : 1.0e-4

function _jk_micro!(ip, Q, qe, z, Tabs, qn, qc, qi, qr, qs, qg, Pr, Ps, Pg, Smic, qsatt,
                    MC::MicrophysicalConst{TFloat}, PC::PhysicalConst{TFloat})
    @inbounds begin
        T00n = MC.T00n; T0n = MC.T0n; T00p = MC.T00p; T0p = MC.T0p; T00g = MC.T00g; T0g = MC.T0g
        Lc = MC.Lc; Lf = MC.Lf; Ls = MC.Ls
        g = PC.g; cp = PC.cp; Rair = PC.Rair
        fac_cond = Lc / cp; fac_fus = Lf / cp; fac_sub = Ls / cp
        ρ = Q[ip, 1]
        hl = Q[ip, 5] / ρ
        qt = max(0.0, Q[ip, 6]) / ρ
        qp = max(0.0, Q[ip, 7]) / ρ
        Q[ip, 6] = max(0.0, Q[ip, 6])
        Q[ip, 7] = max(0.0, Q[ip, 7])
        if ρ <= 0.0
            qr[ip] = 0.0; qs[ip] = 0.0; qg[ip] = 0.0; qn[ip] = 0.0; qc[ip] = 0.0; qi[ip] = 0.0; qsatt[ip] = 0.0
            Tabs[ip] = (qe[ip, 5] / qe[ip, 1] - g * z[ip]) / cp
            Q[ip, 8] = qe[ip, 8]
            Pr[ip] = 0.0; Ps[ip] = 0.0; Pg[ip] = 0.0; Smic[ip] = 0.0
            return nothing
        end
        T = (hl - g * z[ip]) / cp
        an = 1 / (T0n - T00n); bn = T00n * an
        ap = 1 / (T0p - T00p); bp = T00p * ap
        ag = 1 / (T0g - T00g)
        ωp = max(0.0, min(1.0, ap * T - bp))
        T1 = T + (fac_cond + (1 - ωp) * fac_fus) * qp
        Tv = T1 * (1 + 0.61 * qt - qp)
        P = ρ * Tv * Rair
        if T1 >= T0p
            T1 = T + fac_cond * qp
            Tv = T1 * (1 + 0.61 * qt - qp); P = ρ * Tv * Rair
        elseif T1 <= T00p
            T1 = T + fac_sub * qp
            Tv = T1 * (1 + 0.61 * qt - qp); P = ρ * Tv * Rair
        else
            ωp = max(0.0, min(1.0, ap * T1 - bp))
            T1 = T + (fac_cond + (1 - ωp) * fac_fus) * qp
            Tv = T1 * (1 + 0.61 * qt - qp); P = ρ * Tv * Rair
        end
        if T1 >= T0n
            qsat = max(0.0, qsatw(T1, P / 100))
        elseif T1 <= T00n
            qsat = max(0.0, qsati(T1, P / 100))
        else
            ωn = max(0.0, min(1.0, an * T1 - bn))
            qsat = max(0.0, ωn * qsatw(T1, P / 100) + (1 - ωn) * qsati(T1, P / 100))
        end
        qnv = 0.0
        if qt > qsat
            Tv = T1 * (1 + 0.61 * min(qt, qsat) - qp - max(0.0, qt - qsat))
            P = ρ * Tv * Rair
            niter = 0
            dT = 100.0
            dqsat = 0.0
            while abs(dT) > MICRO_DT_TOL && niter < 50
                if T1 >= T0n
                    lstarn = fac_cond; dlstarn = 0.0
                    qsat = max(qsatw(T1, P / 100), 0.0)
                    dqsat = dtqsatw(T1, P / 100)
                elseif T1 <= T00n
                    lstarn = fac_sub; dlstarn = 0.0
                    qsat = max(qsati(T1, P / 100), 0.0)
                    dqsat = dtqsati(T1, P / 100)
                else
                    ωn = max(0.0, min(1.0, an * T1 - bn))
                    dωn = an
                    lstarn = fac_cond + (1 - ωn) * fac_fus
                    dlstarn = -dωn * fac_fus
                    qsat = max(0.0, ωn * qsatw(T1, P / 100) + (1 - ωn) * qsati(T1, P / 100))
                    dqsat = ωn * dtqsatw(T1, P / 100) + (1 - ωn) * dtqsati(T1, P / 100) + dωn * qsatw(T1, P / 100) - dωn * qsati(T1, P / 100)
                end
                if T1 >= T0p
                    lstarp = fac_cond; dlstarp = 0.0
                elseif T1 <= T00p
                    lstarp = fac_sub; dlstarp = 0.0
                else
                    lstarp = fac_cond + (1 - max(0.0, min(1.0, ap * T1 - bp))) * fac_fus
                    dlstarp = -ap * fac_fus
                end
                fff = T - T1 + lstarn * (qt - qsat) + lstarp * qp
                dfff = dlstarn * (qt - qsat) - lstarn * dqsat - 1 + dlstarp * qp
                dT = -fff / dfff
                niter = niter + 1
                T1 = T1 + dT
                Tv = T1 * (1 + 0.61 * min(qt, qsat) - qp - max(0.0, qt - qsat))
                P = ρ * Tv * Rair
            end
            qsat = qsat + dT * dqsat
            qnv = max(0.0, qt - qsat)
        end
        qsatt[ip] = qsat
        qn[ip] = qnv
        Tabs[ip] = T1
        ωn = max(0.0, min(1.0, an * T1 - bn))
        ωp = max(0.0, min(1.0, ap * T1 - bp))
        ωg = max(0.0, min(1.0, ag * T1 - T00g * ag))
        qcv = max(0.0, ωn * qnv); qiv = max(0.0, (1 - ωn) * qnv)
        qrv = max(0.0, ωp * qp); qsv = max(0.0, (1 - ωp) * (1 - ωg) * qp); qgv = max(0.0, (1 - ωp) * ωg * qp)
        qc[ip] = qcv; qi[ip] = qiv; qr[ip] = qrv; qs[ip] = qsv; qg[ip] = qgv
        pnew = ρ * Tv * Rair                              # moistPressure(; ρ, Tv, qv = qt - qn) = ρ Tv Rair
        Q[ip, 8] = pnew

        # compute_Pm! (ρ > 0 here)
        ρ0 = MC.ρ0
        Pr[ip] = (MC.a_rain * MC.γ4br) / 6 * (π * MC.ρ_rain * MC.N0_rain)^(-MC.b_rain / 4) * (ρ0 / ρ)^(0.5) * max(0.0, ρ * qrv)^(1 + MC.b_rain / 4)
        Ps[ip] = (MC.a_snow * MC.γ4bs) / 6 * (π * MC.ρ_snow * MC.N0_snow)^(-MC.b_snow / 4) * (ρ0 / ρ)^(0.5) * max(0.0, ρ * qsv)^(1 + MC.b_snow / 4)
        Pg[ip] = (MC.a_graupel * MC.γ4bg) / 6 * (π * MC.ρ_graupel * MC.N0_graupel)^(-MC.b_graupel / 4) * (ρ0 / ρ)^(0.5) * max(0.0, ρ * qgv)^(1 + MC.b_graupel / 4)

        # compute_dqpdt_sam_micro! (qt, qp from the clipped state, the new pressure)
        qt2 = Q[ip, 6] / Q[ip, 1]; qp2 = Q[ip, 7] / Q[ip, 1]
        Smic[ip] = _sam_dqpdt(ρ, qt2, qp2, T1, qnv, qcv, qiv, qrv, qsv, qgv, qsat, pnew, MC, PC)
    end
    return nothing
end

@inline function _sam_dqpdt(ρ, qt, qp, T, qn, qc, qi, qr, qs, qg, qsatt, pr, MC, PC)
    a_rain = MC.a_rain; b_rain = MC.b_rain; N0_rain = MC.N0_rain; Er_c = MC.Er_c; Er_i = MC.Er_i
    γ3br = MC.γ3br; ρ_rain = MC.ρ_rain; C_rain = MC.C_rain; a_fr = MC.a_fr; b_fr = MC.b_fr; γ5br = MC.γ5br
    a_snow = MC.a_snow; b_snow = MC.b_snow; N0_snow = MC.N0_snow; Es_c = MC.Es_c; Es_i = MC.Es_i
    γ3bs = MC.γ3bs; ρ_snow = MC.ρ_snow; C_snow = MC.C_snow; a_fs = MC.a_fs; b_fs = MC.b_fs; γ5bs = MC.γ5bs
    a_graupel = MC.a_graupel; b_graupel = MC.b_graupel; N0_graupel = MC.N0_graupel; Eg_c = MC.Eg_c; Eg_i = MC.Eg_i
    γ3bg = MC.γ3bg; ρ_graupel = MC.ρ_graupel; C_graupel = MC.C_graupel; a_fg = MC.a_fg; b_fg = MC.b_fg; γ5bg = MC.γ5bg
    ρ0 = MC.ρ0; α = MC.α; qc0 = MC.qc0; β = MC.β; qi0 = MC.qi0
    Lc = MC.Lc; Ls = MC.Ls; Ka = MC.Ka; Da = MC.Da; Rvap = PC.Rvap; μ = MC.μ
    e_satw = esatw(T) * 100
    e_sati = esati(T) * 100
    Ar_c = π / 4 * a_rain * N0_rain * Er_c * γ3br * (ρ0 / ρ)^(0.5) * (ρ / (π * ρ_rain * N0_rain))^((3 + b_rain) / 4)
    Ar_i = exp(0.025 * (T - 273.16)) * π / 4 * a_rain * N0_rain * Er_i * γ3br * (ρ0 / ρ)^(0.5) * (ρ / (π * ρ_rain * N0_rain))^((3 + b_rain) / 4)
    As_c = π / 4 * a_snow * N0_snow * Es_c * γ3bs * (ρ0 / ρ)^(0.5) * (ρ / (π * ρ_snow * N0_snow))^((3 + b_snow) / 4)
    As_i = exp(0.025 * (T - 273.16)) * π / 4 * a_snow * N0_snow * Es_i * γ3bs * (ρ0 / ρ)^(0.5) * (ρ / (π * ρ_snow * N0_snow))^((3 + b_snow) / 4)
    Ag_c = π / 4 * a_graupel * N0_graupel * Eg_c * γ3bg * (ρ0 / ρ)^(0.5) * (ρ / (π * ρ_graupel * N0_graupel))^((3 + b_graupel) / 4)
    Ag_i = exp(0.025 * (T - 273.16)) * π / 4 * a_graupel * N0_graupel * Eg_i * γ3bg * (ρ0 / ρ)^(0.5) * (ρ / (π * ρ_graupel * N0_graupel))^((3 + b_graupel) / 4)
    dqrdt = (Ar_c * qc + Ar_i * qi) * qr^((3 + b_rain) / 4)
    dqsdt = (As_c * qc + As_i * qi) * qs^((3 + b_snow) / 4)
    dqgdt = (Ag_c * qc + Ag_i * qi) * qg^((3 + b_graupel) / 4)
    Auto = max(0.0, α * (qc - qc0))
    Aggr = max(0.0, β * exp(0.025 * (T - 273.16)) * (qi - qi0))
    S = max((qt - qn), 0.0) / qsatt
    p_hPa = pr / 100
    rrr1 = 393 / (T + 120) * (T / 273)^1.5
    rrr2 = (T / 273)^1.94 * (1000 / p_hPa)
    A_rain = (Lc / (Ka * rrr1 * T)) * ((Lc / (Rvap * T)) - 1)
    A_snow_graupel = (Ls / (Ka * rrr1 * T)) * ((Ls / (Rvap * T)) - 1)
    B_rain = Rvap * T / (Da * rrr2 * e_satw)
    B_snow_graupel = Rvap * T / (Da * rrr2 * e_sati)
    A_er = a_fr * (ρ / (π * ρ_rain * N0_rain))^(0.5)
    A_es = a_fs * (ρ / (π * ρ_snow * N0_snow))^(0.5)
    A_eg = a_fg * (ρ / (π * ρ_graupel * N0_graupel))^(0.5)
    B_er = b_fr * (ρ * a_rain / (μ * rrr1))^(0.5) * γ5br * (ρ0 / ρ)^(0.25) * (ρ / (π * ρ_rain * N0_rain))^((5 + b_rain) / 8)
    B_es = b_fs * (ρ * a_snow / (μ * rrr1))^(0.5) * γ5bs * (ρ0 / ρ)^(0.25) * (ρ / (π * ρ_snow * N0_snow))^((5 + b_snow) / 8)
    B_eg = b_fg * (ρ * a_graupel / (μ * rrr1))^(0.5) * γ5bg * (ρ0 / ρ)^(0.25) * (ρ / (π * ρ_graupel * N0_graupel))^((5 + b_graupel) / 8)
    Evap_r = min(0.0, (2 * π * C_rain * N0_rain) / (ρ * (A_rain + B_rain)) * (A_er * sqrt(qr) + B_er * qr^((5 + b_rain) / 8)) * (S - 1))
    Evap_s = min(0.0, (2 * π * C_snow * N0_snow) / (ρ * (A_snow_graupel + B_snow_graupel)) * (A_es * sqrt(qs) + B_es * qs^((5 + b_snow) / 8)) * (S - 1))
    Evap_g = min(0.0, (2 * π * C_graupel * N0_graupel) / (ρ * (A_snow_graupel + B_snow_graupel)) * (A_eg * sqrt(qg) + B_eg * qg^((5 + b_graupel) / 8)) * (S - 1))
    return clamp(dqrdt + dqsdt + dqgdt + Auto + Aggr + Evap_r + Evap_s + Evap_g, -qp, qn)
end

# the precipitation / ice-sedimentation terms of micro2rhs! at element node t (3D, TOTAL)
function _jk_precip!(t, E5, E6, E7, Pr, Ps, Pg, qi, Q, cT, Gm, DT, Lc, Ls, ::Val{N}) where {N}
    @inbounds begin
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        a1 = 0.0; b1 = 0.0; c1 = 0.0; a2 = 0.0; b2 = 0.0; c2 = 0.0; a3 = 0.0; b3 = 0.0; c3 = 0.0
        for m = 1:N
            dξ = DT[i, m]; dη = DT[j, m]; dζ = DT[k, m]
            p1 = cT[m, j, k, e]; p2 = cT[i, m, k, e]; p3 = cT[i, j, m, e]
            a1 += dξ * (Pr[p1] + Ps[p1] + Pg[p1]); b1 += dη * (Pr[p2] + Ps[p2] + Pg[p2]); c1 += dζ * (Pr[p3] + Ps[p3] + Pg[p3])
            a2 += dξ * (Lc * Pr[p1] + Ls * (Ps[p1] + Pg[p1])); b2 += dη * (Lc * Pr[p2] + Ls * (Ps[p2] + Pg[p2]))
            c2 += dζ * (Lc * Pr[p3] + Ls * (Ps[p3] + Pg[p3]))
            a3 += dξ * ice_sed_flux(qi[p1] * Q[p1, 1]); b3 += dη * ice_sed_flux(qi[p2] * Q[p2, 1]); c3 += dζ * ice_sed_flux(qi[p3] * Q[p3, 1])
        end
        G7 = Gm[i, j, k, 7, e]; G8 = Gm[i, j, k, 8, e]; G9 = Gm[i, j, k, 9, e]
        dqp = a1 * G7 + b1 * G8 + c1 * G9
        dqt = a3 * G7 + b3 * G8 + c3 * G9
        dhl = (a2 * G7 + b2 * G8 + c2 * G9) + Ls * dqt
        E5[i, j, k, e] -= dhl
        E6[i, j, k, e] += dqt
        E7[i, j, k, e] += dqp
    end
    return nothing
end

# Conservative positivity repair on the continuous cSEM state. Shared nodes use
# the same donor factor, so interface values and the global water integral agree.
# ONE generation only: an IdDict key is a strong reference, so keying this by
# `params` kept every re-adapted params object (mesh + uODE + qp + mp, ~0.9 GB /
# rank) reachable for the life of the process -- RSS grew 4.62 -> 28.69 GB per
# rank over the 27 re-adaptations of M0_AMR1sv3. Clearing on a new params keeps
# the weights for the current mesh and frees the previous one.
const POS_WATER_WEIGHTS = IdDict{Any,Vector{TFloat}}()
const POS_WATER_STATS = Dict{Int,Vector{TFloat}}()

function _pos_water_weights(params)
    w = get(POS_WATER_WEIGHTS, params, nothing)
    w === nothing || return w
    empty!(POS_WATER_WEIGHTS)
    mesh = params.mesh
    w = zeros(TFloat, Int(mesh.npoin))
    for e = 1:Int(mesh.nelem), k = 1:Int(mesh.ngl), j = 1:Int(mesh.ngl), i = 1:Int(mesh.ngl)
        ip = mesh.connijk[e,i,j,k]
        w[ip] += params.ω[i] * params.ω[j] * params.ω[k] * params.metrics.Je[e,i,j,k]
    end
    POS_WATER_WEIGHTS[params] = w
    return w
end

function _pos_water_repair!(params, Q, col, wd)
    c = @view Q[:,col]
    a = [sum(wd .* max.(c, 0.0)), sum(wd .* min.(c, 0.0))]
    MPI.Allreduce!(a, MPI.SUM, params.mesh.parts.comm)
    a[2] < 0 || return nothing
    donor = a[1]; total = donor + a[2]
    (donor > 0 && total >= 0) || error("positive-water repair has no nonnegative mass-conserving solution")
    alpha = total / donor
    c .= alpha .* max.(c, 0.0)
    after = MPI.Allreduce(sum(wd .* c), MPI.SUM, params.mesh.parts.comm)
    st = get!(POS_WATER_STATS, col, [0.0, 0.0, 0.0, 1.0])
    st[1] += 1; st[2] += -a[2]; st[3] = max(st[3], abs(after - total)); st[4] = min(st[4], alpha)
    return nothing
end

function water_positivity_maybe!(params, t, inputs)
    get(inputs, :positive_water, false) || return nothing
    if MPI.Comm_rank(params.mesh.parts.comm) == 0
        dir = joinpath(inputs[:output_dir], "water_budget"); mkpath(dir)
        path = joinpath(dir, "positivity.dat"); fresh = !isfile(path)
        qt = get(POS_WATER_STATS, 6, [0.0, 0.0, 0.0, 1.0])
        qp = get(POS_WATER_STATS, 7, [0.0, 0.0, 0.0, 1.0])
        open(path, "a") do io
            fresh && println(io, "# t_s qt_repairs qt_negative_mass_kg qt_max_mass_error_kg qt_min_alpha qp_repairs qp_negative_mass_kg qp_max_mass_error_kg qp_min_alpha")
            println(io, join((t, qt[1], qt[2], qt[3], qt[4], qp[1], qp[2], qp[3], qp[4]), " "))
        end
    end
    for col in (6, 7)
        st = get!(POS_WATER_STATS, col, [0.0, 0.0, 0.0, 1.0])
        st[1] = 0.0; st[2] = 0.0; st[3] = 0.0; st[4] = 1.0
    end
    return nothing
end

# S3: a device rhs! call. `_RHS_DEV[]` tells the passes that `u` is the CuArray
# state: the front then writes the BC'd state back on the device instead of
# copying uaux to the host, and the assemble targets a device vector.
const _RHS_DEV = Ref(false)

# Commit the final RHS state and diagnostic mirrors at an accepted step boundary.
# The RHS front applies conformity, walls and positive-water repair IN PLACE.
# Its microphysics arrays stay on device during stages, but AMR/output callbacks
# must receive the final fields, not those left over from initialize!.
function _rhs_dev_commit!(u, u_dev, params)
    copyto!(u, u_dev)
    c = _RHS_CTX[]
    if c !== nothing
        copyto!(params.uaux, c.Q)
        if hasproperty(c, :mp)
            for (f, d) in zip(_MP_FIELDS, c.mp)
                copyto!(getfield(params.mp, f), d)
            end
        end
    end
    return nothing
end

function _gpu_rhs_front!(u, params)
    D = _rhs_gpu_data(params)
    npoin = D.npoin; N = D.ngl; nelem = D.nelem
    t = time()
    c = _rhs_ctx!(params)
    Q = c.Q; qd = c.qe; zd = c.z
    bd = _bdy_nodes(params)
    ips = _jarr(bd.ips); ptr = _jarr(bd.ptr); nrm = _jarr(bd.nrm)
    t = _rg!(12, t)
    # the conformity projection of the 7 state columns, on copies
    S = _imex_scratch(D)
    W = S.Wf
    for q = 1:7; copyto!(W[q], 1, Q, (q - 1) * npoin + 1, npoin); end
    for grp in Iterators.partition(1:7, 3)
        _gpu_project_n!(Tuple(W[grp]), D)
    end
    for q = 1:7; copyto!(Q, (q - 1) * npoin + 1, W[q], 1, npoin); end
    t = _rg!(13, t)
    length(bd.ips) > 0 && _jfor(_jk_bc_dir!, length(bd.ips), Q, ips, ptr, nrm)
    if get(params.inputs, :positive_water, false)
        wd = _jarr(_pos_water_weights(params))
        _pos_water_repair!(params, Q, 6, wd)
        _pos_water_repair!(params, Q, 7, wd)
        _free!(wd)
    end
    M = S.Mf
    _jfor(_jk_micro!, npoin, Q, qd, zd, M..., MicrophysicalConst{TFloat}(), PhysicalConst{TFloat}())
    if params.inputs[:lprecip] == true
        E = S.Eprec
        for q = 1:length(E); fill!(E[q], 0); end  # resident: accumulated into below
        MC = MicrophysicalConst{TFloat}()
        _jfor(_jk_precip!, N * N * N * nelem, E[5], E[6], E[7], M[8], M[9], M[10], M[4], Q, D.cT, D.Gm, D.DT,
              MC.Lc, MC.Ls, Val(N))
        _rhs_add_E!(E)
    end
    t = _rg!(14, t)
    if _RHS_DEV[]
        # the Dirichlet BC was applied to Q on the device; push it back into the
        # device state (the host state/micro fields are only needed by diagnostics)
        @inbounds for q = 1:params.neqs
            copyto!(u, (q - 1) * npoin + 1, Q, (q - 1) * npoin + 1, npoin)
        end
    else
        copyto!(params.uaux, Q)
        uaux2u!(u, params.uaux, params.neqs, params.mesh.npoin)
        for (f, d) in zip(_MP_FIELDS, M)
            copyto!(getfield(params.mp, f), d)
        end
    end
    t = _rg!(15, t)
    _free!(ips, ptr, nrm)
    old = _RHS_CTX[]
    # Preserve the host identity keys when adding the microphysics workspace.
    _RHS_CTX[] = merge(c, (Q = Q, qe = qd, z = zd, Tabs = M[1], qn = M[2], smic = M[11], mp = M))
    # M is the resident scratch (S.Mf) and the context aliases it: nothing to free here
    return nothing
end

# JEXPRESSO_RHS_GPU_CHECK=1: the first call against the host's conformity + _rhs_bc_micro_host!
function _gpu_rhs_front_checked!(u, params, time)
    chk = RHS_GPU_CHECK[] && !RHS_FRONT_CHECKED[]
    U0 = chk ? copy(params.uaux) : nothing
    u0 = chk ? copy(u) : nothing
    _gpu_rhs_front!(u, params)
    if chk
        mp = params.mp
        Ud = copy(params.uaux); ud = copy(u)
        Md = [copy(getfield(mp, f)) for f in _MP_FIELDS]
        Ei = _RHS_INV_E[]
        Ed = Ei === nothing ? nothing : [Array(Ei[q]) for q = 5:7]
        copyto!(params.uaux, U0); copyto!(u, u0)
        R0 = copy(params.rhs_el)
        _ncm_project!(params.uaux, Int(params.neqs), _schur_ncmats(params), params, params.g_dss_cache, params.vaux)
        _rhs_bc_micro_host!(u, params, time)
        for q = 1:size(Ud, 2)
            _fimp_compare("rhs front uaux col $q", Ud[:, q], params.uaux[:, q], nothing, params)
        end
        for (k, f) in enumerate(_MP_FIELDS)
            _fimp_compare("rhs front mp.$f", Md[k], getfield(mp, f), nothing, params)
        end
        if Ed !== nothing
            for (k, q) in enumerate(5:7)
                Eh = permutedims(params.rhs_el[:, :, :, :, q] .- R0[:, :, :, :, q], (2, 3, 4, 1))
                _fimp_compare("rhs front precip eq $q", Ed[k], Eh, nothing, params)
            end
        end
        # continue with the device results
        copyto!(params.uaux, Ud); copyto!(u, ud)
        for (k, f) in enumerate(_MP_FIELDS); copyto!(getfield(mp, f), Md[k]); end
        copyto!(params.rhs_el, R0)
        RHS_FRONT_CHECKED[] = true
    end
    return nothing
end

#=============================================================================
 Surface fluxes with the rest on the device (JEXPRESSO_RHS_GPU_SURF, default 1): when the
 front end, the inviscid and the viscous terms are all on the device, the host's rhs_el
 holds only the face integrals of the boundary fluxes (surface_integral_to_el!: MOST, or the
 deck's user_bc_neumann! when the MOST fluxes are not on the device); instead of uploading the
 whole element array, S_face is uploaded and added at its element nodes on the device.
=============================================================================#
const RHS_GPU_SURF = Ref(get(ENV, "JEXPRESSO_RHS_GPU_SURF", "1") == "1")
const _FACE_MAP = Ref{Any}(nothing)

rhs_gpu_hostfree(params) = rhs_gpu_front_on(params) && rhs_gpu_inv_on(params) && rhs_gpu_visc_on(params)

# element node (element-contiguous linear index) of each face node, as surface_integral_to_el! finds it
function _face_map(params)
    mesh = params.mesh
    c = _FACE_MAP[]
    (c !== nothing && c[1] === mesh.poin_in_bdy_face && c[2] === mesh.connijk) && return c[3]
    conn = mesh.connijk; N = Int(mesh.ngl); nf = Int(mesh.nfaces_bdy)
    map = zeros(Int32, nf, N, N)
    @inbounds for iface = 1:nf
        e = mesh.bdy_face_in_elem[iface]
        for j = 1:N, i = 1:N
            ip = mesh.poin_in_bdy_face[iface, i, j]
            a = 0; b = 0; cc = 0
            for k = (1, N), jj = 1:N, ii = 1:N
                if conn[e, ii, jj, k] == ip
                    a = ii; b = jj; cc = k; break
                end
            end
            if a == 0
                for k = 1:N, jj = 1:N, ii = 1:N
                    if conn[e, ii, jj, k] == ip
                        a = ii; b = jj; cc = k; break
                    end
                end
            end
            a == 0 && error("_face_map: face $iface node ($i,$j) = point $ip is not in element $e")
            map[iface, i, j] = Int32(a + (b - 1) * N + (cc - 1) * N * N + (e - 1) * N * N * N)
        end
    end
    _FACE_MAP[] = (mesh.poin_in_bdy_face, conn, map)
    return map
end

function _jk_surf_add!(n, E1, E2, E3, E4, E5, E6, E7, Sf, map, nf, ::Val{N}) where {N}
    @inbounds begin
        t = Int(map[n])
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        f = (n - 1) % nf + 1; s = (n - 1) ÷ nf               # face node (f, a, b) of S_face[f, a, b, q]
        a = s % N + 1; b = s ÷ N + 1
        # atomic: an element with two boundary faces (the floor and a lateral, periodic face at
        # the domain edge) has the nodes of their common edge in both, and the two threads of
        # such a node add to the same element node; a plain += lost one of them
        JACC.@atomic E1[i, j, k, e] += Sf[f, a, b, 1]; JACC.@atomic E2[i, j, k, e] += Sf[f, a, b, 2]
        JACC.@atomic E3[i, j, k, e] += Sf[f, a, b, 3]; JACC.@atomic E4[i, j, k, e] += Sf[f, a, b, 4]
        JACC.@atomic E5[i, j, k, e] += Sf[f, a, b, 5]; JACC.@atomic E6[i, j, k, e] += Sf[f, a, b, 6]
        JACC.@atomic E7[i, j, k, e] += Sf[f, a, b, 7]
    end
    return nothing
end

function _gpu_add_surface!(E, params)
    nf = Int(params.mesh.nfaces_bdy)
    nf == 0 && return E
    N = Int(params.mesh.ngl)
    md = _jarr(_face_map(params)); Sf = _jarr(Array{TFloat}(params.S_face[:, :, :, 1:7]))
    _jfor(_jk_surf_add!, nf * N * N, E..., Sf, md, nf, Val(N))
    _free!(md, Sf)
    return E
end

#=============================================================================
 rhs! on the device, step 5: the MOST surface fluxes (JEXPRESSO_RHS_GPU_MOST=1, with the
 rest on the device). Reproduces the "MOST" branch of build_custom_bcs_neumann! for the
 moist deck (micro > 1): the inside point in the wall node's own column (face_node_column,
 :ifirst_wall_node_index), the tangential wind, theta from T and p, the SST of the deck
 (299.88 K, 1012 hPa, salt factor), CM_MOST! with the moisture flux (_most_iterate: the
 relaxed fixed point in 1/L with the MOST_* guard rails), F = (tau, rho cp w'theta',
 rho w'q'), and compute_surface_integral! + surface_integral_to_el! straight into the
 device element arrays. The other face types have no flux in this deck (user_bc_neumann!
 is empty). tau_f, w'theta', w'q' are copied back to params.WM.
=============================================================================#
const RHS_GPU_MOST = Ref(get(ENV, "JEXPRESSO_RHS_GPU_MOST", "0") == "1")
const RHS_MOST_CHECKED = Ref(false)
const _MOST_CACHE = Ref{Any}(nothing)

struct _MostPar
    pref::TFloat; cpoverR::TFloat; cp::TFloat; g::TFloat; κ::TFloat; ε::TFloat; salt::TFloat
    umin::TFloat; zmin::TFloat; zmax::TFloat; maxiter::Int; relax::TFloat
    z0m::TFloat; z0h::TFloat; lq::Bool
    ccm::Bool                                 # :most_sfc_scheme => :ccm, SAM's CCM ocean flux (CM_MOST.jl)
end

rhs_gpu_most_on(params) = RHS_GPU_MOST[] && rhs_gpu_hostfree(params) && params.inputs[:bdy_fluxes] == true &&
    !(params.inputs[:bulk_fluxes]::Bool) && size(params.mp.Tabs, 1) > 1

# the MOST face nodes: (wall point, inside point, normal, omega_i omega_j J_face, element node, face node)
function _most_nodes(params)
    mesh = params.mesh; m = params.metrics
    c = _MOST_CACHE[]
    (c !== nothing && c[1] === mesh.poin_in_bdy_face && c[2] === mesh.connijk) && return c[3]
    N = Int(mesh.ngl); nf = Int(mesh.nfaces_bdy); conn = mesh.connijk; ω = params.ω
    iw = params.inputs[:ifirst_wall_node_index]::Int
    fmap = _face_map(params)
    ip0 = Int32[]; ip1 = Int32[]; nrm = TFloat[]; wj = TFloat[]; tel = Int32[]; fnode = Int32[]
    for iface = 1:nf
        mesh.bdy_face_type[iface] == "MOST" || continue
        e = mesh.bdy_face_in_elem[iface]
        for i = 1:N, j = 1:N
            ip = mesh.poin_in_bdy_face[iface, i, j]
            push!(ip0, ip); push!(ip1, wall_column_node(conn, mesh.coords, e, ip, i, j, N, iw))
            append!(nrm, (m.nx[iface, i, j], m.ny[iface, i, j], m.nz[iface, i, j]))
            push!(wj, ω[i] * ω[j] * m.Jef[iface, i, j])
            push!(tel, fmap[iface, i, j])
            push!(fnode, Int32(iface + (i - 1) * nf + (j - 1) * nf * N))
        end
    end
    r = (ip0 = ip0, ip1 = ip1, nrm = reshape(nrm, 3, :), wj = wj, tel = tel, fnode = fnode)
    _MOST_CACHE[] = (mesh.poin_in_bdy_face, conn, r)
    return r
end

@inline _most_clamp_invL_d(z_ref, invL, M::_MostPar) =
    (isfinite(invL) && z_ref > 0.0) ? clamp(invL, M.zmin / z_ref, M.zmax / z_ref) : 0.0

@inline function _most_inv_L_d(u_star, theta_ref, Q_H, rho, M::_MostPar)
    den = rho * M.cp * u_star^3 * theta_ref
    (isfinite(den) && den > 0.0) || return 0.0
    invL = -M.κ * M.g * Q_H / den
    return isfinite(invL) ? invL : 0.0
end

# _most_iterate with wtheta_imposed = NaN (the classic closure) -> (u*, theta*, dh)
@inline function _most_iterate_d(u_ref, theta_ref, z_ref, theta_s, rho, M::_MostPar)
    κ = M.κ; cp = M.cp; z0_m = M.z0m; z0_h = M.z0h
    lnzm = log(z_ref / z0_m)
    lnzh = log(z_ref / z0_h)
    if !(isfinite(lnzm) && lnzm > 0.0 && isfinite(lnzh) && lnzh > 0.0 &&
         isfinite(theta_ref) && theta_ref > 0.0 && rho > 0.0)
        return (0.0, 0.0, lnzh)
    end
    u_eff = max(u_ref, M.umin)
    u_star = κ * u_eff / lnzm
    theta_star = κ * (theta_ref - theta_s) / lnzh
    invL = _most_clamp_invL_d(z_ref, _most_inv_L_d(u_star, theta_ref, -rho * cp * u_star * theta_star, rho, M), M)
    w = M.relax
    dh = lnzh
    for _ = 1:M.maxiter
        ζ = z_ref * invL; ζ0m = z0_m * invL; ζ0h = z0_h * invL
        dm = lnzm - psi_m(ζ) + psi_m(ζ0m)
        dh = lnzh - psi_h(ζ) + psi_h(ζ0h)
        dm = max(dm, 0.1 * lnzm)
        dh = max(dh, 0.1 * lnzh)
        u_star_new = κ * u_eff / dm
        theta_star_new = κ * (theta_ref - theta_s) / dh
        invL_raw = _most_inv_L_d(u_star_new, theta_ref, -rho * cp * u_star_new * theta_star_new, rho, M)
        invL_new = _most_clamp_invL_d(z_ref, invL + w * (invL_raw - invL), M)
        conv = abs((invL_new - invL) * z_ref) < 1.0e-5
        u_star = u_star_new; theta_star = theta_star_new; invL = invL_new
        conv && break
    end
    if !(isfinite(u_star) && isfinite(theta_star))
        u_star = κ * u_eff / lnzm
        theta_star = κ * (theta_ref - theta_s) / lnzh
    end
    return (u_star, theta_star, dh)
end

function _jk_most!(n, E2, E3, E4, E5, E6, Wm, Q, Tabs, coords, ip0, ip1, nrm, wj, tel, M::_MostPar, ::Val{N}) where {N}
    @inbounds begin
        ipw = Int(ip0[n]); ipi = Int(ip1[n])
        nx = nrm[1, n]; ny = nrm[2, n]; nz = nrm[3, n]
        ρ = Q[ipi, 1]
        u = Q[ipi, 2] / ρ; v = Q[ipi, 3] / ρ; w = Q[ipi, 4] / ρ
        vp = u * nx + v * ny + w * nz
        u -= vp * nx; v -= vp * ny; w -= vp * nz
        θin = Tabs[ipi] * (M.pref / Q[ipi, 8])^(1 / M.cpoverR)
        Δx = coords[1, ipi] - coords[1, ipw]; Δy = coords[2, ipi] - coords[2, ipw]; Δz = coords[3, ipi] - coords[3, ipw]
        zin = abs(Δx * nx + Δy * ny + Δz * nz)
        T_sfc = 299.88; p_sfc = 101200.0
        θsfc = T_sfc * (M.pref / p_sfc)^(1 / M.cpoverR)
        qv_in = Q[ipi, 6] / ρ
        e_s = 611.2 * exp(17.67 * (T_sfc - 273.15) / (T_sfc - 29.65))
        qv_sfc = M.salt * (M.ε * e_s / (p_sfc - (1 - M.ε) * e_s))
        umag = sqrt(u * u + v * v + w * w)
        if M.ccm
            # SAM's CCM ocean flux: th_bot = s/cp at the first level, 0.981 qsatw(SST, p_bot)
            ssq = 0.981 * qsatw_flatau(T_sfc, Q[ipi, 8] / 100)
            u_star, θ_star, q_star, u_eff = ccm_ocean_flux(umag, Tabs[ipi] + M.g * zin / M.cp, qv_in, zin, T_sfc, ssq)
        else
        u_star, θ_star, dh = _most_iterate_d(umag, θin, zin, θsfc, ρ, M)
        q_star = dh > 0.0 ? M.κ * (qv_in - qv_sfc) / dh : 0.0
        u_eff = max(umag, M.umin)
        end
        if !(u_eff > 0.0) || !isfinite(u_star)
            τ1 = 0.0; τ2 = 0.0; τ3 = 0.0
        else
            τm = ρ * u_star * u_star
            τ1 = -τm * (u / u_eff); τ2 = -τm * (v / u_eff); τ3 = -τm * (w / u_eff)
        end
        wθ = -u_star * θ_star
        wq = -u_star * q_star
        Wm[n, 1] = τ1; Wm[n, 2] = τ2; Wm[n, 3] = τ3; Wm[n, 4] = wθ; Wm[n, 5] = wq
        f5 = ρ * M.cp * wθ
        f6 = M.lq ? ρ * wq : 0.0
        # compute_surface_integral! + surface_integral_to_el! at the face node's element node
        c = wj[n]
        t = Int(tel[n])
        n3 = N * N * N
        e = (t - 1) ÷ n3 + 1; r = (t - 1) - (e - 1) * n3
        k = r ÷ (N * N) + 1;  r -= (k - 1) * N * N
        j = r ÷ N + 1;        i = r - (j - 1) * N + 1
        E2[i, j, k, e] += c * τ1; E3[i, j, k, e] += c * τ2; E4[i, j, k, e] += c * τ3
        E5[i, j, k, e] += c * f5; E6[i, j, k, e] += c * f6
    end
    return nothing
end

function _gpu_rhs_most!(params)
    E = _RHS_INV_E[]
    E === nothing && error("rhs gpu most: no device element arrays")
    c = _RHS_CTX[]
    mn = _most_nodes(params)
    nn = length(mn.ip0)
    nn == 0 && return nothing
    N = Int(params.mesh.ngl)
    PC = PhysicalConst{TFloat}()
    M = _MostPar(PC.pref, PC.cpoverR, PC.cp, PC.g, PC.karman, PC.ε_ratio, PC.salt_factor,
                 MOST_U_MIN[], MOST_ZETA_MIN[], MOST_ZETA_MAX[], MOST_MAXITER[], MOST_RELAX[],
                 2e-4, 2e-4, get(params.inputs, :most_moisture_flux, true)::Bool, MOST_SFC_CCM[])
    t = time()
    d = map(_jarr, (mn.ip0, mn.ip1, mn.nrm, mn.wj, mn.tel))
    cd = _jarr(params.mesh.coords)
    Wm = JACC.zeros(_jb(), TFloat, nn, 5)
    _jfor(_jk_most!, nn, E[2], E[3], E[4], E[5], E[6], Wm, c.Q, c.Tabs, cd, d..., M, Val(N))
    # tau_f, w'theta', w'q' back to the host (params.WM), at their face nodes
    H = Array(Wm)
    WM = params.WM
    nf = Int(params.mesh.nfaces_bdy)
    @inbounds for s = 1:nn
        fn = Int(mn.fnode[s]) - 1
        f = fn % nf + 1; ij = fn ÷ nf; i = ij % N + 1; j = ij ÷ N + 1
        WM.τ_f[f, i, j, 1] = H[s, 1]; WM.τ_f[f, i, j, 2] = H[s, 2]; WM.τ_f[f, i, j, 3] = H[s, 3]
        WM.wθ[f, i, j, 1] = H[s, 4]
        size(WM.wqv, 1) == nf && (WM.wqv[f, i, j, 1] = H[s, 5])
    end
    _rg!(16, t)
    _free!(d..., cd, Wm)
    return nothing
end

# JEXPRESSO_RHS_GPU_CHECK=1: the first call against the host's face integrals (_rhs_neumann_el_host!)
function _gpu_rhs_most_checked!(u, params, time)
    chk = RHS_GPU_CHECK[] && !RHS_MOST_CHECKED[]
    E = _RHS_INV_E[]
    before = chk ? [Array(E[q]) for q = 2:6] : nothing
    _gpu_rhs_most!(params)
    if chk
        after = [Array(E[q]) for q = 2:6]
        WM = params.WM
        WMd = (copy(WM.τ_f), copy(WM.wθ), copy(WM.wqv))
        R0 = copy(params.rhs_el)
        _rhs_neumann_el_host!(u, params, time)
        for (k, q) in enumerate(2:6)
            Eh = permutedims(params.rhs_el[:, :, :, :, q] .- R0[:, :, :, :, q], (2, 3, 4, 1))
            _fimp_compare("rhs most eq $q", after[k] .- before[k], Eh, nothing, params)
        end
        _fimp_compare("rhs most tau_f", WMd[1], WM.τ_f, nothing, params)
        _fimp_compare("rhs most w'theta'", WMd[2], WM.wθ, nothing, params)
        length(WM.wqv) > 0 && _fimp_compare("rhs most w'q'", WMd[3], WM.wqv, nothing, params)
        copyto!(params.rhs_el, R0)               # the device holds the surface terms
        RHS_MOST_CHECKED[] = true
    end
    return nothing
end

#=============================================================================
 JEXPRESSO_RHS_GPU_DUAL=K: for the first K rhs! calls, compute the whole rhs! twice from
 the same stage state -- on the device (as configured) and on the host (JEXPRESSO_RHS_GPU
 off) -- and compare the assembled, mass-divided RHS per equation and the stage state the
 two leave behind (u after the walls / clipping). The run continues with the device result.
 (The host pass also shifts qp.qnm1/qnm2 a second time; nothing in this deck reads them.)
=============================================================================#
const RHS_GPU_DUAL = Ref(parse(Int, get(ENV, "JEXPRESSO_RHS_GPU_DUAL", "0")))

function _rhs_gpu_dual!(u, params, time)
    u0 = copy(u)
    _build_rhs!(@view(params.RHS[:, :]), u, params, time)
    Rd = copy(params.RHS); ud = copy(u); Ud = copy(params.uaux)
    mpd = [copy(getfield(params.mp, f)) for f in _MP_FIELDS]
    copyto!(u, u0)
    RHS_GPU[] = false
    try
        _build_rhs!(@view(params.RHS[:, :]), u, params, time)
    finally
        RHS_GPU[] = true
    end
    nq = Int(params.neqs); npoin = Int(params.mesh.npoin)
    for q = 1:nq
        _fimp_compare("rhs dual t=$(round(time, digits = 3)) RHS eq $q", Rd[:, q], params.RHS[:, q], nothing, params)
    end
    _fimp_compare("rhs dual t=$(round(time, digits = 3)) stage state u", ud, u, nothing, params)
    _fimp_compare("rhs dual t=$(round(time, digits = 3)) mp.qn", mpd[2], params.mp.qn, nothing, params)
    copyto!(params.RHS, Rd); copyto!(u, ud); copyto!(params.uaux, Ud)
    for (k, f) in enumerate(_MP_FIELDS); copyto!(getfield(params.mp, f), mpd[k]); end
    RHS_GPU_DUAL[] -= 1
    return nothing
end

include("w2_legacy_kernel.jl")
include("w2_budget.jl")
