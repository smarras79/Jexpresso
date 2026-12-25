# FILTER_IN_RHS: the CG filter is normally applied to the state handed to rhs!,
# i.e. once per explicit stage. The IMEX/HEVI ARK stepper turns this off and
# filters once per STEP instead (ark.jl, ark_step_filter!): filtering a stage
# value in place after its implicit solve makes the re-evaluated f_imp differ
# from the one the solve used by A*(F(U)-U) -- the acoustic operator on the
# filtered-out modes -- a stiff error injected explicitly every stage, which
# destabilised GIGALES (energy eq, mu 0.15) in the stratosphere.
# Master applies the modal filter once per STEP from the integrator (cb_filter,
# time_loop!); this in-RHS filter would add one per RK stage on top of it.
const FILTER_IN_RHS = Ref(false)

# CPU-only runs may have no CUDA binding when rhs! is called.
@inline _is_cuda_array(x) = isdefined(@__MODULE__, :CUDA) && x isa CUDA.CuArray

# PERF: `using Distributions` removed — the file never references
# Distributions.* (the few random draws use Base.rand directly).
# Distributions pulls in StatsBase / StatsFuns / SpecialFunctions and
# adds ~100 MB to the per-rank startup baseline for nothing.
using StaticArrays

# Float64 to match the Float64 arithmetic inside user_source! / user_flux! /
# add_micro_precip_sources!. With Float32 here, every const-field access
# inside those callbacks triggered Float32->Float64 promotion in the inner
# loop, breaking inference in a few spots. sm/alyacouple-merge uses Float64.
const PHYS_CONST = PhysicalConst{Float64}()
const MicroConst = MicrophysicalConst{Float64}()

function RHStoDU!(du, RHS, neqs, npoin)
    # Scalar (not range/@view) assignment so `du` can be an
    # OrdinaryDiffEq low-storage RK ArrayFuse, which only supports
    # setindex!(::ArrayFuse, v, ::Int) - not range setindex!. Range
    # form was incompatible with FullSpecialize'd ODEProblem and also
    # less cache-friendly than the straight scalar loop. RHS keeps
    # its [npoin, neqs] layout.
    for i=1:neqs
        idx = (i-1)*npoin
        for j=1:npoin
            du[idx+j] = RHS[j,i]
        end
    end
end

function u2uaux!(uaux, u, neqs, npoin)
    for i=1:neqs
        idx = (i-1)*npoin
        uaux[:,i] = view(u, idx+1:i*npoin)
    end
    
end


function uaux2u!(u, uaux, neqs, npoin)

    for i=1:neqs
        idx = (i-1)*npoin
        for j=1:npoin
            u[idx+j] = uaux[j,i]
        end
    end
    
end

function micro2rhs!(rhs,dhldt,dqtdt,dqpdt,::NSD_2D)

    @view(rhs[:,:,:,4]) .= @view(rhs[:,:,:,4]) .- @view(dhldt[:,:,:])
    @view(rhs[:,:,:,5]) .= @view(rhs[:,:,:,5]) .+ @view(dqtdt[:,:,:])
    @view(rhs[:,:,:,6]) .= @view(rhs[:,:,:,6]) .+ @view(dqpdt[:,:,:])

end


function micro2rhs!(rhs,dhldt,dqtdt,dqpdt,::NSD_3D)

    @view(rhs[:,:,:,:,5]) .= @view(rhs[:,:,:,:,5]) .- @view(dhldt[:,:,:,:])
    @view(rhs[:,:,:,:,6]) .= @view(rhs[:,:,:,:,6]) .+ @view(dqtdt[:,:,:,:])
    @view(rhs[:,:,:,:,7]) .= @view(rhs[:,:,:,:,7]) .+ @view(dqpdt[:,:,:,:])

end 



function resetRHSToZero_inviscid!(params)
    fill!(params.rhs_el, zero(params.T))
    # perf/device-opt: on the device path _gpu_rhs_assemble! ends with
    #   copyto!(RHS, (q-1)*npoin+1, Rs[q], 1, npoin)
    # i.e. it OVERWRITES every slice of params.RHS, so the host memset of RHS
    # (npoin*neqs = 6.6 MB per RHS call, ~30 MB/step) buys nothing.  The host
    # path accumulates into RHS and still needs it.
    if !(get(ENV, "JEXPRESSO_RHS_GPU", "0") == "1" && get(ENV, "JEXPRESSO_STATE_DEV", "0") == "1")
        fill!(params.RHS, zero(params.T))
    end
end

function reset_filters!(params)
    # NOTE: params.b is deliberately NOT zeroed here.
    #
    # `b` is the element-local filter scratch, dimensioned
    # (nelem, ngl^d, neqs) -- tens to hundreds of MB on an LES mesh. It is
    # only written at all when AMR is active (ladapt == true), and in that
    # case filter! assigns every entry exactly once with `=`, so the memset
    # was pure wasted bandwidth on every single RHS evaluation. Without AMR
    # the array is never touched: filter! sums straight into `B`.
    #
    # `B` still has to be zeroed: the direct-stiffness sum accumulates into
    # it with `+=` from every element sharing a point.
    fill!(params.B, zero(params.T))
end

function reset_laguerre_filters!(params)
    # Same reasoning as above: params.b_lag is no longer written by filter!
    # (2D Laguerre + AMR is unsupported), so only B_lag needs zeroing.
    fill!(params.B_lag, zero(params.T))
end

function resetRHSToZero_viscous!(params, SD::NSD_1D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end


function resetRHSToZero_viscous!(params, SD::NSD_2D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.rhs_diffη_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end

function resetRHSToZero_viscous!(params, SD::NSD_3D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.rhs_diffη_el, zero(params.T))
    fill!(params.rhs_diffζ_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end

function resetbdyfluxToZero!(params)
    fill!(params.F_surf,  zero(params.T))
    fill!(params.S_face,  zero(params.T))
    fill!(params.S_flux,  zero(params.T))
end

function reset∇fToZero!(params, SD::NSD_1D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end

function reset∇fToZero!(params)
    fill!(params.∇f,  zero(params.T))
end

# DynSGS residual stencil. ∂ₜq at the current RK stage is estimated as
# wt[1]·q + wt[2]·qA + wt[3]·qB with, at the first stage of the step (τ = 0,
# q = qⁿ), the BDF2 of (qⁿ, qⁿ⁻¹, qⁿ⁻²), and at a later stage t = tⁿ + τ the
# second-order three-point derivative at τ through (q(τ), qⁿ, qⁿ⁻¹):
#
#     wt = ( (2τ+h)/(τ(τ+h)),  −(τ+h)/(τh),  τ/(h(τ+h)) ),   h = Δt,
#
# which is BDF2 at τ = h and sums to zero. Returns the two history arrays
# the stage needs and the weights in the kernels' float type.
@inline function _dsgs_stencil(params, ::Type{TT}) where {TT}
    w = params.dsgs_wt[]
    wt = (TT(w[1]), TT(w[2]), TT(w[3]))
    if params.dsgs_hcomb_on[]
        # :dsgs_bdf_order ≠ 2: the history part of the difference is already
        # summed into dsgs_hcomb and the weights are (w₀, 1, 0), so the
        # kernels' wt[1]·q + wt[2]·qA + wt[3]·qB is w₀q + Σⱼwⱼqⁿ⁻ʲ
        # (_dsgs_bdf_combine!)
        return params.dsgs_hcomb, params.dsgs_hcomb, wt
    elseif params.dsgs_stage[]
        return params.dsgs_qn, params.dsgs_qnm1, wt
    else
        return params.dsgs_qnm1, params.dsgs_qnm2, wt
    end
end

# The state the residual's history holds at lag m: qⁿ⁻ᵐ (m = 0 is qⁿ).
@inline _dsgs_hist(params, m::Int) = m == 0 ? params.dsgs_qn   :
                                     m == 1 ? params.dsgs_qnm1 :
                                     m == 2 ? params.dsgs_qnm2 : params.dsgs_qhist[m - 2]

# BDF-k (:dsgs_bdf_order = k ≠ 2) for the residual's ∂ₜq at t = tⁿ + τ: the
# derivative at the current state's time of the polynomial through it and k
# states of the history. At the stage that sits on tⁿ (τ = 0, the current state
# is qⁿ) the history is qⁿ⁻¹ … qⁿ⁻ᵏ at −h … −kh and the weights are the
# backward-difference formula of order k,
#
#     k = 4:  ( 25/12, −4,  3,   −4/3, 1/4 )/h
#     k = 5:  (137/60, −5,  5,  −10/3, 5/4, −1/5 )/h,
#
# whose truncation error is −hᵏ/(k+1)·∂ₜᵏ⁺¹q; at a later stage (τ > 0, only
# when the coefficient is not frozen) it is qⁿ … qⁿ⁻ᵏ⁺¹ at 0 … −(k−1)h, the
# (k+1)-point generalization of the stage-consistent BDF2 above. For k = 2
# these are exactly the weights rhs! sets on the BDF2 path. The history part
# Σⱼ wⱼqⁿ⁻ʲ is summed into dsgs_hcomb here, so the kernels see (w₀, 1, 0).
function _dsgs_bdf_combine!(params, τ::Float64, h::Float64)
    k    = params.dsgs_bdf_order
    H    = params.dsgs_hcomb
    at_n = τ <= 1.0e-8*h
    t0   = at_n ? 0.0 : τ           # the current state's time, from tⁿ
    lag0 = at_n ? 1 : 0             # the lag of the first history state
    tj(j) = -(lag0 + j - 1)*h       # the time of history state j = 1 … k
    w0 = 0.0
    for j = 1:k
        w0 += 1.0/(t0 - tj(j))
    end
    fill!(H, zero(eltype(H)))
    for j = 1:k
        # ℓⱼ'(t0) = Π_{m≠j}(t0 − t_m) / Π_{m≠j}(t_j − t_m), m over all k+1 nodes
        num = 1.0
        den = tj(j) - t0
        for m = 1:k
            m == j && continue
            num *= t0 - tj(m)
            den *= tj(j) - tj(m)
        end
        wj = eltype(H)(num/den)
        q  = _dsgs_hist(params, lag0 + j - 1)
        H .+= wj .* q
    end
    params.dsgs_stage[]    = false
    params.dsgs_wt[]       = (w0, 1.0, 0.0)
    params.dsgs_hcomb_on[] = true
    return nothing
end

# DynSGS residual right-hand side. The kernels compare the assembled rate
# ∂ₜq with the ELEMENT's weak RHS (see _dsgs_nodal_residual_1d! in SGS.jl).
# For a case that advances the TOTAL variables on top of a non-trivial
# reference state qe (the hydrostatic atmosphere of the CompEuler theta
# cases: the flux and source are the full ones, and their element-wise
# strong residual at rest is the interpolation error of the hydrostatic
# balance — O(1/h)·(h/H)^(k+1)·p/H at every interface, 30 % of ρg on the
# 1 km elements of the rising bubble, measured: ν grew to 7·10³ m²/s and the
# run blew up), the residual is taken on the DEPARTURE from qe: the element
# RHS of qe itself, which is time-independent, is evaluated once on the
# first call and subtracted. Cases whose flux/source are already written on
# the perturbation (the well-balanced MHD and shallow-water splits, PERT
# variables) have a vanishing reference RHS and pass rhs_el through.
# :dsgs_hold_steps — how many steps the coefficient is held at zero at the
# start of a run. The BDF2 history needs two steps before it is a time
# derivative at all, so 2 is the minimum and the default: it is the behaviour
# this code has always had.
#
# Beyond that it is a probe. The smooth vortex shows that a cutoff removes the
# viscosity that survives to the end of a run and still leaves most of the
# excess over Galerkin, which says the dose is given EARLY — while the sensor's
# normalized score is above any usable threshold even though the initial
# condition is smooth and fully resolved. Holding ν at zero for longer tests
# exactly that reading.
# 0 disables the hold entirely: the sensor fires from the first RHS call, on a
# BDF2 history still seeded from the initial condition, which makes the weights
# (1.5/h, -2/h, 0.5/h) read 1.5x the forward difference of q. That is an
# OVER-estimate of the rate, not a meaningless number, and on a case whose first
# steps are the most violent of the run — a Mach-3 stream started impulsively
# against a wall — the viscosity it buys at the impulsive start is load-bearing.
# See :dsgs_hold_steps in mod_inputs.jl.
@inline function _dsgs_hold_steps(params)
    h = Int(get(params.inputs, :dsgs_hold_steps, 2))
    h <= 0 && return 0          # never holds: nhist starts at 0
    # BDF-k needs k steps of history (:dsgs_bdf_order; k = 2 is the minimum of 2 above)
    return max(2, params.dsgs_bdf_order, h) + 1   # nhist counts rotations: < hold+1 means "hold steps of them"
end

function _dsgs_residual_rhs!(u, params, SD)
    # How far below its physical scale a variable's spread may fall before
    # that scale normalizes its residual (SGS.jl, _dsgs_denom). The kernels
    # carry the old 1e-3 as `rel`, so this is the factor onto it.
    _DSGS_RELMUL[] = 1.0e3*Float64(get(params.inputs, :dsgs_rel, 1.0))
    # Startup: while the BDF2 history is still the initial condition the
    # residual has no meaning (see the weights in rhs!). Hold it at zero.
    if params.dsgs_nhist[] < _dsgs_hold_steps(params)
        fill!(params.dsgs_rhs_res, zero(params.T))
        return params.dsgs_rhs_res
    end
    # :dsgs_sensor => "legacy": the pre-September-2026 sensor, the assembled
    # RHS divided by the lumped mass against the fixed BDF2 of the stage
    # state (set in rhs!). With a lumped mass matrix that difference is the
    # time-integration error, and the stencil's error at the intermediate
    # stages makes it ≈ |∂ₜq|: a gradient sensor rather than a residual.
    # It is what the atmospheric and MHD cases of this code were validated
    # with, and their decks select it; the element residual below is the
    # default. The assembled value is written into the element layout so
    # that the kernels need not know.
    # (the mesh and metrics structs have untyped fields: every array is
    # handed to a typed kernel below, never indexed inline — an inline loop
    # here boxed each access and allocated 6 MB per RHS call, measured)
    if params.dsgs_legacy[]
        # params.RHS is still rank-local here: assemble a copy (other ranks, periodic copies) in
        # RHS_visc, which stays zero until the viscous DSS that follows, and zero it again after.
        G = params.RHS_visc
        copyto!(G, params.RHS)
        DSS_global_RHS!(G, params.g_dss_cache, params.neqs)
        _dsgs_legacy_fill!(params.dsgs_rhs_res, G, params.Minv, params.ω, params.metrics.Je,
                           params.mesh.connijk, Int(params.mesh.nelem), Int(params.mesh.ngl), Int(params.neqs), SD)
        fill!(G, zero(params.T))
        return params.dsgs_rhs_res
    end
    if !params.dsgs_ref_done[]
        params.dsgs_ref_done[] = true
        neqs  = params.neqs
        npoin = params.mesh.npoin
        qe    = params.qp.qe
        # only when the deck says qe is a steady reference state to subtract
        # (:dsgs_reference): for a shock tube qe holds the initial jump and
        # subtracting its element RHS would plant a residual at x = 0.5 for
        # the whole run (measured on sod1d)
        # (:lwell_balanced has already subtracted it from params.rhs_el)
        lref  = get(params.inputs, :dsgs_reference, false) && !get(params.inputs, :lwell_balanced, false) &&
                params.SOL_VARS_TYPE == TOTAL() && size(qe, 2) >= neqs &&
                any(x -> x != 0, @view(qe[1:npoin, 1:neqs]))
        params.dsgs_have_ref[] = lref
        if lref
            # keep this stage's element RHS, evaluate the reference's, restore
            params.dsgs_rhs_res .= params.rhs_el
            for ieq = 1:neqs
                params.dsgs_qe_flat[(ieq-1)*npoin+1:ieq*npoin] .= @view(qe[1:npoin, ieq])
            end
            fill!(params.rhs_el, zero(params.T))
            # the 2D routine reads the state from params.uaux, not from its u argument
            u2uaux!(@view(params.uaux[:,:]), params.dsgs_qe_flat, neqs, npoin)
            inviscid_rhs_el!(params.dsgs_qe_flat, params, params.mesh.connijk, params.qp.qe, params.mesh.coords,
                             params.inputs[:lsource], params.mp.S_micro, params.mp.qn,
                             params.mp.flux_lw, params.mp.flux_sw, SD)
            params.dsgs_rhs_ref .= params.rhs_el
            params.rhs_el .= params.dsgs_rhs_res
            u2uaux!(@view(params.uaux[:,:]), u, neqs, npoin)
        end
    end
    # Dirichlet boundary nodes. The boundary condition constrains the
    # assembled rate of change there (free-slip: the normal momentum stays
    # zero; a 1D end: the prescribed components stay put) while the element's
    # own RHS carries the unconstrained tendency, so the element residual of
    # a constrained node is the constraint force, not an under-resolution
    # (measured on the rising bubble: −∂ₓp of the atmosphere's adjustment at
    # the free-slip wall, 0.05 m/s², drove ν to the cap along the whole wall
    # column and blew the run up; on sod1d it was the 9e-5 spike of the
    # coefficient at x = 0). The residual of every equation is therefore
    # made to vanish at those nodes: their entries of the residual RHS are
    # set to the assembled rate times the element mass. Periodic and
    # Laguerre edges are not constrained and are left alone.
    if !params.dsgs_bdy_done[]
        params.dsgs_bdy_done[] = true
        _dsgs_boundary_pairs!(params, SD)
    end
    if params.dsgs_have_ref[]
        params.dsgs_rhs_res .= params.rhs_el .- params.dsgs_rhs_ref
    else
        params.dsgs_rhs_res .= params.rhs_el
    end
    if !isempty(params.dsgs_bdy_pairs)
        TT = eltype(params.dsgs_rhs_res)
        qA, qB, wt = _dsgs_stencil(params, TT)
        _dsgs_bdy_zero!(params.dsgs_rhs_res, params.dsgs_bdy_pairs, params.uaux, qA, qB, wt,
                        params.ω, params.metrics.Je, params.mesh.connijk, Int(params.neqs), SD)
    end
    return params.dsgs_rhs_res
end

function _dsgs_legacy_fill!(res::AbstractArray{TT}, RHS::AbstractMatrix{TT}, Minv::AbstractVector{TT},
                            ω::AbstractVector{TT}, Je::AbstractArray{TT}, connijk::AbstractArray{TI,4},
                            nelem::Int, ngl::Int, neqs::Int, SD) where {TT<:AbstractFloat, TI<:Integer}
    if SD == NSD_1D()
        @inbounds for ie = 1:nelem, i = 1:ngl
            ip = connijk[ie,i,1,1]
            f  = ω[i]*Je[ie,i]*Minv[ip]
            for ieq = 1:neqs
                res[ie,i,ieq] = f*RHS[ip,ieq]
            end
        end
    elseif SD == NSD_3D()
        @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            f  = ω[i]*ω[j]*ω[k]*Je[ie,i,j,k]*Minv[ip]
            for ieq = 1:neqs
                res[ie,i,j,k,ieq] = f*RHS[ip,ieq]
            end
        end
    else
        @inbounds for ie = 1:nelem, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,1]
            f  = ω[i]*ω[j]*Je[ie,i,j]*Minv[ip]
            for ieq = 1:neqs
                res[ie,i,j,ieq] = f*RHS[ip,ieq]
            end
        end
    end
    return nothing
end

function _dsgs_bdy_zero!(res::AbstractArray{TT}, pairs::Vector{NTuple{4,Int}}, q::AbstractMatrix{TT},
                         qA::AbstractMatrix{TT}, qB::AbstractMatrix{TT}, wt::NTuple{3,TT},
                         ω::AbstractVector{TT}, Je::AbstractArray{TT}, connijk::AbstractArray{TI,4},
                         neqs::Int, SD) where {TT<:AbstractFloat, TI<:Integer}
    if SD == NSD_1D()
        @inbounds for (ie, i, j, k) in pairs
            ip = connijk[ie,i,1,1]
            m  = ω[i]*Je[ie,i]
            for ieq = 1:neqs
                res[ie,i,ieq] = m*(wt[1]*q[ip,ieq] + wt[2]*qA[ip,ieq] + wt[3]*qB[ip,ieq])
            end
        end
    elseif SD == NSD_3D()
        @inbounds for (ie, i, j, k) in pairs
            ip = connijk[ie,i,j,k]
            m  = ω[i]*ω[j]*ω[k]*Je[ie,i,j,k]
            for ieq = 1:neqs
                res[ie,i,j,k,ieq] = m*(wt[1]*q[ip,ieq] + wt[2]*qA[ip,ieq] + wt[3]*qB[ip,ieq])
            end
        end
    else
        @inbounds for (ie, i, j, k) in pairs
            ip = connijk[ie,i,j,1]
            m  = ω[i]*ω[j]*Je[ie,i,j]
            for ieq = 1:neqs
                res[ie,i,j,ieq] = m*(wt[1]*q[ip,ieq] + wt[2]*qA[ip,ieq] + wt[3]*qB[ip,ieq])
            end
        end
    end
    return nothing
end

# The (element, i, j, k) node addresses of the Dirichlet boundary nodes, built once.
function _dsgs_boundary_pairs!(params, SD)
    mesh  = params.mesh
    npoin = mesh.npoin
    nelem = mesh.nelem
    ngl   = mesh.ngl
    mask  = falses(npoin)
    if SD == NSD_1D()
        mask[1] = true
        mask[mesh.npoin_linear] = true
        for ie = 1:nelem, i = 1:ngl
            ip = mesh.connijk[ie,i,1,1]
            mask[ip] && push!(params.dsgs_bdy_pairs, (ie, i, 1, 1))
        end
    elseif SD == NSD_3D()
        # 3D: the constrained nodes are those of the non-periodic boundary
        # FACES (mesh.poin_in_bdy_face) — the free-slip top and bottom of an
        # atmospheric box; the periodic sides constrain nothing.
        for iface = 1:mesh.nfaces_bdy
            ft = mesh.bdy_face_type[iface]
            (ft === nothing || startswith(string(ft), "periodic") || string(ft) == "Laguerre") && continue
            for j = 1:ngl, i = 1:ngl
                ip = mesh.poin_in_bdy_face[iface,i,j]
                ip > 0 && (mask[ip] = true)
            end
        end
        for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = mesh.connijk[ie,i,j,k]
            mask[ip] && push!(params.dsgs_bdy_pairs, (ie, i, j, k))
        end
    else
        for iedge = 1:mesh.nedges_bdy
            et = mesh.bdy_edge_type[iedge]
            (et === nothing || startswith(string(et), "periodic") || string(et) == "Laguerre") && continue
            for k = 1:ngl
                ip = mesh.poin_in_bdy_edge[iedge,k]
                ip > 0 && (mask[ip] = true)
            end
        end
        for ie = 1:nelem, j = 1:ngl, i = 1:ngl
            ip = mesh.connijk[ie,i,j,1]
            mask[ip] && push!(params.dsgs_bdy_pairs, (ie, i, j, 1))
        end
    end
    return nothing
end

# S3: rhs! with the state and the result on the device (no H2D/D2H on this path)
function rhs_dev!(du, u, params, time)
    # Match rhs!'s forcing refresh, including stage-time rollback and AMR.
    # The host layer-integration plan only needs a transfer when refresh is due.
    uv_nudge_maybe!(params, u, time; host_state = Array)
    _RHS_DEV[] = true
    try
        _build_rhs!(du, u, params, time)
    finally
        _RHS_DEV[] = false
    end
    return du
end

function rhs!(du, u, params, time)
    backend = params.inputs[:backend]
    # for @timers, do not delete
    timers = params.timers

    if (backend == CPU())
        # the mean wind profile of the uv nudging, once per :uv_nudge_interval (uv_nudging.jl)
        uv_nudge_maybe!(params, u, time)
        if RHS_GPU[] && RHS_GPU_DUAL[] > 0 && rhs_gpu_on(params)
            # device and host from the same state, compared (rhs_device.jl); continues with the device's
            @timeit_debug JEXPRESSO_TIMER "build_rhs" _rhs_gpu_dual!(u, params, time)
        else
        @timeit_debug JEXPRESSO_TIMER "build_rhs" _build_rhs!(@view(params.RHS[:,:]), u, params, time)
        end

        # The Laguerre (semi-infinite) elements are assembled inside _build_rhs!,
        # before the global DSS and the boundary constraints (see there).

        @timeit_debug JEXPRESSO_TIMER "RHStoDU" RHStoDU!(du, @view(params.RHS[:,:]), params.neqs, params.mesh.npoin)
        isdefined(@__MODULE__, :_wb_capturing) && _wb_capturing() && _wb_rhs_done!(du, u, params)
    else
        if (params.SOL_VARS_TYPE == PERT())
            lpert = true
        else
            lpert = false
        end

        if (params.SD == NSD_1D())
            params.RHS .= TFloat(0.0)
            #PhysConst = PhysicalConst{Float32}()

            k1 = utouaux_gpu!(backend)
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.neqs))

            k = _build_rhs_gpu_v0!(backend,(Int64(params.mesh.ngl)))
            k(params.RHS, u, params.uaux, params.qp.qe, @view(params.mesh.coords[1,:]), TFloat(time),
              params.mesh.connijk , params.basis.dψ, params.ω, params.metrics.Je, params.Minv, 
              params.flux_gpu, params.source_gpu, 
              PHYS_CONST, params.xmax, params.xmin, params.mesh.ngl, params.neqs,
              lpert, inputs[:lperiodic_1d], params.mesh.npoin_linear, params.mesh.npoin; 
              ndrange = params.mesh.nelem*params.mesh.ngl,workgroupsize = params.mesh.ngl)

            if (params.laguerre)
                params.RHS_lag .= TFloat(0.0)
                k = _build_rhs_gpu_v0!(backend,(Int64(params.mesh.ngr)))
                k(params.RHS, u, params.uaux, params.qp.qe, @view(params.mesh.coords[1,:]), TFloat(time),
                  params.mesh.connijk_lag , params.basis_lag.dψ, params.ω_lag, params.metrics_lag.Je, params.Minv, 
                  params.flux_lag_gpu, params.source_lag_gpu,
                  PHYS_CONST, params.xmax, params.xmin, params.mesh.ngr, params.neqs,
                  lpert, inputs[:lperiodic_1d], params.mesh.npoin_linear, params.mesh.npoin;
                  ndrange = params.mesh.nelem_semi_inf*params.mesh.ngr,workgroupsize = params.mesh.ngr)
                
                @inbounds  params.RHS .+= params.RHS_lag
            end
            k1 = RHStodu_gpu!(backend)
            k1(params.RHS,du,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl,params.neqs))
        elseif (params.SD == NSD_3D())
            
            params.RHS .= TFloat(0.0)
            
            k1 = utouaux_gpu!(backend)
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.neqs))
            
            # Modal filter: applied once per completed time step by the
            # filter callback (filter_step!), not here at every RK stage.

            k = apply_boundary_conditions_gpu_3D!(backend)
            k(@view(params.uaux[:,:]), @view(u[:]), params.qp.qe, @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]),
              TFloat(time),params.metrics.nx,params.metrics.ny, params.metrics.nz,
              params.mesh.poin_in_bdy_face,params.qbdy_gpu,params.mesh.ngl,TInt(params.neqs),
              params.mesh.npoin, lpert;
              ndrange = (params.mesh.nfaces_bdy*params.mesh.ngl,params.mesh.ngl),
              workgroupsize = (params.mesh.ngl,params.mesh.ngl))

            KernelAbstractions.synchronize(backend)
            
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs), workgroupsize = (params.neqs))
            
            if (inputs[:lmoist])
                k_moist = do_micro_physics_gpu_3D!(backend)
                k_moist(@view(params.uaux[:,:]), params.qp.qe, params.mp.Tabs, params.mp.qn, params.mp.qi, params.mp.qc,
                        params.mp.qr, params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
                        params.mp.S_micro, PHYS_CONST, MicroConst, lpert, params.neqs, params.mesh.npoin, @view(params.mesh.coords[3,:]),
                        params.adjusted, params.Pm, inputs[:lprecip]; ndrange = (params.mesh.npoin))
                
                k_precip = _build_precipitation_rhs_gpu_3D_v0!(backend, (Int64(params.mesh.ngl),
                                                                         Int64(params.mesh.ngl),
                                                                         Int64(params.mesh.ngl)))
                
                k_precip(params.RHS, @view(params.uaux[:,:]), params.qp.qe,
                         @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]), params.mesh.connijk,
                         params.metrics.dξdz, params.metrics.dηdz, params.metrics.dζdz, params.metrics.Je,
                         params.basis.dψ, params.ω, params.Minv, params.flux_micro, params.source_micro,
                         params.mesh.ngl, TInt(params.neqs), PHYS_CONST, params.mesh.xmax, params.mesh.xmin,
                         params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert,
                         params.mp.Pr, params.mp.Ps, params.mp.Pg, params.mp.qi, params.mp.qn, params.mp.Tabs,
                         params.mp.S_micro, MicroConst;
                         ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                         workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            end
            KernelAbstractions.synchronize(backend)
            k = _build_rhs_gpu_3D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
            k(params.RHS, params.uaux, params.qp.qe, @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]),
              params.mesh.connijk, params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz, params.metrics.dηdx, 
              params.metrics.dηdy, params.metrics.dηdz, params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
              params.metrics.Je,
              params.basis.dψ, params.ω, params.Minv, params.flux_gpu, params.source_gpu,
              params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
              params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert;
              ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
              workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            if (params.inputs[:case] != "bomex")
                k = _build_rhs_gpu_3D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                k(params.RHS, params.uaux, params.qp.qe, @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]),
                  params.mesh.connijk, params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz, params.metrics.dηdx, 
                  params.metrics.dηdy, params.metrics.dηdz, params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                  params.metrics.Je,
                  params.basis.dψ, params.ω, params.Minv, params.flux_gpu, params.source_gpu,
                  params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
                  params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert;
                  ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                  workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            else
                k = _build_rhs_gpu_3D_v1!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                k(params.RHS, params.uaux, params.qp.qe, @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]),
                  params.mesh.connijk, params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz, params.metrics.dηdx, 
                  params.metrics.dηdy, params.metrics.dηdz, params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                  params.metrics.Je,
                  params.basis.dψ, params.ω, params.Minv, params.flux_gpu, params.source_gpu,
                  params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
                  params.thermo_params,
                  params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert;
                  ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                  workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            end

            KernelAbstractions.synchronize(backend)
            if (params.inputs[:lvisc])
                params.RHS_visc     .= TFloat(0.0)
                params.rhs_diffξ_el .= TFloat(0.0)
                params.rhs_diffη_el .= TFloat(0.0)
                params.rhs_diffζ_el .= TFloat(0.0)
                params.source_gpu   .= TFloat(0.0)

                if params.VT == AV() #Default is artificial viscosity with constant coefficient

                    k = _build_rhs_diff_gpu_3D_av!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                    k(params.RHS_visc, params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                      params.uaux, params.qp.qe, params.source_gpu, 
                      @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]), params.mesh.connijk, 
                      params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                      params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                      params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                      params.metrics.Je,
                      params.basis.dψ, params.ω, params.Minv,
                      params.visc_coeff,
                      params.mesh.ngl, TInt(params.neqs), PHYS_CONST, lpert; 
                      ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                      workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))

                elseif params.VT == SMAG()
                    k = _build_rhs_diff_gpu_3D_smag!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                    k(params.RHS_visc, params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                      params.uaux, params.qp.qe, params.source_gpu,
                      @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), @view(params.mesh.coords[3,:]), params.mesh.connijk, 
                      params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                      params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                      params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                      params.metrics.Je, params.basis.dψ, params.ω, params.Minv,
                      params.visc_coeff,
                      params.mesh.ngl, TInt(params.neqs), params.mesh.Δeffective_s, PHYS_CONST, lpert; 
                      ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                      workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))

                end
                KernelAbstractions.synchronize(backend)
                if (params.inputs[:case] == "bomex")
                    # param_set = TP.ThermodynamicsParameters(TFloat)
                    k_sa = saturation_adjustment_gpu_3D!(backend)
                    k_sa(params.uaux, params.qp.qe, @view(params.mesh.coords[3,:]), params.mesh.connijk, TInt(params.neqs), params.thermo_params, lpert;
                         ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                         workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
                    
                    KernelAbstractions.synchronize(backend)
                    
                    kf = uauxtou_gpu!(backend)
                    kf(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
                       workgroupsize = (params.mesh.ngl,params.neqs))
                    KernelAbstractions.synchronize(backend)
                end
                
                @inbounds params.RHS .+= params.RHS_visc
            end
            KernelAbstractions.synchronize(backend)

            k1 = RHStodu_gpu!(backend)
            k1(params.RHS,du,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl,params.neqs))

        elseif (params.SD == NSD_2D())
            params.RHS .= TFloat(0.0)

            #PhysConst = PhysicalConst{Float32}()
            
            k1 = utouaux_gpu!(backend)
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl, params.neqs))

            # Modal filter: applied once per completed time step by the
            # filter callback (filter_step!), not here at every RK stage.
            k = apply_boundary_conditions_gpu!(backend)
            k(@view(params.uaux[:,:]), @view(u[:]), params.qp.qe,
              @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), TFloat(time),
              params.metrics.nx, params.metrics.ny,
              params.mesh.poin_in_bdy_edge,params.qbdy_gpu,
              params.mesh.ngl, TInt(params.neqs), params.mesh.npoin,lpert;
              ndrange = (params.mesh.nedges_bdy*params.mesh.ngl),
              workgroupsize = (params.mesh.ngl))
            
            KernelAbstractions.synchronize(backend)
            if (params.laguerre)

                k = apply_boundary_conditions_lag_gpu!(backend)
                k(@view(params.uaux[:,:]), @view(u[:]), params.qp.qe,
                  @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), TFloat(time),
                  params.mesh.connijk_lag,
                  params.qbdy_lag_gpu,
                  params.mesh.ngl, params.mesh.ngr,
                  TInt(params.neqs), params.mesh.npoin,
                  params.lag_side_n, params.lag_far_n, lpert;
                  ndrange = (params.mesh.nelem_semi_inf*params.mesh.ngl,params.mesh.ngr),
                  workgroupsize = (params.mesh.ngl,params.mesh.ngr))
                
                KernelAbstractions.synchronize(backend)
            end

            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);
               ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl,params.neqs))
            
            k = _build_rhs_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
            
            k(params.RHS, params.uaux, params.qp.qe, @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), params.mesh.connijk, 
              params.metrics.dξdx, params.metrics.dξdy,
              params.metrics.dηdx, params.metrics.dηdy,
              params.metrics.Je,
              params.basis.dψ, params.ω, params.Minv, params.flux_gpu,
              params.source_gpu, params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
              params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, lpert;
              ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl),
              workgroupsize = (params.mesh.ngl,params.mesh.ngl))
            
            KernelAbstractions.synchronize(backend)
            if (params.laguerre)
                params.RHS_lag .= TFloat(0.0)
                
                k_lag = _build_rhs_lag_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngr)))
                k_lag(params.RHS_lag, params.uaux, params.qp.qe,
                      @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]),
                      params.mesh.connijk_lag,
                      params.metrics_lag.dξdx, params.metrics_lag.dξdy,
                      params.metrics_lag.dηdx, params.metrics_lag.dηdy,
                      params.metrics_lag.Je,
                      params.basis.dψ, params.basis_lag.dψ, params.ω,
                      params.ω_lag, params.Minv, params.flux_lag_gpu, params.source_lag_gpu,
                      params.mesh.ngl, params.mesh.ngr, TInt(params.neqs), PHYS_CONST,
                      params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, lpert;
                      ndrange = (params.mesh.nelem_semi_inf*params.mesh.ngl,params.mesh.ngr),
                      workgroupsize = (params.mesh.ngl,params.mesh.ngr))
                
                KernelAbstractions.synchronize(backend)
                
                @inbounds params.RHS .+= params.RHS_lag
                if (params.inputs[:lvisc])
                    params.RHS_visc_lag .= TFloat(0.0)
                    params.rhs_diffξ_el_lag .= TFloat(0.0)
                    params.rhs_diffη_el_lag .= TFloat(0.0)
                    params.source_lag_gpu .= TFloat(0.0)

                    k_diff_lag = _build_rhs_visc_lag_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngr)))
                    k_diff_lag(params.RHS_visc_lag,
                               params.rhs_diffξ_el_lag, params.rhs_diffη_el_lag,
                               params.uaux, params.qp.qe, params.source_lag_gpu,
                               @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]),
                               params.mesh.connijk_lag,
                               params.metrics_lag.dξdx, params.metrics_lag.dξdy,
                               params.metrics_lag.dηdx, params.metrics_lag.dηdy,
                               params.metrics_lag.Je, params.basis.dψ, params.basis_lag.dψ,
                               params.ω, params.ω_lag, params.Minv, params.visc_coeff,
                               params.mesh.ngl, params.mesh.ngr, TInt(params.neqs), PHYS_CONST, lpert;
                               ndrange = (params.mesh.nelem_semi_inf*params.mesh.ngl,params.mesh.ngr),
                               workgroupsize = (params.mesh.ngl,params.mesh.ngr))
                    
                    @inbounds params.RHS .+= params.RHS_visc_lag
                    
                end
                
            end

if (params.inputs[:lvisc])
    params.RHS_visc     .= TFloat(0.0)
    params.rhs_diffξ_el .= TFloat(0.0)
    params.rhs_diffη_el .= TFloat(0.0)
    params.source_gpu   .= TFloat(0.0)
    
    k = _build_rhs_diff_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
    k(params.RHS_visc, params.rhs_diffξ_el, params.rhs_diffη_el,
      params.uaux, params.qp.qe, params.source_gpu,
      @view(params.mesh.coords[1,:]), @view(params.mesh.coords[2,:]), params.mesh.connijk, 
      params.metrics.dξdx, params.metrics.dξdy,
      params.metrics.dηdx, params.metrics.dηdy,
      params.metrics.Je, params.basis.dψ, params.ω, params.Minv, 
      params.visc_coeff, params.mesh.ngl, TInt(params.neqs), PHYS_CONST, lpert;
      ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl), workgroupsize = (params.mesh.ngl,params.mesh.ngl))
    KernelAbstractions.synchronize(backend)

    @inbounds params.RHS .+= params.RHS_visc
end
#@info maximum(params.RHS), maximum(params.RHS_lag), maximum(params.RHS_visc_lag)
DSS_global_RHS!(@view(params.RHS[:,:]), params.g_dss_cache, params.neqs)

k1 = RHStodu_gpu!(backend)
k1(params.RHS,du,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
   workgroupsize = (params.mesh.ngl,params.neqs))

end
end
end

# the MOST / Neumann face integrals onto the element nodes (host; reference of the device MOST)
function _rhs_neumann_el_host!(u, params, time)
    SD = params.SD; AD = params.AD; neqs = params.neqs
    xmin = params.mesh.xmin; xmax = params.mesh.xmax
    ymin = params.mesh.ymin; ymax = params.mesh.ymax
    zmin = params.mesh.zmin; zmax = params.mesh.zmax
    apply_boundary_conditions_neumann!(u, params.uaux, time, params.qp.qe,
                                       params.mesh.coords,
                                       params.metrics.nx, params.metrics.ny, params.metrics.nz,
                                       params.mesh.npoin, params.mesh.npoin_linear,
                                       params.mesh.poin_in_bdy_edge, params.mesh.poin_in_bdy_face,
                                       params.mesh.nedges_bdy, params.mesh.nfaces_bdy, params.mesh.ngl,
                                       params.mesh.ngr, params.mesh.nelem_semi_inf, params.basis.ψ, params.basis.dψ,
                                       xmax, ymax, zmax, xmin, ymin, zmin, params.RHS, params.rhs_el, params.ubdy,
                                       params.mesh.connijk_lag, params.mesh.bdy_edge_in_elem, 
                                       params.mesh.bdy_edge_type, params.mesh.bdy_face_in_elem, params.mesh.bdy_face_type,
                                       params.mesh.connijk, params.metrics.Jef, params.S_face, 
                                       params.S_flux, params.F_surf, params.M_surf_inv, params.M_edge_inv, params.Minv,
                                       params.WM.τ_f, params.WM.wθ, params.WM.wqv,
                                       params.mp.Tabs, params.mp.qn,
                                       params.ω, neqs, params.inputs, AD, SD; to_el = true)
    return nothing
end

# Dirichlet walls + microphysics + the precipitation terms of _build_rhs! (host), after the
# conformity projection; also the reference of the device front end (rhs_device.jl)
function _rhs_bc_micro_host!(u, params, time)
    SD = params.SD; AD = params.AD; neqs = params.neqs
    xmin = params.mesh.xmin; xmax = params.mesh.xmax
    ymin = params.mesh.ymin; ymax = params.mesh.ymax
    zmin = params.mesh.zmin; zmax = params.mesh.zmax
    @timeit_debug JEXPRESSO_TIMER "reset_bdyflux" resetbdyfluxToZero!(params)
    @timeit_debug JEXPRESSO_TIMER "BC_dirichlet" apply_boundary_conditions_dirichlet!(u, params.uaux, time, params.qp.qe,
                                         params.mesh.coords,
                                         params.metrics.nx, params.metrics.ny, params.metrics.nz,
                                         params.mesh.npoin, params.mesh.npoin_linear, 
                                         params.mesh.poin_in_bdy_edge, params.mesh.poin_in_bdy_face,
                                         params.mesh.nedges_bdy, params.mesh.nfaces_bdy, params.mesh.ngl, 
                                         params.mesh.ngr, params.mesh.nelem_semi_inf, params.basis.ψ, params.basis.dψ,
                                         xmax, ymax, zmax, xmin, ymin, zmin, params.RHS, params.rhs_el, params.ubdy,
                                         params.mesh.connijk_lag, params.mesh.bdy_edge_in_elem, 
                                         params.mesh.bdy_edge_type, params.mesh.bdy_face_in_elem, params.mesh.bdy_face_type,
                                         params.mesh.connijk, params.metrics.Jef, params.S_face, 
                                         params.S_flux, params.F_surf, params.M_surf_inv, params.M_edge_inv, params.Minv,
                                         params.mp.Tabs, params.mp.qn,
                                         params.ω, neqs, params.inputs, AD, SD; bc_cons = params.bc_cons)

    if (params.inputs[:lmoist])
        params.mp.dTdt_lat .= params.mp.Tabs
        @timeit_debug JEXPRESSO_TIMER "do_micro_physics" do_micro_physics!(params.mp.Tabs, params.mp.qn, params.mp.qc, params.mp.qi, params.mp.qr,
                          params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
                          params.mp.S_micro, params.mp.qsatt, params.mesh.npoin,
                          params.uaux, @view(params.mesh.coords[end, :]),
                          params.qp.qe, SD, params.SOL_VARS_TYPE; lprecip = params.inputs[:lprecip])
        params.mp.dTdt_lat .= (params.mp.Tabs .- params.mp.dTdt_lat) ./ params.inputs[:Δt]

        # if inputs[:ladapt] == true
        #     conformity4ncf_mp!(params.mp.Tabs, params.mp.qn, params.mp.qc, params.mp.qi, params.mp.qr,
        #                     params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
        #                     params.mp.S_micro, params.mp.qsatt,
        #                     @view(params.uaux[:,end]), params.rhs_el_tmp, @view(params.utmp[:,1]), params.vaux,
        #                     params.g_dss_cache,
        #                     params.mesh.SD,
        #                     params.QT, params.mesh.connijk,
        #                     params.mesh, params.Minv,
        #                     params.metrics.Je, params.ω, params.AD,
        #                     params.neqs,
        #                     params.q_el, params.q_el_pro,
        #                     params.cache_ghost_p, params.q_ghost_p,
        #                     params.cache_ghost_c, params.q_ghost_c,
        #                     params.interp)
        # end
            
        if (params.inputs[:lprecip])
            @timeit_debug JEXPRESSO_TIMER "precip_derivs" compute_precipitation_derivatives!(params.mp.dqpdt, params.mp.dqtdt, params.mp.dhldt, params.mp.Pr, params.mp.Ps,
                                               params.mp.Pg, params.mp.Tabs, params.mp.qi,
                                               @view(params.uaux[:,1]), @view(params.qp.qe[:,1]), 
                                               params.mesh.nelem, params.mesh.ngl, params.mesh.connijk, params.H,
                                               params.metrics, params.ω, params.basis.dψ, SD, params.SOL_VARS_TYPE)
            
            @timeit_debug JEXPRESSO_TIMER "micro2rhs" micro2rhs!(params.rhs_el,params.mp.dhldt, params.mp.dqtdt, params.mp.dqpdt, SD)
        end
        @timeit_debug JEXPRESSO_TIMER "uaux2u" uaux2u!(u, params.uaux, params.neqs, params.mesh.npoin)
    end
    return nothing
end

#-----------------------------------------------------------------------------------
# :lwell_balanced (TOTAL variables, CG): the element RHS of the reference state
# qe — flux divergence plus sources, everything inviscid_rhs_el! computes — is
# evaluated once and subtracted from the element RHS at every stage, so that
# the discrete operator is exactly zero on qe. An analytic equilibrium (a
# hydrostatic atmosphere, a potential field) is balanced only to the
# interpolation error of the discrete operator; where that equilibrium is
# strong against the dynamics, as the gravity of a 12-decade stratification or
# the Lorentz force of a low-β coronal field, the imbalance is a spurious force
# that drives flows from t = 0. The subtraction removes it exactly, leaving the
# operator acting on the departure from qe; it is the TOTAL-variable form of
# solving for the perturbation (Botta et al. 2004, Giraldo & Restelli 2008).
# The viscous terms are not included: DynSGS acts on u − qe through
# user_primitives. The reference is cached per run (keyed on params.rhs_el).
#-----------------------------------------------------------------------------------
const _WB_REF = Ref{Any}(nothing)

function _well_balanced_reference!(u, params, lsource, SD)
    c = _WB_REF[]
    c !== nothing && c[1] === params.rhs_el && return nothing
    params.SOL_VARS_TYPE == TOTAL() ||
        error(" :lwell_balanced requires :SOL_VARS_TYPE => TOTAL() (PERT() is already the departure from qe).")
    params.AD == ContGal() ||
        error(" :lwell_balanced: CG only (the DG surface terms are not part of the reference).")
    neqs  = params.neqs
    npoin = params.mesh.npoin
    qe    = params.qp.qe
    size(qe, 2) >= neqs || error(" :lwell_balanced: qe has fewer columns than neqs.")
    qe_flat = similar(u)
    for ieq = 1:neqs
        qe_flat[(ieq-1)*npoin+1:ieq*npoin] .= @view(qe[1:npoin, ieq])
    end
    saved = copy(params.rhs_el)
    fill!(params.rhs_el, zero(params.T))
    # the 1D/2D routines read the state from params.uaux, the 3D one refreshes it from its u argument
    u2uaux!(@view(params.uaux[:,:]), qe_flat, neqs, npoin)
    inviscid_rhs_el!(qe_flat, params, params.mesh.connijk, qe, params.mesh.coords, lsource,
                     params.mp.S_micro, params.mp.qn, params.mp.flux_lw, params.mp.flux_sw, SD)
    ref = copy(params.rhs_el)
    copyto!(params.rhs_el, saved)
    u2uaux!(@view(params.uaux[:,:]), u, neqs, npoin)
    _WB_REF[] = (params.rhs_el, ref)
    return nothing
end

function _well_balanced_subtract!(rhs_el, ref)
    rhs_el .-= ref
    return nothing
end

# ================================================================================
# :mhd_internal_energy — the energy slot of 2D MHD (CG, TOTAL variables, the nine slots
# ρ, ρu, ρv, ρE, ρw, Bx, By, Bz, ψ) where the internal energy is a small part of the total.
#
# The pressure is a remainder, p = (γ−1)(E − ½|m|²/ρ − ½|B|² − ½ψ²). Its rate is what the
# divergence of E's flux leaves after the kinetic and magnetic energies have taken their
# changes: two large terms that cancel in the continuum, and node by node only to the
# aliasing error of the collocation derivative of products (∂(B²v) against B·∂(vB) and
# v·∂(B²/2), ...). Where e = p/(γ−1) is a share r = e/E of 10⁻⁵…10⁻⁷ of the total — a
# drained, strongly magnetized region; problems/MHD/fluxEmergenceLeake2010 at 1955–2530 s,
# β ~ 10⁻⁵ to 10⁻⁷ — that error is far above p itself: the pressure becomes noise with the
# pattern of the nodes in an element, negative on some rows of nodes (held at the
# temperature floor) and hot on others, and the plasma on those rows drains differently.
#
# With the option the inviscid element contribution of the energy slot is replaced by
#
#     R_E = u·R_m − ½|u|² R_ρ + B·R_B + ψ R_ψ + R_e,
#     R_e = the element contribution of  −∇·(e u) − p ∇·u + S_e,
#
# R_q the element contributions of the other slots as assembled (after the well-balanced
# subtraction) and S_e the internal energy's part of the case's sources,
# S_E − u·S_m + ½|u|²S_ρ − B·S_B − ψS_ψ: the work of gravity and of the damping layers
# reaches the kinetic energy through R_m, and what remains is what the case puts into the
# internal energy itself (a relaxation; the ψ damping, which heats in the total form and
# still does). The coefficients u, B, ψ are nodal, so the sum commutes with the assembly
# (DSS over elements and ranks, the lumped mass): at every node the assembled ∂ₜE is
# ∂ₜ(½|m|²/ρ + ½|B|² + ½ψ²) + ∂ₜe exactly, and the pressure follows its own equation, all
# of whose terms are proportional to p. That is the energy equation of Lare, the code of
# the Leake papers (the specific internal energy, with the shock heating added explicitly;
# here the DynSGS energy slot, :dsgs_thermal_energy, whose work term is this same chain
# rule). Total energy is not conserved where it acts, by the aliasing error it removes.
#
# "lowbeta": blended, R_E ← (1−θ)R_E + θ(the above), θ = 1 for r ≤ r_on, 0 for r ≥ r_off,
# log-linear in between (:mhd_internal_energy_fraction = (r_on, r_off), (1e-3, 1e-2) by
# default: off in a plasma of β ≳ 0.01). θ is nodal, so the blend commutes with the
# assembly as well. "all": θ = 1 everywhere.
#
# With :lwell_balanced the reference's contributions have been subtracted from every slot.
# R_m, R_B, ... above are those differences; from R_e the reference's own is subtracted,
# which is its energy slot's contribution when the reference is at rest with ψ = 0 (checked
# once): its fluxes of E then vanish, and so do ∇·(e u) and p∇·u.
# ================================================================================
const _MHD_EINT_CHECKED = Ref{Bool}(false)

function _mhd_internal_energy_2d!(params, lwb::Bool, lsource::Bool)
    inputs = params.inputs
    mode   = inputs[:mhd_internal_energy]::String
    ron, roff = inputs[:mhd_internal_energy_fraction]
    if !_MHD_EINT_CHECKED[]
        params.SOL_VARS_TYPE == TOTAL() ||
            error(" :mhd_internal_energy needs :SOL_VARS_TYPE => TOTAL().")
        params.AD == ContGal() ||
            error(" :mhd_internal_energy: CG only.")
        params.neqs == 9 ||
            error(" :mhd_internal_energy: the nine slots of MHD (ρ, ρu, ρv, ρE, ρw, Bx, By, Bz, ψ), got neqs = ", params.neqs, ".")
        (0 < ron < roff) ||
            error(" :mhd_internal_energy_fraction must be (r_on, r_off) with 0 < r_on < r_off (got ", (ron, roff), ").")
        if lwb
            qe = params.qp.qe
            s  = maximum(abs, @view(qe[:, 4]))
            for k in (2, 3, 5, 9)
                maximum(abs, @view(qe[:, k])) <= 1.0e-12*max(s, 1.0) ||
                    error(" :mhd_internal_energy with :lwell_balanced needs a reference at rest with ψ = 0 (slot ", k, " of qe is not zero).")
            end
        end
        _MHD_EINT_CHECKED[] = true
    end
    ref = lwb ? _WB_REF[][2] : params.rhs_el
    _mhd_internal_energy_2d_kernel!(params.rhs_el, ref, lwb, params.uaux, params.qp.qe,
                                    params.mesh.connijk, params.mesh.coords, params.basis.dψ, params.ω,
                                    params.metrics.Je, params.metrics.dξdx, params.metrics.dξdy,
                                    params.metrics.dηdx, params.metrics.dηdy,
                                    Int(params.mesh.nelem), Int(params.mesh.ngl), params.mesh.npoin,
                                    Float64(inputs[:dsgs_gamma]), mode == "all", Float64(ron), Float64(roff),
                                    lsource, params.CL, params.SOL_VARS_TYPE, params.ymax)
    return nothing
end

function _mhd_internal_energy_2d_kernel!(rhs_el::AbstractArray{TT,4}, ref::AbstractArray{TT,4}, lwb::Bool,
                                         uaux::AbstractMatrix{TT}, qe::AbstractMatrix,
                                         connijk::AbstractArray{<:Integer,4}, coords::AbstractMatrix,
                                         dψ::AbstractMatrix, ω::AbstractVector,
                                         Je::AbstractArray, dξdx::AbstractArray, dξdy::AbstractArray,
                                         dηdx::AbstractArray, dηdy::AbstractArray,
                                         nelem::Int, ngl::Int, npoin, γ::Float64, lall::Bool,
                                         ron::Float64, roff::Float64, lsource::Bool, CL, SVT, ymax) where {TT}
    γm1  = TT(γ - 1.0)
    lon  = log(ron); loff = log(roff)
    Fe = zeros(TT, ngl, ngl); Ge = zeros(TT, ngl, ngl)
    U  = zeros(TT, ngl, ngl); V  = zeros(TT, ngl, ngl)
    P  = zeros(TT, ngl, ngl); Θ  = zeros(TT, ngl, ngl)
    S  = zeros(TT, 9)
    @inbounds for iel = 1:nelem
        act = false
        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j,1]
            ρ  = uaux[ip,1]; u = uaux[ip,2]/ρ; v = uaux[ip,3]/ρ; w = uaux[ip,5]/ρ
            E  = uaux[ip,4]
            Bx = uaux[ip,6]; By = uaux[ip,7]; Bz = uaux[ip,8]; ψ = uaux[ip,9]
            e  = E - TT(0.5)*(ρ*(u*u + v*v + w*w) + Bx*Bx + By*By + Bz*Bz + ψ*ψ)
            θ  = one(TT)
            if !lall
                r = e/E
                θ = r <= ron ? one(TT) : r >= roff ? zero(TT) : TT((loff - log(r))/(loff - lon))
            end
            U[i,j] = u; V[i,j] = v; P[i,j] = γm1*e
            Fe[i,j] = e*u; Ge[i,j] = e*v; Θ[i,j] = θ
            act |= θ > 0
        end
        act || continue
        for j = 1:ngl, i = 1:ngl
            θ = Θ[i,j]
            θ > 0 || continue
            ip = connijk[iel,i,j,1]
            dFξ = zero(TT); dFη = zero(TT); dGξ = zero(TT); dGη = zero(TT)
            dUξ = zero(TT); dUη = zero(TT); dVξ = zero(TT); dVη = zero(TT)
            for k = 1:ngl
                a = dψ[k,i]; b = dψ[k,j]
                dFξ += a*Fe[k,j]; dFη += b*Fe[i,k]
                dGξ += a*Ge[k,j]; dGη += b*Ge[i,k]
                dUξ += a*U[k,j];  dUη += b*U[i,k]
                dVξ += a*V[k,j];  dVη += b*V[i,k]
            end
            ξx = dξdx[iel,i,j]; ξy = dξdy[iel,i,j]; ηx = dηdx[iel,i,j]; ηy = dηdy[iel,i,j]
            div_eu = dFξ*ξx + dFη*ηx + dGξ*ξy + dGη*ηy
            divu   = dUξ*ξx + dUη*ηx + dVξ*ξy + dVη*ηy
            ρ  = uaux[ip,1]; u = U[i,j]; v = V[i,j]; w = uaux[ip,5]/ρ
            Bx = uaux[ip,6]; By = uaux[ip,7]; Bz = uaux[ip,8]; ψ = uaux[ip,9]
            u2 = u*u + v*v + w*w
            Se = zero(TT)
            if lsource
                user_source!(S, @view(uaux[ip,:]), @view(qe[ip,:]), npoin, CL, SVT;
                             neqs = 9, x = coords[1,ip], y = coords[2,ip], ymax = ymax)
                Se = S[4] - (u*S[2] + v*S[3] + w*S[5]) + TT(0.5)*u2*S[1] -
                     (Bx*S[6] + By*S[7] + Bz*S[8]) - ψ*S[9]
            end
            ωJ = ω[i]*ω[j]*Je[iel,i,j]
            Re = -ωJ*(div_eu + P[i,j]*divu - Se)
            chain = -TT(0.5)*u2*rhs_el[iel,i,j,1] + u*rhs_el[iel,i,j,2] + v*rhs_el[iel,i,j,3] +
                     w*rhs_el[iel,i,j,5] + Bx*rhs_el[iel,i,j,6] + By*rhs_el[iel,i,j,7] +
                     Bz*rhs_el[iel,i,j,8] + ψ*rhs_el[iel,i,j,9]
            new4 = chain + Re - (lwb ? ref[iel,i,j,4] : zero(TT))
            rhs_el[iel,i,j,4] = (one(TT) - θ)*rhs_el[iel,i,j,4] + θ*new4
        end
    end
    return nothing
end

# The time step in use: the fixed params.Δt, or the step that a CFL-following run (:cfl_dt,
# TimeIntegrators.jl, cfl_rate in soundSpeed.jl) set last. The DynSGS reads it where it reads Δt: the gate of
# its history rotation, the stage stencil's h and the stability cap μ ≤ stab·Δx²/Δt, which must follow the step
# actually taken (a cap computed for a smaller step would let the diffusion past the explicit limit).
const _DT_NOW = Ref{Float64}(0.0)
@inline _dt_now(params) = (d = _DT_NOW[]; d > 0.0 ? oftype(params.Δt, d) : params.Δt)

function _build_rhs!(RHS, u, params, time)

    T       = Float64
    SD      = params.SD
    VT      = params.VT
    QT      = params.QT
    CL      = params.CL
    AD      = params.AD
    neqs    = params.neqs
    ngl     = params.mesh.ngl
    nelem   = params.mesh.nelem
    npoin   = params.mesh.npoin
    lsource = params.inputs[:lsource]
    xmin    = params.mesh.xmin
    xmax    = params.mesh.xmax
    ymin    = params.mesh.ymin
    ymax    = params.mesh.ymax
    zmin    = params.mesh.zmin
    zmax    = params.mesh.zmax
    Δt      = params.Δt
    # for @timers, do not delete
    timers  = params.timers
# @time begin
    if SD == NSD_1D()
        comm = get_mpi_comm()
    else
        comm = params.mesh.parts.comm
    end
    mpisize = MPI.Comm_size(comm)
    #-----------------------------------------------------------------------------------
    # Inviscid rhs:
    #-----------------------------------------------------------------------------------    
    @timeit_debug JEXPRESSO_TIMER "resetRHS_inv" resetRHSToZero_inviscid!(params)
    if (params.inputs[:lfilter] && FILTER_IN_RHS[])
        reset_filters!(params)
        if (params.laguerre)
            reset_laguerre_filters!(params)
            @timeit_debug JEXPRESSO_TIMER "filter" filter!(u, params, time, params.uaux, params.mesh.connijk, params.metrics.Je, SD, params.SOL_VARS_TYPE;
                    connijk_lag = params.mesh.connijk_lag, Je_lag = params.metrics_lag.Je, ladapt = inputs[:ladapt])
        else
            @timeit_debug JEXPRESSO_TIMER "filter" filter!(u, params, time, params.uaux, params.mesh.connijk, params.metrics.Je, SD, params.SOL_VARS_TYPE; ladapt = inputs[:ladapt])
        end
        # filter! was handed params.uaux itself and finishes with
        # uaux2u!(u, uaux, ...), so params.uaux already holds the filtered
        # state and u was written from it. Reloading uaux from u here is an
        # exact no-op that costs a full 2*npoin*neqs sweep per RHS evaluation.
    else
        if _is_cuda_array(u)
            # S3: the state already lives on the device; copy it into the rhs ctx
            c = _rhs_ctx!(params)
            @inbounds for q = 1:params.neqs
                copyto!(c.Q, (q - 1) * npoin + 1, u, (q - 1) * npoin + 1, npoin)
            end
        else
            @timeit_debug JEXPRESSO_TIMER "u2uaux" u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)
        end
    end

    # The filter is itself a conforming projection (nc gather/scatter), so when it runs
    # here it replaces this. Under IMEX's per-step filter (FILTER_IN_RHS[] false) it does
    # not run here, and the stage state must still be made conforming.
    # 3D AMR: the nc maps as the sparse matrices of schur_kernel.jl (JEXPRESSO_RHS_NCMAT=0: the loops)
    lncm = inputs[:ladapt] == true && SD == NSD_3D() && rhs_ncmat_on()
    lsurf_el = SD == NSD_3D() && get(ENV, "JEXPRESSO_SURF_FLUX_EL", "1") == "1"
    lncm && rhs_gpu_on(params) && _rhs_gpu_begin!()
    # RHS_CTX_RELOAD_DEV (2026-11-04): _rhs_gpu_begin!() 刚把 _RHS_CTX_FRESH[] 置 false，
    # 而 _gpu_rhs_front! 里的 _rhs_ctx! 会用 host 的 params.uaux 覆盖 c.Q（device 状态下它是陈旧的）。
    # 这里在 _rhs_gpu_begin!() 之后把真实状态 u 重新灌进 c.Q。
    if _is_cuda_array(u)
        # PERF: the block below overwrites all of c.Q from `u`, so the upload of the
        # stale host mirror that _rhs_ctx! would do (npoin*neqs*T = 6.6 MB/rank per
        # rhs! call) is pure waste.  FRESH=true skips exactly that copy; the ctx is
        # still rebuilt if the mesh changed (that path sets FRESH itself).
        _RHS_CTX_FRESH[] = true
        let c2 = _rhs_ctx!(params), np2 = params.mesh.npoin
            for q = 1:params.neqs
                copyto!(c2.Q, (q - 1) * np2 + 1, u, (q - 1) * np2 + 1, np2)
            end
        end
    end
    if lncm && lsurf_el && !(params.inputs[:lfilter] && FILTER_IN_RHS[]) && rhs_gpu_on(params) && rhs_gpu_front_on(params)
        # conformity, Dirichlet walls, microphysics and the precipitation terms on the device (rhs_device.jl)
        @timeit_debug JEXPRESSO_TIMER "reset_bdyflux" resetbdyfluxToZero!(params)
        @timeit_debug JEXPRESSO_TIMER "rhs_front_gpu" _gpu_rhs_front_checked!(u, params, time)
    else
    if (inputs[:ladapt] == true) && !(params.inputs[:lfilter] && FILTER_IN_RHS[]) && lncm && rhs_gpu_on(params)
        @timeit_debug JEXPRESSO_TIMER "conformity4ncf_q" _gpu_rhs_project_checked!(params.uaux, neqs, params)
    elseif (inputs[:ladapt] == true) && !(params.inputs[:lfilter] && FILTER_IN_RHS[]) && lncm
        @timeit_debug JEXPRESSO_TIMER "conformity4ncf_q" _ncm_project!(params.uaux, neqs, _schur_ncmats(params),
                                                                       params, params.g_dss_cache, params.vaux)
    elseif (inputs[:ladapt] == true) && !(params.inputs[:lfilter] && FILTER_IN_RHS[])
        @timeit_debug JEXPRESSO_TIMER "conformity4ncf_q" conformity4ncf_q!(params.uaux, params.rhs_el_tmp, @view(params.utmp[:,1:neqs]), params.vaux,
                          params.g_dss_cache,
                          params.mesh.SD,
                          params.QT, params.mesh.connijk,
                          params.mesh, params.Minv,
                          params.metrics.Je, params.ω, params.AD,
                          params.q_el, params.q_el_pro,
                          params.cache_ghost_p, params.q_ghost_p,
                          params.cache_ghost_c, params.q_ghost_c,
                          params.interp; neqs = neqs)
    end
    
    _rhs_bc_micro_host!(u, params, time)
    end

     
    lwb = get(params.inputs, :lwell_balanced, false)::Bool
    lwb && _well_balanced_reference!(u, params, lsource, SD)

    if lncm && lsurf_el && rhs_gpu_on(params) && rhs_gpu_inv_on(params)
        # on the device; its element arrays are added to the host's ones at the device assembly
        @timeit_debug JEXPRESSO_TIMER "inviscid_rhs_el" _gpu_rhs_inviscid_checked!(u, params, lsource)
    else
    @timeit_debug JEXPRESSO_TIMER "inviscid_rhs_el" inviscid_rhs_el!(u, params, params.mesh.connijk, params.qp.qe, params.mesh.coords, lsource, 
                     params.mp.S_micro, params.mp.qn, params.mp.flux_lw, params.mp.flux_sw, SD)
    end

    # Boundary fluxes (MOST) as face integrals on the ELEMENT nodes, so that the non-conforming
    # gather below hands the share of the fine floor faces' hanging nodes to their parents;
    # added to the assembled RHS after the gather (JEXPRESSO_SURF_FLUX_EL=0, the old order),
    # that share was overwritten by the scatter and lost at every level transition on the floor.
    if lncm && lsurf_el && rhs_gpu_on(params) && rhs_gpu_most_on(params)
        @timeit_debug JEXPRESSO_TIMER "BC_neumann" _gpu_rhs_most_checked!(u, params, time)
    elseif lsurf_el
        @timeit_debug JEXPRESSO_TIMER "BC_neumann" _rhs_neumann_el_host!(u, params, time)
    end

    lwb && _well_balanced_subtract!(params.rhs_el, _WB_REF[][2])

    # :mhd_internal_energy: the energy slot as the chain rule of the others plus the internal
    # energy's own equation, where the internal energy is a small share of the total (above)
    if params.inputs[:mhd_internal_energy]::String != "off"
        SD == NSD_2D() || error(" :mhd_internal_energy is implemented in 2D only.")
        @timeit_debug JEXPRESSO_TIMER "mhd_internal_energy" _mhd_internal_energy_2d!(params, lwb, lsource)
    end

    # rhs! on the device: the element arrays (inviscid + viscous, summed) are gathered, assembled,
    # divided by the mass and scattered there in one go, after the viscous block
    lrgpu = lncm && lsurf_el && rhs_gpu_on(params)
    if lrgpu
    elseif lncm
        @timeit_debug JEXPRESSO_TIMER "DSS_rhs" _ncm_accum_el!(params.RHS, params.rhs_el, neqs, _schur_ncmats(params), params)
    else
    # CG hanging-node gather. Under DiscGal the hanging faces are coupled by
    # the mortar flux in surface_rhs_el!, so the CG gather/scatter pair must
    # not run on the DG state.
    if inputs[:ladapt] == true && AD != DiscGal()
        DSS_nc_gather_rhs!(params.RHS, SD, QT, params.rhs_el,
                           params.mesh.non_conforming_facets,
                           params.mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                           params.q_el, params.q_el_pro, params.q_ghost_p,
                           params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                           params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost,
                           params.mesh.pgip_local, ngl-1, neqs, params.interp)

    end

    if AD == DiscGal() && params.inputs[:lfv]
        # FV (fv.jl): face-flux balance replaces rhs_el; no volume term
        @timeit_debug JEXPRESSO_TIMER "fv_rhs" fv_surface_rhs!(
            params, params.uaux, params.mesh.connijk, params.qp.qe, params.mesh, time,
            nelem, ngl, neqs, CL, params.SOL_VARS_TYPE, params.inputs[:numerical_flux], SD)
    elseif AD == DiscGal()
        @timeit_debug JEXPRESSO_TIMER "surface_rhs" surface_rhs_el!(
            params, params.uaux, params.mesh.connijk, params.qp.qe, params.mesh, time,
            nelem, ngl, neqs, CL, params.SOL_VARS_TYPE, params.inputs[:numerical_flux], SD)
    end
    
    @timeit_debug JEXPRESSO_TIMER "DSS_rhs" DSS_rhs!(params.RHS, params.rhs_el, params.mesh.connijk, nelem, ngl, neqs, SD, AD)
    end

    #-----------------------------------------------------------------------------------
    # DynSGS: the step-cadenced BDF2 history.
    #
    # params.qp.qnm1/qnm2 are advanced on every RK *stage*, so a BDF2 stencil
    # built on them is not an approximation of ∂q/∂t at all. DynSGS keeps its
    # own pair and advances it exactly once per time step. `time` sweeps
    # t + cᵢΔt within a step, so the >= 0.999Δt test fires on the FIRST stage
    # of each step regardless of the tableau.
    #
    # THE ROLL ITSELF IS AT THE END OF THE VISCOUS BLOCK, NOT HERE, AND THAT
    # ORDER IS THE WHOLE POINT. It used to be here, i.e. BEFORE
    # compute_dsgs_viscosity! read the buffers, and it writes `uaux` into
    # dsgs_qnm2 -- so the call site, which passes (q, q1, q2) =
    # (uaux, dsgs_qnm2, dsgs_qnm1), was handed q1 IDENTICAL TO q. The BDF2
    # stencil then collapsed:
    #
    #     3q - 4q1 + q2  ->  3qⁿ - 4qⁿ + qⁿ⁻¹  =  -(qⁿ - qⁿ⁻¹)
    #
    # i.e. minus HALF the first-order backward difference, so
    #
    #     R = |-½ ∂q/∂t - ∂q/∂t| = 1.5 |∂q/∂t|
    #
    # and the "residual" was the physical TENDENCY, not the residual. That is
    # not a small error: the entire premise of the model is that R vanishes for
    # a solution that satisfies the PDE, and this version cannot vanish for any
    # solution that is moving. It is what made the coefficient O(10³-10⁴) m²/s
    # on a rising bubble whose physical eddy viscosity is O(10²) -- the
    # "cold-start spike" recorded in DSGS.md -- and, once the 3D path started
    # normalising on the perturbation rather than the hydrostatic background
    # (50x smaller denominators on this problem), it pinned μ at the
    # C₂Δ(|v|+c) cap and killed CompEuler/rtb3d_dsgs in its first step.
    #
    # Rolling AFTER the read leaves dsgs_qnm2 = qⁿ⁻¹ and dsgs_qnm1 = qⁿ⁻² while
    # uaux = qⁿ, which is the stencil the model asks for.
    #
    # ldsgs_step also gates the COMPUTATION of the coefficient (viscous_rhs_el!
    # reads params.dsgs_fresh), for the same consistency reason: `uaux` equals
    # qⁿ only on the first stage. On stages 2..N it is the stage state, and
    #
    #     3q_stage - 4qⁿ⁻¹ + qⁿ⁻²  =  2Δt·∂q/∂t + 3(q_stage - qⁿ)
    #
    # whose second term is again O(|∂q/∂t|) and swamps the truncation error the
    # sensor exists to measure. So the coefficient is built once per step, on
    # the stage where the three levels are consistent, and held for the rest of
    # the step -- which is also 4-5x less reduction work per step.
    #
    # With :dsgs_bdf_order = k the stencil is BDF-k, whose older states sit in
    # params.dsgs_qhist.
    #
    # The :lvisc test is not redundant. params_setup only allocates the
    # dsgs_qnm* buffers when lvisc is on, so a case that keeps
    # visc_model = DSGS() but sets :lvisc => false -- the natural way to
    # switch the model off for a comparison run -- would otherwise
    # broadcast npoin×neqs into the 1×1 dummies and die with
    # DimensionMismatch on the first RHS call. Keep this condition in step
    # with the allocation condition in params_setup.jl.
    lag   = nothing     # :dsgs_stages (_visc_lag below), whether its step clock covers this call,
    lagc  = false       # and whether this is a stage of the list after the first
    lagre = false
    if params.inputs[:lvisc] == true &&
        (params.VT == DSGS_MHD() || params.VT == DSGS() || params.VT == DSGS_SW())
        lag  = _visc_lag(params)
        lagc = lag !== nothing && _visc_lag_clock(lag, time, _dt_now(params))::Bool
        (lag !== nothing && !lagc) && _visc_lag_lost(lag, time, _dt_now(params))
        # A new step: `time` has moved a full Δt past the last rotation or, with :dsgs_stages, sits
        # on the step start that the time loop's callback stamped. The first is one stage of every
        # step: the first stage until a step is shortened to land on an output time, some other
        # stage after it. The second is the first stage always, which a coefficient computed once
        # per step needs.
        if (lagc ? _visc_lag_newstep(lag, time, params.dsgs_thist[], _dt_now(params))::Bool :
                   time - params.dsgs_thist[] >= 0.999*_dt_now(params))
            # BDF-k, k > 2 (:dsgs_bdf_order): qⁿ⁻³ … qⁿ⁻ᵏ first, oldest out
            qh = params.dsgs_qhist
            for j = length(qh):-1:2
                qh[j] .= qh[j-1]
            end
            isempty(qh) || (qh[1] .= params.dsgs_qnm2)
            params.dsgs_qnm2 .= params.dsgs_qnm1
            params.dsgs_qnm1 .= params.dsgs_qn
            params.dsgs_qn   .= params.uaux
            params.dsgs_thist[] = time
            params.dsgs_nhist[] += 1
        end
        # Stage-consistent time-derivative stencil for the residual (see
        # _dsgs_stencil): the weights depend on the stage time τ = t − tⁿ.
        τ = time - params.dsgs_thist[]
        h = _dt_now(params)
        # :dsgs_freeze_stage (SGS.jl, _DSGS_FROZEN; see below): at a stage
        # after tⁿ the coefficient of the step is kept, once the history holds
        # the k+1 distinct states BDF-k needs (3 for BDF2, as it always was).
        frozen = get(params.inputs, :dsgs_freeze_stage, false) &&
                 params.dsgs_nhist[] >= params.dsgs_bdf_order + 1 && τ > 1.0e-8*h
        if params.dsgs_nhist[] < _dsgs_hold_steps(params)
            # (a warm-up that ran past the hold and restored nhist can leave
            # the BDF-k stencil switched on: off again for the hold)
            params.dsgs_hcomb_on[] = false
            # The history is still seeded from the initial condition, so the
            # BDF2 is not a time derivative yet: 0 on the first step, 1.5·∂ₜq
            # on the second. Left alone it makes the residual the WHOLE flux
            # divergence on step one — the sensor then reads a smooth, fully
            # resolved initial condition as unresolved everywhere and puts ν
            # on its cap (measured on the smooth vortex: ν = the cap exactly
            # at the first call, on a solution the same scheme integrates to
            # seven digits without it). Zero weights, and a residual RHS held
            # at zero in _dsgs_residual_rhs!, make R ≡ 0 for those two steps,
            # so ν is the background floor and nothing else.
            params.dsgs_stage[] = false
            params.dsgs_wt[]    = (0.0, 0.0, 0.0)
        elseif params.dsgs_legacy[]
            # the sensor of the runs before Sep 2026 (see _dsgs_residual_rhs!):
            # BDF2 on (q_stage, qⁿ, qⁿ⁻¹) at every stage, which is ∂ₜq only at
            # τ = Δt (−∂ₜq/2 at τ = 0), against the assembled RHS
            params.dsgs_stage[] = true
            params.dsgs_wt[]    = (1.5/h, -2.0/h, 0.5/h)
        elseif params.dsgs_bdf_order != 2
            # BDF-k (:dsgs_bdf_order). At a frozen stage the coefficient is
            # not recomputed, so neither is the stencil: what tⁿ left is kept.
            frozen || _dsgs_bdf_combine!(params, τ, h)
        elseif τ <= 1.0e-8*h
            params.dsgs_stage[] = false
            params.dsgs_wt[]    = (1.5/h, -2.0/h, 0.5/h)
        else
            params.dsgs_stage[] = true
            params.dsgs_wt[]    = ((2τ + h)/(τ*(τ + h)), -(τ + h)/(τ*h), τ/(h*(τ + h)))
        end
        # :dsgs_freeze_stage (SGS.jl, _DSGS_FROZEN): compute the coefficient
        # only at the stage that sits on tⁿ and hold it for the rest of the
        # step. The stage-consistent stencil above is second order in the
        # values it is given, but at τ > 0 one of them is an RK internal
        # stage, whose own error is O(Δt) — so the residual, and with it ν,
        # stalls at O(Δt) however well resolved the solution is. At τ = 0 the
        # three values are step-level states and the residual is the BDF2
        # truncation error, O(Δt²) — O(Δtᵏ) with :dsgs_bdf_order = k.
        _DSGS_FROZEN[] = frozen
        # :dsgs_stages: count the stage; at a listed stage after the first the operators are applied
        # again with the coefficient of the step (frozen), and the sensor is not evaluated
        lagre = lagc && _visc_lag_stage!(lag, time, params.dsgs_thist[], _dt_now(params))::Bool
        lagre && (_DSGS_FROZEN[] = true)
        _DSGS_HELD[] = lagre
    end
    # Spin-up ramp, off unless the deck asks (:dsgs_ramp_steps). See
    # DSGS_RAMP_STEPS in SGS.jl for why an ABL wants it and a shock does not.
    DSGS_RAMP[] = dsgs_ramp_factor(time, params.tspan[1], params.Δt,
                                   DSGS_RAMP_STEPS[])

    #-----------------------------------------------------------------------------------
    # Viscous rhs:
    #-----------------------------------------------------------------------------------
    if (params.inputs[:lvisc] == true) && lagc && !lagre && _visc_lag_held(lag, time, params.dsgs_thist[], _dt_now(params))::Bool
        # :dsgs_stages, a stage that is not listed: the viscous right-hand side of the last listed
        # stage, with the energy slot's work term taken again on this stage's state
        @timeit_debug JEXPRESSO_TIMER "visc_held" _visc_lag_apply!(params.RHS, lag, params.uaux, Int(npoin), Int(neqs))
    elseif (params.inputs[:lvisc] == true)

        lvgpu = lrgpu && rhs_gpu_visc_on(params)
        if lvgpu
            # on the device, added to its element arrays (rhs_device.jl)
            @timeit_debug JEXPRESSO_TIMER "viscous_rhs_el" _gpu_rhs_viscous_checked!(u, params)
        else
        @timeit_debug JEXPRESSO_TIMER "resetRHS_visc" resetRHSToZero_viscous!(params, SD)
        
        @timeit_debug JEXPRESSO_TIMER "viscous_rhs_el" viscous_rhs_el!(u, params, params.mesh.connijk, params.qp.qe, SD)
        end
        
        if lvgpu
        elseif lrgpu
            params.rhs_el .+= params.rhs_diff_el      # the assembly is linear: one device assembly for both
        elseif lncm
            @timeit_debug JEXPRESSO_TIMER "DSS_rhs_visc" _ncm_accum_el!(params.RHS_visc, params.rhs_diff_el, neqs,
                                                                       _schur_ncmats(params), params)
        else
        if inputs[:ladapt] == true && AD != DiscGal()
            DSS_nc_gather_rhs!(params.RHS_visc, SD, QT, params.rhs_diff_el,
                               params.mesh.non_conforming_facets,
                               params.mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                               params.q_el, params.q_el_pro, params.q_ghost_p,
                               params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                               params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost,
                               params.mesh.pgip_local, ngl-1, neqs, params.interp)
        end
        
        @timeit_debug JEXPRESSO_TIMER "DSS_rhs_visc" DSS_rhs!(params.RHS_visc, params.rhs_diff_el, params.mesh.connijk, nelem, ngl, neqs, SD, AD)
        end
        lrgpu || (params.RHS[:,:] .= @view(params.RHS[:,:]) .+ @view(params.RHS_visc[:,:]))
        lagc && _visc_lag_store!(lag, params.RHS_visc, params.uaux, Int(npoin), params.dsgs_thist[],
                                 params.VT == DSGS_MHD() && dsgs_thermal_energy[])

        # JEXPRESSO_DSGS_MONITOR=1 -- one line per step with what the model
        # actually produced. The deck headers tell people to check whether μ is
        # pinned at the C₂Δ(‖v‖+c) cap, and without this the only way to see
        # that is to open the VTU and eyeball a piecewise-constant field.
        # Sample at τ = 0, when the three stencil values are step-level states.
        (time - params.dsgs_thist[] <= 1.0e-8*params.Δt) && dsgs_monitor(params, Float64(time))
    end
    # with the face integrals on the element nodes (lsurf_el) they were added before the gather and the DSS
    lsurf_el || @timeit_debug JEXPRESSO_TIMER "BC_neumann" apply_boundary_conditions_neumann!(u, params.uaux, time, params.qp.qe,
                                       params.mesh.coords,
                                       params.metrics.nx, params.metrics.ny, params.metrics.nz,
                                       params.mesh.npoin, params.mesh.npoin_linear,
                                       params.mesh.poin_in_bdy_edge, params.mesh.poin_in_bdy_face,
                                       params.mesh.nedges_bdy, params.mesh.nfaces_bdy, params.mesh.ngl,
                                       params.mesh.ngr, params.mesh.nelem_semi_inf, params.basis.ψ, params.basis.dψ,
                                       xmax, ymax, zmax, xmin, ymin, zmin, params.RHS, params.rhs_el, params.ubdy,
                                       params.mesh.connijk_lag, params.mesh.bdy_edge_in_elem, 
                                       params.mesh.bdy_edge_type, params.mesh.bdy_face_in_elem, params.mesh.bdy_face_type,
                                       params.mesh.connijk, params.metrics.Jef, params.S_face, 
                                       params.S_flux, params.F_surf, params.M_surf_inv, params.M_edge_inv, params.Minv,
                                       params.WM.τ_f, params.WM.wθ, params.WM.wqv,
                                       params.mp.Tabs, params.mp.qn,
                                       params.ω, neqs, params.inputs, AD, SD) 

    # Semi-infinite (Laguerre) elements: their element contributions are added to
    # the same locally assembled RHS as the finite elements, so the global DSS,
    # the boundary constraints and the mass division below act on the complete
    # tendency. (Adding them after the constraints undid the constraint at every
    # node shared with a Laguerre element.)
    if params.laguerre
        @timeit_debug JEXPRESSO_TIMER "build_rhs_laguerre" build_rhs_laguerre!(@view(params.RHS_lag[:,:]), u, params, time)
        params.RHS .+= params.RHS_lag
    end

    if lrgpu
        if _is_cuda_array(RHS)
            @timeit_debug JEXPRESSO_TIMER "DSS_global_RHS" _gpu_rhs_assemble_checked!(RHS, params.rhs_el, neqs, params)
        else
            @timeit_debug JEXPRESSO_TIMER "DSS_global_RHS" _gpu_rhs_assemble_checked!(params.RHS, params.rhs_el, neqs, params)
        end
    else
        @timeit_debug JEXPRESSO_TIMER "DSS_global_RHS" DSS_global_RHS!(@view(params.RHS[:,:]), params.g_dss_cache, params.neqs)
        params.bc_cons === nothing || apply_bc_constraints_rhs!(params.RHS, params.bc_cons)
    end
    
    #if (rem(time, Δt) == 0 && time > 0.0)
    if (time > 0.0)
        params.qp.qnm1 .= params.qp.qnm2
        params.qp.qnm2 .= params.uaux
    end
    
    lrgpu && return nothing                       # divided by the mass and scattered on the device
    for ieq=1:neqs
        divide_by_mass_matrix!(@view(params.RHS[:,ieq]), params.vaux, params.Minv, neqs, npoin, AD)
        if lncm
            _ncm_scatter!(@view(params.RHS[:,ieq]), _schur_ncmats(params), params)
        elseif inputs[:ladapt] == true && AD != DiscGal() && SD != NSD_3D()   # CG hanging-node scatter (see the gather above)
            DSS_nc_scatter_rhs!(@view(params.RHS[:,ieq]), SD, QT,
                                params.mesh.non_conforming_facets,
                                params.mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                params.q_el, params.q_el_pro, params.q_ghost_c,
                                params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPp_list_cg,
                                params.mesh.gip2ip, params.mesh.cgip_local, ngl-1, params.interp)
        end
    end
    if !lncm && inputs[:ladapt] == true && AD != DiscGal() && SD == NSD_3D()
        # all equations in one ghost exchange
        DSS_nc_scatter_rhs_cols!(@view(params.RHS[:,1:neqs]), SD, QT,
                                 params.mesh.non_conforming_facets,
                                 params.mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                 params.q_el_pro,
                                 params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPp_list_cg,
                                 params.mesh.gip2ip, params.mesh.cgip_local, ngl-1, params.interp)
    end
end
# end

# ================================================================================
# :dsgs_stages — the RK stages at which the DynSGS block is evaluated.
#
# By default the viscous right-hand side of a DynSGS model (sensor, coefficient, diffusion
# operator, curl-form resistivity, energy slot) is computed at every stage. It is two thirds of a
# stage of a DynSGS-MHD run (problems/MHD/fluxEmergenceLeake2010, REF 4: 229 of 344 ms).
# :dsgs_stages => (1, 5), a list of stage numbers that starts with 1, computes
#   *  the sensor and the coefficient at the first stage of the step only, at tⁿ;
#   *  the operators at the listed stages, on the stage's state, with that coefficient;
#   *  nothing at the other stages: the right-hand side of the last listed stage is held.
# The DynSGS is a regularization: first-order accuracy in time of ITS term costs nothing that its
# coefficient does not already cost.
#
# What is held is the rank-local assembled RHS_visc, added to RHS before the global assembly as
# it always was. The energy slot of the energy-consistent DynSGS-MHD (:dsgs_thermal_energy,
# SGS.jl) is the exception. Of its three parts — the diffusion of the internal energy, the heat Q
# and the work
#     W = u·R_ρu − ½|u|²R_ρ + B·R_B + ψR_ψ
# that the other slots' terms do on the kinetic, magnetic and ψ energies — the first two are held
# and W is taken again at every stage from the held rates R and the stage's own u, B, ψ. W is a
# nodal product (u, B, ψ are nodal), so this costs a loop over the nodes and is exact: at every
# stage the pressure sees nothing of the momentum and field diffusion, as it does when the block
# is recomputed. With W held too it would see (u − uⁿ)·R, which is not small against p at low β.
#
# Stability (linear, degree-4 elements in 2D, CarpenterKennedy2N54; the viscous number is
# μΔt/Δx² on the smallest gap between two nodes). Every stage: 0.42 up to a fast CFL number of
# 1.2, 0.2 at 1.4. (1,): the diffusion is integrated by forward Euler, 0.18 (0.15 at CFL 1, 0.13
# at 1.4). (1, 5): the amplification factor of the diffusion is 1 + z + b₅c₅z², b₅c₅ = 0.147,
# close to the two-stage Chebyshev polynomial 1 + z + z²/8, and stable on the real axis to
# |z| = 6.8 where the scheme itself reaches 4.7: 0.6 at every fast CFL number up to 1.6. Of the
# pairs, (1, 5) is the widest ((1, 2): 0.59 to CFL 0.5, 0.27 at 1; (1, 3): 0.37; (1, 4): 0.23).
# :dsgs_stab_cap must be set below these numbers.
#
# The sensor. The "legacy" sensor reads |R| = 1.5(1 − cᵢ)|∂ₜq| at stage i: 1.5|∂ₜq| at the first
# stage, Σbᵢ·1.5(1 − cᵢ) = 0.75|∂ₜq| in the stage mean of any scheme of order ≥ 2 (Σbᵢcᵢ = ½).
# The same coefficient needs :dsgs_C1 halved (the "residual" sensor, a residual at tⁿ, does not).
# That is the leading order: R = −1.5(1 − cᵢ)∂ₜq + V with V the viscous tendency, which weighs
# more at the later stages, so where the DynSGS is at work the five-stage mean is nearer 0.9
# (problems/MHD/fluxEmergenceLeake2010/README.md: 0.6 C_1 reproduces the five-stage run best).
#
# The step clock. "The first stage of a step" cannot be read off `time` alone: the time loop
# shortens a step to land on an output time, and the grid of the steps after it is shifted. The
# time loop therefore stamps every step start (_visc_lag_step!, a callback added when the option
# is on), and the DynSGS history is rotated there too. Where no stamp covers `time` — the
# precompile warm-up, which runs without callbacks — the block is computed at every stage.
# ================================================================================
mutable struct ViscLag{TT}
    owner::Any            # the params.RHS_visc it belongs to
    R::Matrix{TT}         # the held right-hand side (energy slot without the work term)
    stages::Vector{Int}   # :dsgs_stages
    k::Int                # the stage of the step in progress
    tstep::Float64        # start of the step in progress, stamped by the time loop (NaN: none)
    theld::Float64        # start of the step R belongs to (NaN: none)
    lwork::Bool           # the energy slot's work term is taken at every stage
end
const _VISC_LAG = Ref{Any}(nothing)

function _visc_lag(params)
    st = get(params.inputs, :dsgs_stages, nothing)
    st === nothing && return nothing
    c = _VISC_LAG[]
    (c !== nothing && c.owner === params.RHS_visc) && return c
    (params.VT == DSGS_MHD() && params.SD == NSD_2D()) ||
        error(" :dsgs_stages is implemented for the 2D DSGS_MHD model only.")
    params.RHS_visc isa Matrix ||
        error(" :dsgs_stages is implemented for the CPU backend only.")
    get(params.inputs, :ladapt, false) == true &&
        error(" :dsgs_stages is not implemented with mesh adaptation (:ladapt).")
    stages = try collect(Int, st) catch; Int[] end
    (!isempty(stages) && stages[1] == 1 && all(diff(stages) .> 0)) ||
        error(" :dsgs_stages must be a list of increasing stage numbers that starts with 1, e.g. (1, 5) (got ", st, ").")
    c = ViscLag(params.RHS_visc, zeros(eltype(params.RHS_visc), size(params.RHS_visc)), stages, 0, NaN, NaN, false)
    _VISC_LAG[] = c
    return c
end

# The time loop's callback (TimeIntegrators.jl): a step starts at t.
function _visc_lag_step!(params, t)
    get(params.inputs, :lvisc, false) == true || return nothing
    c = _visc_lag(params)
    c === nothing || (c.tstep = Float64(t))
    return nothing
end

# `time` is a stage of the step that was stamped (c_i ∈ [0, 1], and a step is never longer than Δt)
_visc_lag_clock(c::ViscLag, time, Δt) = (time - c.tstep >= -1.0e-9*Δt) && (time - c.tstep <= 1.0001*Δt)
# ... its first stage, with the DynSGS history not yet rotated there
_visc_lag_newstep(c::ViscLag, time, thist, Δt) = (time - c.tstep <= 1.0e-9*Δt) && abs(time - thist) > 1.0e-9*Δt
# ... a later stage, with a right-hand side of this step in store
_visc_lag_held(c::ViscLag, time, thist, Δt) = (time - c.tstep > 1.0e-9*Δt) && c.theld == thist

# A call past the stamped step (not before it: a new solve starts there), after the time loop has
# begun to stamp: the block is computed at every stage, with the coefficient of the stage list.
# Said once.
const _VISC_LAG_WARNED = Ref{Bool}(false)
function _visc_lag_lost(c::ViscLag, time, Δt)
    (isnan(c.tstep) || time - c.tstep <= 1.0001*Δt || _VISC_LAG_WARNED[]) && return nothing
    _VISC_LAG_WARNED[] = true
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 &&
        @warn " :dsgs_stages: right-hand side called at t = $(time), outside the step the time loop stamped (from t = $(c.tstep)); the DynSGS block is computed at every stage there."
    return nothing
end

# Count the stage (one right-hand side call per stage); true at a listed stage after the first.
function _visc_lag_stage!(c::ViscLag, time, thist, Δt)
    if time - c.tstep <= 1.0e-9*Δt
        c.k = 1
        return false
    end
    c.k += 1
    return c.theld == thist && (c.k in c.stages)
end

@inline function _visc_lag_work(R::AbstractMatrix{TT}, q::AbstractMatrix, ip::Int) where {TT}
    ρ = q[ip,1]; u = q[ip,2]/ρ; v = q[ip,3]/ρ; w = q[ip,5]/ρ
    return u*R[ip,2] + v*R[ip,3] + w*R[ip,5] - TT(0.5)*(u*u + v*v + w*w)*R[ip,1] +
           q[ip,6]*R[ip,6] + q[ip,7]*R[ip,7] + q[ip,8]*R[ip,8] + q[ip,9]*R[ip,9]
end

function _visc_lag_store!(c::ViscLag{TT}, RHS_visc::AbstractMatrix, q::AbstractMatrix, npoin::Int, thist, lwork::Bool) where {TT}
    R = c.R
    copyto!(R, RHS_visc)
    c.lwork = lwork && size(R, 2) >= 9
    if c.lwork
        @inbounds for ip = 1:npoin
            R[ip,4] -= _visc_lag_work(R, q, ip)      # the energy slot without the work term
        end
    end
    c.theld = Float64(thist)
    return nothing
end

function _visc_lag_apply!(RHS::AbstractMatrix, c::ViscLag{TT}, q::AbstractMatrix, npoin::Int, neqs::Int) where {TT}
    R = c.R
    @inbounds for ieq = 1:neqs
        @simd for ip = 1:npoin
            RHS[ip,ieq] += R[ip,ieq]
        end
    end
    if c.lwork
        @inbounds for ip = 1:npoin
            RHS[ip,4] += _visc_lag_work(R, q, ip)    # ... and the work of the held rates on this stage's state
        end
    end
    return nothing
end

function inviscid_rhs_el!(u, params,
                          connijk::Array{Int64,4},
                          qe::Matrix{Float64},
                          coords, lsource, S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec, SD::NSD_1D)
    
    @timeit_debug JEXPRESSO_TIMER "u2uaux" u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)

    ngl::Int   = params.mesh.ngl
    npoin::Int = params.mesh.npoin
    nelem::Int = params.mesh.nelem
    neqs::Int  = params.neqs

    xmin = params.xmin; xmax = params.xmax; ymax = params.ymax

    for iel=1:nelem   
        for i=1:ngl
            ip = connijk[iel,i,1]
            
            user_primitives!(@view(params.uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(params.uprimitive[i,:]),
                             params.SOL_VARS_TYPE)

            user_flux!(@view(params.F[i,:]),
                       @view(params.G[i,:]), SD,
                       @view(params.uaux[ip,:]),
                       @view(qe[ip,:]),
                       params.mesh,
                       params.CL, params.SOL_VARS_TYPE;
                       neqs=params.neqs, ip=ip)
            
            if lsource
                user_source!(@view(params.S[i,:]),
                             @view(params.uaux[ip,:]),
                             @view(qe[ip,:]),
                             params.mesh.npoin, params.CL, params.SOL_VARS_TYPE;
                             neqs=params.neqs, x=coords[1, ip], y=0.0, xmax=xmax,xmin=xmin)
            end
        end

        _expansion_inviscid!(u, params.neqs, ngl,
                             params.basis.dψ, params.ω,
                             params.F, params.S,
                             params.metrics.Je,
                             params.rhs_el,
                             iel, params.CL, params.QT, SD, params.AD)
        
    end
end

function inviscid_rhs_el!(u, params,
                          connijk::Array{Int64,4},
                          qe::Matrix{Float64},
                          coords,
                          lsource, S_micro_vec, qn_vec, flux_lw_vec,
                          flux_sw_vec, SD::NSD_2D)
    # NOTE: typed function barrier (_inviscid_rhs_el_2d!) reverted -
    # the wider arg list was tripping LLVM codegen / inference setup on
    # theta builds (compile-time crash, no Julia traceback). The 2D
    # path runs fine with FullSpecialize alone; the barrier's
    # incremental ~10-20% wasn't worth losing theta.
    ngl   = params.mesh.ngl
    nelem = params.mesh.nelem

    xmin = params.xmin; xmax = params.xmax; ymax = params.ymax

    # Flux differencing (M. Artiano,
    # ported from ma/ab_dev): instead of the pointwise flux F,G we
    # precompute per-node auxiliary states (primitive variables plus the
    # log/power terms needed by the non-linear means) in params.fluxaux
    # and assemble the RHS from symmetric two-point volume fluxes in
    # _expansion_inviscid_flux_differencing!.
    flux_differencing = params.inputs[:flux_differencing]::Bool
    fluxaux_floor = params.inputs[:fluxaux_floor]::Float64

    for iel = 1:nelem
        for j = 1:ngl, i=1:ngl

            ip = connijk[iel,i,j]

            if flux_differencing
                user_fluxaux!(@view(params.fluxaux[ip,:]), SD,
                              @view(params.uaux[ip,:]),
                              params.SOL_VARS_TYPE,
                              params.volume_flux, fluxaux_floor)
            else
                user_flux!(@view(params.F[i,j,:]), @view(params.G[i,j,:]), SD,
                           @view(params.uaux[ip,:]),
                           @view(qe[ip,:]),
                           params.mesh,
                           params.CL, params.SOL_VARS_TYPE;
                           neqs=params.neqs, ip=ip)
            end

            if lsource
                user_source!(@view(params.S[i,j,:]),
                             @view(params.uaux[ip,:]),
                             @view(qe[ip,:]),
                             params.mesh.npoin, params.CL, params.SOL_VARS_TYPE;
                             neqs=params.neqs,
                             x=coords[1, ip], y=coords[2, ip], ymax=ymax)

                if (params.inputs[:lmoist])
                    S_micro::Float64 = @inbounds S_micro_vec[ip]
                    flux_lw::Float64 = @inbounds flux_lw_vec[ip]
                    flux_sw::Float64 = @inbounds flux_sw_vec[ip]
                    qn::Float64 = @inbounds qn_vec[ip]
                    add_micro_precip_sources!(@view(params.S[i,j,:]),
                                              @view(params.uaux[ip,:]),
                                              @view(qe[ip,:]),
                                              S_micro, qn, flux_lw, flux_sw, PHYS_CONST,
                                              SD, params.SOL_VARS_TYPE)
                end
            end
        end

        if flux_differencing
            _expansion_inviscid_flux_differencing!(u,
                                     params.neqs, params.mesh.ngl,
                                     params.basis.dψ, params.ω,
                                     params.S,
                                     params.metrics.Je,
                                     params.metrics.dξdx, params.metrics.dξdy,
                                     params.metrics.dηdx, params.metrics.dηdy,
                                     params.rhs_el, iel,
                                     params.fluxaux, connijk,
                                     params.volume_flux,
                                     params.CL, params.QT, SD, params.AD)
        else
            _expansion_inviscid!(u,
                                 params.neqs, params.mesh.ngl,
                                 params.basis.dψ, params.ω,
                                 params.F, params.G, params.S,
                                 params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.rhs_el, iel, params.CL, params.QT, SD, params.AD)
        end

    end
end

function inviscid_rhs_el!(u, params,
                          connijk::Array{Int64,4},
                          qe::Matrix{Float64},
                          coords, lsource, S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec,
                          SD::NSD_3D)

    @timeit_debug JEXPRESSO_TIMER "u2uaux" u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)

    # Typed function barrier (paired with FullSpecialize at the
    # ODEProblem construction site in TimeIntegrators.jl): pull every
    # params.* field out into concretely-typed positional arguments so
    # the hot per-element loop in _inviscid_rhs_el_3d! compiles
    # specialized and non-allocating. Without this barrier the inner
    # loop dereferences `params.F`, `params.G`, etc. directly, which
    # boxes when FullSpecialize ISN'T active and forces extra dispatch
    # work even when it is.
    _inviscid_rhs_el_3d!(u, params.uaux, qe,
                         params.F, params.G, params.H, params.S,
                         params.basis.dψ, params.ω, params.metrics.Je,
                         params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                         params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                         params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                         params.rhs_el, connijk, coords,
                         Int64(params.mesh.ngl), Int64(params.mesh.nelem),
                         Int64(params.neqs), Int64(params.mesh.npoin),
                         params.CL, params.QT, SD, params.AD, params.SOL_VARS_TYPE,
                         params.mesh, params.LST,
                         lsource, params.inputs[:lmoist]::Bool, params.inputs[:LST]::Bool,
                         S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec,
                         params.mesh.connijk, params.mesh.poin_in_bdy_face,
                         params.mesh.elem_to_face, params.mesh.bdy_face_type,
                         Float64(params.xmin), Float64(params.xmax), Float64(params.zmax),
                         params.inputs[:flux_differencing]::Bool, params.fluxaux, params.volume_flux,
                         params.inputs[:fluxaux_floor]::Float64)
end

function _inviscid_rhs_el_3d!(u, uaux, qe,
                              F, G, H, S,
                              dψ, ω, Je,
                              dξdx, dξdy, dξdz,
                              dηdx, dηdy, dηdz,
                              dζdx, dζdy, dζdz,
                              rhs_el, connijk, coords,
                              ngl, nelem, neqs, npoin,
                              CL, QT, SD, AD, SOL_VARS_TYPE,
                              mesh, LST,
                              lsource, lmoist, lLST,
                              S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec,
                              connijk_mesh, poin_in_bdy_face,
                              elem_to_face, bdy_face_type,
                              xmin, xmax, zmax,
                              flux_differencing, fluxaux, volume_flux, fluxaux_floor)
    for iel = 1:nelem
        for k = 1:ngl, j = 1:ngl, i=1:ngl

            ip = connijk[iel,i,j,k]

            if flux_differencing
                user_fluxaux!(@view(fluxaux[ip,:]), SD,
                              @view(uaux[ip,:]),
                              SOL_VARS_TYPE, volume_flux, fluxaux_floor)
            else
                user_flux!(@view(F[i,j,k,:]),
                           @view(G[i,j,k,:]),
                           @view(H[i,j,k,:]),
                           @view(uaux[ip,:]),
                           @view(qe[ip,:]),
                           mesh,
                           CL, SOL_VARS_TYPE;
                           neqs=neqs, ip=ip)
            end

            if lsource
                user_source!(@view(S[i,j,k,:]),
                             @view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             npoin,
                             CL, SOL_VARS_TYPE;
                             neqs=neqs,
                             x=coords[1, ip], y=coords[2, ip], z=coords[3, ip],
                             xmax=xmax, xmin=xmin, zmax=zmax)

                if (lmoist)
                    S_micro::Float64 = @inbounds S_micro_vec[ip]
                    flux_lw::Float64 = @inbounds flux_lw_vec[ip]
                    flux_sw::Float64 = @inbounds flux_sw_vec[ip]
                    qn::Float64 = @inbounds qn_vec[ip]
                    add_micro_precip_sources!(@view(S[i,j,k,:]),
                                              @view(uaux[ip,:]),
                                              @view(qe[ip,:]),
                                              S_micro, qn, flux_lw, flux_sw, PHYS_CONST,
                                              SD, SOL_VARS_TYPE)
                    if (lLST)
                        large_scale_source!(@view(uaux[ip,:]),
                                            @view(qe[ip,:]),
                                            @view(S[i,j,k,:]),
                                            LST.Rad_cool[ip],
                                            LST.T_adv[ip],
                                            LST.q_adv[ip],
                                            SOL_VARS_TYPE)
                    end
                end
            end
        end

        if flux_differencing
            _expansion_inviscid_flux_differencing!(u, neqs, ngl, dψ, ω,
                                     S, Je,
                                     dξdx, dξdy, dξdz,
                                     dηdx, dηdy, dηdz,
                                     dζdx, dζdy, dζdz,
                                     rhs_el, iel,
                                     fluxaux, connijk,
                                     volume_flux,
                                     CL, QT, SD, AD)
        else
            _expansion_inviscid!(u,
                                 neqs, ngl,
                                 dψ, ω,
                                 F, G, H, S,
                                 Je,
                                 dξdx, dξdy, dξdz,
                                 dηdx, dηdy, dηdz,
                                 dζdx, dζdy, dζdz,
                                 rhs_el, iel,
                                 connijk_mesh,
                                 coords,
                                 poin_in_bdy_face,
                                 elem_to_face,
                                 bdy_face_type,
                                 CL, QT, SD, AD)
        end
    end
end




#
# TYPED FUNCTION BARRIER for the 1D viscous element loop.
#
# `params` is a very large NamedTuple and is inferred ::Any inside
# viscous_rhs_el!, so every params.<field> read in this loop was a dynamic
# lookup and the call to _expansion_visc! could not be resolved at compile
# time. A dynamically dispatched call has to BOX EVERY ARGUMENT, including the
# scalar viscosity -- which is why Float64 was the most-allocated type in the
# sod1d profile, and why declaring the scalar ::Float64 at the call site changed
# nothing: the box is created by the call, not by the read.
#
# Passing the values positionally into this single-method function lets Julia
# specialise on their concrete runtime types, so the dispatch inside becomes
# static and the boxing disappears. Same trick as the shell kernels in
# sphere_rhs.jl.
#
function _visc_el_loop_1d!(rhs_diffxi_el, uprimitive, mu_dsgs, visc_coeff,
                           omega, ngl::Int, dpsi, Je, dxidx, inputs, rhs_el,
                           nelem::Int, neqs::Int, connijk, uaux, qe, SVT,
                           QT, VT, AD, SD, ldsgs::Bool; μ_pnode=nothing, μloc=nothing)

    # Nodal DynSGS (μ_pnode given): the element's coefficient is the vector
    # of its nodes' values, gathered into the preallocated μloc (ngl × neqs,
    # params.dsgs_μloc) and interpolated by _expansion_visc!.

    for iel = 1:nelem

        for i = 1:ngl
            ip = connijk[iel,i]
            user_primitives!(@view(uaux[ip,:]), @view(qe[ip,:]),
                             @view(uprimitive[i,:]), SVT)
        end

        if ldsgs && μ_pnode !== nothing
            for ieq = 1:neqs
                for i = 1:ngl
                    μloc[i, ieq] = μ_pnode[connijk[iel,i], ieq]
                end
                _expansion_visc!(rhs_diffxi_el, uprimitive, @view(μloc[:, ieq]),
                                 omega, ngl, dpsi, Je, dxidx, inputs, rhs_el,
                                 iel, ieq, QT, DSGS(), SD, AD)
            end
        elseif ldsgs
            for ieq = 1:neqs
                _expansion_visc!(rhs_diffxi_el, uprimitive, mu_dsgs[iel, ieq],
                                 omega, ngl, dpsi, Je, dxidx, inputs, rhs_el,
                                 iel, ieq, QT, DSGS(), SD, AD)
            end
        else
            for ieq = 1:neqs
                _expansion_visc!(rhs_diffxi_el, uprimitive, visc_coeff,
                                 omega, ngl, dpsi, Je, dxidx, inputs, rhs_el,
                                 iel, ieq, QT, VT, SD, AD)
            end
        end
    end
    return nothing
end

function viscous_rhs_el!(u, params, connijk::Array{Int64,4}, qe::Matrix{Float64}, SD::NSD_1D)

    nelem::Int = params.mesh.nelem
    ngl::Int   = params.mesh.ngl
    neqs::Int  = params.neqs

    # Marras-style Dynamic SGS: fill the pre-allocated per-element
    # μ_dsgs[1:nelem, 1:neqs] buffer (sized in params_setup.jl) before
    # the visc-expansion loop. Current solution is uaux; the history
    # arrays and the stencil weights come from _dsgs_stencil; qe is the equilibrium / reference
    # state — subtracted inside compute_dsgs_viscosity! so the L∞
    # denominators measure perturbations, not the hydrostatic
    # background.
    if params.VT == DSGS()
        TT = eltype(params.μ_dsgs)
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        dsgs_rhs = _dsgs_residual_rhs!(u, params, SD)
        compute_dsgs_viscosity!(params.μ_dsgs, DSGS(), SD,
                                params.uaux, dsgs_qA, dsgs_qB,
                                params.qp.qe,
                                dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                dsgs_wt,
                                params.mesh.connijk, params.mesh.Δx,
                                Int(nelem), Int(ngl);
                                C1   = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_C1,   1.0)),
                                Cmax = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_Cmax, 0.5)),
                                Cmin = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_Cmin, 0.0)),
                                cutoff = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_cutoff, 0.0)),
                                lglobal_norms = params.dsgs_global_norms)
        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(nelem), Int(ngl), SD)
    end

    # DynSGS for the 1D ideal-MHD system (problems/MHD/brioWu1d): the MHD
    # kernel fills μ_dsgs[1:nelem, 1:neqs] with its own equation of state
    # and fast-speed cap (kernel/physics/SGS.jl, ::DSGS_MHD, ::NSD_1D); the
    # element loop below then applies one scalar Laplacian per slot exactly
    # as for DSGS().
    lnodal_mhd = false
    if params.VT == DSGS_MHD()
        TT = eltype(params.μ_dsgs)
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        dsgs_rhs = _dsgs_residual_rhs!(u, params, SD)
        lnodal_mhd = get(params.inputs, :ldsgs_nodal, false)
        if lnodal_mhd
            # Nodal (Dao & Nazarov) form: ν at every node, a continuous field
            # the element loop interpolates; μ_dsgs gets the element means.
            compute_dsgs_viscosity_nodal!(params.μ_dsgs, params.μ_dsgs_pnode, DSGS_MHD(), SD,
                                          params.uaux, dsgs_qA, dsgs_qB,
                                          dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                          params.dsgs_avg, params.dsgs_denom,
                                          params.dsgs_qmin, params.dsgs_qmax,
                                          params.dsgs_nmin, params.dsgs_nmax, params.dsgs_hnod,
                                          params.dsgs_Rnod, params.dsgs_mnod,
                                          dsgs_wt,
                                          params.mesh.connijk, params.mesh.Δx,
                                          TT(get(params.inputs, :dsgs_gamma, 5.0/3.0)),
                                          TT(get(params.inputs, :dsgs_Prt,   0.7)),
                                          TT(get(params.inputs, :dsgs_C1,    1.0)),
                                          TT(get(params.inputs, :dsgs_Cmax,    0.5)),
                                          TT(get(params.inputs, :dsgs_Cl,    0.0)),
                                          get_mpi_comm(),
                                          Int(nelem), Int(ngl), Int(params.mesh.npoin);
                                          lglobal_norms = params.dsgs_global_norms,
                                          lconserved    = get(params.inputs, :dsgs_conserved, false),
                                          Cmin            = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                          cutoff          = TT(get(params.inputs, :dsgs_cutoff, 0.0)),
                                          lnazarov_energy = get(params.inputs, :dsgs_nazarov_energy, false))
        else
            compute_dsgs_viscosity!(params.μ_dsgs, DSGS_MHD(), SD,
                                    params.uaux, dsgs_qA, dsgs_qB,
                                    dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                    params.dsgs_avg, params.dsgs_denom,
                                    params.dsgs_avg_e, params.dsgs_den_e,
                                    dsgs_wt,
                                    params.mesh.connijk, params.mesh.Δx,
                                    TT(get(params.inputs, :dsgs_gamma, 5.0/3.0)),
                                    TT(get(params.inputs, :dsgs_Prt,   0.7)),
                                    TT(get(params.inputs, :dsgs_C1,    1.0)),
                                    TT(get(params.inputs, :dsgs_Cmax,    0.5)),
                                    get_mpi_comm(),
                                    Int(nelem), Int(ngl);
                                    lglobal_norms = params.dsgs_global_norms,
                                    llocal_norms  = params.dsgs_local_norms,
                                    local_rel     = TT(get(params.inputs, :dsgs_local_rel, 1.0)),
                                    lnodal_rho    = get(params.inputs, :dsgs_nodal_rho, false),
                                    lconserved    = get(params.inputs, :dsgs_conserved, false),
                                    Cmin            = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                    cutoff          = TT(get(params.inputs, :dsgs_cutoff, 0.0)),
                                    lnazarov_energy = get(params.inputs, :dsgs_nazarov_energy, false),
                                    lfast_floors    = get(params.inputs, :dsgs_fast_floors, false)::Bool,
                                    lthermal        = get(params.inputs, :dsgs_thermal_residual, false)::Bool)
            broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                     params.mesh.connijk,
                                     Int(nelem), Int(ngl), SD)
        end
    end

    _visc_el_loop_1d!(params.rhs_diffξ_el, params.uprimitive,
                      params.μ_dsgs, params.visc_coeff,
                      params.ω, ngl, params.basis.dψ,
                      params.metrics.Je, params.metrics.dξdx,
                      params.inputs, params.rhs_el,
                      nelem, neqs, connijk, params.uaux, qe,
                      params.SOL_VARS_TYPE, params.QT, params.VT, params.AD, SD,
                      params.VT == DSGS() || params.VT == DSGS_MHD();
                      μ_pnode = lnodal_mhd ? params.μ_dsgs_pnode : nothing,
                      μloc    = params.dsgs_μloc)

    params.rhs_diff_el .= @views (params.rhs_diffξ_el)

end

function viscous_rhs_el!(u, params, connijk::Array{Int64,4}, qe::Matrix{Float64}, SD::NSD_2D)
    # Entropy-stable Navier-Stokes parabolic path (M. Artiano, ported
    # from ma/ab_dev): instead of the per-equation Laplacian of
    # _expansion_visc!, assemble the full viscous flux (deviatoric
    # stress tensor + heat flux, via the problem-side flux_parabolic)
    # for all equations at once from the gradients of the primitive
    # variables (rho, u, v, T). Only valid for the 4-equation
    # total-energy formulation (SOL_VARS_TYPE = TOTAL()); potential
    # temperature is not supported by flux_parabolic yet.
    if params.inputs[:entropy_variables]::Bool
        _viscous_rhs_el_2d_navierstokes!(params.uaux, qe, params.uprimitive,
                            params.rhs_diffξ_el, params.rhs_diffη_el,
                            params.rhs_diff_el, params.visc_coeff, params.ω,
                            Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                            params.metrics.dξdx, params.metrics.dξdy,
                            params.metrics.dηdx, params.metrics.dηdy,
                            params.inputs, params.rhs_el,
                            Int64(params.mesh.nelem), Int64(params.neqs),
                            connijk, Float64(params.mesh.Δeffective_l),
                            params.QT, params.VT, SD, params.AD, params.SOL_VARS_TYPE)
        return
    end

    # Marras-style Dynamic SGS (DSGS) takes a separate path: the per-
    # element coefficient is precomputed by compute_dsgs_viscosity! and
    # then packed into visc_coeff_dsgs (one entry per equation) before
    # _expansion_visc! is called for each element. The 2D _expansion_visc!
    # dispatches SGS_diffusion(::DSGS, ::NSD_2D) which simply returns
    # visc_coeffieq[ieq], so the per-element value flows straight through.
    # Marras-Nazarov DynSGS for the 2D ideal GLM-MHD system. Same three-step
    # shape as the Euler-θ DSGS path below — fill μ_dsgs, broadcast it to
    # nodes for output, then assemble through the shared typed barrier —
    # but the coefficient itself comes from compute_dsgs_viscosity!(::DSGS_MHD)
    # which uses the MHD equation of state, the fast magnetosonic speed and
    # its own step-cadenced BDF2 history. See the header of that function.
    # The two module-level switches read inside _expansion_visc! /
    # SGS_diffusion(::DSGS_MHD) are set from the inputs of a DSGS_MHD case
    # below; reset them here so that they cannot leak into a non-MHD case
    # run later in the same session (run_case), where uprimitive[:, end] is
    # the pressure slot and not a weight.
    dsgs_ref_weight[]   = false
    dsgs_nodal_rho[]    = false
    dsgs_split_energy[] = false
    dsgs_thermal_energy[] = false

    if params.VT == DSGS_MHD()
        TT = eltype(params.μ_dsgs)
        # Nodal-density scaling of the momentum/energy coefficients, read by
        # SGS_diffusion(::DSGS_MHD) inside the assembly below.
        dsgs_nodal_rho[] = get(params.inputs, :dsgs_nodal_rho, false) && !get(params.inputs, :dsgs_conserved, false)
        # Reference-weighted operator (see the Ref in SGS.jl), only meaningful
        # with the conserved form: slots 1-5 are diffused as (q − q_e)/ρ_e
        # with coefficient μ·ρ_e read from uprimitive[:, :, neqs+1].
        dsgs_ref_weight[] = get(params.inputs, :dsgs_ref_weight, false) && get(params.inputs, :dsgs_conserved, false)
        # Split energy flux (SGS.jl, dsgs_split_energy): the case's
        # user_primitives! reads this Ref to fill slots 4 and neqs+2.
        dsgs_split_energy[] = get(params.inputs, :dsgs_conserved, false) &&
            (get(params.inputs, :dsgs_nazarov_energy, false) || get(params.inputs, :dsgs_conserved_prandtl, false))

        lnodal_mhd2d = get(params.inputs, :ldsgs_nodal, false)
        (lnodal_mhd2d && (get(params.inputs, :mhd_dissipation, nothing) !== nothing ||
                          get(params.inputs, :mhd_anomalous_eta, nothing) !== nothing)) &&
            error(" :mhd_dissipation and :mhd_anomalous_eta are implemented for the element form of DSGS_MHD only (not :ldsgs_nodal).")
        # Energy-consistent DynSGS (SGS.jl, dsgs_thermal_energy): the case's user_primitives!
        # reads the Ref to put the thermal departure in slot 4; _dsgs_energy_consistent_2d!
        # below adds the work of the other slots and the dissipated heat.
        dsgs_thermal_energy[] = get(params.inputs, :dsgs_thermal_energy, false)::Bool
        let h = get(params.inputs, :dsgs_heating, 1.0)
            dsgs_heat_shock[]   = h isa AbstractString && lowercase(h) == "shock"
            dsgs_heat_viscous[] = h isa AbstractString && lowercase(h) == "viscous"
            dsgs_heat_factor[]  = h isa Number ? Float64(h) : 1.0
            (h isa Number || dsgs_heat_shock[] || dsgs_heat_viscous[]) ||
                error(" :dsgs_heating must be a number (the fraction of the dissipated heat kept), \"shock\" or \"viscous\" (got ", h, ").")
        end
        dsgs_thermal_energy[] && (lnodal_mhd2d || dsgs_split_energy[] || !get(params.inputs, :dsgs_conserved, false)) &&
            error(" :dsgs_thermal_energy needs the conserved element form of DSGS_MHD (:dsgs_conserved => true, ",
                  ":ldsgs_nodal => false) without the split energy flux (:dsgs_nazarov_energy => false).")
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        # :dsgs_stages, a listed stage after the first (rhs!): the coefficient of the step is kept
        # (the kernel returns at once, _DSGS_FROZEN), so its sensor is not evaluated, and the
        # explicit ν, η are the step's, which that coefficient contains
        lheld = _DSGS_HELD[]
        # (the sections below are timed with JEXPRESSO_ALLOC_SUMMARY=1, under viscous_rhs_el)
        dsgs_rhs = lheld ? params.dsgs_rhs_res :
                   @timeit_debug JEXPRESSO_TIMER "dsgs: residual rhs" _dsgs_residual_rhs!(u, params, SD)
        νphys2d = nothing; ηphys2d = nothing     # the explicit ν, η of the element form (below)
        if lnodal_mhd2d
            # Nodal (Dao & Nazarov) form: ν at every node (SGS.jl); the
            # element loop interpolates it, no broadcast.
            compute_dsgs_viscosity_nodal!(params.μ_dsgs, params.μ_dsgs_pnode, DSGS_MHD(), SD,
                                          params.uaux, dsgs_qA, dsgs_qB,
                                          dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                          params.dsgs_avg, params.dsgs_denom,
                                          params.dsgs_qmin, params.dsgs_qmax,
                                          params.dsgs_nmin, params.dsgs_nmax, params.dsgs_hnod,
                                          params.dsgs_Rnod, params.dsgs_mnod,
                                          dsgs_wt,
                                          params.mesh.connijk, params.mesh.Δelem,
                                          TT(get(params.inputs, :dsgs_gamma, 5.0/3.0)),
                                          TT(get(params.inputs, :dsgs_Prt,   0.7)),
                                          TT(get(params.inputs, :dsgs_C1,    1.0)),
                                          TT(get(params.inputs, :dsgs_Cmax,    0.5)),
                                          TT(get(params.inputs, :dsgs_Cl,    0.0)),
                                          get_mpi_comm(),
                                          Int(params.mesh.nelem), Int(params.mesh.ngl), Int(params.mesh.npoin);
                                          lglobal_norms = params.dsgs_global_norms,
                                          lconserved    = get(params.inputs, :dsgs_conserved, false),
                                          Cmin            = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                          cutoff          = TT(get(params.inputs, :dsgs_cutoff, 0.0)),
                                          lnazarov_energy = get(params.inputs, :dsgs_nazarov_energy, false) ||
                                                            get(params.inputs, :dsgs_conserved_prandtl, false))
        else
            νphys2d, ηphys2d = @timeit_debug JEXPRESSO_TIMER "dsgs: explicit nu, eta" _mhd_dissipation_2d(params, TT; held = lheld)
            @timeit_debug JEXPRESSO_TIMER "dsgs: coefficient" compute_dsgs_viscosity!(params.μ_dsgs, DSGS_MHD(), SD,
                                    params.uaux, dsgs_qA, dsgs_qB,
                                    dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                    params.dsgs_avg, params.dsgs_denom,
                                    params.dsgs_avg_e, params.dsgs_den_e,
                                    dsgs_wt,
                                    params.mesh.connijk, params.mesh.Δelem,
                                    TT(get(params.inputs, :dsgs_gamma, 5.0/3.0)),
                                    TT(get(params.inputs, :dsgs_Prt,   0.7)),
                                    TT(get(params.inputs, :dsgs_C1,    1.0)),
                                    TT(get(params.inputs, :dsgs_Cmax,    0.5)),
                                    get_mpi_comm(),
                                    Int(params.mesh.nelem), Int(params.mesh.ngl);
                                    lglobal_norms = params.dsgs_global_norms,
                                    llocal_norms  = params.dsgs_local_norms,
                                    local_rel     = TT(get(params.inputs, :dsgs_local_rel, 1.0)),
                                    lnodal_rho    = get(params.inputs, :dsgs_nodal_rho, false),
                                    lconserved    = get(params.inputs, :dsgs_conserved, false),
                                    Cmin            = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                    cutoff          = TT(get(params.inputs, :dsgs_cutoff, 0.0)),
                                    lnazarov_energy = get(params.inputs, :dsgs_nazarov_energy, false) ||
                                                      get(params.inputs, :dsgs_conserved_prandtl, false),
                                    lfast_floors    = get(params.inputs, :dsgs_fast_floors, false)::Bool,
                                    lthermal        = get(params.inputs, :dsgs_thermal_residual, false)::Bool,
                                    linduction      = get(params.inputs, :dsgs_induction_sensor, false)::Bool,
                                    lflowcap        = get(params.inputs, :dsgs_eta_flow_cap, false)::Bool,
                                    stab            = TT(get(params.inputs, :dsgs_stab_cap, 0.0)),
                                    Δgap            = get(params.inputs, :dsgs_stab_cap, 0.0) > 0 ? _dsgs_elem_gap(params.mesh, TT) : nothing,
                                    Δt              = TT(_dt_now(params)),
                                    νphys = νphys2d, ηphys = ηphys2d,
                                    rhosens = _dsgs_rho_sensor(params.inputs, TT),
                                    qref    = dsgs_ref_weight[] ? qe : nothing)
            broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                     params.mesh.connijk,
                                     Int(params.mesh.nelem),
                                     Int(params.mesh.ngl), SD)
        end

        # :dsgs_curl_resistivity: the in-plane field is diffused by the
        # divergence-preserving curl form (SGS.jl, _dsgs_curl_resistive_2d!)
        # instead of the component Laplacian, whose coefficient is set aside here
        # and restored after the assembly.
        lcurlB = get(params.inputs, :dsgs_curl_resistivity, false)::Bool
        lcurlB && lnodal_mhd2d &&
            error(" :dsgs_curl_resistivity needs the element form of DSGS_MHD (:ldsgs_nodal => false).")
        nelemB = Int(params.mesh.nelem)
        ηcurl  = lcurlB ? _dsgs_curl_buffer(TT, nelemB) : _DSGS_CURL_EMPTY
        if lcurlB
            for ie = 1:nelemB
                ηcurl[ie] = params.μ_dsgs[ie,6]
                params.μ_dsgs[ie,6] = zero(TT)
                params.μ_dsgs[ie,7] = zero(TT)
            end
        end
        @timeit_debug JEXPRESSO_TIMER "dsgs: diffusion operator" _viscous_rhs_el_2d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs,
                                 params.ω,
                                 params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.mesh.connijk, params.inputs, params.rhs_el,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, Float64(params.mesh.Δeffective_l),
                                 params.QT, params.AD, params.SOL_VARS_TYPE,
                                 DSGS_MHD();
                                 μ_pnode = lnodal_mhd2d ? params.μ_dsgs_pnode : nothing,
                                 μloc    = params.dsgs_μloc)
        # :dsgs_velocity_viscosity: the contributions of ρu, ρv, ρw are replaced by those of a
        # viscosity on the velocity and of the momentum the mass diffusion carries (SGS.jl,
        # _dsgs_velocity_viscosity_2d!); the energy slot below returns what that stress dissipates
        lvelvisc = get(params.inputs, :dsgs_velocity_viscosity, false)::Bool
        # :dsgs_velocity_weight => "node": the stress weighs each node with its own density, up to what the
        # element's lightest node can take at the stability limit of :dsgs_stab_cap (SGS.jl, _dsgs_scap)
        μstab_el = nothing
        if lvelvisc && get(params.inputs, :dsgs_velocity_weight, "smin")::String == "node"
            stabv = TT(get(params.inputs, :dsgs_stab_cap, 0.0))
            (stabv > zero(TT) && _dt_now(params) > 0) ||
                error(" :dsgs_velocity_weight => \"node\" needs :dsgs_stab_cap > 0 (the stability limit it holds the lightest node to).")
            μstab_el = _dsgs_elem_mustab(params.mesh, TT, stabv, TT(_dt_now(params)))
        end
        if lvelvisc
            (lnodal_mhd2d || !dsgs_ref_weight[] || !dsgs_thermal_energy[]) &&
                error(" :dsgs_velocity_viscosity needs the reference-weighted conserved element form of DSGS_MHD with the ",
                      "energy-consistent slot (:dsgs_conserved, :dsgs_ref_weight, :dsgs_thermal_energy => true; :ldsgs_nodal => false).")
            lchk = !_DSGS_VELVISC_CHECKED[]
            verr, vref, serr, sref = @timeit_debug JEXPRESSO_TIMER "dsgs: velocity viscosity" _dsgs_velocity_viscosity_2d!(params.rhs_diff_el, params.μ_dsgs, params.uaux, qe,
                                        params.mesh.connijk, params.ω, params.basis.dψ, params.metrics.Je,
                                        params.metrics.dξdx, params.metrics.dξdy,
                                        params.metrics.dηdx, params.metrics.dηdy,
                                        nelemB, Int(params.mesh.ngl); check = lchk, μstab = μstab_el)
            if lchk && vref > 0
                verr <= 1.0e-9*vref ||
                    error(" :dsgs_velocity_viscosity: the mass flux rebuilt from the state differs from the one assembled (", verr,
                          " against ", vref, "): the case's user_primitives! is not the reference-weighted (q − q_e)/ρ_e this option assumes.")
                serr <= 1.0e-9*sref ||
                    error(" :dsgs_velocity_viscosity: where ρ/ρ_e is uniform the stress on the velocity differs from the diffusion of ρv/ρ_e it replaces (",
                          serr, " against ", sref, ").")
                _DSGS_VELVISC_CHECKED[] = true
                MPI.Comm_rank(get_mpi_comm()) == 0 &&
                    println(" # DynSGS viscosity on the velocity (:dsgs_velocity_viscosity), rank 0: the mass slot's flux is reproduced to ",
                            round(Float64(verr/vref), sigdigits = 2), " of its largest contribution",
                            μstab_el === nothing ? "" : "; node weight (:dsgs_velocity_weight)", "; where ρ/ρ_e is uniform the stress ",
                            sref > 0 ? string("equals the one it replaces to ", round(Float64(serr/sref), sigdigits = 2)) :
                                       "could not be compared (no such element with a flow)")
            elseif lchk
                # (a rank whose mass slot has no flux yet: try again at the next call, 200 times at most)
                _DSGS_VELVISC_TRIES[] += 1
                _DSGS_VELVISC_TRIES[] >= 200 && (_DSGS_VELVISC_CHECKED[] = true)
            end
        end
        if lcurlB
            # restore the coefficient of the in-plane field (output, and a
            # coefficient held by :dsgs_freeze_stage), then add the curl term
            for ie = 1:nelemB
                params.μ_dsgs[ie,6] = ηcurl[ie]
                params.μ_dsgs[ie,7] = ηcurl[ie]
            end
            @timeit_debug JEXPRESSO_TIMER "dsgs: curl resistivity" _dsgs_curl_resistive_2d!(params.rhs_diff_el, params.RHS_visc, ηcurl, params.uaux, qe,
                                     params.mesh.connijk, params.ω, params.basis.dψ, params.metrics.Je,
                                     params.metrics.dξdx, params.metrics.dξdy,
                                     params.metrics.dηdx, params.metrics.dηdy,
                                     params.g_dss_cache, Int(params.neqs), nelemB,
                                     Int(params.mesh.ngl), Int(params.mesh.npoin),
                                     _dsgs_curl_wall_mask(params.mesh))
        end
        if dsgs_thermal_energy[]
            @timeit_debug JEXPRESSO_TIMER "dsgs: energy slot" _dsgs_energy_consistent_2d!(params.rhs_diff_el, params.μ_dsgs, params.uaux, qe,
                                        params.mesh.connijk, params.ω, params.basis.dψ, params.metrics.Je,
                                        params.metrics.dξdx, params.metrics.dξdy,
                                        params.metrics.dηdx, params.metrics.dηdy,
                                        nelemB, Int(params.mesh.ngl), lcurlB;
                                        νphys = νphys2d, ηphys = ηphys2d, lvel = lvelvisc, μstab = μstab_el)
        end
        return
    end

    if params.VT == DSGS_SW()
        # Marras-Nazarov DynSGS for the 2D non-linear shallow-water system
        # (H, Hu, Hv): compute_dsgs_viscosity!(::DSGS_SW) in SGS.jl, the
        # statistics on the departure q − qe from the lake at rest, the wave
        # speed |v| + √(gH), one kinematic ν on every slot; assembled through
        # the same typed barrier as the Euler kernel (SGS_diffusion(::DSGS_SW)
        # returns the element's or the node's coefficient).
        TT = eltype(params.μ_dsgs)
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        dsgs_rhs = _dsgs_residual_rhs!(u, params, SD)
        lnodal_sw = get(params.inputs, :ldsgs_nodal, false)
        g_TT    = TT(get(params.inputs, :dsgs_swe_g,    9.81))
        hmin_TT = TT(get(params.inputs, :dsgs_swe_hmin, 1.0e-3))
        if lnodal_sw
            compute_dsgs_viscosity_nodal!(params.μ_dsgs, params.μ_dsgs_pnode, DSGS_SW(), SD,
                                          params.uaux, dsgs_qA, dsgs_qB, params.qp.qe,
                                          dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                          params.dsgs_avg, params.dsgs_denom,
                                          params.dsgs_qmin, params.dsgs_qmax,
                                          params.dsgs_nmin, params.dsgs_nmax, params.dsgs_hnod,
                                          params.dsgs_Rnod, params.dsgs_mnod,
                                          dsgs_wt,
                                          params.mesh.connijk, params.mesh.Δelem,
                                          g_TT, hmin_TT,
                                          TT(get(params.inputs, :dsgs_C1,   1.0)),
                                          TT(get(params.inputs, :dsgs_Cmax, 0.5)),
                                          TT(get(params.inputs, :dsgs_Cl,   0.0)),
                                          get_mpi_comm(),
                                          Int(params.mesh.nelem), Int(params.mesh.ngl), Int(params.mesh.npoin);
                                          lglobal_norms = params.dsgs_global_norms,
                                          Cmin = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                    cutoff = TT(get(params.inputs, :dsgs_cutoff, 0.0)))
        else
            compute_dsgs_viscosity!(params.μ_dsgs, DSGS_SW(), SD,
                                    params.uaux, dsgs_qA, dsgs_qB, params.qp.qe,
                                    dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                    params.dsgs_avg, params.dsgs_denom,
                                    dsgs_wt,
                                    params.mesh.connijk, params.mesh.Δelem,
                                    g_TT, hmin_TT,
                                    TT(get(params.inputs, :dsgs_C1,   1.0)),
                                    TT(get(params.inputs, :dsgs_Cmax, 0.5)),
                                    get_mpi_comm(),
                                    Int(params.mesh.nelem), Int(params.mesh.ngl);
                                    lglobal_norms = params.dsgs_global_norms,
                                    Cmin = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                    cutoff = TT(get(params.inputs, :dsgs_cutoff, 0.0)))
            broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                     params.mesh.connijk,
                                     Int(params.mesh.nelem),
                                     Int(params.mesh.ngl), SD)
        end
        _viscous_rhs_el_2d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs,
                                 params.ω,
                                 params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.mesh.connijk, params.inputs, params.rhs_el,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, Float64(params.mesh.Δeffective_l),
                                 params.QT, params.AD, params.SOL_VARS_TYPE,
                                 DSGS_SW();
                                 μ_pnode = lnodal_sw ? params.μ_dsgs_pnode : nothing,
                                 μloc    = params.dsgs_μloc)
        return
    end

    if params.VT == DSGS()
        TT = eltype(params.μ_dsgs)
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        dsgs_rhs = _dsgs_residual_rhs!(u, params, SD)

        # Step 1 — fill the per-equation per-element μ_dsgs buffer. All
        # arguments are concretely typed so compute_dsgs_viscosity!
        # specialises and stays allocation-free.  Subtracting qe inside
        # keeps the L∞ denominators measuring perturbations, not the
        # hydrostatic background.
        Pr_TT = TT(params.inputs[:Pr])
        lnodal_2d = get(params.inputs, :ldsgs_nodal, false)
        if lnodal_2d
            # Nodal (Dao & Nazarov) form: ν at every node (SGS.jl); the
            # element loop interpolates it, no broadcast.
            compute_dsgs_viscosity_nodal!(params.μ_dsgs, params.μ_dsgs_pnode, DSGS(), SD,
                                          params.uaux, dsgs_qA, dsgs_qB,
                                          dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                          params.dsgs_avg, params.dsgs_denom,
                                          params.dsgs_qmin, params.dsgs_qmax,
                                          params.dsgs_nmin, params.dsgs_nmax, params.dsgs_hnod,
                                          params.dsgs_Rnod, params.dsgs_mnod,
                                          dsgs_wt,
                                          params.mesh.connijk, params.mesh.Δelem,
                                          PHYS_CONST, Pr_TT,
                                          TT(get(params.inputs, :dsgs_C1, 1.0)),
                                          TT(get(params.inputs, :dsgs_Cmax, 0.5)),
                                          TT(get(params.inputs, :dsgs_Cl, 0.0)),
                                          get_mpi_comm(),
                                          Int(params.mesh.nelem), Int(params.mesh.ngl), Int(params.mesh.npoin);
                                          ltheta = (params.inputs[:energy_equation] == "theta"),
                                          lglobal_norms = params.dsgs_global_norms,
                                          Cmin = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                    cutoff = TT(get(params.inputs, :dsgs_cutoff, 0.0)))
        else
            compute_dsgs_viscosity!(params.μ_dsgs, DSGS(), SD,
                                    params.uaux, dsgs_qA, dsgs_qB,
                                    params.qp.qe,
                                    dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                    dsgs_wt,
                                    params.mesh.connijk, params.mesh.Δelem,
                                    PHYS_CONST, Pr_TT,
                                    Int(params.mesh.nelem), Int(params.mesh.ngl);
                                    C1   = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_C1,   1.0)),
                                    Cmax = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_Cmax, 0.5)),
                                    Cmin = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_Cmin, 0.0)),
                                    cutoff = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_cutoff, 0.0)),
                                    ltheta = (params.inputs[:energy_equation] == "theta"),
                                    lglobal_norms = params.dsgs_global_norms)

            # Step 2 — broadcast μ_dsgs[iel,ieq] onto every node for VTU.
            broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                     params.mesh.connijk,
                                     Int(params.mesh.nelem),
                                     Int(params.mesh.ngl), SD)
        end

        # Step 3 — assemble the viscous RHS through the typed barrier.
        _viscous_rhs_el_2d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs,
                                 params.ω,
                                 params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.mesh.connijk, params.inputs, params.rhs_el,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, Float64(params.mesh.Δeffective_l),
                                 params.QT, params.AD, params.SOL_VARS_TYPE;
                                 μ_pnode = lnodal_2d ? params.μ_dsgs_pnode : nothing,
                                 μloc    = params.dsgs_μloc)
        return
    end

    # 2D typed function barrier (mirrors the 3D pattern at
    # viscous_rhs_el!(NSD_3D) and inviscid_rhs_el!(NSD_3D)). Hoists
    # every params.* field used in the hot loop out into concretely-
    # typed positional arguments so the inner _viscous_rhs_el_2d!
    # compiles fully specialized.
    _viscous_rhs_el_2d!(params.uaux, qe, params.uprimitive,
                        params.rhs_diffξ_el, params.rhs_diffη_el,
                        params.rhs_diff_el, params.visc_coeff, params.ω,
                        params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                        Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                        params.metrics.dξdx, params.metrics.dξdy,
                        params.metrics.dηdx, params.metrics.dηdy,
                        params.mesh.connijk, params.inputs, params.rhs_el,
                        Int64(params.mesh.nelem), Int64(params.neqs),
                        connijk, Float64(params.mesh.Δeffective_l),
                        params.mesh.Δelem_filter, Int64(params.mesh.nop),
                        params.QT, params.VT, SD, params.AD, params.SOL_VARS_TYPE,
                        params.sgs, params.mp, get(params.inputs, :unweighted_tracers, ()))
end

# Function barrier for the 2D DSGS viscous assembly. Mirrors
# _viscous_rhs_el_2d!  — every argument is a concretely typed array
# or scalar so the per-element loop compiles fully specialised and
# allocates nothing.
#
# μ_dsgs[iel, ieq] already carries the per-equation coefficient set
# by compute_dsgs_viscosity!:
#   ieq = 1 : β on ρ — zero on the Euler-θ path (Marras eq. 10 drops
#             mass diffusion), the β = μ/‖ρ‖∞,K of Nazarov & Hoffman
#             eq. (3.7) on the total-energy path
#   ieq = 2 : μ on the x-momentum
#   ieq = 3 : μ on the y-momentum
#   ieq = 4 : κ on the energy/θ equation (already scaled by Pr/(γ-1))
# All this loop needs to do is unpack μ_dsgs[iel, :] into the per-
# element visc_coeff_dsgs scratch and pass it to the generic 2D
# _expansion_visc!.
function _viscous_rhs_el_2d_dsgs!(uaux, qe, uprimitive,
                                  rhs_diffξ_el, rhs_diffη_el,
                                  rhs_diff_el,
                                  visc_coeff_dsgs, μ_dsgs,
                                  ω,
                                  Tabs, qn_mp, qsatt,
                                  ngl, dψ, Je,
                                  dξdx, dξdy,
                                  dηdx, dηdy,
                                  connijk_mesh, inputs, rhs_el,
                                  nelem, neqs,
                                  connijk, Δ,
                                  QT, AD, SOL_VARS_TYPE,
                                  VT = DSGS(); μ_pnode=nothing, μloc=nothing)

    #
    # MOLECULAR (LAMINAR) VISCOSITY ON TOP OF THE DynSGS COEFFICIENT.
    #
    # DynSGS is a residual sensor: it is ~0 wherever the solution is smooth
    # and resolved. That is exactly right for an inviscid problem such as
    # problems/CompEuler/ffs_step, and exactly wrong for a viscous one — a
    # laminar boundary layer lives in the smooth region, so under DynSGS
    # alone it never forms. Anything with a real Reynolds number needs the
    # physical μ as well, and it has to be a function of temperature: over
    # the boundary layer of problems/CompEuler/rampCaoEtAl2021, T runs from
    # the 293 K wall to ~1200 K, a factor 5 in μ.
    #
    # :lsutherland => true (default false) adds Sutherland's law
    #
    #     μ(T) = μ_ref (T/T_ref)^(3/2) (T_ref + S)/(T + S)
    #
    # at every node, on top of whatever DynSGS asked for. The air defaults
    # μ_ref = 1.716e-5 Pa·s, T_ref = 273.15 K, S = 110.4 K are
    # :sutherland_muref, :sutherland_Tref and :sutherland_S.
    #
    # WHICH SLOT GETS WHAT. The 2D DynSGS assembly below is the real
    # compressible Navier-Stokes viscous operator: _expansion_visc! builds
    # the deviatoric stress τ_ij = μ(2S_ij − (2/3)δ_ij∇·u) on the two
    # momentum slots and adds the viscous work τ·u to the energy slot, so
    # μ enters slots 2 and 3 unchanged. Slot 4 multiplies ∇(uprimitive[4]),
    # and on the total-energy path uprimitive[4] is the SPECIFIC INTERNAL
    # ENERGY e = c_v T (Nazarov & Hoffman scale c_v = 1; see the header of
    # problems/CompEuler/ffs_step/user_primitives.jl). Fourier's law −k∇T
    # is therefore −(k/c_v)∇e, so the slot-4 addition is
    #
    #     k/c_v = μ c_p/(Pr c_v) = γ μ/Pr,        Pr = :Pr_lam (0.71).
    #
    # Slot 1 gets nothing: physical Navier-Stokes has no mass diffusion.
    # The β∇ρ sitting there is DynSGS's own (Nazarov & Hoffman eq. 3.7).
    #
    # μ(T) is added RAW, not through the deck's :μ multipliers: those tune
    # how much ARTIFICIAL dissipation the sensor is allowed, and scaling
    # the molecular viscosity with them would silently change the case's
    # Reynolds number. A deck that raises :μ[2:4] to hold a shock keeps
    # the same physical μ underneath it.
    #
    # The per-node coefficient rides the SAME μloc buffer the nodal DynSGS
    # form already uses, so the assembly needs no change: SGS_diffusion is
    # bypassed and μnod[k,l,ieq] read instead. With :lsutherland => false
    # nothing here runs and the path is bit-for-bit what it was.
    #
    TF     = eltype(μ_dsgs)
    lsuth  = (get(inputs, :lsutherland, false) === true) &&
             (μloc !== nothing) && (neqs == 4) &&
             (get(inputs, :energy_equation, "energy") != "theta")
    # THE ::TF IS LORE-BEARING, DO NOT DROP IT.  `inputs` is a
    # Dict{Symbol,Any}, so `get` returns Any, and `TF(::Any)` does NOT
    # recover the type -- inference gives Any for the whole expression even
    # though TF is a compile-time constant.  Without the assertion every
    # scalar built from these four is boxed, and the per-node Sutherland
    # loop below then allocates on EVERY line: measured on
    # CompEuler/rampCaoEtAl2021_M7, viscous_rhs_el went from 464 B to
    # 15.3 MiB per RHS call -- 99.8 % of the whole solver's allocation, and
    # 1.6x the time in that kernel.  Tk on the next-but-one line is built
    # from concrete constants and allocated nothing, which is how the four
    # were identified.
    μ_ref  = TF(get(inputs, :sutherland_muref, 1.716e-5))::TF
    T_ref  = TF(get(inputs, :sutherland_Tref,  273.15))::TF
    S_suth = TF(get(inputs, :sutherland_S,     110.4))::TF
    Pr_lam = TF(get(inputs, :Pr_lam,           0.71))::TF
    κ_fac  = TF(PHYS_CONST.γ)/Pr_lam
    cv_inv = TF(PHYS_CONST.γm1/PHYS_CONST.Rair)          # 1/c_v, EOS-consistent
    Tfloor = TF(1.0)                                     # K, guards the transient
    lnodal = lsuth || (μ_pnode !== nothing)

    for iel = 1:nelem
        # Slot 1 is whatever compute_dsgs_viscosity! decided: identically
        # zero for Marras eq. (10), β for Nazarov & Hoffman eq. (3.7).
        for ieq = 1:neqs
            visc_coeff_dsgs[ieq] = μ_dsgs[iel, ieq]
        end
        # Nodal DynSGS: gather the element's nodal coefficients into the
        # preallocated μloc (ngl × ngl × neqs, params.dsgs_μloc)
        if μ_pnode !== nothing
            for ieq = 1:neqs, j = 1:ngl, i = 1:ngl
                μloc[i,j,ieq] = μ_pnode[connijk[iel,i,j], ieq]
            end
        elseif lsuth
            # Element-wise DynSGS, but μ still has to vary node by node
            # because Sutherland's does: seed μloc with the element value.
            for ieq = 1:neqs, j = 1:ngl, i = 1:ngl
                μloc[i,j,ieq] = μ_dsgs[iel, ieq]
            end
        end

        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,:]),
                             SOL_VARS_TYPE)
        end

        if lsuth
            for j = 1:ngl, i = 1:ngl
                Tk  = max(uprimitive[i,j,4]*cv_inv, Tfloor)   # slot 4 is c_v·T
                Tr  = Tk/T_ref
                μ_l = μ_ref*Tr*sqrt(Tr)*(T_ref + S_suth)/(Tk + S_suth)
                μloc[i,j,2] += μ_l
                μloc[i,j,3] += μ_l
                μloc[i,j,4] += κ_fac*μ_l
            end
        end

        # WHY THIS IS TWO CALL SITES AND NOT A TERNARY.
        #
        # `μnod` decides, inside the hot loop of _expansion_visc!, whether the
        # coefficient comes from SGS_diffusion or is read per node — a check
        # made several times per quadrature point per equation. It has to be
        # STATICALLY typed at the call site or that check becomes a runtime
        # branch on a Union and the indexing stops being inferrable.
        #
        # This routine is called with μ_pnode::Nothing on every non-nodal
        # case, and in that specialization the old
        #     μnod = (μ_pnode === nothing ? nothing : μloc)
        # folded to `nothing` at compile time. Writing it as
        #     μnod = (lnodal ? μloc : nothing)
        # does NOT: `lnodal` carries :lsutherland, which is a runtime Dict
        # lookup, so μnod became Union{Nothing,Array} for every DSGS,
        # DSGS_MHD and DSGS_SW case in 2D — measured as a large slowdown on
        # MHD/orszagTangBormanis2024, which runs nine equations through here
        # every stage. Branching at the call site gives each path its own
        # specialization and restores the original code exactly when the
        # nodal coefficient is not in use.
        if lnodal
            for ieq = 1:neqs
                _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                                 uprimitive, visc_coeff_dsgs, ω,
                                 Tabs, qn_mp, qsatt, uaux, ngl,
                                 dψ, Je, dξdx, dξdy, dηdx, dηdy,
                                 connijk_mesh, inputs, rhs_el, iel, ieq,
                                 QT, VT, NSD_2D(), AD; Δ=Δ, μnod = μloc)
            end
        else
            for ieq = 1:neqs
                _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                                 uprimitive, visc_coeff_dsgs, ω,
                                 Tabs, qn_mp, qsatt, uaux, ngl,
                                 dψ, Je, dξdx, dξdy, dηdx, dηdy,
                                 connijk_mesh, inputs, rhs_el, iel, ieq,
                                 QT, VT, NSD_2D(), AD; Δ=Δ, μnod = nothing)
            end
        end
    end

    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el)
end

function _viscous_rhs_el_2d!(uaux, qe, uprimitive,
                             rhs_diffξ_el, rhs_diffη_el,
                             rhs_diff_el, visc_coeff, ω,
                             Tabs, qn_mp, qsatt,
                             ngl, dψ, Je,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             connijk_mesh, inputs, rhs_el,
                             nelem, neqs,
                             connijk, Δ,
                             Δelem_filter, nop,
                             QT, VT, SD, AD, SOL_VARS_TYPE,
                             sgs, mp, unweighted_tracers=())
    micro = size(Tabs, 1)
    luse_local_Δ = length(Δelem_filter) == nelem && nop > 0
    Δ_effective  = Δ
    for iel = 1:nelem
        Δ_effective = luse_local_Δ ? Δelem_filter[iel]/nop : Δ
        for j = 1:ngl, i=1:ngl
            ip = connijk[iel,i,j]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,:]),
                             SOL_VARS_TYPE)
        end

        if sgs isa AbstractSGSModel
            compute_sgs_cache!(sgs, uprimitive, mp, uaux,
                               ngl, dψ,
                               dξdx, dξdy,
                               dηdx, dηdy,
                               connijk_mesh, iel, Δ_effective^2,
                               micro, SD)
        end

        for ieq = 1:neqs
            if sgs isa AbstractSGSModel
                _expansion_visc!(rhs_diffξ_el,
                                 rhs_diffη_el,
                                 uprimitive,
                                 visc_coeff,
                                 ω,
                                 Tabs,
                                 qn_mp,
                                 qsatt,
                                 uaux,
                                 ngl,
                                 dψ,
                                 Je,
                                 dξdx, dξdy,
                                 dηdx, dηdy,
                                 connijk_mesh,
                                 inputs, rhs_el,
                                 iel, ieq, sgs,
                                 QT, VT, SD, AD; Δ=Δ_effective,
                                 unweighted_tracer=ieq in unweighted_tracers)
            else
                _expansion_visc!(rhs_diffξ_el,
                                 rhs_diffη_el,
                                 uprimitive,
                                 visc_coeff,
                                 ω,
                                 Tabs,
                                 qn_mp,
                                 qsatt,
                                 uaux,
                                 ngl,
                                 dψ,
                                 Je,
                                 dξdx, dξdy,
                                 dηdx, dηdy,
                                 connijk_mesh,
                                 inputs, rhs_el,
                                 iel, ieq,
                                 QT, VT, SD, AD; Δ=Δ_effective)
            end
        end
    end

    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el)
end

# Typed function barrier for the entropy-stable Navier-Stokes parabolic
# assembly (mirrors _viscous_rhs_el_2d!): fills uprimitive with
# (rho, u, v, T) per node and calls the all-equations-at-once
# _expansion_visc_navierstokes! per element.
function _viscous_rhs_el_2d_navierstokes!(uaux, qe, uprimitive,
                             rhs_diffξ_el, rhs_diffη_el,
                             rhs_diff_el, visc_coeff, ω,
                             ngl, dψ, Je,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             inputs, rhs_el,
                             nelem, neqs,
                             connijk, Δ,
                             QT, VT, SD, AD, SOL_VARS_TYPE)
    for iel = 1:nelem
        for j = 1:ngl, i=1:ngl
            ip = connijk[iel,i,j]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,:]),
                             SOL_VARS_TYPE)
        end

        _expansion_visc_navierstokes!(rhs_diffξ_el,
                                      rhs_diffη_el,
                                      uprimitive,
                                      visc_coeff,
                                      ω,
                                      ngl,
                                      dψ,
                                      Je,
                                      dξdx, dξdy,
                                      dηdx, dηdy,
                                      inputs, rhs_el,
                                      iel, neqs,
                                      QT, VT, SD, AD; Δ=Δ)
    end

    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el)
end


function viscous_rhs_el!(u, params, connijk::Array{Int64,4}, qe::Matrix{Float64}, SD::NSD_3D)
    # 3D GLM-MHD DynSGS (compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D) in
    # SGS.jl): element form, conserved variables, plus the case's explicit
    # kinematic viscosity and magnetic diffusivity (:mhd_dissipation, a
    # function (x, y, z) -> (ν, η) evaluated once at the element centroids).
    # Assembled through the same Laplacian-per-slot barrier as the θ kernel.
    #
    # Reference-weighted operator (:dsgs_ref_weight, SGS.jl; conserved form only): slots
    # 1-5 diffused as ∇·(μ ρ_e ∇((q − q_e)/ρ_e)), the weight ρ_e read by the 3D
    # _expansion_visc! from the spare slot neqs+1 of uprimitive, where the case's
    # user_primitives! puts it. Set on every call, for every 3D viscous path: a 2D case
    # run earlier in the same session may have left the Ref on.
    dsgs_ref_weight[] = params.VT == DSGS_MHD() && get(params.inputs, :dsgs_ref_weight, false) &&
                        get(params.inputs, :dsgs_conserved, false)
    # Split energy flux (:dsgs_nazarov_energy, SGS.jl dsgs_split_energy; conserved form only),
    # as 2D: the case's user_primitives! puts the non-thermal energy departure in slot 4 and
    # the thermal one in the spare slot neqs+2; the 3D _expansion_visc! diffuses the first
    # with the ρu slot's coefficient (so that the kinetic and magnetic energy fluxes of E are
    # those of the ρv and B Laplacians) and the second with slot 4's (γ(γ−1)/Pr_t on the
    # residual viscosity, compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D)).
    lsplit3d = params.VT == DSGS_MHD() && get(params.inputs, :dsgs_conserved, false) &&
               (get(params.inputs, :dsgs_nazarov_energy, false) || get(params.inputs, :dsgs_conserved_prandtl, false))
    dsgs_split_energy[] = lsplit3d
    if params.VT == DSGS_MHD()
        TT = eltype(params.μ_dsgs)
        # the 2D-only nodal-ρ switch read by the MHD user_primitives! must stay off
        dsgs_nodal_rho[]    = false
        # Energy-consistent DynSGS (:dsgs_thermal_energy, as 2D: the case's user_primitives! puts the
        # thermal departure in slot 4, _dsgs_energy_consistent_3d! below adds the work of the other
        # slots and the heat): the conserved form with the reference weight, without the split flux.
        dsgs_thermal_energy[] = get(params.inputs, :dsgs_thermal_energy, false)::Bool
        if dsgs_thermal_energy[]
            (dsgs_ref_weight[] && !lsplit3d) ||
                error(" :dsgs_thermal_energy in 3D needs the reference-weighted conserved form (:dsgs_conserved, ",
                      ":dsgs_ref_weight => true) without the split energy flux (:dsgs_nazarov_energy => false).")
            let h = get(params.inputs, :dsgs_heating, 1.0)
                dsgs_heat_shock[]   = h isa AbstractString && lowercase(h) == "shock"
                dsgs_heat_viscous[] = h isa AbstractString && lowercase(h) == "viscous"
                dsgs_heat_factor[]  = h isa Number ? Float64(h) : 1.0
                (h isa Number || dsgs_heat_shock[] || dsgs_heat_viscous[]) ||
                    error(" :dsgs_heating must be a number (the fraction of the dissipated heat kept), \"shock\" or \"viscous\" (got ", h, ").")
            end
        end
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        dsgs_rhs = _dsgs_residual_rhs!(u, params, SD)
        νphys, ηphys = _mhd_dissipation_3d(params, TT)
        lstab3d = get(params.inputs, :dsgs_stab_cap, 0.0) > 0
        compute_dsgs_viscosity!(params.μ_dsgs, DSGS_MHD(), SD,
                                params.uaux, dsgs_qA, dsgs_qB,
                                dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                params.dsgs_avg, params.dsgs_denom,
                                params.dsgs_avg_e, params.dsgs_den_e,
                                dsgs_wt,
                                params.mesh.connijk, params.mesh.Δelem,
                                TT(get(params.inputs, :dsgs_gamma, 5.0/3.0)),
                                TT(get(params.inputs, :dsgs_Cmax,  0.5)),
                                get_mpi_comm(),
                                Int(params.mesh.nelem), Int(params.mesh.ngl);
                                C1            = TT(get(params.inputs, :dsgs_C1, 1.0)),
                                lglobal_norms = params.dsgs_global_norms,
                                llocal_norms  = params.dsgs_local_norms,
                                local_rel     = TT(get(params.inputs, :dsgs_local_rel, 1.0)),
                                lconserved    = get(params.inputs, :dsgs_conserved, false),
                                Cmin          = TT(get(params.inputs, :dsgs_Cmin, 0.0)),
                                cutoff        = TT(get(params.inputs, :dsgs_cutoff, 0.0)),
                                lfast_floors  = get(params.inputs, :dsgs_fast_floors, false)::Bool,
                                lthermal      = get(params.inputs, :dsgs_thermal_residual, false)::Bool,
                                linduction    = get(params.inputs, :dsgs_induction_sensor, false)::Bool,
                                stab          = TT(get(params.inputs, :dsgs_stab_cap, 0.0)),
                                Δgap          = lstab3d ? _dsgs_elem_gap(params.mesh, TT) : nothing,
                                Δt            = TT(_dt_now(params)),
                                lnazarov_energy = lsplit3d,
                                Pr_t          = TT(get(params.inputs, :dsgs_Prt, 0.7)),
                                νphys = νphys, ηphys = ηphys)
        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(params.mesh.nelem),
                                 Int(params.mesh.ngl), SD)
        _viscous_rhs_el_3d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs, params.ω,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                                 params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                                 params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                                 params.rhs_el, params.mesh.connijk,
                                 params.mesh.coords, params.mesh.poin_in_bdy_face,
                                 params.mesh.elem_to_face, params.mesh.bdy_face_type,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, params.QT, params.AD, params.SOL_VARS_TYPE)
        if dsgs_thermal_energy[]
            _dsgs_energy_consistent_3d!(params.rhs_diff_el, params.μ_dsgs, params.uaux, qe,
                                        params.mesh.connijk, params.ω, params.basis.dψ, params.metrics.Je,
                                        params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                                        params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                                        params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                                        Int(params.mesh.nelem), Int(params.mesh.ngl);
                                        νphys = νphys, ηphys = ηphys)
        end
        return
    end

    # Marras-style Dynamic SGS in 3D. Same three steps as the 2D branch of
    # viscous_rhs_el!(NSD_2D): fill the per-element, per-equation μ_dsgs
    # from the element residual, broadcast it to the nodes for the output,
    # then assemble the viscous RHS with that coefficient instead of the
    # deck's constant :μ.
    #
    # Before this existed a 3D case with :visc_model => DSGS() reached the
    # constant-coefficient assembly below (params.sgs is `nothing` for every
    # model but Smagorinsky and Vreman) and ran the deck's :μ as a plain
    # Laplacian coefficient in m²/s — no residual, no sensor, and a mass
    # diffusion whenever :μ[1] ≠ 0.
    if params.VT == DSGS()
        TT = eltype(params.μ_dsgs)
        dsgs_qA, dsgs_qB, dsgs_wt = _dsgs_stencil(params, TT)
        dsgs_rhs = _dsgs_residual_rhs!(u, params, SD)
        Pr_TT    = TT(params.inputs[:Pr])

        compute_dsgs_viscosity!(params.μ_dsgs, DSGS(), SD,
                                params.uaux, dsgs_qA, dsgs_qB,
                                params.qp.qe,
                                dsgs_rhs, params.ω, params.metrics.Je, params.visc_coeff,
                                dsgs_wt,
                                params.mesh.connijk, params.mesh.Δelem,
                                PHYS_CONST, Pr_TT,
                                Int(params.mesh.nelem), Int(params.mesh.ngl);
                                C1   = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_C1,   1.0)),
                                Cmax = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_Cmax, 0.5)),
                                Cmin = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_Cmin, 0.0)),
                                cutoff = eltype(params.μ_dsgs)(get(params.inputs, :dsgs_cutoff, 0.0)),
                                ltheta = (params.inputs[:energy_equation] == "theta"),
                                lglobal_norms = params.dsgs_global_norms,
                                lpert  = (params.SOL_VARS_TYPE == PERT()),
                                lmoist = params.inputs[:lmoist]::Bool,
                                coords = params.mesh.coords,
                                Pr_t   = TT(get(params.inputs, :Pr_t, PHYS_CONST.Pr_t)),
                                Sc_t   = TT(get(params.inputs, :Sc_t, PHYS_CONST.Sc_t)),
                                avg    = params.dsgs_avg,
                                den    = params.dsgs_denom)

        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(params.mesh.nelem),
                                 Int(params.mesh.ngl), SD)

        _viscous_rhs_el_3d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs, params.ω,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                                 params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                                 params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                                 params.rhs_el, params.mesh.connijk,
                                 params.mesh.coords, params.mesh.poin_in_bdy_face,
                                 params.mesh.elem_to_face, params.mesh.bdy_face_type,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, params.QT, params.AD, params.SOL_VARS_TYPE;
                                 lref_prim = (params.SOL_VARS_TYPE == TOTAL() &&
                                              get(params.inputs, :dsgs_reference, false)::Bool))
        return
    end

    # Typed function barrier (paired with FullSpecialize at the
    # ODEProblem construction site in TimeIntegrators.jl): pull every
    # params.* field used in the hot loop out into concretely-typed
    # positional arguments so the inner _viscous_rhs_el_3d! compiles
    # fully specialized and non-allocating. The VREM/Smagorinsky hot
    # loop accesses ~20 params.* fields per element and dominated the
    # per-step cost without this barrier.
    _viscous_rhs_el_3d!(params.uaux, qe, params.uprimitive,
                        params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                        params.rhs_diff_el, params.visc_coeff, params.ω,
                        Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                        params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                        params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                        params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                        params.rhs_el, params.mesh.connijk,
                        params.mesh.coords, params.mesh.poin_in_bdy_face,
                        params.mesh.elem_to_face, params.mesh.bdy_face_type,
                        Int64(params.mesh.nelem), Int64(params.neqs),
                        params.mesh.ad_lvl, connijk, Float64(params.mesh.Δeffective_l),
                        params.mesh.Δelem_filter, Int64(params.mesh.nop),
                        params.QT, params.VT, SD, params.AD, params.SOL_VARS_TYPE,
                        params.sgs, params.mp)
end

# Per-element explicit (ν, η) of a visco-resistive 3D MHD case, from its
# :mhd_dissipation function (x, y, z) -> (ν, η) at the element centroids,
# built once per mesh and cached (the coefficients are static). Returns
# (nothing, nothing) when the deck has no :mhd_dissipation.
const _MHD_DISS_CACHE = Ref{Any}(nothing)
function _mhd_dissipation_3d(params, ::Type{TT}) where {TT}
    f = get(params.inputs, :mhd_dissipation, nothing)
    f === nothing && return nothing, nothing
    c = _MHD_DISS_CACHE[]
    nelem = Int(params.mesh.nelem)
    if c === nothing || c[1] !== params.mesh || length(c[2]) != nelem
        ngl = Int(params.mesh.ngl)
        νe = zeros(TT, nelem); ηe = zeros(TT, nelem)
        _mhd_fill_dissipation!(νe, ηe, f, params.mesh.connijk, params.mesh.coords, nelem, ngl)
        c = (params.mesh, νe, ηe)
        _MHD_DISS_CACHE[] = c
    end
    return c[2], c[3]
end

# The wall nodes of the curl-form resistivity (E = 0 there; SGS.jl, _dsgs_curl_resistive_2d!):
# the nodes of the non-periodic boundary edges of this rank's mesh, cached per mesh.
# :dsgs_stab_cap: the smallest gap between two adjacent LGL nodes of each element, the length of
# the explicit diffusion limit μ Δt/Δx² (cached per mesh).
const _DSGS_ELEM_GAP = Ref{Any}(nothing)
# :dsgs_rho_sensor => (a₀, a₁, C) or nothing (SGS.jl): the tuple in the kernel's float type
@inline function _dsgs_rho_sensor(inputs, ::Type{TT}) where {TT}
    r = get(inputs, :dsgs_rho_sensor, nothing)
    r === nothing && return nothing
    return (TT(r[1]), TT(r[2]), TT(r[3]))
end
# stab·Δx²/Δt per element, Δx its smallest LGL gap: the diffusivity :dsgs_stab_cap holds the DynSGS
# coefficient to (SGS.jl), for :dsgs_velocity_weight => "node". Kept between calls.
const _DSGS_ELEM_MUSTAB = Ref{Any}(nothing)
function _dsgs_elem_mustab(mesh, ::Type{TT}, stab::TT, Δt::TT) where {TT}
    c = _DSGS_ELEM_MUSTAB[]
    (c !== nothing && c[1] === mesh && c[2] == stab && c[3] == Δt && length(c[4]) == Int(mesh.nelem)) && return c[4]::Vector{TT}
    g = _dsgs_elem_gap(mesh, TT)
    m = Vector{TT}(undef, length(g))
    @inbounds for ie in eachindex(g)
        m[ie] = stab*g[ie]*g[ie]/Δt
    end
    _DSGS_ELEM_MUSTAB[] = (mesh, stab, Δt, m)
    return m
end
function _dsgs_elem_gap(mesh, ::Type{TT}) where {TT}
    c = _DSGS_ELEM_GAP[]
    nelem = Int(mesh.nelem)
    (c !== nothing && c[1] === mesh && length(c[2]) == nelem) && return c[2]::Vector{TT}
    g = size(mesh.connijk, 4) > 1 ? _dsgs_fill_elem_gap_3d(mesh.connijk, mesh.coords, nelem, Int(mesh.ngl), TT) :
                                     _dsgs_fill_elem_gap(mesh.connijk, mesh.coords, nelem, Int(mesh.ngl), TT)
    _DSGS_ELEM_GAP[] = (mesh, g)
    return g
end
function _dsgs_fill_elem_gap_3d(connijk, coords, nelem::Int, ngl::Int, ::Type{TT}) where {TT}
    g = fill(TT(Inf), nelem)
    dist(a, b) = TT(sqrt((coords[1,b] - coords[1,a])^2 + (coords[2,b] - coords[2,a])^2 + (coords[3,b] - coords[3,a])^2))
    @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,k]
        i < ngl && (g[ie] = min(g[ie], dist(ip, connijk[ie,i+1,j,k])))
        j < ngl && (g[ie] = min(g[ie], dist(ip, connijk[ie,i,j+1,k])))
        k < ngl && (g[ie] = min(g[ie], dist(ip, connijk[ie,i,j,k+1])))
    end
    return g
end
function _dsgs_fill_elem_gap(connijk, coords, nelem::Int, ngl::Int, ::Type{TT}) where {TT}
    g = fill(TT(Inf), nelem)
    @inbounds for ie = 1:nelem, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,1]
        if i < ngl
            iq = connijk[ie,i+1,j,1]
            g[ie] = min(g[ie], TT(hypot(coords[1,iq] - coords[1,ip], coords[2,iq] - coords[2,ip])))
        end
        if j < ngl
            iq = connijk[ie,i,j+1,1]
            g[ie] = min(g[ie], TT(hypot(coords[1,iq] - coords[1,ip], coords[2,iq] - coords[2,ip])))
        end
    end
    return g
end

const _DSGS_CURL_WALL = Ref{Any}(nothing)
function _dsgs_curl_wall_mask(mesh)
    c = _DSGS_CURL_WALL[]
    npoin = Int(mesh.npoin)
    (c !== nothing && c[1] === mesh && length(c[2]) == npoin) && return c[2]::Vector{Bool}
    wall = falses(npoin)
    nb = mesh.nedges_bdy
    if !(nb === missing) && nb > 0 && size(mesh.poin_in_bdy_edge, 1) >= nb
        for iedge = 1:Int(nb)
            startswith(String(mesh.bdy_edge_type[iedge]), "periodic") && continue
            for igl = 1:Int(mesh.ngl)
                ip = Int(mesh.poin_in_bdy_edge[iedge, igl])
                1 <= ip <= npoin && (wall[ip] = true)
            end
        end
    end
    m = Vector{Bool}(wall)
    _DSGS_CURL_WALL[] = (mesh, m)
    nall = MPI.Allreduce(count(m), +, MPI.COMM_WORLD)      # every rank builds its mask in the same RHS call
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        println(" # :dsgs_curl_resistivity: resistive E = 0 on ", nall, " wall nodes (summed over ranks)")
        flush(stdout)
    end
    return m
end

# Per-element coefficient of the in-plane field set aside by :dsgs_curl_resistivity
# (viscous_rhs_el!, NSD_2D), one buffer reused across calls.
const _DSGS_CURL_BUF   = Ref{Any}(nothing)
const _DSGS_CURL_EMPTY = Float64[]
function _dsgs_curl_buffer(::Type{TT}, n::Int) where {TT}
    b = _DSGS_CURL_BUF[]
    if !(b isa Vector{TT}) || length(b) != n
        b = zeros(TT, n)
        _DSGS_CURL_BUF[] = b
    end
    return b::Vector{TT}
end

# 2D counterpart: the static (ν, η) of :mhd_dissipation, a function (x, y) -> (ν, η)
# evaluated once at the element centroids and cached, plus, with
# :mhd_anomalous_eta => (η₀, j_crit), the current-dependent anomalous diffusivity
# η₀ max(0, |∇×B|/j_crit − 1) of the present state (SGS.jl, _mhd_anomalous_eta_2d!),
# re-evaluated at every call. (nothing, nothing) when the deck sets neither.
const _MHD_DISS2D_CACHE = Ref{Any}(nothing)
const _MHD_ANOM_REPORTED = Ref{Bool}(false)
function _mhd_dissipation_2d(params, ::Type{TT}; held::Bool=false) where {TT}
    f  = get(params.inputs, :mhd_dissipation, nothing)
    an = get(params.inputs, :mhd_anomalous_eta, nothing)
    f === nothing && an === nothing && return nothing, nothing
    nelem = Int(params.mesh.nelem)
    ngl   = Int(params.mesh.ngl)
    c = _MHD_DISS2D_CACHE[]
    # held (:dsgs_stages, a listed stage after the first): what the last call returned
    (held && c !== nothing && c[1] === params.mesh && length(c[2]) == nelem) &&
        return c[2], (an === nothing ? c[3] : c[4])
    if c === nothing || c[1] !== params.mesh || length(c[2]) != nelem
        νe = zeros(TT, nelem); ηe = zeros(TT, nelem)
        f === nothing || _mhd_fill_dissipation_2d!(νe, ηe, f, params.mesh.connijk, params.mesh.coords, nelem, ngl)
        c = (params.mesh, νe, ηe, zeros(TT, nelem))
        _MHD_DISS2D_CACHE[] = c
        _MHD_ANOM_REPORTED[] = false
    end
    an === nothing && return c[2], c[3]
    ηw = c[4]
    copyto!(ηw, c[3])
    nact = _mhd_anomalous_eta_2d!(ηw, params.uaux, params.mesh.connijk, params.basis.dψ,
                                  params.metrics.dξdx, params.metrics.dξdy,
                                  params.metrics.dηdx, params.metrics.dηdy,
                                  nelem, ngl, TT(an[1]), TT(an[2]))
    if nact > 0 && !_MHD_ANOM_REPORTED[]
        _MHD_ANOM_REPORTED[] = true
        println(" # anomalous resistivity (:mhd_anomalous_eta) active in ", nact, " element(s) on rank ",
                MPI.Comm_rank(MPI.COMM_WORLD), " (first time; |∇×B| > j_crit = ", an[2], ")")
        flush(stdout)
    end
    return c[2], ηw
end

function _mhd_fill_dissipation_2d!(νe, ηe, f, connijk, coords, nelem, ngl)
    for ie = 1:nelem
        xc = 0.0; yc = 0.0
        for (i, j) in ((1,1), (ngl,1), (1,ngl), (ngl,ngl))
            ip = connijk[ie,i,j,1]
            xc += coords[1,ip]; yc += coords[2,ip]
        end
        ν, η = f(xc/4, yc/4)
        νe[ie] = ν; ηe[ie] = η
    end
    return nothing
end

function _mhd_fill_dissipation!(νe, ηe, f, connijk, coords, nelem, ngl)
    for ie = 1:nelem
        xc = 0.0; yc = 0.0; zc = 0.0
        for (i, j, k) in ((1,1,1), (ngl,1,1), (1,ngl,1), (ngl,ngl,1), (1,1,ngl), (ngl,1,ngl), (1,ngl,ngl), (ngl,ngl,ngl))
            ip = connijk[ie,i,j,k]
            xc += coords[1,ip]; yc += coords[2,ip]; zc += coords[3,ip]
        end
        ν, η = f(xc/8, yc/8, zc/8)
        νe[ie] = ν; ηe[ie] = η
    end
    return nothing
end

function _viscous_rhs_el_3d!(uaux, qe, uprimitive,
                             rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                             rhs_diff_el, visc_coeff, ω,
                             ngl, dψ, Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             rhs_el, connijk_mesh,
                             coords, poin_in_bdy_face,
                             elem_to_face, bdy_face_type,
                             nelem, neqs,
                             ad_lvl, connijk, Δ,
                             Δelem_filter, nop,
                             QT, VT, SD, AD, SOL_VARS_TYPE,
                             sgs, mp)
    Δ_effective = Δ
    micro = size(mp.Tabs, 1)
    # The selected widths already include any refinement scaling.
    luse_local_Δ = length(Δelem_filter) == nelem && nop > 0

    for iel = 1:nelem
        Δ_effective = luse_local_Δ ? Δelem_filter[iel]/nop : calculate_effective_delta(Δ, ad_lvl[iel])
        for k = 1:ngl, j = 1:ngl, i=1:ngl
            ip = connijk[iel,i,j,k]

            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,k,:]),
                             SOL_VARS_TYPE)
        end

        if sgs isa AbstractSGSModel
            compute_sgs_cache!(sgs, uprimitive, mp, uaux,
                               ngl, dψ,
                               dξdx, dξdy, dξdz,
                               dηdx, dηdy, dηdz,
                               dζdx, dζdy, dζdz,
                               connijk_mesh, iel, Δ_effective^2,
                               micro, SD)
        end

        for ieq = 1:neqs
            _expansion_visc!(rhs_diffξ_el,
                             rhs_diffη_el,
                             rhs_diffζ_el,
                             uprimitive,
                             visc_coeff,
                             ω,
                             ngl,
                             dψ,
                             Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             rhs_el, iel, ieq,
                             connijk_mesh,
                             coords,
                             poin_in_bdy_face, elem_to_face,
                             bdy_face_type,
                             sgs,
                             QT, VT, SD, AD
                             )

        end
    end
    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el .+ rhs_diffζ_el)
end

# Function barrier for the 3D DynSGS viscous assembly — the 3D twin of
# _viscous_rhs_el_2d_dsgs!. μ_dsgs[iel, ieq] already carries the
# per-equation coefficient compute_dsgs_viscosity!(::DSGS, ::NSD_3D) set:
#   ieq = 1     : 0 (Marras eq. 10 drops mass diffusion)
#   ieq = 2,3,4 : ρ̄ν on the three momenta
#   ieq = 5     : ρ̄ν·Pr/(γ-1) on ρθ
#   ieq ≥ 6     : ν on a passive tracer
# so this loop unpacks the element's column into the visc_coeff_dsgs
# scratch and hands it to the generic 3D _expansion_visc!, which applies
# ∇·(coeff ∇q) slot by slot on the primitives of user_primitives!.
function _viscous_rhs_el_3d_dsgs!(uaux, qe, uprimitive,
                                  rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                                  rhs_diff_el,
                                  visc_coeff_dsgs, μ_dsgs, ω,
                                  ngl, dψ, Je,
                                  dξdx, dξdy, dξdz,
                                  dηdx, dηdy, dηdz,
                                  dζdx, dζdy, dζdz,
                                  rhs_el, connijk_mesh,
                                  coords, poin_in_bdy_face,
                                  elem_to_face, bdy_face_type,
                                  nelem, neqs,
                                  connijk, QT, AD, SOL_VARS_TYPE;
                                  lref_prim::Bool = false)

    # lref_prim (TOTAL variables with :dsgs_reference): diffuse the DEPARTURE of the
    # primitives from those of the reference state qe, as the PERT form does. Diffusing
    # the full primitives acts on the curvature of the stratified background (hl, θ, qt
    # of a hydrostatic column): a residual-based ν of O(10³-10⁴) m²/s while the flow
    # spins up then heats/cools the column spuriously (measured on Lasher-Trapp, TOTAL
    # moist: ∂ₜ(ρhl) ~ 500 W m⁻³ within three stages against 1.5 W m⁻³ of forcing, and a
    # blow-up at 0.9 s, where PERT stays at ~55). The Smagorinsky ν is ~0 at rest, which
    # is why TOTAL+SMAG does not see it.
    prim_e = lref_prim ? zeros(eltype(uaux), size(uprimitive, 4)) : nothing

    for iel = 1:nelem
        for ieq = 1:neqs
            visc_coeff_dsgs[ieq] = μ_dsgs[iel, ieq]
        end

        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j,k]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,k,:]),
                             SOL_VARS_TYPE)
            if lref_prim
                user_primitives!(@view(qe[ip,:]), @view(qe[ip,:]), prim_e, SOL_VARS_TYPE)
                for ieq = 2:neqs
                    uprimitive[i,j,k,ieq] -= prim_e[ieq]
                end
            end
        end

        for ieq = 1:neqs
            _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                             uprimitive,
                             visc_coeff_dsgs,
                             ω,
                             ngl, dψ, Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             rhs_el, iel, ieq,
                             connijk_mesh,
                             coords,
                             poin_in_bdy_face, elem_to_face, bdy_face_type,
                             nothing,
                             QT, DSGS(), NSD_3D(), AD)
        end
    end
    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el .+ rhs_diffζ_el)
end


function _expansion_inviscid!(u, params, iel, ::CL, QT::Inexact, SD::NSD_1D, AD::FD)

    ngl   = params.mesh.ngl
    neqs  = params.neqs
    npoin = params.mesh.npoin

    for ieq = 1:neqs
        for i = 1:ngl
            ip = params.mesh.connijk[iel,i,1]
            if (ip < npoin)
                params.RHS[ip,ieq] = 0.5*(u[ip+1] - u[ip])/(params.mesh.Δx[ip])
            end
        end
    end
    nothing
end


#
# 1D volume term.
#
# WHY THE SOURCE CARRIES Je AND THE FLUX DOES NOT.
#
# What leaves this routine is DSS-assembled and then divided by the lumped
# mass matrix M[i] = Je[iel,i]*ω[i] (build_mass_matrix!, NSD_1D). So each
# term has to be weighted by ω*Je to survive that division as itself:
#
#   source:  ω[i]*Je[iel,i]*S[i,ieq]  / (Je*ω[i])  =  S            ✓
#
# The flux is the exception, and only in 1D. The 2D/3D kernels form dF/dx
# explicitly (dFdξ*dξdx + …) and then weight by ω*Jac. Here dF/dx is
# dFdξ*dξdx with dξdx = 1/Je, so the ω*Je weighting would immediately cancel
# the 1/Je back out — ω*Je*(dFdξ/Je) is just ω*dFdξ, which is what is
# written:
#
#   flux:    ω[i]*dFdξ                / (Je*ω[i])  =  dFdξ/Je = dF/dx   ✓
#
# That cancellation is why Je never appeared in this routine at all until
# now, and it is exactly how the source came to be missing it: the source
# has no dξdx to cancel against, so leaving Je out scaled it by 1/Je, i.e.
# by 2/Δx. Every other spatial dimension and both GPU kernels got this
# right; 1D (here, _expansion_inviscid_laguerre! and _build_rhs_gpu_v0!)
# did not, and no CI case exercised a 1D source that was not an empirically
# tuned sponge, so nothing caught it. See problems/Elasticity/README.md.
#
function _expansion_inviscid!(u, neqs, ngl,
                              dψ, ω,
                              F, S,
                              Je,
                              rhs_el,
                              iel, ::CL, QT::Inexact, SD::NSD_1D, AD::ContGal)
    for ieq = 1:neqs
        for i=1:ngl
            dFdξ = 0.0
            for k = 1:ngl
                dFdξ += dψ[k,i]*F[k,ieq]
            end
            rhs_el[iel,i,ieq] -= ω[i]*dFdξ - ω[i]*Je[iel,i]*S[i,ieq]
        end
    end
end

function _expansion_inviscid!(u, neqs, ngl,
                              dψ, ω,
                              F, S,
                              Je,
                              rhs_el,
                              iel, ::CL, QT::Inexact, SD::NSD_1D, AD::DiscGal)
    for ieq = 1:neqs
        for i = 1:ngl
            dFdξ = 0.0
            for k = 1:ngl
                dFdξ += dψ[k,i]*F[k,ieq]
            end
            rhs_el[iel,i,ieq] -= ω[i]*dFdξ - ω[i]*Je[iel,i]*S[i,ieq]  # identical to ContGal: volume weak form is discretization-agnostic
        end
    end
end

function _expansion_inviscid!(u, params, iel, ::CL, QT::Inexact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, neqs, ngl, dψ, ω,
                              F, G, S,
                              Je,
                              dξdx, dξdy,
                              dηdx, dηdy,
                              rhs_el, iel,
                              ::CL, QT::Inexact, SD::NSD_2D, AD::ContGal)

    for ieq=1:neqs
        for j=1:ngl
            ωj = ω[j]
            for i=1:ngl

                @inbounds begin
                    Jeij = Je[iel,i,j]
                    ωJac = ω[i]*ωj*Jeij

                    dFdξ = 0.0
                    dFdη = 0.0
                    dGdξ = 0.0
                    dGdη = 0.0
                    @turbo for k = 1:ngl
                        dFdξ += dψ[k,i]*F[k,j,ieq]
                        dFdη += dψ[k,j]*F[i,k,ieq]
                        
                        dGdξ += dψ[k,i]*G[k,j,ieq]
                        dGdη += dψ[k,j]*G[i,k,ieq]
                    end
                    dξdx_ij = dξdx[iel,i,j]
                    dξdy_ij = dξdy[iel,i,j]
                    dηdx_ij = dηdx[iel,i,j]
                    dηdy_ij = dηdy[iel,i,j]
                    
                    dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij
                    dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij

                    rhs_el[iel,i,j,ieq] -=  ωJac*((dFdx + dGdy) - S[i,j,ieq])
                end
            end
        end
    end
end

#
# Flux-differencing volume expansion
# (M. Artiano, ported from ma/ab_dev).
#
# fluxaux[ip,:] holds the per-node auxiliary state written by
# user_fluxaux! (primitive variables plus e.g. log(ρ), log(p), ρθ^(γ-1)
# whenever the two-point flux needs logarithmic/Stolarsky means), and
# flux_turbo(aux_l, aux_r, volume_flux_type, SD) evaluates the symmetric
# two-point volume flux (kennedy_gruber, ranocha, shima_et_al, chandrashekar, artiano_*, central_*).
# Both are defined in volume_fluxes_2d.jl and volume_fluxes_3d.jl.
#
# The accumulators are local SVectors (flux_turbo returns SVectors), so
# the hot loop is fully type-stable and allocation-free — the scratch
# arrays (dFdξ/dFdη/...) of the original ma/ab_dev implementation are
# not needed here.
#
function _expansion_inviscid_flux_differencing!(u, neqs, ngl, dψ, ω,
                                  S,
                                  Je,
                                  dξdx, dξdy,
                                  dηdx, dηdy,
                                  rhs_el, iel,
                                  fluxaux, connijk,
                                  volume_flux_type,
                                  ::CL, QT::Inexact, SD::NSD_2D, AD::ContGal)

    for j=1:ngl
        ωj = ω[j]
        for i=1:ngl

            @inbounds begin
                ip    = connijk[iel,i,j]
                Je_ij = Je[iel,i,j]

                aux_ij = @view(fluxaux[ip,:])

                # The contravariant vectors Je*∇ξ, Je*∇η are averaged between (i,j)
                # and each partner node (the 1/2 cancels the 2 of 2*D): this keeps
                # the split form conservative and KEP/EC on curved elements.
                Jξx_ij = Je_ij*dξdx[iel,i,j]
                Jξy_ij = Je_ij*dξdy[iel,i,j]
                Jηx_ij = Je_ij*dηdx[iel,i,j]
                Jηy_ij = Je_ij*dηdy[iel,i,j]

                # k = 1 seeds the SVector accumulator, k = 2:ngl accumulates:
                kjp = connijk[iel,1,j]
                ikp = connijk[iel,i,1]
                F_kj, G_kj = flux_turbo(aux_ij, @view(fluxaux[kjp,:]), volume_flux_type, SD)
                F_ik, G_ik = flux_turbo(aux_ij, @view(fluxaux[ikp,:]), volume_flux_type, SD)
                divF = (dψ[1,i]*(Jξx_ij + Je[iel,1,j]*dξdx[iel,1,j]))*F_kj +
                       (dψ[1,i]*(Jξy_ij + Je[iel,1,j]*dξdy[iel,1,j]))*G_kj +
                       (dψ[1,j]*(Jηx_ij + Je[iel,i,1]*dηdx[iel,i,1]))*F_ik +
                       (dψ[1,j]*(Jηy_ij + Je[iel,i,1]*dηdy[iel,i,1]))*G_ik
                for k = 2:ngl
                    kjp = connijk[iel,k,j]
                    ikp = connijk[iel,i,k]
                    F_kj, G_kj = flux_turbo(aux_ij, @view(fluxaux[kjp,:]), volume_flux_type, SD)
                    F_ik, G_ik = flux_turbo(aux_ij, @view(fluxaux[ikp,:]), volume_flux_type, SD)
                    divF += (dψ[k,i]*(Jξx_ij + Je[iel,k,j]*dξdx[iel,k,j]))*F_kj +
                            (dψ[k,i]*(Jξy_ij + Je[iel,k,j]*dξdy[iel,k,j]))*G_kj +
                            (dψ[k,j]*(Jηx_ij + Je[iel,i,k]*dηdx[iel,i,k]))*F_ik +
                            (dψ[k,j]*(Jηy_ij + Je[iel,i,k]*dηdy[iel,i,k]))*G_ik
                end

                ωij = ω[i]*ωj
                for ieq=1:neqs
                    rhs_el[iel,i,j,ieq] -= ωij*(divF[ieq] - Je_ij*S[i,j,ieq])
                end
            end
        end
    end
end

function _expansion_inviscid_flux_differencing!(u, neqs, ngl, dψ, ω,
                                  S,
                                  Je,
                                  dξdx, dξdy, dξdz,
                                  dηdx, dηdy, dηdz,
                                  dζdx, dζdy, dζdz,
                                  rhs_el, iel,
                                  fluxaux, connijk,
                                  volume_flux_type,
                                  ::CL, QT::Inexact, SD::NSD_3D, AD::ContGal)

    for k=1:ngl
        ωk = ω[k]
        for j=1:ngl
            ωj = ω[j]
            for i=1:ngl

                @inbounds begin
                    ip   = connijk[iel,i,j,k]
                    ωJac = ω[i]*ωj*ωk*Je[iel,i,j,k]

                    aux_ijk = @view(fluxaux[ip,:])

                    # m = 1 seeds the SVector accumulators, m = 2:ngl accumulates:
                    mjk = connijk[iel,1,j,k]
                    imk = connijk[iel,i,1,k]
                    ijm = connijk[iel,i,j,1]
                    Fξ, Gξ, Hξ = flux_turbo(aux_ijk, @view(fluxaux[mjk,:]), volume_flux_type, SD)
                    Fη, Gη, Hη = flux_turbo(aux_ijk, @view(fluxaux[imk,:]), volume_flux_type, SD)
                    Fζ, Gζ, Hζ = flux_turbo(aux_ijk, @view(fluxaux[ijm,:]), volume_flux_type, SD)
                    dFdξ = (2.0*dψ[1,i])*Fξ
                    dGdξ = (2.0*dψ[1,i])*Gξ
                    dHdξ = (2.0*dψ[1,i])*Hξ
                    dFdη = (2.0*dψ[1,j])*Fη
                    dGdη = (2.0*dψ[1,j])*Gη
                    dHdη = (2.0*dψ[1,j])*Hη
                    dFdζ = (2.0*dψ[1,k])*Fζ
                    dGdζ = (2.0*dψ[1,k])*Gζ
                    dHdζ = (2.0*dψ[1,k])*Hζ
                    for m = 2:ngl
                        mjk = connijk[iel,m,j,k]
                        imk = connijk[iel,i,m,k]
                        ijm = connijk[iel,i,j,m]
                        Fξ, Gξ, Hξ = flux_turbo(aux_ijk, @view(fluxaux[mjk,:]), volume_flux_type, SD)
                        Fη, Gη, Hη = flux_turbo(aux_ijk, @view(fluxaux[imk,:]), volume_flux_type, SD)
                        Fζ, Gζ, Hζ = flux_turbo(aux_ijk, @view(fluxaux[ijm,:]), volume_flux_type, SD)
                        dFdξ += (2.0*dψ[m,i])*Fξ
                        dGdξ += (2.0*dψ[m,i])*Gξ
                        dHdξ += (2.0*dψ[m,i])*Hξ
                        dFdη += (2.0*dψ[m,j])*Fη
                        dGdη += (2.0*dψ[m,j])*Gη
                        dHdη += (2.0*dψ[m,j])*Hη
                        dFdζ += (2.0*dψ[m,k])*Fζ
                        dGdζ += (2.0*dψ[m,k])*Gζ
                        dHdζ += (2.0*dψ[m,k])*Hζ
                    end

                    dξdx_ijk = dξdx[iel,i,j,k]
                    dξdy_ijk = dξdy[iel,i,j,k]
                    dξdz_ijk = dξdz[iel,i,j,k]
                    dηdx_ijk = dηdx[iel,i,j,k]
                    dηdy_ijk = dηdy[iel,i,j,k]
                    dηdz_ijk = dηdz[iel,i,j,k]
                    dζdx_ijk = dζdx[iel,i,j,k]
                    dζdy_ijk = dζdy[iel,i,j,k]
                    dζdz_ijk = dζdz[iel,i,j,k]

                    dFdx = dFdξ*dξdx_ijk + dFdη*dηdx_ijk + dFdζ*dζdx_ijk
                    dGdy = dGdξ*dξdy_ijk + dGdη*dηdy_ijk + dGdζ*dζdy_ijk
                    dHdz = dHdξ*dξdz_ijk + dHdη*dηdz_ijk + dHdζ*dζdz_ijk

                    for ieq=1:neqs
                        rhs_el[iel,i,j,k,ieq] -= ωJac*((dFdx[ieq] + dGdy[ieq] + dHdz[ieq]) - S[i,j,k,ieq])
                    end
                end
            end
        end
    end
end

function _expansion_inviscid!(u, neqs, ngl, dψ, ω,
                              F, G, S,
                              Je,
                              dξdx, dξdy,
                              dηdx, dηdy,
                              rhs_el, iel,
                              CLT::CL, QT::Inexact, SD::NSD_2D, AD::DiscGal)
    # The volume weak form is discretization-agnostic — delegate to the ContGal
    # body rather than copying the ~110-line metric-terms kernel (same idiom as
    # matrix_wrapper(::DiscGal)).
    _expansion_inviscid!(u, neqs, ngl, dψ, ω, F, G, S, Je,
                         dξdx, dξdy, dηdx, dηdy, rhs_el, iel,
                         CLT, QT, SD, ContGal())
end

function _expansion_inviscid!(u, neqs, ngl, dψ, ω,
                              F, G, H, S,
                              Je,
                              dξdx, dξdy, dξdz,
                              dηdx, dηdy, dηdz,
                              dζdx, dζdy, dζdz,
                              rhs_el, iel,
                              connijk,
                              coords,
                              poin_in_bdy_face,
                              elem_to_face,
                              bdy_face_type,
                              ::CL, QT::Inexact, SD::NSD_3D, AD::ContGal)
    
    for ieq=1:neqs
        for k=1:ngl
            for j=1:ngl

                ωj = ω[j]
                ωk = ω[k]
                ωjk = ωj * ωk
                
                for i=1:ngl

                    @inbounds begin
                        Je_ijk = Je[iel,i,j,k]
                        ωJac = ω[i] * ωjk * Je_ijk
                        
                        dFdξ = 0.0
                        dFdη = 0.0
                        dFdζ = 0.0
                        
                        dGdξ = 0.0
                        dGdη = 0.0
                        dGdζ = 0.0

                        dHdξ = 0.0
                        dHdη = 0.0
                        dHdζ = 0.0
                        @turbo for m = 1:ngl
                            dFdξ += dψ[m,i]*F[m,j,k,ieq]
                            dFdη += dψ[m,j]*F[i,m,k,ieq]
                            dFdζ += dψ[m,k]*F[i,j,m,ieq]
                            
                            dGdξ += dψ[m,i]*G[m,j,k,ieq]
                            dGdη += dψ[m,j]*G[i,m,k,ieq]
                            dGdζ += dψ[m,k]*G[i,j,m,ieq]
                            
                            dHdξ += dψ[m,i]*H[m,j,k,ieq]
                            dHdη += dψ[m,j]*H[i,m,k,ieq]
                            dHdζ += dψ[m,k]*H[i,j,m,ieq]
                        end
                        dξdx_ij = dξdx[iel,i,j,k]
                        dξdy_ij = dξdy[iel,i,j,k]
                        dξdz_ij = dξdz[iel,i,j,k]
                        
                        dηdx_ij = dηdx[iel,i,j,k]
                        dηdy_ij = dηdy[iel,i,j,k]
                        dηdz_ij = dηdz[iel,i,j,k]

                        dζdx_ij = dζdx[iel,i,j,k]
                        dζdy_ij = dζdy[iel,i,j,k]
                        dζdz_ij = dζdz[iel,i,j,k]
                        
                        dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij + dFdζ*dζdx_ij
                        dGdx = dGdξ*dξdx_ij + dGdη*dηdx_ij + dGdζ*dζdx_ij
                        dHdx = dHdξ*dξdx_ij + dHdη*dηdx_ij + dHdζ*dζdx_ij

                        dFdy = dFdξ*dξdy_ij + dFdη*dηdy_ij + dFdζ*dζdy_ij
                        dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij + dGdζ*dζdy_ij
                        dHdy = dHdξ*dξdy_ij + dHdη*dηdy_ij + dHdζ*dζdy_ij
                        
                        dFdz = dFdξ*dξdz_ij + dFdη*dηdz_ij + dFdζ*dζdz_ij
                        dGdz = dGdξ*dξdz_ij + dGdη*dηdz_ij + dGdζ*dζdz_ij
                        dHdz = dHdξ*dξdz_ij + dHdη*dηdz_ij + dHdζ*dζdz_ij
                        
                        auxi = ωJac*((dFdx + dGdy + dHdz) - S[i,j,k,ieq])
                        rhs_el[iel,i,j,k,ieq] -= auxi
                    end
                end
            end
        end
    end
end

function _expansion_inviscid!(u, params, iel, ::CL, QT::Exact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, params, iel, ::CL, QT::Exact, SD::NSD_2D, AD::ContGal)
    
    N    = params.mesh.ngl
    Q    = N + 1
    neqs = params.neqs
    
    for ieq=1:neqs
        for l=1:Q
            ωl = ω[l]
            for k=1:Q
                @inbounds begin
                    Je_kl = Je[iel,k,l]
                    ωJac = ω[k] * ωl * Je_kl
                    
                    dFdξ = 0.0
                    dFdη = 0.0
                    dGdξ = 0.0
                    dGdη = 0.0
                    for n = 1:N
                        for m = 1:N
                            dFdξ += params.basis.dψ[m,k]* params.basis.ψ[n,l]*params.F[m,n,ieq]
                            dFdη +=  params.basis.ψ[m,k]*params.basis.dψ[n,l]*params.F[m,n,ieq]
                            
                            dGdξ += params.basis.dψ[m,k]* params.basis.ψ[n,l]*params.G[m,n,ieq]
                            dGdη +=  params.basis.ψ[m,k]*params.basis.dψ[n,l]*params.G[m,n,ieq]
                        end
                    end
                    
                    dξdx_kl = params.metrics.dξdx[iel,k,l]
                    dξdy_kl = params.metrics.dξdy[iel,k,l]
                    dηdx_kl = params.metrics.dηdx[iel,k,l]
                    dηdy_kl = params.metrics.dηdy[iel,k,l]
                    for j = 1:N
                        for i = 1:N
                            dFdx = dFdξ*dξdx_kl + dFdη*dηdx_kl
                            dGdx = dGdξ*dξdx_kl + dGdη*dηdx_kl

                            dFdy = dFdξ*dξdy_kl + dFdη*dηdy_kl
                            dGdy = dGdξ*dξdy_kl + dGdη*dηdy_kl
                            
                            auxi = ωJac*params.basis.ψ[i,k]*params.basis.ψ[j,l]*((dFdx + dGdy) - params.S[i,j,ieq])
                            params.rhs_el[iel,i,j,ieq] -= auxi
                        end
                    end
                end
            end
        end
    end
end

function _expansion_inviscid!(u, params, iel, ::NCL, QT::Inexact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, params, iel, ::NCL, QT::Inexact, SD::NSD_2D, AD::ContGal)

    neqs = params.neqs
    ngl  = params.mesh.ngl
    
    for ieq=1:neqs
        for j=1:ngl
            ωj = ω[j]
            for i=1:ngl

                @inbounds begin
                    Je_ij = Je[iel,i,j]                
                    ωJac  = ω[i]*ωj*Je_ij
                    
                    dFdξ = 0.0; dFdη = 0.0
                    dGdξ = 0.0; dGdη = 0.0
                    dpdξ = 0.0; dpdη = 0.0               
                    for k = 1:ngl
                        dFdξ += params.basis.dψ[k,i]*params.F[k,j,ieq]
                        dFdη += params.basis.dψ[k,j]*params.F[i,k,ieq]
                        
                        dGdξ += params.basis.dψ[k,i]*params.G[k,j,ieq]
                        dGdη += params.basis.dψ[k,j]*params.G[i,k,ieq]
                        
                        dpdξ += params.basis.dψ[k,i]*params.uprimitive[k,j,params.neqs+1]
                        dpdη += params.basis.dψ[k,j]*params.uprimitive[i,k,params.neqs+1]
                    end
                    dξdx_ij = params.metrics.dξdx[iel,i,j]
                    dξdy_ij = params.metrics.dξdy[iel,i,j]
                    dηdx_ij = params.metrics.dηdx[iel,i,j]
                    dηdy_ij = params.metrics.dηdy[iel,i,j]
                    
                    dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij            
                    dFdy = dFdξ*dξdy_ij + dFdη*dηdy_ij

                    dGdx = dGdξ*dξdx_ij + dGdη*dηdx_ij            
                    dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij
                    
                    dpdx = dpdξ*dξdx_ij + dpdη*dηdx_ij            
                    dpdy = dpdξ*dξdy_ij + dpdη*dηdy_ij

                    ρij = params.uprimitive[i,j,1]
                    uij = params.uprimitive[i,j,2]
                    vij = params.uprimitive[i,j,3]
                    
                    if (ieq == 1)
                        auxi = ωJac*(dFdx + dGdy)
                    elseif(ieq == 2)
                        auxi = ωJac*(uij*dFdx + vij*dGdy + dpdx/ρij)
                    elseif(ieq == 3)
                        auxi = ωJac*(uij*dFdx + vij*dGdy + dpdy/ρij - params.S[i,j,ieq])
                    elseif(ieq == 4)
                        auxi = ωJac*(uij*dFdx + vij*dGdy)
                    end
                    
                    params.rhs_el[iel,i,j,ieq] -= auxi
                end
            end
        end
    end        
end


function _expansion_inviscid!(u, params, iel, ::NCL, QT::Exact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, params, iel, ::NCL, QT::Exact, SD::NSD_2D, AD::ContGal)

    N = params.mesh.ngl
    Q = N + 1
    
    for l=1:Q
        ωl = ω[l]
        for k=1:Q

            @inbounds begin
                ωJac = ω[k]*ωl*Je[ie,k,l]
                
                dρudξ = 0.0; dρudη = 0.0
                dρvdξ = 0.0; dρvdη = 0.0
                dudξ  = 0.0; dudη  = 0.0
                dvdξ  = 0.0; dvdη  = 0.0
                dθdξ  = 0.0; dθdη  = 0.0
                dpdξ  = 0.0; dpdη  = 0.0         
                
                ρkl = 0.0; ukl = 0.0; vkl = 0.0; Skl = 0.0
                for n=1:N
                    for m=1:N
                        ψmk = params.basis.ψ[m,k]
                        ψnl = params.basis.ψ[n,l]
                        
                        dψmk_ψnl = params.basis.dψ[m,k]* params.basis.ψ[n,l]
                        ψmk_dψnl = params.basis.ψ[m,k]*params.basis.dψ[n,l]
                        
                        dρudξ += dψmk_ψnl*params.F[m,n,1]
                        dρudη +=  ψmk_dψnl*params.F[m,n,1]
                        
                        dρvdξ += dψmk_ψnl*params.G[m,n,1]
                        dρvdη +=  ψmk_dψnl*params.G[m,n,1]
                        
                        dudξ += dψmk_ψnl*params.uprimitive[m,n,2]
                        dudη +=  ψmk_dψnl*params.uprimitive[m,n,2]

                        dvdξ += dψmk_ψnl*params.uprimitive[m,n,3]
                        dvdη +=  ψmk_dψnl*params.uprimitive[m,n,3]
                        
                        dθdξ += dψmk_ψnl*params.uprimitive[m,n,4]
                        dθdη +=  ψmk_dψnl*params.uprimitive[m,n,4]

                        dpdξ += dψmk_ψnl*params.uprimitive[m,n,params.neqs+1]
                        dpdη +=  ψmk_dψnl*params.uprimitive[m,n,params.neqs+1]

                        ρkl += ψmk*ψnl*params.uprimitive[m,n,1]
                        ukl += ψmk*ψnl*params.uprimitive[m,n,2]
                        vkl += ψmk*ψnl*params.uprimitive[m,n,3]
                        Skl += ψmk*ψnl*params.S[m,n,3]
                    end
                end

                dξdx_kl = params.metrics.dξdx[iel,k,l]
                dξdy_kl = params.metrics.dξdy[iel,k,l]
                dηdx_kl = params.metrics.dηdx[iel,k,l]
                dηdy_kl = params.metrics.dηdy[iel,k,l]
                
                dρudx = dρudξ*dξdx_kl + dρudη*dηdx_kl            
                dρudy = dρudξ*dξdy_kl + dρudη*dηdy_kl
                dρvdx = dρvdξ*dξdx_kl + dρvdη*dηdx_kl            
                dρvdy = dρvdξ*dξdy_kl + dρvdη*dηdy_kl
                
                dudx = dudξ*dξdx_kl + dudη*dηdx_kl            
                dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                
                dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl            
                dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl
                
                dθdx = dθdξ*dξdx_kl + dθdη*dηdx_kl            
                dθdy = dθdξ*dξdy_kl + dθdη*dηdy_kl

                dpdx = dpdξ*dξdx_kl + dpdη*dηdx_kl            
                dpdy = dpdξ*dξdy_kl + dpdη*dηdy_kl


                for j=1:N
                    for i=1:N

                        ψikψjl = params.basis.ψ[i,k]*params.basis.ψ[j,l]
                        
                        params.rhs_el[iel,i,j,1] -= ψikψjl*ωJac*(dρudx + dρvdy)
                        
                        params.rhs_el[iel,i,j,2] -= ψikψjl*ωJac*(ukl*dudx + vkl*dudy + dpdx/ρkl)
                        params.rhs_el[iel,i,j,3] -= ψikψjl*ωJac*(ukl*dvdx + vkl*dvdy + dpdy/ρkl - Skl)
                        params.rhs_el[iel,i,j,4] -= ψikψjl*ωJac*(ukl*dθdx + vkl*dθdy)
                    end
                end
            end
        end
    end
end


function _expansion_visc!(rhs_diffξ_el, uprimitiveieq, visc_coeffieq, ω,
                          ngl, dψ, Je, dξdx, inputs, rhs_el, iel, ieq,
                          QT::Inexact, VT::AV, SD::NSD_1D, ::ContGal; Δ=1.0, lrichardson=false)

    # Weak form  -∫(dψ_i/dx) μ (dq/dx) dx
    #   = -Σ_k ωJac_k · (dξ/dx)_k · μ · (dq/dx)_k · (dψ_i/dξ)_k
    # ωJac = ω · Je, Je = dx/dξ, (dξ/dx) is the metric coefficient.
    for k = 1:ngl
        ωJac    = ω[k]*Je[iel,k]
        dξdx_k  = dξdx[iel,k]

        dqdξ = 0.0
        @turbo for ii = 1:ngl
            dqdξ += dψ[ii,k]*uprimitiveieq[ii,ieq]
        end

        dqdx   = dqdξ*dξdx_k
        flux_x = visc_coeffieq[ieq]*dqdx

        integrand = ωJac*dξdx_k*flux_x

        @turbo for i = 1:ngl
            rhs_diffξ_el[iel,i,ieq] -= dψ[i,k]*integrand
        end
    end
end

# Marras-style Dynamic SGS (DSGS) for 1D: viscosity coefficient is a per-element
# scalar μ_el (precomputed by compute_dsgs_viscosity! before the visc loop), or,
# for the nodal form of the 1D MHD kernel, the vector of the element's nodal
# values (μ_el[k] at LGL node k: the C⁰ coefficient field evaluated at the
# quadrature point, so the flux ∂x(ν∂x q) is continuous across elements).
function _expansion_visc!(rhs_diffξ_el, uprimitiveieq, μ_el, ω,
                          ngl, dψ, Je, dξdx, inputs, rhs_el, iel, ieq,
                          QT::Inexact, VT::DSGS, SD::NSD_1D, ::ContGal; Δ=1.0, lrichardson=false)

    for k = 1:ngl
        ωJac    = ω[k]*Je[iel,k]
        dξdx_k  = dξdx[iel,k]

        dqdξ = 0.0
        @turbo for ii = 1:ngl
            dqdξ += dψ[ii,k]*uprimitiveieq[ii,ieq]
        end

        dqdx   = dqdξ*dξdx_k
        μ_k    = μ_el isa AbstractVector ? μ_el[k] : μ_el
        flux_x = μ_k*dqdx

        integrand = ωJac*dξdx_k*flux_x

        @turbo for i = 1:ngl
            rhs_diffξ_el[iel,i,ieq] -= dψ[i,k]*integrand
        end
    end
end


function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, uprimitiveieq, visc_coeffieq, ω,
                          mesh, basis, metrics, inputs, rhs_el, iel, ieq,
                          QT::Inexact, VT, SD::NSD_2D, ::FD)
    nothing
end

function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy,
                          dηdx, dηdy,
                          connijk,
                          inputs, rhs_el,
                          iel, ieq,
                          QT::Inexact, VT::AV, SD::NSD_2D, ::ContGal; Δ=1.0)

    # Total-energy form: the energy slot also needs the viscous-work term
    # ∂(τ_ij u_j)/∂x_i so momentum dissipation is returned to the energy
    # budget. ρθ has no such term, so the augmentation is gated off for it.
    add_tau_u = (ieq == 4) && (inputs[:energy_equation] != "theta") && !get(inputs, :dsgs_conserved, false)

    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Jekl = Je[iel,k,l]
                ωJac = ω[k]*ωl*Jekl

                dqdξ = 0.0
                dqdη = 0.0
                @turbo for ii = 1:ngl
                    dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                    dqdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                end
                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                auxi = dqdξ*dξdx_kl + dqdη*dηdx_kl
                dqdx = visc_coeffieq[ieq]*auxi

                auxi = dqdξ*dξdy_kl + dqdη*dηdy_kl
                dqdy = visc_coeffieq[ieq]*auxi

                flux_x = dqdx
                flux_y = dqdy

                if add_tau_u
                    dudξ = 0.0; dudη = 0.0
                    dvdξ = 0.0; dvdη = 0.0
                    @turbo for ii = 1:ngl
                        dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                        dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                        dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                        dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                    end
                    dudx = dudξ*dξdx_kl + dudη*dηdx_kl
                    dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                    dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
                    dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl
                    div_u = dudx + dvdy

                    μ     = visc_coeffieq[2]
                    τ_xx  = 2.0*μ*dudx - (2.0/3.0)*μ*div_u
                    τ_yy  = 2.0*μ*dvdy - (2.0/3.0)*μ*div_u
                    τ_xy  = μ*(dudy + dvdx)
                    u_loc = uprimitiveieq[k,l,2]
                    v_loc = uprimitiveieq[k,l,3]
                    flux_x += τ_xx*u_loc + τ_xy*v_loc
                    flux_y += τ_xy*u_loc + τ_yy*v_loc
                end

                ∇ξ∇u_kl = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                ∇η∇u_kl = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac

                @turbo for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]
                    
                    rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * ∇ξ∇u_kl
                    rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * ∇η∇u_kl
                end
            end
        end  
    end
end

#
# viscous RHS 2D
#
function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy,
                          dηdx, dηdy,
                          connijk,
                          inputs, rhs_el,
                          iel, ieq,
                          QT::Inexact, VT, SD::NSD_2D, ::ContGal; Δ=1.0, lrichardson=false, μnod=nothing, vargs...)

    Δ2    = Δ^2
    micro = size(Tabs, 1)

    # Conserved-form DynSGS: momentum takes the same ν∇q flux as every other slot.
    lcons = get(inputs, :dsgs_conserved, false)::Bool
    is_u_momentum  = (ieq == 2) && !lcons
    is_v_momentum  = (ieq == 3) && !lcons
    is_temperature = (ieq == 4)
    # hoisted out of the point loop: a Dict lookup per quadrature point
    # boxes its result and allocates
    add_tau_u = is_temperature && (inputs[:energy_equation] != "theta") && !lcons
    
    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Je_kl = Je[iel,k,l]
                ωJac  = ω[k]*ωl*Je_kl

                # DynSGS-MHD reference weight (SGS.jl, dsgs_ref_weight): the
                # case stores ρ_e in the spare slot of uprimitive and slots
                # 1-5 hold (q − q_e)/ρ_e, so the flux below is μρ_e∇(…).
                wgt = (dsgs_ref_weight[] && ieq <= 5) ? uprimitiveieq[k,l,end-1] : 1.0
                
                # Quantities for Smagorinsky 
                dudξ = 0.0; dudη = 0.0
                dvdξ = 0.0; dvdη = 0.0
                @turbo for ii = 1:ngl
                    dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                    dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                    dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                    dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                end
                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                #u
                dudx = dudξ*dξdx_kl + dudη*dηdx_kl
                dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                
                #v
                dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
                dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl

                #∇⋅u
                div_u = dudx + dvdy

                if is_u_momentum
                    # USE EFFECTIVE VISCOSITY
                    effective_viscosity =  (μnod === nothing ? SGS_diffusion(visc_coeffieq, ieq,
                                                         uprimitiveieq[k,l,1],
                                                         dudx, dvdy, dudy, dvdx,
                                                         PHYS_CONST, Δ2,
                                                         VT, SD) : μnod[k,l,ieq])*wgt

                    τ_xx = 2.0 * effective_viscosity * dudx - (2.0/3.0) * effective_viscosity * div_u
                    τ_xy = effective_viscosity * (dudy + dvdx)
                    flux_x = τ_xx
                    flux_y = τ_xy


                elseif is_v_momentum
                    # USE EFFECTIVE VISCOSITY
                    effective_viscosity =  (μnod === nothing ? SGS_diffusion(visc_coeffieq, ieq,
                                                         uprimitiveieq[k,l,1],
                                                         dudx, dvdy, dudy, dvdx,
                                                         PHYS_CONST, Δ2,
                                                         VT, SD) : μnod[k,l,ieq])*wgt
                    
                    τ_xy = effective_viscosity * (dudy + dvdx)
                    τ_yy = 2.0 * effective_viscosity * dvdy - (2.0/3.0) * effective_viscosity * div_u
                    flux_x = τ_xy
                    flux_y = τ_yy

                    
                elseif is_temperature

                    if (micro == 1)
                        # Dry: gradient of potential temperature θ
                        dθdξ = 0.0; dθdη = 0.0
                        @turbo for ii = 1:ngl
                            dθdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                            dθdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                        end
                        dθdx = dθdξ*dξdx_kl + dθdη*dηdx_kl
                        dθdy = dθdξ*dξdy_kl + dθdη*dηdy_kl

                        effective_diffusivity = (μnod === nothing ? SGS_diffusion(visc_coeffieq, ieq,
                                                              uprimitiveieq[k,l,1],
                                                              dudx, dvdy, dudy, dvdx,
                                                              PHYS_CONST, Δ2,
                                                              VT, SD) : μnod[k,l,ieq])*wgt
                        if dsgs_split_energy[]
                            # Conserved-form DynSGS-MHD with Nazarov's κ (SGS.jl,
                            # dsgs_split_energy): slot 4 holds the non-thermal
                            # energy departure, diffused with the ρv slot's ν so
                            # that its magnetic/kinetic fluxes match the B and ρv
                            # Laplacians; the spare slot `end` holds the thermal
                            # part, diffused with this slot's coefficient.
                            nsl   = size(uprimitiveieq, 3)   # (@turbo cannot index with `end`)
                            dEtdξ = 0.0; dEtdη = 0.0
                            @turbo for ii = 1:ngl
                                dEtdξ += dψ[ii,k]*uprimitiveieq[ii,l,nsl]
                                dEtdη += dψ[ii,l]*uprimitiveieq[k,ii,nsl]
                            end
                            dEtdx = dEtdξ*dξdx_kl + dEtdη*dηdx_kl
                            dEtdy = dEtdξ*dξdy_kl + dEtdη*dηdy_kl
                            ν_nth = (μnod === nothing ? visc_coeffieq[2] : μnod[k,l,2])*wgt
                            flux_x = ν_nth * dθdx + effective_diffusivity * dEtdx
                            flux_y = ν_nth * dθdy + effective_diffusivity * dEtdy
                        else
                            flux_x = effective_diffusivity * dθdx
                            flux_y = effective_diffusivity * dθdy
                        end

                        # Total-energy equation: also add the viscous-work term τ·u so that
                        # the SGS-momentum dissipation is consistently returned to the energy
                        # budget. Skip for the θ form where the ρθ equation has no τ·u term.
                        if add_tau_u
                            effective_viscosity = (μnod === nothing ? SGS_diffusion(visc_coeffieq, 2,
                                                                uprimitiveieq[k,l,1],
                                                                dudx, dvdy, dudy, dvdx,
                                                                PHYS_CONST, Δ2,
                                                                inputs,
                                                                VT, SD) : μnod[k,l,2])
                            τ_xx = 2.0 * effective_viscosity * dudx - (2.0/3.0) * effective_viscosity * div_u
                            τ_yy = 2.0 * effective_viscosity * dvdy - (2.0/3.0) * effective_viscosity * div_u
                            τ_xy = effective_viscosity * (dudy + dvdx)
                            u_loc = uprimitiveieq[k,l,2]
                            v_loc = uprimitiveieq[k,l,3]
                            flux_x += τ_xx * u_loc + τ_xy * v_loc
                            flux_y += τ_xy * u_loc + τ_yy * v_loc

                            # Resistive work η B·∇B (Dao & Nazarov 2022, eq. 4.4, written
                            # for the component-Laplacian induction term ∇·(η∇B) of this
                            # kernel): the magnetic energy that the B slots remove
                            # reappears as Joule heat, so the total energy is conserved
                            # by the physical-form DynSGS-MHD operator exactly as the
                            # kinetic energy is through τ·u above. η is the B-slot
                            # coefficient (kinematic, never ρ-scaled).
                            if VT isa DSGS_MHD && size(uprimitiveieq, 3) >= 9
                                η = visc_coeffieq[6]
                                dBxdξ = 0.0; dBxdη = 0.0
                                dBydξ = 0.0; dBydη = 0.0
                                dBzdξ = 0.0; dBzdη = 0.0
                                @turbo for ii = 1:ngl
                                    dBxdξ += dψ[ii,k]*uprimitiveieq[ii,l,6]
                                    dBxdη += dψ[ii,l]*uprimitiveieq[k,ii,6]
                                    dBydξ += dψ[ii,k]*uprimitiveieq[ii,l,7]
                                    dBydη += dψ[ii,l]*uprimitiveieq[k,ii,7]
                                    dBzdξ += dψ[ii,k]*uprimitiveieq[ii,l,8]
                                    dBzdη += dψ[ii,l]*uprimitiveieq[k,ii,8]
                                end
                                dBxdx = dBxdξ*dξdx_kl + dBxdη*dηdx_kl
                                dBxdy = dBxdξ*dξdy_kl + dBxdη*dηdy_kl
                                dBydx = dBydξ*dξdx_kl + dBydη*dηdx_kl
                                dBydy = dBydξ*dξdy_kl + dBydη*dηdy_kl
                                dBzdx = dBzdξ*dξdx_kl + dBzdη*dηdx_kl
                                dBzdy = dBzdξ*dξdy_kl + dBzdη*dηdy_kl
                                Bx_loc = uprimitiveieq[k,l,6]
                                By_loc = uprimitiveieq[k,l,7]
                                Bz_loc = uprimitiveieq[k,l,8]
                                flux_x += η*(Bx_loc*dBxdx + By_loc*dBydx + Bz_loc*dBzdx)
                                flux_y += η*(Bx_loc*dBxdy + By_loc*dBydy + Bz_loc*dBzdy)
                            end
                        end

                    elseif (micro > 1)
                        # Moist: gradient of liquid-water static energy hl
                        cp   = PHYS_CONST.cp
                        Lc   = PHYS_CONST.Lc
                        Rvap = PHYS_CONST.Rvap
                        g    = PHYS_CONST.g
                        ip   = connijk[iel, k, l]

                        dhldξ = 0.0; dhldη = 0.0
                        @turbo for ii = 1:ngl
                            dhldξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                            dhldη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                        end
                        dhldx = dhldξ*dξdx_kl + dhldη*dηdx_kl
                        dhldy = dhldξ*dξdy_kl + dhldη*dηdy_kl

                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq,
                                                              uprimitiveieq[k,l,1],
                                                              dudx, dvdy, dudy, dvdx,
                                                              PHYS_CONST, Δ2,
                                                              VT, SD)

                        if lrichardson
                            T_ref = Tabs[ip]
                            γ     = (Lc^2 * qs[ip]) / (Rvap * cp * T_ref^2)

                            dqndξ = 0.0; dqndη = 0.0
                            @turbo for ii = 1:ngl
                                dqndξ += dψ[ii,k]*qn[connijk[iel,ii,l]]
                                dqndη += dψ[ii,l]*qn[connijk[iel,k,ii]]
                            end
                            dqndy      = dqndξ*dξdy_kl + dqndη*dηdy_kl
                            dhl_eff_dy = (1.0/(cp*(1+γ)))*dhldy - T_ref*dqndy

                            S12_2D  = 0.5*(dudy + dvdx)
                            Sij2    = 2.0*(dudx^2 + dvdy^2 + 2.0*S12_2D^2)
                            N2      = abs(T_ref) > 1.0f-12 ? (g/T_ref)*dhl_eff_dy : 0.0
                            Ri      = Sij2 > 1.0f-12 ? N2/Sij2 : 0.0
                            Ri_crit = PHYS_CONST.Ri_crit
                            f_Ri    = Ri >= Ri_crit ? 0.0 :
                                      Ri >= 0.0     ? (1.0 - Ri/Ri_crit)^2 :
                                                       min(sqrt(1.0 - 16.0*Ri), 3.0)
                            effective_diffusivity *= f_Ri
                        end

                        flux_x = effective_diffusivity * dhldx
                        flux_y = effective_diffusivity * dhldy
                    end
                    
                else
                    # Other scalars (use appropriate Schmidt number)
                    # USE EFFECTIVE DIFFUSIVITY
                    effective_diffusivity = (μnod === nothing ? SGS_diffusion(visc_coeffieq, ieq,
                                                          uprimitiveieq[k,l,1],
                                                          dudx, dvdy, dudy, dvdx,
                                                          PHYS_CONST, Δ2,
                                                          VT, SD) : μnod[k,l,ieq])*wgt

                    # Compute temperature gradient
                    dqdξ = 0.0; dqdη = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                    end
                    
                    dqdx = dqdξ*dξdx_kl + dqdη*dηdx_kl
                    dqdy = dqdξ*dξdy_kl + dqdη*dηdy_kl
                    
                    flux_x = effective_diffusivity * dqdx
                    flux_y = effective_diffusivity * dqdy
                end

                # ===== Weak form assembly (same for all) =====
                ∇ξ_flux_kl = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                ∇η_flux_kl = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac
                
                @turbo for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]
                    
                    rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * ∇ξ_flux_kl
                    rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * ∇η_flux_kl
                end
            end
        end
    end
end

# Cache-reading 2D SGS path (mirrors the 3D cache-based _expansion_visc!
# at NSD_3D below): Sij/μ_turb/f_Ri are precomputed once per element by
# compute_sgs_cache! so this is a per-equation read + flux assembly only.
# Dispatches on sgs::AbstractSGSModel so it applies to SMAG and VREM
# alike; the Richardson correction baked into sgs.μ_turb therefore
# affects momentum and temperature identically, matching NSD_3D.
function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy,
                          dηdx, dηdy,
                          connijk,
                          inputs, rhs_el,
                          iel, ieq,
                          sgs::AbstractSGSModel,
                          QT::Inexact, VT, SD::NSD_2D, ::ContGal; Δ=1.0, unweighted_tracer=false)

    micro      = size(Tabs, 1)
    ltheta_eqn = sgs.ltheta_eqn

    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_temperature = (ieq == 4)

    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Je_kl = Je[iel,k,l]
                ωJac  = ω[k]*ωl*Je_kl
                ip    = connijk[iel,k,l]
                ρ     = uprimitiveieq[k,l,1]

                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                dudξ = 0.0; dudη = 0.0
                dvdξ = 0.0; dvdη = 0.0
                @turbo for ii = 1:ngl
                    dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                    dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                    dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                    dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                end

                dudx = dudξ*dξdx_kl + dudη*dηdx_kl
                dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
                dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl

                div_u = dudx + dvdy

                if is_u_momentum
                    effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)

                    τ_xx = 2.0*effective_viscosity*dudx - (2.0/3.0)*effective_viscosity*div_u
                    τ_xy = effective_viscosity*(dudy + dvdx)
                    flux_x = τ_xx
                    flux_y = τ_xy

                elseif is_v_momentum
                    effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)

                    τ_xy = effective_viscosity*(dudy + dvdx)
                    τ_yy = 2.0*effective_viscosity*dvdy - (2.0/3.0)*effective_viscosity*div_u
                    flux_x = τ_xy
                    flux_y = τ_yy

                elseif is_temperature
                    # Gradient of scalar variable (θ dry, hl moist) — same
                    # computation regardless of micro, matching NSD_3D.
                    dsdξ = 0.0; dsdη = 0.0
                    @turbo for ii = 1:ngl
                        dsdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                        dsdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                    end
                    dsdx = dsdξ*dξdx_kl + dsdη*dηdx_kl
                    dsdy = dsdξ*dξdy_kl + dsdη*dηdy_kl

                    effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                    flux_x = effective_diffusivity * dsdx
                    flux_y = effective_diffusivity * dsdy

                    # Total-energy equation: also add the viscous-work term τ·u so
                    # that the SGS-momentum dissipation is consistently returned to
                    # the energy budget. Skip for the θ form where the ρθ equation
                    # has no τ·u term (matches the dry branch of the legacy path).
                    if micro == 1 && !ltheta_eqn
                        effective_viscosity = SGS_diffusion(visc_coeffieq, 2, ρ, ip, sgs, ltheta_eqn, SD)
                        τ_xx = 2.0*effective_viscosity*dudx - (2.0/3.0)*effective_viscosity*div_u
                        τ_yy = 2.0*effective_viscosity*dvdy - (2.0/3.0)*effective_viscosity*div_u
                        τ_xy = effective_viscosity*(dudy + dvdx)
                        u_loc = uprimitiveieq[k,l,2]
                        v_loc = uprimitiveieq[k,l,3]
                        flux_x += τ_xx*u_loc + τ_xy*v_loc
                        flux_y += τ_xy*u_loc + τ_yy*v_loc
                    end

                else
                    # Other scalars (use appropriate Schmidt number)
                    dqdξ = 0.0; dqdη = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                    end
                    dqdx = dqdξ*dξdx_kl + dqdη*dηdx_kl
                    dqdy = dqdξ*dξdy_kl + dqdη*dηdy_kl

                    effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD,
                                                         unweighted_tracer)
                    flux_x = effective_diffusivity * dqdx
                    flux_y = effective_diffusivity * dqdy
                end

                ∇ξ_flux_kl = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                ∇η_flux_kl = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac

                @turbo for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]

                    rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * ∇ξ_flux_kl
                    rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * ∇η_flux_kl
                end
            end
        end
    end
end

#
# Entropy-stable Navier-Stokes parabolic expansion (2D), ported from
# M. Artiano's ma/ab_dev _expansion_visc_navierstokes!.
#
# Computes the gradients of the primitive variables (rho, u, v, T) held
# in uprimitive and assembles the full viscous flux for all equations
# at once through the problem-side flux_parabolic (deviatoric stress
# tensor + heat flux), instead of the per-equation Laplacian of
# _expansion_visc!. Only defined for the 4-equation total-energy
# formulation. The gradients/fluxes are local SVectors so the loop is
# allocation-free (no gradient_dxi/dx_flux scratch arrays needed).
#
function _expansion_visc_navierstokes!(rhs_diffξ_el, rhs_diffη_el,
                                       uprimitiveieq, visc_coeffieq, ω,
                                       ngl, dψ, Je,
                                       dξdx, dξdy,
                                       dηdx, dηdy,
                                       inputs, rhs_el,
                                       iel, neqs,
                                       QT::Inexact, VT, SD::NSD_2D, ::ContGal; Δ=1.0)

    Δ2 = Δ^2

    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Je_kl = Je[iel,k,l]
                ωJac  = ω[k]*ωl*Je_kl

                # Gradients of (rho, u, v, T) in reference space:
                dρdξ = 0.0; dudξ = 0.0; dvdξ = 0.0; dTdξ = 0.0
                dρdη = 0.0; dudη = 0.0; dvdη = 0.0; dTdη = 0.0
                @turbo for ii = 1:ngl
                    dρdξ += dψ[ii,k]*uprimitiveieq[ii,l,1]
                    dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                    dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                    dTdξ += dψ[ii,k]*uprimitiveieq[ii,l,4]

                    dρdη += dψ[ii,l]*uprimitiveieq[k,ii,1]
                    dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                    dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                    dTdη += dψ[ii,l]*uprimitiveieq[k,ii,4]
                end
                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                gradient_dx = SVector(dρdξ*dξdx_kl + dρdη*dηdx_kl,
                                      dudξ*dξdx_kl + dudη*dηdx_kl,
                                      dvdξ*dξdx_kl + dvdη*dηdx_kl,
                                      dTdξ*dξdx_kl + dTdη*dηdx_kl)
                gradient_dy = SVector(dρdξ*dξdy_kl + dρdη*dηdy_kl,
                                      dudξ*dξdy_kl + dudη*dηdy_kl,
                                      dvdξ*dξdy_kl + dvdη*dηdy_kl,
                                      dTdξ*dξdy_kl + dTdη*dηdy_kl)

                u_kl = SVector(uprimitiveieq[k,l,1],
                               uprimitiveieq[k,l,2],
                               uprimitiveieq[k,l,3],
                               uprimitiveieq[k,l,4])

                flux_x = flux_parabolic(u_kl, (gradient_dx, gradient_dy), 1, visc_coeffieq, inputs, Δ2)
                flux_y = flux_parabolic(u_kl, (gradient_dx, gradient_dy), 2, visc_coeffieq, inputs, Δ2)

                dx_flux = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                dy_flux = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac

                for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]
                    for ieq = 1:4
                        rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * dx_flux[ieq]
                        rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * dy_flux[ieq]
                    end
                end
            end
        end
    end
end


function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy, dξdz,
                          dηdx, dηdy, dηdz,
                          dζdx, dζdy, dζdz,
                          inputs,
                          rhs_el,
                          iel, ieq,
                          connijk,
                          coords, 
                          poin_in_bdy_face, elem_to_face, bdy_face_type,
                        #   μsgs,
                          QT::Inexact, VT::AV, SD::NSD_3D, ::ContGal,
                          Δ,
                          lrichardson
                          )
    # conn_el = @view connijk[iel,:,:,:]
    # lsponge = inputs[:lsponge]
    # zs      = inputs[:zsponge]

    for m = 1:ngl
        for l = 1:ngl
            
            ωl = ω[l]
            ωm = ω[m]
            ωlm = ωl * ωm
            
            for k = 1:ngl

                @inbounds begin
                    Je_klm = Je[iel,k,l,m]
                    ωJac   = ω[k] * ωlm * Je_klm
                    # ip     = conn_el[k,l,m]
                    # z      = coords[3, ip]
                    
                    σμ     = 1.0
                    # if (z > zs) && (ieq > 4)
                    #     Z = (z - zs) / (25000. - zs)
                    #     # Formula: 1 - (10*X^3 - 15*X^4 + 6*X^5)
                    #     σμ = 1 - (Z^3 * (10.0 + Z * (-15.0 + Z * 6.0)))
                    # end
                    
                    dqdξ = 0.0
                    dqdη = 0.0
                    dqdζ = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                        dqdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                    end
                    dξdx_klm = dξdx[iel,k,l,m]
                    dξdy_klm = dξdy[iel,k,l,m]
                    dξdz_klm = dξdz[iel,k,l,m]
                    
                    dηdx_klm = dηdx[iel,k,l,m]
                    dηdy_klm = dηdy[iel,k,l,m]
                    dηdz_klm = dηdz[iel,k,l,m]
                    
                    dζdx_klm = dζdx[iel,k,l,m]
                    dζdy_klm = dζdy[iel,k,l,m]
                    dζdz_klm = dζdz[iel,k,l,m]
                    
                    auxi = dqdξ*dξdx_klm + dqdη*dηdx_klm + dqdζ*dζdx_klm
                    dqdx = visc_coeffieq[ieq]*auxi
                    
                    auxi = dqdξ*dξdy_klm + dqdη*dηdy_klm + dqdζ*dζdy_klm
                    dqdy = visc_coeffieq[ieq]*auxi
                    
                    auxi = dqdξ*dξdz_klm + dqdη*dηdz_klm + dqdζ*dζdz_klm
                    dqdz = visc_coeffieq[ieq]*auxi
                    
                    ∇ξ∇u_klm = (dξdx_klm*dqdx + dξdy_klm*dqdy + dξdz_klm*dqdz)*ωJac * σμ
                    ∇η∇u_klm = (dηdx_klm*dqdx + dηdy_klm*dqdy + dηdz_klm*dqdz)*ωJac * σμ
                    ∇ζ∇u_klm = (dζdx_klm*dqdx + dζdy_klm*dqdy + dζdz_klm*dqdz)*ωJac * σμ
                    
                    @turbo for i = 1:ngl
                        dhdξ_ik = dψ[i,k]
                        dhdη_il = dψ[i,l]
                        dhdζ_im = dψ[i,m]
                        
                        rhs_diffξ_el[iel,i,l,m,ieq] -= dhdξ_ik * ∇ξ∇u_klm
                        rhs_diffη_el[iel,k,i,m,ieq] -= dhdη_il * ∇η∇u_klm
                        rhs_diffζ_el[iel,k,l,i,ieq] -= dhdζ_im * ∇ζ∇u_klm
                    end
                end
            end
        end
    end
    return
end



function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          ngl, dψ, Je,
                          dξdx, dξdy, dξdz,
                          dηdx, dηdy, dηdz,
                          dζdx, dζdy, dζdz,
                          rhs_el,
                          iel, ieq, connijk,
                          coords,
                          poin_in_bdy_face, elem_to_face, bdy_face_type,
                          sgs::AbstractSGSModel,
                          QT::Inexact, VT, SD::NSD_3D, ::ContGal)

    ltheta_eqn = sgs.ltheta_eqn

    # Determine equation type (indices shifted for 3D)
    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_w_momentum  = (ieq == 4)
    is_temperature = (ieq == 5)

    for m = 1:ngl
        for l = 1:ngl

            ωl = ω[l]
            ωm = ω[m]
            ωlm = ωl * ωm

            for k = 1:ngl

                ip     = connijk[iel,k,l,m]
                z      = coords[3, ip]
                
                σμ     = 1.0
                # if (z > zs) && (ieq > 4)
                #     Z = (z - zs) / (25000. - zs)
                #     # Formula: 1 - (10*X^3 - 15*X^4 + 6*X^5)
                #     σμ = 1 - (Z^3 * (10.0 + Z * (-15.0 + Z * 6.0)))
                # end
                @inbounds begin
                    Je_klm = Je[iel,k,l,m]
                    ωJac = ω[k] * ωlm * Je_klm
                    
                    # ===== Compute all velocity gradients =====
                    # u-velocity gradients
                    dudξ = 0.0; dudη = 0.0; dudζ = 0.0
                    @turbo for ii = 1:ngl
                        dudξ += dψ[ii,k]*uprimitiveieq[ii,l,m,2]
                        dudη += dψ[ii,l]*uprimitiveieq[k,ii,m,2]
                        dudζ += dψ[ii,m]*uprimitiveieq[k,l,ii,2]
                    end
                    
                    # v-velocity gradients
                    dvdξ = 0.0; dvdη = 0.0; dvdζ = 0.0
                    @turbo for ii = 1:ngl
                        dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,3]
                        dvdη += dψ[ii,l]*uprimitiveieq[k,ii,m,3]
                        dvdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,3]
                    end
                    
                    # w-velocity gradients (NEW)
                    dwdξ = 0.0; dwdη = 0.0; dwdζ = 0.0
                    @turbo for ii = 1:ngl
                        dwdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,4]
                        dwdη += dψ[ii,l]*uprimitiveieq[k,ii,m,4]
                        dwdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,4]
                    end
                    
                    # Metric terms
                    dξdx_klm = dξdx[iel,k,l,m]
                    dξdy_klm = dξdy[iel,k,l,m]
                    dξdz_klm = dξdz[iel,k,l,m]
                    
                    dηdx_klm = dηdx[iel,k,l,m]
                    dηdy_klm = dηdy[iel,k,l,m]
                    dηdz_klm = dηdz[iel,k,l,m]
                    
                    dζdx_klm = dζdx[iel,k,l,m]
                    dζdy_klm = dζdy[iel,k,l,m]
                    dζdz_klm = dζdz[iel,k,l,m]

                    # Transform to physical coordinates
                    # u-velocity
                    dudx = dudξ*dξdx_klm + dudη*dηdx_klm + dudζ*dζdx_klm 
                    dudy = dudξ*dξdy_klm + dudη*dηdy_klm + dudζ*dζdy_klm
                    dudz = dudξ*dξdz_klm + dudη*dηdz_klm + dudζ*dζdz_klm
                    
                    # v-velocity
                    dvdx = dvdξ*dξdx_klm + dvdη*dηdx_klm + dvdζ*dζdx_klm
                    dvdy = dvdξ*dξdy_klm + dvdη*dηdy_klm + dvdζ*dζdy_klm
                    dvdz = dvdξ*dξdz_klm + dvdη*dηdz_klm + dvdζ*dζdz_klm
                    
                    # w-velocity (NEW)
                    dwdx = dwdξ*dξdx_klm + dwdη*dηdx_klm + dwdζ*dζdx_klm
                    dwdy = dwdξ*dξdy_klm + dwdη*dηdy_klm + dwdζ*dζdy_klm
                    dwdz = dwdξ*dξdz_klm + dwdη*dηdz_klm + dwdζ*dζdz_klm

                    # Velocity divergence
                    div_u = dudx + dvdy + dwdz

                    ρ = uprimitiveieq[k,l,m,1]

                    if is_u_momentum
                        effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Stress tensor for u-momentum
                        τ_xx = 2.0 * effective_viscosity * dudx - (2.0/3.0) * effective_viscosity * div_u
                        τ_xy = effective_viscosity * (dudy + dvdx)
                        τ_xz = effective_viscosity * (dudz + dwdx)
                        
                        flux_x = τ_xx
                        flux_y = τ_xy
                        flux_z = τ_xz
                        μ_local = effective_viscosity

                    elseif is_v_momentum
                        effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Stress tensor for v-momentum
                        τ_xy = effective_viscosity * (dudy + dvdx)
                        τ_yy = 2.0 * effective_viscosity * dvdy - (2.0/3.0) * effective_viscosity * div_u
                        τ_yz = effective_viscosity * (dvdz + dwdy)
                        
                        flux_x = τ_xy
                        flux_y = τ_yy
                        flux_z = τ_yz
                        μ_local = effective_viscosity

                    elseif is_w_momentum
                        effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Stress tensor for w-momentum
                        τ_xz = effective_viscosity * (dudz + dwdx)
                        τ_yz = effective_viscosity * (dvdz + dwdy)
                        τ_zz = 2.0 * effective_viscosity * dwdz - (2.0/3.0) * effective_viscosity * div_u
                        
                        flux_x = τ_xz
                        flux_y = τ_yz
                        flux_z = τ_zz
                        μ_local = effective_viscosity

                    elseif is_temperature
                        # Gradient of scalar variable (θ dry, hl moist) — same computation
                        dsdξ = 0.0; dsdη = 0.0; dsdζ = 0.0
                        @turbo for ii = 1:ngl
                            dsdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                            dsdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                            dsdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                        end
                        dsdx = dsdξ*dξdx_klm + dsdη*dηdx_klm + dsdζ*dζdx_klm
                        dsdy = dsdξ*dξdy_klm + dsdη*dηdy_klm + dsdζ*dζdy_klm
                        dsdz = dsdξ*dξdz_klm + dsdη*dηdz_klm + dsdζ*dζdz_klm

                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        flux_x = effective_diffusivity * dsdx
                        flux_y = effective_diffusivity * dsdy
                        flux_z = effective_diffusivity * dsdz
                        μ_local = effective_diffusivity
                        
                        
                    else
                        # Other scalars (use appropriate Schmidt number)
                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Compute scalar gradient
                        dqdξ = 0.0; dqdη = 0.0; dqdζ = 0.0
                        @turbo for ii = 1:ngl
                            dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                            dqdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                            dqdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                        end
                        
                        # Transform to physical coordinates
                        dqdx = dqdξ*dξdx_klm + dqdη*dηdx_klm + dqdζ*dζdx_klm
                        dqdy = dqdξ*dξdy_klm + dqdη*dηdy_klm + dqdζ*dζdy_klm
                        dqdz = dqdξ*dξdz_klm + dqdη*dηdz_klm + dqdζ*dζdz_klm
                        
                        flux_x = effective_diffusivity * dqdx
                        flux_y = effective_diffusivity * dqdy
                        flux_z = effective_diffusivity * dqdz
                        μ_local = effective_diffusivity
                    end

                    # ===== Weak form assembly (3D) =====
                    ∇ξ_flux_klm = (dξdx_klm*flux_x + dξdy_klm*flux_y + dξdz_klm*flux_z)*ωJac * σμ
                    ∇η_flux_klm = (dηdx_klm*flux_x + dηdy_klm*flux_y + dηdz_klm*flux_z)*ωJac * σμ
                    ∇ζ_flux_klm = (dζdx_klm*flux_x + dζdy_klm*flux_y + dζdz_klm*flux_z)*ωJac * σμ
                    
                    @turbo for i = 1:ngl
                        dhdξ_ik = dψ[i,k]
                        dhdη_il = dψ[i,l]
                        dhdζ_im = dψ[i,m]
                        
                        rhs_diffξ_el[iel,i,l,m,ieq] -= dhdξ_ik * ∇ξ_flux_klm
                        rhs_diffη_el[iel,k,i,m,ieq] -= dhdη_il * ∇η_flux_klm
                        rhs_diffζ_el[iel,k,l,i,ieq] -= dhdζ_im * ∇ζ_flux_klm
                    end
                    # μ_max_ieq = max(μ_local * σμ, μ_max_ieq)
                end
            end
        end
    end
    # μ_max[ieq] = μ_max_ieq
end

# _viscous_rhs_el_3d! calls _expansion_visc! with `sgs` passed positionally
# regardless of whether an SGS model is active (unlike its 2D counterpart,
# which branches and calls a distinct sgs-less overload). When sgs === nothing
# that call has the same argument shape as the AbstractSGSModel method above
# but no matching method existed, so this mirrors the scalar visc_coeffieq-based
# diffusion in the plain (Tabs/qn/qs/uaux/inputs/Δ/lrichardson-less) 3D method
# above, adapted to this call site's shorter argument list.
function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          ngl, dψ, Je,
                          dξdx, dξdy, dξdz,
                          dηdx, dηdy, dηdz,
                          dζdx, dζdy, dζdz,
                          rhs_el,
                          iel, ieq, connijk,
                          coords,
                          poin_in_bdy_face, elem_to_face, bdy_face_type,
                          ::Nothing,
                          QT::Inexact, VT, SD::NSD_3D, ::ContGal)

    for m = 1:ngl
        for l = 1:ngl

            ωl = ω[l]
            ωm = ω[m]
            ωlm = ωl * ωm

            for k = 1:ngl

                @inbounds begin
                    Je_klm = Je[iel,k,l,m]
                    ωJac   = ω[k] * ωlm * Je_klm

                    dqdξ = 0.0
                    dqdη = 0.0
                    dqdζ = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                        dqdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                    end
                    # Split energy (dsgs_split_energy, set by the 3D viscous_rhs_el!): slot 4
                    # holds the non-thermal energy departure, diffused with the ρu slot's
                    # coefficient; the spare slot neqs+2 (the last) the thermal one, diffused
                    # with slot 4's. Both carry the reference weight when it is on.
                    lsplit = dsgs_split_energy[] && ieq == 4
                    nth = size(uprimitiveieq, 4)            # neqs+2 (@turbo cannot index with `end`)
                    dtdξ = 0.0
                    dtdη = 0.0
                    dtdζ = 0.0
                    if lsplit
                        @turbo for ii = 1:ngl
                            dtdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,nth]
                            dtdη += dψ[ii,l]*uprimitiveieq[k,ii,m,nth]
                            dtdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,nth]
                        end
                    end
                    dξdx_klm = dξdx[iel,k,l,m]
                    dξdy_klm = dξdy[iel,k,l,m]
                    dξdz_klm = dξdz[iel,k,l,m]

                    dηdx_klm = dηdx[iel,k,l,m]
                    dηdy_klm = dηdy[iel,k,l,m]
                    dηdz_klm = dηdz[iel,k,l,m]

                    dζdx_klm = dζdx[iel,k,l,m]
                    dζdy_klm = dζdy[iel,k,l,m]
                    dζdz_klm = dζdz[iel,k,l,m]

                    # DynSGS-MHD reference weight (SGS.jl, dsgs_ref_weight; set by the 3D
                    # viscous_rhs_el!): the case stores ρ_e in the spare slot neqs+1 of
                    # uprimitive and slots 1-5 hold (q − q_e)/ρ_e, so the flux is μρ_e∇(…).
                    wgt = (dsgs_ref_weight[] && ieq <= 5) ? uprimitiveieq[k,l,m,nth-1] : 1.0   # slot neqs+1
                    μw  = lsplit ? visc_coeffieq[2]*wgt : visc_coeffieq[ieq]*wgt
                    μt  = lsplit ? visc_coeffieq[4]*wgt : 0.0

                    auxi = dqdξ*dξdx_klm + dqdη*dηdx_klm + dqdζ*dζdx_klm
                    dqdx = μw*auxi + μt*(dtdξ*dξdx_klm + dtdη*dηdx_klm + dtdζ*dζdx_klm)

                    auxi = dqdξ*dξdy_klm + dqdη*dηdy_klm + dqdζ*dζdy_klm
                    dqdy = μw*auxi + μt*(dtdξ*dξdy_klm + dtdη*dηdy_klm + dtdζ*dζdy_klm)

                    auxi = dqdξ*dξdz_klm + dqdη*dηdz_klm + dqdζ*dζdz_klm
                    dqdz = μw*auxi + μt*(dtdξ*dξdz_klm + dtdη*dηdz_klm + dtdζ*dζdz_klm)

                    ∇ξ∇u_klm = (dξdx_klm*dqdx + dξdy_klm*dqdy + dξdz_klm*dqdz)*ωJac
                    ∇η∇u_klm = (dηdx_klm*dqdx + dηdy_klm*dqdy + dηdz_klm*dqdz)*ωJac
                    ∇ζ∇u_klm = (dζdx_klm*dqdx + dζdy_klm*dqdy + dζdz_klm*dqdz)*ωJac

                    @turbo for i = 1:ngl
                        dhdξ_ik = dψ[i,k]
                        dhdη_il = dψ[i,l]
                        dhdζ_im = dψ[i,m]

                        rhs_diffξ_el[iel,i,l,m,ieq] -= dhdξ_ik * ∇ξ∇u_klm
                        rhs_diffη_el[iel,k,i,m,ieq] -= dhdη_il * ∇η∇u_klm
                        rhs_diffζ_el[iel,k,l,i,ieq] -= dhdζ_im * ∇ζ∇u_klm
                    end
                end
            end
        end
    end
    return
end

function  _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, uprimitiveieq, visc_coeff, ω, mesh, basis, metrics, inputs, rhs_el, iel, ieq, QT::Exact, VT, SD::NSD_2D, ::FD)
    nothing
end

function compute_vertical_derivative_q!(dqdz::Array{Float64,4}, q::Array{Float64,4}, iel::Int64, ngl::Int64, Je::Array{Float64,4}, 
                                        dξdz::Array{Float64,4}, dηdz::Array{Float64,4}, dζdz::Array{Float64,4}, ω::Vector{Float64}, dψ::Matrix{Float64}, ::NSD_3D)
    
    local ωJac::Float64
    local dHdξ::Float64
    local dHdη::Float64
    local dHdζ::Float64
    local dξdz_ij::Float64
    local dηdz_ij::Float64
    local dζdz_ij::Float64
    local dHdz::Float64
    local auxi::Float64

    for k=1:ngl
        for j=1:ngl
            for i=1:ngl
                @inbounds ωJac = ω[i]*ω[j]*ω[k]*Je[iel,i,j,k]
                
                dHdξ = 0.0
                dHdη = 0.0
                dHdζ = 0.0
                @turbo for m = 1:ngl
                    dHdξ += dψ[m,i]*q[m,j,k,1]
                    dHdη += dψ[m,j]*q[i,m,k,1]
                    dHdζ += dψ[m,k]*q[i,j,m,1]
                end
                dξdz_ij = dξdz[iel,i,j,k]
                dηdz_ij = dηdz[iel,i,j,k]
                dζdz_ij = dζdz[iel,i,j,k]
                
                dHdz = dHdξ*dξdz_ij + dHdη*dηdz_ij + dHdζ*dζdz_ij

                auxi = ωJac*dHdz
                dqdz[iel,i,j,k] += auxi
            end
        end
    end
end

function compute_vertical_derivative_q!(dqdz, q, iel::Int64, ngl::Int64, Je, dξdy, dηdy, ω, dψ, ::NSD_2D)
    for j=1:ngl
        for i=1:ngl
            ωJac = ω[i]*ω[j]*Je[iel,i,j]
            
            dHdξ = 0.0    
            dHdη = 0.0
            @turbo for m = 1:ngl
                dHdξ += dψ[m,i]*q[m,j,1]
                dHdη += dψ[m,j]*q[i,m,1]
            end
            dξdy_ij = dξdy[iel,i,j]      
            dηdy_ij = dηdy[iel,i,j]      
            
            dHdz = dHdξ*dξdy_ij + dHdη*dηdy_ij
            
            auxi = ωJac*dHdz
            dqdz[iel,i,j] += auxi
        end 
    end     
end  

function saturation_adjustment(uaux, qe, z, connijk, nelem, ngl, neqs, thermo_params)
    for iel=1:nelem
        for k=1:ngl
            for j=1:ngl
                for i=1:ngl
                    ip = connijk[iel,k,j,i]
                    @inbounds uaux[ip, 1:neqs] .= user_saturation_adjustment(@view(uaux[ip,:]), @view(qe[ip,:]), z[ip], thermo_params)
                end
            end
        end
    end
end

@inline function flux_ranocha(u_ll, u_rr, orientation::Integer,
                              equations)
    # Unpack left and right state
    rho_ll, v1_ll, p_ll = cons2prim(u_ll, equations)
    rho_rr, v1_rr, p_rr = cons2prim(u_rr, equations)
    params.uprimitive[i,:]

    # Compute the necessary mean values
    rho_mean = ln_mean(rho_ll, rho_rr)
    # Algebraically equivalent to `inv_ln_mean(rho_ll / p_ll, rho_rr / p_rr)`
    # in exact arithmetic since
    #     log((ϱₗ/pₗ) / (ϱᵣ/pᵣ)) / (ϱₗ/pₗ - ϱᵣ/pᵣ)
    #   = pₗ pᵣ log((ϱₗ pᵣ) / (ϱᵣ pₗ)) / (ϱₗ pᵣ - ϱᵣ pₗ)
    inv_rho_p_mean = p_ll * p_rr * inv_ln_mean(rho_ll * p_rr, rho_rr * p_ll)
    v1_avg = 0.5 * (v1_ll + v1_rr)
    p_avg = 0.5 * (p_ll + p_rr)
    velocity_square_avg = 0.5 * (v1_ll * v1_rr)
    
    # Calculate fluxes
    # Ignore orientation since it is always "1" in 1D
    f1 = rho_mean * v1_avg
    f2 = f1 * v1_avg + p_avg
    f3 = f1 * (velocity_square_avg + inv_rho_p_mean * equations.inv_gamma_minus_one) +
        0.5 * (p_ll * v1_rr + p_rr * v1_ll)

    return SVector(f1, f2, f3)
end
