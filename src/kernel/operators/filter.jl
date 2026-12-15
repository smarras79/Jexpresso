using Quadmath
include(joinpath(@__DIR__, "momentum_z_filter.jl"))

#---------------------------------------------------------------------------------------
# Dummy Laguerre arguments.
#
# These used to be `zeros(TFloat,1,1,1)` written directly in the keyword-argument
# default of every `filter!` method.  Two problems with that:
#
#   1. the default expression is evaluated on EVERY call that does not pass the
#      Laguerre arrays (i.e. every call of every non-Laguerre run), so each RHS
#      evaluation heap-allocated two throw-away arrays that are never read;
#   2. `TFloat` is a *non-const* global (see src/Jexpresso.jl and the
#      `global TFloat = Float32` in src/io/mod_inputs.jl), so `zeros(TFloat,...)`
#      is type-unstable: the keyword arguments come out as `Any`, which forces
#      boxing and a dynamic dispatch on entry to `filter!`.
#
# Hoisting them to `const` globals removes both the allocation and the
# instability.  They are zero-sized because they are never indexed: they only
# exist so the Laguerre branch type-checks.
#---------------------------------------------------------------------------------------
const FILTER_NO_CONN_LAG_2D = zeros(Int64,   0, 0, 0)
const FILTER_NO_JE_LAG_2D   = zeros(Float64, 0, 0, 0)
const FILTER_NO_CONN_LAG_3D = zeros(Int64,   0, 0, 0, 0)
const FILTER_NO_JE_LAG_3D   = zeros(Float64, 0, 0, 0, 0)


#---------------------------------------------------------------------------------------
# Upper-layer horizontal filter (:lfilter_upper; 3D ::TOTAL CPU path only).
#
# The erf filter leaves every mode up to 2N/3 alone: at N = 4 its weights are
# (1, 1, 1, 0.996, 0), so it damps the degree-4 mode only and :mu_x only sets
# how much. In the stable layer above the convective boundary layer
# Smagorinsky-Lilly is off (Ri >= Pr_t) and the LESICP runs carry a bump with
# the period of one element in u, v, w there, mostly degree 2 along x
# (LESICP2 128x128, z = 1.4 km: 61% of the v variance at 60-100 m wavelength,
# none at 160 m). That mode is never touched by the erf filter at any :mu_x.
#
# This pass damps the in-element orthogonal Legendre modes of degree
# >= :filter_upper_deg along ξ and η, in equations :filter_upper_eqs (momentum
# by default), by a fraction r*:filter_upper_mu per application. r ramps
# linearly from 0 at element-mean z = :filter_upper_z0 to 1 at
# :filter_upper_z1. Element means are kept, and ζ is not filtered, so the
# inversion's vertical structure is left alone. It acts after the erf filter:
# per element the ξ operator is (I - r*μ*H)*fx, the η operator likewise.
#---------------------------------------------------------------------------------------
struct UpperFilter
    r     :: Vector{Float64}     # per-element strength in [0,1]
    eqs   :: UnitRange{Int}      # equations it acts on
    Hfx   :: Matrix{Float64}     # μ*H*fx
    Hfy_t :: Matrix{Float64}     # (μ*H*fy)^T
    fxe   :: Matrix{Float64}     # per-element scratch: fx - r*Hfx
    fye_t :: Matrix{Float64}     # per-element scratch: fy_t - r*Hfy_t
end
const UPPER_FILTER = Ref{Union{Nothing,UpperFilter}}(nothing)

function set_upper_filter!(mesh, xgl, fx, fy, inputs, rank)
    if inputs[:SOL_VARS_TYPE] != TOTAL() || inputs[:backend] != CPU() || mesh.nsd != 3
        error(":lfilter_upper is implemented for the 3D ::TOTAL CPU filter only")
    end
    nelem = Int64(mesh.nelem); ngl = Int64(mesh.ngl)
    deg = Int(inputs[:filter_upper_deg]); μ = Float64(inputs[:filter_upper_mu])
    z0  = Float64(inputs[:filter_upper_z0]); z1 = Float64(inputs[:filter_upper_z1])
    # H projects onto the ORTHOGONAL Legendre modes P_deg..P_N. Each of them
    # integrates to zero, so the element mean is kept exactly. (The
    # hierarchical bubble P_2 - P_0 of the erf filter's basis does not
    # integrate to zero: damping it removed momentum -- 4x4x60, mu 0.5: v_mean
    # moved 2.5e-3 m/s in 2 s.) Face values do change; the DSS average that
    # follows restores continuity, as for the other filters here.
    x = Float64.(xgl[1:ngl])
    V = zeros(Float64, ngl, ngl)                 # V[i,k] = P_{k-1}(x_i)
    V[:,1] .= 1.0
    ngl > 1 && (V[:,2] .= x)
    for n = 1:ngl-2                              # Bonnet recursion
        V[:,n+2] .= ((2n+1) .* x .* V[:,n+1] .- n .* V[:,n]) ./ (n+1)
    end
    H = V * Diagonal([k - 1 >= deg ? 1.0 : 0.0 for k = 1:ngl]) / V
    Hfx   = μ .* (H * Float64.(fx))
    Hfy_t = Matrix(transpose(μ .* (H * Float64.(fy))))
    r = zeros(Float64, nelem)
    for e = 1:nelem
        zc = 0.0
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            zc += mesh.z[mesh.connijk[e,i,j,k]]
        end
        zc /= ngl^3
        r[e] = clamp((zc - z0) / max(z1 - z0, eps()), 0.0, 1.0)
    end
    eqs = UnitRange{Int}(inputs[:filter_upper_eqs])
    UPPER_FILTER[] = UpperFilter(r, eqs, Hfx, Hfy_t, zeros(ngl, ngl), zeros(ngl, ngl))
    if rank == 0
        println(" # upper filter on: degree >= $deg along ξ,η, eqs $eqs, μ = $μ, ramp z = $z0 -> $z1 m; ",
                count(>(0), r), " of $nelem rank-0 elements")
    end
    return nothing
end

# ξ, η, ζ contractions of one equation of one element (q_t -> fqf).
#----------------------------------------------------------------------
# :filter_basis => "orthogonal_xy" (LESICP "option C", 11e758d4): the orthogonal-Legendre
# filter along an element's two horizontal local directions and the hierarchical one along its
# vertical direction. The hierarchical top mode is P_N - P_{N-2}, so damping it feeds P_{N-2}
# (P2 <- P4 +mu at N = 4): not a contraction, and with the implicit step it grows one-element P2
# modes horizontally (GIGALES, v2 face streaks). The orthogonal filter has no leak but moves face
# values; vertically that would move the wall nodes, so the vertical keeps the hierarchical
# basis, which leaves face values alone. The vertical local direction is found per element (the
# one with the largest z extent), so any mesh orientation and AMR level is handled.
#----------------------------------------------------------------------
mutable struct FilterXY
    hb::Matrix{Float64}; ob::Matrix{Float64}      # base matrices: hierarchical (vertical, mu_z), orthogonal (horizontal, mu_x)
    h::Matrix{Float64};  h_t::Matrix{Float64}     # current (possibly folded to a power by the ARK step filter)
    o::Matrix{Float64};  o_t::Matrix{Float64}
    n::Int
end
const FILTER_XY = Ref{Union{Nothing, FilterXY}}(nothing)

function set_filter_xy!(nop, xgl, mesh, inputs, rank)
    set_momentum_z_filter!(nop, xgl, mesh, inputs, rank)
    if string(get(inputs, :filter_basis, "hierarchical")) != "orthogonal_xy" || !inputs[:lfilter]
        FILTER_XY[] = nothing
        return nothing
    end
    hb = Float64.(init_filter(nop, xgl, inputs[:mu_z], mesh, inputs, rank; basis = "hierarchical"))
    ob = Float64.(init_filter(nop, xgl, inputs[:mu_x], mesh, inputs, rank; basis = "orthogonal"))
    FILTER_XY[] = FilterXY(hb, ob, copy(hb), Matrix(transpose(hb)), copy(ob), Matrix(transpose(ob)), 1)
    rank == 0 && println(" # filter basis: orthogonal_xy (orthogonal Legendre horizontally, hierarchical vertically, per element)")
    return nothing
end

# the ARK step filter folds its matrices to the n-th power; the per-element pair follows
function fold_filter_xy!(n)
    F = FILTER_XY[]
    (F === nothing || F.n == n) && return nothing
    F.h .= F.hb^n; F.h_t .= transpose(F.h)
    F.o .= F.ob^n; F.o_t .= transpose(F.o)
    F.n = n
    return nothing
end

# local direction (1, 2, 3) of element e along which z changes most
@inline function _elem_vertical_dir(connijk, z, e, ngl)
    @inbounds begin
        z0 = z[connijk[e,1,1,1]]
        d1 = abs(z[connijk[e,ngl,1,1]] - z0); d2 = abs(z[connijk[e,1,ngl,1]] - z0); d3 = abs(z[connijk[e,1,1,ngl]] - z0)
    end
    return d3 >= d1 && d3 >= d2 ? 3 : (d2 >= d1 ? 2 : 1)
end

@inline function _filter_elem_3d!(fqf, q_t, q_ti, q_tij, fx, fy_t, fz_t, m, ngl, ::Type{TF}) where TF
    @inbounds begin
        ## KSI derivative
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            acc = zero(TF)
            for l = 1:ngl
                acc += fx[i,l] * q_t[m,l,j,k]
            end
            q_ti[i,j,k] = acc
        end

        ## ETA derivative
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            acc = zero(TF)
            for l = 1:ngl
                acc += q_ti[i,l,k] * fy_t[l,j]
            end
            q_tij[i,j,k] = acc
        end

        ## ZETA derivative
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            acc = zero(TF)
            for l = 1:ngl
                acc += q_tij[i,j,l] * fz_t[l,k]
            end
            fqf[m,i,j,k] = acc
        end
    end
    return nothing
end


#---------------------------------------------------------------------------------------
# NOTE on the element-local scratch array `b` (params.b):
#
# `b` is dimensioned (nelem, ngl^d, neqs) — for a 3D LES mesh that is tens to
# hundreds of MB.  It used to be
#
#     fill!(b, 0)                       # in reset_filters!, every RHS evaluation
#     b[e,i,j,k,m] += fqf[...]*w*Je     # here
#     DSS_rhs!(B, b, ...)               # immediately reads it back and scatters into B
#
# i.e. the array was memset, written once, and read once — and `e`, the *first*
# (fastest varying) index, is the *outermost* loop, so every scalar store lands
# a full `nelem*sizeof(T)` stride away from the previous one.  On a 7680-element
# mesh that is a fresh cache line (and often a fresh page) per Float64.
#
# `b` is only genuinely needed when `ladapt == true`, because `DSS_nc_gather_rhs!`
# consumes it.  For every other run the direct-stiffness sum can simply be done
# in place inside the element loop, exactly the way `filter_gpu_2d!`/`filter_gpu_3d!`
# already do it on the GPU.  That removes the memset, the array traffic and the
# separate `DSS_rhs!` sweep.
#
# The scatter order is unchanged (elements are still visited in increasing `e`
# for each (point, equation) pair), so the assembled result is bit-for-bit
# identical to the previous implementation.
#
# When `b` *is* needed, it is now written with `=` instead of `+=`; every entry
# is assigned exactly once per call, so `fill!(b, 0)` was redundant there too
# and has been dropped from `reset_filters!`.
#---------------------------------------------------------------------------------------

function filter!(u, params, t, uaux, connijk, Je, SD::NSD_2D, ::TOTAL;
                 connijk_lag = FILTER_NO_CONN_LAG_2D, Je_lag = FILTER_NO_JE_LAG_2D, ladapt = false)

    # NOTE the Int64(...) conversions: St_mesh declares npoin/nelem/ngl as
    # ::Union{TInt, Missing}, so reading them straight into a loop bound leaves
    # every trip count union-typed and forces a union-split on each loop entry.
    # The old code re-read `params.mesh.ngl` inside the innermost tensor
    # contractions, paying for that on every single iteration. Hoisting to
    # concrete Int64 locals is the same typed-barrier trick _sphere_filter_kernel!
    # already uses.
    npoin = Int64(params.mesh.npoin)
    nelem = Int64(params.mesh.nelem)
    ngl   = Int64(params.mesh.ngl)
    neqs  = Int64(params.neqs)
    ω     = params.ω
    qe    = params.qp.qe

    q_t   = params.q_t
    q_ti  = params.q_ti
    fx    = params.fx
    fy_t  = params.fy_t
    fqf   = params.fqf
    b     = params.b
    B     = params.B
    AD    = params.AD

    TF    = eltype(B)

    u2uaux!(@view(uaux[:,:]), u, neqs, npoin)

    ## Subtract reference state from ALL prognostic variables (ρ, ρu, ρv, ρE
    ## for TOTAL) before filtering, so the modal filter acts only on the
    ## perturbation from the IC. Otherwise the filter slowly smooths the
    ## reference state itself and leaks ringing near sharp ICs (e.g. KH shear
    ## layer in ρE). This now matches the behaviour of filter_gpu_2d!.
    @views uaux[:,1:neqs] .-= qe[:,1:neqs]

    ## Loop through the elements
    @inbounds for e = 1:nelem

        for j = 1:ngl, i = 1:ngl
            ip = connijk[e,i,j]
            for m = 1:neqs
                q_t[m,i,j] = uaux[ip,m]
            end
        end

        ### Construct local derivatives for prognostic variables
        for m = 1:neqs

            ## KSI Derivative
            for j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for k = 1:ngl
                    acc += fx[i,k] * q_t[m,k,j]
                end
                q_ti[i,j] = acc
            end

            ## ETA Derivative
            for j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for k = 1:ngl
                    acc += q_ti[i,k] * fy_t[k,j]
                end
                fqf[m,i,j] = acc
            end
        end

        ## Do Numerical Integration (+ DSS fused in, unless AMR needs `b`)
        if ladapt
            for j = 1:ngl, i = 1:ngl
                for m = 1:neqs
                    # NOTE: original left-to-right association kept on purpose,
                    # see the 3D comment -- hoisting ω[i]*ω[j]*Je changes the
                    # result at the ulp level.
                    b[e,i,j,m] = fqf[m,i,j] * ω[i]*ω[j]*Je[e,i,j]
                end
            end
        else
            for j = 1:ngl, i = 1:ngl
                ip = connijk[e,i,j]
                for m = 1:neqs
                    B[ip,m] += fqf[m,i,j] * ω[i]*ω[j]*Je[e,i,j]
                end
            end
        end
    end

    if ladapt == true
        DSS_nc_gather_rhs!(B, SD, params.QT, b, connijk, params.mesh.poin_in_edge,
                           params.mesh.non_conforming_facets, params.mesh.cip, params.mesh.pip, params.mesh.lfid, params.mesh.half1, params.mesh.half2,
                           params.mesh.non_conforming_facets_parents_ghost, params.mesh.cip_pg, params.mesh.lfid_pg, params.mesh.half1_pg, params.mesh.half2_pg,
                           params.q_el, params.q_el_pro, params.L_1, params.L_2, params.q_ghost_p,
                           params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                           params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost, params.mesh.pgip_owner, params.mesh.pgip_local,
                           ngl-1, neqs, params.interp)
        DSS_rhs!(B, b, connijk, nelem, ngl, neqs, SD, AD)
    end

    # Semi-infinite (Laguerre) elements: same perturbation, same assembly as PERT.
    if params.laguerre
        ladapt && @mystop("not yet implemented for 2D Laguerre with AMR!")
        _filter_laguerre_2D!(B, uaux, params, connijk_lag, Je_lag, neqs, TF)
    end

    DSS_global_RHS!(B, params.g_dss_cache, neqs)
    for ieq = 1:neqs
        divide_by_mass_matrix!(@view(B[:,ieq]), params.vaux, params.Minv, neqs, npoin, AD)
    end

    @views uaux[:,1:neqs] .= B[:,1:neqs]
    @views uaux[:,1:neqs] .+= qe[:,1:neqs]

    uaux2u!(u, @view(uaux[:,:]), neqs, npoin)
end


function filter!(u, params, t, uaux, connijk, Je, SD::NSD_2D, ::PERT;
                 connijk_lag = FILTER_NO_CONN_LAG_2D, Je_lag = FILTER_NO_JE_LAG_2D, ladapt = false)

    # NOTE the Int64(...) conversions: St_mesh declares npoin/nelem/ngl as
    # ::Union{TInt, Missing}, so reading them straight into a loop bound leaves
    # every trip count union-typed and forces a union-split on each loop entry.
    # The old code re-read `params.mesh.ngl` inside the innermost tensor
    # contractions, paying for that on every single iteration. Hoisting to
    # concrete Int64 locals is the same typed-barrier trick _sphere_filter_kernel!
    # already uses.
    npoin = Int64(params.mesh.npoin)
    nelem = Int64(params.mesh.nelem)
    ngl   = Int64(params.mesh.ngl)
    neqs  = Int64(params.neqs)
    ω     = params.ω

    q_t   = params.q_t
    q_ti  = params.q_ti
    fx    = params.fx
    fy_t  = params.fy_t
    fqf   = params.fqf
    b     = params.b
    B     = params.B
    AD    = params.AD

    TF    = eltype(B)

    u2uaux!(@view(uaux[:,:]), u, neqs, npoin)

    ## Loop through the elements
    @inbounds for e = 1:nelem

        for j = 1:ngl, i = 1:ngl
            ip = connijk[e,i,j]
            for m = 1:neqs
                q_t[m,i,j] = uaux[ip,m]
            end
        end

        ### Construct local derivatives for prognostic variables
        for m = 1:neqs

            ## KSI Derivative
            for j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for k = 1:ngl
                    acc += fx[i,k] * q_t[m,k,j]
                end
                q_ti[i,j] = acc
            end

            ## ETA Derivative
            for j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for k = 1:ngl
                    acc += q_ti[i,k] * fy_t[k,j]
                end
                fqf[m,i,j] = acc
            end
        end

        ## Do Numerical Integration (+ DSS fused in, unless AMR needs `b`)
        if ladapt
            for j = 1:ngl, i = 1:ngl
                for m = 1:neqs
                    # NOTE: original left-to-right association kept on purpose,
                    # see the 3D comment -- hoisting ω[i]*ω[j]*Je changes the
                    # result at the ulp level.
                    b[e,i,j,m] = fqf[m,i,j] * ω[i]*ω[j]*Je[e,i,j]
                end
            end
        else
            for j = 1:ngl, i = 1:ngl
                ip = connijk[e,i,j]
                for m = 1:neqs
                    B[ip,m] += fqf[m,i,j] * ω[i]*ω[j]*Je[e,i,j]
                end
            end
        end
    end

    if ladapt
        DSS_rhs!(B, b, connijk, nelem, ngl, neqs, SD, AD)
    end

    if params.laguerre
        ladapt && @mystop("not yet implemented for 2D Laguerre with AMR!")
        _filter_laguerre_2D!(B, uaux, params, connijk_lag, Je_lag, neqs, TF)
    end

    DSS_global_RHS!(B, params.g_dss_cache, neqs)

    for ieq = 1:neqs
        divide_by_mass_matrix!(@view(B[:,ieq]), params.vaux, params.Minv, neqs, npoin, AD)
    end
    @views uaux[:,1:neqs] .= B[:,1:neqs]

    uaux2u!(u, @view(uaux[:,:]), neqs, npoin)
end


#
# Filter contribution of the 2D semi-infinite (Laguerre) elements, added to the
# assembled B of the finite elements: tensor filter fx (along the base edge) x
# fy_lag (Laguerre direction), integrated with ω x ω_lag and summed into B_lag
# (zeroed by reset_laguerre_filters!). Shared by the TOTAL and PERT methods; uaux
# holds whatever those filter (the perturbation from qe for TOTAL).
#
function _filter_laguerre_2D!(B, uaux, params, connijk_lag, Je_lag, neqs, TF)
    ngl        = Int64(params.mesh.ngl)
    ngr        = Int64(params.mesh.ngr)
    nelem_semi = Int64(params.mesh.nelem_semi_inf)
    ω          = params.ω
    ω_lag      = params.ω_lag
    fx         = params.fx
    q_t_lag    = params.q_t_lag
    q_ti_lag   = params.q_ti_lag
    fqf_lag    = params.fqf_lag
    fy_t_lag   = params.fy_t_lag
    B_lag      = params.B_lag

    @inbounds for e = 1:nelem_semi

        for j = 1:ngr, i = 1:ngl
            ip = connijk_lag[e,i,j]
            for m = 1:neqs
                q_t_lag[m,i,j] = uaux[ip,m]
            end
        end

        ### Construct local derivatives for prognostic variables
        for m = 1:neqs

            for j = 1:ngr, i = 1:ngl
                acc = zero(TF)
                for k = 1:ngl
                    acc += fx[i,k] * q_t_lag[m,k,j]
                end
                q_ti_lag[i,j] = acc
            end

            ## ETA Derivative
            for j = 1:ngr, i = 1:ngl
                acc = zero(TF)
                for k = 1:ngr
                    acc += q_ti_lag[i,k] * fy_t_lag[k,j]
                end
                fqf_lag[m,i,j] = acc
            end
        end

        ## Numerical integration + DSS of the Laguerre block, fused.
        ## (2D Laguerre + AMR is not supported, so `b_lag` is never needed.)
        for j = 1:ngr, i = 1:ngl
            ip = connijk_lag[e,i,j]
            for m = 1:neqs
                B_lag[ip,m] += fqf_lag[m,i,j] * ω[i]*ω_lag[j]*Je_lag[e,i,j]
            end
        end
    end

    B .+= B_lag
    return nothing
end

function filter!(u, params, t, uaux, connijk, Je, SD::NSD_3D, ::PERT;
                 connijk_lag = FILTER_NO_CONN_LAG_3D, Je_lag = FILTER_NO_JE_LAG_3D, ladapt = false)

    # NOTE the Int64(...) conversions: St_mesh declares npoin/nelem/ngl as
    # ::Union{TInt, Missing}, so reading them straight into a loop bound leaves
    # every trip count union-typed and forces a union-split on each loop entry.
    # The old code re-read `params.mesh.ngl` inside the innermost tensor
    # contractions, paying for that on every single iteration. Hoisting to
    # concrete Int64 locals is the same typed-barrier trick _sphere_filter_kernel!
    # already uses.
    npoin = Int64(params.mesh.npoin)
    nelem = Int64(params.mesh.nelem)
    ngl   = Int64(params.mesh.ngl)
    neqs  = Int64(params.neqs)
    ω     = params.ω

    q_t   = params.q_t
    q_ti  = params.q_ti
    fx    = params.fx
    q_tij = params.q_tij
    fy_t  = params.fy_t
    fqf   = params.fqf
    fz_t  = params.fz_t
    b     = params.b
    B     = params.B

    QT    = params.QT
    AD    = params.AD

    TF    = eltype(B)

    u2uaux!(@view(uaux[:,:]), u, neqs, npoin)

    ## Loop through the elements
    @inbounds for e = 1:nelem

        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[e,i,j,k]
            for m = 1:neqs
                q_t[m,i,j,k] = uaux[ip,m]
            end
        end

        ### Construct local derivatives for prognostic variables
        for m = 1:neqs

            ## KSI derivative
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for l = 1:ngl
                    acc += fx[i,l] * q_t[m,l,j,k]
                end
                q_ti[i,j,k] = acc
            end

            ## ETA derivative
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for l = 1:ngl
                    acc += q_ti[i,l,k] * fy_t[l,j]
                end
                q_tij[i,j,k] = acc
            end

            ## ZETA derivative
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                acc = zero(TF)
                for l = 1:ngl
                    acc += q_tij[i,j,l] * fz_t[l,k]
                end
                fqf[m,i,j,k] = acc
            end
        end

        ## Do Numerical Integration (+ DSS fused in, unless AMR needs `b`)
        if ladapt
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                for m = 1:neqs
                    # NOTE: the product is written out in the original
                    # left-to-right order (fqf first) on purpose -- hoisting
                    # ω[i]*ω[j]*ω[k]*Je out of the m loop reassociates the
                    # multiplications and perturbs the result at the ulp level.
                    b[e,i,j,k,m] = fqf[m,i,j,k] * ω[i]*ω[j]*ω[k]*Je[e,i,j,k]
                end
            end
        else
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                ip = connijk[e,i,j,k]
                for m = 1:neqs
                    B[ip,m] += fqf[m,i,j,k] * ω[i]*ω[j]*ω[k]*Je[e,i,j,k]
                end
            end
        end
    end

    if ladapt == true
        DSS_nc_gather_rhs!(B, SD, QT, b,
                           params.mesh.non_conforming_facets,
                           params.mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                           params.q_el, params.q_el_pro, params.q_ghost_p,
                           params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                           params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost,
                           params.mesh.pgip_local,
                           ngl-1, neqs, params.interp)
        DSS_rhs!(B, b, connijk, nelem, ngl, neqs, SD, AD)
    end

    DSS_global_RHS!(B, params.g_dss_cache, neqs)
    for ieq = 1:neqs
        divide_by_mass_matrix!(@view(B[:,ieq]), params.vaux, params.Minv, neqs, npoin, AD)
    end
    if ladapt == true
        # all equations in one ghost exchange
        DSS_nc_scatter_rhs_cols!(@view(B[:,1:neqs]), SD, QT,
                                 params.mesh.non_conforming_facets,
                                 params.mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                 params.q_el_pro,
                                 params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPp_list_cg,
                                 params.mesh.gip2ip, params.mesh.cgip_local,
                                 ngl-1, params.interp)
    end

    @views uaux[:,1:neqs] .= B[:,1:neqs]

    uaux2u!(u, @view(uaux[:,:]), neqs, npoin)
end


# --- filter phase profiler (bench, JEXPRESSO_FILTER_TIME=1) -----------------
const FILT_PROF = zeros(8)
const FILT_PROF_N = Ref(0)
@inline _fp_on() = hevi_prof_on() && get(ENV, "JEXPRESSO_FILTER_TIME", "0") == "1"

function filter!(u, params, t, uaux, connijk, Je, SD::NSD_3D, ::TOTAL;
                 connijk_lag = FILTER_NO_CONN_LAG_3D, Je_lag = FILTER_NO_JE_LAG_3D, ladapt = false)

    # NOTE the Int64(...) conversions: St_mesh declares npoin/nelem/ngl as
    # ::Union{TInt, Missing}, so reading them straight into a loop bound leaves
    # every trip count union-typed and forces a union-split on each loop entry.
    # The old code re-read `params.mesh.ngl` inside the innermost tensor
    # contractions, paying for that on every single iteration. Hoisting to
    # concrete Int64 locals is the same typed-barrier trick _sphere_filter_kernel!
    # already uses.
    npoin = Int64(params.mesh.npoin)
    nelem = Int64(params.mesh.nelem)
    ngl   = Int64(params.mesh.ngl)
    neqs  = Int64(params.neqs)
    ω     = params.ω

    qe    = params.qp.qe

    q_t   = params.q_t
    q_ti  = params.q_ti
    fx    = params.fx
    q_tij = params.q_tij
    fy_t  = params.fy_t
    fqf   = params.fqf
    fz_t  = params.fz_t
    b     = params.b
    B     = params.B

    QT    = params.QT
    AD    = params.AD

    TF    = eltype(B)

    _fp = _fp_on(); _tA = time_ns()
    u2uaux!(@view(uaux[:,:]), u, neqs, npoin)

    ## Subtract reference state from ALL prognostic variables (ρ, ρu, ρv, ρw,
    ## ρE for TOTAL) before filtering — see 2D ::TOTAL comment for rationale.
    ## :filter_dev_eqs restricts that to a subset; (2:4) reproduces the older
    ## filter (hw/giga_les_sgsfix), which filtered ρ, ρE and the tracers as
    ## TOTALS and only the momenta as deviations.
    devr = get(params.inputs, :filter_dev_eqs, 1:neqs)
    for m in devr
        @views uaux[:,m] .-= qe[:,m]
    end

    _fp && (FILT_PROF[1] += (time_ns() - _tA) * 1e-9); _tA = time_ns()
    uf = UPPER_FILTER[]     # nothing unless :lfilter_upper (set_upper_filter!)
    FXY = FILTER_XY[]       # nothing unless :filter_basis => "orthogonal_xy" (set_filter_xy!)
    MZF = MOMENTUM_Z_FILTER[]
    MZF !== nothing && !isfinite(MZF.dt) && error("momentum_z_filter not prepared with accepted-step dt")
    zc  = params.mesh.z

    _fp && (FILT_PROF[2] += (time_ns() - _tA) * 1e-9); _tA = time_ns()
    ## Loop through the elements
    @inbounds for e = 1:nelem

        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[e,i,j,k]
            for m = 1:neqs
                q_t[m,i,j,k] = uaux[ip,m]
            end
        end

        re = uf === nothing ? 0.0 : uf.r[e]
        if re > 0.0
            for j = 1:ngl, i = 1:ngl
                uf.fxe[i,j]   = fx[i,j]   - re*uf.Hfx[i,j]
                uf.fye_t[i,j] = fy_t[i,j] - re*uf.Hfy_t[i,j]
            end
        end

        fxs, fys_t, fzs_t = fx, fy_t, fz_t
        if FXY !== nothing
            dv = _elem_vertical_dir(connijk, zc, e, ngl)
            fxs   = dv == 1 ? FXY.h   : FXY.o
            fys_t = dv == 2 ? FXY.h_t : FXY.o_t
            fzs_t = dv == 3 ? FXY.h_t : FXY.o_t
        end

        ### Construct local derivatives for prognostic variables
        for m = 1:neqs
            if MZF !== nothing && (m == 2 || m == 3)
                # Replace only the physical vertical matrix for horizontal momentum.
                # FXY matrices in both horizontal directions retain the baseline fold.
                _filter_elem_3d!(fqf, q_t, q_ti, q_tij,
                    dv == 1 ? MZF.F : fxs, dv == 2 ? MZF.Ft : fys_t,
                    dv == 3 ? MZF.Ft : fzs_t, m, ngl, TF)
            elseif re > 0.0 && m in uf.eqs
                _filter_elem_3d!(fqf, q_t, q_ti, q_tij, uf.fxe, uf.fye_t, fz_t, m, ngl, TF)
            else
                _filter_elem_3d!(fqf, q_t, q_ti, q_tij, fxs, fys_t, fzs_t, m, ngl, TF)
            end
        end

        ## Do Numerical Integration (+ DSS fused in, unless AMR needs `b`)
        if ladapt
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                for m = 1:neqs
                    # NOTE: the product is written out in the original
                    # left-to-right order (fqf first) on purpose -- hoisting
                    # ω[i]*ω[j]*ω[k]*Je out of the m loop reassociates the
                    # multiplications and perturbs the result at the ulp level.
                    b[e,i,j,k,m] = fqf[m,i,j,k] * ω[i]*ω[j]*ω[k]*Je[e,i,j,k]
                end
            end
        else
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                ip = connijk[e,i,j,k]
                for m = 1:neqs
                    B[ip,m] += fqf[m,i,j,k] * ω[i]*ω[j]*ω[k]*Je[e,i,j,k]
                end
            end
        end
    end

    _fp && (FILT_PROF[3] += (time_ns() - _tA) * 1e-9); _tA = time_ns()
    if ladapt == true
        DSS_nc_gather_rhs!(B, SD, QT, b,
                           params.mesh.non_conforming_facets,
                           params.mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                           params.q_el, params.q_el_pro, params.q_ghost_p,
                           params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                           params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost,
                           params.mesh.pgip_local,
                           ngl-1, neqs, params.interp)
        DSS_rhs!(B, b, connijk, nelem, ngl, neqs, SD, AD)
    end
    _fp && (FILT_PROF[4] += (time_ns() - _tA) * 1e-9); _tA = time_ns()

    _fp && (FILT_PROF[5] += (time_ns() - _tA) * 1e-9); _tA = time_ns()
    DSS_global_RHS!(B, params.g_dss_cache, neqs)
    _fp && (FILT_PROF[6] += (time_ns() - _tA) * 1e-9); _tA = time_ns()
    for ieq = 1:neqs
        divide_by_mass_matrix!(@view(B[:,ieq]), params.vaux, params.Minv, neqs, npoin, AD)
    end
    if ladapt == true
        # all equations in one ghost exchange
        DSS_nc_scatter_rhs_cols!(@view(B[:,1:neqs]), SD, QT,
                                 params.mesh.non_conforming_facets,
                                 params.mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                 params.q_el_pro,
                                 params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPp_list_cg,
                                 params.mesh.gip2ip, params.mesh.cgip_local,
                                 ngl-1, params.interp)
    end

    MZF !== nothing && audit_momentum_z_filter!(params, t, uaux, B, connijk, Je)

    _fp && (FILT_PROF[7] += (time_ns() - _tA) * 1e-9); _tA = time_ns()
    @views uaux[:,1:neqs] .= B[:,1:neqs]
    for m in devr
        @views uaux[:,m] .+= qe[:,m]
    end

    uaux2u!(u, @view(uaux[:,:]), neqs, npoin)
    if _fp
        FILT_PROF[8] += (time_ns() - _tA) * 1e-9
        FILT_PROF_N[] += 1
        if FILT_PROF_N[] % 50 == 0
            n = FILT_PROF_N[]; v = 1e3 .* FILT_PROF ./ n
            @printf(" [filter split] %d calls, ms: prep %.2f elem %.2f gather %.2f dss %.2f global %.2f divide %.2f scatter %.2f tail %.2f | sum %.2f\n",
                    n, v..., sum(v))
            flush(stdout)
        end
    end
end




@kernel function filter_gpu_2d!(u, qe, B, fx, fy_t, Je, ω_x, ω_y, connijk, Minv, n_x, n_y, neqs,lpert)
    ie = @index(Group, Linear)
    il = @index(Local, NTuple)
    @inbounds i = il[1]
    @inbounds j = il[2]
    @inbounds ip = connijk[ie,i,j]

    #define local arrays for element based filtering
    DIM1  = @uniform @groupsize()[1]
    DIM2  = @uniform @groupsize()[2]
    q_t  = @localmem eltype(u) (DIM1+1,DIM2+1)
    q_ti = @localmem eltype(u) (DIM1+1,DIM2+1) 
    fqf  = @localmem eltype(u) (DIM1+1,DIM2+1)

    for m=1:neqs
        if (lpert)
            @inbounds q_t[i,j] = u[ip,m]
        else
            @inbounds q_t[i,j] = u[ip,m] - qe[ip,m]
        end
        @synchronize()
        q_ti[i,j] = zero(eltype(u)) 
        for k=1:n_x
            @inbounds q_ti[i,j] += fx[i,k] * q_t[k,j]
        end
        
        @synchronize()
        fqf[i,j] = zero(eltype(u))
        for k=1:n_y
            @inbounds fqf[i,j] += q_ti[i,k] * fy_t[k,j]
        end

        @inbounds KernelAbstractions.@atomic B[ip,m] += ω_x[i]*ω_y[j]*Je[ie,i,j]*fqf[i,j] * Minv[ip]
    end
end

@kernel function filter_gpu_3d!(u, qe, B, fx, fy_t, fz_t, Je, ω_x, ω_y, ω_z, connijk, Minv, n_x, n_y, n_z, neqs, lpert)
    ie = @index(Group, Linear)
    il = @index(Local, NTuple)
    @inbounds i = il[1]
    @inbounds j = il[2]
    @inbounds k = il[3]
    @inbounds ip = connijk[ie,i,j,k]

    #define local arrays for element based filtering
    DIM   = @uniform @groupsize()[1]
    q_t   = @localmem eltype(u) (DIM+1,DIM+1,DIM+1)
    q_ti  = @localmem eltype(u) (DIM+1,DIM+1,DIM+1)
    q_tij = @localmem eltype(u) (DIM+1,DIM+1,DIM+1)
    fqf   = @localmem eltype(u) (DIM+1,DIM+1,DIM+1)

    for m=1:neqs
        if (lpert)
            @inbounds q_t[i,j,k] = u[ip,m]
        else
            @inbounds q_t[i,j,k] = u[ip,m] - qe[ip,m]
        end
        @synchronize()
        q_ti[i,j,k] = zero(eltype(u))
        for l=1:n_x
            @inbounds q_ti[i,j,k] += fx[i,l] * q_t[l,j,k]
        end

        @synchronize()
        q_tij[i,j,k] = zero(eltype(u))
        for l=1:n_y
            @inbounds q_tij[i,j,k] += q_ti[i,l,k] * fy_t[l,j]
        end

        @synchronize()
        fqf[i,j,k] = zero(eltype(u))
        for l=1:n_z
            # BUGFIX: this contracted q_ti (the ksi-filtered field) instead of
            # q_tij (ksi- AND eta-filtered), so the GPU 3D filter applied the
            # eta filter and then threw it away. The CPU path has always used
            # q_tij here; this makes filter_gpu_3d! agree with filter!.
            @inbounds fqf[i,j,k] += q_tij[i,j,l] * fz_t[l,k]
        end


        @inbounds KernelAbstractions.@atomic B[ip,m] += ω_x[i]*ω_y[j]*ω_z[k]*Je[ie,i,j,k]*fqf[i,j,k]*Minv[ip]
    end 
end


# Printed once per process, not once per re-initialisation: with AMR the filter is rebuilt at
# every re-mesh, and a production run would otherwise log the same two banners thousands of
# times (2160 of each in the 12 h M0 run).
const _FILTER_BANNER_LEGENDRE = Ref(false)
const _FILTER_BANNER_ERF      = Ref(false)

function init_filter(nop,xgl,mu_x,mesh,inputs, rank; basis = nothing)

    if rank == 0 && !_FILTER_BANNER_LEGENDRE[]
        _FILTER_BANNER_LEGENDRE[] = true
        println(" # Legendre filter")
    end
    
    f = zeros(TFloat,nop+1,nop+1)
    weight = ones(Float64,nop+1)
    exp_alpha = 36
    exp_order = 64
    quad_alpha = 1.0
    quad_order = (nop+1)/3
    erf_alpha = 0.0
    erf_order = 12
    Legendre = St_Legendre{Float128}(0.0,0.0,0.0,0.0)  
    leg = zeros(Float128,nop+1,nop+1)
    ## Legendre Polynomial matrix
    if (nop+1 == mesh.ngl)
        
        for i = 1:nop+1
            ξ = xgl[i]
            for j = 1:nop+1
                jj = j - 1
                LegendreAndDerivativeAndQ!(Legendre, jj, ξ)      
                leg[i,j] = Legendre.legendre
            end
        end
        
        ### Heirarchical Modal Legendre Basis
        leg2 = zeros(Float128,nop+1,nop+1)
        leg2 .= leg
        for i=1:nop+1
            ξ = xgl[i]
            leg2[i,1] = 0.5*(1 - ξ)
            if (nop +1 > 1)
                leg2[i,2] = 0.5*(1 + ξ)
                for j=3:nop+1
                    leg2[i,j] = leg[i,j] - leg[i,j-2]
                end
            end
        end
        # :filter_basis => "orthogonal": weight the orthogonal Legendre modes P_k
        # instead of the hierarchical ones. The hierarchical top mode is P_N - P_{N-2},
        # so damping it adds mu*c_N to P_{N-2} on every application: at N = 4,
        # mu = 0.15 the filter maps P4 -> 0.85 P4 + 0.15 P2 and is not contractive in
        # the LGL mass norm (largest singular value 1.028). Under the IMEX implicit
        # step that leak grows a horizontal P2 element mode (GIGALES upper levels,
        # Bloch K = 2pi/60 km). The orthogonal version is an orthogonal projection
        # in that norm; it changes face values (P_N(+-1) = 1), which the DSS that
        # follows averages back to continuity.
        # basis: this call's basis ("hierarchical" | "orthogonal"); nothing = :filter_basis
        # ("orthogonal_xy" builds the default hierarchical matrices here and the per-element
        # pair in set_filter_xy!)
        bas = basis === nothing ? string(get(inputs, :filter_basis, "hierarchical")) : basis
        if bas == "orthogonal"
            leg2 .= leg
            rank == 0 && basis === nothing && println(" # filter basis: orthogonal Legendre")
        end
    elseif (nop+1 == mesh.ngr)
        
        # Modes of the scaled Laguerre basis with the SAME β as the solution
        # basis and the nodes (xgl are the LGR nodes for :laguerre_beta):
        # exp(-βξ/2) (L_j(βξ) - L_{j-1}(βξ)). With β fixed to 1 here, the filter
        # kept exp(-ξ/2) exactly instead of the basis' own decay when β != 1.
        β_lag = Float128(inputs[:laguerre_beta])
        for i=1:nop+1
            ξ = xgl[i]
            for j=1:nop+1
                # L_{j-1}(βξ) by the recurrence (stable at the far nodes)
                leg[i,j] = _laguerre_rec(j-1, β_lag*ξ)[1]
            end
        end
        
        ### Scaled Laguerre Basis
        leg2 = zeros(Float128,nop+1,nop+1)
        leg2 .= leg
        for i=1:nop+1
            ξ = xgl[i]
            leg2[i,1] = exp(-β_lag*ξ/2)
            if (nop +1 > 1)
                for j=2:nop+1
                    leg2[i,j] = exp(-β_lag*ξ/2)*(leg[i,j] - leg[i,j-1])
                end
            end
        end
        
    end
    # Modal basis of the filter (:filter_basis), LGL elements only:
    #   "legendre"     (default) orthogonal Legendre modes. With GLL quadrature the filter is
    #                  then exactly non-increasing in the mass-weighted L2 norm, also after
    #                  DSS; it changes element-end values and the DSS averaging restores
    #                  continuity. Element integrals are preserved.
    #   "hierarchical" vertex modes + bubbles L_j - L_{j-2}. Keeps element-end values fixed,
    #                  but the basis is not orthogonal, so one application can INCREASE the
    #                  solution's energy (about +0.9% at mu = 0.05, nop = 4) and, applied
    #                  every step, can feed a growing mode on element-interface nodes
    #                  (seen in forced 3D BOMEX columns). No element filter can keep end
    #                  values, keep all degree < N polynomials, and be non-increasing at once.
    if nop+1 == mesh.ngl
        basis = lowercase(string(get(inputs, :filter_basis, "legendre")))
        if basis == "legendre" || basis == "orthogonal"
            leg2 .= leg
        elseif basis == "orthogonal_xy"
            # hierarchical matrices here; set_filter_xy! builds the per-element
            # orthogonal-horizontal / hierarchical-vertical pair on top of them
            rank == 0 && println(" # filter basis: orthogonal_xy (orthogonal Legendre horizontally, hierarchical vertically, per element)")
        elseif basis == "hierarchical"
            rank == 0 && @warn "filter_basis = \"hierarchical\": this filter is not energy-non-increasing and can destabilise forced flows; \"legendre\" is recommended."
        else
            error("Unknown :filter_basis = \"$basis\" (use \"legendre\", \"hierarchical\", \"orthogonal\" or \"orthogonal_xy\")")
        end
        basis == "orthogonal_xy" || rank == 0 && println(" # filter basis: ", basis)
    end
    #### Compute Inverse Matrix
    leg_inv = zeros(Float128,nop+1,nop+1)
    leg_inv .= leg2
    ierr = 0
    gaujordf!(leg_inv,nop+1,ierr)
    if (ierr != 0)
        println(" # Error in GAUJORDF in FILTER INIT")
        @info "ierr", ierr
        exit
    end
    
    ## Compute Boyd-Vandeven (ERF-LOG) Transfer function
    filter_type = inputs[:filter_type]
    if (filter_type == "erf")
        if rank == 0 && !_FILTER_BANNER_ERF[]
            _FILTER_BANNER_ERF[] = true
            println(" # erf filtering on")
        end
        
        for k=1:nop+1
            # Boyd filter
            weight[k] = vandeven_modal(k,nop+1,erf_order)
        end
    elseif (filter_type == "quad")
        if rank == 0
            println(" # quadratic filtering on")
        end
        mode_filter = floor(quad_order)   
        k0 = Int64(nop+1 - mode_filter)
        xmode2 = mode_filter*mode_filter
        weight .= 1
        for k=k0+1:nop+1
            amp = quad_alpha*(k-k0)*(k-k0)/(xmode2)
            weight[k] = 1.0 - amp
        end
    elseif (filter_type == "exp")
        if rank == 0
            println(" # exponential filtering on")
        end
        for k=1:nop+1
            weight[k] = exp(-exp_alpha*(Float64(k-1)/nop)^exp_order)
        end
    end

    ### Use Laguerre Weights perhaps???
    #=if (nop +1 == mesh.ngr)
    ξω2 = basis_structs_ξ_ω!(LGR(), mesh.ngr-1,inputs[:laguerre_beta])
    ξ2,ω2 = ξω2.ξ, ξω2.ω 
    for k=1:nop+1
    weight[k] = ω2[k]
    end
    end=# ####This doesn't do a good job 

    ## Construct 1D Filter matrix
    for i=1:nop+1
        for j=1:nop+1
            sum = 0
            for k=1:nop+1
                sum = sum + leg2[i,k] * weight[k] * leg_inv[k,j]
            end
            f[i,j] = mu_x * sum
        end
        f[i,i] = f[i,i] + (1.0 - mu_x)
    end
    # :filter_power => n: the 1D filter applied n times, folded into one matrix (f^n), so
    # one application per step damps the grid scale as n per-step applications would --
    # the explicit run filters once per STAGE, 5 stages per step at a step 10x smaller
    # than IMEX's, so matching it per unit time takes n ~ 50 at IMEX dt 2.
    npow = Int(get(inputs, :filter_power, 1))
    if npow > 1
        f = f^npow
        rank == 0 && println(" # filter folded to its power ", npow)
    end
    return f
end


function gaujordf!(a,n,ierr)
    
    ## Initialize
    ierr = 0
    eps = 1.0e-9
    ipiv = zeros(Int64,n)
    indr = zeros(Int64,n)
    indc = zeros(Int64,n)  

    for i=1:n
        big = 0

        ## Pivot Search
        irow = -1
        icol = -1
        
        for j=1:n
            if (ipiv[j] != 1)
                for k = 1:n
                    if (ipiv[k] == 0)
                        if (abs(a[j,k]) >= big)
                            big = abs(a[j,k])
                            irow = j
                            icol = k
                        end
                    elseif (ipiv[k] > 1)
                        ierr = -ipiv
                        return nothing
                    end
                end
            end
        end
        
        ipiv[icol] = ipiv[icol] + 1

        ## Swap rows
        
        if (irow != icol)
            for l=1:n
                dum = a[irow,l]
                a[irow,l] = a[icol,l]
                a[icol,l] = dum
            end
        end
        indr[i] = irow
        indc[i] = icol
        if (abs(a[icol,icol]) < eps)
            @info "small Gauss Jordan Pivot:", icol, a[icol,icol]
            ierr = icol
            return nothing
        end
        piv = 1.0/a[icol,icol]
        a[icol,icol] = 1.0
        for l=1:n
            a[icol,l] = a[icol,l]*piv
        end
        
        for ll=1:n
            if (ll != icol)
                dum = a[ll,icol]
                a[ll,icol] = 0.0
                for l=1:n
                    a[ll,l] = a[ll,l] - a[icol,l]*dum
                end
            end
        end
    end
    
    ## Unscramble Matrix
    
    for l=n:-1:1
        if (indr[l] != indc[l])
            for k = 1:n
                dum = a[k,indr[l]]
                a[k,indr[l]] = a[k,indc[l]]
                a[k,indc[l]] = dum
            end
        end
    end

end 

function vandeven_modal(kk,ngl,p)
    
    ## Constants - ERF
    pe=0.3275911
    a1=0.254829592
    a2=-0.284496736
    a3=1.421413741
    a4=-1.453152027
    a5=1.061405429

    ## Constants - Vandeven
    n=ngl-1
    k=kk-1
    i=2*n/3
    eps=1.0e-10

    if (k <= i)
        x = 0
        return 1
    elseif (k > i && k < n)
        x = Float64(k-i)/Float64(n - i)
        omega = abs(x) - 0.5
        xlog = log(1.0-4.0*omega^2)
        c = 4.0 * omega^2
        diff = abs(x-0.5)
        if (diff < eps)
            square_root = 1
        else
            square_root = sqrt(-xlog/c)
        end
        
        z = 2.0 * sqrt(p) * omega * square_root
        zc = abs(z)
        
        ## ERF
        t = 1.0/(1.0 + pe * zc)
        c = 1.0 - (a1 * t + a2*t^2 + a3*t^3 + a4*t^4 + a5*t^5) * exp(-zc*zc)
        if (zc < eps)
            c = 0.0
        else
            c = c*z/zc
        end
        return 0.5 * (1.0 - c)
        
    elseif(k == n)
        x=1
        return 0.0
    else
        println(" # problem in Vandeven_modal")
        exit
    end
end


"""
    filter_step!(u, params, t)

Apply the modal filter (`:lfilter`) to the state `u` once. Called by the
filter DiscreteCallback in `time_loop!` (TimeIntegrators.jl) after every
completed time step, on `integrator.u`.

The filter used to run at the start of every right-hand-side evaluation and
overwrite the stage input in place, i.e. once per Runge-Kutta stage. That
alters the stage states the RK scheme combines (including the step's base
state, reused by later stages), so the step is no longer the scheme's update;
in forced 3D flows (e.g. BOMEX radiative cooling or subsidence) it produced a
growing horizontally uniform column mode. Filtering once per completed step
keeps every RK step consistent. The effective damping per unit time is
smaller for the same `mu_x`/`mu_y`/`mu_z` than with the old per-stage
placement (one application per step instead of one per stage).
"""
function filter_step!(u, params, t)
    backend = params.inputs[:backend]
    if backend == CPU()
        reset_filters!(params)
        if params.laguerre
            reset_laguerre_filters!(params)
            filter!(u, params, t, params.uaux, params.mesh.connijk, params.metrics.Je,
                    params.SD, params.SOL_VARS_TYPE;
                    connijk_lag = params.mesh.connijk_lag, Je_lag = params.metrics_lag.Je,
                    ladapt = params.lnc_facets)
        else
            filter!(u, params, t, params.uaux, params.mesh.connijk, params.metrics.Je,
                    params.SD, params.SOL_VARS_TYPE; ladapt = params.lnc_facets)
        end
    else
        filter_step_gpu!(u, params, params.SD)
    end
    return nothing
end

filter_step_gpu!(u, params, ::NSD_1D) = nothing  # no 1D filter (as before)

function filter_step_gpu!(u, params, ::NSD_3D)
    backend = params.inputs[:backend]
    lpert   = params.SOL_VARS_TYPE == PERT()
    k1 = utouaux_gpu!(backend)
    k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
       workgroupsize = (params.neqs))
    params.B .= TFloat(0.0)
    kf = filter_gpu_3d!(backend,(Int64(params.mesh.ngl), Int64(params.mesh.ngl), Int64(params.mesh.ngl)))
    kf(@view(params.uaux[:,:]), params.qp.qe, params.B, params.fx, params.fy_t, params.fz_t,
       params.metrics.Je, params.ω, params.ω, params.ω, params.mesh.connijk, params.Minv,
       params.mesh.ngl, params.mesh.ngl, params.mesh.ngl, params.neqs, lpert;
       ndrange = (params.mesh.nelem * params.mesh.ngl, params.mesh.ngl, params.mesh.ngl),
       workgroupsize = (params.mesh.ngl, params.mesh.ngl, params.mesh.ngl))

    KernelAbstractions.synchronize(backend)
    if (lpert)
        params.uaux[:,1:params.neqs] .= params.B
    else
        params.uaux .= params.B .+ params.qp.qe
    end
    kf = uauxtou_gpu!(backend)
    kf(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
       workgroupsize = (params.mesh.ngl,params.neqs))

    KernelAbstractions.synchronize(backend)
    return nothing
end

function filter_step_gpu!(u, params, ::NSD_2D)
    backend = params.inputs[:backend]
    lpert   = params.SOL_VARS_TYPE == PERT()
    k1 = utouaux_gpu!(backend)
    k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
       workgroupsize = (params.mesh.ngl, params.neqs))
    params.B .= TFloat(0.0)
    kf = filter_gpu_2d!(backend,(Int64(params.mesh.ngl), Int64(params.mesh.ngl)))
    kf(params.uaux, params.qp.qe, params.B, params.fx, params.fy_t, params.metrics.Je,
       params.ω, params.ω,
       params.mesh.connijk, params.Minv, 
       params.mesh.ngl, params.mesh.ngl, params.neqs, lpert;
       ndrange = (params.mesh.nelem * params.mesh.ngl, params.mesh.ngl),
       workgroupsize = (params.mesh.ngl, params.mesh.ngl))
    KernelAbstractions.synchronize(backend)
    if (params.laguerre)
        params.B_lag .= TFloat(0.0)
        kf = filter_gpu_2d!(backend,(Int64(params.mesh.ngl), Int64(params.mesh.ngr)))
        kf(params.uaux, params.qp.qe, params.B_lag, params.fx, params.fy_t_lag, params.metrics_lag.Je, 
           params.ω, params.ω_lag,
           params.mesh.connijk_lag, params.Minv,
           params.mesh.ngl, params.mesh.ngr, params.neqs, lpert;
           ndrange = (params.mesh.nelem_semi_inf * params.mesh.ngl, params.mesh.ngr),
           workgroupsize = (params.mesh.ngl, params.mesh.ngr))

        KernelAbstractions.synchronize(backend)

        params.B .+= params.B_lag
    end
    if (lpert)
        params.uaux .= params.B
    else
        params.uaux .= params.B .+ params.qp.qe
    end
    kf = uauxtou_gpu!(backend)
    kf(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
       workgroupsize = (params.mesh.ngl,params.neqs))
    KernelAbstractions.synchronize(backend)
    return nothing
end
