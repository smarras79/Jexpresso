#---------------------------------------------------------------------------------
# sphere_rhs.jl
#
# The right-hand side of the shallow water equations on the spherical shell,
# assembled by the SPECTRAL ELEMENT METHOD — no finite differences anywhere.
#
# Continuous Galerkin, strong form, exactly the convention of
# _expansion_inviscid!(…, NSD_2D, ContGal) in src/kernel/operators/rhs.jl, with
# the third flux component and the third metric direction added:
#
#   rhs_el[e,i,j,eq] -= ω_i ω_j J [ (∂F/∂x + ∂G/∂y + ∂H/∂z) - S ]
#
#   ∂F/∂x = dξdx ∂F/∂ξ + dηdx ∂F/∂η          (and likewise for G,y and H,z)
#   ∂F/∂ξ = Σ_k dψ[k,i] F[k,j]               the LGL differentiation matrix
#
# then DIRECT STIFFNESS SUMMATION (the `+=` into the global array, which is what
# makes the solution continuous across elements) and a division by the diagonal
# mass matrix:
#
#   ∂q/∂t = M⁻¹ Σ_e rhs_el .
#
# There is NO boundary term. The shell is a closed manifold: ∫_Γ vanishes
# identically, as the paper notes for the CG case (Marras, Kopera & Giraldo
# 2015, section 4.1, below Eq. 14). The "periodicity" is the topology itself,
# enforced by the node numbering built in sphere_mesh.jl.
#
# The fluxes come from the case's user_flux!, the sources from its user_source!,
# through the ordinary Jexpresso callbacks — this file never hard-codes an
# equation.
#
# ALSO HERE: the ARTIFICIAL DIFFUSION δν∇²q of Eq. (8b), assembled in weak form
# with the SURFACE (Laplace-Beltrami) gradient. See _sphere_visc! below for why
# the flat viscous path of rhs.jl cannot supply it.
#
# ALSO HERE: the modal filter. The paper applies a Boyd-Vandeven filter at every
# step, "chosen to reduce by 5% the highest modes only", because the inviscid
# high-order solution of an advective problem grows spurious grid-scale modes.
# What is implemented is the exponential modal filter, which serves the same
# purpose and has the same knobs; see sphere_filter! below.
#
# ON MORE THAN ONE RANK
# ---------------------
# Everything in this file is an element loop that accumulates into a global
# npoin-length array and then divides by the mass matrix — the RHS, the filter's
# mass-weighted average, the relative vorticity. That accumulation is a sum over
# the elements touching a node, so on a partition seam each rank holds only its
# own share of it, and the division by M has to wait until the shares have been
# added up across ranks. _sphere_dss_scale! does both, in that order, for all
# three; the element kernels stay pure local algebra and know nothing about MPI.
#
# There is deliberately NO halo exchange of the state q. assemble_mpi! sends the
# assembled value back to the ranks that contributed to it, so after every stage
# a mirrored node carries bit-for-bit what its owner carries; the RK update and
# the Lagrange projection are node-local, so they preserve that. The state is
# therefore consistent everywhere it is duplicated, with no separate
# communication step and no ghost elements.
#
# S. Marras & contributors
#---------------------------------------------------------------------------------

export St_sphere_params
export build_sphere_params
export sphere_rhs!
export sphere_filter!
export build_sphere_filter_matrix
export sphere_relative_vorticity!


#---------------------------------------------------------------------------------
# Scratch space, allocated once and reused every stage of every step.
#---------------------------------------------------------------------------------
mutable struct St_sphere_params{TFloat, TDSS, TDSS1, TNC}
    neqs ::Int
    F    ::Array{TFloat, 3}    # ngl × ngl × neqs
    G    ::Array{TFloat, 3}
    H    ::Array{TFloat, 3}
    S    ::Array{TFloat, 3}
    Filt ::Array{TFloat, 2}    # ngl × ngl modal filter (identity when disabled)
    qf   ::Array{TFloat, 3}    # ngl × ngl × neqs filter scratch
    acc  ::Array{TFloat, 2}    # npoin × neqs   filter accumulator
    lfilter ::Bool
    μ    ::Array{TFloat, 1}    # neqs : artificial viscosity, per equation (0 = off)
    lvisc   ::Bool             # any μ[ieq] > 0
    gξ   ::Array{TFloat, 3}    # ngl × ngl × neqs  ν ∇ₛq · a¹  at the LGL nodes
    gη   ::Array{TFloat, 3}    # ngl × ngl × neqs  ν ∇ₛq · a²

    #
    # SOURCES THAT CONTAIN DERIVATIVES (:lsource_derivatives => true). One
    # element's worth of the case's fields (user_source_fields!) and of their
    # surface gradient ∇ₛf, Cartesian components, at the LGL nodes. Overwritten
    # element by element; see build_gradient_el! in operators.jl.
    #
    Sf    ::Array{TFloat, 3}   # ngl × ngl × nsf
    dSfdx ::Array{TFloat, 3}
    dSfdy ::Array{TFloat, 3}
    dSfdz ::Array{TFloat, 3}
    nsf     ::Int              # number of fields (:nsource_fields)
    lsrcder ::Bool

    #
    # PARALLEL DIRECT STIFFNESS SUMMATION. `nothing` on one rank; on more, the
    # assembler caches of src/kernel/mpi/mpi_communications.jl, built once here
    # and reused by every stage of every step. Two of them because the cache is
    # sized by the COLUMN COUNT of the array it assembles:
    #
    #   dss   neqs columns : the RHS, and the filter accumulator
    #   dss1  one column   : the vorticity accumulator
    #
    # Every one of those three is a sum over the elements that touch a node, so
    # on a partition boundary each rank holds only its own share and the sum has
    # to be completed across ranks BEFORE the M⁻¹ scaling. Getting this wrong is
    # not a small error: the boundary nodes would carry a fraction of their
    # divergence, which is a seam of spurious forcing right through the mesh.
    #
    # Typed as PARAMETERS rather than as Union{Nothing,AssemblerCache}: this file
    # is included before kernel/mpi/mpi_communications.jl, so the cache type does
    # not exist yet when the struct is defined. The parameters carry it exactly
    # — Nothing in serial, AssemblerCache in parallel — with no dynamic dispatch
    # either way.
    dss  ::TDSS
    dss1 ::TDSS1
    nc   ::TNC
end


function build_sphere_params(mesh::St_mesh, metrics::St_sphere_metrics, inputs;
                             neqs = 4, TF = TFloat, nc = nothing)

    ngl = Int(mesh.ngl)

    lfilter = get(inputs, :lfilter, false) == true
    Filt    = lfilter ? build_sphere_filter_matrix(metrics.ξ, inputs, TF) :
                        Matrix{TF}(I, ngl, ngl)

    μ     = build_sphere_viscosity(inputs, neqs, TF)
    lvisc = any(>(zero(TF)), μ)

    # Sources that contain derivatives. One slot is kept when the feature is
    # off so that no array is empty; the kernel never reads it.
    lsrcder = get(inputs, :lsource_derivatives, false) == true
    nsf     = lsrcder ? Int(get(inputs, :nsource_fields, 0)) : 0
    lsrcder && nsf < 1 &&
        error(" # ERROR sphere_rhs.jl: :lsource_derivatives => true needs :nsource_fields >= 1, the number of fields user_source_fields! defines.")
    nsfa    = max(nsf, 1)

    # setup_assembler is COLLECTIVE (Alltoall + Barrier), so it is called on
    # every rank or on none — never inside a branch that only some ranks take.
    npoin  = Int(mesh.npoin)
    nparts = MPI.Comm_size(get_mpi_comm())
    dss    = nparts > 1 ?
             setup_assembler(mesh.SD, zeros(TF, npoin, neqs), mesh.ip2gip, mesh.gip2owner) : nothing
    dss1   = nparts > 1 ?
             setup_assembler(mesh.SD, zeros(TF, npoin, 1),    mesh.ip2gip, mesh.gip2owner) : nothing

    # Not St_sphere_params{TF}(...): TF is inferred from the arrays, and the two
    # assembler-cache parameters are inferred from dss/dss1.
    return St_sphere_params(neqs,
                            zeros(TF, ngl, ngl, neqs),
                            zeros(TF, ngl, ngl, neqs),
                            zeros(TF, ngl, ngl, neqs),
                            zeros(TF, ngl, ngl, neqs),
                            Filt,
                            zeros(TF, ngl, ngl, neqs),
                            zeros(TF, npoin, neqs),
                            lfilter,
                            μ,
                            lvisc,
                            zeros(TF, ngl, ngl, neqs),
                            zeros(TF, ngl, ngl, neqs),
                            zeros(TF, ngl, ngl, nsfa),
                            zeros(TF, ngl, ngl, nsfa),
                            zeros(TF, ngl, ngl, nsfa),
                            zeros(TF, ngl, ngl, nsfa),
                            nsf, lsrcder,
                            dss, dss1, nc)
end


#
# The tail every assembled quantity shares: complete the direct stiffness
# summation across ranks, then divide by the (already globally assembled) mass.
#
# `a` is npoin × m and holds this rank's PARTIAL sums on shared nodes when it is
# called; on return every node — owned or mirrored — holds the full sum divided
# by M, i.e. exactly what the serial code had.
#
@inline function _sphere_dss_scale!(a::AbstractMatrix{TF}, Minv::AbstractVector{TF},
                                    npoin::Int, m::Int, dss, nc=nothing) where {TF}
    #
    # THE VIEW IS NOT COSMETIC. assemble_mpi! takes the number of columns to
    # exchange from `size(a, 2)` — from the ARRAY, not from the cache — while the
    # send/receive buffers were sized by the width the cache was BUILT with. The
    # RHS handed in here is the integrator's state array, which is npoin × neqs+1
    # (define_q carries one spare column), so passing it whole against an
    # neqs-wide cache writes one column past the end of every buffer. That is a
    # heap overflow, and it showed up as `corrupted size vs. prev_size` and
    # SIGABRT partway into the first parallel run, not as a wrong number.
    #
    # Slicing to exactly the cache's width makes the two agree by construction.
    # The spare column is never assembled, which is right: the kernels zero it
    # and write only 1:neqs.
    #
    dss === nothing || assemble_mpi!(view(a, :, 1:m), dss)
    if nc !== nothing
        _sphere_collect!(nc, a, m)
        _sphere_fold!(nc, m)
        for j in 1:m, k in eachindex(nc.inverse)
            nc.values[k,j] *= nc.inverse[k]
        end
    end
    @inbounds for j = 1:m, ip = 1:npoin
        a[ip,j] *= Minv[ip]
    end
    nc === nothing || _sphere_scatter!(a, nc, m)
    return a
end


#---------------------------------------------------------------------------------
# build_sphere_viscosity(inputs, neqs, TF)
#
# The per-equation artificial viscosity ν of Eq. (8b), read from the deck with
# the SAME switches the flat cases use:
#
#   :lvisc            => false   master switch. Off ⇒ ν ≡ 0, whatever :μ says.
#   :μ                          the coefficient, in m²/s. A scalar applies to
#                               every equation listed in :ivisc_equations; a
#                               vector of length neqs is taken per equation and
#                               :ivisc_equations then only selects from it.
#   :ivisc_equations  => 2:neqs which equations are diffused. The paper puts
#                               δν∇²(φu) in the MOMENTUM equation only — the
#                               continuity equation ∂φ/∂t + ∇·(φu) = 0 carries no
#                               diffusion, and diffusing φ leaks mass across the
#                               shell's height gradients for no physical reason.
#                               Hence the default, which is deliberately NOT
#                               "all equations".
#
# With :visc_model => DSGS_SW() the same entries are dimensionless MULTIPLIERS
# of the element coefficient ν_e of the shell DynSGS (sphere_dsgs.jl): the
# viscous term then takes μ[ieq]·ν_e. A case that diffuses the outcrops of a
# thin layer can list the continuity equation too (:ivisc_equations =>
# [1,2,3,4]): mass diffused with the momentum refills a film node, on a time
# scale Δx²/ν, which its neighbours' pressure otherwise keeps accelerating.
#---------------------------------------------------------------------------------
function build_sphere_viscosity(inputs, neqs::Int, TF = TFloat)

    μ = zeros(TF, neqs)

    get(inputs, :lvisc, false) == true || return μ

    μin = get(inputs, :μ, 0.0)
    ieq_visc = get(inputs, :ivisc_equations, 2:neqs)

    for ieq in ieq_visc
        1 <= ieq <= neqs ||
            error(string(" # ERROR sphere_rhs.jl: :ivisc_equations lists equation ", ieq,
                         ", but this case has ", neqs, " equations."))
        μ[ieq] = TF(μin isa Number ? μin : μin[ieq])
    end

    any(<(zero(TF)), μ) &&
        error(" # ERROR sphere_rhs.jl: :μ must be non-negative; a negative viscosity is anti-diffusive and blows up immediately.")

    return μ
end


#---------------------------------------------------------------------------------
# sphere_rhs!(RHS, q, qe, mesh, metrics, sp, SVT[, ds])
#
# RHS  npoin × neqs, overwritten with ∂q/∂t.
# q    npoin × (neqs+1) conservative state (only the first neqs columns are read)
# qe   npoin × (neqs+1) reference state handed to the user callbacks
# ds   the shell DynSGS (sphere_dsgs.jl), or `nothing` (the default): the
#      viscous term then takes sp.μ[ieq] itself, as it always did. With a
#      St_sphere_dsgs it takes sp.μ[ieq]·ν_e, and on the first call of a step
#      (ds.due) the kernel also sets ν_e from each element's own residual.
#---------------------------------------------------------------------------------
#
# TYPED FUNCTION BARRIER — the same pattern as _viscous_rhs_el_2d! in
# src/kernel/operators/rhs.jl, and it is not optional here.
#
# St_mesh is a Base.@kwdef struct whose fields carry NO type annotation, so
# `mesh.coords`, `mesh.connijk`, `mesh.npoin` … are all `::Any`. Reading them inside
# the element loop makes every access a dynamic lookup that boxes its result:
# on the Galewsky run that cost 63 G allocations / 1.1 TiB and roughly 10x the
# runtime. Hoisting them into concretely-typed arguments once per call lets
# Julia specialise the kernel below, and the inner loops become allocation-free.
#
# Anything read per element or per node belongs in the signature. Anything read
# once per call (SD, the user callbacks' `mesh` argument) can stay dynamic.
#
function sphere_rhs!(RHS, q, qe,
                     mesh::St_mesh,
                     metrics::St_sphere_metrics,
                     sp::St_sphere_params,
                     SVT,
                     ds = nothing)

    _sphere_rhs_kernel!(RHS, q, qe,
                        mesh.connijk, mesh.coords,
                        Int(mesh.nelem), Int(mesh.ngl), Int(mesh.npoin),
                        mesh, mesh.SD,
                        metrics.Je,
                        metrics.dξdx, metrics.dξdy, metrics.dξdz,
                        metrics.dηdx, metrics.dηdy, metrics.dηdz,
                        metrics.dψ, metrics.ω,
                        sp.F, sp.G, sp.H, sp.S, Int(sp.neqs), SVT,
                        sp.lvisc, sp.μ, sp.gξ, sp.gη,
                        sp.Sf, sp.dSfdx, sp.dSfdy, sp.dSfdz, sp.nsf, sp.lsrcder,
                        ds)

    # cross-rank DSS (a no-op on one rank), then M⁻¹
    _sphere_dss_scale!(RHS, metrics.Minv, Int(mesh.npoin), Int(sp.neqs), sp.dss, sp.nc)

    return RHS
end

function _sphere_rhs_kernel!(RHS::AbstractMatrix{TF}, q, qe,
                             connijk, crd::AbstractMatrix{TF},
                             nelem::Int, ngl::Int, npoin::Int,
                             mesh, SD,
                             Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dψ, ω,
                             F, G, H, S, neqs::Int, SVT,
                             lvisc::Bool, μ::AbstractVector{TF}, gξ, gη,
                             Sf, dSfdx, dSfdy, dSfdz, nsf::Int, lsrcder::Bool,
                             ds = nothing) where {TF}

    fill!(RHS, zero(TF))

    # Shell DynSGS (sphere_dsgs.jl): on the first call of a step every element
    # keeps its own ∇ₛ·F − S and sets its ν_e before its viscous term.
    due = ds !== nothing && ds.due

    @inbounds for iel = 1:nelem

        #--- sources that contain derivatives (:lsource_derivatives): the
        #    case's fields at the element's nodes, then their surface gradient
        if lsrcder
            for j = 1:ngl, i = 1:ngl
                ip = connijk[iel,i,j]
                user_source_fields!(@view(Sf[i,j,:]), @view(q[ip,:]), @view(qe[ip,:]),
                                    CL(), SVT;
                                    neqs = neqs,
                                    x = crd[1, ip], y = crd[2, ip], z = crd[3, ip],
                                    ip = ip)
            end
            build_gradient_el!(dSfdx, dSfdy, dSfdz, Sf, dψ,
                                            dξdx, dξdy, dξdz,
                                            dηdx, dηdy, dηdz,
                                            iel, ngl, nsf)
        end

        #--- fluxes and sources at the element's LGL nodes
        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j]

            user_flux!(@view(F[i,j,:]), @view(G[i,j,:]), @view(H[i,j,:]),
                       SD, @view(q[ip,:]), @view(qe[ip,:]),
                       mesh, CL(), SVT; neqs = neqs, ip = ip)

            if lsrcder
                user_source!(@view(S[i,j,:]), @view(q[ip,:]), @view(qe[ip,:]),
                             @view(Sf[i,j,:]),
                             @view(dSfdx[i,j,:]), @view(dSfdy[i,j,:]), @view(dSfdz[i,j,:]),
                             npoin, CL(), SVT;
                             neqs = neqs,
                             x = crd[1, ip], y = crd[2, ip], z = crd[3, ip])
            else
                user_source!(@view(S[i,j,:]), @view(q[ip,:]), @view(qe[ip,:]),
                             npoin, CL(), SVT;
                             neqs = neqs,
                             x = crd[1, ip], y = crd[2, ip], z = crd[3, ip])
            end
        end

        #--- surface divergence + direct stiffness summation
        for ieq = 1:neqs
            for j = 1:ngl
                ωj = ω[j]
                for i = 1:ngl

                    Jij  = Je[iel,i,j]
                    ωJac = ω[i]*ωj*Jij

                    dFdξ = dFdη = zero(TF)
                    dGdξ = dGdη = zero(TF)
                    dHdξ = dHdη = zero(TF)
                    for k = 1:ngl
                        dξ_ki = dψ[k,i]
                        dη_kj = dψ[k,j]
                        dFdξ += dξ_ki*F[k,j,ieq];  dFdη += dη_kj*F[i,k,ieq]
                        dGdξ += dξ_ki*G[k,j,ieq];  dGdη += dη_kj*G[i,k,ieq]
                        dHdξ += dξ_ki*H[k,j,ieq];  dHdη += dη_kj*H[i,k,ieq]
                    end

                    dFdx = dFdξ*dξdx[iel,i,j] + dFdη*dηdx[iel,i,j]
                    dGdy = dGdξ*dξdy[iel,i,j] + dGdη*dηdy[iel,i,j]
                    dHdz = dHdξ*dξdz[iel,i,j] + dHdη*dηdz[iel,i,j]

                    divS = (dFdx + dGdy + dHdz) - S[i,j,ieq]
                    due && (ds.del[i,j,ieq] = divS)
                    RHS[connijk[iel,i,j], ieq] -= ωJac*divS
                end
            end
        end

        #--- the element's DynSGS coefficient, once per step
        due && _sphere_dsgs_element!(ds, iel, q, qe, connijk, ngl)

        #--- artificial diffusion, δν∇ₛ²q, in weak form
        lvisc && _sphere_visc_el!(RHS, q, connijk, iel, ngl,
                                  Je, dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                                  dψ, ω, μ, gξ, gη, neqs,
                                  ds === nothing ? one(TF) : ds.ν[iel])
    end

    #
    # M⁻¹ — but not yet. In parallel the sums above are still PARTIAL on every
    # node that a neighbouring rank also touches, so the cross-rank half of the
    # direct stiffness summation has to happen first. Both are done by
    # _sphere_dss_scale! in sphere_rhs!, which is also where the assembler cache
    # lives; the kernel itself stays pure element algebra.
    #
    return RHS
end


#---------------------------------------------------------------------------------
# _sphere_visc_el!  — the δν∇²(φu) of Marras/Kopera/Giraldo Eq. (8b), one element.
#
# WHY THIS IS NOT THE FLAT VISCOUS PATH
# -------------------------------------
# ∇² on a shell is the LAPLACE-BELTRAMI operator, and it is built from the same
# 3×2 manifold metrics as the divergence in the kernel above:
#
#   ∇ₛq = a¹ ∂q/∂ξ + a² ∂q/∂η ,   a¹ = (dξdx,dξdy,dξdz) , a² = (dηdx,dηdy,dηdz)
#
# The viscous machinery in src/kernel/operators/rhs.jl builds ∇q from the flat
# 2×2 inverse Jacobian (dξdx, dξdy, dηdx, dηdy — no z), so it cannot even be
# CALLED here: the shell's metric has a third component and the flat one has no
# slot for it. Dropping that component is not an approximation, it is a
# different operator — it differentiates along the projection of the shell onto
# the z = 0 plane, which is singular at the equator. Hence a kernel of its own,
# and hence the fact that setting :lvisc => true did nothing at all before this:
# the shell RHS simply never had a viscous branch.
#
# WEAK FORM
# ---------
# The shell is CLOSED, so integration by parts leaves no boundary term at all —
# the same argument the inviscid part makes:
#
#   ∫ ψ ν∇ₛ²q dΩ = -∫ ∇ₛψ · (ν ∇ₛq) dΩ .
#
# This is the form to use, not the strong ν∇ₛ·(∇ₛq): it needs only ONE
# derivative of the (only C⁰-continuous) solution, it is symmetric negative
# semi-definite by construction — so the term can only ever REMOVE energy, never
# add it, which is exactly what "artificial diffusion that stabilises" has to
# mean — and it is exactly what the flat CG path does.
#
# With the tensor-product nodal basis, ∂ψ_{ij}/∂ξ|_{kl} = dψ[i,k] δ_{jl} and
# ∂ψ_{ij}/∂η|_{kl} = δ_{ik} dψ[j,l], the double sum collapses to two lines:
#
#   ∫∇ₛψ_{ij}·(ν∇ₛq) = Σ_k ω_k ω_j J_{kj} dψ[i,k] gξ_{kj}
#                    + Σ_l ω_i ω_l J_{il} dψ[j,l] gη_{il}
#
#   gξ = ν ∇ₛq·a¹ ,  gη = ν ∇ₛq·a²        (evaluated once per node, per equation)
#
# and it is subtracted from RHS with the sign above, i.e. with the SAME sign as
# the divergence, since the kernel writes `RHS -= ω J (∇·F - S)` and this is
# `RHS -= ∫∇ψ·(ν∇q)`.
#
# THE VECTOR LAPLACIAN, AND WHY COMPONENTWISE IS RIGHT HERE
# ---------------------------------------------------------
# q[2:4] are the CARTESIAN components of φu, and this diffuses each of them
# separately with the scalar Laplace-Beltrami operator — literally what "∇²(φu)"
# means when ∇ = (∂x,∂y,∂z)ᵀ, as it is defined in the paper. It is not the
# covariant (Bochner) vector Laplacian: the two differ by curvature terms of
# order ν|φu|/r², i.e. ~1e5 × 8e6 / 4e13 ≈ 2e-8 m/s² against a Coriolis term of
# ~1e-4 × 8e6 ≈ 8e2 in the same units — ten orders of magnitude down, and this
# is an artificial term whose coefficient is itself a modelling choice. The part
# of it that matters, the small NORMAL component the componentwise operator
# leaves behind, is removed exactly by the Lagrange projection that already runs
# after every RK stage.
#---------------------------------------------------------------------------------
function _sphere_visc_el!(RHS::AbstractMatrix{TF}, q, connijk, iel::Int, ngl::Int,
                          Je, dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                          dψ, ω, μ::AbstractVector{TF}, gξ, gη, neqs::Int,
                          scale = one(TF)) where {TF}

    @inbounds for ieq = 1:neqs

        # scale is the element's DynSGS ν_e (sphere_dsgs.jl), and μ then the
        # per-equation multipliers; 1 on the constant-ν path, where μ·1 is μ
        # to the bit
        ν = μ[ieq]*TF(scale)
        ν > zero(TF) || continue

        #--- ν ∇ₛq at every node of the element, in the contravariant basis
        for j = 1:ngl, i = 1:ngl

            dqdξ = dqdη = zero(TF)
            for k = 1:ngl
                dqdξ += dψ[k,i]*q[connijk[iel,k,j], ieq]
                dqdη += dψ[k,j]*q[connijk[iel,i,k], ieq]
            end

            a1x = dξdx[iel,i,j]; a1y = dξdy[iel,i,j]; a1z = dξdz[iel,i,j]
            a2x = dηdx[iel,i,j]; a2y = dηdy[iel,i,j]; a2z = dηdz[iel,i,j]

            # ∇ₛq, tangential by construction (a¹ and a² are tangent vectors)
            qx = dqdξ*a1x + dqdη*a2x
            qy = dqdξ*a1y + dqdη*a2y
            qz = dqdξ*a1z + dqdη*a2z

            gξ[i,j,ieq] = ν*(qx*a1x + qy*a1y + qz*a1z)
            gη[i,j,ieq] = ν*(qx*a2x + qy*a2y + qz*a2z)
        end

        #--- -∫ ∇ₛψ·(ν∇ₛq), then direct stiffness summation
        for j = 1:ngl, i = 1:ngl

            t = zero(TF)
            for k = 1:ngl
                t += ω[k]*ω[j]*Je[iel,k,j]*dψ[i,k]*gξ[k,j,ieq] +
                     ω[i]*ω[k]*Je[iel,i,k]*dψ[j,k]*gη[i,k,ieq]
            end

            RHS[connijk[iel,i,j], ieq] -= t
        end
    end

    return RHS
end


#---------------------------------------------------------------------------------
# build_sphere_filter_matrix(ξ, inputs, TF)
#
# The exponential modal filter, in nodal form: Filt = V Σ V⁻¹ where V is the
# Legendre Vandermonde on the LGL points and Σ damps the high modes,
#
#   σ_k = 1                                        for k ≤ k₀
#   σ_k = 1 - α ((k - k₀)/(N - k₀))^s              for k > k₀
#
# so σ_N = 1 - α: :filter_alpha is literally "how much the TOP mode is reduced
# by". The paper's Boyd-Vandeven filter "chosen to reduce by 5% the highest
# modes only" corresponds to α = 0.05 with a large s and k₀ near N, which is the
# default here.
#
#   :filter_alpha  damping of the highest mode          (default 0.05)
#   :filter_order  exponent s: larger = sharper cutoff  (default 8)
#   :filter_kcut   first damped mode k₀, as a fraction of N (default 2/3)
#---------------------------------------------------------------------------------
function build_sphere_filter_matrix(ξ, inputs, TF = TFloat)

    ngl = length(ξ)
    N   = ngl - 1

    α  = TF(get(inputs, :filter_alpha, 0.05))
    s  = TF(get(inputs, :filter_order, 8))
    k0 = max(0, min(N-1, round(Int, TF(get(inputs, :filter_kcut, 2/3))*N)))

    # Legendre Vandermonde: V[i,k] = P_{k-1}(ξ_i)
    V = zeros(TF, ngl, ngl)
    for i = 1:ngl
        p0 = one(TF); p1 = ξ[i]
        V[i,1] = p0
        ngl >= 2 && (V[i,2] = p1)
        for k = 2:N
            p0, p1 = p1, ((2k-1)*ξ[i]*p1 - (k-1)*p0)/k
            V[i,k+1] = p1
        end
    end

    σ = ones(TF, ngl)
    for k = k0+1:N
        σ[k+1] = one(TF) - α*((TF(k - k0)/TF(N - k0))^s)
    end

    return V * Diagonal(σ) * inv(V)
end


#---------------------------------------------------------------------------------
# sphere_filter!(q, mesh, metrics, sp)
#
# Apply the modal filter element by element (tensor product: rows then columns),
# then restore continuity with a MASS-WEIGHTED direct stiffness average,
#
#   q[ip] = Σ_e ω_i ω_j J q̃ / M[ip] ,
#
# which is the L² projection back onto the continuous space and therefore
# conserves ∫q exactly — the filter must not create or destroy mass.
#---------------------------------------------------------------------------------
function sphere_filter!(q, mesh::St_mesh, metrics::St_sphere_metrics, sp::St_sphere_params)

    sp.lfilter || return q

    # Typed function barrier; see the note above _sphere_rhs_kernel!.
    npoin = Int(mesh.npoin)
    neqs  = Int(sp.neqs)

    _sphere_filter_kernel!(q, mesh.connijk, Int(mesh.nelem), Int(mesh.ngl),
                           metrics.Je, metrics.ω,
                           sp.Filt, sp.acc, sp.qf, sp.S, neqs)

    # cross-rank DSS (a no-op on one rank), then M⁻¹ — the mass-weighted average
    # that makes the filtered field continuous has to see the WHOLE stencil of a
    # node, and on a partition boundary half of it lives on another rank.
    _sphere_dss_scale!(sp.acc, metrics.Minv, npoin, neqs, sp.dss, sp.nc)

    @inbounds for ieq = 1:neqs, ip = 1:npoin
        q[ip,ieq] = sp.acc[ip,ieq]
    end
    return q
end

function _sphere_filter_kernel!(q::AbstractMatrix{TF}, connijk,
                                nelem::Int, ngl::Int,
                                Je, ω,
                                Fm, acc, qf, S, neqs::Int) where {TF}

    fill!(acc, zero(TF))

    @inbounds for iel = 1:nelem

        # filter along ξ, then along η
        for ieq = 1:neqs
            for j = 1:ngl, i = 1:ngl
                t = zero(TF)
                for k = 1:ngl
                    t += Fm[i,k]*q[connijk[iel,k,j], ieq]
                end
                qf[i,j,ieq] = t
            end
        end
        for ieq = 1:neqs
            for i = 1:ngl
                for j = 1:ngl
                    t = zero(TF)
                    for k = 1:ngl
                        t += Fm[j,k]*qf[i,k,ieq]
                    end
                    S[i,j,ieq] = t             # reuse S as scratch
                end
            end
        end

        # mass-weighted accumulation
        for ieq = 1:neqs, j = 1:ngl, i = 1:ngl
            acc[connijk[iel,i,j], ieq] += ω[i]*ω[j]*Je[iel,i,j]*S[i,j,ieq]
        end
    end

    # acc is left holding the UNSCALED assembly; sphere_filter! completes it.
    return q
end


#---------------------------------------------------------------------------------
# sphere_relative_vorticity!(ζ, q, mesh, metrics)
#
# The RELATIVE VORTICITY of the tangential flow,
#
#   ζ = n̂ · (∇ₛ × u) ,   ∇ₛ × u = a¹ × ∂u/∂ξ + a² × ∂u/∂η ,
#
# with u = φu/φ the Cartesian velocity. This is the field the Galewsky test is
# judged on — the paper (and Galewsky et al.) plot relative vorticity at day 6,
# where the barotropic instability has rolled the jet into a train of vortices.
# The height field barely moves by comparison, so h alone makes a developing
# instability almost invisible.
#
# Computed element-wise from the metric terms and then made continuous with the
# same mass-weighted direct stiffness average used by the filter, so ζ is a
# proper nodal field on the shell rather than a discontinuous per-element one.
#---------------------------------------------------------------------------------
function sphere_relative_vorticity!(ζ, q, mesh::St_mesh,
                                    metrics::St_sphere_metrics, sp::St_sphere_params)
    # Typed function barrier; see the note above _sphere_rhs_kernel!. Without it
    # this cost 86 MB per call (mesh.connijk / mesh.nelem / mesh.npoin are ::Any),
    # and it is called at every diagnostics print and every output.
    npoin = Int(mesh.npoin)

    _sphere_vorticity_kernel!(q, mesh.connijk,
                              Int(mesh.nelem), Int(mesh.ngl),
                              metrics.dξdx, metrics.dξdy, metrics.dξdz,
                              metrics.dηdx, metrics.dηdy, metrics.dηdz,
                              metrics.nx, metrics.ny, metrics.nz,
                              metrics.Je, metrics.dψ, metrics.ω,
                              sp.acc)

    # One column, hence sp.dss1 rather than sp.dss: the assembler cache is sized
    # by the column count of the array it exchanges.
    _sphere_dss_scale!(view(sp.acc, :, 1:1), metrics.Minv, npoin, 1, sp.dss1, sp.nc)

    @inbounds for ip = 1:npoin
        ζ[ip] = sp.acc[ip,1]
    end
    return ζ
end

function _sphere_vorticity_kernel!(q::AbstractMatrix{TF},
                                   connijk, nelem::Int, ngl::Int,
                                   dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                                   nx, ny, nz, Je,
                                   dψ, ω, acc::AbstractMatrix{TF}) where {TF}

    fill!(acc, zero(TF))

    @inbounds for iel = 1:nelem
        for j = 1:ngl, i = 1:ngl

            # ∂u/∂ξ and ∂u/∂η of the CARTESIAN velocity
            dξx = dξy = dξz = zero(TF)
            dηx = dηy = dηz = zero(TF)
            for k = 1:ngl
                ipk = connijk[iel,k,j]
                φk  = q[ipk,1]
                dξx += dψ[k,i]*q[ipk,2]/φk; dξy += dψ[k,i]*q[ipk,3]/φk; dξz += dψ[k,i]*q[ipk,4]/φk

                ipl = connijk[iel,i,k]
                φl  = q[ipl,1]
                dηx += dψ[k,j]*q[ipl,2]/φl; dηy += dψ[k,j]*q[ipl,3]/φl; dηz += dψ[k,j]*q[ipl,4]/φl
            end

            a1x, a1y, a1z = dξdx[iel,i,j], dξdy[iel,i,j], dξdz[iel,i,j]
            a2x, a2y, a2z = dηdx[iel,i,j], dηdy[iel,i,j], dηdz[iel,i,j]

            cx = (a1y*dξz - a1z*dξy) + (a2y*dηz - a2z*dηy)
            cy = (a1z*dξx - a1x*dξz) + (a2z*dηx - a2x*dηz)
            cz = (a1x*dξy - a1y*dξx) + (a2x*dηy - a2y*dηx)

            zt = cx*nx[iel,i,j] + cy*ny[iel,i,j] + cz*nz[iel,i,j]

            acc[connijk[iel,i,j], 1] += ω[i]*ω[j]*Je[iel,i,j]*zt
        end
    end

    # acc[:,1] is left holding the UNSCALED assembly; the caller completes it.
    return acc
end
