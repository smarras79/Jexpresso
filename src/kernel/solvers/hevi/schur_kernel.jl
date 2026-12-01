#=============================================================================
 schur_kernel.jl -- the bespoke scalar element sweeps for the Schur operator H,
                    replacing the two full five-field operator applications the
                    reference form uses.

 WHY, WITH THE MEASUREMENT THAT FORCED IT
 -----------------------------------------
 schur.jl builds H out of two calls to `hevi_apply_A!` on purpose, so that it
 cannot disagree with the operator it preconditions, and says an optimised
 kernel "can be added later and checked against THIS". This is that kernel.

 The reference form is not merely un-optimised, it is SLOWER PER ITERATION THAN
 THE FIVE-FIELD SOLVE IT REPLACES. Measured two ways:

     schur_H! / hevi_apply_A!      2.038x   (mock, p=4, 18785 points)
     matvec / f_imp                2.079x   (production, 25 ranks, 2.1M points)

 So the "scalar" matvec costs two five-field applications. On the 20x20x80
 bubble that made matvec 66% of the step and turned the whole reduction into a
 4.7% wash, even though it halves the iteration count and cuts the
 preconditioner 4.9x, the orthogonalisation 12.3x and the MPI reduce 8.9x.
 Every part of the projection held except this one, and this one is the
 dominant term.

 WHAT THE REFERENCE FORM SPENDS IT ON
 ------------------------------------
 `_hevi_A_elements_full!` computes, for every node, nine derivative chains per
 implicit field -- 45 chains -- because it does not know which of its five rows
 the caller wants. schur_grad! wants three momentum rows that are just the
 gradient of ONE scalar; schur_divW! wants one continuity row. Two applications
 is 90 chains to obtain what these sweeps get in 12:

   gradient    dP/dxi, dP/deta, dP/dzeta computed ONCE and contracted with the
               metric three ways                                    ->  3 chains
   divergence  three components, three chains each                  ->  9 chains

 plus none of the flux staging, none of the four rows that are discarded, and a
 fifth of the memory traffic through F/G/H.

 EXACTLY WHAT THESE MUST REPRODUCE, read off the reference path rather than
 re-derived (the reason the reference stays in the tree):

   schur_grad!   sets V[:,stheta] = P./beta, so beta*dRHOtheta == P, making the
                 momentum fluxes F[.,su] = G[.,sv] = H[.,sw] = P and every other
                 flux zero. Row q = su then sees only dF/dx, so
                 rhs_el[su] = -wJac * dP/dx, and gx = -W[:,su] after DSS and the
                 mass division. Net:      gx = M^-1 DSS( wJac * dP/dx ).
                 NO WALL MASKING: free slip kills the normal MASS flux, not the
                 pressure term in the normal MOMENTUM flux.

   schur_divW!   sets the momentum slots, so F[.,srho] = mx etc. with mx, my, mz
                 wall-masked, and row q = srho sees the three mass-flux
                 derivatives. Net:        out = M^-1 DSS( wJac * div(W m) ).
                 MASKING IS APPLIED, and it is the mask that makes this the same
                 divergence the continuity row takes.

 The advective Theta row does not enter either: it replaces the Theta row only,
 and neither sweep reads it.

 THE FUNCTION BARRIER IS NOT OPTIONAL. St_metrics and St_mesh carry untyped
 fields, so `metrics.dzetadz` infers as `Any` and every index inside an element
 loop becomes a boxed dispatch -- measured at 60x on the operator this file is
 speeding up. The arrays are passed positionally for that reason, exactly as
 `hevi_apply_A!` passes them to its own kernels.
=============================================================================#

"""
    SchurKernel

Scratch for the fast sweeps. Allocated once; nothing here is per-call.

`rel3`/`R3` carry the gradient's three components and `rel1`/`R1` the
divergence's one, in the same element-then-assemble layout `hevi_apply_A!` uses,
so the DSS, the halo exchange and the mass division are the SAME functions
applied to a narrower array rather than a second implementation of them.

Its own storage rather than a view into `op.rhs_el`: the operator's scratch is
in fact free while these run, but borrowing it would couple this file to the
promise that no `hevi_apply_A!` is ever in flight around it, and the whole
workspace is ~5 MB per rank against a Krylov basis of 85 MB.

The workspace holds no reference-state coefficients -- no `beta`, no
`thetabar`, no `grad(thetabar)`. Both sweeps are pure metric-and-mask: the
gradient of a scalar and the free-slip-masked divergence of a vector. Nothing
here goes stale when `ark_relinearize!` refreshes the operator, which is why
that path mutates the operator in place and never rebuilds this.
"""
struct SchurKernel
    rel3::Array{TFloat, 5}      # (nelem, ngl, ngl, ngl, 3)  gradient
    R3::Matrix{TFloat}          # (npoin, 3)
    rel1::Array{TFloat, 5}      # (nelem, ngl, ngl, ngl, 1)  divergence
    R1::Matrix{TFloat}          # (npoin, 1)
    Pel::Array{TFloat, 3}       # element-local scalar
    Mx::Array{TFloat, 3}        # element-local masked momentum
    My::Array{TFloat, 3}
    Mz::Array{TFloat, 3}
    vaux::Vector{TFloat}
    vaux2::Vector{TFloat}        # P/beta projected (AMR input projection)
end

function SchurKernel(nelem::Int, ngl::Int, npoin::Int)
    SchurKernel(zeros(TFloat, nelem, ngl, ngl, ngl, 3),
                zeros(TFloat, npoin, 3),
                zeros(TFloat, nelem, ngl, ngl, ngl, 1),
                zeros(TFloat, npoin, 1),
                zeros(TFloat, ngl, ngl, ngl),
                zeros(TFloat, ngl, ngl, ngl),
                zeros(TFloat, ngl, ngl, ngl),
                zeros(TFloat, ngl, ngl, ngl),
                zeros(TFloat, npoin), zeros(TFloat, npoin))
end

SchurKernel(params) = SchurKernel(Int(params.mesh.nelem), Int(params.mesh.ngl),
                                  Int(params.mesh.npoin))

#-----------------------------------------------------------------------------
# Element sweeps. Positional arrays: see the barrier note in the header.
#-----------------------------------------------------------------------------
"""
    _schur_grad_elements!(rel, P, Pel, conn, dpsi, om, Je, metrics..., nelem, ngl)

`rel[iel,i,j,k,1:3] = wJac * grad(P)`, the weak gradient before assembly.

THREE CHAINS, NOT NINE. dP/dxi, dP/deta and dP/dzeta do not depend on which
Cartesian component is being formed, so they are computed once per node and
contracted with the three metric rows. The reference path recomputes an
equivalent set once per implicit field.
"""
function _schur_grad_elements!(rel, P, Pel, conn, dψ, ω, Je,
                               dξdx, dξdy, dξdz,
                               dηdx, dηdy, dηdz,
                               dζdx, dζdy, dζdz,
                               nelem::Int, ngl::Int)
    @inbounds for iel = 1:nelem
        # Gather once into a contiguous element block. The chains below read it
        # three ways (m,j,k / i,m,k / i,j,m) and the strided reads are what this
        # loop is bound by -- the same finding that made branching out the zero
        # fluxes worthless in the five-field kernel.
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            Pel[i, j, k] = P[conn[iel, i, j, k]]
        end
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ωJac = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k]
            dPξ = 0.0; dPη = 0.0; dPζ = 0.0
            for m = 1:ngl
                dPξ += dψ[m, i] * Pel[m, j, k]
                dPη += dψ[m, j] * Pel[i, m, k]
                dPζ += dψ[m, k] * Pel[i, j, m]
            end
            rel[iel, i, j, k, 1] = ωJac * (dPξ * dξdx[iel,i,j,k] +
                                           dPη * dηdx[iel,i,j,k] +
                                           dPζ * dζdx[iel,i,j,k])
            rel[iel, i, j, k, 2] = ωJac * (dPξ * dξdy[iel,i,j,k] +
                                           dPη * dηdy[iel,i,j,k] +
                                           dPζ * dζdy[iel,i,j,k])
            rel[iel, i, j, k, 3] = ωJac * (dPξ * dξdz[iel,i,j,k] +
                                           dPη * dηdz[iel,i,j,k] +
                                           dPζ * dζdz[iel,i,j,k])
        end
    end
    return nothing
end

"""
    _schur_div_elements!(rel, vx, vy, vz, wall, wallx, wally, Mx, My, Mz, ...)

`rel[iel,i,j,k,1] = wJac * div(W v)`, the weak divergence of the WALL-MASKED
field, before assembly.

The mask is applied at the flux, node by node, exactly where
`_hevi_A_elements_full!` applies it -- free slip means the normal MASS flux
vanishes, and it is that mask which makes this the same divergence the
continuity row takes, which is in turn what lets the Schur elimination close.
"""
function _schur_div_elements!(rel, vx, vy, vz, wall, wallx, wally,
                              Mx, My, Mz, conn, dψ, ω, Je,
                              dξdx, dξdy, dξdz,
                              dηdx, dηdy, dηdz,
                              dζdx, dζdy, dζdz,
                              nelem::Int, ngl::Int)
    @inbounds for iel = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = conn[iel, i, j, k]
            Mx[i, j, k] = wallx[ip] ? 0.0 : vx[ip]
            My[i, j, k] = wally[ip] ? 0.0 : vy[ip]
            Mz[i, j, k] = wall[ip]  ? 0.0 : vz[ip]
        end
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ωJac = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k]
            axξ = 0.0; axη = 0.0; axζ = 0.0
            ayξ = 0.0; ayη = 0.0; ayζ = 0.0
            azξ = 0.0; azη = 0.0; azζ = 0.0
            for m = 1:ngl
                dξm = dψ[m, i]; dηm = dψ[m, j]; dζm = dψ[m, k]
                axξ += dξm * Mx[m, j, k]; axη += dηm * Mx[i, m, k]; axζ += dζm * Mx[i, j, m]
                ayξ += dξm * My[m, j, k]; ayη += dηm * My[i, m, k]; ayζ += dζm * My[i, j, m]
                azξ += dξm * Mz[m, j, k]; azη += dηm * Mz[i, m, k]; azζ += dζm * Mz[i, j, m]
            end
            # Only the DIAGONAL contractions: d(mx)/dx + d(my)/dy + d(mz)/dz.
            rel[iel, i, j, k, 1] =
                ωJac * ((axξ * dξdx[iel,i,j,k] + axη * dηdx[iel,i,j,k] + axζ * dζdx[iel,i,j,k]) +
                        (ayξ * dξdy[iel,i,j,k] + ayη * dηdy[iel,i,j,k] + ayζ * dζdy[iel,i,j,k]) +
                        (azξ * dξdz[iel,i,j,k] + azη * dηdz[iel,i,j,k] + azζ * dζdz[iel,i,j,k]))
        end
    end
    return nothing
end

#-----------------------------------------------------------------------------
# Element-contiguous geometry (default; JEXPRESSO_SCHUR_ELT=0 = the sweeps above).
# Jexpresso's metric arrays are [iel,i,j,k]: one element's 125 x 10 reads land on
# 1250 different cache lines, and the sweeps above were L2-bound (~11 us per
# element on a level-3 box). Gm[1:9,i,j,k,iel] = w*J * (dxi/dx, deta/dx, dzeta/dx,
# dxi/dy, ..., dzeta/dz) and the permuted connectivity are cached per mesh (identity
# of Je and connijk). Equal to the sweeps above up to rounding (w*J is folded into
# the metric before the contraction).
#-----------------------------------------------------------------------------
mutable struct SchurGeomCache
    conn::Any; je::Any; fp::TFloat
    Gm::Array{TFloat, 5}          # [i,j,k,f,iel]: w*J * metric component f
    cT::Array{Int, 4}              # [i,j,k,iel]
    DT::Matrix{TFloat}            # DT[i,m] = dpsi[m,i]
    relT3::Array{TFloat, 5}       # [i,j,k,iel,q]: element outputs, element-contiguous
    relT1::Array{TFloat, 5}
end
const SCHUR_GEOM_CACHE = Ref{Any}(nothing)
const SCHUR_ELT        = Ref{Int}(-1)

function _schur_geom_fill!(Gm, cT, conn, ω, Je, dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                           dζdx, dζdy, dζdz, nelem::Int, ngl::Int)
    @inbounds for iel = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        ωJ = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k]
        cT[i, j, k, iel] = conn[iel, i, j, k]
        Gm[i, j, k, 1, iel] = ωJ * dξdx[iel, i, j, k]
        Gm[i, j, k, 2, iel] = ωJ * dηdx[iel, i, j, k]
        Gm[i, j, k, 3, iel] = ωJ * dζdx[iel, i, j, k]
        Gm[i, j, k, 4, iel] = ωJ * dξdy[iel, i, j, k]
        Gm[i, j, k, 5, iel] = ωJ * dηdy[iel, i, j, k]
        Gm[i, j, k, 6, iel] = ωJ * dζdy[iel, i, j, k]
        Gm[i, j, k, 7, iel] = ωJ * dξdz[iel, i, j, k]
        Gm[i, j, k, 8, iel] = ωJ * dηdz[iel, i, j, k]
        Gm[i, j, k, 9, iel] = ωJ * dζdz[iel, i, j, k]
    end
    return nothing
end

function _schur_geom(params)
    SCHUR_ELT[] < 0 && (SCHUR_ELT[] = parse(Int, get(ENV, "JEXPRESSO_SCHUR_ELT", "1")))
    SCHUR_ELT[] == 1 || return nothing
    mesh = params.mesh; met = params.metrics
    c = SCHUR_GEOM_CACHE[]
    nelem = Int(mesh.nelem); ngl = Int(mesh.ngl)
    if c === nothing || c.conn !== mesh.connijk || c.je !== met.Je || size(c.Gm, 5) != nelem ||
       c.fp != _schur_mesh_fp(mesh.connijk, met.Je)
        Gm = zeros(TFloat, ngl, ngl, ngl, 9, nelem); cT = zeros(Int, ngl, ngl, ngl, nelem)
        _schur_geom_fill!(Gm, cT, mesh.connijk, params.ω, met.Je,
                          met.dξdx, met.dξdy, met.dξdz, met.dηdx, met.dηdy, met.dηdz,
                          met.dζdx, met.dζdy, met.dζdz, nelem, ngl)
        dψ = params.basis.dψ
        DT = [Float64(dψ[m, i]) for i = 1:ngl, m = 1:ngl]
        c = SCHUR_GEOM_CACHE[] = SchurGeomCache(mesh.connijk, met.Je, _schur_mesh_fp(mesh.connijk, met.Je),
                                                Gm, cT, DT, zeros(ngl, ngl, ngl, nelem, 3),
                                                zeros(ngl, ngl, ngl, nelem, 1))
    end
    return c
end

function _schur_grad_elements_T!(rel, P, Pel, cT, Gm, dψ, nelem::Int, ngl::Int)
    @inbounds for iel = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            Pel[i, j, k] = P[cT[i, j, k, iel]]
        end
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            dPξ = 0.0; dPη = 0.0; dPζ = 0.0
            for m = 1:ngl
                dPξ += dψ[m, i] * Pel[m, j, k]
                dPη += dψ[m, j] * Pel[i, m, k]
                dPζ += dψ[m, k] * Pel[i, j, m]
            end
            rel[iel, i, j, k, 1] = dPξ * Gm[i, j, k, 1, iel] + dPη * Gm[i, j, k, 2, iel] + dPζ * Gm[i, j, k, 3, iel]
            rel[iel, i, j, k, 2] = dPξ * Gm[i, j, k, 4, iel] + dPη * Gm[i, j, k, 5, iel] + dPζ * Gm[i, j, k, 6, iel]
            rel[iel, i, j, k, 3] = dPξ * Gm[i, j, k, 7, iel] + dPη * Gm[i, j, k, 8, iel] + dPζ * Gm[i, j, k, 9, iel]
        end
    end
    return nothing
end

function _schur_div_elements_T!(rel, vx, vy, vz, wall, wallx, wally, Mx, My, Mz,
                                cT, Gm, dψ, nelem::Int, ngl::Int)
    @inbounds for iel = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = cT[i, j, k, iel]
            Mx[i, j, k] = wallx[ip] ? 0.0 : vx[ip]
            My[i, j, k] = wally[ip] ? 0.0 : vy[ip]
            Mz[i, j, k] = wall[ip]  ? 0.0 : vz[ip]
        end
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            axξ = 0.0; axη = 0.0; axζ = 0.0
            ayξ = 0.0; ayη = 0.0; ayζ = 0.0
            azξ = 0.0; azη = 0.0; azζ = 0.0
            for m = 1:ngl
                dξm = dψ[m, i]; dηm = dψ[m, j]; dζm = dψ[m, k]
                axξ += dξm * Mx[m, j, k]; axη += dηm * Mx[i, m, k]; axζ += dζm * Mx[i, j, m]
                ayξ += dξm * My[m, j, k]; ayη += dηm * My[i, m, k]; ayζ += dζm * My[i, j, m]
                azξ += dξm * Mz[m, j, k]; azη += dηm * Mz[i, m, k]; azζ += dζm * Mz[i, j, m]
            end
            rel[iel, i, j, k, 1] =
                (axξ * Gm[i, j, k, 1, iel] + axη * Gm[i, j, k, 2, iel] + axζ * Gm[i, j, k, 3, iel]) +
                (ayξ * Gm[i, j, k, 4, iel] + ayη * Gm[i, j, k, 5, iel] + ayζ * Gm[i, j, k, 6, iel]) +
                (azξ * Gm[i, j, k, 7, iel] + azη * Gm[i, j, k, 8, iel] + azζ * Gm[i, j, k, 9, iel])
        end
    end
    return nothing
end

# Vectorised sweeps (AMR + matrices): N = ngl at compile time, the innermost loop runs
# over i (contiguous in Pel, Gm and the output), outputs element-contiguous
# relT[i,j,k,iel,q] -- the column order of the SchurNCMats Bout. Same sums in the
# same order as the sweeps above.
function _schur_grad_elements_V!(relT, P, Pel, cT, Gm, DT, nelem::Int, ::Val{N}) where {N}
    @inbounds for iel = 1:nelem
        for k = 1:N, j = 1:N
            @simd for i = 1:N
                Pel[i, j, k] = P[cT[i, j, k, iel]]
            end
        end
        for k = 1:N, j = 1:N
            @simd for i = 1:N
                dPξ = 0.0; dPη = 0.0; dPζ = 0.0
                for m = 1:N
                    dPξ += DT[i, m] * Pel[m, j, k]
                    dPη += DT[j, m] * Pel[i, m, k]
                    dPζ += DT[k, m] * Pel[i, j, m]
                end
                relT[i, j, k, iel, 1] = dPξ * Gm[i, j, k, 1, iel] + dPη * Gm[i, j, k, 2, iel] + dPζ * Gm[i, j, k, 3, iel]
                relT[i, j, k, iel, 2] = dPξ * Gm[i, j, k, 4, iel] + dPη * Gm[i, j, k, 5, iel] + dPζ * Gm[i, j, k, 6, iel]
                relT[i, j, k, iel, 3] = dPξ * Gm[i, j, k, 7, iel] + dPη * Gm[i, j, k, 8, iel] + dPζ * Gm[i, j, k, 9, iel]
            end
        end
    end
    return nothing
end

function _schur_div_elements_V!(relT, vx, vy, vz, wall, wallx, wally, Mx, My, Mz,
                                cT, Gm, DT, nelem::Int, ::Val{N}) where {N}
    @inbounds for iel = 1:nelem
        for k = 1:N, j = 1:N
            @simd for i = 1:N
                ip = cT[i, j, k, iel]
                Mx[i, j, k] = wallx[ip] ? 0.0 : vx[ip]
                My[i, j, k] = wally[ip] ? 0.0 : vy[ip]
                Mz[i, j, k] = wall[ip]  ? 0.0 : vz[ip]
            end
        end
        for k = 1:N, j = 1:N
            @simd for i = 1:N
                axξ = 0.0; axη = 0.0; axζ = 0.0
                ayξ = 0.0; ayη = 0.0; ayζ = 0.0
                azξ = 0.0; azη = 0.0; azζ = 0.0
                for m = 1:N
                    dξm = DT[i, m]; dηm = DT[j, m]; dζm = DT[k, m]
                    axξ += dξm * Mx[m, j, k]; axη += dηm * Mx[i, m, k]; axζ += dζm * Mx[i, j, m]
                    ayξ += dξm * My[m, j, k]; ayη += dηm * My[i, m, k]; ayζ += dζm * My[i, j, m]
                    azξ += dξm * Mz[m, j, k]; azη += dηm * Mz[i, m, k]; azζ += dζm * Mz[i, j, m]
                end
                relT[i, j, k, iel, 1] =
                    (axξ * Gm[i, j, k, 1, iel] + axη * Gm[i, j, k, 2, iel] + axζ * Gm[i, j, k, 3, iel]) +
                    (ayξ * Gm[i, j, k, 4, iel] + ayη * Gm[i, j, k, 5, iel] + ayζ * Gm[i, j, k, 6, iel]) +
                    (azξ * Gm[i, j, k, 7, iel] + azη * Gm[i, j, k, 8, iel] + azζ * Gm[i, j, k, 9, iel])
            end
        end
    end
    return nothing
end

# Per-rank split of the Schur matvec / preconditioner (JEXPRESSO_HEVI_PROFILE; printed
# by hevi_profile_report!, every rank with JEXPRESSO_HEVI_PROFILE_ALLRANKS=1).
const SCHUR_SUBNAMES = ("nc project", "nc gather", "nc scatter", "elements", "DSS+Minv",
                        "assemble_mpi", "pc ldiv", "pc mpi avg", "pc nc scatter",
                        "Pi spmv", "Pi ghost", "Pi dss", "Pi minv+scat")
const SCHUR_SUBT = zeros(length(SCHUR_SUBNAMES))
const SCHUR_SUBN = zeros(Int, length(SCHUR_SUBNAMES))
@inline _sst0() = hevi_prof_on() ? time_ns() : UInt64(0)
@inline function _sst!(k::Int, t0::UInt64)
    if hevi_prof_on()
        SCHUR_SUBT[k] += (time_ns() - t0) * 1e-9; SCHUR_SUBN[k] += 1
    end
    return nothing
end

#-----------------------------------------------------------------------------
# Assembly tails -- the SAME DSS, halo exchange and mass division the five-field
# path uses, applied to a 3-wide and a 1-wide array instead of a 5-wide one.
#-----------------------------------------------------------------------------
# rel in Jexpresso's [iel,i,j,k,q] layout: the loops (the matrices take the
# element-contiguous relT of the vectorised sweeps, see _ncm_assemble!)
@inline _schur_assemble!(R, rel, nq::Int, params, op, vaux) =
    _schur_assemble_ref!(R, rel, nq, params, op, vaux)

function _schur_assemble_ref!(R, rel, nq::Int, params, op, vaux)
    mesh  = params.mesh
    npoin = Int(mesh.npoin)
    ngl   = Int(mesh.ngl)
    lnc   = get(params.inputs, :ladapt, false) == true && !HEVI_PROBE_NO_NC[]
    fill!(R, 0.0)
    # AMR: the same gather before the DSS and scatter after the mass division that
    # hevi_apply_A! (and rhs!) apply, so these sweeps stay the operator's own rows
    _t = _sst0()
    lnc && DSS_nc_gather_rhs!(R, params.SD, params.QT, rel,
                              mesh.non_conforming_facets,
                              mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                              params.q_el, params.q_el_pro, params.q_ghost_p,
                              mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                              mesh.ip2gip, mesh.gip2ip, mesh.pgip_ghost,
                              mesh.pgip_local, ngl - 1, nq, params.interp)
    lnc && _sst!(2, _t); _t = _sst0()
    DSS_rhs!(R, rel, mesh.connijk, Int(mesh.nelem), ngl, nq,
             params.SD, params.AD)
    _sst!(5, _t); _t = _sst0()
    op.dss_cache !== nothing && assemble_mpi!(R, op.dss_cache)
    _sst!(6, _t)
    for q = 1:nq
        _t = _sst0()
        divide_by_mass_matrix!(@view(R[:, q]), vaux, params.Minv, nq, npoin, params.AD)
        _sst!(5, _t); _t = _sst0()
        lnc && DSS_nc_scatter_rhs!(@view(R[:, q]), params.SD, params.QT,
                                   mesh.non_conforming_facets,
                                   mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                   params.q_el, params.q_el_pro, params.q_ghost_c,
                                   mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                                   mesh.gip2ip, mesh.cgip_local, ngl - 1, params.interp)
        lnc && _sst!(3, _t)
    end
    return R
end

# AMR input projection for the fast sweeps: conformity4ncf_q! on a COPY of nq columns,
# exactly what hevi_apply_A! does to its input (scratch per column count)
const SCHUR_NC_W   = Dict{Int, Matrix{TFloat}}()
const SCHUR_NC_QEL = Dict{Int, Array{TFloat, 5}}()
const SCHUR_NC_QT  = Dict{Int, Matrix{TFloat}}()
#
# Fast form (default; JEXPRESSO_SCHUR_NC_FAST=0 = conformity4ncf_q! itself): the same
# operations, but the mass-weighted element loop over ALL elements is replaced by
# q_tmp = Mloc .* q (Mloc = the rank's assembled sum of w*J, cached per mesh) and the
# element values are formed only for the child elements the nc gather reads. Equal to
# conformity4ncf_q! up to rounding (sum_e(w_e q) vs (sum_e w_e) q); it was 55 ms per
# call on a level-3 box (4k elements per rank), ~20% of the step.
# cheap fingerprint of a mesh's geometry, so an in-place rebuild cannot reuse a stale cache
_schur_mesh_fp(conn, Je) = sum(Float64, @view(Je[:, 1, 1, 1])) + sum(Float64, @view(conn[:, 1, 1, 1])) +
                           sum(Float64, @view(conn[:, end, end, end]))

mutable struct SchurNCCache
    conn::Any; je::Any; ncf::Any; ncpg::Any      # identity keys (===), held alive
    fp::TFloat; nf::Int
    Mloc::Vector{TFloat}
    celems::Vector{Int}
end
const SCHUR_NC_CACHE = Ref{Any}(nothing)
const SCHUR_NC_FAST  = Ref{Int}(-1)

function _schur_mloc!(Mloc, conn, Je, ω, nelem::Int, ngl::Int)
    fill!(Mloc, 0.0)
    @inbounds for iel = 1:nelem, i = 1:ngl, j = 1:ngl
        ωij = ω[i] * ω[j]
        for k = 1:ngl
            Mloc[conn[iel, i, j, k]] += ωij * ω[k] * Je[iel, i, j, k]
        end
    end
    return Mloc
end

function _schur_nc_cache(mesh, Je, ω)
    c = SCHUR_NC_CACHE[]
    if c === nothing || c.conn !== mesh.connijk || c.je !== Je ||
       c.ncf !== mesh.non_conforming_facets ||
       c.ncpg !== mesh.non_conforming_facets_parents_ghost ||
       length(c.Mloc) != Int(mesh.npoin) || c.fp != _schur_mesh_fp(mesh.connijk, Je) ||
       c.nf != length(mesh.non_conforming_facets) + length(mesh.non_conforming_facets_parents_ghost)
        Mloc = _schur_mloc!(zeros(TFloat, Int(mesh.npoin)), mesh.connijk, Je, ω,
                            Int(mesh.nelem), Int(mesh.ngl))
        ce = Int[]
        for f in mesh.non_conforming_facets;              push!(ce, Int(f[1])); end
        for f in mesh.non_conforming_facets_parents_ghost; push!(ce, Int(f[1])); end
        c = SCHUR_NC_CACHE[] = SchurNCCache(mesh.connijk, Je, mesh.non_conforming_facets,
                                            mesh.non_conforming_facets_parents_ghost,
                                            _schur_mesh_fp(mesh.connijk, Je),
                                            length(mesh.non_conforming_facets) +
                                            length(mesh.non_conforming_facets_parents_ghost),
                                            Mloc, sort!(unique!(ce)))
    end
    return c
end

function _schur_nc_premass!(qt, qel, W, Mloc, celems, conn, Je, ω, ngl::Int, nq::Int)
    npoin = length(Mloc)
    @inbounds for q = 1:nq, ip = 1:npoin
        qt[ip, q] = Mloc[ip] * W[ip, q]
    end
    @inbounds for q = 1:nq, iel in celems, k = 1:ngl, j = 1:ngl, i = 1:ngl
        qel[iel, i, j, k, q] = ω[i] * ω[j] * ω[k] * Je[iel, i, j, k] * W[conn[iel, i, j, k], q]
    end
    return nothing
end

function _schur_nc_scratch(params, nq::Int)
    mesh = params.mesh; npoin = Int(mesh.npoin); nelem = Int(mesh.nelem); ngl = Int(mesh.ngl)
    W = get!(() -> zeros(TFloat, npoin, nq), SCHUR_NC_W, nq)
    size(W, 1) == npoin || (W = SCHUR_NC_W[nq] = zeros(TFloat, npoin, nq))
    qel = get!(() -> zeros(TFloat, nelem, ngl, ngl, ngl, nq), SCHUR_NC_QEL, nq)
    size(qel, 1) == nelem || (qel = SCHUR_NC_QEL[nq] = zeros(TFloat, nelem, ngl, ngl, ngl, nq))
    qt = get!(() -> zeros(TFloat, npoin, nq), SCHUR_NC_QT, nq)
    size(qt, 1) == npoin || (qt = SCHUR_NC_QT[nq] = zeros(TFloat, npoin, nq))
    return W, qel, qt
end

# JEXPRESSO_SCHUR_NC_MODE: 2 = sparse matrices (default), 1 = the Mloc fast form,
# 0 = conformity4ncf_q! / DSS_nc_gather_rhs! / DSS_nc_scatter_rhs! themselves.
const SCHUR_NC_MODE = Ref{Int}(-1)
function _schur_nc_mode()
    if SCHUR_NC_MODE[] < 0
        m = get(ENV, "JEXPRESSO_SCHUR_NC_MODE", "")
        SCHUR_NC_MODE[] = m != "" ? parse(Int, m) :
                          parse(Int, get(ENV, "JEXPRESSO_SCHUR_NC_FAST", "1")) == 0 ? 0 : 2
    end
    return SCHUR_NC_MODE[]
end

function _schur_nc_project!(cols, params, op)
    nq = length(cols)
    W, _, _ = _schur_nc_scratch(params, nq)
    _t = _sst0()
    for (q, c) in enumerate(cols)
        copyto!(@view(W[:, q]), c)
    end
    m = _schur_nc_mode()
    m == 2 ? _ncm_project!(W, nq, _schur_ncmats(params), params, op) :
    m == 1 ? _schur_nc_project_fast!(W, nq, params, op) :
             _schur_nc_project_ref!(W, nq, params, op)
    _sst!(1, _t)
    return W
end

function _schur_nc_project_ref!(W, nq::Int, params, op)
    mesh = params.mesh
    _, qel, qt = _schur_nc_scratch(params, nq)
    conformity4ncf_q!(W, qel, qt, op.vaux, op.dss_cache, params.SD, params.QT, mesh.connijk,
                      mesh, params.Minv, params.metrics.Je, params.ω, params.AD,
                      params.q_el, params.q_el_pro, params.cache_ghost_p, params.q_ghost_p,
                      params.cache_ghost_c, params.q_ghost_c, params.interp; neqs = nq)
    return W
end

function _schur_nc_project_fast!(W, nq::Int, params, op)
    mesh = params.mesh; npoin = Int(mesh.npoin); ngl = Int(mesh.ngl)
    _, qel, qt = _schur_nc_scratch(params, nq)
    Je = params.metrics.Je
    c = _schur_nc_cache(mesh, Je, params.ω)
    _schur_nc_premass!(qt, qel, W, c.Mloc, c.celems, mesh.connijk, Je, params.ω, ngl, nq)
    DSS_nc_gather_rhs!(qt, params.SD, params.QT, qel,
                       mesh.non_conforming_facets,
                       mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                       params.q_el, params.q_el_pro, params.q_ghost_p,
                       mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                       mesh.ip2gip, mesh.gip2ip, mesh.pgip_ghost, mesh.pgip_local, ngl - 1, nq,
                       params.interp)
    DSS_global_RHS!(@view(qt[:, 1:nq]), op.dss_cache, nq)
    for q = 1:nq
        divide_by_mass_matrix!(@view(qt[:, q]), op.vaux, params.Minv, nq, npoin, params.AD)
        DSS_nc_scatter_rhs!(@view(qt[:, q]), params.SD, params.QT,
                            mesh.non_conforming_facets,
                            mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                            params.q_el, params.q_el_pro, params.q_ghost_c,
                            mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                            mesh.gip2ip, mesh.cgip_local, ngl - 1, params.interp)
        copyto!(@view(W[:, q]), @view(qt[:, q]))
    end
    return W
end

#=============================================================================
 SchurNCMats -- the AMR non-conforming maps of the Schur sweeps as sparse matrices.

 The gather (child-face values -> parent nodes, DSS_nc_gather_rhs!), the DSS and the
 scatter (hanging nodes <- interpolated parents, DSS_nc_scatter_rhs!) are linear maps
 fixed by the mesh, so they are assembled once per mesh:

   Bin    npoin  x npoin  Mloc + gather, on NODAL input  (conformity4ncf_q!'s pre-mass)
   Bin_g  nslot_p x npoin gather to parents on another rank (send buffer)
   Bout   npoin  x nE     DSS + gather, on ELEMENT input (rel[iel,i,j,k], nE = nelem*ngl^3)
   Bout_g nslot_p x nE
   S      hanging rows, each a combination of the PRE-scatter values
   Sg     nslot_c x npoin children on another rank (send buffer), pre-scatter values

 The scatter is built by running its loop symbolically (one sparse row per node it
 writes), so the order of the facets, which matters when a parent node of one facet
 hangs on another, is kept exactly. The MPI exchanges are the original ones
 (send_and_receive! on cache_ghost_p / cache_ghost_c, assemble_mpi!), called the same
 number of times in the same order. Equal to the loops up to rounding.
 The same matrices are what a GPU port runs as CSR SpMV.
=============================================================================#
mutable struct SchurNCMats
    conn::Any; je::Any; ncf::Any; ncpg::Any; nccg::Any   # identity keys (===), held alive
    fp::TFloat; nf::Int
    npoin::Int; nE::Int
    Bin::SparseMatrixCSC{TFloat, Int}
    Bin_g::SparseMatrixCSC{TFloat, Int}
    Bout::SparseMatrixCSC{TFloat, Int}
    Bout_g::SparseMatrixCSC{TFloat, Int}
    BoutO::SparseMatrixCSC{TFloat, Int}    # the same on Jexpresso's [iel,i,j,k] element layout (rhs!)
    Bout_gO::SparseMatrixCSC{TFloat, Int}
    S::SparseMatrixCSC{TFloat, Int}        # the same hanging rows as a CSC, for the device paths
    Sh::Vector{Int}; Sptr::Vector{Int}; Scol::Vector{Int}; Sval::Vector{TFloat}
    Sg::SparseMatrixCSC{TFloat, Int}
    # ghost-gather slots (rows of Bin_g / Bout_g): parent-ghost rows, then the gather plan's orphan
    # rows when any rank has them (ncf_gather_plan, lx); send cache, owner ranks, target gids, and
    # the gids this rank receives
    gcache::Any; gtg::Vector{Int}; ggh::Vector{Int}; glocal::Vector{Int}
    plan::Any                               # the gather plan (orphan scatter, ncf_orphan_scatter!)
    bp::Vector{TFloat}; bc::Vector{TFloat}; sh::Vector{TFloat}
    T::Matrix{TFloat}
    tbuild::TFloat
end
const SCHUR_NC_MATS = Ref{Any}(nothing)

@inline function _nc_face_lmn(lfid::Int, ngl::Int)
    lfid == 1 && return (1:ngl, ngl:ngl, 1:ngl)   # front
    lfid == 2 && return (1:ngl, 1:1, 1:ngl)       # back
    lfid == 3 && return (1:ngl, 1:ngl, ngl:ngl)   # bottom
    lfid == 4 && return (1:ngl, 1:ngl, 1:1)       # top
    lfid == 5 && return (1:1, 1:ngl, 1:ngl)       # right
    lfid == 6 && return (ngl:ngl, 1:ngl, 1:ngl)   # left
    error("SchurNCMats: local parent facet id $lfid")
end
# element-local nodes of a facet in the gather's order (k in n, j in m, i in l)
_nc_face_nodes(lfid, ngl) = (r = _nc_face_lmn(Int(lfid), ngl);
                             [(i, j, k) for k in r[3] for j in r[2] for i in r[1]])

function _schur_ncmats(params)
    mesh = params.mesh; Je = params.metrics.Je
    c = SCHUR_NC_MATS[]
    nf = length(mesh.non_conforming_facets) + length(mesh.non_conforming_facets_parents_ghost) +
         length(mesh.non_conforming_facets_children_ghost)
    if c === nothing || c.conn !== mesh.connijk || c.je !== Je ||
       c.ncf !== mesh.non_conforming_facets ||
       c.ncpg !== mesh.non_conforming_facets_parents_ghost ||
       c.nccg !== mesh.non_conforming_facets_children_ghost ||
       c.npoin != Int(mesh.npoin) || c.nf != nf || c.fp != _schur_mesh_fp(mesh.connijk, Je)
        c = SCHUR_NC_MATS[] = _schur_ncmats_build(params)
    end
    return c
end

function _schur_ncmats_build(params)
    t0 = time()
    mesh = params.mesh; Je = params.metrics.Je; ω = params.ω; interp = params.interp
    conn = mesh.connijk
    npoin = Int(mesh.npoin); nelem = Int(mesh.nelem); ngl = Int(mesh.ngl); ngl2 = ngl * ngl
    nE = nelem * ngl^3
    # element-contiguous columns, relT[i,j,k,iel] (the vectorised sweeps' output)
    Eidx(iel, i, j, k) = i + ngl * ((j - 1) + ngl * ((k - 1) + ngl * (iel - 1)))
    EidxO(iel, i, j, k) = iel + nelem * ((i - 1) + ngl * ((j - 1) + ngl * (k - 1)))
    ncf = mesh.non_conforming_facets; ncpg = mesh.non_conforming_facets_parents_ghost
    nccg = mesh.non_conforming_facets_children_ghost
    Mloc = _schur_mloc!(zeros(TFloat, npoin), conn, Je, ω, nelem, ngl)

    # ---- gather (local and to ghost parents), shared `seen` as in DSS_nc_gather_rhs!
    # the gather plan of DSS_nc_gather_mass! (each (cell, node) once; edge-only cells, see
    # ncf_gather_plan in Projection.jl), so that the matrices are the rhs gather exactly
    # (full arguments: on a mesh that was never adapted -- DBG_P4EST without refinement -- no
    # DSS_nc_gather_mass! has cached a plan, so it is built here; with no nc facets it is empty)
    plan  = ncf_gather_plan(ncf, ncpg, mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                            mesh.ip2gip, mesh.pgip_ghost, ngl,
                            conn, mesh.gip2owner, mesh.pgip_owner, interp; gip2ip = mesh.gip2ip)
    Ii = collect(1:npoin); Ji = collect(1:npoin); Vi = copy(Mloc)          # Bin  = Mloc + G
    Io = Int[]; Jo = Int[]; Vo = TFloat[]; JoO = Int[]                    # Bout = DSS + G
    sizehint!(Io, nE); sizehint!(Jo, nE); sizehint!(Vo, nE); sizehint!(JoO, nE)
    @inbounds for iel = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        push!(Io, Int(conn[iel, i, j, k])); push!(Jo, Eidx(iel, i, j, k)); push!(Vo, 1.0)
        push!(JoO, EidxO(iel, i, j, k))
    end
    Igi = Int[]; Jgi = Int[]; Vgi = TFloat[]; Igo = Int[]; Jgo = Int[]; Vgo = TFloat[]; JgoO = Int[]
    nbadc = 0
    for pass = 1:2
        list = pass == 1 ? ncf : ncpg
        for (idx, f) in enumerate(list)
            if pass == 1
                child = Int(f[1]); lfid = Int(f[3]); h1 = Int(f[4]); h2 = Int(f[5])
                IPc = @view(mesh.IPc_list[:, idx]); IPp = @view(mesh.IPp_list[:, idx])
            else
                child = Int(f[1]); lfid = Int(f[2]); h1 = Int(f[3]); h2 = Int(f[4])
                IPc = @view(mesh.IPc_list_pg[:, idx]); IPp = nothing
            end
            same(i) = pass == 1 ? IPc[i] == IPp[i] :
                      mesh.ip2gip[IPc[i]] == mesh.pgip_ghost[(idx - 1) * ngl2 + i]
            dup = @view((pass == 1 ? plan.skip : plan.skip_pg)[:, idx])
            fl = _nc_face_nodes(lfid, ngl)
            for i2 = 1:ngl, i1 = 1:ngl
                i = i1 + (i2 - 1) * ngl
                (same(i) || dup[i]) && continue
                fi, fj, fk = fl[i]
                cn = Int(conn[child, fi, fj, fk]); cn == Int(IPc[i]) || (nbadc += 1)
                wJ = ω[fi] * ω[fj] * ω[fk] * Je[child, fi, fj, fk]
                cE = Eidx(child, fi, fj, fk); cEO = EidxO(child, fi, fj, fk)
                for j2 = 1:ngl, j1 = 1:ngl
                    jj = j1 + (j2 - 1) * ngl
                    cf = interp[i1, j1, h1] * interp[i2, j2, h2]
                    cf == 0.0 && continue
                    if pass == 1
                        r = Int(IPp[jj])
                        push!(Ii, r); push!(Ji, cn); push!(Vi, cf * wJ)
                        push!(Io, r); push!(Jo, cE); push!(Vo, cf); push!(JoO, cEO)
                    else
                        r = (idx - 1) * ngl2 + jj
                        push!(Igi, r); push!(Jgi, cn); push!(Vgi, cf * wJ)
                        push!(Igo, r); push!(Jgo, cE); push!(Vgo, cf); push!(JgoO, cEO)
                    end
                end
            end
        end
    end
    # contributions not gathered by a facet of their own cell: summed per hanging node s (U), then
    # to the parents with a local facet's weights (app) or as orphan rows sent to the parents' owners
    nsub = plan.nsub; npg = length(ncpg) * ngl2; norph = length(plan.orph_s)
    Ui = Int[]; Uj = Int[]; Uv = TFloat[]; UjE = Int[]; UjO = Int[]
    unc = plan.unc
    for x in axes(unc, 2)
        e, i, j, k, s_ = unc[1, x], unc[2, x], unc[3, x], unc[4, x], unc[5, x]
        push!(Ui, s_); push!(Uj, Int(conn[e, i, j, k])); push!(Uv, ω[i] * ω[j] * ω[k] * Je[e, i, j, k])
        push!(UjE, Eidx(e, i, j, k)); push!(UjO, EidxO(e, i, j, k))
    end
    Ali = Int[]; Alj = Int[]; Alv = TFloat[]; Agi = Int[]; Agj = Int[]; Agv = TFloat[]
    app = plan.app
    for x in axes(app, 2)
        s_, kind, f, fi, h1, h2 = app[1, x], app[2, x], app[3, x], app[4, x], app[5, x], app[6, x]
        i1 = (fi - 1) % ngl + 1; i2 = (fi - 1) ÷ ngl + 1
        for j2 = 1:ngl, j1 = 1:ngl
            jj = j1 + (j2 - 1) * ngl
            w = interp[i1, j1, h1] * interp[i2, j2, h2]
            w == 0.0 && continue
            if kind == 1
                push!(Ali, Int(mesh.IPp_list[jj, f])); push!(Alj, s_); push!(Alv, w)
            else
                push!(Agi, (f - 1) * ngl2 + jj); push!(Agj, s_); push!(Agv, w)
            end
        end
    end
    for x = 1:norph
        push!(Agi, npg + x); push!(Agj, plan.orph_s[x]); push!(Agv, plan.orph_w[x])
    end
    nslot_p = plan.lx ? npg + norph : npg
    Al = sparse(Ali, Alj, Alv, npoin, nsub); Ag = sparse(Agi, Agj, Agv, nslot_p, nsub)
    Uin = sparse(Ui, Uj, Uv, nsub, npoin); Uout = sparse(Ui, UjE, ones(length(Ui)), nsub, nE)
    UoutO = sparse(Ui, UjO, ones(length(Ui)), nsub, nE)
    Bin    = sparse(Ii, Ji, Vi, npoin, npoin) + Al * Uin
    Bout   = sparse(Io, Jo, Vo, npoin, nE) + Al * Uout
    Bin_g  = sparse(Igi, Jgi, Vgi, nslot_p, npoin) + Ag * Uin
    Bout_g = sparse(Igo, Jgo, Vgo, nslot_p, nE) + Ag * Uout
    BoutO  = sparse(Io, JoO, Vo, npoin, nE) + Al * UoutO
    Bout_gO = sparse(Igo, JgoO, Vgo, nslot_p, nE) + Ag * UoutO
    if plan.lx
        gcache = plan.cache_x; gtg = plan.targets_x; ggh = plan.gip_x; glocal = plan.gip_local_x
    else
        gcache = params.cache_ghost_p; gtg = Vector{Int}(params.cache_ghost_p.send_targets)
        ggh = Vector{Int}(mesh.pgip_ghost[1:npg]); glocal = Vector{Int}(mesh.pgip_local)
    end

    # ---- scatter, run symbolically: rows[ip] = combination of the pre-scatter values
    rows = Dict{Int, Dict{Int, Float64}}()
    getrow(ip) = (r = get(rows, ip, nothing); r === nothing ? Dict{Int, Float64}(ip => 1.0) : r)
    for (idx, f) in enumerate(ncf)
        h1 = Int(f[4]); h2 = Int(f[5])
        IPc = @view(mesh.IPc_list[:, idx]); IPp = @view(mesh.IPp_list[:, idx])
        Ms = [getrow(Int(IPp[jj])) for jj = 1:ngl2]          # all reads before the writes
        new = [Dict{Int, Float64}() for _ = 1:ngl2]
        for j2 = 1:ngl, j1 = 1:ngl
            jj = j1 + (j2 - 1) * ngl
            for i2 = 1:ngl, i1 = 1:ngl
                i = i1 + (i2 - 1) * ngl
                cf = interp[i1, j1, h1] * interp[i2, j2, h2]
                cf == 0.0 && continue
                d = new[i]
                for (col, v) in Ms[jj]
                    d[col] = get(d, col, 0.0) + cf * v
                end
            end
        end
        for i = 1:ngl2
            rows[Int(IPc[i])] = new[i]
        end
    end
    Isg = Int[]; Jsg = Int[]; Vsg = TFloat[]
    for (idx, f) in enumerate(nccg)
        h1 = Int(f[3]); h2 = Int(f[4])
        IPp = @view(mesh.IPp_list_cg[:, idx])
        for jj = 1:ngl2
            j1 = mod1(jj, ngl); j2 = (jj - 1) ÷ ngl + 1
            rj = getrow(Int(IPp[jj]))
            for i2 = 1:ngl, i1 = 1:ngl
                i = i1 + (i2 - 1) * ngl
                cf = interp[i1, j1, h1] * interp[i2, j2, h2]
                cf == 0.0 && continue
                for (col, v) in rj
                    push!(Isg, (idx - 1) * ngl2 + i); push!(Jsg, col); push!(Vsg, cf * v)
                end
            end
        end
    end
    nslot_c = length(nccg) * ngl2
    Sg = sparse(Isg, Jsg, Vsg, nslot_c, npoin)
    Sh = sort!(collect(keys(rows)))
    Sptr = Vector{Int}(undef, length(Sh) + 1); Sptr[1] = 1
    Scol = Int[]; Sval = TFloat[]
    for (r, ip) in enumerate(Sh)
        d = rows[ip]
        cs = sort!(collect(keys(d)))
        for cc in cs; push!(Scol, cc); push!(Sval, d[cc]); end
        Sptr[r + 1] = length(Scol) + 1
    end
    nsp = length(gtg); nsc = length(params.cache_ghost_c.send_targets)
    (nsp == nslot_p && nsc == nslot_c) ||
        @warn "SchurNCMats: ghost slots $nslot_p / $nslot_c vs send targets $nsp / $nsc"
    nbadc > 0 && @warn "SchurNCMats: $nbadc child face nodes where IPc != connijk"
    # the same hanging rows as a CSC, the format the device paths upload (the per-step
    # filter and SchurGPUData both scatter through this one object)
    Sri = Int[]; Scj = Int[]; Svl = TFloat[]
    for r in eachindex(Sh), kk = Sptr[r]:Sptr[r + 1] - 1
        push!(Sri, r); push!(Scj, Scol[kk]); push!(Svl, Sval[kk])
    end
    S = sparse(Sri, Scj, Svl, max(length(Sh), 1), npoin)
    A = SchurNCMats(conn, Je, ncf, ncpg, nccg, _schur_mesh_fp(conn, Je),
                    length(ncf) + length(ncpg) + length(nccg), npoin, nE,
                    Bin, Bin_g, Bout, Bout_g, BoutO, Bout_gO, S, Sh, Sptr, Scol, Sval, Sg,
                    gcache, gtg, ggh, glocal, plan,
                    zeros(max(nslot_p, nsp)), zeros(max(nslot_c, nsc)), zeros(length(Sh)),
                    zeros(TFloat, npoin, max(3, Int(params.neqs))), 0.0)
    A.tbuild = time() - t0
    if get(ENV, "JEXPRESSO_SCHUR_NCMAT_VERBOSE", "0") == "1"
        @printf(" # [ncmat] rank %d: %d nc facets (+%d ghost parents, %d ghost children), %d edge-only (cell, node), %d hanging rows (%.1f nnz/row), nnz Bin %d Bout %d, build %.2f s\n",
                MPI.Comm_rank(MPI.COMM_WORLD), length(ncf), length(ncpg), length(nccg),
                size(plan.unc, 2), length(Sh),
                length(Scol) / max(length(Sh), 1), nnz(Bin), nnz(Bout), A.tbuild)
    end
    return A
end

# t (one field, in place) <- scatter: hanging rows from the pre-scatter values, then the
# rows that hang on another rank's parent (overwritten, as DSS_nc_scatter_rhs! does)
function _ncm_scatter!(t::AbstractVector, A::SchurNCMats, params)
    sh = A.sh; Sh = A.Sh; Sptr = A.Sptr; Scol = A.Scol; Sval = A.Sval
    @inbounds for r in eachindex(Sh)
        s = 0.0
        for k = Sptr[r]:Sptr[r + 1] - 1
            s += Sval[k] * t[Scol[k]]
        end
        sh[r] = s
    end
    nsc = size(A.Sg, 1)
    mul!(@view(A.bc[1:nsc]), A.Sg, t)
    @inbounds for r in eachindex(Sh)
        t[Sh[r]] = sh[r]
    end
    cache = params.cache_ghost_c
    send_and_receive!(cache, A.bc)
    gip2ip = params.mesh.gip2ip
    @inbounds for (gip, v) in zip(params.mesh.cgip_local, cache.combined_recv_data)
        t[gip2ip[gip]] = v
    end
    ncf_orphan_scatter!(t, A.plan)         # hanging nodes no facet of this rank reaches
    return t
end

# ghost gather: R[:, q] += what the other ranks' children send to this rank's parents
function _ncm_ghost_gather!(R, q::Int, Bg, x, A::SchurNCMats, params)
    nsp = size(Bg, 1)
    mul!(@view(A.bp[1:nsp]), Bg, x)
    cache = A.gcache
    send_and_receive!(cache, A.bp)
    gip2ip = params.mesh.gip2ip
    @inbounds for (gip, v) in zip(A.glocal, cache.combined_recv_data)
        R[gip2ip[gip], q] += v
    end
    return R
end

# W[:, 1:nq] <- conformity4ncf_q!(W[:, 1:nq]) through the matrices
_ncm_project!(W, nq::Int, A::SchurNCMats, params, op) =
    _ncm_project!(W, nq, A, params, op.dss_cache, op.vaux)

function _ncm_project!(W, nq::Int, A::SchurNCMats, params, dss_cache, vaux)
    npoin = A.npoin
    T = A.T
    _t = _sst0()
    for q = 1:nq
        mul!(@view(T[:, q]), A.Bin, @view(W[:, q]))
    end
    _sst!(10, _t); _t = _sst0()
    for q = 1:nq
        _ncm_ghost_gather!(T, q, A.Bin_g, @view(W[:, q]), A, params)
    end
    _sst!(11, _t); _t = _sst0()
    DSS_global_RHS!(@view(T[:, 1:nq]), dss_cache, nq)
    _sst!(12, _t); _t = _sst0()
    for q = 1:nq
        t = @view(T[:, q])
        divide_by_mass_matrix!(t, vaux, params.Minv, nq, npoin, params.AD)
        _ncm_scatter!(t, A, params)
        copyto!(@view(W[:, q]), t)
    end
    _sst!(13, _t)
    return W
end

# rhs!: DSS_nc_gather_rhs! + DSS_rhs! on Jexpresso's [iel,i,j,k,ieq] element array,
# ACCUMULATED into R (rhs! may have written boundary terms there first)
function _ncm_accum_el!(R, rel, nq::Int, A::SchurNCMats, params)
    relm = reshape(rel, A.nE, size(rel, 5))
    for q = 1:nq
        mul!(@view(R[:, q]), A.BoutO, @view(relm[:, q]), 1.0, 1.0)
    end
    for q = 1:nq
        _ncm_ghost_gather!(R, q, A.Bout_gO, @view(relm[:, q]), A, params)
    end
    return R
end

const RHS_NCMAT = Ref{Int}(-1)
rhs_ncmat_on() = (RHS_NCMAT[] < 0 && (RHS_NCMAT[] = parse(Int, get(ENV, "JEXPRESSO_RHS_NCMAT", "1")));
                  RHS_NCMAT[] == 1 && _schur_nc_mode() == 2)

# _schur_assemble_ref! through the matrices: R = S Minv assemble(Bout rel + ghosts),
# rel element-contiguous: relT[i,j,k,iel,q]
function _ncm_assemble!(R, rel, nq::Int, A::SchurNCMats, params, op, vaux)
    npoin = A.npoin
    relm = reshape(rel, A.nE, size(rel, 5))
    _t = _sst0()
    for q = 1:nq
        mul!(@view(R[:, q]), A.Bout, @view(relm[:, q]))
    end
    _sst!(5, _t); _t = _sst0()
    for q = 1:nq
        _ncm_ghost_gather!(R, q, A.Bout_g, @view(relm[:, q]), A, params)
    end
    _sst!(2, _t); _t = _sst0()
    op.dss_cache !== nothing && assemble_mpi!(R, op.dss_cache)
    _sst!(6, _t)
    for q = 1:nq
        _t = _sst0()
        divide_by_mass_matrix!(@view(R[:, q]), vaux, params.Minv, nq, npoin, params.AD)
        _sst!(5, _t); _t = _sst0()
        _ncm_scatter!(@view(R[:, q]), A, params)
        _sst!(3, _t)
    end
    return R
end

"""
    _schur_ncmat_check(params, op)

JEXPRESSO_SCHUR_NCMAT_CHECK=1 (at setup, every rank): the input projection by
conformity4ncf_q!, by the Mloc fast form and by the matrices, on fields that are NOT
single-valued across ranks (each rank adds its own perturbation, also at the points it
shares); the output assembly by the loops and by the matrices on random element values;
and the scatter alone. Prints max |difference| / max |reference| over all ranks.
"""
function _schur_ncmat_check(params, op)
    mesh = params.mesh; comm = mesh.parts.comm; rank = MPI.Comm_rank(comm)
    npoin = Int(mesh.npoin); nelem = Int(mesh.nelem); ngl = Int(mesh.ngl)
    A = _schur_ncmats(params)
    gmax(x) = MPI.Allreduce(x, MPI.MAX, comm)
    rel(a, b) = gmax(maximum(abs, a .- b; init = 0.0)) / max(gmax(maximum(abs, b; init = 0.0)), 1e-300)
    X = [1.0e3 * sin(1.37e-3 * Float64(mesh.ip2gip[ip]) + 0.4 * q) +
         10.0 * sin(2.3 * rank + 0.7 * ip + q) for ip = 1:npoin, q = 1:3]
    out = String[]
    neq = Int(params.neqs)
    X = hcat(X, [1.0e2 * cos(2.1e-3 * Float64(mesh.ip2gip[ip]) + q) + sin(1.9 * rank + 0.3 * ip * q)
                 for ip = 1:npoin, q = 1:max(neq - 3, 0)])
    for nq in unique([1, 3, neq])
        Wr = copy(X[:, 1:nq]); _schur_nc_project_ref!(Wr, nq, params, op)
        Wf = copy(X[:, 1:nq]); _schur_nc_project_fast!(Wf, nq, params, op)
        Wm = copy(X[:, 1:nq]); _ncm_project!(Wm, nq, A, params, op)
        push!(out, @sprintf("project nq=%d: fast %.2e, matrices %.2e", nq, rel(Wf, Wr), rel(Wm, Wr)))
    end
    E = [sin(0.37 * iel + 1.1 * i + 0.7 * j + 0.3 * k + q + rank) for iel = 1:nelem, i = 1:ngl,
         j = 1:ngl, k = 1:ngl, q = 1:3]
    R1 = zeros(npoin, 3); R2 = zeros(npoin, 3); va = zeros(npoin)
    _schur_assemble_ref!(R1, E, 3, params, op, va)
    _ncm_assemble!(R2, permutedims(E, (2, 3, 4, 1, 5)), 3, A, params, op, va)
    push!(out, @sprintf("assemble nq=3: matrices %.2e", rel(R2, R1)))
    # rhs!'s form: gather + DSS accumulated into R, old element layout, all equations
    Eo = [sin(0.29 * iel + 1.3 * i + 0.5 * j + 0.7 * k + 0.9 * q + rank) for iel = 1:nelem, i = 1:ngl,
          j = 1:ngl, k = 1:ngl, q = 1:neq]
    R3 = zeros(npoin, neq); R4 = zeros(npoin, neq)
    DSS_nc_gather_rhs!(R3, params.SD, params.QT, Eo, mesh.non_conforming_facets,
                       mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                       params.q_el, params.q_el_pro, params.q_ghost_p,
                       mesh.IPc_list, mesh.IPp_list, mesh.IPc_list_pg,
                       mesh.ip2gip, mesh.gip2ip, mesh.pgip_ghost, mesh.pgip_local, ngl - 1, neq, params.interp)
    DSS_rhs!(R3, Eo, mesh.connijk, nelem, ngl, neq, params.SD, params.AD)
    _ncm_accum_el!(R4, Eo, neq, A, params)
    push!(out, @sprintf("rhs! gather+DSS nq=%d: matrices %.2e", neq, rel(R4, R3)))
    t1 = X[:, 1]; t2 = copy(t1)
    DSS_nc_scatter_rhs!(t1, params.SD, params.QT, mesh.non_conforming_facets,
                        mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                        params.q_el, params.q_el_pro, params.q_ghost_c,
                        mesh.IPc_list, mesh.IPp_list, mesh.IPp_list_cg,
                        mesh.gip2ip, mesh.cgip_local, ngl - 1, params.interp)
    _ncm_scatter!(t2, A, params)
    push!(out, @sprintf("scatter: matrices %.2e", rel(t2, t1)))
    rank == 0 && println(" # [ncmat check] rank-inconsistent input: ", join(out, "; "))
    return nothing
end

"""
    schur_grad_fast!(gx, gy, gz, P, params, op, kern) -> nothing

`(gx, gy, gz) = Grad[P]` as the momentum rows of the operator see it, without
applying the operator.
"""
function schur_grad_fast!(gx, gy, gz, P, params, op, kern::SchurKernel)
    mesh = params.mesh
    met  = params.metrics
    if get(params.inputs, :ladapt, false) == true && !HEVI_PROBE_NO_NC[]
        # the reference path projects Theta = P/beta and multiplies back by beta
        Pb = kern.vaux2
        @inbounds for ip in eachindex(P); Pb[ip] = P[ip] / op.beta[ip]; end
        W = _schur_nc_project!((Pb,), params, op)
        @inbounds for ip in eachindex(P); Pb[ip] = W[ip, 1] * op.beta[ip]; end
        P = Pb
    end
    _t = _sst0()
    gc = _schur_geom(params)
    lnc = get(params.inputs, :ladapt, false) == true && !HEVI_PROBE_NO_NC[]
    if gc !== nothing && lnc && _schur_nc_mode() == 2
        _schur_grad_elements_V!(gc.relT3, P, kern.Pel, gc.cT, gc.Gm, gc.DT, Int(mesh.nelem), Val(Int(mesh.ngl)))
        _sst!(4, _t)
        R = _ncm_assemble!(kern.R3, gc.relT3, 3, _schur_ncmats(params), params, op, kern.vaux)
        @inbounds for ip in eachindex(P)
            gx[ip] = R[ip, 1]; gy[ip] = R[ip, 2]; gz[ip] = R[ip, 3]
        end
        if HEVI_DIRICHLET_WALLS[]
            @inbounds for ip in eachindex(P)
                op.wallx[ip] && (gx[ip] = 0.0); op.wally[ip] && (gy[ip] = 0.0); op.wall[ip] && (gz[ip] = 0.0)
            end
        end
        return nothing
    elseif gc !== nothing
        _schur_grad_elements_T!(kern.rel3, P, kern.Pel, gc.cT, gc.Gm, params.basis.dψ,
                                Int(mesh.nelem), Int(mesh.ngl))
    else
    _schur_grad_elements!(kern.rel3, P, kern.Pel, mesh.connijk,
                          params.basis.dψ, params.ω, met.Je,
                          met.dξdx, met.dξdy, met.dξdz,
                          met.dηdx, met.dηdy, met.dηdz,
                          met.dζdx, met.dζdy, met.dζdz,
                          Int(mesh.nelem), Int(mesh.ngl))
    end
    _sst!(4, _t)
    R = _schur_assemble!(kern.R3, kern.rel3, 3, params, op, kern.vaux)
    @inbounds for ip in eachindex(P)
        gx[ip] = R[ip, 1]; gy[ip] = R[ip, 2]; gz[ip] = R[ip, 3]
    end
    # the reference reads these off the momentum ROWS, which HEVI_DIRICHLET_WALLS zeroes
    if HEVI_DIRICHLET_WALLS[]
        @inbounds for ip in eachindex(P)
            op.wallx[ip] && (gx[ip] = 0.0); op.wally[ip] && (gy[ip] = 0.0); op.wall[ip] && (gz[ip] = 0.0)
        end
    end
    return nothing
end

"""
    schur_divW_fast!(out, vx, vy, vz, params, op, kern) -> nothing

`out = Div[W v]`, the free-slip-masked divergence, without applying the
operator.
"""
function schur_divW_fast!(out, vx, vy, vz, params, op, kern::SchurKernel)
    mesh = params.mesh
    met  = params.metrics
    if get(params.inputs, :ladapt, false) == true && !HEVI_PROBE_NO_NC[]
        W = _schur_nc_project!((vx, vy, vz), params, op)
        vx = @view W[:, 1]; vy = @view W[:, 2]; vz = @view W[:, 3]
    end
    _t = _sst0()
    gc = _schur_geom(params)
    lnc = get(params.inputs, :ladapt, false) == true && !HEVI_PROBE_NO_NC[]
    if gc !== nothing && lnc && _schur_nc_mode() == 2
        _schur_div_elements_V!(gc.relT1, vx, vy, vz, op.wall, op.wallx, op.wally,
                               kern.Mx, kern.My, kern.Mz, gc.cT, gc.Gm, gc.DT,
                               Int(mesh.nelem), Val(Int(mesh.ngl)))
        _sst!(4, _t)
        R = _ncm_assemble!(kern.R1, gc.relT1, 1, _schur_ncmats(params), params, op, kern.vaux)
        @inbounds for ip in eachindex(out)
            out[ip] = R[ip, 1]
        end
        return nothing
    elseif gc !== nothing
        _schur_div_elements_T!(kern.rel1, vx, vy, vz, op.wall, op.wallx, op.wally,
                               kern.Mx, kern.My, kern.Mz, gc.cT, gc.Gm, params.basis.dψ,
                               Int(mesh.nelem), Int(mesh.ngl))
    else
    _schur_div_elements!(kern.rel1, vx, vy, vz, op.wall, op.wallx, op.wally,
                         kern.Mx, kern.My, kern.Mz, mesh.connijk,
                         params.basis.dψ, params.ω, met.Je,
                         met.dξdx, met.dξdy, met.dξdz,
                         met.dηdx, met.dηdy, met.dηdz,
                         met.dζdx, met.dζdy, met.dζdz,
                         Int(mesh.nelem), Int(mesh.ngl))
    end
    _sst!(4, _t)
    R = _schur_assemble!(kern.R1, kern.rel1, 1, params, op, kern.vaux)
    @inbounds for ip in eachindex(out)
        out[ip] = R[ip, 1]
    end
    return nothing
end
