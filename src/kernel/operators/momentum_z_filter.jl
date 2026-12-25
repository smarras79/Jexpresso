# Experimental P4 horizontal-momentum vertical filter, 2026-10-29.
# Affine, axis-aligned, static SEM mesh; TOTAL CPU filter (GPU RHS is allowed).
# This is a conservative Legendre filter of momentum deviations, NOT a proof
# of physical-KE contraction for arbitrary nonuniform density. Log that budget.
mutable struct MomentumZFilter
    V::Matrix{Float64}
    Vi::Matrix{Float64}
    F::Matrix{Float64}
    Ft::Matrix{Float64}
    sigma::Vector{Float64}
    tau2::Float64
    dt::Float64
    audit_interval::Float64
    last_audit::Float64
    checked_mesh::Bool
end
const MOMENTUM_Z_FILTER = Ref{Union{Nothing,MomentumZFilter}}(nothing)
const MOMENTUM_Z_TAU3 = 31.00276171537882
const MOMENTUM_Z_TAU4 = 0.12306258763789231

function momentum_z_matrix(V, Vi, dt, tau2)
    isfinite(dt) && dt > 0 || error("momentum_z_filter requires positive finite accepted-step dt")
    tau2 > 0 || error("momentum_z_tau2 must be positive or Inf")
    sigma = [1.0, 1.0, exp(-dt/tau2), exp(-dt/MOMENTUM_Z_TAU3), exp(-dt/MOMENTUM_Z_TAU4)]
    return V * Diagonal(sigma) * Vi, sigma
end

function set_momentum_z_filter!(nop, xgl, mesh, inputs, rank)
    MOMENTUM_Z_FILTER[] = nothing
    get(inputs, :momentum_z_filter, false) || return nothing
    nop == 4 && mesh.nsd == 3 && inputs[:backend] == CPU() && inputs[:SOL_VARS_TYPE] == TOTAL() ||
        error("momentum_z_filter supports P4 3D TOTAL CPU filter only")
    inputs[:lfilter] && get(inputs, :filter_basis, "") == "orthogonal_xy" ||
        error("momentum_z_filter requires lfilter and orthogonal_xy")
    get(inputs, :filter_dev_eqs, nothing) == (2:4) || error("momentum_z_filter requires filter_dev_eqs=2:4")
    Symbol(get(inputs, :imex_filter_mode, :step)) == :step || error("momentum_z_filter requires accepted-step filtering")
    !get(inputs, :lamr, false) && !get(inputs, :lfilter_upper, false) ||
        error("momentum_z_filter experiment excludes dynamic AMR and upper filter")
    tau2 = Float64(get(inputs, :momentum_z_tau2, Inf))
    interval = Float64(get(inputs, :momentum_z_audit_interval, 60.0))
    isfinite(interval) && interval > 0 || error("momentum_z_audit_interval must be positive and finite")
    x = Float64.(xgl[1:5]); V = ones(5,5); V[:,2] .= x
    for n in 1:3
        V[:,n+2] .= ((2n+1) .* x .* V[:,n+1] .- n .* V[:,n]) ./ (n+1)
    end
    Vi = inv(V)
    F, sigma = momentum_z_matrix(V, Vi, Float64(inputs[:Δt]), tau2)
    MOMENTUM_Z_FILTER[] = MomentumZFilter(V, Vi, F, Matrix(transpose(F)), sigma, tau2,
                                         NaN, interval, Float64(get(inputs, :tinit, 0.0)), false)
    rank == 0 && println(" # momentum_z_filter ON: rho*u,rho*v only; orthogonal physical-z; tau2=$tau2 s; no old fold/repeat; reference convention unchanged")
    return nothing
end

function prepare_momentum_z_filter!(p, dt)
    f = MOMENTUM_Z_FILTER[]
    f === nothing && return nothing
    dt === nothing && error("momentum_z_filter requires explicit accepted-step dt")
    if !f.checked_mesh
        # A constant affine Jacobian is required for quadrature-mean conservation.
        J = p.metrics.Je
        bad = 0
        for e in axes(J,1)
            je = @view J[e,:,:,:]
            lo, hi = extrema(je)
            (lo > 0 && hi-lo <= 1e-8*hi) || (bad += 1)
        end
        MPI.Allreduce(bad, MPI.SUM, p.mesh.parts.comm) == 0 || error("momentum_z_filter requires positive affine element Jacobians")
        f.checked_mesh = true
    end
    if f.dt != dt
        mat, sigma = momentum_z_matrix(f.V, f.Vi, Float64(dt), f.tau2)
        f.F .= mat; f.Ft .= transpose(mat); f.sigma .= sigma; f.dt = dt
        MPI.Comm_rank(p.mesh.parts.comm) == 0 && println(" # momentum_z_filter dt=$dt s effective sigma=$(f.sigma), applied once")
    end
    return nothing
end

# Complete filter-pass budget, after MPI DSS. It includes the UNCHANGED
# horizontal filters and baseline density filter, so it is not a z-only SGS budget.
# Integrate over local elements, not duplicated MPI point masses.
function audit_momentum_z_filter!(p, t, before, after, connijk, Je)
    f = MOMENTUM_Z_FILTER[]
    f === nothing && return nothing
    t + 1e-8 < f.last_audit + f.audit_interval && return nothing
    ngl = Int(p.mesh.ngl); w = p.ω; qe = p.qp.qe
    # volume, dm_u,dm_v, E'_before,E'_after(fixed rho), KE_before,KE_after, P2u²,P2v²
    a = zeros(9)
    @inbounds for e in 1:Int(p.mesh.nelem)
        dv = _elem_vertical_dir(connijk, p.mesh.z, e, ngl)
        for k in 1:ngl, j in 1:ngl, i in 1:ngl
            ip = connijk[e,i,j,k]; wt = w[i]*w[j]*w[k]*Je[e,i,j,k]
            r0 = before[ip,1]; r1 = after[ip,1]
            r0 > 0 && r1 > 0 || error("nonpositive density in momentum filter audit")
            a[1] += wt
            for m in 2:3
                q0 = before[ip,m]; q1 = after[ip,m]; qr = qe[ip,m]
                a[m] += wt*(q1-q0)
                a[4] += wt*0.5*q0^2/r0
                a[5] += wt*0.5*q1^2/r0
                a[6] += wt*0.5*(q0+qr)^2/r0
                a[7] += wt*0.5*(q1+qr)^2/r1
                # P2 coefficient of conservative perturbation velocity q'/rho;
                # measure before filtering; repeated along z for volume weighting.
                c2 = 0.0
                for l in 1:ngl
                    il = dv == 1 ? l : i; jl = dv == 2 ? l : j; kl = dv == 3 ? l : k
                    pl = connijk[e,il,jl,kl]
                    c2 += f.Vi[3,l]*before[pl,m]/before[pl,1]
                end
                a[m+6] += wt*c2^2
            end
        end
    end
    MPI.Allreduce!(a, MPI.SUM, p.mesh.parts.comm)
    if MPI.Comm_rank(p.mesh.parts.comm) == 0
        dir = joinpath(p.inputs[:output_dir], "momfilter")
        mkpath(dir); path = joinpath(dir, "budget.dat")
        fresh = !isfile(path)
        open(path,"a") do io
            fresh && println(io, "# t dt volume dm_u dm_v Epert_before Epert_after_fixedrho KE_before KE_after P2u_rms P2v_rms; whole filter pass, SI units")
            println(io, join((t,f.dt,a[1],a[2],a[3],a[4],a[5],a[6],a[7],sqrt(a[8]/a[1]),sqrt(a[9]/a[1])), " "))
        end
        @printf(" [momfilter] t=%.1f dEpert/V=%.6e dKE/V=%.6e dm/V=(%.3e,%.3e) P2rms=(%.4e,%.4e)\n",
                t,(a[5]-a[4])/a[1],(a[7]-a[6])/a[1],a[2]/a[1],a[3]/a[1],sqrt(a[8]/a[1]),sqrt(a[9]/a[1]))
    end
    f.last_audit = t
    return nothing
end
