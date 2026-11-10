#=============================================================================
 acoustic.jl -- the FAST operator of an acoustic-substepping split, and its
 verification.

 WHAT THIS IS FOR
 ----------------
 HEVI removes the vertical acoustic term from the explicit eigenvalue budget
 and nothing else, so its gain is bounded by the grid's acoustic anisotropy.
 Getting past that means removing the HORIZONTAL acoustic term too. A 3D
 implicit solve would do it and is not affordable; acoustic substepping does
 it by integrating the acoustic subsystem with its own small step inside an
 outer step that then sees no sound at all.

 The piece both approaches need is an operator that IS the acoustic subsystem:

     f_fast(u) = A_full (u - qe)

 where A_full is the complete linear acoustic-gravity operator in all three
 directions. It is the same object as the HEVI operator with the ξ and η
 derivative sweeps put back -- same linearised fluxes, same reference state,
 same floor/lid treatment, same DSS and inverse mass matrix -- so it is built
 by `build_hevi_operator(...; full = true)` rather than written twice.

 The slow part is then, exactly as in HEVI,

     f_slow(u) = rhs!(u) - f_fast(u)

 computed by subtraction, so no source term, boundary condition, SGS closure,
 wall model or sponge can be lost or double-counted in the split.

 WHY IT IS VERIFIED THE WAY IT IS
 --------------------------------
 A fast operator that is not the exact acoustic part of the explicit
 discretisation does not fail loudly. The split stays consistent whatever the
 fast operator is (f_slow absorbs the difference), so a convergence test still
 passes; what happens instead is that a residual fast mode stays in the slow
 part and the outer step stays pinned by sound, with nothing in the output to
 say why. The check below is therefore against the operator the code already
 trusts, not against a paper derivation.
=============================================================================#

"""
    build_hevi_fast_operator(params, topo; lwall_flux = true,
                             wallx = nothing, wally = nothing) -> HEVIOperator

The complete linear acoustic-gravity operator, for use as the fast operator of
a substepping split, or as the implicit operator of a fully 3D IMEX scheme.
Carries all five equations, because the horizontal pressure gradient and
horizontal mass flux live in the ones HEVI leaves out.

`wallx` / `wally` mark the nodes where the lateral mass flux has to vanish;
they default to "no lateral wall", which is what a laterally periodic case
wants and what the substepping scheme has always assumed. `imex_lateral_walls`
builds them from the deck's own boundary faces.

Never factorised: it is not column-local. A substepping scheme only applies
it; the 3D IMEX solves with it iteratively, preconditioned by the column
factorisation of its vertical part.
"""
function build_hevi_fast_operator(params, topo::ColumnTopology; lwall_flux::Bool = true,
                                  wallx::Union{Nothing, AbstractVector{Bool}} = nothing,
                                  wally::Union{Nothing, AbstractVector{Bool}} = nothing,
                                  vdiff::Bool = false,
                                  theta_advective::Bool = false,
                                  implicit_qt::Bool = false, implicit_qp::Bool = false)
    vars = implicit_qp ? [1, 2, 3, 4, 5, 6, 7] : implicit_qt ? [1, 2, 3, 4, 5, 6] : [1, 2, 3, 4, 5]
    return build_hevi_operator(params, topo, vars;
                               lwall_flux = lwall_flux, full = true,
                               wallx = wallx, wally = wally, vdiff = vdiff,
                               theta_advective = theta_advective)
end

"""
    hevi_fast_rhs!(du, u, params, op) -> du

`f_fast` in the flat `du` layout the rest of the code uses: the full acoustic
operator applied to the deviation `u - qe`.

Identical in structure to `hevi_implicit_rhs!`; kept separate so the two can
be used in the same run (a substepping scheme wants the fast operator for the
substeps and the vertical one for the implicit half of each substep).
"""
function hevi_fast_rhs!(du, u, params, op::HEVIOperator)
    # JEXPRESSO_SCHUR_GPU_FIMP=1: on the device (schur_gpu.jl, _gpu_fimp!)
    if fimp_gpu_ok(op, params)
        _gpu_fimp!(du, u, params, op)
        if FIMP_CHECK[] && !FIMP_CHECKED[]
            FIMP_CHECKED[] = true
            ref = similar(du); _hevi_fast_rhs_host!(ref, u, params, op)
            np_ = Int(params.mesh.npoin)
            for ieq in op.vars
                r = (ieq - 1) * np_ + 1:ieq * np_
                _fimp_compare("f_imp eq $ieq", view(du, r), view(ref, r), op, params)
            end
        end
        return du
    end
    return _hevi_fast_rhs_host!(du, u, params, op)
end

function _hevi_fast_rhs_host!(du, u, params, op::HEVIOperator)

    npoin = Int(params.mesh.npoin)
    qe    = params.qp.qe

    V = op.V
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            V[ip, q] = u[off + ip] - qe[ip, ieq]
        end
    end

    hevi_apply_A!(op.R, V, params, op)

    fill!(du, 0.0)
    @inbounds for (q, ieq) in enumerate(op.vars)
        off = (ieq - 1) * npoin
        for ip = 1:npoin
            du[off + ip] = op.R[ip, q]
        end
    end
    return du
end

"""
    hevi_verify_fast(params, opfull, opvert, topo) -> NamedTuple

Check the full acoustic operator against the vertical one the code already
trusts.

THE TEST. Give both operators a deviation field that depends on the vertical
level ONLY -- exactly uniform in x and y, so its horizontal derivatives vanish
discretely, not just to truncation error. On a mesh whose ζ lines are vertical
the ξ and η sweeps then contribute nothing, and the full operator must
reproduce the vertical operator to round-off in (ρ, ρw, ρθ).

That is a real test of the new sweeps: getting a metric term, a flux slot or a
derivative index wrong in them shows up as a mismatch here, because those
terms are supposed to cancel to zero and a wrong one does not.

It also reports what the horizontal terms do on a field that varies in x,
which must be NON-zero in (ρu, ρv) -- a full operator that silently reduced to
the vertical one would pass the first test and fail this one.

Returns `(rel_vertical, horiz_response, theta_compared, ok)`. `theta_compared`
is false when the two operators disagree about the form of the Theta row and it
had to be left out of the comparison -- see the note at the comparison itself.
"""
function hevi_verify_fast(params, opfull::HEVIOperator, opvert::HEVIOperator,
                          topo::ColumnTopology)

    npoin = Int(params.mesh.npoin)
    nlev  = topo.nlev

    # ---- 1. horizontally uniform field: full must equal vertical ------------
    Vf = zeros(Float64, npoin, opfull.nimp)
    Vv = zeros(Float64, npoin, opvert.nimp)
    @inbounds for ic = 1:topo.ncol, il = 1:nlev
        ip = topo.node[il, ic]
        ip == 0 && continue
        a = sinpi(2.0 * (il - 1) / max(nlev - 1, 1))
        b = cospi(2.0 * (il - 1) / max(nlev - 1, 1))
        for (q, ieq) in enumerate(opfull.vars)
            Vf[ip, q] = ieq == 1 ? a : (ieq == 4 ? b : (ieq == 5 ? a * b : 0.0))
        end
        for (q, ieq) in enumerate(opvert.vars)
            Vv[ip, q] = ieq == 1 ? a : (ieq == 4 ? b : (ieq == 5 ? a * b : 0.0))
        end
    end

    Rf = hevi_apply_A!(similar(Vf), Vf, params, opfull)
    Rv = hevi_apply_A!(similar(Vv), Vv, params, opvert)

    # THE THETA ROW IS EXCLUDED WHEN THE TWO OPERATORS DISAGREE ABOUT ITS FORM.
    # `theta_advective` is honoured only by the FULL element kernel: the
    # vertical one (`_hevi_A_elements!`) has no advective branch and always
    # applies the flux row, so a vertical operator built with the flag set
    # still carries `-Div[tb .* W m]` while the full one carries
    # `-(tb .* Div[W m] + (W m).grad(tb))`. Those agree only in the continuum
    # -- test_theta_advective.jl measures the gap at 0.06% of the flux form --
    # so comparing them here reports a CONSISTENCY error as "a metric or index
    # error in the xi/eta sweeps" and refuses a correct operator. With
    # `:imex_schur` on, which forces the advective row, that aborted the run at
    # setup at 2.79e-04 against this check's 1e-6.
    #
    # Passing `theta_advective` to the vertical operator does NOT fix it, which
    # is worth stating because it is the obvious thing to try: the flag reaches
    # a kernel that ignores it, and the measured mismatch is identical to four
    # digits either way.
    #
    # The rho and rho_w rows still carry the whole point of the check -- they
    # are where a wrong metric term or flux slot in the new sweeps shows up --
    # and the advective Theta row has its own file.
    skipθ = opfull.theta_advective && !opvert.full
    num = 0.0; den = 0.0
    @inbounds for (q, ieq) in enumerate(opvert.vars)
        skipθ && ieq == 5 && continue
        qf = opfull.slot[ieq]
        for ip = 1:npoin
            num = max(num, abs(Rf[ip, qf] - Rv[ip, q]))
            den = max(den, abs(Rv[ip, q]))
        end
    end
    rel_vertical = den > 0 ? num / den : num

    # ---- 2. a field varying in x MUST move the horizontal momenta -----------
    # The probe has to be the SAME function of x on every rank, or each rank
    # measures a different wavenumber and the number moves with the partition
    # for reasons that have nothing to do with the operator. extrema(x) is
    # rank-local, so reduce it.
    # coords[1, :] rather than mesh.x: they are the same array of numbers in
    # Jexpresso, and coords is the one every mesh-like object here carries --
    # including the standalone test fixture, which has no `x` field.
    x  = @view params.mesh.coords[1, :]
    xmin, xmax = extrema(x)
    let c = params.mesh.parts.comm
        if MPI.Comm_size(c) > 1
            xmin = MPI.Allreduce(xmin, MPI.MIN, c)
            xmax = MPI.Allreduce(xmax, MPI.MAX, c)
        end
    end
    L  = max(xmax - xmin, eps())
    fill!(Vf, 0.0)
    @inbounds for ip = 1:npoin
        Vf[ip, opfull.slot[5]] = sinpi(2.0 * (x[ip] - xmin) / L)
    end
    Rf2 = hevi_apply_A!(similar(Vf), Vf, params, opfull)
    horiz = 0.0
    @inbounds for ip = 1:npoin
        horiz = max(horiz, abs(Rf2[ip, opfull.slot[2]]))
    end

    comm = params.mesh.parts.comm
    if MPI.Comm_size(comm) > 1
        rel_vertical = MPI.Allreduce(rel_vertical, MPI.MAX, comm)
        horiz        = MPI.Allreduce(horiz,        MPI.MAX, comm)
    end

    # Part 1 holds only on a FLAT mesh. With :lwarp a field that is uniform on
    # a computational level is not uniform in physical x, and the full operator
    # answers it through the terrain cross-metrics (dζ/dx d/dζ) that the
    # vertical one does not carry -- a real horizontal response, not an index
    # error. Report rel_vertical there, but judge the operator on part 2 only.
    warped = hasproperty(params, :inputs) && get(params.inputs, :lwarp, false) == true
    return (rel_vertical = rel_vertical, horiz_response = horiz,
            theta_compared = !skipθ,
            ok = (warped || rel_vertical < 1.0e-10) && horiz > 0.0)
end

"""
    hevi_verify_fast_energy(params, op, dτ, nstep) -> NamedTuple

Integrate the isolated acoustic system `dV/dt = A V` with the same
forward-backward substep the split-explicit integrator uses, and report how the
energy-like norm behaves.

This is the test that separates the operator from the scheme around it. The
acoustic subsystem is non-dissipative, so its discrete solution should neither
grow nor decay appreciably; a norm that climbs step after step at a rate that
does not move with `dτ` is the operator or the boundary treatment, not the
outer Runge-Kutta.

Returns the per-step growth factor, which is `1` for a neutral scheme.
"""
function hevi_verify_fast_energy(params, op::HEVIOperator, dτ::Real, nstep::Int)

    npoin = Int(params.mesh.npoin)
    nimp  = op.nimp
    slot  = op.slot
    mom   = (slot[2], slot[3], slot[4])
    mas   = (slot[1], slot[5])

    # smooth, mesh-resolved initial perturbation in rho*theta
    x, z = params.mesh.x, params.mesh.z
    xmin, xmax = extrema(x); zmin, zmax = extrema(z)
    let c = get_mpi_comm()
        if MPI.Comm_size(c) > 1
            xmin = MPI.Allreduce(xmin, MPI.MIN, c); xmax = MPI.Allreduce(xmax, MPI.MAX, c)
            zmin = MPI.Allreduce(zmin, MPI.MIN, c); zmax = MPI.Allreduce(zmax, MPI.MAX, c)
        end
    end
    Lx = max(xmax - xmin, eps()); Lz = max(zmax - zmin, eps())

    V = zeros(Float64, npoin, nimp)
    @inbounds for ip = 1:npoin
        V[ip, slot[5]] = sinpi(2.0 * (x[ip] - xmin) / Lx) * sinpi((z[ip] - zmin) / Lz)
    end

    R = similar(V)
    nrm(W) = begin
        s = 0.0
        @inbounds for q = 1:nimp, ip = 1:npoin
            s += W[ip, q]^2
        end
        c = get_mpi_comm()
        MPI.Comm_size(c) > 1 ? sqrt(MPI.Allreduce(s, MPI.SUM, c)) : sqrt(s)
    end

    n0 = nrm(V)
    for _ = 1:nstep
        hevi_apply_A!(R, V, params, op)
        @inbounds for q in mom, ip = 1:npoin
            V[ip, q] += dτ * R[ip, q]
        end
        hevi_apply_A!(R, V, params, op)
        @inbounds for q in mas, ip = 1:npoin
            V[ip, q] += dτ * R[ip, q]
        end
    end
    n1 = nrm(V)

    growth = n0 > 0 ? (n1 / n0)^(1 / max(nstep, 1)) : NaN
    return (norm0 = n0, norm1 = n1, growth_per_step = growth)
end
