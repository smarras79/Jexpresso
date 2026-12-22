#---------------------------------------------------------------------------------------
# Static condensation benchmark (standalone Lx = RHS path; 2D quadrilaterals and
# 3D hexahedra).
#
# Solves  -∇²u = f,  u = g on Γ  twice on the same spectral-element space and
# times the two solves stage by stage:
#
#   Full       assemble A, restrict to the free nodes O, solve A_OO u_O = f_O - A_OΓ g_Γ
#   Condensed  eliminate the interior nodes of every element, solve the Schur
#              system on the internal skeleton ∂O, recover the interiors
#
# The Condensed solve is the exact (no neural network) static condensation of
# the element-learning module, el_condensation_setup and el_condensation_solve!
# in kernel/elementLearningStructs.jl, eqs. (1.4)-(1.9) of
# docs/ElementLearning/...-implementation.pdf. It is the same code that the
# sampling branch of elementLearning_Axb! runs. Here the element blocks are
# taken from the element matrices instead of from the assembled global matrix,
# so that the Condensed solve never assembles the global matrix.
#
# Timing stages (the total is their sum):
#   assembly      element Laplace matrices, load vector M f, global sparse matrix
#                 (A for Full with Jexpresso's DSS_laplace_sparse, the skeleton
#                 Schur matrix B for Condensed)
#   condensation  local factorisations, Tie, tie, element Schur blocks (Condensed only)
#   preparation   restriction to the free unknowns and Dirichlet lifting
#   setup         factorisation / preconditioner construction
#   solve         solution of the restricted system
#   recovery      scatter to the global vector and interior recovery (1.9)
#
# Mesh and basis construction, validation and file output are outside the total.
#
# Enabled with  :lstatic_condensation => true  (plus :llinsolve, :ldss_laplace,
# :lsparse). Options:
#   :sc_solver    "cholesky"  sparse Cholesky (CHOLMOD)
#                 "jacobi"    CG of Krylov.jl preconditioned with the inverse matrix diagonal
#                 "amg"       CG of Krylov.jl preconditioned with one smoothed-aggregation
#                             V-cycle of AlgebraicMultigrid.jl
#   :sc_nreps     number of timed repetitions
#   :sc_cg_rtol   relative residual tolerance of CG (default 1e-12, zero absolute tolerance)
#   :sc_cg_maxit  maximum number of CG iterations (default 3000)
#   :sc_spectral  also solve the problem with the FFT and the fast Chebyshev
#                 transform on grids of the same size (see sc_spectral_comparison)
#---------------------------------------------------------------------------------------

const SC_STAGES = (:assembly, :condensation, :preparation, :setup, :solve, :recovery)

sc_new_timings() = Dict{Symbol,Float64}(s => 0.0 for s in SC_STAGES)
sc_total(t)      = sum(t[s] for s in SC_STAGES)

#
# Element matrices and load vector (shared by Full and Condensed).
#
function sc_element_matrices(sem, f_nodal)
    N  = size(sem.basis.ψ, 1) - 1
    Q  = size(sem.basis.ψ, 2) - 1
    Le = build_laplace_matrix(sem.mesh.SD, sem.basis.ψ, sem.basis.dψ, sem.ω,
                              sem.mesh.nelem, sem.mesh, sem.metrics, N, Q, Float64)
    b  = sem.matrix.M .* f_nodal
    return Le, b
end

#
# The linear solvers are el_solver_setup and el_solver_apply of
# kernel/elementLearningStructs.jl.
#
# Both parts, timed. Returns (x, t_setup, t_solve, iterations, converged).
#
function sc_solve(solver::AbstractString, A::SparseMatrixCSC{Float64,Int}, rhs::Vector{Float64},
                  rtol::Float64, maxit::Int)
    t0 = time_ns()
    P  = el_solver_setup(solver, A)
    t1 = time_ns()
    x, iters, converged = el_solver_apply(solver, P, A, rhs, rtol, maxit)
    t2 = time_ns()
    return x, (t1 - t0)/1e9, (t2 - t1)/1e9, iters, converged
end

#
# Full solve.
#
function sc_full_solve(sem, f_nodal, gΓ, solver, opts)

    mesh  = sem.mesh
    npoin = Int(mesh.npoin)

    t0 = time_ns()
    Le, b = sc_element_matrices(sem, f_nodal)
    A     = DSS_laplace_sparse(mesh, Le)
    t_assembly = (time_ns() - t0)/1e9

    r = _sc_full_solve(A, b, mesh.O, mesh.Γ, gΓ, solver, npoin, opts.rtol, opts.maxit)
    r.t[:assembly] = t_assembly

    return (; r..., A, b)
end

function _sc_full_solve(A::SparseMatrixCSC{Float64,Int}, b::Vector{Float64}, free, Γ, gΓ::Vector{Float64},
                        solver, npoin::Int, rtol::Float64, maxit::Int)

    t = sc_new_timings()

    t0 = time_ns()
    Aff = A[free, free]
    rhs = b[free] - A[free, Γ]*gΓ
    t[:preparation] = (time_ns() - t0)/1e9

    x, t[:setup], t[:solve], iters, converged = sc_solve(solver, Aff, rhs, rtol, maxit)

    t0 = time_ns()
    u = zeros(Float64, npoin)
    u[free] .= x
    u[Γ]    .= gΓ
    t[:recovery] = (time_ns() - t0)/1e9

    res = norm(Aff*x - rhs)/norm(rhs)

    return (; u, t, ndof = length(free), nnzA = nnz(Aff), res, iters, converged)
end

#
# Condensed solve: the static condensation of kernel/elementLearningStructs.jl
# (el_condensation_setup and el_condensation_solve!), with the element blocks
# taken from the element matrices.
#
function sc_condensed_solve(sem, f_nodal, gΓ, solver, maps, opts)

    mesh  = sem.mesh
    nelem = Int(mesh.nelem)
    t     = sc_new_timings()

    t0 = time_ns()
    Le, b = sc_element_matrices(sem, f_nodal)
    t[:assembly] = (time_ns() - t0)/1e9

    C = el_condensation_setup(nelem, maps, solver) do Aoo, Aob, Abo, Abb, iel
        el_blocks_from_element_matrices!(Aoo, Aob, Abb, Le, maps.perm, iel, nelem, maps.nbdy, maps.nint)
    end
    u = zeros(Float64, Int(mesh.npoin))
    r = el_condensation_solve!(u, C, b, gΓ, opts.rtol, opts.maxit)

    t[:condensation] = C.t_condensation
    t[:assembly]    += C.t_assembly
    t[:preparation]  = C.t_preparation + r.t_preparation
    t[:setup]        = C.t_setup
    t[:solve]        = r.t_solve
    t[:recovery]     = r.t_recovery

    res = norm(C.A*r.x - r.rhs)/norm(r.rhs)

    return (; u, t, ndof = C.ndof, nnzA = C.nnzA, res, iters = r.iters, converged = r.ok)
end

#
# Dirichlet values on Γ in 3D, from user_bc_dirichlet! on the boundary faces.
#
function sc_dirichlet_values_3d(mesh, params, qp, inputs)
    npoin = Int(mesh.npoin)
    ngl   = Int(mesh.ngl)
    neqs  = Int(qp.neqs)
    g     = zeros(Float64, npoin)
    qbdy  = zeros(Float64, neqs)
    q0    = zeros(Float64, neqs)
    nx = params.metrics.nx; ny = params.metrics.ny; nz = params.metrics.nz
    for iface = 1:Int(mesh.nfaces_bdy), j = 1:ngl, i = 1:ngl
        ip = Int(mesh.poin_in_bdy_face[iface, i, j])
        fill!(qbdy, 4325789.0)
        user_bc_dirichlet!(q0, @view(mesh.coords[:, ip]), 0.0,
                           mesh.bdy_face_type[iface], qbdy,
                           nx[iface, i, j], ny[iface, i, j], nz[iface, i, j],
                           mesh.xmin, mesh.xmax, mesh.ymin, mesh.ymax, mesh.zmin, mesh.zmax,
                           @view(params.qp.qe[ip, :]), inputs[:SOL_VARS_TYPE])
        qbdy[1] == 4325789.0 &&
            error(" static condensation: user_bc_dirichlet! set no Dirichlet value on boundary face $iface (only Dirichlet boundaries are supported)")
        g[ip] = qbdy[1]
    end
    return g[mesh.Γ]
end

#
# FFT and fast-Chebyshev solves of the same problem, for comparison with the
# spectral-element solves. Both need a box with homogeneous Dirichlet data and
# use N intervals per direction, N the number of intervals of the SEM grid along
# one axis rounded up to a power of 2. The transforms are FFTW's, on one thread:
#   FFT        uniform grid, sine series (fft_dirichlet_solve in fft_laplace.jl)
#   Chebyshev  Chebyshev-Gauss-Lobatto grid, tau equations solved with the fast
#              Chebyshev transform (cheb_fast_poisson_solve_nd in cheb_laplace.jl)
# Timed like the SEM solves (one warm-up, nreps repetitions, one BLAS thread):
#   setup  one-off operators (transform plans; Chebyshev: tau operator and its
#          eigen-decomposition). FFTW searches for the fastest algorithm in the
#          warm-up and reuses it afterwards, so that search is not in the setup time
#   solve  transforms and the solve in transform space
# Sampling the right-hand side on the grid is not timed, as for the SEM load vector.
#
function sc_spectral_comparison(mesh, params, inputs, nreps)

    ND    = mesh.SD isa NSD_3D ? 3 : 2
    npoin = Int(mesh.npoin)
    n1    = round(Int, npoin^(1/ND))
    n1^ND == npoin || error(" static condensation: the spectral comparison needs a tensor-product mesh of a box")
    N     = nextpow(2, n1 - 1)
    lo    = ND == 3 ? (mesh.xmin, mesh.ymin, mesh.zmin) : (mesh.xmin, mesh.ymin)
    hi    = ND == 3 ? (mesh.xmax, mesh.ymax, mesh.zmax) : (mesh.xmax, mesh.ymax)
    lo    = Float64.(lo); hi = Float64.(hi)
    Ls    = hi .- lo

    src(c) = ND == 3 ?
        user_source!(0.0, 0.0, 0.0, npoin, inputs[:CL], inputs[:SOL_VARS_TYPE]; neqs=1,
                     x=c[1], y=c[2], z=c[3], xmax=hi[1], xmin=lo[1], ymax=hi[2], ymin=lo[2], zmax=hi[3], zmin=lo[3]) :
        user_source!(0.0, 0.0, 0.0, npoin, inputs[:CL], inputs[:SOL_VARS_TYPE]; neqs=1,
                     x=c[1], y=c[2], xmax=hi[1], xmin=lo[1], ymax=hi[2], ymin=lo[2])
    has_exact = isdefined(@__MODULE__, :user_sc_exact)
    errors(U, lines) = begin
        has_exact || return (NaN, NaN)
        Uex = [Float64(user_sc_exact(ntuple(d -> lines[d][I[d]], ND)...)) for I in CartesianIndices(U)]
        (maximum(abs, U .- Uex), sqrt(sum(abs2, U .- Uex)/sum(abs2, Uex)))
    end

    # FFT: interior points of the uniform grid
    xu   = ntuple(d -> [lo[d] + j*Ls[d]/N for j = 1:N-1], ND)
    Fu   = [Float64(src(ntuple(d -> xu[d][I[d]], ND))) for I in CartesianIndices(ntuple(_ -> N-1, ND))]
    # Chebyshev: all CGL nodes
    ξc   = cheb_cgl_nodes(N)
    xc   = ntuple(d -> [lo[d] + Ls[d]*(ξ + 1)/2 for ξ in ξc], ND)
    Fc   = [Float64(src(ntuple(d -> xc[d][I[d]], ND))) for I in CartesianIndices(ntuple(_ -> N+1, ND))]

    rows = NamedTuple[]
    Uf = Fu; Uc = Fc
    for irep = 0:nreps
        GC.gc()
        t0 = time_ns()
        Sf = fft_dirichlet_setup(N, Ls)
        t1 = time_ns()
        Uf = fft_dirichlet_solve(Fu, Sf)
        t2 = time_ns()
        irep > 0 && push!(rows, (method = "fft", rep = irep, setup = (t1 - t0)/1e9, solve = (t2 - t1)/1e9))
        GC.gc()
        t0 = time_ns()
        S  = cheb_fast_setup(N, ND)
        t1 = time_ns()
        Uc = cheb_fast_poisson_solve_nd(Fc, Ls, S)
        t2 = time_ns()
        irep > 0 && push!(rows, (method = "chebyshev", rep = irep, setup = (t1 - t0)/1e9, solve = (t2 - t1)/1e9))
    end
    ef = errors(Uf, xu)
    ec = errors(Uc, xc)

    return (; N, ndof = (N - 1)^ND, rows, linf = Dict("fft" => ef[1], "chebyshev" => ec[1]),
            l2rel = Dict("fft" => ef[2], "chebyshev" => ec[2]))
end

#
# Driver: validation, timed repetitions, report.
#
function static_condensation_linsolve!(sem, params, qp, inputs, OUTPUT_DIR)

    mesh = sem.mesh
    (mesh.SD isa NSD_2D || mesh.SD isa NSD_3D) || error(" static condensation: only 2D quadrilateral and 3D hexahedral meshes are supported")
    is3d = mesh.SD isa NSD_3D
    inputs[:lsparse]   || error(" static condensation: requires :lsparse => true")

    npoin  = Int(mesh.npoin)
    N      = Int(mesh.ngl) - 1
    solver = String(inputs[:sc_solver])
    nreps  = Int(inputs[:sc_nreps])
    opts   = (rtol  = Float64(inputs[:sc_cg_rtol]),
              maxit = Int(inputs[:sc_cg_maxit]))

    (Int(mesh.lengthΓ) + Int(mesh.length∂O) + Int(mesh.lengthIo) == npoin) ||
        error(" static condensation: Γ, ∂O and Io do not partition the mesh nodes")

    println(BLUE_FG(string(" # STATIC CONDENSATION BENCHMARK: nop = ", N, ", solver = ", solver, " .......")))

    #-----------------------------------------------------
    # Nodal source and Dirichlet data
    #-----------------------------------------------------
    f_nodal = zeros(Float64, npoin)
    for ip = 1:npoin
        f_nodal[ip] = user_source!(f_nodal[ip],
                                   params.qp.qn[ip],
                                   params.qp.qe[ip],
                                   npoin,
                                   inputs[:CL], inputs[:SOL_VARS_TYPE];
                                   neqs=1, x=mesh.coords[1,ip], y=mesh.coords[2,ip],
                                   xmax=mesh.xmax, xmin=mesh.xmin,
                                   ymax=mesh.ymax, ymin=mesh.ymin,
                                   (is3d ? (; z=mesh.coords[3,ip], zmax=mesh.zmax, zmin=mesh.zmin) : (;))...)
    end

    if is3d
        # 3D: Jexpresso has no Lx = RHS boundary routine in 3D. The Dirichlet data
        # g_Γ come from user_bc_dirichlet! on the boundary faces; there is no
        # independent reference solve.
        gΓ    = sc_dirichlet_values_3d(mesh, params, qp, inputs)
        u_std = nothing
    else
        # Jexpresso's standard Ax=b path (Dirichlet rows + sparse LU): gives g_Γ and an
        # independent reference solution. Not timed.
        RHSbc = sem.matrix.M .* f_nodal
        apply_boundary_conditions_lin_solve!(sem.matrix.L,
                                             0.0, params.qp.qe,
                                             params.mesh.coords,
                                             params.metrics.nx,
                                             params.metrics.ny,
                                             params.metrics.nz,
                                             npoin,
                                             params.mesh.npoin_linear,
                                             params.mesh.poin_in_bdy_edge,
                                             params.mesh.poin_in_bdy_face,
                                             params.mesh.nedges_bdy,
                                             params.mesh.nfaces_bdy,
                                             params.mesh.ngl, params.mesh.ngr,
                                             params.mesh.nelem_semi_inf,
                                             params.basis.ψ, params.basis.dψ,
                                             0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                             RHSbc, 0.0, params.ubdy,
                                             params.mesh.connijk_lag,
                                             params.mesh.bdy_edge_in_elem,
                                             params.mesh.bdy_edge_type,
                                             params.ω, qp.neqs,
                                             params.inputs, params.AD, mesh.SD)
        gΓ    = RHSbc[mesh.Γ]
        u_std = sem.matrix.L \ RHSbc
    end

    maps = el_condensation_maps(mesh)

    #-----------------------------------------------------
    # Timed repetitions (single-threaded BLAS; one untimed warm-up for the JIT)
    #-----------------------------------------------------
    nblas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    nfftw = FFTW.get_num_threads()
    FFTW.set_num_threads(1)
    full = nothing
    cond = nothing
    spec = nothing
    tF   = Vector{Dict{Symbol,Float64}}()
    tC   = Vector{Dict{Symbol,Float64}}()
    try
        for irep = 0:nreps
            GC.gc()
            full = sc_full_solve(sem, f_nodal, gΓ, solver, opts)
            GC.gc()
            cond = sc_condensed_solve(sem, f_nodal, gΓ, solver, maps, opts)
            if irep > 0
                push!(tF, full.t)
                push!(tC, cond.t)
            end
        end
        if inputs[:sc_spectral]
            all(iszero, gΓ) || error(" static condensation: :sc_spectral needs homogeneous Dirichlet data")
            spec = sc_spectral_comparison(mesh, params, inputs, nreps)
        end
    finally
        BLAS.set_num_threads(nblas)
        FFTW.set_num_threads(nfftw)
    end

    #-----------------------------------------------------
    # Validation (not timed)
    #-----------------------------------------------------
    Mw      = sem.matrix.M
    l2(v)   = sqrt(sum(Mw .* v.^2))
    uex     = params.qp.qe[1:npoin, 1]
    free    = mesh.O
    resfull = norm(full.A[free, :]*cond.u - full.b[free])/norm(full.b[free])   # recovered Condensed solution in the full system
    pairL2  = l2(full.u - cond.u)
    stdL2   = u_std === nothing ? NaN : l2(full.u - u_std)
    errF    = l2(full.u - uex)
    errC    = l2(cond.u - uex)
    linfF   = maximum(abs, full.u - uex)
    linfC   = maximum(abs, cond.u - uex)

    #-----------------------------------------------------
    # Report
    #-----------------------------------------------------
    mean_t(ts, s) = sum(t[s] for t in ts)/length(ts)
    totF   = [sc_total(t) for t in tF]
    totC   = [sc_total(t) for t in tC]
    ratios = sort(totF ./ totC)
    ratio  = isodd(nreps) ? ratios[(nreps + 1) ÷ 2] : (ratios[nreps ÷ 2] + ratios[nreps ÷ 2 + 1])/2

    @printf(" # Free DOFs   Full/Condensed : %d / %d\n", full.ndof, cond.ndof)
    @printf(" # nnz         Full/Condensed : %d / %d\n", full.nnzA, cond.nnzA)
    @printf(" # %-14s %12s %12s\n", "stage [s]", "Full", "Condensed")
    for s in SC_STAGES
        @printf(" # %-14s %12.5f %12.5f\n", String(s), mean_t(tF, s), mean_t(tC, s))
    end
    @printf(" # %-14s %12.5f %12.5f\n", "total (mean)", sum(totF)/nreps, sum(totC)/nreps)
    @printf(" # Full/Condensed total time, median of %d paired ratios: %.3f (range %.3f - %.3f)\n",
            nreps, ratio, ratios[1], ratios[end])
    if solver != "cholesky"
        @printf(" # CG iterations  Full/Condensed         : %d / %d  (converged: %s / %s)\n",
                full.iters, cond.iters, full.converged, cond.converged)
    end
    @printf(" # solve-system residual  Full/Condensed : %.3e / %.3e\n", full.res, cond.res)
    @printf(" # recovered full residual (Condensed)   : %.3e\n", resfull)
    @printf(" # L2 difference Full - Condensed        : %.3e\n", pairL2)
    u_std === nothing || @printf(" # L2 difference Full - Jexpresso Ax=b   : %.3e\n", stdL2)
    @printf(" # L2 error vs exact  Full/Condensed     : %.3e / %.3e\n", errF, errC)

    @printf(" # max error vs exact  Full/Condensed    : %.3e / %.3e\n", linfF, linfC)

    if spec !== nothing
        smean(m, f) = (v = [getfield(r, f) for r in spec.rows if r.method == m]; sum(v)/length(v))
        @printf(" # Spectral solvers on %d intervals per direction (%d unknowns):\n", spec.N, spec.ndof)
        @printf(" # %-14s %12s %12s %12s %12s %12s\n", "method", "setup [s]", "solve [s]", "total [s]", "max error", "rel. l2 err")
        for m in ("fft", "chebyshev")
            @printf(" # %-14s %12.5f %12.5f %12.5f %12.3e %12.3e\n", m, smean(m, :setup), smean(m, :solve),
                    smean(m, :setup) + smean(m, :solve), spec.linf[m], spec.l2rel[m])
        end
        sname = joinpath(OUTPUT_DIR, string("static_condensation_nop", N, "_spectral.csv"))
        open(sname, "w") do io
            println(io, "nop,method,rep,setup,solve,total,intervals,ndof,max_error,rel_l2_error")
            for r in spec.rows
                println(io, join((N, r.method, r.rep, r.setup, r.solve, r.setup + r.solve, spec.N, spec.ndof,
                                  spec.linf[r.method], spec.l2rel[r.method]), ","))
            end
        end
        println(" # Spectral timings written to ", sname)
    end

    fname = joinpath(OUTPUT_DIR, string("static_condensation_nop", N, "_", solver, ".csv"))
    open(fname, "w") do io
        println(io, "nop,solver,mode,rep,", join(String.(SC_STAGES), ","), ",total,ndof,nnz,iterations,converged,solve_residual,recovered_residual,pair_L2,std_L2,L2_error,max_error")
        for (mode, ts, r, err, emax) in (("full", tF, full, errF, linfF), ("condensed", tC, cond, errC, linfC))
            for (irep, t) in enumerate(ts)
                println(io, join((N, solver, mode, irep, (t[s] for s in SC_STAGES)..., sc_total(t),
                                  r.ndof, r.nnzA, r.iters, r.converged, r.res, resfull, pairL2, stdL2, err, emax), ","))
            end
        end
    end
    println(" # Timings written to ", fname)

    println(BLUE_FG(string(" # STATIC CONDENSATION BENCHMARK ....... DONE")))

    #-----------------------------------------------------
    # Write the Condensed solution
    #-----------------------------------------------------
    args = (params.SD, cond.u, params.uaux, 1, 1,
            mesh, nothing,
            nothing, nothing,
            0.0, 0.0, 0.0,
            OUTPUT_DIR, inputs,
            params.qp.qvars,
            params.qp.qoutvars,
            inputs[:outformat])

    write_output(args...; nvar=params.qp.neqs, qexact=params.qp.qe)

    return nothing
end
