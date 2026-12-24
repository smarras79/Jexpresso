#---------------------------------------------------------------------------------------
# Parametric parabolic benchmark (standalone, 2D quadrilaterals).
#
#   u_t = ∇·(α(x;μ)∇u) + q   in a box,   u = 0 on the boundary,
#
# with backward Euler in time, section 8 of
# docs/ElementLearning/...-implementation.pdf. Every step solves
#
#   (M/Δt + K(μ)) u^{n+1} = M (u^n/Δt + q^{n+1})
#
# with the discretizations of the static-condensation benchmark:
#
#   full        spectral elements, all free nodes             (el_solver_* solvers)
#   condensed   spectral elements, element interiors removed  (el_solver_* solvers)
#   fft         sine series on a uniform grid
#   fft_imex    the same sine series with a semi-implicit step: constant part
#               implicit, the rest explicit and pseudo-spectral, no iteration.
#               It is not backward Euler: its time error is larger.
#   chebyshev   Chebyshev tau on a Chebyshev-Gauss-Lobatto grid
#
# The matrix is fixed for a given (μ, Δt). Each method is therefore split into a
#   setup   everything that depends on μ and Δt only, paid once
#   step    everything repeated at every time step, from the nodal values of u^n
#           and q^{n+1} to the nodal values of u^{n+1}
# and both are timed. For uniform α the two transform methods are direct solvers.
# Otherwise they iterate (CG for the sine series, GMRES for Chebyshev),
# preconditioned with the direct solver for the geometric mean of α.
#
# Enabled with :lparametric_parabolic => true (plus :llinsolve, :ldss_laplace,
# :lsparse). Options:
#   :pp_solvers     solvers of the spectral-element systems: "cholesky", "jacobi", "amg"
#   :pp_cases       names of the diffusivity cases, passed to the user functions
#   :pp_samples     sample numbers of μ
#   :pp_dts         time steps; Inf gives the steady problem in one step
#   :pp_tend        final time
#   :pp_nreps       repetitions of the timed runs for the first sample (one for the others)
#   :pp_timed_steps largest number of steps in a timed run
#   :pp_transforms  include the FFT and Chebyshev methods
#   :pp_lerrors     also run to :pp_tend and measure the errors
#   :pp_lreference  only compute the reference solutions used by the error runs
#   :pp_ref_dir     folder of the reference solutions
#   :pp_order       1 (backward Euler) or 2 (BDF2) for the reference solutions
#   :pp_lequal_error  only run the comparison at equal error (pp_equal_error_runs),
#                   with :pp_orders, :pp_methods and :pp_ref_dt
#   :pp_snapshots   times at which the heated problem is written out; if not empty,
#                   only these runs are made (every method, first of :pp_dts)
#   :pp_rtol        relative tolerance of CG and GMRES
#   :pp_maxit       maximum number of iterations
#
# The case provides, in user_source.jl,
#   user_pp_parameters(case, sample)                 the parameter vector μ
#   user_pp_diffusivity(case, μ, x, y, xc, yc)       α at (x,y), seen from a cell
#                                                    centred at (xc,yc): this decides
#                                                    the side at a jump of α
#   user_pp_source(problem, case, μ, x, y, t, Δt)    q at the new time t
#   user_pp_solution(problem, x, y, t)               the exact solution (nothing if
#                                                    unknown); its value at t = 0 is
#                                                    the initial condition
# where problem is "heated" (the physical problem) or "manufactured" (exact solution).
#---------------------------------------------------------------------------------------

#
# Spectral elements: shared by full and condensed.
#
function pp_diffusivity(mesh, case, μ)
    ngl = Int(mesh.ngl); nelem = Int(mesh.nelem)
    α = zeros(Float64, nelem, ngl, ngl)
    for iel = 1:nelem
        c  = [mesh.coords[d, mesh.connijk[iel, i, j]] for d = 1:2, i in (1, ngl), j in (1, ngl)]
        xc = sum(@view c[1, :, :])/4
        yc = sum(@view c[2, :, :])/4
        for l = 1:ngl, k = 1:ngl
            ip = mesh.connijk[iel, k, l]
            α[iel, k, l] = user_pp_diffusivity(case, μ, mesh.coords[1, ip], mesh.coords[2, ip], xc, yc)
        end
    end
    return α
end

# Element matrices K_e(α) + M_e/Δt. K_e comes from build_laplace_matrix. M_e is the
# element mass matrix of the SEM setup (sem.matrix.Me, from build_mass_matrix!); with
# inexact LGL integration it is diagonal, so only its diagonal is read.
function pp_element_matrices(sem, α, Δt)
    N  = size(sem.basis.ψ, 1) - 1
    Q  = size(sem.basis.ψ, 2) - 1
    Le = build_laplace_matrix(sem.mesh.SD, sem.basis.ψ, sem.basis.dψ, sem.ω,
                              sem.mesh.nelem, sem.mesh, sem.metrics, N, Q, Float64; α = α)
    isinf(Δt) || _pp_add_mass!(Le, sem.matrix.Me, 1/Δt)
    return Le
end

# Le[iel,k,l,k,l] += s Me[I,I,iel], I = k + (l-1)ngl
function _pp_add_mass!(Le, Me, s)
    nelem, ngl = size(Le, 1), size(Le, 2)
    @inbounds for l = 1:ngl, k = 1:ngl, iel = 1:nelem
        I = k + (l - 1)*ngl
        Le[iel, k, l, k, l] += s*Me[I, I, iel]
    end
    return Le
end

#
# Full system.
#
function pp_full_setup(sem, α, Δt, solver)
    mesh = sem.mesh
    A    = DSS_laplace_sparse(mesh, pp_element_matrices(sem, α, Δt))
    free = Vector{Int}(mesh.O)
    Aff  = A[free, free]
    P    = el_solver_setup(solver, Aff)
    return (; free, A = Aff, P, npoin = Int(mesh.npoin), solver, ndof = length(free), nnzA = nnz(Aff))
end

function pp_full_step!(u, S, b, rtol, maxit)
    x, iters, ok = el_solver_apply(S.solver, S.P, S.A, b[S.free], rtol, maxit)
    fill!(u, 0.0)
    u[S.free] = x
    return iters, ok
end

#
# Condensed system. The setup keeps A_oo⁻¹ and Tie = A_oo⁻¹ A_ob of every element,
# so that a step needs only matrix-vector products inside the elements.
#
function pp_condensed_setup(sem, α, Δt, solver, maps)
    Le    = pp_element_matrices(sem, α, Δt)
    nelem = size(Le, 1)
    return el_condensation_setup(nelem, maps, solver; inverse = true) do Aoo, Aob, Abo, Abb, iel
        el_blocks_from_element_matrices!(Aoo, Aob, Abb, Le, maps.perm, iel, nelem, maps.nbdy, maps.nint)
    end
end

function pp_condensed_step!(u, S, b, rtol, maxit)
    r = el_condensation_solve!(u, S, b, nothing, rtol, maxit)
    return r.iters, r.ok
end

#
# Sine series. The unknowns of the solver are the coefficients c of
#   u = Σ_{j,l=1}^{n-1} c_jl sin(jπ(x-x0)/Lx) sin(lπ(y-y0)/Ly),
# computed with FFTW's real sine transform. For varying α, ∇·(α∇u) is evaluated
# pseudo-spectrally: ∇u is formed in coefficient space, multiplied by α on the grid
# and differentiated in coefficient space again. ux is a cosine series in x and a
# sine series in y, uy the reverse. The plans and work arrays belong to the setup.
#
const PP_IMEX2_FACTOR = Ref(0.85)

function pp_fft_setup(α::Matrix{Float64}, uniform::Bool, Ls, Δt; imex::Bool = false, order::Int = 1)
    n    = size(α, 1) - 1
    s    = isinf(Δt) ? 0.0 : 1/Δt
    kx   = [j*π/Ls[1] for j = 1:n-1]
    ky   = [l*π/Ls[2] for l = 1:n-1]
    # constant reference conductivity: the geometric mean for the CG preconditioner,
    # (max + min)/2 for the first-order semi-implicit step (stable for every Δt when
    # ᾱ ≥ max(α)/2), PP_IMEX2_FACTOR*max for the second-order one (stable for every
    # Δt when ᾱ ≥ 3 max(α)/4, see pp_march)
    ᾱ    = !imex ? exp(sum(log, α)/length(α)) : order == 2 ? PP_IMEX2_FACTOR[]*maximum(α) : (maximum(α) + minimum(α))/2
    den  = [s + ᾱ*(kx[j]^2 + ky[l]^2) for j = 1:n-1, l = 1:n-1]
    plan = fft_real_plan((n-1, n-1), (FFTW.RODFT00, FFTW.RODFT00))
    grad = nothing
    if !uniform
        grad = (; plan_x = fft_real_plan((n+1, n-1), (FFTW.REDFT00, FFTW.RODFT00)),
                  plan_y = fft_real_plan((n-1, n+1), (FFTW.RODFT00, FFTW.REDFT00)),
                  αx = α[:, 2:n], αy = α[2:n, :],
                  Wx = zeros(n+1, n-1), Wy = zeros(n-1, n+1))
    end
    return (; n, s, kx, ky, den, plan, grad, uniform, ᾱ, ndof = (n-1)^2)
end

function pp_sine_coefficients(F::Matrix{Float64}, S)       # F: values at the interior points
    c = copy(F)
    S.plan*c
    c ./= S.n^2
    return c
end

# Values of the series at the interior points.
function pp_sine_values(c::Matrix{Float64}, S)
    u = c ./ 4
    S.plan*u
    return u
end

# r = (1/Δt - ∇·α∇) c in coefficient space.
function pp_sine_operator!(r::Matrix{Float64}, c, S)
    n, kx, ky = S.n, S.kx, S.ky
    (; plan_x, plan_y, αx, αy, Wx, Wy) = S.grad
    # ux = Σ kx c cos sin and uy = Σ ky c sin cos; the cosine modes 0 and n are zero
    fill!(Wx, 0.0); fill!(Wy, 0.0)
    @inbounds for l = 1:n-1, j = 1:n-1
        Wx[1+j, l] = kx[j]*c[j, l]/4
        Wy[j, 1+l] = ky[l]*c[j, l]/4
    end
    plan_x*Wx;    plan_y*Wy
    Wx .*= αx;    Wy .*= αy
    plan_x*Wx;    plan_y*Wy
    @inbounds for l = 1:n-1, j = 1:n-1
        r[j, l] = S.s*c[j, l] + (kx[j]*Wx[1+j, l] + ky[l]*Wy[j, 1+l])/n^2
    end
    return r
end

function pp_fft_step!(U::Matrix{Float64}, S, F, rtol, maxit)
    c = pp_sine_coefficients(F, S)
    iters, ok = 0, true
    if S.uniform
        c ./= S.den
    else
        # CG in coefficient space, where the preconditioner is diagonal
        x  = zeros(size(c)); r = c
        z  = r ./ S.den;     d = copy(z); q = similar(c)
        ρ  = dot(r, z);      ρ0 = ρ
        while ρ > rtol^2*ρ0 && iters < maxit
            pp_sine_operator!(q, d, S)
            a  = ρ/dot(d, q)
            x .+= a .* d
            r .-= a .* q
            z .= r ./ S.den
            ρn = dot(r, z)
            d .= z .+ (ρn/ρ) .* d
            ρ  = ρn
            iters += 1
        end
        ok = ρ <= rtol^2*ρ0
        c  = x
    end
    U .= pp_sine_values(c, S)
    return iters, ok
end

#
# Semi-implicit (IMEX Euler) pseudo-spectral step, with no iteration:
#
#   (1/Δt - ᾱ∇²) u^{n+1} = u^n/Δt + q^{n+1} + ∇·((α - ᾱ)∇u^n).
#
# The constant-coefficient part is implicit and diagonal in coefficient space.
# The remainder is explicit: ∇u^n is formed in coefficient space, transformed to
# the grid, multiplied by α there and transformed back (pp_sine_operator!), so
# that no convolution is needed. First order in time, like backward Euler, with
# an additional splitting error proportional to Δt (α - ᾱ). Stable for every Δt
# when ᾱ ≥ max(α)/2. U holds u^n on entry and u^{n+1} on exit; F = u^n/Δt + q.
#
function pp_fft_imex_step!(U::Matrix{Float64}, S, F, rtol, maxit)
    c = pp_sine_coefficients(F, S)
    if !S.uniform
        n, kx, ky = S.n, S.kx, S.ky
        cn = pp_sine_coefficients(U, S)
        r  = similar(cn)
        pp_sine_operator!(r, cn, S)                  # r = (1/Δt - ∇·α∇) u^n
        @inbounds for l = 1:n-1, j = 1:n-1
            c[j, l] += (S.s + S.ᾱ*(kx[j]^2 + ky[l]^2))*cn[j, l] - r[j, l]
        end
    end
    c ./= S.den
    U .= pp_sine_values(c, S)
    return 0, true
end

#
# Chebyshev tau. The unknowns are the modes 0 … N-2 in each direction, with the two
# highest modes eliminated by the boundary conditions (cheb_tau_operator). The
# identity acts on these modes as the identity, so 1/Δt only shifts the spectrum.
# For varying α the flux α∇u is formed at the nodes. The one-dimensional maps
# between modes and nodes are applied as dense matrices.
#
function pp_cheb_setup(α::Matrix{Float64}, uniform::Bool, Ls, Δt)
    N    = size(α, 1) - 1
    s    = isinf(Δt) ? 0.0 : 1/Δt
    base = cheb_fast_setup(N, 2)
    ᾱ    = exp(sum(log, α)/length(α))
    sc   = (2/Ls[1], 2/Ls[2])
    λ    = base.λ
    den  = [s - ᾱ*(sc[1]^2*λ[i] + sc[2]^2*λ[j]) for i = 1:N-1, j = 1:N-1]
    ops  = nothing
    if !uniform
        C    = [cospi(j*k/N) for j = 0:N, k = 0:N]                    # modes -> nodes
        Cinv = [(2/N)*cospi(j*k/N)/((j == 0 || j == N ? 2 : 1)*(k == 0 || k == N ? 2 : 1)) for k = 0:N, j = 0:N]
        D    = zeros(N+1, N+1)                                        # modes of the derivative
        for k = 0:N, p = k+1:2:N
            D[k+1, p+1] = 2p/(k == 0 ? 2.0 : 1.0)
        end
        V    = C*base.E
        Vd   = C*(D*base.E)
        G    = Cinv[1:N-1, :]
        Gd   = (D*Cinv)[1:N-1, :]
        ops  = (; V, Vt = permutedims(V), Vd, Vdt = permutedims(Vd), G, Gt = permutedims(G), Gd, Gdt = permutedims(Gd))
    end
    return (; N, s, sc, den, base, ops, α, uniform, Pt = permutedims(base.P), Pinvt = permutedims(base.Pinv), ndof = (N-1)^2)
end

pp_cheb_direct(R::AbstractMatrix, S) = S.base.P*((S.base.Pinv*R*S.Pinvt) ./ S.den)*S.Pt

function pp_cheb_operator(A::AbstractMatrix, S)
    o  = S.ops
    Fx = (o.Vd*A*o.Vt) .* S.α
    Fy = (o.V*A*o.Vdt) .* S.α
    return S.s .* A .- S.sc[1]^2 .* (o.Gd*Fx*o.Gt) .- S.sc[2]^2 .* (o.G*Fy*o.Gdt)
end

# The operator preconditioned with the uniform-α solver, in the form Krylov.jl needs.
struct PPChebOperator{T}
    S::T
end
Base.size(A::PPChebOperator)            = (A.S.ndof, A.S.ndof)
Base.size(A::PPChebOperator, d::Int)    = size(A)[d]
Base.eltype(::PPChebOperator)           = Float64
function LinearAlgebra.mul!(y::AbstractVector, A::PPChebOperator, x::AbstractVector)
    n1 = A.S.N - 1
    copyto!(y, pp_cheb_direct(pp_cheb_operator(reshape(x, n1, n1), A.S), A.S))
    return y
end

function pp_cheb_step!(U::Matrix{Float64}, S, F, rtol, maxit)
    N = S.N
    A = cheb_nodes_to_modes!(copy(F), S.base.plan)
    R = A[1:N-1, 1:N-1]
    iters, ok = 0, true
    if S.uniform
        X = pp_cheb_direct(R, S)
    else
        # GMRES on the system preconditioned from the left with the uniform-α solver
        n1 = N - 1
        x, stats = Krylov.gmres(PPChebOperator(S), vec(pp_cheb_direct(R, S)); atol = 0.0, rtol = rtol, itmax = maxit, memory = 100)
        X = reshape(x, n1, n1)
        iters, ok = Int(stats.niter), Bool(stats.solved)
    end
    U .= S.base.E*X*transpose(S.base.E)
    cheb_modes_to_nodes!(U, S.base.plan)
    return iters, ok
end

#
# Evaluation of the solutions on a common tensor grid of points that are not nodes
# of any method, for the errors.
#
pp_eval_points(lo, hi) = [lo + (hi - lo)*(i - 0.5)/97 for i = 1:97]

# Matrix from the values at the nodes ξ of a 1D Lagrange basis to the points pts
# (Kopriva's barycentric interpolation, Kopriva_functions.jl).
pp_interpolation(ξ, pts) = PolynomialInterpolationMatrix(ξ, BarycentricWeights(ξ), pts)

function pp_sem_evaluator(mesh, xe, ye)
    ngl = Int(mesh.ngl); nelem = Int(mesh.nelem)
    P   = [Int[] for _ = 1:nelem]; Q = [Int[] for _ = 1:nelem]
    Ix  = Vector{Matrix{Float64}}(undef, nelem); Iy = similar(Ix)
    for iel = 1:nelem
        x = [mesh.coords[1, mesh.connijk[iel, i, 1]] for i = 1:ngl]
        y = [mesh.coords[2, mesh.connijk[iel, 1, j]] for j = 1:ngl]
        if abs(x[1] - x[end]) < 1e-12        # first local axis along y
            x = [mesh.coords[1, mesh.connijk[iel, 1, j]] for j = 1:ngl]
            y = [mesh.coords[2, mesh.connijk[iel, i, 1]] for i = 1:ngl]
        end
        P[iel]  = findall(p -> min(x[1], x[end]) <= p < max(x[1], x[end]), xe)
        Q[iel]  = findall(p -> min(y[1], y[end]) <= p < max(y[1], y[end]), ye)
        Ix[iel] = pp_interpolation(x, xe[P[iel]]); Iy[iel] = pp_interpolation(y, ye[Q[iel]])
    end
    return function (u)
        V = zeros(length(xe), length(ye))
        for iel = 1:nelem
            ue = [u[mesh.connijk[iel, i, j]] for i = 1:ngl, j = 1:ngl]
            swapped = abs(mesh.coords[1, mesh.connijk[iel, 1, 1]] - mesh.coords[1, mesh.connijk[iel, ngl, 1]]) < 1e-12
            V[P[iel], Q[iel]] = Ix[iel]*(swapped ? permutedims(ue) : ue)*permutedims(Iy[iel])
        end
        return V
    end
end

#
# A method: its nodes (for the source and the initial values), its setup and its
# step. The right-hand side of a step is mass .* (u/Δt + q); mass is the LGL mass
# matrix for the spectral elements and 1 for the transforms, which collocate.
#
function pp_methods(sem, inputs, case, μ, solvers, xe, ye)
    mesh  = sem.mesh
    npoin = Int(mesh.npoin)
    maps  = el_condensation_maps(mesh)
    α     = pp_diffusivity(mesh, case, μ)
    uniform = all(==(α[1]), α)
    xs    = Float64[mesh.coords[1, ip] for ip = 1:npoin]
    ys    = Float64[mesh.coords[2, ip] for ip = 1:npoin]
    M     = Vector{Float64}(sem.matrix.M[1:npoin])
    ev    = pp_sem_evaluator(mesh, xe, ye)
    list  = NamedTuple[]
    for solver in solvers
        push!(list, (; method = "full", solver, x = xs, y = ys, mass = M, eval = ev,
                     setup = (Δt, order = 1) -> pp_full_setup(sem, α, Δt, solver), step! = pp_full_step!))
        push!(list, (; method = "condensed", solver, x = xs, y = ys, mass = M, eval = ev,
                     setup = (Δt, order = 1) -> pp_condensed_setup(sem, α, Δt, solver, maps), step! = pp_condensed_step!))
    end
    if get(inputs, :pp_transforms, true)
        lo = Float64.((mesh.xmin, mesh.ymin)); hi = Float64.((mesh.xmax, mesh.ymax)); Ls = hi .- lo
        n1 = round(Int, sqrt(npoin))
        n1^2 == npoin || error(" parametric parabolic: the transform methods need a tensor-product mesh of a box")
        N  = nextpow(2, n1 - 1)
        gridα(x, y) = [Float64(user_pp_diffusivity(case, μ, a, b, a, b)) for a in x, b in y]

        xu = [lo[1] + j*Ls[1]/N for j = 0:N]; yu = [lo[2] + j*Ls[2]/N for j = 0:N]
        αu = gridα(xu, yu)
        xi = xu[2:N]; yi = yu[2:N]
        sx = [sinpi(j*(p - lo[1])/Ls[1]) for p in xe, j = 1:N-1]
        sy = [sinpi(j*(p - lo[2])/Ls[2]) for p in ye, j = 1:N-1]
        # sine interpolation: coefficients (2/N) Σ sin(jπk/N) u_k in each direction
        T  = [2/N*sinpi(j*k/N) for j = 1:N-1, k = 1:N-1]
        Ex = sx*T; Ey = permutedims(sy*T)
        push!(list, (; method = "fft", solver = uniform ? "direct" : "pcg",
                     x = [a for a in xi, b in yi], y = [b for a in xi, b in yi], mass = 1.0,
                     eval = u -> Ex*u*Ey,
                     setup = (Δt, order = 1) -> pp_fft_setup(αu, uniform, Ls, Δt), step! = pp_fft_step!))
        push!(list, (; method = "fft_imex", solver = "imex",
                     x = [a for a in xi, b in yi], y = [b for a in xi, b in yi], mass = 1.0,
                     eval = u -> Ex*u*Ey,
                     setup = (Δt, order = 1) -> pp_fft_setup(αu, uniform, Ls, Δt; imex = true, order), step! = pp_fft_imex_step!))

        ξc = cheb_cgl_nodes(N)
        xc = [lo[1] + Ls[1]*(ξ + 1)/2 for ξ in ξc]; yc = [lo[2] + Ls[2]*(ξ + 1)/2 for ξ in ξc]
        αc = gridα(xc, yc)
        Cx = pp_interpolation(xc, xe)
        Cy = permutedims(pp_interpolation(yc, ye))
        push!(list, (; method = "chebyshev", solver = uniform ? "direct" : "gmres",
                     x = [a for a in xc, b in yc], y = [b for a in xc, b in yc], mass = 1.0,
                     eval = u -> Cx*u*Cy,
                     setup = (Δt, order = 1) -> pp_cheb_setup(αc, uniform, Ls, Δt), step! = pp_cheb_step!))
    end
    return list
end

#
# March nsteps steps. Returns the final nodal values, the time and the iteration
# count of every step. Evaluating q is not timed. onstep(n, u) is called after every
# step, also outside the timing.
#
# order = 1: backward Euler (the semi-implicit Euler step for fft_imex) with the
# setup S = m.setup(Δt).
#
# order = 2: BDF2,
#
#   (3/(2Δt) - ∇·α∇) u^{n+1} = (4u^n - u^{n-1})/(2Δt) + q^{n+1}.
#
# With Δt' = 2Δt/3 and w = (4u^n - u^{n-1})/3 this is (1/Δt' - ∇·α∇) u^{n+1} = w/Δt' + q,
# a backward Euler step of size Δt' from w: the setup and the step of every method
# are reused unchanged, with S = m.setup(2Δt/3, 2). For fft_imex the explicit part
# is evaluated at the extrapolated state 2u^n - u^{n-1}, which the step receives in
# place of u^n (semi-implicit BDF2, SBDF2). Its frozen-coefficient amplification
# stays bounded for every Δt when ᾱ ≥ 3 max(α)/4.
#
# The first step of order 2 is a first-order step of size Δt. Its operator,
# 1/Δt - ∇·α∇, is not the one of the setup. Two starts avoid recoding anything:
#   S1 given     a second setup S1 = m.setup(Δt, 2), used once. Right when the
#                setup is cheap (the transform methods).
#   S1 nothing   the fixed-point iteration u ← (3/(2Δt) - ∇·α∇)⁻¹ (u^0/Δt + q + u/(2Δt)),
#                which converges to the backward Euler step with a factor of at
#                most 1/3 per iteration: PP_START_ITERATIONS steps with the setup
#                S instead of a second factorization. Right when the setup is
#                expensive and the step is a linear solve (the spectral elements).
# The time of either start is part of the step times.
#
const PP_START_ITERATIONS = 12

function pp_march(m, S, problem, case, μ, Δt, nsteps, rtol, maxit; onstep = (n, u) -> nothing, order = 1, S1 = nothing)
    src(t) = Float64[user_pp_source(problem, case, μ, a, b, t, Δt) for (a, b) in zip(m.x, m.y)]
    s     = isinf(Δt) ? 0.0 : 1/Δt
    u     = isinf(Δt) ? zeros(size(m.x)) : Float64[something(user_pp_solution(problem, a, b, 0.0), 0.0) for (a, b) in zip(m.x, m.y)]
    times = zeros(nsteps); iters = zeros(Int, nsteps); ok = true
    steady = problem == "heated"
    order == 1 || steady || error(" parametric parabolic: order 2 is implemented for the heated problem only")
    q     = src(Δt)
    b     = similar(u)
    uold  = order == 2 ? copy(u) : u
    e     = order == 2 ? similar(u) : u
    for n = 1:nsteps
        steady || n == 1 || (q = src(n*Δt))
        t0 = time_ns()
        if order == 1
            b .= m.mass .* (s .* u .+ q)
            iters[n], okn = m.step!(u, S, b, rtol, maxit)
        elseif n == 1 && S1 !== nothing
            b .= m.mass .* (s .* u .+ q)
            iters[n], okn = m.step!(u, S1, b, rtol, maxit)
        elseif n == 1
            okn = true
            for _ = 1:PP_START_ITERATIONS
                b .= m.mass .* (s .* uold .+ q .+ (0.5*s) .* u)
                it, okk = m.step!(u, S, b, rtol, maxit)
                iters[n] += it; okn &= okk
            end
        else
            b .= m.mass .* ((1.5*s/3) .* (4 .* u .- uold) .+ q)
            e .= 2 .* u .- uold
            uold .= u
            iters[n], okn = m.step!(e, S, b, rtol, maxit)
            u .= e
        end
        times[n] = (time_ns() - t0)/1e9
        ok &= okn
        onstep(n, u)
    end
    return u, times, iters, ok
end

pp_reference_file(dir, case, sample, Δt; order = 1) = joinpath(dir, string("reference_", order == 2 ? "o2_" : "", case, "_s", sample, "_dt", Δt, ".bin"))

#
# Driver.
#
function parametric_parabolic_solve!(sem, params, qp, inputs, OUTPUT_DIR)

    mesh = sem.mesh
    mesh.SD isa NSD_2D || error(" parametric parabolic: only 2D quadrilateral meshes are supported")
    inputs[:lsparse]   || error(" parametric parabolic: requires :lsparse => true")

    nop     = Int(mesh.ngl) - 1
    solvers = String.(get(inputs, :pp_solvers, ["cholesky", "jacobi", "amg"]))
    cases   = String.(get(inputs, :pp_cases, ["uniform", "smooth", "blocks"]))
    samples = Int.(get(inputs, :pp_samples, 1:1))
    dts     = Float64.(get(inputs, :pp_dts, [1e-2, 1e-3, 1e-4]))
    tend    = Float64(get(inputs, :pp_tend, 0.1))
    nreps   = Int(get(inputs, :pp_nreps, 3))
    ntimed  = Int(get(inputs, :pp_timed_steps, 20))
    rtol    = Float64(get(inputs, :pp_rtol, 1e-12))
    maxit   = Int(get(inputs, :pp_maxit, 3000))
    refdir  = String(get(inputs, :pp_ref_dir, joinpath(OUTPUT_DIR, "reference")))
    xe      = pp_eval_points(Float64(mesh.xmin), Float64(mesh.xmax))
    ye      = pp_eval_points(Float64(mesh.ymin), Float64(mesh.ymax))
    nsteps(Δt) = isinf(Δt) ? 1 : round(Int, tend/Δt)

    println(BLUE_FG(string(" # PARAMETRIC PARABOLIC BENCHMARK: nop = ", nop, " .......")))
    nblas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    nfftw = FFTW.get_num_threads()
    FFTW.set_num_threads(1)
    try
        if !isempty(get(inputs, :pp_snapshots, Float64[]))
            pp_snapshot_runs(sem, params, inputs, cases, samples, dts[1], rtol, maxit, xe, ye, OUTPUT_DIR)
        elseif get(inputs, :pp_lreference, false)
            mkpath(refdir)
            for case in cases, sample in (case == "uniform" ? samples[1:1] : samples)
                μ = user_pp_parameters(case, sample)
                m = pp_methods(sem, merge(inputs, Dict(:pp_transforms => false)), case, μ, ["cholesky"], xe, ye)[2]
                order = Int(get(inputs, :pp_order, 1))
                for Δt in dts
                    S  = order == 2 ? m.setup(2Δt/3, 2) : m.setup(Δt)
                    u, = pp_march(m, S, "heated", case, μ, Δt, nsteps(Δt), rtol, maxit; order)   # spectral elements: iterated start
                    write(pp_reference_file(refdir, case, sample, Δt; order), m.eval(u))
                    println(" # reference solution: ", case, ", sample ", sample, ", Δt = ", Δt)
                end
            end
        elseif get(inputs, :pp_lequal_error, false)
            pp_equal_error_runs(sem, inputs, nop, cases, samples, dts, nsteps, rtol, maxit, xe, ye, refdir, OUTPUT_DIR)
        else
            pp_timed_runs(sem, inputs, nop, solvers, cases, samples, dts, nsteps, nreps, ntimed, rtol, maxit, xe, ye, OUTPUT_DIR)
            get(inputs, :pp_lerrors, true) &&
                pp_error_runs(sem, inputs, nop, cases, samples[1], dts, nsteps, tend, rtol, maxit, xe, ye, refdir, OUTPUT_DIR)
        end
    finally
        BLAS.set_num_threads(nblas)
        FFTW.set_num_threads(nfftw)
    end
    println(BLUE_FG(string(" # PARAMETRIC PARABOLIC BENCHMARK ....... DONE")))
    return nothing
end

#
# Solutions of the heated problem at the times :pp_snapshots, for plots: one CSV file
# per case, sample and method with the columns x, y, α and u at each time, on the
# common evaluation points (tools/plot_parametric_parabolic_snapshots.py). The
# condensed solution is also written in the output format of the run.
#
function pp_snapshot_runs(sem, params, inputs, cases, samples, Δt, rtol, maxit, xe, ye, OUTPUT_DIR)
    ts   = sort(Float64.(inputs[:pp_snapshots]))
    ns   = round.(Int, ts ./ Δt)
    all(>=(1), ns) || error(" parametric parabolic: the times in :pp_snapshots must be at least one time step")
    iout = 0
    for case in cases, sample in (case == "uniform" ? samples[1:1] : samples)
        μ = user_pp_parameters(case, sample)
        for m in pp_methods(sem, inputs, case, μ, ["cholesky"], xe, ye)
            fields = Matrix{Float64}[]
            save(n, u) = if n in ns
                push!(fields, m.eval(u))
                if m.method == "condensed"
                    iout += 1
                    write_output(params.SD, u, params.uaux, n*Δt, iout, sem.mesh, nothing, nothing, nothing,
                                 0.0, 0.0, 0.0, OUTPUT_DIR, inputs, params.qp.qvars, params.qp.qoutvars,
                                 inputs[:outformat]; nvar=params.qp.neqs, qexact=params.qp.qe)
                end
            end
            pp_march(m, m.setup(Δt), "heated", case, μ, Δt, ns[end], rtol, maxit; onstep = save)
            file = joinpath(OUTPUT_DIR, string("snapshots_", case, "_s", sample, "_", m.method, ".csv"))
            open(file, "w") do io
                println(io, "x,y,alpha,", join((string("t=", t) for t in ts), ","))
                for (j, y) in enumerate(ye), (i, x) in enumerate(xe)
                    println(io, join((x, y, user_pp_diffusivity(case, μ, x, y, x, y), (U[i, j] for U in fields)...), ","))
                end
            end
            println(" # snapshots written to ", file)
        end
    end
end

function pp_timed_runs(sem, inputs, nop, solvers, cases, samples, dts, nsteps, nreps, ntimed, rtol, maxit, xe, ye, OUTPUT_DIR)
    fname = joinpath(OUTPUT_DIR, string("parametric_parabolic_nop", nop, "_timings.csv"))
    open(fname, "w") do io
        println(io, "nop,case,sample,contrast,dt,method,solver,rep,setup,step,nsteps,timed_steps,iterations,max_iterations,converged,ndof,nnz")
        for case in cases, sample in (case == "uniform" ? samples[1:1] : samples)
            μ    = user_pp_parameters(case, sample)
            αs   = pp_diffusivity(sem.mesh, case, μ)
            list = pp_methods(sem, inputs, case, μ, solvers, xe, ye)
            for Δt in dts, m in list
                nt = min(ntimed, nsteps(Δt))
                # untimed warm-up for the JIT
                sample == samples[1] && pp_march(m, m.setup(Δt), "heated", case, μ, Δt, min(2, nt), rtol, maxit)
                for rep = 1:(sample == samples[1] ? nreps : 1)
                    GC.gc()
                    t0 = time_ns()
                    S  = m.setup(Δt)
                    ts = (time_ns() - t0)/1e9
                    _, times, iters, ok = pp_march(m, S, "heated", case, μ, Δt, nt, rtol, maxit)
                    println(io, join((nop, case, sample, maximum(αs)/minimum(αs), Δt, m.method, m.solver, rep, ts,
                                      sum(times)/nt, nsteps(Δt), nt, sum(iters)/nt, maximum(iters), ok, S.ndof,
                                      hasproperty(S, :nnzA) ? S.nnzA : 0), ","))
                    flush(io)
                    rep == 1 && @printf(" # %-8s s%-2d Δt=%-7.0e %-10s %-8s setup %9.5f s  step %9.6f s  its %6.1f %s\n",
                                        case, sample, Δt, m.method, m.solver, ts, sum(times)/nt, sum(iters)/nt, ok ? "" : "NOT CONVERGED")
                end
            end
        end
    end
    println(" # Timings written to ", fname)
end

#
# Errors at the final time, on the common evaluation points:
#   manufactured   against the exact solution. The source contains the backward
#                  Euler difference, so there is no time-discretization error.
#   heated         against the reference solution with the same Δt (:pp_lreference),
#                  so again only the error of the space discretization is measured.
#
function pp_error_runs(sem, inputs, nop, cases, sample, dts, nsteps, tend, rtol, maxit, xe, ye, refdir, OUTPUT_DIR)
    fname = joinpath(OUTPUT_DIR, string("parametric_parabolic_nop", nop, "_errors.csv"))
    open(fname, "w") do io
        println(io, "nop,problem,case,sample,dt,method,rel_l2_error,max_error,pair_difference,ndof")
        for case in cases
            μ    = user_pp_parameters(case, sample)
            list = pp_methods(sem, inputs, case, μ, ["cholesky"], xe, ye)
            for problem in ("manufactured", "heated"), Δt in dts
                isinf(Δt) && continue
                if problem == "manufactured"
                    user_pp_solution(problem, 0.5, 0.5, 0.0) === nothing && continue
                    user_pp_source(problem, case, μ, 0.5, 0.5, Δt, Δt) === nothing && continue
                    ref = [user_pp_solution(problem, a, b, nsteps(Δt)*Δt) for a in xe, b in ye]
                else
                    file = pp_reference_file(refdir, case, sample, Δt)
                    isfile(file) || (println(" # no reference solution ", file, ": skipped"); continue)
                    ref = read!(file, zeros(length(xe), length(ye)))
                end
                ufull = nothing
                for m in list
                    S = m.setup(Δt)
                    u, = pp_march(m, S, problem, case, μ, Δt, nsteps(Δt), rtol, maxit)
                    e = m.eval(u) .- ref
                    m.method == "full" && (ufull = u)
                    pair = m.method == "condensed" ? maximum(abs, u .- ufull)/maximum(abs, ufull) : NaN
                    l2, linf = norm(e)/norm(ref), maximum(abs, e)
                    println(io, join((nop, problem, case, sample, Δt, m.method, l2, linf, pair, S.ndof), ","))
                    flush(io)
                    @printf(" # %-12s %-8s Δt=%-7.0e %-10s rel. L2 error %.3e  max error %.3e  full-condensed %.1e\n",
                            problem, case, Δt, m.method, l2, linf, pair)
                end
            end
        end
    end
    println(" # Errors written to ", fname)
end

#
# Comparison at equal error. Every method in :pp_methods runs the heated problem to
# :pp_tend with every time step and with the orders :pp_orders (1: backward Euler,
# 2: BDF2; the semi-implicit Euler and BDF2 steps for fft_imex), for every sample.
# The error is measured on the common evaluation points against one reference
# solution per sample, computed on a finer mesh with BDF2 and the small time step
# :pp_ref_dt (:pp_lreference with :pp_order => 2), so that it contains both the
# space and the time discretization error of the method. All steps are timed:
# setup is the time of the setups of the run (for order 2, the transform methods
# have a second one for the first step, see pp_march), steps the time of all steps. The cost of a given error follows from these
# rows by interpolation in the time step.
#
function pp_equal_error_runs(sem, inputs, nop, cases, samples, dts, nsteps, rtol, maxit, xe, ye, refdir, OUTPUT_DIR)
    orders  = Int.(get(inputs, :pp_orders, [1, 2]))
    methods = String.(get(inputs, :pp_methods, ["condensed", "fft", "fft_imex"]))
    refdt   = Float64(get(inputs, :pp_ref_dt, 2e-5))
    fname   = joinpath(OUTPUT_DIR, string("parametric_parabolic_nop", nop, "_equal_error.csv"))
    open(fname, "w") do io
        println(io, "nop,case,sample,contrast,order,dt,method,solver,rel_l2_error,max_error,setup,steps,nsteps,iterations,converged,ndof")
        for case in cases, sample in (case == "uniform" ? samples[1:1] : samples)
            file = pp_reference_file(refdir, case, sample, refdt; order = 2)
            isfile(file) || (println(" # no reference solution ", file, ": skipped"); continue)
            ref  = read!(file, zeros(length(xe), length(ye)))
            μ    = user_pp_parameters(case, sample)
            αs   = pp_diffusivity(sem.mesh, case, μ)
            list = filter(m -> m.method in methods, pp_methods(sem, inputs, case, μ, ["cholesky"], xe, ye))
            sem_method(m) = m.method in ("full", "condensed")
            setups(m, Δt, order) = order == 1 ? (m.setup(Δt), nothing) :
                                   (m.setup(2Δt/3, 2), sem_method(m) ? nothing : m.setup(Δt, 2))
            for order in orders, Δt in dts, m in list
                isinf(Δt) && continue
                if sample == samples[1]       # untimed warm-up for the JIT
                    S, S1 = setups(m, Δt, order)
                    pp_march(m, S, "heated", case, μ, Δt, min(3, nsteps(Δt)), rtol, maxit; order, S1)
                end
                GC.gc()
                t0 = time_ns()
                S, S1 = setups(m, Δt, order)
                ts = (time_ns() - t0)/1e9
                u, times, iters, ok = pp_march(m, S, "heated", case, μ, Δt, nsteps(Δt), rtol, maxit; order, S1)
                e  = m.eval(u) .- ref
                l2, linf = norm(e)/norm(ref), maximum(abs, e)/maximum(abs, ref)
                println(io, join((nop, case, sample, maximum(αs)/minimum(αs), order, Δt, m.method, m.solver, l2, linf, ts,
                                  sum(times), nsteps(Δt), sum(iters)/nsteps(Δt), ok, S.ndof), ","))
                flush(io)
                @printf(" # %-8s s%-2d order %d Δt=%-7.0e %-10s rel. L2 error %.3e  setup %8.5f s  steps %9.5f s %s\n",
                        case, sample, order, Δt, m.method, l2, ts, sum(times), ok ? "" : "NOT CONVERGED")
            end
        end
    end
    println(" # Equal-error comparison written to ", fname)
end
