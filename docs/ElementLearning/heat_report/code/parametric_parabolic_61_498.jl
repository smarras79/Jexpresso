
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
