# =============================================================================
#  Chebyshev spectral (collocation) solver for the Laplace / Poisson equation
# =============================================================================
#
#  Solves the NON-PERIODIC problem
#
#       -∇²u(x,y) = f(x,y)   on a box [ax,bx] × [ay,by],
#        u = g(x,y)          on the boundary (Dirichlet),
#
#  with a global Chebyshev spectral method. The Fourier solver (fft_laplace.jl)
#  is the right tool for PERIODIC BCs (uniform grid); for NON-periodic BCs the
#  analogous spectral basis is Chebyshev, whose Chebyshev–Gauss–Lobatto (CGL)
#  nodes  x_j = cos(jπ/N)  cluster toward the boundaries (that clustering is what
#  defeats the Runge phenomenon and resolves boundary layers — see Kopriva).
#
#  Two methods are provided. (a) Fast-transform TAU solver, 2-D and 3-D,
#  homogeneous Dirichlet data: cheb_fast_poisson_solve_nd below, built on FFTW's
#  cosine transform. (b) Chebyshev COLLOCATION, 2-D, general Dirichlet data. The 1-D CGL differentiation matrix comes from
#  Jexpresso's existing infrastructure — Kopriva's `CGLDerivativeMatrix`
#  (src/kernel/infrastructure/Kopriva_functions.jl). The 2-D Laplacian on the
#  tensor grid is  ∇² = D²ₓ ⊗ I + I ⊗ D²ᵧ ; Dirichlet rows are replaced by the
#  identity, and the resulting linear system is solved directly. It is spectrally
#  accurate (exact to round-off for polynomial data; exponential convergence for
#  smooth data).
#
#  This is selected in problems/drivers.jl by :lcheb (alongside :lfft and the SEM
#  / element-learning solves). Discretization & geometry come from user_inputs.jl:
#       :cheb_N                      nodes per direction (or :cheb_Nx / :cheb_Ny)
#       :cheb_xmin,:cheb_xmax        x-extent of the box  (default [-1, 1])
#       :cheb_ymin,:cheb_ymax        y-extent of the box  (default [-1, 1])
#  and the problem supplies, in its user_source.jl:
#       user_cheb_rhs(x,y)     the right-hand side f               (REQUIRED)
#       user_cheb_bc(x,y)      the Dirichlet boundary value g      (optional; if
#                              absent, falls back to user_cheb_exact, else 0)
#       user_cheb_exact(x,y)   the exact solution u_ex             (optional;
#                              enables the automatic L∞-error verification)
# =============================================================================

using LinearAlgebra

# ── CGL nodes on the reference interval [-1,1]:  ξ_j = cos(jπ/N), j = 0…N ─────
# From Jexpresso's ChebyshevGaussLobattoNodesAndWeights! (basis_structs.jl), which
# orders the nodes from -1 to 1; here they run from 1 to -1.
function cheb_cgl_nodes(N::Int)
    cgl = St_cgl{Float64}(zeros(Float64, N+1), zeros(Float64, N+1))
    ChebyshevGaussLobattoNodesAndWeights!(cgl, N, CPU())
    return reverse(cgl.ξ)
end

# ── 1-D second-derivative collocation matrix on [a,b] ────────────────────────
# Built from Kopriva's CGL first-derivative matrix D (reference [-1,1]) squared,
# then scaled by (dξ/dx)² = (2/(b-a))² for the physical interval [a,b].
function cheb_second_derivative_matrix(ξ::AbstractVector, N::Int, a::Real, b::Real)
    D = CGLDerivativeMatrix(ξ, N)             # Kopriva infrastructure
    s = 2.0 / (b - a)
    return (s*s) .* (D * D)
end

# ── Core: 2-D Chebyshev-collocation solve of -∇²u = f, Dirichlet g ───────────
# Returns (x, y, U) with x (length Nx+1), y (length Ny+1) the physical CGL node
# coordinates and U[i,j] = u(x_i, y_j).
function cheb_poisson_solve_2d(Nx::Int, Ny::Int,
                               ax::Real, bx::Real, ay::Real, by::Real,
                               frhs, gbc)
    ξ = cheb_cgl_nodes(Nx);  η = cheb_cgl_nodes(Ny)
    D2x = cheb_second_derivative_matrix(ξ, Nx, ax, bx)
    D2y = cheb_second_derivative_matrix(η, Ny, ay, by)

    # physical node coordinates (ξ=+1 ↦ b, ξ=-1 ↦ a)
    x = ax .+ (bx - ax) .* (ξ .+ 1) ./ 2
    y = ay .+ (by - ay) .* (η .+ 1) ./ 2

    nx1 = Nx + 1;  ny1 = Ny + 1;  npts = nx1*ny1
    # 2-D Laplacian on the tensor grid, node order P = (i-1)*ny1 + j
    Lap = kron(D2x, Matrix(I, ny1, ny1)) .+ kron(Matrix(I, nx1, nx1), D2y)
    M   = -Lap
    rhs = zeros(npts)

    @inbounds for i = 1:nx1, j = 1:ny1
        p = (i-1)*ny1 + j
        if i == 1 || i == nx1 || j == 1 || j == ny1
            M[p, :] .= 0.0;  M[p, p] = 1.0       # Dirichlet row
            rhs[p]   = Float64(gbc(x[i], y[j]))
        else
            rhs[p]   = Float64(frhs(x[i], y[j]))
        end
    end

    u = M \ rhs
    U = Matrix(reshape(u, ny1, nx1)')            # U[i,j] = u(x_i, y_j)
    return x, y, U
end

# ── Fast-transform solver: Chebyshev tau with matrix diagonalization ─────────
# (Haidvogel & Zang, J. Comput. Phys. 30, 1979.) For homogeneous Dirichlet data
# on a box, in 2D or 3D, with N intervals per direction:
#   1. fast Chebyshev transform of f along every axis (FFTW's cosine transform,
#      O(N log N) per line)
#   2. tau equations for the modes 0 … N-2 of every axis; the two highest modes
#      are eliminated with the boundary conditions, which leaves the 1-D operator
#      T (N-1 × N-1). With T = P Λ P⁻¹ the system is diagonal:
#         Σ_d s_d λ_{i_d}  â_i = -ĝ_i,     s_d = (2/L_d)²
#   3. the eliminated modes from the boundary conditions, and the inverse fast
#      Chebyshev transform back to the nodes.
# The cost is O(N^{ND+1}) for the solve after an O(N³) setup, against O(N^{3 ND})
# for the dense collocation solve above.

# Second derivative in Chebyshev coefficient space, rows k = 0 … N-2, columns
# p = 0 … N:  a″_k = (1/c_k) Σ_{p=k+2, p+k even}^{N} p (p² - k²) a_p.
function cheb_tau_operator(N::Int)
    D2 = zeros(Float64, N-1, N+1)
    for k = 0:N-2, p = k+2:2:N
        D2[k+1, p+1] = p*(p^2 - k^2)/(k == 0 ? 2.0 : 1.0)
    end
    # u(±1) = 0  ⇔  Σ_{k even} a_k = 0 and Σ_{k odd} a_k = 0: the highest even
    # and the highest odd mode follow from the lower modes of the same parity.
    hi(q) = iseven(q) == iseven(N) ? N : N-1
    T = zeros(Float64, N-1, N-1)
    E = zeros(Float64, N+1, N-1)          # reduced modes -> all modes
    for q = 0:N-2
        E[q+1, q+1]     = 1.0
        E[hi(q)+1, q+1] = -1.0
        for k = 0:N-2
            T[k+1, q+1] = D2[k+1, q+1] - D2[k+1, hi(q)+1]
        end
    end
    return T, E
end

# Apply the matrix M along dimension d of the array A.
function cheb_apply_along(A::Array{Float64}, M::AbstractMatrix{Float64}, d::Int)
    nd   = ndims(A)
    perm = (d, setdiff(1:nd, d)...)
    Ap   = permutedims(A, perm)
    sz   = size(Ap)
    B    = M * reshape(Ap, sz[1], :)
    return permutedims(reshape(B, size(M, 1), sz[2:end]...), invperm(collect(perm)))
end

# Chebyshev transforms of the values at the CGL nodes cos(πj/N), in place, with a
# plan from fft_real_plan (FFTW.REDFT00 along every axis). FFTW's cosine transform is
#   Y_k = X_0 + (-1)^k X_N + 2 Σ_{j=1}^{N-1} X_j cos(πjk/N).
cheb_plan(N::Int, ND::Int) = fft_real_plan(ntuple(_ -> N+1, ND), ntuple(_ -> FFTW.REDFT00, ND))

# Scale the first and last entries along every axis by `ends`, the others by `mid`.
function cheb_scale!(A::Array{Float64,ND}, ends, mid) where {ND}
    @inbounds for I in CartesianIndices(A)
        s = 1.0
        for d = 1:ND
            s *= (I[d] == 1 || I[d] == size(A, d)) ? ends : mid
        end
        A[I] *= s
    end
    return A
end

function cheb_nodes_to_modes!(A::Array{Float64}, plan)
    N = size(A, 1) - 1
    plan*A
    return cheb_scale!(A, 0.5/N, 1.0/N)
end

function cheb_modes_to_nodes!(A::Array{Float64}, plan)
    cheb_scale!(A, 1.0, 0.5)
    plan*A
    return A
end

# One-off setup for N intervals per direction in ND dimensions.
function cheb_fast_setup(N::Int, ND::Int)
    N > 1 || error(" # cheb_fast_setup: N=$N must be at least 2")
    T, E = cheb_tau_operator(N)
    F    = eigen(T)
    maximum(abs, imag.(F.values)) <= 1e-8*maximum(abs, F.values) ||
        error(" # cheb_fast_setup: the tau operator has complex eigenvalues")
    P    = real.(F.vectors)
    return (; N, λ = real.(F.values), P, Pinv = inv(P), E, plan = cheb_plan(N, ND))
end

# Solve -∇²u = f, u = 0 on the walls. `Fn` holds f at the CGL nodes
# x_j = a + L (cos(π j/N) + 1)/2, j = 0 … N, of every axis (size (N+1)^ND);
# `Ls` are the box lengths. Returns u at the same nodes.
function cheb_fast_poisson_solve_nd(Fn::Array{Float64,ND}, Ls::NTuple{ND,Float64}, S) where {ND}
    N = S.N
    all(==(N + 1), size(Fn)) || error(" # cheb_fast_poisson_solve_nd: the grid must have N+1 nodes along every axis")
    # 1. nodal values -> Chebyshev coefficients
    A = cheb_nodes_to_modes!(copy(Fn), S.plan)
    # 2. tau equations in the eigenbasis of T
    G = -A[ntuple(_ -> 1:N-1, ND)...]
    for d = 1:ND
        G = cheb_apply_along(G, S.Pinv, d)
    end
    sc = ntuple(d -> (2.0/Ls[d])^2, ND)
    @inbounds for I in CartesianIndices(G)
        den = 0.0
        for d = 1:ND
            den += sc[d]*S.λ[I[d]]
        end
        G[I] /= den
    end
    for d = 1:ND
        G = cheb_apply_along(G, S.P, d)
    end
    # 3. eliminated modes, then coefficients -> nodal values
    for d = 1:ND
        G = cheb_apply_along(G, S.E, d)
    end
    return cheb_modes_to_nodes!(G, S.plan)
end

# ── STRUCTURED_GRID VTK writer (the CGL grid is non-uniform) ─────────────────
function write_cheb_vtk(path, x, y, U, Uex, Err)
    nx1 = length(x); ny1 = length(y)
    open(path, "w") do io
        println(io, "# vtk DataFile Version 3.0")
        println(io, "Jexpresso Chebyshev Laplace/Poisson solution")
        println(io, "ASCII")
        println(io, "DATASET STRUCTURED_GRID")
        println(io, "DIMENSIONS $ny1 $nx1 1")
        println(io, "POINTS $(nx1*ny1) double")
        @inbounds for i = 1:nx1, j = 1:ny1
            println(io, x[i], " ", y[j], " 0.0")
        end
        println(io, "POINT_DATA $(nx1*ny1)")
        println(io, "SCALARS u double 1")
        println(io, "LOOKUP_TABLE default")
        @inbounds for i = 1:nx1, j = 1:ny1
            println(io, U[i,j])
        end
        if Uex !== nothing
            println(io, "SCALARS u_exact double 1")
            println(io, "LOOKUP_TABLE default")
            @inbounds for i = 1:nx1, j = 1:ny1; println(io, Uex[i,j]); end
            println(io, "SCALARS error double 1")
            println(io, "LOOKUP_TABLE default")
            @inbounds for i = 1:nx1, j = 1:ny1; println(io, Err[i,j]); end
        end
    end
    return path
end

# ── Driver: Chebyshev collocation solve of the Laplace/Poisson equation ──────
# Same call signature as the other linear solvers so problems/drivers.jl can
# dispatch transparently.
function cheb_linsolve!(sem, params, qp, inputs, OUTPUT_DIR)

    if inputs[:backend] != CPU()
        error(" # cheb_linsolve!: the Chebyshev Laplace solver is CPU-only.")
    end
    isdefined(@__MODULE__, :user_cheb_rhs) ||
        error(" # cheb_linsolve!: define user_cheb_rhs(x,y) in the case's user_source.jl")

    has_exact = isdefined(@__MODULE__, :user_cheb_exact)
    # Dirichlet data: explicit user_cheb_bc, else the exact field, else 0.
    gbc = isdefined(@__MODULE__, :user_cheb_bc) ? user_cheb_bc :
          (has_exact ? user_cheb_exact : (x, y) -> 0.0)

    Nx = Int(get(inputs, :cheb_Nx, get(inputs, :cheb_N, 24)))
    Ny = Int(get(inputs, :cheb_Ny, get(inputs, :cheb_N, Nx)))
    ax = Float64(get(inputs, :cheb_xmin, -1.0)); bx = Float64(get(inputs, :cheb_xmax, 1.0))
    ay = Float64(get(inputs, :cheb_ymin, -1.0)); by = Float64(get(inputs, :cheb_ymax, 1.0))

    println(YELLOW_FG(string(" # Solve -∇²u = f by Chebyshev collocation (spectral): ",
                             Nx, "×", Ny, " CGL grid on [", ax, ",", bx, "]×[",
                             ay, ",", by, "] ..............")))

    x, y, U = jx_time_solve("Chebyshev collocation solve", () ->
                  cheb_poisson_solve_2d(Nx, Ny, ax, bx, ay, by, user_cheb_rhs, gbc))

    println(YELLOW_FG(string(" # Solve -∇²u = f by Chebyshev collocation ...................... DONE")))

    Uex = nothing; Err = nothing
    if has_exact
        Uex = [ Float64(user_cheb_exact(x[i], y[j])) for i = 1:Nx+1, j = 1:Ny+1 ]
        Err = U .- Uex
        linf  = maximum(abs, Err)
        ref   = maximum(abs, Uex)
        l2rel = sqrt(sum(abs2, Err) / sum(abs2, Uex))   # relative discrete L2
        relstr = ref > 0 ? string(" , relative L∞ = ", linf/ref) : ""
        println(GREEN_FG(string(" # MMS verification: Chebyshev solve vs exact  →  ‖e‖_∞ = ",
                                linf, relstr)))
        jx_record_solve_error(; linf = linf, l2rel = l2rel, npts = (Nx+1)*(Ny+1))
    end

    vtkpath = joinpath(OUTPUT_DIR, "cheb_laplace.vtk")
    write_cheb_vtk(vtkpath, x, y, U, Uex, Err)
    println(string(" # Chebyshev solution written to ", vtkpath))
    return U
end
