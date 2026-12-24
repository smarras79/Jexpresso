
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
