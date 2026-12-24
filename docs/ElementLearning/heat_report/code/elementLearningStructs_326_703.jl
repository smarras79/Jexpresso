# ╚══════════════════════════════════════════════════════════════════════════════╝
# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Exact static condensation, eqs. (1.4)-(1.9)                                 ║
# ║                                                                              ║
# ║  One implementation, used by the sampling branch of elementLearning_Axb!     ║
# ║  and by the static-condensation and parametric-parabolic benchmarks.         ║
# ║                                                                              ║
# ║  It is split into the part that depends on the matrix only                   ║
# ║  (el_condensation_setup) and the part repeated for every right-hand side     ║
# ║  (el_condensation_solve!), so that a time loop keeps the element             ║
# ║  factorisations, Tie and the skeleton factorisation or preconditioner.       ║
# ║                                                                              ║
# ║    (1.6a) Tie = A_oo⁻¹ A_ob          (1.6b) tie = A_oo⁻¹ f_o                 ║
# ║    (1.7a) B_bb ← B_bb - A_bo Tie     (1.7b) f̂_b ← f̂_b - A_bo tie            ║
# ║    (1.4)  u_∂O = B_∂O∂O⁻¹ (f̂_∂O - B_∂OΓ g_Γ)                                ║
# ║    (1.9)  u_o  = tie - Tie u_b                                               ║
# ║                                                                              ║
# ║  The kernel does not depend on the space dimension: it only sees nbdy        ║
# ║  boundary and nint interior nodes per element.                               ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
import Krylov
import AlgebraicMultigrid

#
# Linear solvers for the skeleton system (and for the full system of the
# benchmarks), split into the part that depends on the matrix only and the part
# repeated for every right-hand side.
#
#   "direct"    sparse factorisation chosen by factorize (what A \ b does)
#   "cholesky"  sparse Cholesky (CHOLMOD)
#   "jacobi"    CG of Krylov.jl preconditioned with the inverse matrix diagonal
#   "amg"       CG of Krylov.jl preconditioned with one smoothed-aggregation
#               V-cycle of AlgebraicMultigrid.jl
#
# el_solver_setup returns the factorisation or the preconditioner.
#
function el_solver_setup(solver::AbstractString, A::SparseMatrixCSC{Float64,Int})
    if solver == "direct"
        return factorize(A)
    elseif solver == "cholesky"
        return cholesky(Symmetric(A))
    elseif solver == "jacobi"
        return Diagonal(1.0 ./ Vector(diag(A)))
    elseif solver == "amg"
        # Smoothed aggregation with the settings of the condensation report:
        # constant candidate, symmetric strength (θ = 0), standard aggregation,
        # Jacobi prolongation smoothing (ω = 4/3), symmetric Gauss-Seidel
        # relaxation, pseudoinverse coarse solve, V-cycle, at most 15 levels,
        # coarse size 25.
        AMG = AlgebraicMultigrid
        ml  = AMG.smoothed_aggregation(A;
                                       strength     = AMG.SymmetricStrength(0.0),
                                       aggregate    = AMG.StandardAggregation(),
                                       smooth       = AMG.JacobiProlongation(4.0/3.0),
                                       presmoother  = AMG.GaussSeidel(),
                                       postsmoother = AMG.GaussSeidel(),
                                       max_levels   = 15,
                                       max_coarse   = 25,
                                       coarse_solver = AMG.Pinv)
        return AMG.aspreconditioner(ml, AMG.V())
    else
        error(" static condensation: solver \"$solver\" is not implemented (available: \"direct\", \"cholesky\", \"jacobi\", \"amg\")")
    end
end

#
# el_solver_apply solves A x = rhs with the object P returned by el_solver_setup.
# Returns (x, iterations, converged).
#
function el_solver_apply(solver::AbstractString, P, A::SparseMatrixCSC{Float64,Int}, rhs::Vector{Float64},
                         rtol::Float64, maxit::Int)
    (solver == "cholesky" || solver == "direct") && return P \ rhs, 0, true
    x, stats = Krylov.cg(A, rhs; M = P, ldiv = (solver == "amg"),
                         atol = 0.0, rtol = rtol, itmax = maxit)
    return x, Int(stats.niter), Bool(stats.solved)
end

#
# Element-local maps. For every element:
#   lconn[iel, l]  global node of local node l, boundary nodes of the element
#                  first and interior nodes last
#   perm[l, iel]   tensor index of local node l in the element matrices Le
#                  (I = m + (n-1)ngl in 2D, I = m + (n-1)ngl + (o-1)ngl^2 in 3D)
# In 2D the ordering is the one of mesh.conn; in 3D it is built from mesh.connijk.
#
function el_local_maps(mesh)

    ngl   = Int(mesh.ngl)
    nelem = Int(mesh.nelem)

    if mesh.SD isa NSD_3D
        nloc  = ngl^3
        nint  = (ngl - 2)^3
        nbdy  = nloc - nint
        lconn = zeros(Int, nelem, nloc)
        perm  = zeros(Int, nloc, nelem)
        for iel = 1:nelem
            lb = 0
            li = nbdy
            for o = 1:ngl, n = 1:ngl, m = 1:ngl
                I = m + (n - 1)*ngl + (o - 1)*ngl*ngl
                if 1 < m < ngl && 1 < n < ngl && 1 < o < ngl
                    li += 1; l = li
                else
                    lb += 1; l = lb
                end
                lconn[iel, l] = Int(mesh.connijk[iel, m, n, o])
                perm[l, iel]  = I
            end
        end
        return lconn, perm, nbdy, nint
    end

    nloc  = ngl^2
    nint  = (ngl - 2)^2
    nbdy  = nloc - nint
    lconn = Matrix{Int}(mesh.conn[1:nelem, 1:nloc])

    perm = zeros(Int, nloc, nelem)
    lut  = Dict{Int,Int}()
    for iel = 1:nelem
        empty!(lut)
        for n = 1:ngl, m = 1:ngl
            lut[Int(mesh.connijk[iel, m, n])] = m + (n - 1)*ngl
        end
        for l = 1:nloc
            perm[l, iel] = lut[lconn[iel, l]]
        end
        # the last nint local nodes must be the tensor-interior nodes
        for l = nbdy+1:nloc
            I = perm[l, iel]
            m = (I - 1) % ngl + 1
            n = (I - 1) ÷ ngl + 1
            (1 < m < ngl && 1 < n < ngl) ||
                error(" static condensation: mesh.conn is not ordered boundary-first/interior-last in element $iel")
        end
    end

    return lconn, perm, nbdy, nint
end

#
# Index data of the condensation: element connectivity (boundary nodes first),
# tensor permutation and the positions of the nodes in the skeleton ∂τ.
#
function el_condensation_maps(mesh)
    lconn, perm, nbdy, nint = el_local_maps(mesh)
    ∂τ   = Vector{Int}(mesh.∂τ)
    τpos = zeros(Int, Int(mesh.npoin))
    τpos[∂τ] = 1:length(∂τ)
    return (; tconn = Matrix{Int}(permutedims(lconn)), perm, nbdy, nint, τpos, nτ = length(∂τ),
            ∂O = Vector{Int}(mesh.∂O), Γ = Vector{Int}(mesh.Γ))
end

#
# Blocks of element iel from the element matrices Le (as built by
# build_laplace_matrix), in the local ordering: A_oo, A_ob and A_bb.
#
function el_blocks_from_element_matrices!(Aoo, Aob, Abb, Le, perm, iel::Int, nelem::Int, nbdy::Int, nint::Int)
    nloc = nbdy + nint
    @inbounds for j = 1:nbdy
        J = perm[j, iel]
        for i = 1:nbdy
            I = perm[i, iel]
            Abb[i, j] = Le[iel + nelem*((I - 1) + nloc*(J - 1))]
        end
        for i = 1:nint
            I = perm[nbdy + i, iel]
            Aob[i, j] = Le[iel + nelem*((I - 1) + nloc*(J - 1))]
        end
    end
    @inbounds for j = 1:nint
        J = perm[nbdy + j, iel]
        for i = 1:nint
            I = perm[nbdy + i, iel]
            Aoo[i, j] = Le[iel + nelem*((I - 1) + nloc*(J - 1))]
        end
    end
    return nothing
end

#
# Global skeleton matrix from the element Schur blocks, eq. (1.7a).
#
function el_assemble_skeleton(Se::Array{Float64,3}, tconn::Matrix{Int}, τpos::Vector{Int}, nτ::Int)
    nbdy, nelem = size(Se, 1), size(Se, 3)
    nnzmax = nbdy*nbdy*nelem
    Iv = Vector{Int}(undef, nnzmax)
    Jv = Vector{Int}(undef, nnzmax)
    Vv = Vector{Float64}(undef, nnzmax)
    k  = 0
    @inbounds for iel = 1:nelem
        for j = 1:nbdy
            jτ = τpos[tconn[j, iel]]
            for i = 1:nbdy
                val = Se[i, j, iel]
                if abs(val) > eps(Float64)
                    k += 1
                    Iv[k] = τpos[tconn[i, iel]]
                    Jv[k] = jτ
                    Vv[k] = val
                end
            end
        end
    end
    resize!(Iv, k); resize!(Jv, k); resize!(Vv, k)
    return sparse(Iv, Jv, Vv, nτ, nτ)
end

#
# Matrix-dependent part of the condensation.
#
#   blocks!(Aoo, Aob, Abo, Abb, iel)  fills the blocks of element iel. Abb is the
#       place of A_bb in the element Schur block; it is left at zero when the
#       assembled skeleton matrix is given in Abase instead. Abo is read only
#       when symmetric = false.
#   symmetric     A_oo is SPD and A_bo = A_obᵀ: Cholesky; otherwise LU.
#   inverse       store A_oo⁻¹ instead of the factor of A_oo. One matrix-vector
#                 product per solve instead of two triangular solves: worth it
#                 when many right-hand sides follow (time loops).
#   Abase         A[∂τ, ∂τ] when the blocks come from an assembled matrix.
#
# Returns the data used by el_condensation_solve! and the times of the stages.
#
function el_condensation_setup(blocks!, nelem::Int, maps, solver::AbstractString;
                               symmetric::Bool = true, inverse::Bool = false, Abase = nothing)

    nbdy, nint = maps.nbdy, maps.nint

    t0  = time_ns()
    Tie = zeros(Float64, nint, nbdy, nelem)                   # (1.6a)
    Tt  = symmetric ? Tie : zeros(Float64, nint, nbdy, nelem) # (A_bo A_oo⁻¹)ᵀ, for (1.7b)
    Foo = zeros(Float64, nint, nint, nelem)                   # factor of A_oo, or A_oo⁻¹
    ipv = symmetric ? zeros(Int, 0, 0) : zeros(Int, nint, nelem)
    Se  = zeros(Float64, nbdy, nbdy, nelem)                   # A_bb - A_bo Tie
    Aob = zeros(Float64, nint, nbdy)
    Abo = zeros(Float64, nbdy, symmetric ? 0 : nint)
    _el_condense_elements!(blocks!, Tie, Tt, Foo, ipv, Se, Aob, Abo, symmetric, inverse)
    t_condensation = (time_ns() - t0)/1e9

    t0 = time_ns()
    B  = el_assemble_skeleton(Se, maps.tconn, maps.τpos, maps.nτ)
    Abase === nothing || (B = Abase + B)
    t_assembly = (time_ns() - t0)/1e9

    t0  = time_ns()
    iO  = _el_index_range(maps.τpos[maps.∂O])
    iΓ  = _el_index_range(maps.τpos[maps.Γ])
    BOO = B[iO, iO]
    BOΓ = B[iO, iΓ]
    t_preparation = (time_ns() - t0)/1e9

    t0 = time_ns()
    P  = el_solver_setup(solver, BOO)
    t_setup = (time_ns() - t0)/1e9

    return (; Tie, Tt, Foo, ipv, symmetric, inverse, tconn = maps.tconn, nbdy, nint, ∂O = maps.∂O, Γ = maps.Γ,
            A = BOO, BOΓ, P, solver, ndof = length(maps.∂O), nnzA = nnz(BOO),
            t_condensation, t_assembly, t_preparation, t_setup)
end

# a range when the indices are consecutive (cheaper sparse indexing)
function _el_index_range(v::Vector{Int})
    (isempty(v) || all(i -> v[i] == v[1] + i - 1, eachindex(v))) || return v
    return isempty(v) ? (1:0) : (v[1]:v[end])
end

function _el_condense_elements!(blocks!::F, Tie::Array{Float64,3}, Tt::Array{Float64,3}, Foo::Array{Float64,3},
                                ipv::Matrix{Int}, Se::Array{Float64,3}, Aob::Matrix{Float64}, Abo::Matrix{Float64},
                                symmetric::Bool, inverse::Bool) where {F}
    nelem = size(Tie, 3)
    @inbounds for iel = 1:nelem
        Aoo = @view Foo[:, :, iel]
        Te  = @view Tie[:, :, iel]
        Sb  = @view Se[:, :, iel]
        blocks!(Aoo, Aob, Abo, Sb, iel)
        copyto!(Te, Aob)
        if symmetric
            C = cholesky!(Symmetric(Aoo))
            ldiv!(C, Te)                                   # (1.6a)
            mul!(Sb, transpose(Aob), Te, -1.0, 1.0)        # A_bb - A_bo Tie
            inverse && LinearAlgebra.inv!(C)
        else
            L = lu!(Aoo)
            ldiv!(L, Te)                                   # (1.6a)
            mul!(Sb, Abo, Te, -1.0, 1.0)                   # A_bb - A_bo Tie
            Tte = @view Tt[:, :, iel]
            copyto!(Tte, transpose(Abo))
            ldiv!(transpose(L), Tte)                       # (A_bo A_oo⁻¹)ᵀ
            if inverse
                LinearAlgebra.inv!(L)
            else
                ipv[:, iel] .= L.ipiv
            end
        end
    end
    return nothing
end

# x ← A_oo⁻¹ x for element iel
function _el_interior_solve!(x::Vector{Float64}, y::Vector{Float64}, C, iel::Int)
    Foo = @view C.Foo[:, :, iel]
    if C.inverse
        mul!(y, Foo, x)
        copyto!(x, y)
    elseif C.symmetric
        ldiv!(transpose(UpperTriangular(Foo)), x)      # A_oo = UᵀU
        ldiv!(UpperTriangular(Foo), x)
    else
        ldiv!(LU(Foo, @view(C.ipv[:, iel]), 0), x)
    end
    return x
end

#
# Right-hand-side part of the condensation. b is the load vector on all nodes
# (its entries on Γ are not used), gΓ the Dirichlet values on Γ (nothing: zero).
# Writes the solution on all nodes into u. Returns
# (iterations, converged, times of the stages, skeleton solution, skeleton rhs).
#
function el_condensation_solve!(u, C, b, gΓ, rtol::Float64, maxit::Int)
    return _el_condensation_solve!(u, C, C.Tie, C.Tt, C.tconn, C.nbdy, C.nint, C.∂O, C.Γ, C.A, C.P, C.solver,
                                   b, gΓ, rtol, maxit)
end

function _el_condensation_solve!(u, C, Tie::Array{Float64,3}, Tt::Array{Float64,3}, tconn::Matrix{Int},
                                 nbdy::Int, nint::Int, ∂O::Vector{Int}, Γ::Vector{Int}, A, P, solver,
                                 b, gΓ, rtol::Float64, maxit::Int)
    nelem = size(Tie, 3)
    bo = zeros(Float64, nint); uo = zeros(Float64, nint)
    vb = zeros(Float64, nbdy)

    # f̂_b = f_b - A_bo A_oo⁻¹ f_o, eqs. (1.6b) and (1.7b), and eq. (1.4)
    t0 = time_ns()
    f̂ = Vector{Float64}(undef, length(b))
    copyto!(f̂, b)
    @inbounds for iel = 1:nelem
        for i = 1:nint
            bo[i] = b[tconn[nbdy + i, iel]]
        end
        mul!(vb, transpose(@view(Tt[:, :, iel])), bo)
        for j = 1:nbdy
            f̂[tconn[j, iel]] -= vb[j]
        end
    end
    rhs = f̂[∂O]
    gΓ === nothing || (rhs .-= C.BOΓ*gΓ)
    t_preparation = (time_ns() - t0)/1e9

    t0 = time_ns()
    x, iters, ok = el_solver_apply(solver, P, A, rhs, rtol, maxit)
    t_solve = (time_ns() - t0)/1e9

    # u_o = A_oo⁻¹ f_o - Tie u_b, eq. (1.9)
    t0 = time_ns()
    @inbounds for i in eachindex(∂O)
        u[∂O[i]] = x[i]
    end
    @inbounds for i in eachindex(Γ)
        u[Γ[i]] = gΓ === nothing ? 0.0 : gΓ[i]
    end
    @inbounds for iel = 1:nelem
        for i = 1:nint
            bo[i] = b[tconn[nbdy + i, iel]]
        end
        for j = 1:nbdy
            vb[j] = u[tconn[j, iel]]
        end
        _el_interior_solve!(bo, uo, C, iel)
        mul!(bo, @view(Tie[:, :, iel]), vb, -1.0, 1.0)
        for i = 1:nint
            u[tconn[nbdy + i, iel]] = bo[i]
        end
    end
    t_recovery = (time_ns() - t0)/1e9

    return (; iters, ok, t_preparation, t_solve, t_recovery, x, rhs)
end
