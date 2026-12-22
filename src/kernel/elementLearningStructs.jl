#include("../../EL_Jexpresso/NN_RFRC.jl")
using SparseArrays
using JLD2
using ONNXRunTime
using Profile, PProf   # PProf gives a flame graph in the browser

# =============================================================================
#  DIAGNOSTIC — call this before allocating to verify sizes
# =============================================================================
function diagnose_elemLearning(nelem, ngl, length∂O, length∂τ, lengthΓ, T; Nsamp=1)
    elnbdypoints = 4*(ngl-2) + 4
    nvo          = (ngl-2)^2
    k            = ngl - 1
    bytes        = sizeof(T)
    MB(dims)     = prod(Int64.(dims)) * bytes / 1024^2

    println("\n========== ElemLearning allocation diagnostic ==========")
    println("  nelem=$(nelem)  ngl=$(ngl)  nvo=$(nvo)  elnbdypoints=$(elnbdypoints)")
    println("  length∂O=$(length∂O)  length∂τ=$(length∂τ)  lengthΓ=$(lengthΓ)\n")

    println("  --- STRUCT (persistent) ---")
    struct_arrays = [
        ("Avovo/AIoIo ×2",   (nvo, nvo,          nelem), 2),
        ("Avovb/Avo∂τ/AIo∂τ",(nvo, elnbdypoints, nelem), 3),
        ("Avo∂O/AIo∂O",      (nvo, elnbdypoints, nelem), 2),
        ("A∂Ovo/A∂OIo",      (elnbdypoints, nvo, nelem), 2),
        ("T1",               (elnbdypoints, elnbdypoints), 1),
        ("T2/Tie",           (nvo, elnbdypoints),          2),
        ("input_tensor",     ((k+1)^2, Nsamp),             1),
        ("output_tensor",    (4*k*(k-1)^2, Nsamp),         1),
    ]
    struct_total = 0.0
    for (name, dims, count) in struct_arrays
        m = MB(dims) * count
        struct_total += m
        @printf("  %-28s  %s ×%d  →  %8.1f MB\n", name, string(dims), count, m)
    end
    @printf("  %-28s  %8.1f MB\n", "STRUCT TOTAL", struct_total)

    println("\n  --- LOCAL (sparse, per call) ---")
    nnz = nelem * elnbdypoints^2
    local_arrays = [
        ("A∂τ∂τ / B∂τ∂τ (sparse)",   nnz, 2),
        ("A∂O∂τ / B∂O∂τ (sparse)",   nnz, 2),
        ("B∂O∂O (sparse)",            nnz, 1),
        ("B∂O∂Γ (dense)",             (length∂O, lengthΓ), 1),
    ]
    local_total = 0.0
    for (name, dims, count) in local_arrays
        m = (isa(dims, Int) ? dims * bytes / 1024^2 : MB(dims)) * count
        local_total += m
        @printf("  %-28s  NNZ≤%s ×%d  →  %8.1f MB\n",
                name, isa(dims,Int) ? string(dims) : string(dims), count, m)
    end
    @printf("  %-28s  %8.1f MB\n", "LOCAL TOTAL", local_total)

    println("\n  --- WHAT WOULD HAVE CRASHED (dense) ---")
    crash_arrays = [
        ("A∂τ∂τ dense",  (length∂τ, length∂τ)),
        ("B∂τ∂τ dense",  (length∂τ, length∂τ)),
        ("A∂O∂τ dense",  (length∂O, length∂τ)),
        ("B∂O∂τ dense",  (length∂O, length∂τ)),
        ("B∂O∂O dense",  (length∂O, length∂O)),
    ]
    for (name, dims) in crash_arrays
        @printf("  %-28s  %s  →  %8.1f MB  ◄◄◄\n", name, string(dims), MB(dims))
    end
    println("========================================================\n")
end

# =============================================================================
#  St_elemLearning — struct holds ONLY per-element blocks and ML tensors.
# =============================================================================
Base.@kwdef mutable struct St_elemLearning{T <: AbstractFloat,
                                           dims0,
                                           dims_vovo,
                                           dims_∂Ovo,
                                           dims_vovb,
                                           dims_T2,
                                           dims_T1,
                                           dimsML1,
                                           dimsML2,
                                           lELSample,
                                           backend}

    # ── Per-element: interior × interior  (nvo × nvo × nelem) ────────────────
    Avovo   = KernelAbstractions.zeros(backend, T, dims_vovo)
    AIoIo   = KernelAbstractions.zeros(backend, T, dims_vovo)

    # ── Per-element: interior × local-boundary  (nvo × elnbdy × nelem) ───────
    Avovb   = KernelAbstractions.zeros(backend, T, dims_vovb)
    Avo∂O   = KernelAbstractions.zeros(backend, T, dims_vovb)
    Avo∂τ   = KernelAbstractions.zeros(backend, T, dims_vovb)
    AIo∂τ   = KernelAbstractions.zeros(backend, T, dims_vovb)
    AIo∂O   = KernelAbstractions.zeros(backend, T, dims_vovb)

    # ── Per-element: local-boundary × interior  (elnbdy × nvo × nelem) ───────
    A∂Ovo   = KernelAbstractions.zeros(backend, T, dims_∂Ovo)
    A∂OIo   = KernelAbstractions.zeros(backend, T, dims_∂Ovo)

    # ── Local temporaries ─────────────────────────────────────────────────────
    T1      = KernelAbstractions.zeros(backend, T, dims_T1)
    T2      = KernelAbstractions.zeros(backend, T, dims_T2)
    Tie     = KernelAbstractions.zeros(backend, T, dims_T2)

    lEL_Sample = lELSample

    # ── ML tensors ────────────────────────────────────────────────────────────
    input_tensor  = KernelAbstractions.zeros(backend, T, dimsML1)
    output_tensor = KernelAbstractions.zeros(backend, T, dimsML2)
end


# =============================================================================
#  allocate_elemLearning
# =============================================================================
function allocate_elemLearning(nelem, ngl, length∂O, length∂τ, lengthΓ,
                               T, backend;
                               Nsamp=1, lEL_Sample=false)
    elnbdypoints = 4*(ngl-2) + 4
    nvo          = (ngl-2)^2
    k            = ngl - 1

    dims_vovo  = (nvo,          nvo,          nelem)
    dims_vovb  = (nvo,          elnbdypoints, nelem)
    dims_∂Ovo  = (elnbdypoints, nvo,          nelem)
    dims_T1    = (elnbdypoints, elnbdypoints)
    dims_T2    = (nvo,          elnbdypoints)
    dimsML1    = ((k+1)^2,        Nsamp)
    dimsML2    = (4*k*(k-1)^2,    Nsamp)
    dims0      = (nelem, 2)

    return St_elemLearning{T,
                           dims0,
                           dims_vovo,
                           dims_∂Ovo,
                           dims_vovb,
                           dims_T2,
                           dims_T1,
                           dimsML1,
                           dimsML2,
                           lEL_Sample,
                           backend}()
end


# =============================================================================
#  EL_InferBuffers — pre-allocated working arrays for inference
# =============================================================================
struct EL_InferBuffers
    # ── ONNX staging (row-major: samples × features) ─────────────────────────
    avisc_f32    :: Matrix{Float32}    # (1,          nfeatures)  — Case A shared
    avisc_batch  :: Matrix{Float32}    # (nelem,      nfeatures)  — Case B per-element

    # ── JLD2/RFRC staging (column-major: features × samples) ─────────────────
    avisc_f32_T  :: Matrix{Float32}    # (nfeatures,  nelem)      — transposed for NNRFRC
    ŷ_f32_batch  :: Matrix{Float32}    # (nout,       nelem)      — JLD2 output buffer

    # ── Shared staging ────────────────────────────────────────────────────────
    ŷ_f64_buf    :: Vector{Float64}    # (nout,)                  — per-element cast buffer

    # ── Element assembly ──────────────────────────────────────────────────────
    Tie_nn_all   :: Array{Float64, 3}  # (nelintpoints, elnbdypoints, nelem)
    conn_∂τ_idx  :: Vector{Int}        # (elnbdypoints,)
    M            :: Matrix{Float64}    # (elnbdypoints, elnbdypoints)
    B_∂τ∂τ       :: SparseMatrixCSC{Float64, Int32}

    # ── Index maps ────────────────────────────────────────────────────────────
    ∂O_in_∂τ     :: Vector{Int}
    Γ_in_∂τ      :: Vector{Int}

    # ── Gather / recovery ─────────────────────────────────────────────────────
    uvb_nn       :: Matrix{Float64}    # (nelem, elnbdypoints)
    uvo_nn       :: Vector{Float64}    # (nelintpoints,)
end

"""
    EL_InferBuffers(mesh, A_∂τ∂τ, nfeatures, nelintpoints, elnbdypoints)

Allocate all working arrays for `elementLearning_infer!` once.
"""
function EL_InferBuffers(mesh, A_∂τ∂τ::SparseMatrixCSC,
                         nfeatures::Int, nelintpoints::Int, elnbdypoints::Int)
    nout = nelintpoints * elnbdypoints
    return EL_InferBuffers(
        # ONNX staging
        Matrix{Float32}(undef, 1,          nfeatures),
        Matrix{Float32}(undef, mesh.nelem, nfeatures),
        # JLD2/RFRC staging
        Matrix{Float32}(undef, nfeatures,  mesh.nelem),
        Matrix{Float32}(undef, nout,       mesh.nelem),
        # Shared staging
        Vector{Float64}(undef, nout),
        # Element assembly
        Array{Float64, 3}(undef, nelintpoints, elnbdypoints, mesh.nelem),
        Vector{Int}(undef, elnbdypoints),
        Matrix{Float64}(undef, elnbdypoints, elnbdypoints),
        copy(A_∂τ∂τ),
        # Index maps
        Vector{Int}(undef, mesh.length∂O),
        Vector{Int}(undef, mesh.lengthΓ),
        # Gather / recovery
        Matrix{Float64}(undef, mesh.nelem, elnbdypoints),
        Vector{Float64}(undef, nelintpoints),
    )
end


# =============================================================================
#  EL_WorkBuffers — all scratch arrays + model session
# =============================================================================
struct EL_WorkBuffers
    # Section 2 scratch
    conn_∂O_idx  :: Vector{Int}
    conn_∂τ_idx  :: Vector{Int}

    # Sampling block scratch
    ΔB           :: SparseMatrixCSC{Float64, Int32}
    invAvovo_buf :: Matrix{Float64}
    BC_local     :: Matrix{Float64}
    ∂O_in_∂τ     :: Vector{Int}
    Γ_in_∂τ      :: Vector{Int}
    u∂O          :: Vector{Float64}

    # Recovery block scratch
    AIoΓ_ie      :: Matrix{Float64}
    AIou∂O_ie    :: Vector{Float64}
    AIoΓg_ie     :: Vector{Float64}
    rhs_ie       :: Vector{Float64}
    uvo_ie       :: Vector{Float64}
    invAIoIo_buf :: Matrix{Float64}

    # Inference buffers
    infer        :: EL_InferBuffers

    # ── Model (ONNX or JLD2) ─────────────────────────────────────────────────
    model                              # ONNXRunTime.InferenceSession OR NNRFRC.RFRC
    model_type   :: Symbol             # :ONNX or :JLD2
    input_name   :: String             # ONNX input tensor name   (empty for JLD2)
    output_name  :: String             # ONNX output tensor name  (empty for JLD2)
end

"""
    EL_WorkBuffers(mesh, A, A_∂τ∂τ, nfeatures, nelintpoints, elnbdypoints, NNfile)

Allocate every working array for `elementLearning_Axb!` once at setup.
Loads the model from `NNfile` — supports both `.onnx` and `.jld2` extensions.
"""
function EL_WorkBuffers(mesh, A::SparseMatrixCSC, A_∂τ∂τ::SparseMatrixCSC,
                        nfeatures::Int, nelintpoints::Int, elnbdypoints::Int,
                        NNfile::String)
    T = eltype(A)

    local model
    local m_type    = :NONE
    local m_inname  = ""
    local m_outname = ""

    if !isfile(NNfile)
        error("Model file not found: $NNfile")
    end

    ext = lowercase(splitext(NNfile)[2])

    if ext == ".onnx"
        # ── ONNX: load session, cache tensor names ────────────────────────────
        ENV["OMP_NUM_THREADS"]      = "1"
        ENV["ORT_NUM_THREADS"]      = "1"
        ENV["OPENBLAS_NUM_THREADS"] = "1"

        model      = ONNXRunTime.load_inference(NNfile)
        m_type     = :ONNX
        m_inname   = first(model.input_names)
        m_outname  = first(model.output_names)

    elseif ext == ".jld2"
        # ── JLD2: load and reconstruct into the local NNRFRC.RFRC type ────────
        raw = jldopen(NNfile, "r") do file; file["model"]; end
        if raw isa NNRFRC.RFRC
            model = raw
        else
            # JLD2 returns ReconstructedMutable when module path differs;
            # rebuild field-by-field matching the RFRC struct definition:
            #   struct RFRC{T}
            #       W_in, W_res, W_out, b_out, ridge_alpha, activation
            #   end
            model = NNRFRC.RFRC{Float32}(
                Matrix{Float32}(raw.W_in),       # 1st: W_in
                Matrix{Float32}(raw.W_res),      # 2nd: W_res
                Matrix{Float32}(raw.W_out),      # 3rd: W_out
                Vector{Float32}(raw.b_out),      # 4th: b_out
                Float32(raw.ridge_alpha),         # 5th: ridge_alpha
                raw.activation                    # 6th: activation (Function)
            )
        end
        m_type = :JLD2

    else
        error("Unsupported model extension: \"$ext\" — use .onnx or .jld2")
    end

    return EL_WorkBuffers(
        zeros(Int, elnbdypoints),                                   # conn_∂O_idx
        zeros(Int, elnbdypoints),                                   # conn_∂τ_idx
        spzeros(T, mesh.length∂O, mesh.length∂τ),                   # ΔB
        Matrix{T}(undef, nelintpoints, nelintpoints),               # invAvovo_buf
        Matrix{T}(undef, nelintpoints, elnbdypoints),               # BC_local
        Vector{Int}(undef, mesh.length∂O),                          # ∂O_in_∂τ
        Vector{Int}(undef, mesh.lengthΓ),                           # Γ_in_∂τ
        Vector{T}(undef, mesh.length∂O),                            # u∂O
        Matrix{T}(undef, nelintpoints, mesh.lengthΓ),               # AIoΓ_ie
        Vector{T}(undef, nelintpoints),                             # AIou∂O_ie
        Vector{T}(undef, nelintpoints),                             # AIoΓg_ie
        Vector{T}(undef, nelintpoints),                             # rhs_ie
        Vector{T}(undef, nelintpoints),                             # uvo_ie
        Matrix{T}(undef, nelintpoints, nelintpoints),               # invAIoIo_buf
        EL_InferBuffers(mesh, A_∂τ∂τ, nfeatures,
                        nelintpoints, elnbdypoints),                # infer
        model, m_type, m_inname, m_outname,
    )
end


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Main function                                                              ║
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

#
# elementLearning_Axb!
#
# `ubdy` is the global right-hand side as left by apply_boundary_conditions_lin_solve!:
# the Dirichlet values g on the nodes of Γ and the load f (mass matrix times
# source) on all other nodes. The sampling branch solves the problem exactly by
# static condensation, with the source, through el_condensation_setup and
# el_condensation_solve!.
#
function elementLearning_Axb!(u, uaux, mesh::St_mesh,
                              A::SparseMatrixCSC,
                              ubdy, EL,
                              avisc,
                              bufferin, bufferout,
                              BOΓg, gΓ,
                              wbuf::EL_WorkBuffers;
                              isamp=1,
                              total_cols_writtenin=0,
                              total_cols_writtenout=0)

    mesh.lengthO  = mesh.length∂O + mesh.lengthIo
    nelintpoints  = (mesh.ngl - 2)^2
    nelpoints     = size(mesh.conn, 2)
    elnbdypoints  = nelpoints - nelintpoints

    # ── DOF → position lookup tables ─────────────────────────────────────────
    ∂O_pos = Dict{Int,Int}(mesh.∂O[i] => i for i in 1:mesh.length∂O)
    ∂τ_pos = Dict{Int,Int}(mesh.∂τ[j] => j for j in 1:mesh.length∂τ)

    # =========================================================================
    # SECTION 1: Sparse skeleton submatrices
    # =========================================================================
    A_∂τ∂τ = A[mesh.∂τ, mesh.∂τ]
    A_∂O∂τ = A[mesh.∂O, mesh.∂τ]

    # =========================================================================
    # SECTION 2: Fill per-element 3D blocks from A
    # =========================================================================
    nelem = mesh.nelem
    @inbounds for iel = 1:nelem
        for j = 1:elnbdypoints
            gnode                  = mesh.conn[iel, j]
            wbuf.conn_∂O_idx[j]   = get(∂O_pos, gnode, 0)
            wbuf.conn_∂τ_idx[j]   = get(∂τ_pos, gnode, 0)
        end

        ii = 1
        for i = elnbdypoints+1:nelpoints
            ipo = mesh.conn[iel, i]
            for j = 1:elnbdypoints
                gj  = mesh.conn[iel, j]
                val = A[ipo, gj]
                EL.Avovb[ii, j, iel] = val
                EL.Avo∂τ[ii, j, iel] = val
                EL.AIo∂τ[ii, j, iel] = val
                if wbuf.conn_∂O_idx[j] != 0
                    EL.Avo∂O[ii, j, iel] = val
                    EL.AIo∂O[ii, j, iel] = val
                    val3 = A[gj, ipo]
                    EL.A∂Ovo[j, ii, iel] = val3
                    EL.A∂OIo[j, ii, iel] = val3
                end
            end
            jj = 1
            for j = elnbdypoints+1:nelpoints
                val = A[ipo, mesh.conn[iel, j]]
                EL.Avovo[ii, jj, iel] = val
                EL.AIoIo[ii, jj, iel] = val
                jj += 1
            end
            ii += 1
        end
    end

    # =========================================================================
    # SECTION 3: Gather Dirichlet data
    # =========================================================================
    lengthΓ = mesh.lengthΓ
    @inbounds for iΓ = 1:lengthΓ
        gΓ[iΓ] = ubdy[mesh.Γ[iΓ], 1]
    end

    if EL.lEL_Sample

        # ── Exact static condensation, with the load in ubdy ──────────────────
        # Blocks from the arrays filled above (general matrix: LU of A_oo); the
        # skeleton matrix is A[∂τ, ∂τ] minus the element Schur corrections.
        maps = el_condensation_maps(mesh)
        C = el_condensation_setup(nelem, maps, "direct"; symmetric = false, Abase = A_∂τ∂τ) do Aoo, Aob, Abo, Abb, iel
            copyto!(Aoo, @view(EL.Avovo[:, :, iel]))
            copyto!(Aob, @view(EL.Avovb[:, :, iel]))
            copyto!(Abo, @view(EL.A∂Ovo[:, :, iel]))
        end
        r = el_condensation_solve!(u, C, ubdy, gΓ, 1.0e-12, 3000)
        wbuf.u∂O .= r.x

        # ── ML tensor recording ───────────────────────────────────────────────
        EL.input_tensor[:, isamp] .= vec(avisc)
        let iel = 1
            copyto!(wbuf.invAvovo_buf, @view(EL.Avovo[:, :, iel]))
            invAvovo = inv(wbuf.invAvovo_buf)
            LinearAlgebra.mul!(EL.Tie,  invAvovo, @view(EL.Avovb[:, :, iel]), -1.0, 0.0)
            LinearAlgebra.mul!(EL.T1,   transpose(@view(EL.Avovb[:, :, iel])), EL.Tie, -1.0, 0.0)
            EL.output_tensor[:, isamp] .= -vec(EL.Tie)
        end
        write_MLtensor!(bufferin,  EL.input_tensor[:,  isamp])
        write_MLtensor!(bufferout, EL.output_tensor[:, isamp])
        
    else
        # ── Inference ─────────────────────────────────────────────────────────
        println(YELLOW_FG(string(" # --- INFERENCE — solution stored in u ..........")))
        elementLearning_infer!(u, mesh,
                               wbuf.model, wbuf.model_type,
                               wbuf.input_name, wbuf.output_name,
                               avisc, EL, A_∂τ∂τ, ∂τ_pos, gΓ, wbuf.infer,
                               nelintpoints, elnbdypoints)

        # PERF: ad-hoc @btime instrumentation removed. The line below was a
        # *duplicate* call of elementLearning_infer! for timing during
        # development; it forced `using BenchmarkTools` at the top of
        # src/Jexpresso.jl just so the @btime macro could be expanded at
        # module load. BenchmarkTools adds ~50 MB to the per-rank load
        # baseline. The real inference call above is unchanged.
        # @btime elementLearning_infer!($u, $mesh,
        #                               $wbuf.model, $wbuf.model_type,
        #                               $wbuf.input_name, $wbuf.output_name,
        #                               $avisc, $EL, $A_∂τ∂τ, $∂τ_pos, $gΓ, $wbuf.infer,
        #                               $nelintpoints, $elnbdypoints)
        println(YELLOW_FG(string(" # --- INFERENCE — solution stored in u .......... DONE")))
    end

    return nothing
end


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  Inference engine — supports both ONNX and JLD2/RFRC models                ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

"""
    elementLearning_infer!(u, mesh, model, model_type, input_name, output_name,
                           avisc, EL, A_∂τ∂τ, ∂τ_pos, gΓ, buf,
                           nelintpoints, elnbdypoints)

Element-learning inference step.  Dispatches on `model_type`:
  - `:ONNX` — calls the ONNXRunTime InferenceSession
  - `:JLD2`  — calls NNRFRC native Julia model

# Arguments
- `u`             : global solution vector/matrix — written in place
- `mesh`          : mesh struct
- `model`         : ONNXRunTime.InferenceSession  OR  NNRFRC.RFRC model
- `model_type`    : `:ONNX` or `:JLD2`
- `input_name`    : ONNX input tensor name   (unused for JLD2)
- `output_name`   : ONNX output tensor name  (unused for JLD2)
- `avisc`         : NN input features — (1, nfeatures) shared OR (nelem, nfeatures)
- `EL`            : element-learning struct (.Avovb[:,:,iel])
- `A_∂τ∂τ`        : sparse skeleton submatrix of A (read-only)
- `∂τ_pos`        : Dict mapping global node → index in ∂τ numbering
- `gΓ`            : Dirichlet values on Γ
- `buf`           : EL_InferBuffers — all pre-allocated working arrays
- `nelintpoints`  : number of interior points per element
- `elnbdypoints`  : number of boundary nodes per element
"""
function elementLearning_infer!(
    u            :: AbstractMatrix{Float64},
    mesh,
    model,
    model_type   :: Symbol,
    input_name   :: String,
    output_name  :: String,
    avisc        :: Matrix{Float64},
    EL,
    A_∂τ∂τ       :: SparseMatrixCSC,
    ∂τ_pos       :: Dict,
    gΓ           :: Vector{Float64},
    buf          :: EL_InferBuffers,
    nelintpoints :: Int,
    elnbdypoints :: Int,
)
    nfeatures    = size(avisc, 2)
    nout         = nelintpoints * elnbdypoints
    nelem        = mesh.nelem
    nelem_avisc  = size(avisc, 1)   # 1 → shared input; nelem → per-element

    # ── Reset B_∂τ∂τ to the skeleton matrix ───────────────────────────────────
    copyto!(buf.B_∂τ∂τ, A_∂τ∂τ)

    # ══════════════════════════════════════════════════════════════════════════
    # INFERENCE — dispatch on model_type
    # ══════════════════════════════════════════════════════════════════════════

    if model_type == :ONNX
        _infer_onnx!(buf, model, input_name, output_name,
                     avisc, nfeatures, nout, nelem, nelem_avisc,
                     nelintpoints, elnbdypoints)

    elseif model_type == :JLD2
        _infer_jld2!(buf, model,
                     avisc, nfeatures, nout, nelem, nelem_avisc,
                     nelintpoints, elnbdypoints)
    else
        error("Unknown model_type: $model_type — expected :ONNX or :JLD2")
    end

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 4 — Assemble B_∂τ∂τ (Schur complement)
    # ══════════════════════════════════════════════════════════════════════════
    @inbounds for iel = 1:nelem
        for j = 1:elnbdypoints
            buf.conn_∂τ_idx[j] = get(∂τ_pos, mesh.conn[iel, j], 0)
        end
        LinearAlgebra.mul!(buf.M,
                           transpose(@view(EL.Avovb[:, :, iel])),
                           @view(buf.Tie_nn_all[:, :, iel]))
        for i = 1:elnbdypoints
            i_prime = buf.conn_∂τ_idx[i];  i_prime == 0 && continue
            for j = 1:elnbdypoints
                j_prime = buf.conn_∂τ_idx[j];  j_prime == 0 && continue
                buf.B_∂τ∂τ[i_prime, j_prime] -= buf.M[i, j]
            end
        end
    end

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 5 — Build ∂O and Γ index maps in-place
    # ══════════════════════════════════════════════════════════════════════════
    @inbounds for i  = 1:mesh.length∂O
        buf.∂O_in_∂τ[i]  = ∂τ_pos[mesh.∂O[i]]
    end
    @inbounds for iΓ = 1:mesh.lengthΓ
        buf.Γ_in_∂τ[iΓ]  = ∂τ_pos[mesh.Γ[iΓ]]
    end

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 6 — Extract sparse submatrices and solve
    # ══════════════════════════════════════════════════════════════════════════
    B_∂O∂O  = buf.B_∂τ∂τ[buf.∂O_in_∂τ, buf.∂O_in_∂τ]
    B_∂O∂Γ  = buf.B_∂τ∂τ[buf.∂O_in_∂τ, buf.Γ_in_∂τ]

    BOΓg_nn = B_∂O∂Γ * gΓ
    u∂O_nn  = -(B_∂O∂O \ BOΓg_nn)

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 7 — Scatter solution into u
    # ══════════════════════════════════════════════════════════════════════════
    @inbounds for io = 1:mesh.length∂O
        u[mesh.∂O[io]] = u∂O_nn[io]
    end
    @inbounds for io = 1:mesh.lengthΓ
        u[mesh.Γ[io]]  = gΓ[io]
    end

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 8a — Gather boundary solution for each element
    # ══════════════════════════════════════════════════════════════════════════
    @inbounds for iel = 1:nelem
        for ibdy = 1:elnbdypoints
            buf.uvb_nn[iel, ibdy] = u[mesh.conn[iel, ibdy]]
        end
    end

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 8b — Local interior recovery  u_vo = -T^{ie,nn} * u_vb
    # ══════════════════════════════════════════════════════════════════════════
    @inbounds for iel = 1:nelem
        LinearAlgebra.mul!(buf.uvo_nn,
                           @view(buf.Tie_nn_all[:, :, iel]),
                           @view(buf.uvb_nn[iel, :]),
                           -1.0, 0.0)
        for i = 1:nelintpoints
            u[mesh.conn[iel, elnbdypoints + i]] = buf.uvo_nn[i]
        end
    end

    return nothing
end


# =============================================================================
#  _infer_onnx!  — ONNX inference sub-routine
#
#  ONNXRunTime.jl may return outputs transposed relative to the Python
#  convention, so we auto-detect the layout in every code path.
# =============================================================================
function _infer_onnx!(buf, model, input_name, output_name,
                      avisc, nfeatures, nout, nelem, nelem_avisc,
                      nelintpoints, elnbdypoints)

    if nelem_avisc == 1
        # ── CASE A: single shared avisc row — one call, broadcast result ──────
        @inbounds for k = 1:nfeatures
            buf.avisc_f32[1, k] = Float32(avisc[1, k])
        end

        y_single = model(Dict(input_name => buf.avisc_f32))
        ŷ_single = y_single[output_name]

        # Auto-detect output layout
        if size(ŷ_single, 1) == 1 && size(ŷ_single, 2) == nout
            # Shape (1, nout) — row-per-sample
            @inbounds for k = 1:nout
                buf.ŷ_f64_buf[k] = Float64(ŷ_single[1, k])
            end
        elseif size(ŷ_single, 1) == nout && size(ŷ_single, 2) == 1
            # Shape (nout, 1) — column-per-sample
            @inbounds for k = 1:nout
                buf.ŷ_f64_buf[k] = Float64(ŷ_single[k, 1])
            end
        elseif ndims(ŷ_single) == 1 && length(ŷ_single) == nout
            # Shape (nout,) — flat vector
            @inbounds for k = 1:nout
                buf.ŷ_f64_buf[k] = Float64(ŷ_single[k])
            end
        else
            error("ONNX output shape $(size(ŷ_single)) incompatible — " *
                  "expected (1,$nout), ($nout,1), or ($nout,)")
        end

        Tie_nn = reshape(buf.ŷ_f64_buf, nelintpoints, elnbdypoints)
        @inbounds for iel = 1:nelem
            buf.Tie_nn_all[:, :, iel] .= Tie_nn
        end

    else
        # ── CASE B: per-element avisc — one batched call ──────────────────────
        @inbounds for iel = 1:nelem, k = 1:nfeatures
            buf.avisc_batch[iel, k] = Float32(avisc[iel, k])
        end

        y_batch = model(Dict(input_name => buf.avisc_batch))
        ŷ_batch = y_batch[output_name]

        # Auto-detect output layout
        if size(ŷ_batch, 1) == nelem && size(ŷ_batch, 2) == nout
            # Shape (nelem, nout) — row-per-sample
            @inbounds for iel = 1:nelem
                for k = 1:nout
                    buf.ŷ_f64_buf[k] = Float64(ŷ_batch[iel, k])
                end
                buf.Tie_nn_all[:, :, iel] .= reshape(buf.ŷ_f64_buf,
                                                     nelintpoints, elnbdypoints)
            end
        elseif size(ŷ_batch, 1) == nout && size(ŷ_batch, 2) == nelem
            # Shape (nout, nelem) — transposed by ONNXRunTime
            @inbounds for iel = 1:nelem
                for k = 1:nout
                    buf.ŷ_f64_buf[k] = Float64(ŷ_batch[k, iel])
                end
                buf.Tie_nn_all[:, :, iel] .= reshape(buf.ŷ_f64_buf,
                                                     nelintpoints, elnbdypoints)
            end
        else
            error("ONNX output shape $(size(ŷ_batch)) incompatible — " *
                  "expected ($nelem,$nout) or ($nout,$nelem)")
        end
    end

    return nothing
end


# =============================================================================
#  _infer_jld2!  — JLD2/RFRC inference sub-routine
#
#  Forward pass (from NN_RFRC.jl / train_RFRC.jl):
#    H = get_features(model, X)       # H = activation(W_in * X)
#    Y = W_out * H + b_out
#
#  get_features expects X as Matrix{Float32} of shape (nfeatures, nbatch).
#  We pass raw features; get_features handles the W_in projection internally.
# =============================================================================
function _infer_jld2!(buf, model,
                      avisc, nfeatures, nout, nelem, nelem_avisc,
                      nelintpoints, elnbdypoints)

    if nelem_avisc == 1
        # ── CASE A: single shared avisc row — evaluate once, broadcast ────────
        # Transpose (1, nfeatures) → (nfeatures, 1) into buffer
        @inbounds for k = 1:nfeatures
            buf.avisc_f32_T[k, 1] = Float32(avisc[1, k])
        end
        # get_features wants Matrix{T}, not SubArray — use slicing (allocates a small copy)
        avisc_in = buf.avisc_f32_T[:, 1:1]   # (nfeatures, 1) Matrix{Float32}

        # Forward pass: H = activation(W_in * X), then Y = W_out * H + b_out
        H_res = NNRFRC.get_features(model, avisc_in)
        ŷ_col = model.W_out * H_res .+ model.b_out   # (nout, 1)

        @inbounds for k = 1:nout
            buf.ŷ_f64_buf[k] = Float64(ŷ_col[k, 1])
        end

        Tie_nn = reshape(buf.ŷ_f64_buf, nelintpoints, elnbdypoints)
        @inbounds for iel = 1:nelem
            buf.Tie_nn_all[:, :, iel] .= Tie_nn
        end

    else
        # ── CASE B: per-element — batch inference in one shot ─────────────────
        # Transpose avisc (nelem, nfeatures) → (nfeatures, nelem) into buffer
        @inbounds for iel = 1:nelem, k = 1:nfeatures
            buf.avisc_f32_T[k, iel] = Float32(avisc[iel, k])
        end

        # Forward pass: H = activation(W_in * X)
        H_res = NNRFRC.get_features(model, buf.avisc_f32_T)

        # Output: W_out * H + b_out → (nout, nelem)
        LinearAlgebra.mul!(buf.ŷ_f32_batch, model.W_out, H_res)
        buf.ŷ_f32_batch .+= model.b_out

        # Unpack columns into Tie_nn_all
        @inbounds for iel = 1:nelem
            for k = 1:nout
                buf.ŷ_f64_buf[k] = Float64(buf.ŷ_f32_batch[k, iel])
            end
            buf.Tie_nn_all[:, :, iel] .= reshape(buf.ŷ_f64_buf,
                                                 nelintpoints, elnbdypoints)
        end
    end

    return nothing
end


# =============================================================================
#  write_MLtensor helpers (unchanged)
# =============================================================================
function write_MLtensor!(buffer::Vector{Vector{Float64}}, tensor_column::Vector{Float64})
    push!(buffer, copy(tensor_column))
end

function flush_MLtensor!(buffer::Vector{Vector{Float64}}, total_cols_written, fname)
    isempty(buffer) && return total_cols_written
    nrows = length(buffer[1])
    ncols = length(buffer)
    data  = Matrix{Float64}(undef, nrows, ncols)
    for (j, col) in enumerate(buffer)
        data[:, j] .= col
    end
    col_names = ["x$(total_cols_written + i)" for i in 1:ncols]
    df = DataFrame(data, col_names)
    if total_cols_written == 0
        CSV.write(fname, df, transform=(col, val) -> round(val, digits=6))
    else
        existing = CSV.read(fname, DataFrame)
        combined = hcat(existing, df)
        CSV.write(fname, combined, transform=(col, val) -> round(val, digits=6))
    end
    empty!(buffer)
    return total_cols_written + ncols
end

#---------------------------------------------------------------------------------------
# Element learning (standalone Lx = RHS path).
#
# Consolidates the full element-learning workflow — allocation, the sampling
# branch (writes input/output tensors) and the inference branch (calls the
# trained NN and writes the solution) — that used to live inline inside the
# `if inputs[:lelementLearning]` block of driver(). Called from there.
#---------------------------------------------------------------------------------------
function element_learning_linsolve!(sem, params, qp, inputs, OUTPUT_DIR, TFloat, rank)

    if rank == 0 println(BLUE_FG(string(" # ALLOCATE FOR ELEMENT LEARNING ......."))) end

    ngl            = sem.mesh.ngl
    ngr            = sem.mesh.ngr
    npoin          = sem.mesh.npoin
    nelem          = sem.mesh.nelem
    nelem_semi_inf = sem.mesh.nelem_semi_inf
    nelintpoints   = (ngl - 2)^2
    nelpoints      = ngl^2
    elnbdypoints   = nelpoints - nelintpoints
    length∂O       = sem.mesh.length∂O
    length∂τ       = sem.mesh.length∂τ
    lengthΓ        = sem.mesh.lengthΓ
    
    RHS   = KernelAbstractions.zeros(inputs[:backend], TFloat, Int64(npoin))
    Mdiag = KernelAbstractions.zeros(inputs[:backend], TFloat, Int64(npoin))
    
    EL = @time allocate_elemLearning(nelem, ngl,
                                     length∂O,
                                     length∂τ,
                                     lengthΓ,
                                     TFloat, inputs[:backend];
                                     Nsamp=inputs[:Nsamp],
                                     lEL_Sample=inputs[:lEL_Sample])

    if rank == 0 println(BLUE_FG(string(" # ALLOCATE FOR ELEMENT LEARNING ....... DONE"))) end

    BOΓg        = zeros(length∂O)
    gΓ          = zeros(lengthΓ)
    lvtk_sample = false

    if EL.lEL_Sample
        #-----------------------------------------------------
        # 1. Sampling
        #-----------------------------------------------------
        bufferin  = Vector{Vector{Float64}}()
        bufferout = Vector{Vector{Float64}}()
        total_cols_writtenin  = 0
        total_cols_writtenout = 0

        if isfile("input_tensor.csv");  rm("input_tensor.csv");  end
        if isfile("output_tensor.csv"); rm("output_tensor.csv"); end

        # ── Allocate ONCE outside the loop ────────────────────────────────────────
        A       = sem.matrix.L
        A_∂τ∂τ  = A[sem.mesh.∂τ, sem.mesh.∂τ]
        avisc   = zeros(TFloat, 1, ngl^2)          # shape fixed, values change each iter
        nfeatures = size(avisc, 2)

        wbuf = EL_WorkBuffers(params.mesh, A, A_∂τ∂τ, nfeatures,
                              nelintpoints, elnbdypoints,
                              inputs[:NNfile])  # load_inference called ONCE here

        Nsamples = inputs[:Nsamp]
        for isamp = 1:Nsamples
            println(" # --- sample = $isamp")

            # avisc changes each sample — update values in-place, no reallocation
            ranvisc      = 0.5 + rand()
            avisc[1, :] .= ranvisc

            for ip = 1:npoin
                user_source!(RHS[ip], params.qp.qn[ip], params.qp.qe[ip],
                             npoin, inputs[:CL], inputs[:SOL_VARS_TYPE];
                             neqs=1, x=sem.mesh.coords[1,ip], y=sem.mesh.coords[2,ip],
                             xmax=sem.mesh.xmax, xmin=sem.mesh.xmin,
                             ymax=sem.mesh.ymax, ymin=sem.mesh.ymin)
            end
            RHS = sem.matrix.M .* RHS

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
                                                 ngl, ngr,
                                                 nelem_semi_inf,
                                                 params.basis.ψ, params.basis.dψ,
                                                 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                                 RHS, 0.0, params.ubdy,
                                                 params.mesh.connijk_lag,
                                                 params.mesh.bdy_edge_in_elem,
                                                 params.mesh.bdy_edge_type,
                                                 params.ω, qp.neqs,
                                                 params.inputs, params.AD, sem.mesh.SD)

            # wbuf reused — no new allocations, no new ONNX sessions
            elementLearning_Axb!(params.qp.qn, params.uaux, sem.mesh,
                                 A, RHS, EL,
                                 avisc,
                                 bufferin, bufferout,
                                 BOΓg, gΓ, wbuf;
                                 isamp=isamp,
                                 total_cols_writtenin=total_cols_writtenin,
                                 total_cols_writtenout=total_cols_writtenout)
        end # isamp loop

        total_cols_writtenin  = flush_MLtensor!(bufferin,  total_cols_writtenin,  "input_tensor.csv")
        total_cols_writtenout = flush_MLtensor!(bufferout, total_cols_writtenout, "output_tensor.csv")

        if rank == 0 println(BLUE_FG(" # EL SAMPLING .......... DONE")) end

    else
        #-----------------------------------------------------
        # 2. Inference:
        #-----------------------------------------------------
        #
        # L*q = M*RHS   See algo 12.18 of Giraldo's book
        #
        # 2.a/b
        μ        = 1
        #â        = zeros(TFloat, ngl, ngl)
        avisc      = zeros(TFloat, 1, ngl^2)
        avisc[1,:].= 0.5 + rand() #Uniform distribution between 0.5 and 1.5
        nfeatures  = size(avisc, 2)
        #ψ        = sem.basis.ψ
        #expansion_2d!(â, ψ)

        for ip =1:npoin
            RHS[ip] = user_source!(RHS[ip],
                                   params.qp.qn[ip],
                                   params.qp.qe[ip],
                                   npoin,
                                   inputs[:CL], inputs[:SOL_VARS_TYPE];
                                   neqs=1, x=sem.mesh.coords[1,ip], y=sem.mesh.coords[2,ip],
                                   xmax=sem.mesh.xmax, xmin=sem.mesh.xmin,
                                   ymax=sem.mesh.ymax, ymin=sem.mesh.ymin)
        end
        RHS = sem.matrix.M.*RHS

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
                                             ngl, ngr,
                                             nelem_semi_inf,
                                             params.basis.ψ, params.basis.dψ,
                                             0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                             RHS, 0.0, params.ubdy,
                                             params.mesh.connijk_lag,
                                             params.mesh.bdy_edge_in_elem,
                                             params.mesh.bdy_edge_type,
                                             params.ω, qp.neqs,
                                             params.inputs, params.AD, sem.mesh.SD)

        #-----------------------------------------------------
        # Element-learning infrastructure
        #-----------------------------------------------------
        nfeatures    = size(avisc, 2)
        A            = sem.matrix.L
        A_∂τ∂τ       = A[sem.mesh.∂τ, sem.mesh.∂τ]   # needed by EL_WorkBuffers constructor

        wbuf = EL_WorkBuffers(params.mesh, A, A_∂τ∂τ, nfeatures,
                              nelintpoints, elnbdypoints,
                              inputs[:NNfile])

        total_cols_writtenin  = 0
        total_cols_writtenout = 0

        println(GREEN_FG(string(" # INFERENCE: call to elementLearning_Axb! .......... ")))
        elementLearning_Axb!(params.qp.qn, params.uaux, sem.mesh,
                             A, RHS, EL,
                             avisc,
                             [0.0], [0.0],
                             BOΓg, gΓ, wbuf;
                             isamp=1,
                             total_cols_writtenin=total_cols_writtenin,
                             total_cols_writtenout=total_cols_writtenout)


        println(GREEN_FG(string(" # INFERENCE: call to elementLearning_Axb! .......... DONE")))
        usol = params.qp.qn
        neqs = params.qp.neqs
        args = (params.SD, usol, params.uaux, 1, 1,
                sem.mesh, nothing,
                nothing, nothing,
                0.0, 0.0, 0.0,
                OUTPUT_DIR, inputs,
                params.qp.qvars,
                params.qp.qoutvars,
                inputs[:outformat])

        write_output(args...; nvar=neqs, qexact=params.qp.qe)
        #-----------------------------------------------------
        # END Element-learning infrastructure
        #-----------------------------------------------------
    end

    return nothing
end


# Point evaluation: interpolate at a single point (ξ, η)
function expansion_2d!(a::Matrix, ψ::Matrix)

    # Tensor product form: ψᵀ * A * ψ
    return dot(ψ, a * ψ)

end
