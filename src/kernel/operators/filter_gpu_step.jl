#=
 The whole per-step 3D ::TOTAL filter on the device (JEXPRESSO_FILTER_GPU=1).

 `filter!` (the `SD::NSD_3D, ::TOTAL` method in filter.jl) is called once per ARK step from
 `ark_step_filter!` and costs ~63 ms/step on the host (12 ranks, 19840 elements, ngl = 5,
 neqs = 7).  Measured split (JEXPRESSO_FILTER_TIME=1, BENCH_FT2):

     prep   (u2uaux! + subtract qe)                3.4 ms
     element loop (tensor filter)                37.2 ms
     NCC gather + DSS_rhs! (element -> point)    11.3 ms
     DSS_global_RHS! (assemble_mpi!)              3.3 ms
     divide_by_mass_matrix! + NCC scatter         1.4 ms
     tail   (uaux = B, +qe, uaux2u!)              5.8 ms

 This file implements the whole sequence on the device with persistent buffers, so the only
 memory that still crosses PCIe is

   * the state `u` itself (one H2D at the start, one D2H at the end -- unavoidable while the
     state lives on the host, i.e. JEXPRESSO_STATE_DEV=0), and
   * the NCC payload (only the non-conforming facet rows, ~0.1-1 MB) and the DSS halo payload
     (only the shared points), because MPI here is NOT CUDA-aware: they are packed on the
     device, copied to a host staging buffer, exchanged by the existing SendReceiveCache /
     assemble_mpi! machinery, copied back and unpacked by a kernel.

 Everything else -- the per-element tensor filter, the element -> point assembly, the mass
 matrix divide, the NCC gather/scatter and the tail -- runs on the device with no host round
 trip in between.

 ## Arithmetic parity with the host filter

 The CONFORMING part of the filter reproduces the host order of every accumulation:

   * element tensor filter: one block per element, one thread per node, and each thread runs
     the same `for l = 1:ngl` sum in ascending l as `_filter_elem_3d!`, so every FMA rounds
     identically.  No atomics anywhere.
   * element -> point assembly: the host `DSS_rhs!` accumulates, for each (point, equation),
     the elements in ascending element index.  A *point-CSR* built at setup holds each
     point's elements in that order and one thread walks one (point, equation) row.
   * mass divide, tail: per (point, equation) rows, same expression order.
   * DSS halo assembly (`assemble_mpi!`): packed to the shared rows only, but the same two
     phases, the same add/assign order (rank ascending, then position) and the same message
     layout.

 The order is identical, but do NOT claim bitwise equality of the full filter: measured with
 JEXPRESSO_FILTER_GPU_CHECK=3 on the production deck the equations differ by a few ulps
 (~1e-15 relative; eq 5, rho*hl ~ 3e5, is 3.5e-10 absolute).  The same numbers to the last
 digit came out of the pre-refactor device filter (NCCHECK_CONF_OLD vs NCCHECK_CONF), so the
 residual is in the shared conforming arithmetic, not in the AMR maps this file now reuses.

 The AMR (non-conforming) gather and scatter have NO second implementation in this file.
 They are the Schur sweeps' sparse maps (`SchurNCMats`, schur_kernel.jl) applied as device
 CSR matmuls (JEXPRESSO_FILTER_GPU_NCC=1):

   * `BoutO` = `DSS_rhs!` + `DSS_nc_gather_rhs!` on the element array, in one SpMM; `Bout_gO`
     is its parent-ghost / orphan row block, exchanged through the plan's own cache.
   * `S` (hanging rows from the PRE-scatter values), `Sg` (the ghost children's rows) and
     `ncf_orphan_scatter!`'s plan are the scatter, the same objects `_ncm_scatter!` and
     `_gpu_scatter!` use.

 A sparse row is one sum where the host loops add in two levels (per facet, then per parent),
 so the AMR result agrees with the host to ROUNDING (~1e-15 relative), not bit for bit.
 That is the measured contract: do not expect or claim bitwise parity on an AMR mesh.

 `JEXPRESSO_FILTER_GPU_CHECK=n` runs the host filter as well for the first n calls, on a copy
 of the input state, prints the max |device - host| per equation and then *keeps the device
 result*, so the parity claim is measured rather than asserted.

 ## Fallbacks (host path, one warning)

 The device path is skipped -- and `filter!` runs exactly as before -- for `:lfilter_upper`
 (UPPER_FILTER[] != nothing), `momentum_z_filter` (MOMENTUM_Z_FILTER[] != nothing), a dense
 :Minv, a state that is not a host Vector{Float64}, ngl > 8, an AMR mesh with
 JEXPRESSO_FILTER_GPU_NCC=0 (the default), or an AMR mesh whose shared SchurNCMats maps
 cannot be built.  There is deliberately no NCC fallback of its own: when the shared maps
 are unavailable the whole device filter steps aside (one warning) instead of running a
 second, unexercised implementation.  Both AMR decisions are COLLECTIVE (`hasnc` = some rank
 has some NC facet, then every rank's maps built): the exchanges are collective, and a rank
 whose own facet lists are empty still has to take part.  The maps are the same
 `SchurNCMats` object the Schur sweeps use, so when they were already built the filter pays
 nothing for them.

 ## Env

   JEXPRESSO_FILTER_GPU=1        the whole filter on the device (default 0 = host, untouched)
   JEXPRESSO_FILTER_GPU_TIME=1   per-phase device timings (printed every 50 calls and the
                                 first 3)
   JEXPRESSO_FILTER_GPU_CHECK=n  compare against the host filter for the first n calls
   JEXPRESSO_FILTER_GPU_NCC=1    run the AMR gather/scatter on the device through the shared
                                 SchurNCMats maps (default 0 = such meshes use the host filter)
   JEXPRESSO_FILTER_GPU_DSS=0    stage the whole point array through the host assembler
                                 instead of the packed shared-row exchange (debug)
   JEXPRESSO_FILTER_GPU_UAUX=0   do not refresh the host params.uaux mirror after the filter
   JEXPRESSO_FILTER_GPU_PIN=0    do not stage u through page-locked memory
==========================================================================================#

using CUDA.CUSPARSE: CuSparseMatrixCSR

#---------------------------------------------------------------------------------------
# switches and phase timers
#---------------------------------------------------------------------------------------
const FG_TIME        = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_TIME", "0") == "1")
const FG_TIME_EVERY  = Ref(parse(Int, get(ENV, "JEXPRESSO_FILTER_GPU_TIME_EVERY", "50")))
# The device NCC gather/scatter has no kernels of its own: it applies the shared SchurNCMats
# maps (the ones the Schur sweeps use) as device CSR matmuls, and has been checked against the
# host filter on an AMR mesh that carries hanging facets (NCCHECK_FIX3: 28 local-local facets
# per rank, 497-505 hanging rows, worst relative deviation 1.14e-15, worst absolute 3.49e-10
# on eq 5 where rho*hl ~ 3e5 -- i.e. agreement at rounding, not bitwise; see the header).
# The default is still to keep such meshes on the *host* filter entirely
# (JEXPRESSO_FILTER_GPU_NCC=0); when the maps cannot be built the whole device filter steps
# aside (the fallback in _fg_supported), because a partially applied NCC would be silently
# wrong rather than merely slow.
const FG_NCC         = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_NCC", "0") == "1")
const FG_DSS         = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_DSS", "1") == "1")
const FG_CHECK       = Ref(parse(Int, get(ENV, "JEXPRESSO_FILTER_GPU_CHECK", "0")))
const FG_PIN         = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_PIN", "1") == "1")
const FG_UAUX        = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_UAUX", "1") == "1")
# JEXPRESSO_FILTER_GPU_TRACE=1: print a line per phase of the first call (diagnostics only)
const FG_TRACE       = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_TRACE", "0") == "1")
const FG_TRACE_CALL  = Ref(0)

@inline function _fg_tr(msg...)
    (FG_TRACE[] && FG_TRACE_CALL[] == 0) || return nothing
    println(stderr, " [filter gpu trace] ", msg...)
    flush(stderr)
    return nothing
end

# 1 state up   2 element filter   3 NCC gather   4 element->point   5 DSS halo
# 6 mass divide  7 NCC scatter   8 state down (+ uaux mirror)
const FG_PHASE = zeros(10)
const FG_LAST  = zeros(10)      # FG_PHASE at the previous report, for the per-interval delta
const FG_LASTN = Ref(0)
const FG_NCALL = Ref(0)
const FG_CHECKED = Ref(0)
const FG_WARNED = Ref(false)

@inline function _fg_tick!(k::Int, t0::UInt64)
    FG_TIME[] || return nothing
    CUDA.synchronize()
    FG_PHASE[k] += (time_ns() - t0) * 1e-9
    return nothing
end

#---------------------------------------------------------------------------------------
# Device kernels
#---------------------------------------------------------------------------------------

# --- 1. per-element tensor filter ------------------------------------------------------
# Replicates `_filter_elem_3d!` (filter.jl) for every equation of one element and writes the
# element array.  Layout:
#   db[(e-1 + nelem*(n-1)) + 1 + nE*(m-1)],  n = i + ngl*(j-1) + ngl^2*(k-1),  nE = nelem*ngl^3
# -- i.e. a plain (nE, neqs) matrix whose column order is the shared `BoutO`'s (EidxO:
# element fastest, node slowest), so the AMR gather is one SpMM.
#   du[ip + npoin*(m-1)]   the flat state, the same layout as `u`;  dqe likewise
# ddv[e] selects the per-element matrix pair of :filter_basis => "orthogonal_xy"
# (1/2/3 = the element's local vertical direction, see _elem_vertical_dir); 0 = use the
# plain fx / fy_t / fz_t (FXY[] == nothing).
function _fg_kc_elem!(db, du, dqe, dconn, dJe, dω, dfx, dfyt, dfzt, dh, dht, doo, dot,
                      ddv, dmask, ngl::Int, ngl2::Int, ngl3::Int, nelem::Int, neqs::Int,
                      npoin::Int)
    e  = Int(blockIdx().x)
    i  = Int(threadIdx().x); j = Int(threadIdx().y); k = Int(threadIdx().z)
    n  = i + ngl*(j-1) + ngl2*(k-1)
    ip = Int(dconn[e + nelem*(n-1)])
    dv = Int(ddv[e])
    sh = CUDA.@cuStaticSharedMem(Float64, 2*512)          # two ngl^3 buffers (ngl <= 8)
    bxi   = ngl*(j-1) + ngl2*(k-1)                        # xi:   reads sh[bxi + l]
    beta  = ngl3 + i + ngl2*(k-1)                         # eta:  reads sh[beta + ngl*(l-1)]
    bzeta = i + ngl*(j-1)                                 # zeta: reads sh[bzeta + ngl2*(l-1)]
    ωi = dω[i]; ωj = dω[j]; ωk = dω[k]
    dbase = e - 1 + nelem*(n-1)
    nE    = nelem*ngl3
    Je    = dJe[dbase + 1]
    for m = 1:neqs
        CUDA.sync_threads()
        g = ip + npoin*(m-1)
        v = du[g]
        if dmask[m] != Int32(0)
            v = v - dqe[g]
        end
        @inbounds sh[n] = v
        CUDA.sync_threads()
        ## KSI:  q_ti[i,j,k]  = sum_l fxs[i,l] q_t[l,j,k]
        acc = 0.0
        for l = 1:ngl
            w = dv == 1 ? dh[i + ngl*(l-1)] : (dv == 0 ? dfx[i + ngl*(l-1)] : doo[i + ngl*(l-1)])
            @inbounds acc += w * sh[bxi + l]
        end
        @inbounds sh[ngl3 + n] = acc
        CUDA.sync_threads()
        ## ETA:  q_tij[i,j,k] = sum_l q_ti[i,l,k] fy_t[l,j]
        acc = 0.0
        for l = 1:ngl
            w = dv == 2 ? dht[l + ngl*(j-1)] : (dv == 0 ? dfyt[l + ngl*(j-1)] : dot[l + ngl*(j-1)])
            @inbounds acc += w * sh[beta + ngl*(l-1)]
        end
        @inbounds sh[n] = acc
        CUDA.sync_threads()
        ## ZETA: fqf[i,j,k]   = sum_l q_tij[i,j,l] fz_t[l,k]
        acc = 0.0
        for l = 1:ngl
            w = dv == 3 ? dht[l + ngl*(k-1)] : (dv == 0 ? dfzt[l + ngl*(k-1)] : dot[l + ngl*(k-1)])
            @inbounds acc += w * sh[bzeta + ngl2*(l-1)]
        end
        # b[e,i,j,k,m] = fqf * ω[i]*ω[j]*ω[k]*Je : the host's left-to-right product
        @inbounds db[dbase + 1 + nE*(m-1)] = acc * ωi * ωj * ωk * Je
    end
    return nothing
end

# --- 2. element -> point assembly (DSS_rhs!), conforming path only ----------------------
# (on an AMR mesh the assembly and the NCC gather are the shared `BoutO` SpMM, see
# _fg_apply!)
function _fg_kc_asm!(dB, db, aptr, aent, npoin::Int, neqs::Int, nE::Int)
    g = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    g > npoin*neqs && return nothing
    m  = (g - 1) ÷ npoin + 1
    ip = g - (m - 1)*npoin
    acc = @inbounds dB[g]
    for k = Int(aptr[ip]):Int(aptr[ip+1])-1
        @inbounds acc += db[Int(aent[k]) + 1 + nE*(m-1)]
    end
    @inbounds dB[g] = acc
    return nothing
end

# --- 3. divide_by_mass_matrix! (lumped Minv) -------------------------------------------
function _fg_kc_minv!(dB, dMinv, npoin::Int, neqs::Int)
    g = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    g > npoin*neqs && return nothing
    ip = g - ((g - 1) ÷ npoin)*npoin
    @inbounds dB[g] = dMinv[ip] * dB[g]
    return nothing
end

# --- 4. tail: u = B (+ qe on the deviation fields) -------------------------------------
function _fg_kc_tail!(du, dB, dqe, dmask, npoin::Int, neqs::Int)
    g = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    g > npoin*neqs && return nothing
    m = (g - 1) ÷ npoin + 1
    v = @inbounds dB[g]
    if dmask[m] != Int32(0)
        v = v + dqe[g]
    end
    @inbounds du[g] = v
    return nothing
end

# --- 5. state -> uaux layout (the host mirror of params.uaux) --------------------------
function _fg_kc_cp!(dst, src, n::Int)
    g = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    g > n && return nothing
    @inbounds dst[g] = src[g]
    return nothing
end

# --- 6. ordered row accumulation -------------------------------------------------------
# One thread per (target row, equation); the CSR entries are walked in order, so the
# rounding sequence is the host's.  Used for the received NCC gather values (one add per
# ghost parent), the DSS halo assembly and the orphan scatter -- never for the facet math
# itself, which is the shared BoutO/S/Sg SpMM.
function _fg_kc_rowadd!(dM, dsrc, dptr, dent, dw, dtgt, ntgt::Int, nrow::Int, nsrc::Int,
                        neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > ntgt*neqs && return nothing
    m   = (t - 1) ÷ ntgt + 1
    r   = t - (m - 1)*ntgt
    row = Int(dtgt[r])
    acc = @inbounds dM[row + nrow*(m-1)]
    sm  = nsrc*(m-1)
    for k = Int(dptr[r]):Int(dptr[r+1])-1
        @inbounds acc += dw[k] * dsrc[Int(dent[k]) + sm]
    end
    @inbounds dM[row + nrow*(m-1)] = acc
    return nothing
end

# --- 7. ordered row assignment (last writer wins, as in the host `for idx` loops) ------
function _fg_kc_rowset!(dM, dsrc, dptr, dent, dtgt, ntgt::Int, nrow::Int, nsrc::Int,
                        neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > ntgt*neqs && return nothing
    m   = (t - 1) ÷ ntgt + 1
    r   = t - (m - 1)*ntgt
    row = Int(dtgt[r])
    sm  = nsrc*(m-1)
    acc = 0.0
    for k = Int(dptr[r]):Int(dptr[r+1])-1
        @inbounds acc = dsrc[Int(dent[k]) + sm]
    end
    @inbounds dM[row + nrow*(m-1)] = acc
    return nothing
end

# --- 8. gather rows into the packed staging buffer (hstage[k, m] = dsrc[idx[k], m]) --
function _fg_kc_pack!(dh, dsrc, didx, n::Int, nsrc::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > n*neqs && return nothing
    m = (t - 1) ÷ n + 1
    k = t - (m - 1)*n
    @inbounds dh[k + n*(m-1)] = dsrc[Int(didx[k]) + nsrc*(m-1)]
    return nothing
end

# --- 9. zero a list of rows of a point array -----------------------------------------
function _fg_kc_zero_rows!(dM, dtgt, ntgt::Int, nrow::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > ntgt*neqs && return nothing
    m = (t - 1) ÷ ntgt + 1
    r = t - (m - 1)*ntgt
    @inbounds dM[Int(dtgt[r]) + nrow*(m-1)] = 0.0
    return nothing
end

#---------------------------------------------------------------------------------------
# Host-side planning
#---------------------------------------------------------------------------------------

#----------
# ordered CSR from already-ordered (row, payload) pairs
function _fg_csr(rows::Vector{Int32}, pay::Vector{Int32}, wgt::Vector{Float64})
    d = Dict{Int32, Vector{Int}}()
    for k in eachindex(rows)
        push!(get!(d, rows[k], Int[]), k)
    end
    tl  = sort!(collect(keys(d)))
    ptr = Vector{Int32}(undef, length(tl) + 1)
    ent = Int32[]
    w   = Float64[]
    ptr[1] = 1
    for (i, t) in enumerate(tl)
        for k in d[t]
            push!(ent, pay[k]); push!(w, wgt[k])
        end
        ptr[i+1] = length(ent) + 1
    end
    return tl, ptr, ent, w
end
_fg_csr(rows, pay) = _fg_csr(rows, pay, ones(length(pay)))

#----------
Base.@kwdef mutable struct FiltGPU
    npoin::Int = 0
    nelem::Int = 0
    ngl::Int = 0
    neqs::Int = 0
    ngl2::Int = 0
    ngl3::Int = 0
    # identity of the host arrays this setup was built from (rebuilt when AMR replaces them)
    id_conn::Any = nothing
    id_Je::Any = nothing
    id_Minv::Any = nothing
    id_qe::Any = nothing
    # device, once per mesh
    dconn::Any = nothing
    dJe::Any = nothing
    ddv::Any = nothing
    dMinv::Any = nothing
    dqe::Any = nothing
    dω::Any = nothing
    aptr::Any = nothing
    aent::Any = nothing
    # device, once per call (tiny)
    dmask::Any = nothing
    mask_h::Any = nothing
    dfx::Any = nothing
    dfyt::Any = nothing
    dfzt::Any = nothing
    dh::Any = nothing
    dht::Any = nothing
    doo::Any = nothing
    dot::Any = nothing
    fx_h::Any = nothing
    fyt_h::Any = nothing
    fzt_h::Any = nothing
    h_h::Any = nothing
    ht_h::Any = nothing
    o_h::Any = nothing
    ot_h::Any = nothing
    fxy_on::Bool = false
    # work buffers
    du::Any = nothing
    dB::Any = nothing
    db::Any = nothing
    duaux::Any = nothing
    hstage::Any = nothing
    hstage2::Any = nothing
    comm::Any = nothing
    # AMR (JEXPRESSO_FILTER_GPU_NCC=1): the shared SchurNCMats maps on the device
    ncc::Bool = false
    nccwhy::String = ""
    ncm::Any = nothing             # the SchurNCMats these device matrices came from
    nfac::Int = 0
    hasnc::Bool = false            # ANY rank has facets (collective: the fallback must agree)
    npg::Int = 0
    ncg::Int = 0
    nE::Int = 0
    nh::Int = 0                    # hanging rows of S
    nslot_p::Int = 0               # rows of Bout_gO (parent-ghost + orphan gather rows)
    nslot_c::Int = 0               # rows of Sg (ghost children)
    dBoutO::Any = nothing          # npoin x nE : DSS_rhs! + DSS_nc_gather_rhs!
    dBout_gO::Any = nothing        # nslot_p x nE
    dS::Any = nothing              # nh x npoin : hanging rows from the pre-scatter values
    dSg::Any = nothing             # nslot_c x npoin
    dgbp::Any = nothing            # nslot_p x neqs gather send buffer
    dgbc::Any = nothing            # nslot_c x neqs scatter send buffer
    dsh::Any = nothing             # nh x neqs hanging-row sums
    dC::Any = nothing              # received gather values
    dC2::Any = nothing             # received scatter values
    hX::Any = nothing
    hY::Any = nothing
    hZ::Any = nothing
    # gather: the received parent-ghost values -> points
    rptr::Any = nothing
    rent::Any = nothing
    rtgt::Any = nothing
    rw1::Any = nothing
    rnt::Int = 0
    # scatter: the hanging rows -> points, and the received child values -> points
    sptr::Any = nothing
    sent::Any = nothing
    stgt::Any = nothing
    snt::Int = 0
    cptr::Any = nothing
    cent::Any = nothing
    ctgt::Any = nothing
    cnt::Int = 0
    nrecv_c::Int = 0
    # orphans (plan.lx)
    lx::Bool = false
    disend::Any = nothing
    doipu::Any = nothing
    dOsend::Any = nothing
    optr::Any = nothing
    oent::Any = nothing
    otgt::Any = nothing
    ow1::Any = nothing
    ont::Int = 0
    norecv::Int = 0
    # DSS halo assembler
    dss::Any = nothing
    hB::Any = nothing
end

mutable struct FGAsm
    nq::Int
    sranks::Vector{Int}
    soff::Vector{Int}
    rranks::Vector{Int}
    roff::Vector{Int}
    send_cat::Any
    recv_cat::Any
    recvback_cat::Any
    rptr::Any
    rent::Any
    rtgt::Any
    rw1::Any
    bptr::Any
    bent::Any
    btgt::Any
    dsend::Any
    drecv::Any
    dsend2::Any
    drecv2::Any
    hsend::Matrix{Float64}
    hrecv::Matrix{Float64}
    hsend2::Matrix{Float64}
    hrecv2::Matrix{Float64}
    sbuf::Vector{Vector{Float64}}
    rbuf::Vector{Vector{Float64}}
    sbsbuf::Vector{Vector{Float64}}
    rbbuf::Vector{Vector{Float64}}
    ns::Int
    nr::Int
end

const FILT_GPU = Ref{Any}(nothing)

# Drop the previous mesh's filter state and hand its device memory back BEFORE the new
# generation is allocated, the way _schur_gpu_data does for the Schur arrays.  Without it the
# old FiltGPU is still referenced (by FILT_GPU[] and by the caller's local) while _fg_setup!
# allocates the new one, so BOTH generations are resident through the rebuild.  On the 60x60 km
# L2 case that doubles the filter's footprint at exactly the moment the mesh triples, and the
# new allocations are what failed ("Out of GPU memory ... 41.389 MiB" inside _fg_setup!, remesh
# at t=200, 10 ranks per GPU).  The caller must drop its own reference first -- see the two
# `G = nothing` lines at the call sites -- or the collection cannot free anything.
function _fg_drop_state!()
    FILT_GPU[] === nothing && return nothing
    FILT_GPU[] = nothing
    GC.gc(true)
    CUDA.reclaim()
    return nothing
end

_fg_icu(v) = CUDA.CuArray(Int32.(v))

# The late fallback (an AMR mesh whose shared maps did not build) must be taken on EVERY rank
# or none: the host filter is collective too, and a rank running the device exchanges while
# another runs the host filter would deadlock.  The maps are built from the same mesh on
# every rank, so this is normally unanimous already; one int allreduce makes it so.
function _fg_ncc_unanimous(G::FiltGPU)
    G.ncc && return true
    return MPI.Allreduce(0, MPI.MIN, G.comm) == 1
end

# gip -> local point.  mesh.gip2ip is a Vector{Int} of length gnpoin with 0 for the global
# points this rank does not hold (Geom.jl / mesh.jl), so `haskey` is the wrong test; the
# Schur planner's g2ip may also be a Dict.
@inline function _fg_loc(g2ip, gid::Int)
    if g2ip isa AbstractDict
        return get(g2ip, gid, 0)
    end
    return (1 <= gid <= length(g2ip)) ? Int(g2ip[gid]) : 0
end
_fg_cu(v)  = CUDA.CuArray(Float64.(v))

#---------------------------------------------------------------------------------------
# Setup
#---------------------------------------------------------------------------------------
function _fg_setup!(params, npoin::Int, nelem::Int, ngl::Int, neqs::Int)
    m    = params.mesh
    ngl2 = ngl*ngl
    ngl3 = ngl2*ngl
    ngl <= 8 || error("filter_gpu_step: ngl = $ngl; the shared-memory element kernel supports ngl <= 8")

    G = FiltGPU(npoin = npoin, nelem = nelem, ngl = ngl, neqs = neqs, ngl2 = ngl2, ngl3 = ngl3,
                comm = get_mpi_comm())

    # ---- element -> point CSR (elements ascending inside every row)
    conn = m.connijk
    cnt  = zeros(Int32, npoin + 1)
    @inbounds for e = 1:nelem, n = 1:ngl3
        cnt[Int(conn[e + nelem*(n-1)]) + 1] += Int32(1)
    end
    for ip = 1:npoin
        cnt[ip+1] += cnt[ip]
    end
    pos  = copy(cnt)
    aent = Vector{Int32}(undef, nelem*ngl3)
    @inbounds for e = 1:nelem, n = 1:ngl3
        ip = Int(conn[e + nelem*(n-1)])
        aent[pos[ip] + 1] = Int32(e - 1 + nelem*(n-1))
        pos[ip] += Int32(1)
    end
    # 1-based row starts: row ip spans aptr[ip] .. aptr[ip+1]-1 (cnt is the 0-based prefix sum)
    G.aptr = _fg_icu(cnt .+ Int32(1))
    G.aent = _fg_icu(aent)

    # ---- per-element local vertical direction (the FXY matrix pair selector)
    ddv = fill(Int32(0), nelem)
    if FILTER_XY[] !== nothing
        z = m.z
        @inbounds for e = 1:nelem
            ddv[e] = Int32(_elem_vertical_dir(conn, z, e, ngl))
        end
    end
    G.ddv = CUDA.CuArray(ddv)

    G.dconn = _fg_icu(conn)
    G.dJe   = _fg_cu(params.metrics.Je)
    G.dMinv = _fg_cu(params.Minv)
    G.dqe   = _fg_cu(vec(params.qp.qe))
    G.dω    = _fg_cu(params.ω)
    G.dmask = CUDA.CuArray(zeros(Int32, neqs))

    # ---- 1D filter matrices and the per-element pair
    G.dfx  = _fg_cu(params.fx);  G.dfyt = _fg_cu(params.fy_t); G.dfzt = _fg_cu(params.fz_t)
    FXY = FILTER_XY[]
    if FXY === nothing
        G.dh = G.dfx; G.dht = G.dfyt; G.doo = G.dfx; G.dot = G.dfyt
        G.fxy_on = false
    else
        G.h_h  = Float64.(FXY.h);   G.ht_h = Float64.(FXY.h_t)
        G.o_h  = Float64.(FXY.o);   G.ot_h = Float64.(FXY.o_t)
        G.dh   = _fg_cu(vec(G.h_h));  G.dht = _fg_cu(vec(G.ht_h))
        G.doo  = _fg_cu(vec(G.o_h));  G.dot = _fg_cu(vec(G.ot_h))
        G.fxy_on = true
    end
    G.fx_h = Float64.(params.fx); G.fyt_h = Float64.(params.fy_t); G.fzt_h = Float64.(params.fz_t)

    # ---- work buffers
    # dB and db are plain (points, eqs) / (element nodes, eqs) matrices so that the AMR
    # gather is a single SpMM against the shared BoutO; linear indexing keeps the kernels
    # unchanged.
    nn = npoin*neqs
    G.nE    = nelem*ngl3
    G.du    = CUDA.zeros(Float64, nn)
    G.dB    = CUDA.zeros(Float64, npoin, neqs)
    G.db    = CUDA.zeros(Float64, G.nE, neqs)
    G.duaux = CUDA.zeros(Float64, nn)
    G.hstage  = _fg_stage(nn)
    G.hstage2 = _fg_stage(nn)

    _fg_ncm_setup!(G, params)
    _fg_dss_setup!(G, params)
    FILT_GPU[] = G
    return G
end

# host CSC -> device CSR.  (schur_gpu.jl has `_csr` for the same one-line conversion, but
# that file is only loaded with JEXPRESSO_SCHUR_GPU=1; the filter must also run without it.)
_fg_csrdev(A::SparseMatrixCSC) = CuSparseMatrixCSR(SparseMatrixCSC{Float64, Int32}(A))

function _fg_stage(n::Int)
    if FG_PIN[]
        try
            return CUDA.pin(Vector{Float64}(undef, max(n, 1)))
        catch
        end
    end
    return Vector{Float64}(undef, max(n, 1))
end

#---------------------------------------------------------------------------------------
# AMR (non-conforming) maps
#
# There is no NCC math in this file.  The gather is the Schur sweeps' `BoutO` / `Bout_gO`
# (DSS_rhs! + DSS_nc_gather_rhs! on the element array, schur_kernel.jl) and the scatter is
# the Schur sweeps' `S` / `Sg` plus `ncf_orphan_scatter!`'s plan -- exactly the objects
# `_ncm_scatter!` and `_gpu_scatter!` use.  This function only converts them to device CSR
# and builds the small host maps (received rows -> local points).
#---------------------------------------------------------------------------------------
function _fg_ncm_setup!(G::FiltGPU, params)
    m    = params.mesh
    ngl  = G.ngl; ngl2 = G.ngl2; neqs = G.neqs; npoin = G.npoin
    nfac = length(m.non_conforming_facets)
    npg  = length(m.non_conforming_facets_parents_ghost)
    ncg  = length(m.non_conforming_facets_children_ghost)
    G.nfac = nfac; G.npg = npg; G.ncg = ncg
    # Collective: whether ANY rank carries an NC facet of ANY kind.  The three lists are per
    # rank and mutually exclusive (a facet is local-local, child-of-ghost-parent or
    # ghost-child-of-local-parent), so a rank can have nfac = 0 and still take part in the
    # exchanges.  Every rank must take the same branch: the exchanges are collective.
    G.hasnc = MPI.Allreduce(nfac + npg + ncg, MPI.MAX, G.comm) > 0
    G.hasnc || return nothing                # conforming mesh everywhere: nothing AMR to do

    # ---- the shared maps (built once per mesh, also used by the Schur sweeps).  Called on
    # every rank whenever the mesh is AMR anywhere -- the build is collective too, even on a
    # rank whose own lists are empty.
    A = try
        _schur_ncmats(params)
    catch err
        G.nccwhy = "the shared SchurNCMats build failed: " * sprint(showerror, err)
        return nothing
    end
    G.ncm     = A
    G.nE      = G.nelem*G.ngl3
    G.nh      = length(A.Sh)
    G.nslot_p = size(A.Bout_gO, 1)
    G.nslot_c = size(A.Sg, 1)
    G.lx      = A.plan !== nothing && A.plan.lx

    G.dBoutO   = _fg_csrdev(A.BoutO)
    G.dBout_gO = G.nslot_p > 0 ? _fg_csrdev(A.Bout_gO) : nothing
    G.dS       = G.nh      > 0 ? _fg_csrdev(A.S)       : nothing
    G.dSg      = G.nslot_c > 0 ? _fg_csrdev(A.Sg)      : nothing
    G.dgbp = G.nslot_p > 0 ? CUDA.zeros(Float64, G.nslot_p, neqs) : nothing
    G.dgbc = G.nslot_c > 0 ? CUDA.zeros(Float64, G.nslot_c, neqs) : nothing
    G.dsh  = G.nh > 0 ? CUDA.zeros(Float64, G.nh, neqs) : nothing

    # ---- the gather's received rows -> local points (A.glocal is the cache's gid list)
    gl = A.glocal
    crow = Int32[]
    for k = 1:length(gl)
        lip = _fg_loc(m.gip2ip, Int(gl[k]))
        if lip == 0
            G.nccwhy = "NCC gather: gid $(Int(gl[k])) has no local point"
            return nothing
        end
        push!(crow, Int32(lip))
    end
    tl, ptr, ent, w = _fg_csr(crow, Int32.(1:length(crow)))
    G.rtgt = _fg_icu(tl); G.rptr = _fg_icu(ptr); G.rent = _fg_icu(ent)
    G.rw1 = _fg_cu(w); G.rnt = length(tl)
    G.dC = CUDA.zeros(Float64, max(G.nslot_p, length(crow), 1)*neqs)
    G.hX = zeros(max(G.nslot_p, 1), neqs)

    # ---- the scatter's hanging rows (Sh is sorted unique) -> points
    if G.nh > 0
        tl2, ptr2, ent2, _ = _fg_csr(Int32.(A.Sh), Int32.(1:G.nh))
        G.stgt = _fg_icu(tl2); G.sptr = _fg_icu(ptr2); G.sent = _fg_icu(ent2)
        G.snt = length(tl2)
    end

    # ---- the scatter's received child values -> local points
    cgl = m.cgip_local
    drow = Int32[]
    for k = 1:length(cgl)
        lip = _fg_loc(m.gip2ip, Int(cgl[k]))
        if lip == 0
            G.nccwhy = "NCC scatter: gid $(Int(cgl[k])) has no local point"
            return nothing
        end
        push!(drow, Int32(lip))
    end
    tl3, ptr3, ent3, _ = _fg_csr(drow, Int32.(1:length(drow)))
    G.ctgt = _fg_icu(tl3); G.cptr = _fg_icu(ptr3); G.cent = _fg_icu(ent3)
    G.cnt = length(tl3); G.nrecv_c = length(drow)
    G.hY = zeros(max(G.nslot_c, 1), neqs)

    # ---- the orphan scatter (plan.lx): the same exchange the host ncf_orphan_scatter! runs
    if G.lx
        plan = A.plan
        G.disend = _fg_icu(plan.osend_ip)
        G.doipu  = _fg_icu(plan.oip_u)
        tl4, ptr4, ent4, w4 = _fg_csr(Int32.(plan.orecv_ip), Int32.(1:length(plan.orecv_ip)),
                                      plan.orecv_w)
        G.otgt = _fg_icu(tl4); G.optr = _fg_icu(ptr4); G.oent = _fg_icu(ent4)
        G.ow1 = _fg_cu(w4); G.ont = length(tl4)
        G.norecv = length(plan.orecv_ip)
        G.dOsend = CUDA.zeros(Float64, max(length(plan.osend_ip)*neqs, 1))
        G.hZ = zeros(max(length(plan.osend_ip), 1), neqs)
    end
    # received child values and received orphan values share this buffer; size it by BOTH
    # receive counts (the send side nslot_c says nothing about how much comes back)
    G.dC2 = CUDA.zeros(Float64, max(G.nslot_c, G.nrecv_c, G.norecv, 1)*neqs)

    G.ncc = true
    return nothing
end

#---------------------------------------------------------------------------------------
# DSS halo assembly (assemble_mpi! equivalent)
#---------------------------------------------------------------------------------------
function _fg_dss_setup!(G::FiltGPU, params)
    cache = params.g_dss_cache
    if cache === nothing || !FG_DSS[]
        G.dss = nothing
        return nothing
    end
    nq = G.neqs
    sr = copy(cache.active_send_ranks)
    rr = copy(cache.active_recv_ranks)
    soff = [0]; for o in sr; push!(soff, soff[end] + length(cache.send_i[o + 1])); end
    roff = [0]; for r in rr; push!(roff, roff[end] + length(cache.recv_idx_buffers[r + 1])); end
    send_cat = Int32[]; recvback_cat = Int32[]; recv_cat = Int32[]
    for o in sr
        append!(send_cat, Int32.(cache.send_i[o + 1]))
        append!(recvback_cat, Int32.(cache.recvback_idx_buffers[o + 1]))
    end
    for r in rr
        append!(recv_cat, Int32.(cache.recv_idx_buffers[r + 1]))
    end
    ns = soff[end]; nr = roff[end]
    # ordered add of the received slots at the owner: rank ascending, then position
    arow = Int32[]; apay = Int32[]
    for (k, r) in enumerate(rr)
        for (i, ii) in enumerate(cache.recv_idx_buffers[r + 1])
            push!(arow, Int32(ii)); push!(apay, Int32(roff[k] + i))
        end
    end
    tl, ptr, ent, w = _fg_csr(arow, apay)
    # ordered assign of the owner's sums back to every copy
    brow = Int32[]; bpay = Int32[]
    for (k, o) in enumerate(sr)
        for (i, ii) in enumerate(cache.recvback_idx_buffers[o + 1])
            push!(brow, Int32(ii)); push!(bpay, Int32(soff[k] + i))
        end
    end
    tlb, ptrb, entb, wb = _fg_csr(brow, bpay)
    G.dss = FGAsm(nq, sr, soff, rr, roff,
                  _fg_icu(send_cat), _fg_icu(recv_cat), _fg_icu(recvback_cat),
                  _fg_icu(ptr), _fg_icu(ent), _fg_icu(tl), _fg_cu(w),
                  _fg_icu(ptrb), _fg_icu(entb), _fg_icu(tlb),
                  CUDA.zeros(Float64, max(ns*nq, 1)), CUDA.zeros(Float64, max(nr*nq, 1)),
                  CUDA.zeros(Float64, max(nr*nq, 1)), CUDA.zeros(Float64, max(ns*nq, 1)),
                  zeros(max(ns, 1), nq), zeros(max(nr, 1), nq),
                  zeros(max(nr, 1), nq), zeros(max(ns, 1), nq),
                  [zeros((soff[k+1]-soff[k])*nq) for k = 1:length(sr)],
                  [zeros((roff[k+1]-roff[k])*nq) for k = 1:length(rr)],
                  [zeros((roff[k+1]-roff[k])*nq) for k = 1:length(rr)],
                  [zeros((soff[k+1]-soff[k])*nq) for k = 1:length(sr)],
                  ns, nr)
    G.hB = zeros(G.npoin, nq)
    return nothing
end

#---------------------------------------------------------------------------------------
# Launch helpers
#---------------------------------------------------------------------------------------
const FG_MAXTHREADS = 256

@inline function _fg_run!(nitems::Int, f, args...)
    nitems <= 0 && return nothing
    nb = cld(nitems, FG_MAXTHREADS)
    CUDA.@cuda threads = FG_MAXTHREADS blocks = nb f(args...)
    return nothing
end

#---------------------------------------------------------------------------------------
# The staged MPI pieces
#---------------------------------------------------------------------------------------

# The AMR gather beyond the local points: Bout_gO's rows (parent-ghost facets plus, when
# the plan has them, the orphan rows) -> host -> the plan's own SendReceiveCache -> the local
# points, exactly the exchange `_ncm_ghost_gather!` runs.
function _fg_ncm_gather!(G::FiltGPU, params)
    nq = G.neqs
    nrow = G.nslot_p
    # the exchange itself is always run: a rank with no parent-ghost rows of its own may still
    # be the one the other ranks' children send to (it would never receive otherwise)
    nrow > 0 && copyto!(G.hX, G.dgbp)
    C = send_and_receive_cols!(G.ncm.gcache, @view G.hX[1:nrow, :])
    nrc = size(C, 1)
    if nrc > 0
        copyto!(G.dC, 1, vec(C), 1, nrc*nq)
        _fg_run!(G.rnt*nq, _fg_kc_rowadd!, G.dB, G.dC, G.rptr, G.rent, G.rw1, G.rtgt,
                 G.rnt, G.npoin, nrc, nq)
    end
    return nothing
end

# The AMR scatter, through the shared maps: all reads come from the PRE-scatter values
# (`S` = the hanging rows, `Sg` = the ghost children's rows), then the rows are assigned,
# then the same orphan exchange `ncf_orphan_scatter!` runs -- the order of `_ncm_scatter!`.
function _fg_ncm_scatter!(G::FiltGPU, params)
    nq = G.neqs
    A  = G.ncm
    G.nh > 0      && mul!(G.dsh,  G.dS,  G.dB)
    G.nslot_c > 0 && mul!(G.dgbc, G.dSg, G.dB)
    if G.nh > 0
        _fg_run!(G.snt*nq, _fg_kc_rowset!, G.dB, G.dsh, G.sptr, G.sent, G.stgt,
                 G.snt, G.npoin, G.nh, nq)
    end
    # exchanges are always run (even with no rows of this rank's own to send): the partner
    # rank may be waiting for them
    G.nslot_c > 0 && copyto!(G.hY, 1, G.dgbc, 1, G.nslot_c*nq)
    C = send_and_receive_cols!(params.cache_ghost_c, @view G.hY[1:G.nslot_c, :])
    nrc = size(C, 1)
    if nrc > 0
        copyto!(G.dC2, 1, vec(C), 1, nrc*nq)
        _fg_run!(G.cnt*nq, _fg_kc_rowset!, G.dB, G.dC2, G.cptr, G.cent, G.ctgt,
                 G.cnt, G.npoin, nrc, nq)
    end
    # orphans (plan.lx)
    if G.lx
        plan = A.plan
        no = length(plan.osend_ip)
        if no > 0
            _fg_run!(no*nq, _fg_kc_pack!, G.dOsend, G.dB, G.disend, no, G.npoin, nq)
            copyto!(G.hZ, 1, G.dOsend, 1, no*nq)
        end
        C = send_and_receive_cols!(plan.ocache, @view G.hZ[1:no, :])
        nrc = size(C, 1)
        nrc > 0 && copyto!(G.dC2, 1, vec(C), 1, nrc*nq)
        nu = length(plan.oip_u)
        nu > 0 && _fg_run!(nu*nq, _fg_kc_zero_rows!, G.dB, G.doipu, nu, G.npoin, nq)
        if nrc > 0 && G.ont > 0
            _fg_run!(G.ont*nq, _fg_kc_rowadd!, G.dB, G.dC2, G.optr, G.oent,
                     G.ow1, G.otgt, G.ont, G.npoin, nrc, nq)
        end
    end
    return nothing
end

# the DSS halo exchange (packed shared rows), the device equivalent of assemble_mpi!
function _fg_dss_exchange!(G::FiltGPU, A::FGAsm)
    nq = A.nq; np_ = G.npoin; ns = A.ns; nr = A.nr
    # ---- phase 1: non-owner copies -> owners
    if ns > 0
        _fg_run!(ns*nq, _fg_kc_pack!, A.dsend, G.dB, A.send_cat, ns, np_, nq)
        copyto!(A.hsend, A.dsend)
        for (k, o) in enumerate(A.sranks)
            b = A.sbuf[k]; n = A.soff[k+1] - A.soff[k]
            @inbounds for j = 1:nq, i = 1:n
                b[(i-1)*nq + j] = A.hsend[A.soff[k] + i, j]
            end
        end
    end
    _fg_tr("dss phase 1: ns=", ns, " -> ", length(A.sranks), " ranks, nr=", nr,
           " <- ", length(A.rranks), " ranks")
    reqs = MPI.Request[]
    for (k, o) in enumerate(A.sranks)
        n = A.soff[k+1] - A.soff[k]
        n > 0 && push!(reqs, MPI.Isend(view(A.sbuf[k], 1:n*nq), o, 71, G.comm))
    end
    for (k, r) in enumerate(A.rranks)
        n = A.roff[k+1] - A.roff[k]
        n > 0 && push!(reqs, MPI.Irecv!(view(A.rbuf[k], 1:n*nq), r, 71, G.comm))
    end
    MPI.Waitall(reqs)
    _fg_tr("dss phase 1 exchange done")
    if nr > 0
        for (k, r) in enumerate(A.rranks)
            b = A.rbuf[k]; n = A.roff[k+1] - A.roff[k]
            @inbounds for j = 1:nq, i = 1:n
                A.hrecv[A.roff[k] + i, j] = b[(i-1)*nq + j]
            end
        end
        copyto!(A.drecv, A.hrecv)
        _fg_run!(length(A.rtgt)*nq, _fg_kc_rowadd!, G.dB, A.drecv, A.rptr, A.rent, A.rw1,
                 A.rtgt, length(A.rtgt), np_, nr, nq)
    end
    # ---- phase 2: the owners' sums -> every copy
    if nr > 0
        # the owner's sums live at the rows the phase-1 add wrote, i.e. the recv rows
        _fg_run!(nr*nq, _fg_kc_pack!, A.dsend2, G.dB, A.recv_cat, nr, np_, nq)
        copyto!(A.hsend2, A.dsend2)
        for (k, r) in enumerate(A.rranks)
            b = A.sbsbuf[k]; n = A.roff[k+1] - A.roff[k]
            @inbounds for j = 1:nq, i = 1:n
                b[(i-1)*nq + j] = A.hsend2[A.roff[k] + i, j]
            end
        end
    end
    reqs = MPI.Request[]
    for (k, r) in enumerate(A.rranks)
        n = A.roff[k+1] - A.roff[k]
        n > 0 && push!(reqs, MPI.Isend(view(A.sbsbuf[k], 1:n*nq), r, 72, G.comm))
    end
    for (k, o) in enumerate(A.sranks)
        n = A.soff[k+1] - A.soff[k]
        n > 0 && push!(reqs, MPI.Irecv!(view(A.rbbuf[k], 1:n*nq), o, 72, G.comm))
    end
    MPI.Waitall(reqs)
    _fg_tr("dss phase 2 exchange done")
    if ns > 0
        for (k, o) in enumerate(A.sranks)
            b = A.rbbuf[k]; n = A.soff[k+1] - A.soff[k]
            @inbounds for j = 1:nq, i = 1:n
                A.hrecv2[A.soff[k] + i, j] = b[(i-1)*nq + j]
            end
        end
        copyto!(A.drecv2, A.hrecv2)
        _fg_run!(length(A.btgt)*nq, _fg_kc_rowset!, G.dB, A.drecv2, A.bptr, A.bent, A.btgt,
                 length(A.btgt), np_, ns, nq)
    end
    return nothing
end

# the debug / fallback DSS: the whole point array through the host assembler
function _fg_dss_host!(G::FiltGPU, cache)
    G.hB === nothing && (G.hB = zeros(G.npoin, G.neqs))
    copyto!(G.hB, G.dB)
    assemble_mpi!(G.hB, cache)
    copyto!(G.dB, G.hB)
    return nothing
end

#---------------------------------------------------------------------------------------
# Per-call small uploads
#---------------------------------------------------------------------------------------
function _fg_upload_matrices!(G::FiltGPU, params)
    fx = params.fx; fyt = params.fy_t; fzt = params.fz_t
    if G.fx_h != fx
        G.fx_h = Float64.(fx);  copyto!(G.dfx,  vec(G.fx_h))
    end
    if G.fyt_h != fyt
        G.fyt_h = Float64.(fyt); copyto!(G.dfyt, vec(G.fyt_h))
    end
    if G.fzt_h != fzt
        G.fzt_h = Float64.(fzt); copyto!(G.dfzt, vec(G.fzt_h))
    end
    FXY = FILTER_XY[]
    if FXY === nothing
        if G.fxy_on
            G.fxy_on = false
            G.dh = G.dfx; G.dht = G.dfyt; G.doo = G.dfx; G.dot = G.dfyt
            fill!(G.ddv, Int32(0))
        end
        return nothing
    end
    if !G.fxy_on
        # the per-element pair was (re)built after the setup: give it its own buffers and
        # recompute the direction selector
        G.fxy_on = true
        G.dh  = CUDA.zeros(Float64, G.ngl2); G.dht = CUDA.zeros(Float64, G.ngl2)
        G.doo = CUDA.zeros(Float64, G.ngl2); G.dot = CUDA.zeros(Float64, G.ngl2)
        G.h_h = nothing; G.ht_h = nothing; G.o_h = nothing; G.ot_h = nothing
        ddv = fill(Int32(0), G.nelem)
        z = params.mesh.z; conn = params.mesh.connijk
        @inbounds for e = 1:G.nelem
            ddv[e] = Int32(_elem_vertical_dir(conn, z, e, G.ngl))
        end
        copyto!(G.ddv, ddv)
    end
    if G.h_h != FXY.h
        G.h_h = Float64.(FXY.h);   copyto!(G.dh,  vec(G.h_h))
    end
    if G.ht_h != FXY.h_t
        G.ht_h = Float64.(FXY.h_t); copyto!(G.dht, vec(G.ht_h))
    end
    if G.o_h != FXY.o
        G.o_h = Float64.(FXY.o);   copyto!(G.doo, vec(G.o_h))
    end
    if G.ot_h != FXY.o_t
        G.ot_h = Float64.(FXY.o_t); copyto!(G.dot, vec(G.ot_h))
    end
    return nothing
end

#---------------------------------------------------------------------------------------
# One filter application (repeat applications included)
#---------------------------------------------------------------------------------------
# The device work of one filter application: `du` is the flat device state (updated in place).
function _fg_apply!(G::FiltGPU, du, params, npoin::Int, nelem::Int, ngl::Int, neqs::Int,
                    ladapt::Bool, repeat::Int)
    n = npoin*neqs
    t0 = time_ns()
    for rep = 1:repeat
        fill!(G.dB, 0.0)
        # ---- 1. per-element tensor filter -> the element array
        CUDA.@cuda threads = (ngl, ngl, ngl) blocks = nelem _fg_kc_elem!(
            G.db, du, G.dqe, G.dconn, G.dJe, G.dω, G.dfx, G.dfyt, G.dfzt,
            G.dh, G.dht, G.doo, G.dot, G.ddv, G.dmask,
            ngl, G.ngl2, G.ngl3, nelem, neqs, npoin)
        FG_TIME[] && _fg_tick!(2, t0)
        t0 = time_ns()

        # ---- 2. AMR gather (JEXPRESSO_FILTER_GPU_NCC=1): the shared SchurNCMats maps.
        # `BoutO` is DSS_rhs! + DSS_nc_gather_rhs! on the element array in one SpMM;
        # `Bout_gO` is the parent-ghost / orphan row block that goes through the plan's cache.
        if ladapt && G.ncc && G.hasnc
            mul!(G.dB, G.dBoutO, G.db)
            G.dBout_gO === nothing || mul!(G.dgbp, G.dBout_gO, G.db)
            _fg_ncm_gather!(G, params)
        end
        FG_TIME[] && _fg_tick!(3, t0)
        t0 = time_ns()

        _fg_tr("element filter launched")
        # ---- 3. element -> point assembly (DSS_rhs!), conforming path only -- on an AMR
        #        mesh `BoutO` above has already done it
        if !(ladapt && G.ncc && G.hasnc)
            _fg_run!(n, _fg_kc_asm!, G.dB, G.db, G.aptr, G.aent, npoin, neqs, G.nE)
        end
        _fg_tr("element -> point assembly launched")
        FG_TIME[] && _fg_tick!(4, t0)
        t0 = time_ns()

        _fg_tr("entering the DSS halo assembly")
        # ---- 4. DSS halo assembly (DSS_global_RHS!)
        if G.dss !== nothing
            _fg_dss_exchange!(G, G.dss)
        elseif params.g_dss_cache !== nothing
            _fg_dss_host!(G, params.g_dss_cache)
        end
        FG_TIME[] && _fg_tick!(5, t0)
        t0 = time_ns()

        _fg_tr("DSS halo assembly done")
        # ---- 5. divide by the (lumped) mass matrix
        _fg_run!(n, _fg_kc_minv!, G.dB, G.dMinv, npoin, neqs)
        FG_TIME[] && _fg_tick!(6, t0)
        t0 = time_ns()

        # ---- 6. AMR scatter (the shared S / Sg maps + the orphan plan)
        if ladapt && G.ncc && G.hasnc
            _fg_ncm_scatter!(G, params)
        end
        FG_TIME[] && _fg_tick!(7, t0)
        t0 = time_ns()

        # ---- 7. tail: u = B (+ qe on the deviation fields).  Inside the repetition loop,
        # because a second application has to start from the filtered state.
        _fg_run!(n, _fg_kc_tail!, du, G.dB, G.dqe, G.dmask, npoin, neqs)
    end
    return nothing
end


function _filter_gpu_step!(u, params, t; ladapt::Bool = false, repeat::Int = 1)
    t0    = time_ns()
    npoin = Int(params.mesh.npoin); nelem = Int(params.mesh.nelem)
    ngl   = Int(params.mesh.ngl);   neqs  = Int(params.neqs)
    n = npoin*neqs

    # ---- persistent state (rebuilt when the mesh is replaced, e.g. by AMR)
    G = FILT_GPU[]
    if G === nothing || G.npoin != npoin || G.nelem != nelem || G.ngl != ngl || G.neqs != neqs ||
       G.id_conn !== params.mesh.connijk || G.id_Je !== params.metrics.Je ||
       G.id_Minv !== params.Minv || G.id_qe !== params.qp.qe
        G = nothing                       # drop the old generation before the rebuild
        _fg_drop_state!()                 # ... and release its device memory (see _fg_drop_state!)
        G = _fg_setup!(params, npoin, nelem, ngl, neqs)
        G.id_conn = params.mesh.connijk; G.id_Je = params.metrics.Je
        G.id_Minv = params.Minv;         G.id_qe = params.qp.qe
    end
    # The AMR maps are the shared SchurNCMats.  When they cannot be built, step aside for
    # the WHOLE filter -- there is deliberately no second, hand-written NCC path here (see
    # the header); a clear fallback is better than a duplicate nobody exercises.
    if ladapt && G.hasnc && !_fg_ncc_unanimous(G)
        if !FG_WARNED[]
            FG_WARNED[] = true
            @warn "JEXPRESSO_FILTER_GPU_NCC=1 but the device AMR maps are unavailable -- " *
                  "$(G.nccwhy). Using the host filter! (this warning is printed once)."
        end
        return false
    end
    FG_TIME[] && _fg_tick!(1, t0)
    t0 = time_ns()

    # ---- per-call tiny uploads: the 1D and per-element matrices, the :filter_dev_eqs mask
    _fg_upload_matrices!(G, params)
    devr = get(params.inputs, :filter_dev_eqs, 1:neqs)
    mk = zeros(Int32, neqs)
    for m in devr
        (1 <= m <= neqs) && (mk[m] = Int32(1))
    end
    if G.mask_h === nothing || G.mask_h != mk
        copyto!(G.dmask, mk)
        G.mask_h = mk
    end

    chk = FG_CHECK[] > FG_CHECKED[]
    usave = chk ? copy(u) : nothing

    # ---- upload the state (the one H2D of the path)
    if FG_PIN[]
        copyto!(G.hstage, 1, u, 1, n); copyto!(G.du, G.hstage)
    else
        copyto!(G.du, 1, u, 1, n)
    end
    du = G.du
    FG_TIME[] && _fg_tick!(1, t0)
    t0 = time_ns()

    _fg_tr("setup ok (npoin=", npoin, " nelem=", nelem, " ngl=", ngl, " neqs=", neqs,
           " nfac=", G.nfac, " ncc=", G.ncc, " dss=", G.dss !== nothing, ")")
    _fg_apply!(G, du, params, npoin, nelem, ngl, neqs, ladapt, repeat)

    _fg_tr("repetitions done, downloading")
    # ---- 8. bring the state back (the one D2H of the path)
    if FG_PIN[]
        copyto!(G.hstage, G.du); copyto!(u, 1, G.hstage, 1, n)
    else
        copyto!(u, 1, G.du, 1, n)
    end
    if FG_UAUX[] && length(params.uaux) >= n
        _fg_run!(n, _fg_kc_cp!, G.duaux, G.du, n)
        if FG_PIN[]
            copyto!(G.hstage2, G.duaux); copyto!(params.uaux, 1, G.hstage2, 1, n)
        else
            copyto!(params.uaux, 1, G.duaux, 1, n)
        end
    end
    FG_TIME[] && _fg_tick!(8, t0)

    # ---- optional parity check against the host filter (same input, same repetitions)
    if chk
        ud = copy(u)
        copyto!(u, usave)
        for _ = 1:repeat
            reset_filters!(params)
            filter!(u, params, t, params.uaux, params.mesh.connijk, params.metrics.Je,
                    params.SD, params.SOL_VARS_TYPE; ladapt = ladapt)
        end
        dmax = 0.0; imax = 0
        for m = 1:neqs
            dm = 0.0
            for ip = 1:npoin
                d = abs(u[(m-1)*npoin + ip] - ud[(m-1)*npoin + ip])
                d > dm && (dm = d)
            end
            sc = 0.0
            for ip = 1:npoin
                sc = max(sc, abs(ud[(m-1)*npoin + ip]))
            end
            if dm > 0
                @printf(" [filter gpu check] call %d eq %d: max |dev - host| = %.3e (rel %.3e)\n",
                        FG_CHECKED[] + 1, m, dm, dm/max(sc, 1e-300))
            end
            dm > dmax && (dmax = dm; imax = m)
        end
        @printf(" [filter gpu check] call %d: max |dev - host| = %.3e (eq %d), %s\n",
                FG_CHECKED[] + 1, dmax, imax, dmax == 0.0 ? "BITWISE IDENTICAL" : "")
        flush(stdout)
        FG_CHECKED[] += 1
        # continue with the device result, and keep the host mirror consistent with it
        copyto!(u, ud)
        if FG_UAUX[] && length(params.uaux) >= n
            u2uaux!(@view(params.uaux[:, :]), u, neqs, npoin)
        end
    end

    _fg_tr("upload/download done")
    FG_TRACE_CALL[] += 1
    FG_NCALL[] += 1
    if FG_TIME[] && (FG_NCALL[] <= 3 || FG_NCALL[] == FG_TIME_EVERY[])
        v = 1e3 .* FG_PHASE ./ max(FG_NCALL[], 1)
        dtn = FG_NCALL[] - FG_LASTN[]
        d = dtn > 0 ? 1e3 .* (FG_PHASE .- FG_LAST) ./ dtn : zeros(10)
        @printf(" [filter gpu split] %d calls, ms: up %.2f elem %.2f ncc %.2f asm %.2f dss %.2f minv %.2f nccsc %.2f down %.2f | this interval: up %.2f elem %.2f ncc %.2f asm %.2f dss %.2f minv %.2f nccsc %.2f down %.2f total %.2f\n",
                FG_NCALL[], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8],
                d[1], d[2], d[3], d[4], d[5], d[6], d[7], d[8], sum(d))
        FG_LAST .= FG_PHASE; FG_LASTN[] = FG_NCALL[]
        flush(stdout)
    end
    return true
end

#---------------------------------------------------------------------------------------
# Device-state entry point (JEXPRESSO_STATE_DEV=1): `u_dev` is the flat device state
# (length neqs*npoin, the same layout as `u`), so *no* state copy crosses PCIe.  The RHS's
# device context (rhs_device.jl `_RHS_CTX`) is fed on the device too, so the host
# `params.uaux` mirror is not needed either -- unless the context is absent, in which case the
# mirror is written from the device (one D2H) so the host readers stay correct.
#---------------------------------------------------------------------------------------
function _filter_gpu_state_step!(u_dev, params, t, dt = nothing;
                                 ladapt::Bool = false, repeat::Int = -1)
    # exactly the bookkeeping ark_step_filter! does before it applies the filter: fold the 1D
    # matrices to their AMR/dt power (idempotent) and resolve the repetition count
    _ark_fold_filter!(params, dt)
    ARK_FILTER_REPEAT[] < 0 &&
        (ARK_FILTER_REPEAT[] = parse(Int, get(ENV, "JEXPRESSO_IMEX_FILTER_REPEAT", "1")))
    rep = repeat > 0 ? repeat : max(1, ARK_FILTER_REPEAT[])
    npoin = Int(params.mesh.npoin); nelem = Int(params.mesh.nelem)
    ngl   = Int(params.mesh.ngl);   neqs  = Int(params.neqs)
    n = npoin*neqs
    G = FILT_GPU[]
    if G === nothing || G.npoin != npoin || G.nelem != nelem || G.ngl != ngl || G.neqs != neqs ||
       G.id_conn !== params.mesh.connijk || G.id_Je !== params.metrics.Je ||
       G.id_Minv !== params.Minv || G.id_qe !== params.qp.qe
        G = nothing                       # drop the old generation before the rebuild
        _fg_drop_state!()                 # ... and release its device memory (see _fg_drop_state!)
        G = _fg_setup!(params, npoin, nelem, ngl, neqs)
        G.id_conn = params.mesh.connijk; G.id_Je = params.metrics.Je
        G.id_Minv = params.Minv;         G.id_qe = params.qp.qe
    end
    # see _filter_gpu_step!: no second NCC path, the whole filter steps aside
    if ladapt && G.hasnc && !_fg_ncc_unanimous(G)
        if !FG_WARNED[]
            FG_WARNED[] = true
            @warn "JEXPRESSO_FILTER_GPU_NCC=1 but the device AMR maps are unavailable -- " *
                  "$(G.nccwhy). Using the host filter! (this warning is printed once)."
        end
        return false
    end
    _fg_upload_matrices!(G, params)
    devr = get(params.inputs, :filter_dev_eqs, 1:neqs)
    mk = zeros(Int32, neqs)
    for m in devr
        (1 <= m <= neqs) && (mk[m] = Int32(1))
    end
    if G.mask_h === nothing || G.mask_h != mk
        copyto!(G.dmask, mk)
        G.mask_h = mk
    end
    _fg_tr("state entry: setup ok (npoin=", npoin, " neqs=", neqs, " repeat=", rep, ")")
    _fg_apply!(G, u_dev, params, npoin, nelem, ngl, neqs, ladapt, rep)
    # keep the RHS's device uaux context current without touching the host
    fed = false
    if FG_UAUX[] && isdefined(@__MODULE__, :_RHS_CTX)
        c = _RHS_CTX[]
        if c !== nothing && length(c.Q) == n && c.Q isa CUDA.CuArray
            _fg_run!(n, _fg_kc_cp!, c.Q, u_dev, n)
            _RHS_CTX_FRESH[] = true
            fed = true
        end
    end
    if !fed && FG_UAUX[] && length(params.uaux) >= n
        _fg_run!(n, _fg_kc_cp!, G.duaux, u_dev, n)
        if FG_PIN[]
            copyto!(G.hstage2, G.duaux); copyto!(params.uaux, 1, G.hstage2, 1, n)
        else
            copyto!(params.uaux, 1, G.duaux, 1, n)
        end
    end
    FG_TRACE_CALL[] += 1
    FG_NCALL[] += 1
    _fg_tr("state entry done (rhs uaux ctx fed: ", fed, ")")
    return true
end

function _filter_gpu_state_try!(u_dev, params, t, dt = nothing;
                                ladapt::Bool = false, repeat::Int = -1)
    ok, why = _fg_supported_state(params, u_dev)
    if !ok
        if !FG_WARNED[]
            FG_WARNED[] = true
            @warn "JEXPRESSO_FILTER_GPU=1 but the device filter cannot run this case -- $why. " *
                  "Using the host filter! (this warning is printed once)."
        end
        return false
    end
    return _filter_gpu_state_step!(u_dev, params, t, dt; ladapt = ladapt, repeat = repeat)
end

function _fg_supported_state(params, u_dev)
    ok, why = _fg_supported(params, nothing)
    ok || return ok, why
    u_dev isa CUDA.CuArray || return false, "the device state is not a CuArray"
    return true, ""
end

#---------------------------------------------------------------------------------------
# The entry point ark_step_filter! calls.  Returns true when the device path ran.
#---------------------------------------------------------------------------------------
function _filter_gpu_try!(u, params, t; ladapt::Bool = false, repeat::Int = 1)
    ok, why = _fg_supported(params, u)
    if !ok
        if !FG_WARNED[]
            FG_WARNED[] = true
            @warn "JEXPRESSO_FILTER_GPU=1 but the device filter cannot run this case -- $why. " *
                  "Using the host filter! (this warning is printed once)."
        end
        return false
    end
    return _filter_gpu_step!(u, params, t; ladapt = ladapt, repeat = repeat)
end

function _fg_supported(params, u)
    params.SD isa NSD_3D || return false, "not a 3D case"
    params.SOL_VARS_TYPE isa TOTAL || return false, "the filter is not ::TOTAL"
    (u === nothing || u isa Vector{Float64}) ||
        return false, "the state is not a host Vector{Float64}"
    params.Minv isa AbstractVector ||
        return false, "a dense :Minv needs the host matvec (divide_by_mass_matrix!)"
    UPPER_FILTER[] === nothing ||
        return false, ":lfilter_upper (DBG_FUP=1) is implemented on the host only"
    MOMENTUM_Z_FILTER[] === nothing ||
        return false, "momentum_z_filter (DBG_MOMZ_FILTER=1) is implemented on the host only"
    Int(params.mesh.ngl) <= 8 || return false, "ngl > 8"
    if !FG_NCC[]
        # the facet lists are per rank (and mutually exclusive); reduce so every rank
        # agrees on the branch -- the host filter and the device exchanges are both collective
        mnc = params.mesh
        anync = MPI.Allreduce(length(mnc.non_conforming_facets) +
                              length(mnc.non_conforming_facets_parents_ghost) +
                              length(mnc.non_conforming_facets_children_ghost),
                              MPI.MAX, get_mpi_comm()) > 0
        anync && return false, "this mesh has non-conforming facets and the device NCC " *
                      "path is not enabled (JEXPRESSO_FILTER_GPU_NCC=1 runs it through the " *
                      "shared SchurNCMats maps; off by default)"
    end
    return true, ""
end

# install the implementation for ark_step_filter!
FILTER_GPU_IMPL[] = _filter_gpu_try!
FILTER_GPU_STATE_IMPL[] = _filter_gpu_state_try!
