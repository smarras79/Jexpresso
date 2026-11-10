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

 The host order of every accumulation is reproduced, which is what makes the device result
 equal to the host result (JEXPRESSO_FILTER_GPU_CHECK=n measures it, see below):

   * element tensor filter: one block per element, one thread per node, and each thread runs
     the same `for l = 1:ngl` sum in ascending l as `_filter_elem_3d!`, so every FMA rounds
     identically.  No atomics anywhere.
   * element -> point assembly: the host `DSS_rhs!` accumulates, for each (point, equation),
     the elements in ascending element index.  A *point-CSR* built at setup holds each
     point's elements in that order and one thread walks one (point, equation) row.
   * NCC gather: the host accumulates on two levels -- per facet an inner sum over the facet's
     child nodes (`M_gatter_tmp[j] += Lt1*Lt2*Mg[i]`, i ascending), then
     `M[IPp[j]] += M_gatter_tmp[j]` in facet order.  Both levels are reproduced (the inner
     sums into a (facet, facet-node) scratch, then per-target CSR rows in facet order).
   * NCC scatter, mass divide, tail: per (point, equation) rows, same expression order.
   * DSS halo assembly (`assemble_mpi!`): packed to the shared rows only, but the same two
     phases, the same add/assign order (rank ascending, then position) and the same message
     layout.

 `JEXPRESSO_FILTER_GPU_CHECK=n` runs the host filter as well for the first n calls, on a copy
 of the input state, prints the max |device - host| per equation and then *keeps the device
 result*, so the parity claim is measured rather than asserted.

 ## Fallbacks (host path, one warning)

 The device path is skipped -- and `filter!` runs exactly as before -- for `:lfilter_upper`
 (UPPER_FILTER[] != nothing), `momentum_z_filter` (MOMENTUM_Z_FILTER[] != nothing), a dense
 :Minv, a state that is not a host Vector{Float64}, ngl > 8, or (for the NCC part) a mesh
 whose hanging-facet scatter has a child node that is also a parent of another facet.

 ## Env

   JEXPRESSO_FILTER_GPU=1        the whole filter on the device (default 0 = host, untouched)
   JEXPRESSO_FILTER_GPU_TIME=1   per-phase device timings (printed every 50 calls and the
                                 first 3)
   JEXPRESSO_FILTER_GPU_CHECK=n  compare against the host filter for the first n calls
   JEXPRESSO_FILTER_GPU_NCC=0    keep the NCC gather/scatter on the host side of the device
                                 path (debug; the NCC terms are then added by the host routines)
   JEXPRESSO_FILTER_GPU_DSS=0    stage the whole point array through the host assembler
                                 instead of the packed shared-row exchange (debug)
   JEXPRESSO_FILTER_GPU_UAUX=0   do not refresh the host params.uaux mirror after the filter
   JEXPRESSO_FILTER_GPU_PIN=0    do not stage u through page-locked memory
==========================================================================================#

#---------------------------------------------------------------------------------------
# switches and phase timers
#---------------------------------------------------------------------------------------
const FG_TIME        = Ref(get(ENV, "JEXPRESSO_FILTER_GPU_TIME", "0") == "1")
const FG_TIME_EVERY  = Ref(parse(Int, get(ENV, "JEXPRESSO_FILTER_GPU_TIME_EVERY", "50")))
# The device NCC gather/scatter is implemented (kernels + host-staged MPI) and its synthetic
# unit test (tools/filter_gpu_step_test.jl --ncc) is the only validation it has so far: it has
# NOT yet been checked against the host DSS_nc_gather_rhs!/DSS_nc_scatter_rhs_cols! on a mesh
# that really carries hanging facets.  Until it is, the default is to keep such meshes on the
# *host* filter entirely (JEXPRESSO_FILTER_GPU_NCC=0): the whole-filter fallback in
# _fg_supported is what makes that safe, because a partially applied NCC would be silently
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
# element array.  Layouts:
#   db[m + neqs*(e-1 + nelem*(n-1))],  n = i + ngl*(j-1) + ngl^2*(k-1)   (element fastest)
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
        @inbounds db[m + neqs*dbase] = acc * ωi * ωj * ωk * Je
    end
    return nothing
end

# --- 2. element -> point assembly (DSS_rhs!) -------------------------------------------
function _fg_kc_asm!(dB, db, aptr, aent, npoin::Int, neqs::Int)
    g = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    g > npoin*neqs && return nothing
    m  = (g - 1) ÷ npoin + 1
    ip = g - (m - 1)*npoin
    acc = @inbounds dB[g]
    for k = Int(aptr[ip]):Int(aptr[ip+1])-1
        @inbounds acc += db[m + neqs*Int(aent[k])]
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

# --- 6. NCC: per-facet inner sums ------------------------------------------------------
# s[(jj-1) + ngl2*(idx-1) + nsrc*(m-1)] = sum over the child nodes i of facet idx, in
# ascending i (the host's `for i2; for i1`), of Lt1[j1,i1]*Lt2[j2,i2]*Mel[i].
function _fg_kc_ncsum!(ds, db, dfacbase, dmask_f, dinterp, dhalf, nsrc::Int, ngl::Int,
                       ngl2::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > nsrc*neqs && return nothing
    m   = (t - 1) ÷ nsrc + 1
    r   = t - (m - 1)*nsrc
    idx = (r - 1) ÷ ngl2 + 1
    jj  = r - (idx - 1)*ngl2
    j1  = (jj - 1) % ngl + 1
    j2  = (jj - 1) ÷ ngl + 1
    h1  = Int(dhalf[idx])
    h2  = Int(dhalf[nsrc + idx])
    b0  = ngl2*(idx - 1)
    hm  = ngl*ngl
    acc = 0.0
    for i2 = 1:ngl, i1 = 1:ngl
        ii = i1 + ngl*(i2 - 1)
        Int(dmask_f[b0 + ii]) != 0 && continue
        w = @inbounds dinterp[i1 + ngl*(j1-1) + hm*(h1-1)] *
                      dinterp[i2 + ngl*(j2-1) + hm*(h2-1)]
        @inbounds acc += w * db[Int(dfacbase[b0 + ii])*neqs + m]
    end
    @inbounds ds[r + nsrc*(m-1)] = acc
    return nothing
end

# --- 7. ordered row accumulation (the gather's workhorse) ------------------------------
# One thread per (target row, equation); the CSR entries are walked in order, so the
# rounding sequence is the host's.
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

# --- 8. ordered row assignment (last writer wins, as in the host `for idx` loops) ------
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

# --- 9. NCC: the sub-buffer of contributions no facet of their own cell gathers -------
function _fg_kc_unc!(dsub, db, uptr, uent, nsub::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > nsub*neqs && return nothing
    m  = (t - 1) ÷ nsub + 1
    s  = t - (m - 1)*nsub
    acc = 0.0
    for k = Int(uptr[s]):Int(uptr[s+1])-1
        @inbounds acc += db[Int(uent[k])*neqs + m]
    end
    @inbounds dsub[s + nsub*(m-1)] = acc
    return nothing
end

# --- 10. NCC scatter: hanging child nodes from their parent facet ---------------------
# The host writes M[IPc_list[i,idx]] for every facet in ascending idx, so the last facet that
# reaches a child node wins (dscat_facet); the sum over the parent facet's nodes is in
# ascending jj, as in the host loop.
function _fg_kc_scat!(dM, dIPp, dscat_facet, dscat_ih, dinterp, dhalf, nfac::Int,
                      npoin::Int, ngl::Int, ngl2::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > npoin*neqs && return nothing
    m  = (t - 1) ÷ npoin + 1
    ip = t - (m - 1)*npoin
    idx = Int(dscat_facet[ip])
    idx == 0 && return nothing
    ih  = Int(dscat_ih[ip])
    i1  = (ih - 1) % ngl + 1
    i2  = (ih - 1) ÷ ngl + 1
    h1  = Int(dhalf[idx])
    h2  = Int(dhalf[nfac + idx])
    b0  = ngl2*(idx - 1)
    hm  = ngl*ngl
    acc = 0.0
    for j2 = 1:ngl, j1 = 1:ngl
        w = @inbounds dinterp[i1 + ngl*(j1-1) + hm*(h1-1)] *
                      dinterp[i2 + ngl*(j2-1) + hm*(h2-1)]
        @inbounds acc += w * dM[Int(dIPp[b0 + j1 + ngl*(j2-1)]) + npoin*(m-1)]
    end
    @inbounds dM[ip + npoin*(m-1)] = acc
    return nothing
end

# --- 11. NCC scatter: the ghost children's interpolation, into the send buffer --------
function _fg_kc_scatg!(dG, dM, dIPp_cg, dhalf_cg, ncg::Int, ngl::Int, ngl2::Int, neqs::Int,
                       npoin::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > ncg*ngl2*neqs && return nothing
    m   = (t - 1) ÷ (ncg*ngl2) + 1
    r   = t - (m - 1)*(ncg*ngl2)
    idx = (r - 1) ÷ ngl2 + 1
    ii  = r - (idx - 1)*ngl2
    i1  = (ii - 1) % ngl + 1
    i2  = (ii - 1) ÷ ngl + 1
    h1  = Int(dhalf_cg[idx])
    h2  = Int(dhalf_cg[ncg + idx])
    b0  = ngl2*(idx - 1)
    hm  = ngl*ngl
    acc = 0.0
    for j2 = 1:ngl, j1 = 1:ngl
        w = @inbounds dinterp[i1 + ngl*(j1-1) + hm*(h1-1)] *
                      dinterp[i2 + ngl*(j2-1) + hm*(h2-1)]
        @inbounds acc += w * dM[Int(dIPp_cg[b0 + j1 + ngl*(j2-1)]) + npoin*(m-1)]
    end
    @inbounds dG[r + ncg*ngl2*(m-1)] = acc
    return nothing
end

# --- 12. the gather's orphan rows (plan.lx): X[npg + x] = orph_w[x] * B[orph_s[x]] ----
function _fg_kc_xbuf!(dX, dB, dw, dt, nrow0::Int, no::Int, npoin::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > no*neqs && return nothing
    m = (t - 1) ÷ no + 1
    x = t - (m - 1)*no
    @inbounds dX[nrow0 + x + (nrow0 + no)*(m-1)] = dw[x] * dB[Int(dt[x]) + npoin*(m-1)]
    return nothing
end

# --- 13. gather rows into the packed staging buffer (hstage[k, m] = dsrc[idx[k], m]) --
function _fg_kc_pack!(dh, dsrc, didx, n::Int, nsrc::Int, neqs::Int)
    t = (Int(blockIdx().x) - 1) * Int(blockDim().x) + Int(threadIdx().x)
    t > n*neqs && return nothing
    m = (t - 1) ÷ n + 1
    k = t - (m - 1)*n
    @inbounds dh[k + n*(m-1)] = dsrc[Int(didx[k]) + nsrc*(m-1)]
    return nothing
end

# --- 14. zero a list of rows of a point array -----------------------------------------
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
# The node ordering of a facet, matching the IPc_list / IPp_list / Mg convention: the
# flattened facet grid runs with the first in-facet direction fastest.
function _fg_facet_nodes(fid::Int, ngl::Int)
    out = Vector{Int32}(undef, ngl*ngl)
    c = 0
    for i2 = 1:ngl, i1 = 1:ngl
        c += 1
        if fid == 1                                            # front:  (i, ngl, k)
            out[c] = Int32(i1 + ngl*(ngl-1) + ngl*ngl*(i2-1))
        elseif fid == 2                                        # back:   (i, 1, k)
            out[c] = Int32(i1 + ngl*ngl*(i2-1))
        elseif fid == 3                                        # bottom: (i, j, ngl)
            out[c] = Int32(i1 + ngl*(i2-1) + ngl*ngl*(ngl-1))
        elseif fid == 4                                        # top:    (i, j, 1)
            out[c] = Int32(i1 + ngl*(i2-1))
        elseif fid == 5                                        # right:  (1, j, k)
            out[c] = Int32(1 + ngl*(i1-1) + ngl*ngl*(i2-1))
        else                                                   # left:   (ngl, j, k)
            out[c] = Int32(ngl + ngl*(i1-1) + ngl*ngl*(i2-1))
        end
    end
    return out
end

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
    # NCC
    ncc::Bool = false
    nfac::Int = 0
    npg::Int = 0
    ncg::Int = 0
    nsub::Int = 0
    dIPp::Any = nothing
    dIPp_cg::Any = nothing
    dfacbase::Any = nothing
    dfacbase_pg::Any = nothing
    dmask_f::Any = nothing
    dmask_pg::Any = nothing
    dhalf::Any = nothing
    dhalf_pg::Any = nothing
    dhalf_cg::Any = nothing
    dinterp::Any = nothing
    dS::Any = nothing
    dSpg::Any = nothing
    dG::Any = nothing
    dghostP::Any = nothing
    dX::Any = nothing
    dC::Any = nothing
    dC2::Any = nothing
    hX::Any = nothing
    hY::Any = nothing
    hZ::Any = nothing
    # gather: facet sums -> points
    lptr::Any = nothing
    lent::Any = nothing
    ltgt::Any = nothing
    lolw::Any = nothing
    lnt::Int = 0
    # unc / app
    uptr::Any = nothing
    uent::Any = nothing
    dsub::Any = nothing
    amptr::Any = nothing
    ame::Any = nothing
    amw::Any = nothing
    amt::Any = nothing
    amnt::Int = 0
    agptr::Any = nothing
    age::Any = nothing
    agw::Any = nothing
    agt::Any = nothing
    agnt::Int = 0
    # gather: the received parent-ghost values -> points
    rptr::Any = nothing
    rent::Any = nothing
    rtgt::Any = nothing
    rw1::Any = nothing
    rnt::Int = 0
    nrecv_g::Int = 0
    # scatter
    dscat_facet::Any = nothing
    dscat_ih::Any = nothing
    cptr::Any = nothing
    cent::Any = nothing
    ctgt::Any = nothing
    cnt::Int = 0
    nrecv_c::Int = 0
    # orphans (plan.lx)
    lx::Bool = false
    norph::Int = 0
    nxrows::Int = 0
    disend::Any = nothing
    dorecv::Any = nothing
    dorecvw::Any = nothing
    doipu::Any = nothing
    dOsend::Any = nothing
    optr::Any = nothing
    oent::Any = nothing
    otgt::Any = nothing
    ow1::Any = nothing
    ont::Int = 0
    norecv::Int = 0
    dox_w::Any = nothing
    dox_s::Any = nothing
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

_fg_icu(v) = CUDA.CuArray(Int32.(v))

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
    nn = npoin*neqs
    G.du    = CUDA.zeros(Float64, nn)
    G.dB    = CUDA.zeros(Float64, nn)
    G.db    = CUDA.zeros(Float64, neqs*nelem*ngl3)
    G.duaux = CUDA.zeros(Float64, nn)
    G.hstage  = _fg_stage(nn)
    G.hstage2 = _fg_stage(nn)

    _fg_ncc_setup!(G, params)
    _fg_dss_setup!(G, params)
    FILT_GPU[] = G
    return G
end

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
# NCC planning
#---------------------------------------------------------------------------------------
function _fg_ncc_setup!(G::FiltGPU, params)
    m    = params.mesh
    ngl  = G.ngl; ngl2 = G.ngl2; neqs = G.neqs; nelem = G.nelem; npoin = G.npoin
    nfac = length(m.non_conforming_facets)
    npg  = length(m.non_conforming_facets_parents_ghost)
    ncg  = length(m.non_conforming_facets_children_ghost)
    G.nfac = nfac; G.npg = npg; G.ncg = ncg
    interp = Float64.(params.interp)
    G.dinterp = _fg_cu(interp)
    ok = true
    why = ""

    # ---- per-facet child element-node bases, half indices and the host's skip masks
    facbase = Vector{Int32}(undef, max(nfac*ngl2, 1))
    maskf   = Vector{Int32}(undef, max(nfac*ngl2, 1))
    half    = Vector{Int32}(undef, max(2*nfac, 1))
    for (idx, ncf) in enumerate(m.non_conforming_facets)
        e = Int(ncf[1]); fid = Int(ncf[3])
        nd = _fg_facet_nodes(fid, ngl)
        b0 = ngl2*(idx - 1)
        for i = 1:ngl2
            facbase[b0 + i] = Int32(e - 1 + nelem*(Int(nd[i]) - 1))
        end
        half[idx] = Int32(ncf[4]); half[nfac + idx] = Int32(ncf[5])
    end
    facbase_pg = Vector{Int32}(undef, max(npg*ngl2, 1))
    mask_pg    = Vector{Int32}(undef, max(npg*ngl2, 1))
    half_pg    = Vector{Int32}(undef, max(2*npg, 1))
    for (idx, ncf) in enumerate(m.non_conforming_facets_parents_ghost)
        e = Int(ncf[1]); fid = Int(ncf[2])
        nd = _fg_facet_nodes(fid, ngl)
        b0 = ngl2*(idx - 1)
        for i = 1:ngl2
            facbase_pg[b0 + i] = Int32(e - 1 + nelem*(Int(nd[i]) - 1))
        end
        half_pg[idx] = Int32(ncf[3]); half_pg[npg + idx] = Int32(ncf[4])
    end
    half_cg = Vector{Int32}(undef, max(2*ncg, 1))
    for (idx, ncf) in enumerate(m.non_conforming_facets_children_ghost)
        half_cg[idx] = Int32(ncf[3]); half_cg[ncg + idx] = Int32(ncf[4])
    end

    # ---- the gather plan (built by DSS_nc_gather_mass! at setup)
    plan = nfac > 0 ? ncf_plan_of(m.non_conforming_facets) : nothing
    if nfac > 0 && plan === nothing
        ok = false
        why = "no ncf gather plan for this mesh (DSS_nc_gather_mass! has not run)"
    end
    if ok && nfac > 0
        for idx = 1:nfac, i = 1:ngl2
            b0 = ngl2*(idx - 1)
            ipc = Int(m.IPc_list[i, idx]); ipp = Int(m.IPp_list[i, idx])
            maskf[b0 + i] = (plan.skip[i, idx] || ipc == ipp) ? Int32(1) : Int32(0)
        end
        for idx = 1:npg, i = 1:ngl2
            b0 = ngl2*(idx - 1)
            ipc = Int(m.ip2gip[Int(m.IPc_list_pg[i, idx])])
            ipp = Int(m.pgip_ghost[b0 + i])
            mask_pg[b0 + i] = (plan.skip_pg[i, idx] || ipc == ipp) ? Int32(1) : Int32(0)
        end
        G.lx = plan.lx
    end

    G.dfacbase    = _fg_icu(facbase)
    G.dfacbase_pg = _fg_icu(facbase_pg)
    G.dmask_f     = _fg_icu(maskf)
    G.dmask_pg    = _fg_icu(mask_pg)
    G.dhalf       = _fg_icu(half)
    G.dhalf_pg    = _fg_icu(half_pg)
    G.dhalf_cg    = _fg_icu(half_cg)
    G.dIPp        = _fg_icu(length(m.IPp_list)    > 0 ? m.IPp_list    : Int[])
    G.dIPp_cg     = _fg_icu(length(m.IPp_list_cg) > 0 ? m.IPp_list_cg : Int[])

    G.nsub = ok && nfac > 0 ? plan.nsub : 0
    G.dS      = CUDA.zeros(Float64, max(nfac*ngl2*neqs, 1))
    G.dSpg    = CUDA.zeros(Float64, max(npg*ngl2*neqs, 1))
    G.dG      = CUDA.zeros(Float64, max(ncg*ngl2*neqs, 1))
    G.dghostP = CUDA.zeros(Float64, max(npg*ngl2*neqs, 1))
    G.dX      = CUDA.zeros(Float64, 1)
    G.dC      = CUDA.zeros(Float64, 1)
    G.dC2     = CUDA.zeros(Float64, 1)
    G.hX      = zeros(1, 1)
    G.hY      = zeros(1, 1)
    G.hZ      = zeros(1, 1)
    G.ltgt = _fg_icu(Int[]); G.lptr = _fg_icu(Int32[1]); G.lent = _fg_icu(Int[])
    G.lolw = _fg_cu(Float64[]); G.lnt = 0
    G.uptr = _fg_icu(Int32[1]); G.uent = _fg_icu(Int[]); G.dsub = CUDA.zeros(Float64, 1)
    G.amt = _fg_icu(Int[]);  G.amptr = _fg_icu(Int32[1]); G.ame = _fg_icu(Int[])
    G.amw = _fg_cu(Float64[]); G.amnt = 0
    G.agt = _fg_icu(Int[]);  G.agptr = _fg_icu(Int32[1]); G.age = _fg_icu(Int[])
    G.agw = _fg_cu(Float64[]); G.agnt = 0
    G.rtgt = _fg_icu(Int[]); G.rptr = _fg_icu(Int32[1]); G.rent = _fg_icu(Int[])
    G.rw1 = _fg_cu(Float64[]); G.rnt = 0; G.nrecv_g = 0
    G.dscat_facet = CUDA.zeros(Int32, npoin)
    G.dscat_ih    = CUDA.zeros(Int32, npoin)
    G.ctgt = _fg_icu(Int[]); G.cptr = _fg_icu(Int32[1]); G.cent = _fg_icu(Int[])
    G.cnt = 0; G.nrecv_c = 0
    G.disend = _fg_icu(Int[]); G.dorecv = _fg_icu(Int[]); G.dorecvw = _fg_cu(Float64[])
    G.doipu  = _fg_icu(Int[]); G.dOsend = CUDA.zeros(Float64, 1)
    G.optr = _fg_icu(Int32[1]); G.oent = _fg_icu(Int[]); G.otgt = _fg_icu(Int[])
    G.ow1 = _fg_cu(Float64[]); G.ont = 0; G.norecv = 0

    if ok && nfac > 0
        # ---- facet sums -> points (rows = the parent points, in facet order)
        rows = Int32[]; pay = Int32[]
        for idx = 1:nfac, jj = 1:ngl2
            push!(rows, Int32(m.IPp_list[jj, idx]))
            push!(pay, Int32(jj + ngl2*(idx - 1)))
        end
        tl, ptr, ent, w = _fg_csr(rows, pay)
        G.ltgt = _fg_icu(tl); G.lptr = _fg_icu(ptr); G.lent = _fg_icu(ent)
        G.lolw = _fg_cu(w); G.lnt = length(tl)

        # ---- unc: the sub-buffer of contributions no facet of their own cell gathers
        urow = Int32[]; ue = Int32[]
        if plan.nsub > 0
            unc = plan.unc
            for x in axes(unc, 2)
                e = Int(unc[1,x]); i = Int(unc[2,x]); j = Int(unc[3,x]); k = Int(unc[4,x])
                s = Int(unc[5,x])
                n = i + ngl*(j-1) + ngl2*(k-1)
                push!(urow, Int32(s)); push!(ue, Int32(e - 1 + nelem*(n-1)))
            end
            tl2, ptr2, ent2, _ = _fg_csr(urow, ue)
            G.uptr = _fg_icu(ptr2); G.uent = _fg_icu(ent2)
            G.dsub = CUDA.zeros(Float64, max(plan.nsub*neqs, 1))
        end

        # ---- app: rows = the targets, entries (weight, sub-buffer row), x ascending
        amrow = Int32[]; amw = Float64[]; ams = Int32[]
        agrow = Int32[]; agw = Float64[]; ags = Int32[]
        app = plan.app
        for x in axes(app, 2)
            s = Int(app[1,x]); kind = Int(app[2,x]); f = Int(app[3,x]); fi = Int(app[4,x])
            h1 = Int(app[5,x]); h2 = Int(app[6,x])
            i1 = (fi - 1) % ngl + 1
            i2 = (fi - 1) ÷ ngl + 1
            for j2 = 1:ngl, j1 = 1:ngl
                jj = j1 + ngl*(j2 - 1)
                w  = interp[i1, j1, h1] * interp[i2, j2, h2]
                if kind == 1
                    push!(amrow, Int32(m.IPp_list[jj, f])); push!(amw, w); push!(ams, Int32(s))
                else
                    push!(agrow, Int32((f - 1)*ngl2 + jj)); push!(agw, w); push!(ags, Int32(s))
                end
            end
        end
        tlm, ptrm, entm, wm = _fg_csr(amrow, ams, amw)
        G.amt = _fg_icu(tlm); G.amptr = _fg_icu(ptrm); G.ame = _fg_icu(entm)
        G.amw = _fg_cu(wm); G.amnt = length(tlm)
        tlg, ptrg, entg, wg = _fg_csr(agrow, ags, agw)
        G.agt = _fg_icu(tlg); G.agptr = _fg_icu(ptrg); G.age = _fg_icu(entg)
        G.agw = _fg_cu(wg); G.agnt = length(tlg)

        # ---- the received parent-ghost values (rows of C, in order k) -> points
        gl = plan.lx ? plan.gip_local_x : m.pgip_local
        crow = Int32[]
        for k = 1:length(gl)
            gid = Int(gl[k])
            lip = _fg_loc(m.gip2ip, gid)
            if lip == 0
                ok = false
                why = "NCC gather: gid $gid has no local point"
                break
            end
            push!(crow, Int32(lip))
        end
        if ok
            tl3, ptr3, ent3, w3 = _fg_csr(crow, Int32.(1:length(crow)))
            G.rtgt = _fg_icu(tl3); G.rptr = _fg_icu(ptr3); G.rent = _fg_icu(ent3)
            G.rw1 = _fg_cu(w3); G.rnt = length(tl3)
            G.nxrows = plan.lx ? (npg*ngl2 + length(plan.orph_s)) : npg*ngl2
            G.nrecv_g = length(crow)
            G.dC = CUDA.zeros(Float64, max(G.nrecv_g*neqs, 1))
            if plan.lx
                G.norph = length(plan.orph_s)
                G.dox_w = _fg_cu(plan.orph_w)
                G.dox_s = _fg_icu(plan.orph_s)
                G.dX = CUDA.zeros(Float64, max((npg*ngl2 + G.norph)*neqs, 1))
            else
                G.norph = 0
            end
            G.hX = zeros(max(G.nxrows, 1), neqs)
        end

        # ---- the scatter: the last facet that reaches a child node wins, and the host's
        # per-facet `for idx` order has no read-after-write dependency (checked here)
        if ok
            scf = zeros(Int32, npoin); sci = zeros(Int32, npoin)
            for idx = 1:nfac, i = 1:ngl2
                ip = Int(m.IPc_list[i, idx])
                scf[ip] = Int32(idx); sci[ip] = Int32(i)
            end
            written = Set{Int}()
            for idx = 1:nfac, i = 1:ngl2
                push!(written, Int(m.IPc_list[i, idx]))
            end
            reads = Set{Int}()
            for idx = 1:nfac, j = 1:ngl2
                push!(reads, Int(m.IPp_list[j, idx]))
            end
            for idx = 1:ncg, j = 1:ngl2
                push!(reads, Int(m.IPp_list_cg[j, idx]))
            end
            if !isempty(intersect(written, reads))
                ok = false
                why = "an NCC child node is also a read parent of another facet " *
                      "(multi-level AMR); the device scatter cannot preserve the host order"
            end
            G.dscat_facet = CUDA.CuArray(scf)
            G.dscat_ih    = CUDA.CuArray(sci)
        end

        # ---- the received child values -> points (assignment, k ascending)
        if ok
            cgl = m.cgip_local
            drow = Int32[]
            for k = 1:length(cgl)
                gid = Int(cgl[k])
                lip = _fg_loc(m.gip2ip, gid)
                if lip == 0
                    ok = false
                    why = "NCC scatter: gid $gid has no local point"
                    break
                end
                push!(drow, Int32(lip))
            end
            if ok
                tl4, ptr4, ent4, w4 = _fg_csr(drow, Int32.(1:length(drow)))
                G.ctgt = _fg_icu(tl4); G.cptr = _fg_icu(ptr4); G.cent = _fg_icu(ent4)
                G.nrecv_c = length(drow)
                G.hY = zeros(max(ncg*ngl2, 1), neqs)
            end
        end

        # ---- the orphan scatter (plan.lx)
        if ok && plan.lx
            G.disend  = _fg_icu(plan.osend_ip)
            G.dorecv  = _fg_icu(plan.orecv_ip)
            G.dorecvw = _fg_cu(plan.orecv_w)
            G.doipu   = _fg_icu(plan.oip_u)
            tl5, ptr5, ent5, w5 = _fg_csr(Int32.(plan.orecv_ip), Int32.(1:length(plan.orecv_ip)),
                                          plan.orecv_w)
            G.otgt = _fg_icu(tl5); G.optr = _fg_icu(ptr5); G.oent = _fg_icu(ent5)
            G.ow1 = _fg_cu(w5); G.ont = length(tl5)
            G.norecv = length(plan.orecv_ip)
            G.dOsend = CUDA.zeros(Float64, max(length(plan.osend_ip)*neqs, 1))
            G.hZ = zeros(max(length(plan.osend_ip), 1), neqs)
            G.dC2 = CUDA.zeros(Float64, max(length(plan.orecv_ip)*neqs, 1))
        end
    end

    G.ncc = ok
    if !G.ncc
        @warn "filter_gpu_step: the device NCC gather/scatter is unavailable -- $why. " *
              "The filter falls back to the host (filter!) for this mesh."
    end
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

# the NCC gather's ghost exchange: X (device) -> host -> SendReceiveCache -> host -> device
function _fg_ncc_ghost_exchange!(G::FiltGPU, params)
    nq = G.neqs
    plan = ncf_plan_of(params.mesh.non_conforming_facets)
    nrow = G.nxrows
    if G.lx
        # the exchanged buffer is the parent-ghost rows followed by the orphan rows
        copyto!(G.dX, 1, G.dghostP, 1, G.npg*G.ngl2*nq)
        G.norph > 0 && _fg_run!(G.norph*nq, _fg_kc_xbuf!, G.dX, G.dB, G.dox_w, G.dox_s,
                                G.npg*G.ngl2, G.norph, G.npoin, nq)
        cache = plan.cache_x
        copyto!(G.hX, 1, G.dX, 1, nrow*nq)
    else
        cache = params.cache_ghost_p
        copyto!(G.hX, 1, G.dghostP, 1, nrow*nq)
    end
    C = send_and_receive_cols!(cache, @view G.hX[1:nrow, :])
    nrc = size(C, 1)
    if nrc > 0
        copyto!(G.dC, 1, vec(C), 1, nrc*nq)
        _fg_run!(G.rnt*nq, _fg_kc_rowadd!, G.dB, G.dC, G.rptr, G.rent, G.rw1, G.rtgt,
                 G.rnt, G.npoin, nrc, nq)
    end
    return nothing
end

# the NCC scatter: hung child nodes from their parents, the ghost exchange, the orphans
function _fg_ncc_scatter!(G::FiltGPU, params)
    nq = G.neqs; ngl = G.ngl; ngl2 = G.ngl2
    # local children
    _fg_run!(G.npoin*nq, _fg_kc_scat!, G.dB, G.dIPp, G.dscat_facet, G.dscat_ih, G.dinterp,
             G.dhalf, G.nfac, G.npoin, ngl, ngl2, nq)
    # ghost children -> send buffer -> MPI -> assign
    if G.ncg > 0
        _fg_run!(G.ncg*ngl2*nq, _fg_kc_scatg!, G.dG, G.dB, G.dIPp_cg, G.dhalf_cg,
                 G.ncg, ngl, ngl2, nq, G.npoin)
        copyto!(G.hY, 1, G.dG, 1, G.ncg*ngl2*nq)
        C = send_and_receive_cols!(params.cache_ghost_c, @view G.hY[1:G.ncg*ngl2, :])
        nrc = size(C, 1)
        if nrc > 0
            G.dC2 === nothing && (G.dC2 = CUDA.zeros(Float64, nrc*nq))
            copyto!(G.dC2, 1, vec(C), 1, nrc*nq)
            _fg_run!(G.cnt*nq, _fg_kc_rowset!, G.dB, G.dC2, G.cptr, G.cent, G.ctgt,
                     G.cnt, G.npoin, nrc, nq)
        end
    end
    # orphans (plan.lx)
    if G.lx
        plan = ncf_plan_of(params.mesh.non_conforming_facets)
        no = length(plan.osend_ip)
        if no > 0
            _fg_run!(no*nq, _fg_kc_pack!, G.dOsend, G.dB, G.disend, no, G.npoin, nq)
            copyto!(G.hZ, 1, G.dOsend, 1, no*nq)
            C = send_and_receive_cols!(plan.ocache, @view G.hZ[1:no, :])
            nrc = size(C, 1)
            if nrc > 0
                copyto!(G.dC2, 1, vec(C), 1, nrc*nq)
                nu = length(plan.oip_u)
                nu > 0 && _fg_run!(nu*nq, _fg_kc_zero_rows!, G.dB, G.doipu, nu, G.npoin, nq)
                G.ont > 0 && _fg_run!(G.ont*nq, _fg_kc_rowadd!, G.dB, G.dC2, G.optr, G.oent,
                                      G.ow1, G.otgt, G.ont, G.npoin, nrc, nq)
            end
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

        # ---- 2. NCC gather (AMR): facet sums, then the ordered adds into B
        if ladapt && G.ncc && G.nfac > 0
            _fg_run!(G.nfac*G.ngl2*neqs, _fg_kc_ncsum!, G.dS, G.db, G.dfacbase, G.dmask_f,
                     G.dinterp, G.dhalf, G.nfac*G.ngl2, ngl, G.ngl2, neqs)
            _fg_run!(G.npg*G.ngl2*neqs, _fg_kc_ncsum!, G.dSpg, G.db, G.dfacbase_pg,
                     G.dmask_pg, G.dinterp, G.dhalf_pg, G.npg*G.ngl2, ngl, G.ngl2, neqs)
            copyto!(G.dghostP, G.dSpg)
            G.lnt > 0 && _fg_run!(G.lnt*neqs, _fg_kc_rowadd!, G.dB, G.dS, G.lptr, G.lent,
                                  G.lolw, G.ltgt, G.lnt, npoin, G.nfac*G.ngl2, neqs)
            if G.nsub > 0
                _fg_run!(G.nsub*neqs, _fg_kc_unc!, G.dsub, G.db, G.uptr, G.uent, G.nsub, neqs)
                G.amnt > 0 && _fg_run!(G.amnt*neqs, _fg_kc_rowadd!, G.dB, G.dsub, G.amptr,
                                       G.ame, G.amw, G.amt, G.amnt, npoin, G.nsub, neqs)
            end
            G.agnt > 0 && _fg_run!(G.agnt*neqs, _fg_kc_rowadd!, G.dghostP, G.dsub, G.agptr,
                                   G.age, G.agw, G.agt, G.agnt, G.npg*G.ngl2, G.nsub, neqs)
            _fg_ncc_ghost_exchange!(G, params)
        end
        FG_TIME[] && _fg_tick!(3, t0)
        t0 = time_ns()

        _fg_tr("element filter launched")
        # ---- 3. element -> point assembly (DSS_rhs!)
        _fg_run!(n, _fg_kc_asm!, G.dB, G.db, G.aptr, G.aent, npoin, neqs)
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

        # ---- 6. NCC scatter (AMR)
        if ladapt && G.ncc && G.nfac > 0
            _fg_ncc_scatter!(G, params)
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
        G = _fg_setup!(params, npoin, nelem, ngl, neqs)
        G.id_conn = params.mesh.connijk; G.id_Je = params.metrics.Je
        G.id_Minv = params.Minv;         G.id_qe = params.qp.qe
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
    return u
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
        G = _fg_setup!(params, npoin, nelem, ngl, neqs)
        G.id_conn = params.mesh.connijk; G.id_Je = params.metrics.Je
        G.id_Minv = params.Minv;         G.id_qe = params.qp.qe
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
    return u_dev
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
    _filter_gpu_state_step!(u_dev, params, t, dt; ladapt = ladapt, repeat = repeat)
    return true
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
    _filter_gpu_step!(u, params, t; ladapt = ladapt, repeat = repeat)
    return true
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
    if !FG_NCC[] && length(params.mesh.non_conforming_facets) > 0
        return false, "this mesh has $(length(params.mesh.non_conforming_facets)) " *
                      "non-conforming facets and the device NCC path is not enabled " *
                      "(JEXPRESSO_FILTER_GPU_NCC=1 turns it on; it is off by default because " *
                      "it is not yet validated against the host on a production AMR mesh)"
    end
    return true, ""
end

# install the implementation for ark_step_filter!
FILTER_GPU_IMPL[] = _filter_gpu_try!
FILTER_GPU_STATE_IMPL[] = _filter_gpu_state_try!
