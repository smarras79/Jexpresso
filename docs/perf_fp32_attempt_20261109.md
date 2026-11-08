# FP32 experiment on the device layer (2026-11-09)

Goal: RTX 3090 FP64 is 1/64 of FP32 (0.556 vs 35.6 TFLOPS), so a single-precision
solve could in principle remove the FP64 ceiling that currently pins `M0_PREAD_dt2`
at ~1.0 s/step. `TFloat = Float64` is one line (`src/Jexpresso.jl:134`).

**Result: it is a refactor, not a switch.** The switch alone takes the code through
four layers of hard-typed Float64 before it breaks on a semantic (not type) error.
All changes below were reverted; the tree is back on Float64.

## Layers hit, in order

| # | Failure | Where | Fix |
|---|---|---|---|
| 1 | `qn_profile: element 1 is not an undeformed box (z varies horizontally)` | `src/io/qn_profile.jl:90` | the box test used `1e-8*(zhi-zlo)` (4 um on a 400 m element); FP32 coordinate round-off at z~25 km is ~3 mm, 750x that. Loosened to `max(1e-8*(zhi-zlo), 64*eps(eltype(z))*max(|zhi|,|zlo|))` — identical for Float64, so this one is safe to keep. |
| 2 | `MethodError: no method matching _gpu_rhs_assemble!(::Matrix{Float32}, ::Array{Float32,5}, ...)` | `schur_gpu.jl` | signature was `rel::Array{Float64,5}`. Bulk-replaced array types in the device files (167 sites). |
| 3 | `CUSPARSEError: type combination matA (CUDA_R_64F), vecX/vecY (CUDA_R_32F)` | `schur_gpu.jl:37-39,91,351`, `schur_kernel.jl:675` | the Schur matrices were `CuSparseMatrixCSR{Float64, Int32}` and `Vo = Float64[]`; cuSPARSE will not mix a 64F matrix with 32F vectors. |
| 4 | `MethodError: no method matching _ncx_apply!(::Tuple{CuArray{Float32,1},...})` | `schur_gpu_ncx.jl:363` | `NTuple{NQ, CuVector{Float64}}`; 29 more sites in that file. |
| 5 | `Scalar indexing is disallowed` | — | a semantic break caused by the blanket `Float64(` -> `TFloat(` substitution (a scalar pulled out of a device array). Not a signature problem; stopped here. |

## What a real attempt needs

* Replace the blanket substitution with per-function genericisation driven by
  `eltype(...)` / the existing `params.T`, one file at a time, compiling between
  steps (each run costs ~8 min of precompile, so batch the edits per file).
* Files carrying Float64 array types in the device path:
  `schur_gpu.jl` (143), `rhs_device.jl` (40), `schur_gpu_ncx.jl` (29),
  `schur_dev.jl` (17), `schur_kernel.jl` (a few).
* Never blanket-replace `Float64(` : that is what produced failure 5.

## Expected payoff

FP32 gives 64x the FP64 FLOPS. Whether that translates depends on how much of the
step is compute-bound vs bandwidth-bound; the measured 1.0 s/step at 90% GPU busy
against a ~1.1 TFLOPS FP64 ceiling says it is compute-bound, so a large win
(10-50x) is plausible once the types are clean.

## Prior measurement on this branch (Float64)

Turning the profiling syncs off (`JEXPRESSO_HEVI_PROFILE=0`) is worth only 2-4%
(step 1.207->1.186 at step 100, 1.090->1.047 at step 200) but lifts GPU utilisation
from 55-65% to 90%, i.e. the run is GPU-compute-bound, not sync-bound.
Enabling the Schur preconditioner (`JEXPRESSO_SCHUR_GPU_NOPC=0`) is worse:
34.4 vs 22.9 Krylov iterations, so the identity stays.

## Update: the JEXPRESSO_PREC option (branch perf/fp32)

`TFloat` now follows `JEXPRESSO_PREC` (default 64).  With that switch in place the
FP32 build works through five more layers and then stops at a **dispatch** problem,
not a type annotation:

  _gpu_assemble_n! (schur_gpu.jl:761)   mul!(Rs[k], D.Bout, vec(relTs[k]))
  -> LinearAlgebra.matmul generic path -> CuSparseMatrixCSR getindex -> "Scalar
     indexing is disallowed" (CUSPARSE/array.jl:478).

i.e. with Float32 operands `mul!` no longer hits CUDA.jl's cuSPARSE spmv method and
falls back to the generic CPU implementation.  Both operands are CuVector{Float32}
and D.Bout is CuSparseMatrixCSR{Float32,Int32}, so the fix is probably to call the
explicit cuSPARSE form (or to make the sparse array Float32 *and* the vectors match
whatever CUDA.jl expects) rather than relying on `mul!` dispatch.  Needs one more
debug cycle.

FP64 regression with the genericised code: PASS.  step 200 = 1.065 s/step vs 1.047
before the change (same run, matched step), i.e. no regression on the default path.
