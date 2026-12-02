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

## Second round: JEXPRESSO_PREC works far enough to RUN, but FP32 NaNs at t=8 s

### What was broken (all fixed, all real)
* `ark.jl:1376` `z() = CUDA.zeros(Float64, n)` -- the whole ARK device state (u, uprev, tmp,
  k, U, fsalfirst, fE, fI = 12 buffers) was Float64 while everything else was Float32.
* `rhs_device.jl` **13 x** `JACC.zeros(_jb(), Float64, ...)` -- the RHS device scratch. These
  were the actual cause of the "Scalar indexing is disallowed" failures: the element terms
  E stayed Float64, so `mul!(Rs[k]::Float32, D.Bout::Float32, vec(relTs[k])::Float64)` found
  no cuSPARSE method and fell back to `LinearAlgebra._generic_matvecmul!`, which scalar-indexes
  the sparse matrix.  The stack trace names it exactly:
  `_generic_matvecmul!(C::CuArray{Float32,1}, 'N', A::CuSparseMatrixCSR{Float32,Int32}, B::CuArray{Float64,1})`.
  Lesson: grep for `JACC.zeros(...Float64` and `CUDA.zeros(Float64`, not just `zeros(Float64`.
* `qn_profile.jl` box test: `1e-8*(zhi-zlo)` = 4 um on a 400 m element; FP32 round-off at
  z~25 km is ~3 mm.  Now `max(old, 64*eps(eltype(z))*max(|z|))` (identical for Float64).

### Where FP32 now dies
* Runs, initialises, steps: 3 steps then `CRASH GUARD: non-finite state at t=8.0`.
* Probe `JEXPR_FPROBE=1` at the Schur solve entry shows the vector ENTERING the solve is
  finite for 91 solves, then `d_src finite=false max=NaN`. So **the NaN is made upstream,
  in the explicit RHS**, not in the Schur solve.
* Immediately before: `max|d_src|` 3.505e5 -> **4.47e8 (x1276 in one stage)** -> NaN.
* Bad nodes are at z = 17.7..25 km (dry, rho*qt ~3e-8, sponge/upper layer).
* Component census over 2400 bad nodes: 69% have ONLY rho*u, rho*v non-finite; 17% add rho*w;
  rho*hl is finite in every non-all-NaN node. So the poison is in the momentum rows.
* x1276 = sqrt(1.6e6) points at `sgs_stability_function(Ri,Pr_t) = sqrt(1 - Ri/Pr_t)`, which
  is UNBOUNDED on the unstable branch, combined with a Float64-shaped strain floor
  (`Ri = Sij2 > 1e-12 ? N2/Sij2 : 0.0` in rhs_device.jl:422). Clamping fRi at 4
  (`SGS_FRI_MAX2 = 16`) was applied but did **not** fix the crash, so that is at best a
  contributing factor.

### FP32 is currently 55x SLOWER, not faster (57 s/step vs 1.05)
Several kernels still execute in double even in "FP32" mode:
* `CuStaticSharedArray(Float64, ...)` x11 in `_kgrad!`, `_kdiv!`, `_kfimp!` -- the element
  sweeps.  NB: changing these to TFloat breaks compilation
  (`InvalidIRError ... unsupported dynamic function invocation (call to setindex!)`) because
  the accumulators are still Float64; both sides must change together.
* `MicrophysicalConst{Float64}()` / `PhysicalConst{Float64}()` in the micro / physics kernels
  -- this is why the Newton loop still behaves as Float64.
So the "FP32" run so far is a hybrid; real speed needs those converted as a set.

### Hardening added
* `schur_dev.jl`: if the GMRES returns a non-finite residual, skip the recovery instead of
  rebuilding the five fields from X = 0.
* `SGS.jl`: fRi capped (see above).

### Next steps, in order
1. Keep the per-field probe (print each of op.vars separately, not just `all(isfinite)`) to
   name the first equation that goes bad -- predicts rho*hl or rho*u.
2. Convert `MicrophysicalConst`/`PhysicalConst` and the shared arrays to TFloat **together**
   with the accumulators in the same kernel, one kernel at a time, compiling between.
3. Only then re-measure; the 55x slowdown is a hybrid-mode artefact and says nothing about
   the achievable FP32 speed.

## Third round: `const TFloat` was the missing switch, but FP32 is still slow and still NaNs

### Fixed: `TFloat` had to be `const`
`TFloat = get(ENV,...)` was a plain (non-const) module global.  Julia cannot use a
non-const global in a TYPE POSITION, so `CuStaticSharedArray(TFloat, ...)` inside a
`@cuda` kernel became a dynamic call:
    InvalidIRError: _kfimp!(::CuDeviceArray{Float32,4}, ...)
    Reason: unsupported dynamic function invocation (call to setindex!)
Making it `const TFloat = get(ENV, "JEXPRESSO_PREC", "64") == "32" ? Float32 : Float64`
fixes that; the kernel compiles.  `const` is safe here because the env is read once at
load (there is exactly one assignment to TFloat in the tree).

### Changed: the three element kernels are now Float32 end to end
`_kgrad!`, `_kdiv!`, `_kfimp!` in schur_gpu.jl:
  * 11 x `CuStaticSharedArray(Float64, ...)` -> `CuStaticSharedArray(TFloat, ...)`
  * 18 x `= 0.0` / `? 0.0 :` accumulator initialisers -> `zero(TFloat)`
    (note: the last initialiser on a line has NO trailing `;`, so a `=\s*0\.0;` regex
    misses it -- both forms are needed)
  * the `g` kernel argument: `PhysicalConst{Float64}().g` -> `TFloat(...)`, otherwise
    `w*g*Vr[ip]` is Float64 and writing it back into a Float32 array is the same
    setindex! error.

### Negative result: that did NOT make it faster
Still **57 s/step** (FP64: 1.065).  So the 55x slowdown is NOT in the element sweeps.
It has to be elsewhere -- the microphysics/physics kernels that still instantiate
`PhysicalConst{Float64}`/`MicrophysicalConst{Float64}` (rhs_device.jl:693 kernel
signature, :983 and :986), or generic fallbacks in the Float32 CuArray operations
(the same `mul!`-dispatch class of problem that produced the scalar-indexing errors).

### Still NaN
`CRASH GUARD at t=8`, `BAD RHS` -> the explicit RHS still produces NaN in step 4,
localised to z = 17.7..25 km and dominated by the horizontal momentum components.
Neither the SGS fRi clamp nor the element-kernel conversion changed that.

### State of the branch
Everything above is committed but **FP32 is not usable**: it NaNs at t=8 and runs 55x
slower than FP64.  FP64 is unaffected (TFloat = Float64, and the `const` change is
behaviour-neutral).  Remaining work, in order:
  1. per-field finiteness probe (name the first equation that goes bad, not just `all`)
  2. `PhysicalConst`/`MicrophysicalConst` -> TFloat in the device kernels (rhs_device
     :693/:983/:986) -- this is also the most likely remaining source of the 55x
  3. find the generic fallbacks: any Float32 CuArray op that does not hit a CUDA method

## Fourth round: precision-dependent micro tolerance (kept) -- does NOT fix the NaN

`rhs_device.jl` saturation adjustment: `while abs(dT) > 0.0001 && niter < 50` is a
Float64-sized convergence tolerance.  `fff` is O(100), so Float32 round-off perturbs
`dT` by ~1e-5 K through `dfff` -> 1e-4 K sits on the Float32 noise floor.  Replaced by

    const MICRO_DT_TOL = TFloat === Float32 ? 1.0e-3 : 1.0e-4

(Float64 keeps exactly the old value, so FP64 is bit-identical.)  This is a correct
precision fix in its own right, but it does NOT stop the t=8 crash.

### Measured with the kprobe (JEXPR_KPROBE=1)
FP64: 22.9 Krylov iterations/solve.  FP32: 40, 45, 47 ... `converged=true`,
rel = 8.9e-5 < rtol 1e-4.  So the solve is healthy, just ~2x the iteration count --
which accounts for at most ~1.5x of the 55x slowdown, and cannot be the NaN source.

### Where this leaves us
FP32: compiles, initialises, steps at 58 s/step (FP64: 1.065), NaNs at t=8 s in the
explicit RHS (BAD RHS probe) at z = 17.7..25 km.  Ruled out: the Schur solve and
recovery (probe), the element kernels (converted to Float32, no change in either speed
or the crash), the micro convergence tolerance (this round), the SGS fRi clamp.

The 55x slowdown and the NaN very likely share a cause: something in the RHS chain is
taking a generic/slow Julia path for Float32 (the same class as the `mul!` dispatch
failure) and computing something invalid there.  The next step is to time the RHS
stages (the `@timeit_debug` table via JEXPRESSO_ALLOC_SUMMARY=1, which lists
rhs_front_gpu / viscous_rhs_el / DSS_global_RHS / inviscid_rhs_el) in FP32 and compare
against FP64 -- a stage that is 50x slower is the one to read line by line.

## Fifth round: the device path now has NO Float64 left -- and the NaN survives

### Full-tree Float64 census (2084 occurrences, only these were on the device path)
* `CuStaticSharedArray(Float64, ...)` x11 in `_kgrad!`/`_kdiv!`/`_kfimp!`  -> ALL converted
* device allocations (`CUDA.zeros(Float64`, `JACC.zeros(..., Float64`, `CuArray{Float64}`)
  -> none left outside the test file, `filter_gpu_step.jl` (FILTER_GPU=0) and
  `w2_budget.jl` (W2_BUDGET=false)
* `_jk_micro!` kernel signature `MC::MicrophysicalConst{Float64}, PC::PhysicalConst{Float64}`
  (rhs_device.jl:702) plus its instantiation sites -> converted to TFloat, so the
  saturation-adjustment Newton loop finally runs in single precision (pair this with
  MICRO_DT_TOL above).
* Everything else (couplingStructs 221, build_rad 151, 2D_3D_structures 92,
  extra_amr_matrices 87, les_statistics 76, Projection 54, write_output 54, ...) is
  host-side: radiation, I/O, AMR matrices, statistics.  Those SHOULD stay Float64.
* `rhs.jl`'s remaining hits are the host fallbacks (`inviscid_rhs_el!`, `viscous_rhs_el!`
  with `qe::Matrix{Float64}`) which the GPU path does not call, plus `T = Float64` at
  rhs.jl:635 which is unused.

### Stage timing (dt=0.5, 8 steps, JIT only 2 steps skipped -- READ THE CAVEAT)
  viscous_rhs_el  45 calls  73.7 s      FP64 equivalent 0.60 s   -> 123x
  inviscid_rhs_el 45 calls  72.7 s      FP64 equivalent 0.21 s   -> 346x
  rhs_front_gpu   45 calls  72.6 s      FP64 equivalent 1.02 s   ->  71x
  DSS_global_RHS  45 calls  72.1 s      FP64 equivalent 0.41 s   -> 176x
All four land on 1.6 s/call, i.e. the penalty is UNIFORM across four different kernels,
which says it is a common per-call cost, not any one stage's arithmetic.

### IMPORTANT CAVEAT on every "xx times slower" number so far
The profile block skipped only 2 steps (`JEXPRESSO_HEVI_PROFILE_SKIP=2`) because the run
dies at step 4 (dt=2) / 16 (dt=0.5), and the `s/step` figures come from steps 2-3. Those
steps still carry most of the lazy GPU JIT.  So 57 s / 85 s per step are NOT steady-state
numbers and the 55x/85x factors are unreliable.  A trustworthy measurement needs the run
to survive a few hundred steps -- i.e. the NaN has to be fixed first.

### Where the NaN stands after all of the above
Still `CRASH GUARD at t=8 s`, still `BAD RHS` (the vector entering the Schur solve is
already NaN), still z = 17.7..25 km, still mostly horizontal momentum.  Eliminated one by
one: Schur solve + recovery (probe), element kernels, SGS fRi, micro convergence
tolerance, micro precision.  The remaining lead is the explicit RHS at those nodes.

**Priority for the next session: fix the NaN, then measure.** Until the run survives a few
hundred steps, no speed conclusion is meaningful.
