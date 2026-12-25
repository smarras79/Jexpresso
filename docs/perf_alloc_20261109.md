# Allocation optimisation: the RHS viscous pass (2026-11-09)

Machine: supertang (2x RTX 3090 24 GB, 1 TB RAM), deck `giga_les_MOST_unif60x60_imex`,
dt=2, 12 ranks (6/GPU), `JEXPRESSO_STATE_DEV=1 SCHUR_DEV_SOLVE=1 DEV_STORAGE=1`,
`TFloat = Float64`.

## How the profile was obtained (it was not obvious)
`JEXPRESSO_ALLOC_SUMMARY=1` only flips the `@timeit_debug` gate.  The table is printed by
`hevi_profile_report!` in `columns.jl`, which needs **three** more things:
  * `JEXPRESSO_HEVI_PROFILE=1`      (otherwise the report never runs)
  * `JEXPRESSO_HEVI_PROFILE_SKIP=10 JEXPRESSO_HEVI_PROFILE_EVERY=50`  (default is fine, but a
    20-step smoke test never reaches the first block)
  * `JEXPRESSO_TIMER_ALLOCS=1`      (this project's printer passed `allocations = false`, so the
    alloc column was silently omitted; a one-line change in `columns.jl` reads this env now)

Two earlier profiling attempts produced nothing for exactly these reasons.

## Before
```
Total measured: 98.2 s / 8.43 GiB over 50 steps
Section             ncalls     time    %tot     alloc    %tot     avg
rhs_front_gpu          295    6.22s   33.1%   48.7MiB    1.5%   169KiB
viscous_rhs_el         295    4.17s   22.2%   2.86GiB   92.0%  9.94MiB   <<<
DSS_global_RHS         295    4.13s   22.0%   12.4MiB    0.4%   43.0KiB
inviscid_rhs_el        295    1.23s    6.6%   22.3MiB    0.7%   77.4KiB
BC_neumann             295    904ms    4.8%   55.9MiB    1.8%   194KiB
step 100: 1.212 s/step
```

## What the 9.94 MiB/call actually was — NOT the CuArrays
A CuArray is ~100 B of Julia heap and `CUDA.zeros` does not appear in `@allocated` at all, so
the twelve `JACC.zeros` scratch arrays created per call in `_gpu_rhs_viscous!` were never the
measured cost (they do churn ~140 MB of device memory per call, which turned out to matter only
indirectly, see the DSS bonus below).  The 9.94 MiB was:
  * `Array(Out)` (npoin*9*8)                     8.50 MB   <-- 85% of it
  * `Vector{TFloat}(sgs.zwall)` (npoin*8)        0.94 MB
  * Δ2 / Fx / Fy (nelem each)                    0.04 MB
  * CUDA.jl pinned staging for the `own` H2D     0.47 MB

## Change
* `rhs_device.jl`: new `_ViscScratch` + `_VISC_SCRATCH[]` keyed on the `SchurGPUData` instance
  (which `_schur_gpu_data` already rebuilds on every remesh, so AMR invalidates it correctly).
  It holds the static host vectors Δ2/Fx/Fy/zw **and** the per-element device scratch
  Up/Cx/Cy/Cz/SD/E(7)/Out/own plus the host H.  `_resident()` (pre-existing, identity-keyed)
  now covers the four static uploads; `H` is refreshed with `copyto!` instead of `Array(Out)`;
  nothing is freed per call.  `SD === Cx` when `diag == false` is preserved.
* `schur_gpu.jl`: `_free!` consults a `Base.IdSet` keep-list (`_RHS_KEEP`), because
  `_rhs_add_E!` / `_gpu_rhs_assemble!` / `_rhs_gpu_begin!` all free the element arrays they are
  handed — without this the next call would write into freed device memory.  Empty set ⇒ the
  old `_free!` behaviour, bit for bit.
* A first attempt used an identity-tuple scan in `_free!`; it cost ~1 KB per freed array and
  showed up as +30 KB/call in unrelated sections.  `Base.IdSet` fixed that.

"Fully written before read" was verified per array (Up by `_jk_prim!`, Cx/Cy/Cz by
`_jk_visc_v1!`/`_vstore!` incl. the q=1 κ==0 branch writing explicit zeros, SD by the 9
diagnostics, E by `_jk_visc_v2!`, Out/H by `_jk_sgs_own!`+`copyto!`).

## After
```
Total measured: 94.2 s / 5.48 GiB over 50 steps
Section             ncalls     time    %tot     alloc    %tot     avg
rhs_front_gpu          295    6.03s   43.3%   48.7MiB   29.9%   169KiB
viscous_rhs_el         295    2.73s   19.6%   17.6MiB   10.8%  61.1KiB   <<< 166x smaller
DSS_global_RHS         295    1.10s    7.9%   12.4MiB    7.6%   43.0KiB   <<< bonus
inviscid_rhs_el        295    1.37s    9.9%   22.3MiB   13.7%   77.4KiB
BC_neumann             295    973ms    7.0%   55.9MiB   34.4%   194KiB
step 100: 1.161 s/step   (same-session control: 1.212)  = -4.2%
```
Every untouched section's alloc column is unchanged to the byte.  Process-wide
179.5 M allocs / 12.445 GiB -> 122.8 M / 7.554 GiB.

The `DSS_global_RHS` 4.13 -> 1.10 s (14.0 -> 3.7 ms/call) is a bonus, not a designed effect:
the viscous pass used to allocate and free ~80 MB of device scratch immediately before the
assemble allocates its own buckets.  Treat it as a CUDA-pool side effect.

## Correctness
9/9 diagnostics byte-identical (`cmp`, max|diff| = 0) between the same-session control and the
patched build: `qn_profile.dat` (t=30..180) and `gstats/{timeseries,CLD,CORELES_W,CLDLES,
CORELES_QT,CORE_W,NUT,MCUP}.dat`.

With `DBG_AMR=2` the scratch rebuilds correctly across a real 1648 -> 2992 element remesh
(viscous stays at 60.9 KiB/call, 14.5 -> 8.92 ms/call, whole-run 7.69 -> 5.13 GiB, rc=0), but
**AMR runs are not run-to-run reproducible** in this deck: two runs of the *identical* patched
code differ by 1e-19..1e-13 after the remesh (repartition / reduction order, pre-existing).
Bit-identity therefore cannot gate AMR — use the byte-stable files (CLD, CORELES_W) plus the
magnitude of the difference instead.

## What is left on this path
The `Out -> H` D2H (8.5 MB + one stream sync) still happens every call, because the host
`params.sgs` cache has to stay current for output and statistics.  It no longer allocates, but
it is the only sizeable memcpy left in the viscous path, and the sync serialises the async
kernel pipeline.  Making it lazy (refresh at output/statistics time only) is the next candidate.

Residual 61 KiB/call is below the inviscid pass's 77 KiB/call floor, i.e. it is the shared
per-call overhead of any device RHS pass (the `Ei[q] .+= E[q]` broadcasts in `_rhs_add_E!` and
the `params.inputs` lookups in `_ViscPar`), not the viscous buffers.
