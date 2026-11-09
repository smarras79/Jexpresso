# Krylov sweep: where the implicit-solve cost actually comes from (2026-11-09/10)

Deck `giga_les_MOST_unif60x60_imex`, dt=2, 12 ranks / 2x RTX 3090, `TFloat=Float64`,
`JEXPRESSO_STATE_DEV=1 SCHUR_DEV_SOLVE=1 DEV_STORAGE=1`.  The algebraic preconditioner is
configured (`DBG_PRECOND=algebraic`) but disabled at the device level
(`JEXPRESSO_SCHUR_GPU_NOPC=1`); GMRES warm start is **already on** (`:imex_warm_start`
defaults to true).

## A misconception, corrected first
The solve looked like a fixed 34 iterations.  It is not: **the iteration count falls as the
flow develops.**  In the reference 8 h run: 34.9 at the start, 30.2 after 820 solves, 26.7
after 1620, 23.1 after 5220, 22.6 at the end of a 1.5 h window.  Any comparison that
measures iterations at t=200 and then a step time at t=4200 is apples-to-oranges.  Everything
below is same-session and matched in simulation time.

## Sweep at t=200 (100 steps, one knob at a time)
| case | Krylov iters | s/solve | s/step @100 |
|---|---|---|---|
| baseline (rtol 1e-4, restart 40, NOPC=1) | 34.1 | 0.166 | 1.161 |
| preconditioner ON (`SCHUR_GPU_NOPC=0`)   | **33.9** | **0.222** | **1.374 (+18%)** |
| restart 80                               | 34.1 | 0.163 | 1.147 (-1.2%) |
| restart 20                               | 35.4 | 0.167 | 1.173 (+1.0%) |
| rtol 3e-4                                | 28.3 | 0.133 | 1.053 (-9.3%) |
| rtol 1e-3                                | 22.0 | 0.096 | 0.966 (-16.8%) |
| restart 80 + rtol 3e-4                   | 28.3 | — | 1.054 (no better than 3e-4 alone) |

**The algebraic Schur preconditioner does not precondition this operator at all**: 33.9 vs
34.1 iterations while costing +1.39 ms per iteration (`precond 1.39 ms`, `matvec 3.56 ms`).
That reproduces and explains the earlier finding that "the preconditioner is worse" — it is
not worse because of AMR, it is simply ineffective here.  Restart length is also irrelevant
between 40 and 80: GMRES converges inside one cycle.

**Only the tolerance moves the needle**, and iterations scale roughly linearly with
-log10(rtol).

## Same-session 1.5 h validation (2700 steps, t = 0 .. 5400)
| | rtol 1e-4 (control) | rtol 1e-3 (test) |
|---|---|---|
| **wall clock** | **47:17** | **41:47 (-11.6%)** |
| Krylov iterations (final avg) | 22.6 | 15.9 (-30%) |
| per solve | 0.145 s | 0.104 s (-28%) |
| gmres phase | 0.1448 s | 0.1042 s |
| setup / recover | 0.0129 / — | 0.0129 / — |

The solve is ~57% of a step, so -28% on the solve predicts ~-16% on the step; the measured
-11.6% includes process startup and JIT, which do not scale.

## What the looser tolerance costs (same session, both to t=5400, 180 qn samples)
| quantity | max abs diff | max relative | note |
|---|---|---|---|
| qn profile (250 layers) | 1.34e-07 kg/kg | **0.72% of peak** | peak qn 1.87e-05 |
| WMAX | 2.04e-02 m/s | **1.18%** | WMAX ~2.2 |
| CWP | 1.68e-02 g/m2 | **2.38%** | CWP ~3.2 |
| LWP | 1.69e-02 g/m2 | 0.39% | |
| RWP | 2.11e-05 g/m2 | 9.8% | RWP is ~2e-4, near noise |

(The enormous "max relative" figures for GWP/SWP/PREC/TAUY in the raw output are
divide-by-noise: those quantities are exactly zero or ~1e-25 in this window.)

At t < 200 the two runs agree to 1.6e-12; the 1%-level differences appear only once
convection is active (WMAX > ~1 m/s, t > ~3000).  That is chaotic divergence of a
well-resolved LES, not a solver defect — but it **is** a real scientific difference and it
will grow with integration length, so the tolerance choice is a science decision, not a
free knob.

## Recommendation
* Do **not** enable the algebraic preconditioner; here it is a pure 18% regression.
* Keep restart 40; 80 buys nothing.
* rtol 1e-3 is the one real lever: **-11.6% wall** for ~1% differences in the convective
  diagnostics after 1.5 h.  Whether that is acceptable for production is a science call.
  A middle option is rtol 3e-4 (~-7% wall, roughly a third of the difference).

## Reproduction
Launchers on supertang (`~/gigales_imex_runs/`):
`launch_KRY_PC.sh`, `launch_KRY_R80.sh`, `launch_KRY_R20.sh`, `launch_KRY_TOL3.sh`,
`launch_KRY_TOL10.sh`, `launch_KRY_BOTH.sh` (100 steps each) and
`launch_KRY_VAL10.sh` / `launch_KRY_VALREF.sh` (the 1.5 h pair).
Diagnostic comparison tool: `diag_diff.sh <TAG_A> <TAG_B>` (row-by-row qn_profile + gstats).

## Correction: steady-state allocation is ~4x lower than the 100-step figure
The 100-step profiling windows (and the `[rhs timers]` alloc column) include lazy JIT and are
therefore inflated.  Over 2700 steps the process-wide numbers are:

| | rtol 1e-4 | rtol 1e-3 |
|---|---|---|
| process time | 2861.0 s | 2530.6 s |
| allocations | 1.39 G / 135.0 GiB | 1.11 G / 127.0 GiB |
| **per step** | **515 k / 51 MB** | **411 k / 48 MB** |

So the earlier "1.23 M allocations / 85 MB per step" (and the 182 M / 12.5 GiB over 100 steps
used in `perf_alloc_20261109.md`) are **JIT-contaminated**; the honest steady-state figures
are ~500 k allocations and ~50 MB per step.  The *relative* effect of the viscous-scratch fix
is unchanged (it was measured in a same-window A/B), but the absolute allocation budget of a
step is half of what the short runs suggest.
