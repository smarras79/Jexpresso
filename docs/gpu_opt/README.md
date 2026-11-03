# GPU optimization of the GIGALES IMEX case (Oct–Nov 2026)

This directory is the record of the CPU/GPU optimization work on the GIGALES
IMEX case (`giga_les_MOST_unif60x60_imex`, 12 ranks, 1×RTX 3090, dt = 2 s,
123,753 points / 1,736 elements per rank).

## Results (same tree, same session, back-to-back, 12 ranks, idle GPU)

| configuration | s/step | GPU memory | GPU util |
|---|---|---|---|
| baseline (water-budget instrumentation on) | 2.828 | 8.98 GB | 47 % |
| host-state path: W2 budget off + f_imp coefficient cache + persistent RHS context | **1.679** | 8.0 GB | 74 % |
| full-device path: state + rhs + f_imp + Schur solve + filter on the GPU, `JULIA_CUDA_SOFT_MEMORY_LIMIT=4GiB` | **1.312** | 15.9 GB | 93 % |

The full-device path is **−22.5 %** vs the host-state path and **−54 %** vs the
baseline. Everything below is bit-identical or round-off identical where it
matters: the f_imp coefficient cache and the RHS-context change are bitwise
identical dumps; the device solve reproduces the host solve to 1.7e-16
relative; the device filter agrees with the host filter to 1–2 ULP.

## The one trap worth remembering

`JULIA_CUDA_SOFT_MEMORY_LIMIT` is **not** a free memory saving. With the
device-resident state and filter the working set grows from 8 GB to 16 GB per
card; if the Julia CUDA allocator's soft limit is left at 0.35 GiB it falls
back to `cudaMalloc`/`free` on every large allocation, every rank slows down,
the MPI collectives' wait time is amplified, and the same code measures
**2.78 s/step instead of 1.31** — a 2.1× difference that looks exactly like an
"MPI/Allreduce regression". Set it to roughly a quarter of the per-GPU working
set (4 GiB at 1.5 M points, 6–8 GiB at 3 M).

## Contents

| file | what it is |
|---|---|
| `GIGALES_GPU_OPT_REPORT.md` | the full report: baseline table, phase breakdown, every experiment, the S3 / full-device verdicts (Chinese) |
| `JACC_PORT.md` | the JACC portability experiment (kernels ported, `@cuda` eliminated, bitwise identical; GMRES BLAS left on cuBLAS after a 3–6× slowdown measurement) |
| `gigales_imex_gpuA_device_solve.patch` | device-in/device-out Schur stage solve (`imex3d_solve_schur_dev!`): B build, setup_rhs, recover and dst write as kernels; GMRES unchanged (Chinese comments in code) |
| `gigales_imex_gpuB_filter.patch` | the whole per-step 3D filter on the device (`filter_gpu_step.jl`): tensor filter, deterministic point-CSR assembly, DSS halo, AMR non-conforming gather/scatter, mass divide, plus the device-state entry point |
| `maps/` | the CPU/GPU mind map (PNG + Markdown), the hardware comparison and the scaling guide |
| `prod_full_gpu.sh` | production launcher for the full-device configuration |
| `bench_opt.sh`, `mkbench.sh`, `analyze.py`, `gpuwin.py` | the benchmark harness used for every measurement (restart-dump preparation, rank/core/GPU binding, profile parsing, GPU utilisation sampling) |

## Enabling the full-device path

```bash
export JULIA_CUDA_SOFT_MEMORY_LIMIT=4GiB   # 0.35GiB costs 2.1x
export JEXPRESSO_STATE_DEV=1               # state, rhs, f_imp device in/out
export JEXPRESSO_SCHUR_DEV_SOLVE=1         # Schur solve device in/out
export JEXPRESSO_FILTER_GPU=1              # whole filter on the device
```

All three default to 0; with them off the host path is untouched.
