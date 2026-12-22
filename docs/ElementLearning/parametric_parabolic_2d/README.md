# Parametric heat equation in 2D: results of 22 December 2026

Output of `tools/parametric_parabolic_sweep.jl` for p = 4, 6, 8 and 10 samples of the
parameters (`PP_TIMED_STEPS=5`), case `problems/Parabolic/heatParametric2d`.

- `*_timings.csv`: setup time, mean time per step and iterations of every method.
- `*_errors.csv`: relative L2 and maximum errors at t = 0.1 for sample 1, with the FFTW transforms.
- `temperature_snapshots.png`: made with `tools/plot_parametric_parabolic_snapshots.py`.

The timings were taken on an Apple M2 (8 GB, macOS 26.5.1, Julia 1.11.9, one thread each for
Julia, BLAS and FFTW) from commit 35ed9899, with the FFTW transforms. The machine was on battery
with other applications open, so single values can be off by 20% or more. The errors were
computed on a cloud machine. The 2D Poisson timings of the same day are in `../poisson_2d_m2`.
