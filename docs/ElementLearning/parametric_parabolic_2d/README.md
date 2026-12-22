# Parametric heat equation in 2D: results of 22 December 2026

Output of `tools/parametric_parabolic_sweep.jl` for p = 4, 6, 8 and 10 samples of the
parameters (`PP_TIMED_STEPS=5`), case `problems/Parabolic/heatParametric2d`.

- `*_timings.csv`: setup time, mean time per step and iterations of every method.
- `*_errors.csv`: relative L2 and maximum errors at t = 0.1. The files for p = 6 and 8 have
  no transform rows for the smooth case at every time step, and no Δt = 1e-4 rows for the blocks.
- `temperature_snapshots.png`: made with `tools/plot_parametric_parabolic_snapshots.py`.

The timings were taken on a shared cloud machine (Intel Xeon, 2.1 GHz, Julia 1.11.9, one BLAS
thread), not on the Apple M2 of `jexpresso_vs_report_2d.pdf`. The full-system CG solves are
relatively slower on it, so the CG speed-ups are not comparable with those of that report.
