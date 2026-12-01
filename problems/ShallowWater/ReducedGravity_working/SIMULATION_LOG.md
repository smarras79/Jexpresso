# Simulation Log

## 2026-11-20 13:30:51 America/Boise

- **Experiment:** Try a shorter timestep, 600 s instead of 6000 s, with the refinement level adjusted accordingly.
- **Wind stress:** Use the linear 50 m distribution. The legacy 0.001–0.1 m thin-layer wind-stress taper/clipping is disabled.
- **Filter:** Strength `0.05` in each horizontal direction, applied at every Runge–Kutta stage (`:filter_schedule => "stage"`).
- **Entrainment:** Off (`_swe_entrainment` returns zero).
- **Limiter:** Current settings are `:swe_limiter => "clip"`, `:swe_limiter_schedule => "stage"`, `:swe_hmin => 1.0e-3`, and `:swe_umax => 2.0`. Still need to review exactly how the limiter acts during the solve.

## 2026-11-20 21:14:43 America/Boise — latest simulation observations

- High-frequency ringing is present.
- In the initial stages, oscillations appear less pronounced but seem to have a higher frequency.
- **Question to investigate:** Could applying the filter at every stage with the shorter timestep cause overfiltering over the simulated time?

## 2026-11-20 21:17:14 America/Boise — new experiment

- Apply the filter after every accepted timestep (`:filter_schedule => "accepted_step"`, `:filter_every_k_steps => 1`) instead of during every Runge–Kutta stage. Increased dt to 3000/2^lvl to keep acoustic CFL below 1. Previously it was violating Courant condition, which could have been the issue.
- Turns out it did not work, will repeat with fitering every stage.
- It does not seem to be working either - need to check exactly what were the parameters in the reference paper
- Check what happens when the resolution is changed
- Check what happens when we switch the orientation of the wind?
- Check the paper
- How is c calculated? What is the actual CFL?
- Double-check viscosity implementation, whether magnitude is actually what I think it is (the term, whether it includes the h factor inside the divergence)
- Try different viscosity to see whether the ripples continue, or if I can remove filter
- Probably need to move to DG

## 2026-11-30 10:20 America/Boise — AMR experiment

- Created a separate `ReducedGravity_working_amr` case based on the current working setup. Starting from the base mesh with base timestep 600 s, refine up to level 1 when the maximum nodal speed exceeds 0.4 m/s; coarsen below 0.2 m/s. Re-evaluate every 20 base timesteps.
- Use the existing desingularized velocity and keep entrainment off, the 50 m linear wind distribution, and stage filtering. Compare full-duration results and mass histories with the non-AMR baseline; the existing case's uniform initial refinement means its mesh and effective resolution differ from the AMR base mesh.
- Validation in progress: indicator checks pass. The first AMR run exposed an outdated nonconforming filter call; after fixing it, the single-rank run completed repeated adaptation cycles on the initial coarse mesh and continued writing mass diagnostics. Actual refinement, coarsening and the full-duration comparison remain to be verified. A two-rank AMR run and the non-AMR baseline have also been started.
