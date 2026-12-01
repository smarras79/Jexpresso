# Reduced-gravity AMR experiment

This case reuses the working reduced-gravity equations and starts from the
unrefined mesh. Every 20 base timesteps it marks elements for refinement when
their maximum desingularized nodal speed exceeds 0.4 m/s, and for coarsening
when it is below 0.2 m/s. The maximum level is 1. The base timestep is 600 s;
the AMR time loop reduces it when the maximum mesh level increases.

Run from the repository root with the MPI.jl launcher:

```sh
./jexp_mpich.sh 2 ShallowWater ReducedGravity_working_amr
```

The velocity thresholds and adaptation cadence are initial experimental
choices. Runtime VTK and `mass.csv` output are written under
`output/ShallowWater/ReducedGravity_working_amr/`. AMR restart is not supported
by the inherited initialization routine. The current diagnostic output times
end at six model years, although the configured solve runs to ten years.
