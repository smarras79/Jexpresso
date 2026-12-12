# The test cases of the DynSGS-MHD paper

This branch (`sm/MHDpaper`, off `sm/MHD`) keeps under `problems/` only the cases presented in
the paper. The decks in `problems/MHD` (and `problems/CompEuler/smoothVortex`) are the paper's
runs. Every case that is too large for a laptop also has a coarse version, in its own directory
`problems/MHDcoarse`, under the same case name:

```bash
julia --project=. src/Jexpresso.jl MHD <case>                # the paper's run
julia --project=. src/Jexpresso.jl MHDcoarse <case>          # the coarse version, for a laptop
mpiexec -n 4 julia --project=. src/Jexpresso.jl MHD <case>   # either one in parallel
```

A coarse case is the paper's deck on a coarser mesh with the matching time step (and the
smoothing width where it is a number of elements); the model settings are the same. Its
directory holds only that choice and includes everything else from `problems/MHD/<case>`.
`README-coarse.md` at the top of the repository describes the coarse cases for a first run.

## Single runs

| Section of the paper | Case | The paper's run (`problems/MHD/`) | Coarse (`problems/MHDcoarse/`) | Figure |
|---|---|---|---|---|
| Orszag–Tang vortex | `orszagTangBormanis2024` | 128² elements, Δt = 10⁻⁴, to t = 1 | 32², Δt = 4·10⁻⁴ | `tools/plot_orszagtang_vtu.py` |
| Rotor | `rotorDaoNazarov2022` | 256², Δt = 6.25·10⁻⁵, to t = 0.3 | 64², Δt = 2.5·10⁻⁴ | `tools/plot_mhd_matrix.py` |
| Blast | `blastBalsaraSpicer1999` | 256², Δt = 2·10⁻⁶, to t = 0.01 | 64², Δt = 8·10⁻⁶ | `tools/plot_mhd_matrix.py` |
| Shock–cloud, letters | `shockCloudDaiWoodward1998` | 128×96, Δt = 10⁻⁵, to t = 0.105 | 64×48, Δt = 2·10⁻⁵ | `tools/plot_shock_cloud_figures.py` |
| Shock–cloud, Mach 15 | `shockCloudMach15DaiWoodward1998` | 96×64, Δt = 2·10⁻⁵, to t = 0.16 | 48×32, Δt = 4·10⁻⁵ | `tools/plot_shock_cloud_figures.py` |
| Astrophysical jet | `astroJetWuShu2018` | 80×240 (half domain), Δt = 1.25·10⁻⁷, to t = 0.002 | 20×60, Δt = 5·10⁻⁷ | `tools/plot_astrojet.py` |
| Flux emergence | `fluxEmergenceSon2025DSGS` | 160×70, Δt = 5·10⁻³, to t = 51 | 80×35, Δt = 10⁻² | `tools/plot_fluxemergence_vtu.py` |
| Flux emergence, with the density and pressure floor | `fluxEmergenceSon2025` | 80×35, Δt = 7.5·10⁻³, to t = 54 | none: it is laptop-sized as it is | `tools/plot_fluxemergence_vtu.py` |

All elements are of order 4. The other meshes of the paper's figures are one edit away, and
each deck says which: Orszag–Tang on 256² and 512² (`lvl = 3`, `4`), the blast on 128²
(`:init_refine_lvl => 2`, Δt = 4·10⁻⁶).

### Measured run times of the coarse versions

Each coarse case was run once as a single process (no MPI) on a 4-core cloud machine, with a
second case running beside it, and stopped after 15 minutes if not finished. "Solve" is the
time integration alone; "total" adds start-up and compilation, about 2 to 3 minutes.

| Case | Coarse mesh | Reached | Solve | Total |
|---|---|---|---|---|
| `orszagTangBormanis2024` | 32² | t = 1 (end) | 3.9 min | 7 min |
| `rotorDaoNazarov2022` | 64² | t = 0.3 (end) | 7.9 min | 10 min |
| `blastBalsaraSpicer1999` | 64² | t = 0.01 (end) | 9.3 min | 11.5 min |
| `astroJetWuShu2018` | 20×60 | t = 0.002 (end) | 6.8 min | 9 min |
| `shockCloudMach15DaiWoodward1998` | 48×32 | t = 0.16 (end) | 10.3 min | 12.5 min |
| `shockCloudDaiWoodward1998` | 64×48 | t = 0.04 of 0.105, stopped at 15 min | – | about 35 min to the end (estimate) |
| `fluxEmergenceSon2025DSGS` | 80×35 | t = 30 of 51, stopped at 15 min | – | about 25 min to the end (estimate) |
| `fluxEmergenceSon2025` | 80×35 | t = 21 of 54, stopped at 15 min | – | about 35 min to the end (estimate) |

No run produced an error. The three stopped runs were not tested beyond the time reached, and
their totals are extrapolated at the rate of the part that ran. `mpiexec -n 4` shortens all of
them. The paper-resolution runs were not timed.

## Sweeps

These cases are convergence studies: the paper's figure is a set of runs, driven by a script.
A single run of the deck is already laptop-sized.

| Section of the paper | Case | The paper's sweep | A coarse sweep |
|---|---|---|---|
| Smooth Alfvén wave | `MHD/alfvenWaveBabbarRanocha2026` | `AW_JOBS=4 tools/alfven_wave_scan.sh` | `AW_NOPS="3 4" AW_NELX="8 16" tools/alfven_wave_scan.sh` |
| Smooth vortex, MHD | `MHD/smoothVortex` | `tools/smooth_vortex_scan.sh` | `SV_NOPS="4" SV_NELX="4 8 16" tools/smooth_vortex_scan.sh` |
| Smooth vortex, Euler | `CompEuler/smoothVortex` | `SV_CASE=CompEuler/smoothVortex tools/smooth_vortex_mpi_scan.sh` | one run: `julia --project=. src/Jexpresso.jl CompEuler smoothVortex` |
| Brio–Wu shock tube | `MHD/brioWu1d` | `BW_DOFS=600 tools/brio_wu_order_scan.sh` | one run: `julia --project=. src/Jexpresso.jl MHD brioWu1d` (N = 4, 150 elements) |

Each case's `README.md` describes its setup, its outputs and its figures.

## How the decks were matched to the paper

- **Discretization:** the mesh, order, time step and final time of each deck are those of the
  paper's figure captions.
- **DynSGS settings:** the normalization region, the residual set, the reference speed, the
  cutoff and C_min are those of the paper's Table I.
- **What the decks do not settle:** the paper's text and the decks describe the model
  differently in a few places (which sensor, whether mass is diffused, the Prandtl number,
  conserved or physical form of the diffusion). `problems/MHD/setup_notes/dsgsSetups.pdf` on
  `sm/MHD` lists them. Those settings were left as they are on `sm/MHD`.

Some READMEs and comments mention cases that live only on `sm/MHD` (for example
`kelvinHelmholtzChan2022` and the notes in `problems/MHD/setup_notes`).
