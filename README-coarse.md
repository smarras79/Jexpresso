# Running the paper's tests quickly: the coarse cases

> **Reproducing the paper:** `README-paper.md` is the step-by-step guide: the COARSE cases
> (`problems/MHDcoarse`, laptop) and the PRODUCTION cases (`problems/MHD`, cluster).

This page covers the test cases of the DynSGS-MHD paper (the branch `sm/MHDpaper` holds them
alone). The decks in
`problems/MHD` are the paper's runs, and most need a cluster. This page is for a reader who
wants to see each test run on a laptop first. Every large case has a coarse version in
`problems/MHDcoarse`, under the same name: the same deck on a coarser mesh with the matching
time step, and nothing else changed.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse rotorDaoNazarov2022   # the coarse rotor
julia --project=. src/Jexpresso.jl MHD rotorDaoNazarov2022         # the paper's rotor
mpiexec -n 4 julia --project=. src/Jexpresso.jl MHDcoarse rotorDaoNazarov2022   # in parallel
```

Install Julia 1.11 and the packages once (`julia --project=. -e 'using Pkg; Pkg.instantiate()'`).
The figures need Python 3 with numpy and matplotlib. Run every command from the top of the
repository. A run writes its output to `output/<MHD or MHDcoarse>/<case>/output-<date>/`,
called `$D` below.

## The coarse cases at a glance

The times were measured once, as a single process (no MPI) on a 4-core cloud machine with one
or two other runs beside it. "Solve" is the time integration; "total" adds start-up and
compilation, 2 to 3 minutes. All elements are of order 4.

| Test of the paper | Case | Coarse mesh, Δt | The paper's mesh, Δt | Solve | Total |
|---|---|---|---|---|---|
| Orszag–Tang vortex | `orszagTangBormanis2024` | 32², 4·10⁻⁴ | 128², 10⁻⁴ | 3.9 min | 7 min |
| Rotor | `rotorDaoNazarov2022` | 64², 2.5·10⁻⁴ | 256², 6.25·10⁻⁵ | 7.9 min | 10 min |
| Blast | `blastBalsaraSpicer1999` | 64², 8·10⁻⁶ | 256², 2·10⁻⁶ | 9.3 min | 11.5 min |
| Astrophysical jet | `astroJetWuShu2018` | 20×60, 5·10⁻⁷ | 80×240, 1.25·10⁻⁷ | 6.8 min | 9 min |
| Shock–cloud, Mach 15 | `shockCloudMach15DaiWoodward1998` | 48×32, 4·10⁻⁵ | 96×64, 2·10⁻⁵ | 10.3 min | 12.5 min |
| Shock–cloud, letters | `shockCloudDaiWoodward1998` | 64×48, 2·10⁻⁵ | 128×96, 10⁻⁵ | 43 min | 46 min |

Every one of these ran to its final time without an error. In the cases that use the
positivity limiter (rotor, blast, both shock–cloud cases, jet) the limiter acted only in its
conservative form: no element had an inadmissible mean and the non-conservative floor never
fired.

The flux emergence has no coarse version; its decks are `problems/MHD/fluxEmergenceSon2025DSGS`
(the paper's run) and `problems/MHD/fluxEmergenceSon2025`.

## What each coarse run looks like

The images below are the results of the coarse runs, drawn with the commands shown.

### Orszag–Tang vortex — `orszagTangBormanis2024`

32×32 elements, to t = 1. ρ, p, B_x, B_y and the DynSGS coefficient at t = 0.5 and 1: the
smooth initial vortex has steepened into interacting shocks by t = 0.5, and the viscosity
follows them.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse orszagTangBormanis2024
python3 tools/plot_mhd_matrix.py $D --times 0.5 1.0 --vars rho p Bx By mu_dsgs
```

The image below was made before this deck switched to the conserved form of the DynSGS
diffusion (commit `34b6dfd`); it has not been redrawn, and the new run was not timed.

![Orszag–Tang, coarse](problems/MHDcoarse/figures/orszagTang.png)

### Rotor — `rotorDaoNazarov2022`

64×64 elements, to t = 0.3. At t = 0.15 the spinning disc has wound the field into the
oval of the paper's Fig. 12; by t = 0.3 it has collapsed, as in Fig. 13.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse rotorDaoNazarov2022
python3 tools/plot_mhd_matrix.py $D --times 0.15 0.3 --vars rho p pmag Mach mu_dsgs
```

![Rotor, coarse](problems/MHDcoarse/figures/rotor.png)

### Blast — `blastBalsaraSpicer1999`

64×64 elements, to t = 0.01. The blast expands along the field (horizontal) and is confined
across it. On this coarse mesh the limiter never used its non-conservative floor, so the
one-time energy jump of the paper's Fig. 17 (128² and 256² elements) does not appear.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse blastBalsaraSpicer1999
python3 tools/plot_mhd_matrix.py $D --times 0.01 --vars rho p pmag mu_dsgs --log rho p
```

![Blast, coarse](problems/MHDcoarse/figures/blast.png)

### Astrophysical jet — `astroJetWuShu2018`

20×60 elements on the half domain, to t = 0.002, drawn mirrored about the axis. The bow shock
reaches y ≈ 1.24, against 1.28 on the paper's mesh. The sixth column is the fast Mach number in
the frame of the beam.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse astroJetWuShu2018
python3 tools/plot_astrojet.py $D
```

![Jet, coarse](problems/MHDcoarse/figures/jet.png)

### Shock–cloud, letters — `shockCloudDaiWoodward1998`

64×48 elements, to t = 0.105. The Mach 12 shock sweeps the letters, as in the paper's Fig. 18.
The third column is the fast Mach number in the frame of the incident shock: 12 ahead of it.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse shockCloudDaiWoodward1998
python3 tools/plot_mhd_matrix.py $D --times 0.025 0.05 0.105 --vars rho Blines Mach_fs mu_dsgs \
        --log rho --cmaps rho gray_r --nlevels 60 --cmaps Mach_fs YellowGreyBlue --clim Mach_fs 0 12
```

![Shock–cloud letters, coarse](problems/MHDcoarse/figures/shockCloudLetters.png)

### Shock–cloud, Mach 15 — `shockCloudMach15DaiWoodward1998`

48×32 elements, to t = 0.16. The round cloud is shocked, compressed and rolled into two
vortices; the incident shock is at x ≈ 1.43 at the end.

```bash
julia --project=. src/Jexpresso.jl MHDcoarse shockCloudMach15DaiWoodward1998
python3 tools/plot_mhd_matrix.py $D --times 0.08 0.16 --vars rho p Mach_fs mu_dsgs --log rho p
```

![Shock–cloud Mach 15, coarse](problems/MHDcoarse/figures/shockCloudMach15.png)

## The convergence tests

The Alfvén wave, the two smooth vortices and the Brio–Wu shock tube are sets of runs in the
paper. One run of each deck is already laptop-sized, and a small sweep takes minutes. These
have no directory in `problems/MHDcoarse`: the commands below use the paper's decks.

| Test of the paper | Command | What it runs | Total |
|---|---|---|---|
| Smooth Alfvén wave | `AW_NOPS="3 4" AW_NELX="8 16" tools/alfven_wave_scan.sh` | N = 3, 4 on 8² and 16², with DynSGS, DynSGS without the cutoff, and Galerkin: 12 runs | 6.7 min |
| Smooth vortex, MHD | `julia --project=. src/Jexpresso.jl MHD smoothVortex` | N = 4 on 16² | 3.4 min |
| Smooth vortex, Euler | `julia --project=. src/Jexpresso.jl CompEuler smoothVortex` | N = 4 on 16² | 3.2 min |
| Brio–Wu shock tube | `julia --project=. src/Jexpresso.jl MHD brioWu1d` | N = 4, 150 elements (the paper's resolution at this order) | 2.7 min |

**Alfvén wave.** The sweep draws the error of the wave's transverse field, the largest
residual of each run against the cutoff, and the largest DynSGS coefficient
(`output/MHD/alfvenWaveBabbarRanocha2026/output/alfven-convergence_paper-it0.png`). At N = 4 on
16², DynSGS with the cutoff gives an error of 9.9·10⁻⁸ against Galerkin's 9.4·10⁻⁸, and
1.3·10⁻⁶ without the cutoff. These numbers and the image were obtained before the deck
switched to the conserved form of the DynSGS diffusion (commit `34b6dfd`) and have not been
recomputed.

![Alfvén wave, coarse sweep](problems/MHDcoarse/figures/alfvenWave.png)

**Brio–Wu.** ρ and B_y against the reference solution
(`output/MHD/brioWu1d/output/rho_By-it5.svg`). The relative L¹ error of the density is
6.1·10⁻³.

![Brio–Wu, N = 4](problems/MHDcoarse/figures/brioWu.svg)

**Smooth vortices.** One run draws the fields at t = 1, when the vortex has moved to (1, 1),
and prints the velocity error. A convergence figure needs at least two meshes:
`SV_NOPS="4" SV_NELX="4 8 16" tools/smooth_vortex_scan.sh` for the MHD vortex.

| MHD vortex, ρ at t = 1 | Euler vortex, ρ at t = 1 |
|---|---|
| ![MHD vortex](problems/MHDcoarse/figures/smoothVortexMHD.png) | ![Euler vortex](problems/MHDcoarse/figures/smoothVortexEuler.png) |

## From coarse to the paper's runs

Drop "coarse" from the command: `MHD` in place of `MHDcoarse` runs the paper's resolution of
the same case, with the same figure commands. `problems/README.md` lists every case with its
paper settings and the full sweep scripts, and each case's own `README.md` describes its setup.

What was and was not checked for this page:

- Each coarse case ran to its final time, and its figure shows the features the paper's figure
  shows. The coarse results were not compared number by number with the paper's.
- The runs behind the images used the same settings as the directories in `problems/MHDcoarse`;
  each directory was then started on its own to confirm that it loads those settings and steps
  without error.
- The paper-resolution decks in `problems/MHD` were not run here.
- Orszag–Tang and the Alfvén wave now run the conserved form of the DynSGS diffusion, as the
  other cases do. Orszag–Tang was rerun in that form on 32² to t = 0.1 only: no error, mass
  and total energy conserved to round-off. Its image and time above, and the Alfvén results,
  are from the earlier physical form.
