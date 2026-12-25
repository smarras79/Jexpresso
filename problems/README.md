# Reproducing the tests of the DynSGS-MHD paper

The test cases of the paper are in `problems/MHD`, `problems/MHDcoarse` and
`problems/CompEuler/smoothVortex`. On this branch (`sm/MHD`) they sit beside the other cases of
Jexpresso; the branch `sm/MHDpaper` holds the same cases and nothing else. Each test can be run
in two ways:

| | Directory | What it is | Where it runs |
|---|---|---|---|
| **COARSE** | `problems/MHDcoarse/` | the paper's setup on a coarse mesh | a laptop, one process, minutes |
| **PRODUCTION** | `problems/MHD/` | the paper's setup at the paper's resolution | a cluster, in parallel with MPI |

A coarse case differs from its production case only in the mesh and the time step. Do the
COARSE part first: it checks your installation and shows what each test looks like.

Run every command from the top of the repository.

---

## Step 0. Install (once)

You need Julia 1.11 and, for the figures, Python 3 with `numpy` and `matplotlib`.

```bash
git clone https://github.com/smarras79/Jexpresso.git
cd Jexpresso
git checkout sm/MHD          # or sm/MHDpaper: the paper's cases alone
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

The paper's cases carry their own meshes; no other repository is needed.

---

## Part 1. COARSE: `problems/MHDcoarse` (laptop)

### Step 1. Run a case

```bash
julia --project=. src/Jexpresso.jl MHDcoarse rotorDaoNazarov2022
```

The six coarse cases, all with elements of order 4:

| Test | Command: `julia --project=. src/Jexpresso.jl MHDcoarse <case>` | Coarse mesh | About |
|---|---|---|---|
| Orszag–Tang vortex | `orszagTangBormanis2024` | 32×32 | 7 min |
| Rotor | `rotorDaoNazarov2022` | 64×64 | 10 min |
| Blast | `blastBalsaraSpicer1999` | 64×64 | 12 min |
| Astrophysical jet | `astroJetWuShu2018` | 20×60 | 9 min |
| Shock–cloud, Mach 15 cloud | `shockCloudMach15DaiWoodward1998` | 48×32 | 13 min |
| Shock–cloud, "MHD" letters | `shockCloudDaiWoodward1998` | 64×48 | 35 min |

The times are for one process on a 4-core machine and include 2 to 3 minutes of start-up.

### Step 2. Find the output

Each run writes a new directory:

```
output/MHDcoarse/<case>/output-<date>/
```

Call this directory `$D`:

```bash
D=output/MHDcoarse/rotorDaoNazarov2022/output-<date>
```

### Step 3. Draw the figure

| Test | Command |
|---|---|
| Rotor, blast | `python3 tools/plot_mhd_matrix.py $D` |
| Orszag–Tang vortex | `python3 tools/plot_mhd_matrix.py $D --vars rho p Bx By mu_dsgs` |
| Astrophysical jet | `python3 tools/plot_astrojet.py $D` |
| Shock–cloud, "MHD" letters | `python3 tools/plot_shock_cloud_figures.py --letters $D` |
| Shock–cloud, Mach 15 cloud | `python3 tools/plot_shock_cloud_figures.py --cloud $D` |

`plot_mhd_matrix.py` draws one row per output time and one column per field (ρ, p, |B|²/2, M
and the DynSGS coefficient μ unless `--vars` says otherwise) and writes the figure into `$D`.
The shock–cloud script writes its figures to `figures/shockCloud/`.

[`README-coarse.md`](README-coarse.md) shows the figure of every coarse case, so you can compare yours with it.

### Step 4. The convergence tests

These four tests are small at every resolution, so they have no coarse directory. Run them from
`problems/MHD`:

| Test | Command | About |
|---|---|---|
| Brio–Wu shock tube | `julia --project=. src/Jexpresso.jl MHD brioWu1d` | 3 min |
| Smooth vortex, MHD | `julia --project=. src/Jexpresso.jl MHD smoothVortex` | 3 min |
| Smooth vortex, Euler | `julia --project=. src/Jexpresso.jl CompEuler smoothVortex` | 3 min |
| Smooth Alfvén wave (small sweep) | `AW_NOPS="3 4" AW_NELX="8 16" tools/alfven_wave_scan.sh` | 7 min |

Each writes its figures to `output/<MHD or CompEuler>/<case>/output/`.

---

## Part 2. PRODUCTION: `problems/MHD` (cluster, MPI)

### Step 1. Connect Julia to the cluster's MPI (once)

Load the cluster's Julia and MPI modules, then:

```bash
julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

`INSTALL.md`, section 5, has the details and the troubleshooting.

### Step 2. Check MPI with a coarse case

```bash
mpirun -np 4 julia --project=. src/Jexpresso.jl MHDcoarse rotorDaoNazarov2022
```

If this runs, the production cases will.

### Step 3. Run a production case

The command is the coarse one with `MHD` in place of `MHDcoarse`, under MPI:

```bash
mpirun -np <ranks> julia --project=. src/Jexpresso.jl MHD <case>
```

| Test | `<case>` | Mesh of the deck | Δt | Final time | Suggested ranks |
|---|---|---|---|---|---|
| Orszag–Tang vortex | `orszagTangBormanis2024` | 128×128 | 10⁻⁴ | 1 | 64 |
| Rotor | `rotorDaoNazarov2022` | 256×256 | 6.25·10⁻⁵ | 0.3 | 256 |
| Blast | `blastBalsaraSpicer1999` | 256×256 | 2·10⁻⁶ | 0.01 | 256 |
| Shock–cloud, "MHD" letters | `shockCloudDaiWoodward1998` | 128×96 | 10⁻⁵ | 0.105 | 48 |
| Shock–cloud, Mach 15 cloud | `shockCloudMach15DaiWoodward1998` | 96×64 | 2·10⁻⁵ | 0.16 | 24 |
| Astrophysical jet | `astroJetWuShu2018` | 80×240 | 1.25·10⁻⁷ | 0.002 | 64 |
| Flux emergence | `fluxEmergenceSon2025DSGS` | 160×70 | 5·10⁻³ | 51 | 48 |

The suggested ranks follow one rule: about 256 elements per rank. Any other count works.

In a Slurm job, precompile first (Step 1) and start the run like this, so that the ranks do
not all try to precompile at once:

```bash
#!/bin/bash -l
#SBATCH --job-name=jet
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --time=<hh:mm:ss>
# add your account, partition and module lines here
export JULIA_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=0
mpirun -np 64 julia --project=. src/Jexpresso.jl MHD astroJetWuShu2018
```

### Step 4. Orszag–Tang, rotor and blast at several resolutions

The paper shows these three tests on more than one mesh. One script submits one Slurm job per
mesh, each with its own cores, its own copy of the case and its own output directory:

```bash
SUB_LEVELS="2 3 4" tools/mhd_submit_levels.sh orszagTangBormanis2024
SUB_LEVELS="3 4"   tools/mhd_submit_levels.sh rotorDaoNazarov2022
SUB_LEVELS="2 3 4" tools/mhd_submit_levels.sh blastBalsaraSpicer1999
```

A level is the number of times the 32×32 mesh is refined. The script sets the time step of
each level:

| Level | Elements | Ranks | Nodes of 128 cores |
|---|---|---|---|
| 2 | 128×128 | 64 | 1 |
| 3 | 256×256 | 256 | 2 |
| 4 | 512×512 | 1024 | 8 |

Before the first use, set your cluster's values. They are environment variables, with the
defaults of the cluster the paper's runs used:

```bash
export SUB_ACCOUNT=<your account>  SUB_PARTITION=<partition>  SUB_QOS=<qos>
export SUB_CORES_PER_NODE=128      SUB_TIME=71:59:00
```

The module names (`Julia/1.11.9`, `GCC MPICH`) are in the function `header()` of the script;
edit them for your cluster. To see what would be submitted without submitting anything:

```bash
SUB_DRY=1 SUB_LEVELS="3" tools/mhd_submit_levels.sh rotorDaoNazarov2022
```

The run of level L is the case `<case>_lvl<L>`: its log is `<case>_lvl<L>.<jobid>.out` at the
top of the repository and its output is in `output/MHD/<case>_lvl<L>/output-<date>/`.

### Step 5. The convergence sweeps of the paper

| Test | Command |
|---|---|
| Smooth Alfvén wave | `AW_JOBS=4 tools/alfven_wave_scan.sh` |
| Smooth vortex, MHD | `tools/smooth_vortex_scan.sh` |
| Smooth vortex, Euler | `SV_CASE=CompEuler/smoothVortex tools/smooth_vortex_mpi_scan.sh` |
| Brio–Wu shock tube | `BW_DOFS=600 tools/brio_wu_order_scan.sh` |

Each script runs every order and mesh of the paper's figure and draws the figure at the end.
The comment at the top of each script lists its options.

### Step 6. Draw the paper's figures

With `$D` the output directory of a run, as in Part 1:

```bash
# Rotor: one time, six fields; then the time evolution
python3 tools/plot_mhd_matrix.py $D --times 0.15 --vars mu_dsgs pmag Bx By Mach rho --wrap 2 \
    --cmaps pmag YellowGreyBlue --cmaps Mach RainbowDesaturated --nlevels 100
python3 tools/plot_mhd_matrix.py $D --times 0.05 0.1 0.15 0.2 0.25 0.3 \
    --cmaps pmag YellowGreyBlue --cmaps Mach RainbowDesaturated --nlevels 100

# Blast: one row per resolution (give the three run directories), at the final time
python3 tools/plot_mhd_matrix.py $D128 $D256 $D512 --times 0.01 \
    --vars rho p pmag Mach speed mu_dsgs --log rho p --clim Mach 0 16 \
    --cmaps p RainbowDesaturated --cmaps rho RainbowDesaturated --nlevels 100

# Mass and energy conservation of one or several runs (rotor, blast, Orszag–Tang)
python3 tools/plot_conservation.py $D256 $D512 --labels '$256^2$' '$512^2$' --out conservation.pdf

# Orszag–Tang: B_x and B_y at several resolutions; see the top of the script for the other figures
python3 tools/plot_orszagtang_vtu.py --dirs $D128 $D256 $D512 --time 1.0 --symmetric

# Shock–cloud, both cases
python3 tools/plot_shock_cloud_figures.py --letters $DLETTERS --letters-times 0 0.025 0.05 0.105 \
                                          --cloud $DCLOUD

# Jet
python3 tools/plot_astrojet.py $D --times 0.0011 0.0016 0.002

# Flux emergence
python3 tools/plot_fluxemergence_vtu.py $D
```

Add `--format pdf --out <file>` to any `plot_mhd_matrix.py` or `plot_astrojet.py` command to
choose the file.

---

## Where to read more

- [`README-coarse.md`](README-coarse.md): the result of every coarse case, as an image, with its command.
- [`dsgsSetups.pdf`](dsgsSetups.pdf): the DynSGS settings of every case, and where the decks and the paper's text differ.
- `problems/MHD/<case>/README.md`: the setup of one case.
- `INSTALL.md` and `FAQ.md`, at the top of the repository: installation, MPI and common errors.
