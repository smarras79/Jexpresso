# CompEuler/LESICP-imex

The six LESICP cases share one entry point, `CompEuler LESICP-imex`. They
simulate the atmospheric boundary layer over flat ground or a ridge using
Jexpresso's [3D IMEX solver](../../../src/kernel/solvers/hevi/README_IMEX3D.md).
The default scheme is `IMEX_ARK(:ARS343)` with a 0.2 s time step and a final
time of 10,800 s (3 hours).

Follow [INSTALL.md](../../../INSTALL.md) and run the commands below from the
**Jexpresso repository root** so the mesh and sounding paths resolve.

## Run the coarse test

```bash
julia --project=. test/runtests.jl CompEuler/LESICP-imex-coarse
```

This [regression test](../../../test/CI-runs/CompEuler/LESICP-imex-coarse)
includes its own 10 × 1 × 60 mesh. It runs five IMEX steps of LESICP2 to
1 s and compares the time and five solution fields with the HDF5 references.
It ignores `LESICP_PRESET` and needs no mesh generation.

## Choose a production case

| `LESICP_PRESET` | Terrain | Background wind | Elements (x × y × z) |
| --- | --- | ---: | --- |
| `LESICP1` | Flat | 0 m/s | 64 × 64 × 60 |
| `LESICP2` (default) | Flat | 10 m/s | 128 × 128 × 60 |
| `LESICP3` | 100 m ridge | 0 m/s | 64 × 64 × 60 |
| `LESICP4` | 100 m ridge | 10 m/s | 64 × 64 × 60 |
| `LESICP5` | 1 km ridge | 0 m/s | 64 × 64 × 60 |
| `LESICP6` | 1 km ridge | 10 m/s | 64 × 64 × 60 |

Choose **one** of the following examples. Keep the settings in the same
shell or job script through the MPI launch. The rank counts assume a
cluster allocation and can be adjusted below.

**LESICP2 on the default grid**

```bash
export LESICP_PRESET=LESICP2
grid=128x128x60
nranks=1024
```

**LESICP1 on the smaller grid**

```bash
export LESICP_PRESET=LESICP1
grid=64x64x60
nranks=256
```

For LESICP3–6, change only the preset in the second example. You can also
use `LESICP2-64x64x60` there to run LESICP2 on the smaller grid.

`LESICP_PRESET` overrides [user_inputs.jl](user_inputs.jl). To select a
case in that file instead, run `unset LESICP_PRESET` and leave exactly one
choice active. For LESICP1, comment out the LESICP2 line and uncomment the
LESICP1 line. Start a fresh Julia process after changing the preset.

The Slurm script [submit_jexpresso_profile.sh](../../../submit_jexpresso_profile.sh)
defaults to `LESICP2-64x64x60`. Check its account, modules and resource
requests before submitting a job.

## Generate the mesh

Generate the production mesh once per grid with the Gmsh command-line tool.
All presets use a 10,240 × 10,240 × 5,000 m domain. Jexpresso stretches the
vertical grid, applies the terrain and reads the matching sounding from
[data_files](../../../data_files) at run time.

```bash
case_dir=problems/CompEuler/LESICP-imex
mesh="$case_dir/LESICP_${grid}_10240mX10240mX5000m.msh"
if [ ! -s "$mesh" ]; then
    gmsh -3 "$case_dir/LESICP_${grid}.geo" -o "$mesh"
fi
```

To use an existing mesh elsewhere, skip generation and export `DBG_GMSH`
with its full path. Keep the grid size consistent with the preset.

## Run with MPI

The mesh is partitioned into vertical columns. Use
[pick_nranks.jl](../../../tools/pick_nranks.jl) to find a balanced rank count.
The last argument is the number of cores available to your job.

```bash
julia tools/pick_nranks.jl 128 128 60 4 1024  # default LESICP2
julia tools/pick_nranks.jl 64 64 60 4 256     # 64 × 64 × 60 cases
```

Set `nranks` to a count listed for your grid and allocation. The examples
above give balanced 32 × 32 and 16 × 16 partitions, respectively. Use the
launcher configured in [INSTALL.md, section 5.6](../../../INSTALL.md#56-launch-a-parallel-run).
For system MPI, run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export JEXPRESSO_OUTDIR="$PWD/output/$(date +%Y%m%d-%H%M%S)"
mpiexec -n "$nranks" julia --project=. src/Jexpresso.jl CompEuler LESICP-imex
```

For a short run on the production mesh, add
`export DBG_TEND=1.0 DBG_WRITE_INITIAL=true` **before** `mpiexec`. This
writes the initial state and advances five steps. Run
`unset DBG_TEND DBG_WRITE_INITIAL` before starting a full run.

## Inspect the output

Use a fresh `JEXPRESSO_OUTDIR` for each job because the case reuses output
file names. The default LESICP2 example writes to

```text
$JEXPRESSO_OUTDIR/LESICP2_128x128x60_10240mX10240mX5000m_imex/CompEuler/LESICP-imex/output/
```

Open `iter_*.pvtu` in ParaView. On the default grid, the first scheduled
snapshot after the initial state is at 2,000 s. The full run samples LES
statistics every 10 s from 9,000 to 10,800 s and writes the time averages
to `les_statistics_tavg.dat` and `les_stress_tavg.dat`. See
[lesicp_inputs.jl](lesicp_inputs.jl) for the output schedule on each grid.
