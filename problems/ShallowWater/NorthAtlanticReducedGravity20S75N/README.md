# NorthAtlanticReducedGravity20S75N — wind-driven shallow water on the sphere

This case solves the reduced-gravity shallow water equations in the North
Atlantic, from 20°S to 75°N. A 400 m layer starts at rest above a deep,
motionless layer. The monthly Hellerman–Rosenstein wind stress drives the
flow. The reduced gravity is 0.015 m/s².

The [mesh](north_atlantic_20-100km_20S-75N.msh) and [wind data](data/raw/m01.12)
ship with the case. The mesh has 26,968 quadrilaterals, 20–100 km across.
The northern wall follows the 75°N parallel, including after refinement.
The solver uses fourth-order spectral elements, `SSPRK54()`, DynSGS
viscosity and a conservative wet/dry limiter.

## Run it

Follow [steps 1–3 of the installation guide](../../../INSTALL.md) with Julia
1.11. Run the commands from the Jexpresso root in the same Bash session.

> The supplied [user_inputs.jl](user_inputs.jl) runs **40 model years** on
> a fixed mesh. For a first run, use the eight-step test below. It leaves
> the case files unchanged.

### First run on a CPU or GPU

Leave `user_inputs.jl` at its defaults. The [test driver](../../../test/test_sphere_jacc.jl)
creates a separate copy of the case for each run. Set up the working
directory once for both CPU and GPU runs.

```bash
export JE_ROOT="$PWD"
export JE_RUN="$(mktemp -d)"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "Results in $JE_RUN"
```

For a CPU run, use `--cpu`. No CUDA installation is needed. For a GPU-only
run, skip to [One or two NVIDIA GPUs](#one-or-two-nvidia-gpus).

```bash
mkdir "$JE_RUN/cpu1"
(cd "$JE_RUN/cpu1" && julia --startup-file=no --project="$JE_ROOT" \
    "$JE_ROOT/test/test_sphere_jacc.jl" --cpu --amr-l2)
```

With `--amr-l2`, the test refines the whole mesh once, then checks for
local refinement to level 2 every two steps. Eight 50 s steps take the
solution to 400 s.

### One or two NVIDIA GPUs

Run the [JACC environment setup](../../../docs/sphere_jacc.md#environment)
on the GPU host. Use the same JeGeom checkout as in the CPU installation.
Keep `JE_GPU` set to the absolute path of the CUDA-enabled Julia project
and use the [working directory above](#first-run-on-a-cpu-or-gpu).

**One GPU.** Omit `--cpu` and select the GPU project.

```bash
mkdir "$JE_RUN/gpu1"
(cd "$JE_RUN/gpu1" && CUDA_VISIBLE_DEVICES=0 julia --startup-file=no \
    --project="$JE_GPU" "$JE_ROOT/test/test_sphere_jacc.jl" --amr-l2)
```

**Two GPUs.** Launch two MPI ranks with MPI.jl. Each rank selects one GPU
from the same list of visible devices. If the scheduler already exposes
the allocated GPUs to both ranks, omit the `CUDA_VISIBLE_DEVICES` assignment.

```bash
mkdir "$JE_RUN/gpu2"
(cd "$JE_RUN/gpu2" && CUDA_VISIBLE_DEVICES=0,1 julia --startup-file=no \
    --project="$JE_GPU" -e '
    using MPI
    env = ENV["JE_GPU"]
    script = joinpath(ENV["JE_ROOT"], "test", "test_sphere_jacc.jl")
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --startup-file=no --project=$env $script --amr-l2`)')
```

Check that the `JACC shell rank=` lines show a different device for each
rank. After the first step the test checks for new GPU allocations in the
right-hand side. Look for `allocs=[0, 0]` and `bytes=[0, 0]` in `JACC_TEST`.

### What to look at

For `--amr-l2`, the log should show three `Shell AMR` lines. At each of
these times the solver writes the snapshot **before** adapting the mesh.

| Time | Snapshot | Elements in the snapshot | Elements after AMR |
|---:|---|---:|---:|
| 100 s | `sphere_0002` | 107,872 | 108,094 |
| 200 s | `sphere_0004` | 108,094 | 115,606 |
| 300 s | `sphere_0006` | 115,606 | 121,261 |

If you ran all three examples, compare the nine snapshots, including
the initial state. The [comparison script](../../../test/check_sphere_restart.jl)
checks the refinement forest, coordinates, depth, velocity, conservative
variables and both DynSGS history levels. It also checks the viscosity
from the first time step onwards.

```bash
out=output/ShallowWater/NorthAtlanticReducedGravity20S75N
julia --startup-file=no --project="$JE_ROOT" test/check_sphere_restart.jl \
    --jacc-amr-l2 "$JE_RUN/cpu1/$out"/output-* \
    "$JE_RUN/gpu1/$out"/output-* "$JE_RUN/gpu2/$out"/output-*
```

For a smaller test, start with a fresh `JE_RUN`, use `--amr` in all three
runs and `--jacc-amr` in the comparison. This runs from level 0 to at most
level 1 and takes eight 100 s steps. See the [level 1 results](../../../docs/src/features/performance.md#dynamic-amr-accuracy).

## Configure a production run

In [user_inputs.jl](user_inputs.jl), `lvl` sets the initial uniform
refinement and `adaptive` turns local adaptation on or off. With the
supplied `max_level = lvl + 1`, the highest permitted level sets the fixed
time step.

| `lvl` | `adaptive` | Starting elements | Permitted levels | Time step |
|---:|---|---:|---:|---:|
| 0 | `false` | 26,968 | 0 | 500 s |
| 1 | `false` | 107,872 | 1 | 250 s |
| 2 | `false` | 431,488 | 2 | 125 s |
| 0 | `true` | 26,968 | 0–1 | 250 s |
| 1 | `true` | 107,872 | 1–2 | 125 s |

### Change the adaptation criteria

Set `adaptive = true` in [user_inputs.jl](user_inputs.jl). The solver checks
each element's nodal depth range `Δh = max(h) - min(h)` every `:amr_freq`
steps. The default interval is 100 steps. At `lvl = 0` with AMR enabled,
each step is 250 s, so checks are 25,000 s apart. The two-step interval
in the eight-step tests is only for exercising the AMR code.

The default rule requests refinement above 1 m and coarsening below
0.25 m. To check half as often and refine at a smaller depth range,
change these two entries in the input dictionary.

```julia
:amr_freq        => 200,
:amr_depth_range => 0.5,
```

This requests refinement for `Δh > 0.5 m` and coarsening for `Δh < 0.125 m`.
For `0.125 m ≤ Δh ≤ 0.5 m`, the rule requests no change. Mesh balancing
can still refine an unmarked neighbor. The first check occurs after
`:amr_start_time` seconds plus one check interval. The default delay is zero.

To change the ratio or the indicator itself, edit `user_sphere_adapt_flags!`
in [initialize.jl](initialize.jl). For example, replace `threshold/4` with
`threshold/2` to coarsen below 0.25 m while keeping the 0.5 m refinement
threshold. Keep the level checks and the factor `ATLANTIC_GPRIME` when
comparing a depth range with the stored geopotential. Coarsening requires
all four siblings to qualify.

### Short run settings

To reproduce a short run manually, set `adaptive = true` and use the
settings below. Keep `:lcfl_dt => false` and `:lwrite_initial => true`.

| Setting | Level 1 (`--amr`) | Level 2 (`--amr-l2`) |
|---|---:|---:|
| `lvl` | 0 | 1 |
| `dt` (s) | 100.0 | 50.0 |
| `:tend` (s) | 800.0 | 400.0 |
| `:amr_freq` (steps) | 2 | 2 |
| `:amr_depth_range` (m) | 0.001 | 0.001 |
| `:ndiagnostics_outputs` | 8 | 8 |
| `:ndiagnostics_prints` | 1 | 1 |

## Launch the configured case

These commands read `user_inputs.jl` directly. Check `:tend`,
`:ndiagnostics_outputs` and `:output_dir` before starting. Leave the mesh
`:backend` at its CPU default for both CPU and GPU runs.

### On the CPU

With `:ljacc => false` (the default), run on one CPU rank as follows.

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity20S75N
```

For four ranks, use the launcher from MPI.jl.

```bash
julia --project=. -e '
    using MPI
    code = "using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"NorthAtlanticReducedGravity20S75N\")"
    run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. -e $code`)'
```

### On NVIDIA GPUs

Set `:ljacc => true` and [set up JACC](../../../docs/sphere_jacc.md#environment).
Import CUDA before loading Jexpresso. Time integration and hanging-node
constraints run on the GPU. Mesh adaptation, state transfer and MPI
exchange use the host.

For one GPU, select the device with `CUDA_VISIBLE_DEVICES`.

```bash
CUDA_VISIBLE_DEVICES=0 julia --project="$JE_GPU" -e '
    import CUDA
    using Jexpresso
    Jexpresso.run_case("ShallowWater", "NorthAtlanticReducedGravity20S75N")'
```

For two GPUs, use one MPI rank per GPU.

```bash
CUDA_VISIBLE_DEVICES=0,1 julia --project="$JE_GPU" -e '
    using MPI
    env = ENV["JE_GPU"]
    code = "import CUDA; using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"NorthAtlanticReducedGravity20S75N\")"
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --project=$env -e $code`)'
```

## Output

Each run writes a new `output-*` directory under
`output/ShallowWater/NorthAtlanticReducedGravity20S75N/`. For the short
tests, this path is relative to `$JE_RUN/cpu1`, `$JE_RUN/gpu1` or `$JE_RUN/gpu2`.

| File | Contents |
|---|---|
| `sphere_grid_ho.vtu` | Initial mesh and state |
| `sphere_0001.vtu`, `sphere_0002.vtu`, … | Solution at each output time |
| Matching `.p4est` file | Refinement forest for AMR restart |

For a parallel run, open the `.pvtu` file in ParaView and keep its
directory of `.vtu` pieces alongside it. Plot `h` for the layer thickness
and `velocity` for the flow on the sphere.

## Restart

To continue the level 2 example from 200 s, use the level 2 settings
[above](#configure-a-production-run) in `user_inputs.jl`. Keep the original
`:tinit`, `:Δt` and AMR schedule. Point to the directory containing
`sphere_0004.vtu` (or `sphere_0004.pvtu`) and `sphere_0004.p4est`.

```julia
:lrestart_sphere_vtk      => true,
:restart_sphere_input_dir => "/path/to/saved/output-directory",
:restart_sphere_iout      => 4,
:ndiagnostics_outputs     => 4,
```

[Launch the configured case](#launch-the-configured-case) on the desired
number of ranks. The solver restores both DynSGS history levels, applies
the pending refinement at 200 s and advances to 400 s. Compare snapshots
by `TimeValue` because numbering starts again after restart.

For the level 1 example, snapshot 4 is at 400 s. See the [restart guide](../../../docs/sphere_restart.md)
for the files to keep and how to change the MPI rank count or switch devices.
