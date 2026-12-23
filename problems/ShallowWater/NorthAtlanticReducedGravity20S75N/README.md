# North Atlantic reduced gravity, 20°S to 75°N

This case uses a 20–100 km mesh with 26,968 quadrilateral elements and
a fourth-order spectral-element discretization. The active layer starts
at rest with a thickness of 400 m. The case directory contains the mesh
and monthly Hellerman–Rosenstein wind climatology. The northern boundary
follows the 75°N parallel on the spherical shell.

## First run on a CPU or GPU

The supplied [input file](user_inputs.jl) requests **40 model years**.
Start with the eight-step examples below. They use a fresh output directory
and leave the production input untouched. Run each command from the
Jexpresso repository root in the same Bash session.

### CPU setup and short run

Follow [installation steps 1–3](../../../INSTALL.md) with Julia 1.11.
This case includes its mesh and wind data. CPU runs do not require CUDA,
a GPU or a separate GPU environment.

```bash
export JE_ROOT="$PWD"
export JE_RUN="$(mktemp -d)"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "Results in $JE_RUN"
mkdir "$JE_RUN/cpu1"
(cd "$JE_RUN/cpu1" && julia --startup-file=no --project="$JE_ROOT" \
    "$JE_ROOT/test/test_sphere_jacc.jl" --cpu --amr-l2)
```

The `--cpu` flag selects CPU execution. The `--amr-l2` flag starts at
level 1 (107,872 elements), permits local refinement to level 2 and
checks the depth range every two 50 s steps. The final time is 400 s.
For a smaller run, use `--amr` instead. It starts at level 0, permits
level 1 and uses eight 100 s steps.

### One or two NVIDIA GPUs

Complete the [JACC environment setup](../../../docs/sphere_jacc.md)
once on the GPU host. Set `JEGEOM` to the absolute path of the same
JeGeom checkout used for the CPU run. Keep `JE_GPU` exported with the absolute path
of the resulting Julia environment. Each MPI rank selects
one GPU from the same ordered list of visible devices.

For one GPU, omit `--cpu` and use the CUDA-enabled project.

```bash
mkdir "$JE_RUN/gpu1"
(cd "$JE_RUN/gpu1" && CUDA_VISIBLE_DEVICES=0 julia --startup-file=no \
    --project="$JE_GPU" "$JE_ROOT/test/test_sphere_jacc.jl" --amr-l2)
```

For two GPUs, use the MPI launcher selected by MPI.jl. Adjust the GPU
IDs to the allocation on your machine. On a cluster, keep the scheduler's
device list if it already exposes the requested GPUs to both processes.

```bash
mkdir "$JE_RUN/gpu2"
(cd "$JE_RUN/gpu2" && CUDA_VISIBLE_DEVICES=0,1 julia --startup-file=no \
    --project="$JE_GPU" -e '
    using MPI
    env = ENV["JE_GPU"]
    script = joinpath(ENV["JE_ROOT"], "test", "test_sphere_jacc.jl")
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --startup-file=no --project=$env $script --amr-l2`)')
```

Look for a distinct device per rank in the `JACC shell rank=` lines.
The short GPU test also checks device allocations during the RHS.
After all three runs, compare their nine snapshots, including the
initial state, mesh, physical fields and both DynSGS history levels.

```bash
out=output/ShallowWater/NorthAtlanticReducedGravity20S75N
julia --startup-file=no --project="$JE_ROOT" test/check_sphere_restart.jl \
    --jacc-amr-l2 "$JE_RUN/cpu1/$out"/output-* \
    "$JE_RUN/gpu1/$out"/output-* "$JE_RUN/gpu2/$out"/output-*
```

In the level 2 run, look for three `Shell AMR` lines at 100, 200 and
300 s. With the supplied mesh and forcing, the element count progresses
from 107,872 to 108,094, 115,606 and 121,261. A snapshot written at an
adaptation time contains the mesh before that change.

For level 1, use `--amr` in all runs and `--jacc-amr` for the comparison.
Create a new `JE_RUN` before repeating a comparison.

## Configure a production run

For a manual run, edit the existing settings in `user_inputs.jl`. The
variables near the top set the refinement range and the default step.
The table assumes the supplied `max_level = lvl + 1`.

| `lvl` | `adaptive` | Starting elements | Permitted levels | Default step |
|---:|---|---:|---:|---:|
| 0 | false | 26,968 | 0 | 500 s |
| 1 | false | 107,872 | 1 | 250 s |
| 2 | false | 431,488 | 2 | 125 s |
| 0 | true | 26,968 | 0–1 | 250 s |
| 1 | true | 107,872 | 1–2 | 125 s |

The [marking hook](initialize.jl) uses the range of depth within each
element. The production threshold is 1 m with checks every 100 steps.
To reproduce the level 1 short run, set `lvl = 0`, `adaptive = true`
and `dt = 100.0`. Change these entries in the input dictionary.

```julia
:Δt                   => dt,
:tend                 => 800.0,
:amr_freq             => 2,
:amr_depth_range      => 0.001,
:ndiagnostics_outputs => 8,
:ndiagnostics_prints  => 1,
```

For the level 2 short run, use `lvl = 1`, `adaptive = true`, `dt = 50.0`
and `:tend => 400.0` with the same threshold and output counts.
Keep `:lcfl_dt => false` and `:lwrite_initial => true` in both runs.

## Launch the configured case

The production commands read [user_inputs.jl](user_inputs.jl) directly.
Check `:tend`, `:ndiagnostics_outputs` and `:output_dir` before launching.
The time integrator and mesh settings can stay the same when changing devices.

| Execution | Set in `user_inputs.jl` | Julia project | MPI ranks |
|---|---|---|---|
| CPU | `:ljacc => false` (default) | Jexpresso | One or more |
| GPU | `:ljacc => true` | `$JE_GPU` | One per GPU |

Leave the mesh `:backend` at its CPU default in both modes. With JACC,
the time integration and hanging-node constraints run on the GPU.
Mesh adaptation, state transfer and MPI communication use the host.

**CPU.** Set `:ljacc => false`. Choose a serial run or a four-rank run.

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity20S75N
```

```bash
julia --project=. -e '
    using MPI
    code = "using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"NorthAtlanticReducedGravity20S75N\")"
    run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. -e $code`)'
```

**GPU.** Set `:ljacc => true` and import CUDA before loading Jexpresso.
Use one of the following commands.

```bash
CUDA_VISIBLE_DEVICES=0 julia --project="$JE_GPU" -e '
    import CUDA
    using Jexpresso
    Jexpresso.run_case("ShallowWater", "NorthAtlanticReducedGravity20S75N")'
```

```bash
CUDA_VISIBLE_DEVICES=0,1 julia --project="$JE_GPU" -e '
    using MPI
    env = ENV["JE_GPU"]
    code = "import CUDA; using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"NorthAtlanticReducedGravity20S75N\")"
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --project=$env -e $code`)'
```

## Check output and resume

Output is under `output/ShallowWater/NorthAtlanticReducedGravity20S75N/`.
Keep the matching forest and all VTK pieces together. In the level 2 short run,
snapshot 4 is the 200 s checkpoint immediately before adaptation.
For level 1 it is at 400 s. To resume the level 2 run, keep its settings,
set `:lrestart_sphere_vtk => true`, `:restart_sphere_iout => 4` and
`:restart_sphere_input_dir` to the directory containing `sphere_0004.pvtu`
(or `sphere_0004.vtu` for one rank). Keep the original `:tinit` and
`:Δt`. Use four remaining outputs to compare at the original cadence.
The [restart guide](../../../docs/sphere_restart.md) covers CPU and GPU
continuation from a different MPI partition. Compare physical time, mesh,
depth, momentum and both DynSGS histories against the
[validation results](../../../docs/src/features/performance.md).
