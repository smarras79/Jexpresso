# North Atlantic reduced gravity, 20°S to 75°N

This case uses a 20–100 km mesh with 26,968 quadrilateral elements and
a fourth-order spectral-element discretization. The active layer starts
at rest with a thickness of 400 m. The case directory contains the mesh
and monthly Hellerman–Rosenstein wind climatology. The northern boundary
follows the 75°N parallel on the spherical shell.

## Choose the run length first

The supplied [input file](user_inputs.jl) requests **40 model years**.
For a short check, use the [eight-step CPU and GPU test](../../../docs/sphere_jacc.md)
in a fresh directory. It creates a temporary input file and leaves the
case unchanged.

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
To reproduce the short adaptive run, set `lvl = 0`, `adaptive = true`
and `dt = 100.0`. Change these entries in the input dictionary.

```julia
:Δt                   => dt,
:tend                 => 800.0,
:amr_freq             => 2,
:amr_depth_range      => 0.001,
:ndiagnostics_outputs => 8,
:ndiagnostics_prints  => 1,
```

Keep `:lcfl_dt => false` and `:lwrite_initial => true`. The shorter
interval and lower threshold exercise the mesh changes in eight steps.

## Launch from the Jexpresso root

Follow the [installation guide](../../../INSTALL.md). With
`:ljacc => false`, choose either command for a CPU run.

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity20S75N
./jexp_mpich.sh 4 ShallowWater NorthAtlanticReducedGravity20S75N
```

For a fixed or adaptive GPU run, set `:ljacc => true`. Keep the CPU
mesh backend and follow the [JACC launch instructions](../../../docs/sphere_jacc.md).
Use one MPI process per visible GPU. The launcher must import CUDA before
loading Jexpresso.

## Check output and resume

Output is under `output/ShallowWater/NorthAtlanticReducedGravity20S75N/`.
Keep the matching forest and all VTK pieces together. In the short run,
snapshot 4 is the 400 s checkpoint immediately before adaptation.
The [restart guide](../../../docs/sphere_restart.md) covers CPU and GPU
continuation from a different MPI partition. Compare physical time, mesh,
depth, momentum and both DynSGS histories against the
[validation results](../../../docs/src/features/performance.md).
