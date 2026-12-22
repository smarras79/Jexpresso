# North Atlantic integration with JACC

The `NorthAtlanticReducedGravity20S75N` case supports one GPU per MPI rank.
The default run uses the CPU. For a GPU run, set `:ljacc => true` in the
case inputs and keep `:backend` at its CPU default for FP64 mesh setup.
Use SSPRK54, domain DynSGS norms, seasonal wind, coastal walls and the
conservative wet/dry settings. The fixed mesh and dynamic AMR use the
same device kernels. Modal filtering, stochastic forcing, element-local
norms and a separate velocity cap are outside this path.

For saved fields, see [restart on a new partition](sphere_restart.md).
[Validation and performance](src/features/performance.md) separates fixed-grid
timing from the short dynamic AMR checks.

## Environment

Run these commands on the GPU host from a Jexpresso checkout. Point
`JEGEOM` to an installed JeGeom.jl source tree. The GPU environment is
separate so the normal CPU installation does not need CUDA. This example
uses Julia 1.11.5, JACC 1.5.1, CUDA.jl 5.8.5 and MPI.jl 0.20.22. The
CUDA 5 configuration works with LinearOperators 2.11 and PrettyTables 2.4.

```bash
export JEGEOM=/path/to/JeGeom.jl
export JE_ROOT="$PWD"
export JE_GPU="$(mktemp -d)"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat > "$JE_GPU/LocalPreferences.toml" <<'PREFS'
[JACC]
backends = ["threads", "cuda"]
default_backend = "cuda"
PREFS
julia --startup-file=no --project="$JE_GPU" -e '
    using Pkg
    Pkg.develop([PackageSpec(path=ENV["JE_ROOT"]), PackageSpec(path=ENV["JEGEOM"])])
    Pkg.add([PackageSpec(name="CUDA", version="5.8.5"),
             PackageSpec(name="JACC", version="1.5.1"),
             PackageSpec(name="MPI", version="0.20.22")]; preserve=Pkg.PRESERVE_NONE)
    Pkg.instantiate()
'
```

The measured configuration also sets `compat = false` under
`[CUDA_Driver_jll]` to use the host driver. Expose the same ordered
set of GPUs to all local ranks. Each process selects the device corresponding to its rank in the
node's shared-memory communicator. The code rejects oversubscription.

With `:ljacc => true`, run the case from the checkout. Check `:tend` first,
since the production input requests a 40-year spin-up.

```bash
julia --startup-file=no --project="$JE_GPU" -e '
    using MPI
    code = "import CUDA; using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"NorthAtlanticReducedGravity20S75N\")"
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $code`)
'
```

Give each rank access to CPU cores local to its GPU. On a dual-socket
Xeon Gold 6258R host with two RTX 3090s, allowing four physical cores per
rank worked better than pinning all its threads to one core. Julia and
BLAS each used one thread. Check the device topology and rank affinity
on the target system before comparing throughput.

## Dynamic refinement

In the North Atlantic input file, set `adaptive = true` and `:ljacc => true`.
Keep `:lcfl_dt => false`. The deck computes the fixed time step from the
maximum level. `lvl` controls the initial uniform refinement. For a short
test that triggers mesh changes, use the standalone AMR regression below.

JeGeom and MPI handle marking, refinement, coarsening and repartitioning
on the host. At each mesh change Jexpresso transfers the state, reference
fields and both DynSGS histories using the same interpolation and projection
as the CPU run. Volume correction uses Kahan compensated summation on
each rank before the MPI mass reduction. This limits the effect of local
summation order on the ratio of pre- and post-adaptation volumes. The solver
rebuilds the device arrays, wall data, wind and communication buffers
on the new partition. An unchanged mesh reuses the JACC cache across time windows.
Keep the matching forest and VTK files together for [restart](sphere_restart.md).

The GPU constraint operators use the interpolation rows and inverse
constrained mass from the host mesh. Each rank includes the ancestors of
its local interface nodes and the descendants needed for residuals.
Only remote dependencies pass through the host MPI assembler. After
ordinary DSS the device folds fine residuals onto coarse nodes in reverse
dependency order, applies the constrained inverse mass and interpolates
back to the fine side. The conservative limiter uses this same operation
for corrections. After each stage, the device interpolates the constrained
state after wall treatment and projects the momentum onto the sphere.
Each destination has a single writer, including corners shared by several
edges.

## Execution and memory

The solver builds a JACC cache per mesh after the CPU mesh and physical
parameters are ready. OrdinaryDiffEq advances the device state with the
same SSPRK54 algorithm and stage order as the CPU. The first RHS of a step
computes the DynSGS coefficient from the surface divergence, wind forcing
and BDF2 history. Subsequent stages reuse it. The step limiter advances
both history fields on the device.

Element residuals are gathered by node in a fixed order. Each rank
packs only shared rows into four-column buffers for the existing MPI
assembler. The mass scaling follows the owner reduction and return.
This works without CUDA-aware MPI. Diagnostics and VTK
output read the state back to the host. The diagnostic `mu_dsgs` is the
maximum incident element viscosity at each node across all ranks.

The cache holds a launch specification for each grid size. All launches
use the integration task's CUDA stream, with no dynamic shared memory.
Dependent kernels run in stream order. The solver synchronizes before
reading partials, exchanging shared rows or copying output to the host.
Keep the integration on the task that created the cache.

The limiter, projection and DynSGS statistics first use up to 32,768
threads with strided work. A second device pass combines columns by
sum, minimum or maximum in a fixed order. Only the compact buffer of up
to 1,024 rows and six FP64 columns is copied back. The extra device
workspace holds at most 32,768 × 5 FP64 values (1.25 MiB) per rank.
The six domain means retain their original summation order. Sums of
viscosity and redistributed water can differ in the last bits because
the two passes group terms differently.

## Fixed-mesh regression

Use a fresh working directory for each launch. The test builds a short
input deck, leaving the case files untouched. It runs 100 steps of 500 s
each and writes the initial state and four solution frames. The CPU
reference runs with `--cpu`. Run the commands below with the environment
above and two available GPUs.

```bash
export JE_RUN="$(mktemp -d)"
for job in cpu1 gpu1 gpu2; do
    mkdir "$JE_RUN/$job"
    (cd "$JE_RUN/$job" && JE_JOB=$job julia --startup-file=no --project="$JE_GPU" -e '
        using MPI
        job = ENV["JE_JOB"]
        ranks = job == "gpu2" ? 2 : 1
        flags = job == "cpu1" ? ["--cpu"] : String[]
        script = joinpath(ENV["JE_ROOT"], "test", "test_sphere_jacc.jl")
        run(`$(MPI.mpiexec()) -n $ranks $(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) $script $flags`)
    ') || exit 1
done
out=output/ShallowWater/NorthAtlanticReducedGravity20S75N
julia --startup-file=no --project="$JE_GPU" test/check_sphere_restart.jl --jacc \
    "$JE_RUN/cpu1/$out"/output-* "$JE_RUN/gpu1/$out"/output-* "$JE_RUN/gpu2/$out"/output-*
julia --startup-file=no --project="$JE_GPU" test/test_sphere_wetdry.jl --jacc
```

The comparator aligns the 25 nodes of each spectral element by its
global ID, checks the physical and conservative fields, both history
levels and the diagnostic viscosity. The wet/dry test also exercises a
dry shared point, a fast film and reductions with uneven group sizes.

After the first step, the GPU test checks CUDA.jl allocation counts and
bytes around each call to the full RHS, including DynSGS and exchange.
The per-rank sample consists of 99 coefficient updates and 396 reuse
calls. A separate 1 MiB allocation checks the counter. This measurement
excludes solver setup, stage limiters, integrator internals, host
allocations, driver internals and output. The synchronization used for
this test affects timing.

## Dynamic AMR regression

Run in a fresh directory with the same environment. The regression uses
eight 100 s steps, an adaptation interval of two steps, a maximum level
of one and a depth range threshold of 0.001 m. These settings exercise the
interface kernels and transfers in a short run.

```bash
export JE_RUN="$(mktemp -d)"
for job in cpu1 gpu1 gpu2; do
    mkdir "$JE_RUN/$job"
    (cd "$JE_RUN/$job" && JE_JOB=$job julia --startup-file=no --project="$JE_GPU" -e '
        using MPI
        job = ENV["JE_JOB"]
        ranks = job == "gpu2" ? 2 : 1
        flags = job == "cpu1" ? ["--cpu", "--amr"] : ["--amr"]
        script = joinpath(ENV["JE_ROOT"], "test", "test_sphere_jacc.jl")
        run(`$(MPI.mpiexec()) -n $ranks $(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) $script $flags`)
    ') || exit 1
done
out=output/ShallowWater/NorthAtlanticReducedGravity20S75N
julia --startup-file=no --project="$JE_GPU" "$JE_ROOT/test/check_sphere_restart.jl" --jacc-amr \
    "$JE_RUN/cpu1/$out"/output-* "$JE_RUN/gpu1/$out"/output-* "$JE_RUN/gpu2/$out"/output-*
```

The check compares all nine forests and their state, history and viscosity
fields. The RHS allocation check includes the first call after every
adaptation. To exercise nested interfaces and a partition with no local
constraints, run `test/test_sphere_amr.jl --jacc` on one and two ranks.
