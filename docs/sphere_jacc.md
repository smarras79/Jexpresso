# Fixed-grid North Atlantic integration with JACC

The `NorthAtlanticReducedGravity20S75N` case supports one GPU per MPI rank.
The default run uses the CPU. For a GPU run, set `:ljacc => true` in the
case inputs and keep `:backend` at its CPU default for FP64 mesh setup.
Use the supplied fixed grid, SSPRK54, domain DynSGS norms, seasonal wind,
coastal walls and conservative wet/dry settings. Dynamic AMR, hanging
interfaces, modal filtering, stochastic forcing, element-local norms and
a separate velocity cap are outside this path.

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

On supertang the CUDA driver preference is also set to `compat = false`
under `[CUDA_Driver_jll]`. Expose the same ordered set of GPUs to all local
ranks. Each process selects the device corresponding to its rank in the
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

## Execution and memory

The solver builds the JACC cache once after the CPU mesh and physical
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

## Standalone regression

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
