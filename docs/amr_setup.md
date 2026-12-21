# Setting up and running AMR cases (2D and 3D)

This is a practical guide to enabling adaptive mesh refinement (AMR) in a
Jexpresso case, based on the two minimal reference cases
(`problems/CompEuler/theta_amr` for 2D, `problems/CompEuler/3d_amr` for 3D)
and the most feature-complete AMR case in the tree
(`problems/CompEuler/giga_les_MOST_amr`, which additionally uses pre-adaptation
and VTK/p4est-forest restart).

`JeGeom.P4estForest` uses quadtrees for 2D elements and octrees for 3D
elements. Each adaptation rebalances the leaves across MPI ranks and
transfers the state to the new partition.

For a spherical surface in 3D, see [curved shell AMR and restart](sphere_restart.md).
Its surface equations use a separate marking hook and time loop. The
following input examples apply to the planar and volume solvers.

For a local JeGeom checkout, run `Pkg.develop(path="/path/to/JeGeom.jl")`
in Julia with the Jexpresso project active, then run `Pkg.instantiate()`.

## 1. Minimal setup: `:lamr`

The smallest AMR-enabled case needs three keys in `user_inputs.jl`:

```julia
:lamr          => true,   # turns AMR on; this also flips the internal :ladapt flag
:amr_freq      => 200,    # re-evaluate refine/coarsen flags every N base timesteps
:amr_max_level => 1,      # maximum octree refinement level (each level halves Δx)
```

The interval between AMR passes is `amr_freq * Δt`. The first pass is due
one interval after the original `:tinit` plus the optional `:amr_start_time`
delay. The last time span ends at `:tend`, even for a partial interval.
See `_initial_time_window` in `src/io/mod_inputs.jl` and `amr_strategy!` in
`src/kernel/Adaptivity/Projection.jl`.

`:Δt` is the base step on the coarsest mesh. Each time window starts
with a step scaled by the maximum refinement level across all ranks.

```julia
dt = Δt / 2^ad_lvl_max
```

With `:ode_adaptive_solver => true` and an adaptive integrator, the solver
can then adjust the step. MPI ranks in the same simulation use a common
root mean square error. The sum of squared errors and the number of entries
are reduced together, so a shared node contributes once per rank holding it.
This synchronizes step decisions within a run. Changing the partition can
change the weights of shared nodes and hence the time steps.

You also need a genuinely `N`-dimensional coarse mesh — set `:gmsh_filename`
to a mesh whose vertices carry exactly `Dc` coordinates for a `Dc`-dimensional
problem. If the mesh model reports `Dp != Dc` (check with the snippet in
the FAQ), AMR will fail with an `AssertionError` while building the forest,
not a useful message about the mesh.

## 2. Required user code: `user_get_adapt_flags!`

Every AMR case must define, in its `initialize.jl`, the function that decides
which elements refine, coarsen, or stay put. Its signature is fixed by the
caller (`do_adapt!` in `src/kernel/Adaptivity/Projection.jl:3079-3093`) and is
the **same for 2D and 3D** — it always receives the full set of microphysics
fields even if your case doesn't use moisture (`Tabs, qn, qc, qi, qr, qs, qg,
Pr, Ps, Pg, S_micro, qsatt` are just unused parameters in a dry case):

```julia
function user_get_adapt_flags!(adapt_flags, inputs, old_ad_lvl, q, qe,
                               Tabs, qn, qc, qi, qr,
                               qs, qg, Pr, Ps, Pg,
                               S_micro, qsatt,
                               connijk, nelem, ngl,
                               coords,
                               max_level)
    # ... set adapt_flags[iel] = refine_flag / coarsen_flag / nothing_flag
end
```

Inside, loop over elements and set `adapt_flags[iel]` per element using your
own refinement criterion, gated by `old_ad_lvl[iel] < max_level` (don't refine
past the ceiling) and `old_ad_lvl[iel] > <floor>` (don't coarsen below it).
`refine_flag`, `coarsen_flag`, and `nothing_flag` are Jexpresso constants; any
element left unset defaults to `nothing_flag`.

**2D vs 3D differences** (see `theta_amr/initialize.jl` vs
`giga_les_MOST_amr/initialize.jl`):
- 2D: `connijk[iel, i, j]` indexed with two loop indices `i,j = 1:ngl`
  (`ngl*ngl` nodes per element).
- 3D: `connijk[iel, i, j, k]` indexed with three loop indices
  (`ngl*ngl*ngl` nodes per element).
- `coords` is `mesh.coords`, a `3 × npoin` array — `coords[1, ip]` /
  `coords[2, ip]` are x/y in both cases, `coords[3, ip]` is z in 3D only.

`theta_amr`'s version is the simplest reference: it refines where a
potential-temperature perturbation `θ - θ_ref` exceeds a tolerance, and
coarsens everywhere else. `giga_les_MOST_amr`'s version is more elaborate
(refines on cloud/precipitation fields `qn`, with height-dependent coarsening
floors) but follows the exact same contract.

## 3. Two different kinds of "pre-refinement"

These are easy to confuse — they run at different times and solve different
problems.

### `:linitial_refine` — static uniform refinement, no user function needed

```julia
:linitial_refine => true,
:init_refine_lvl => 1,   # uniform refinement levels applied once, before t=0
```

Uniformly refines the whole coarse mesh `init_refine_lvl` times before the
run starts. No refine/coarsen criterion involved — every element gets
refined the same number of times. Cheap way to start at a finer base
resolution without writing a finer mesh file.

### `:lpreadapt` — criterion-driven pre-refinement, needs `user_get_preadapt_flags!`

```julia
:lpreadapt         => true,
:preadapt_max_level => 2,
```

Before initialization the mesh driver fills `mesh.coords` on each pass
and calls `user_get_preadapt_flags!` from the case's `initialize.jl`.
The three rows hold x, y and z. Unused directions are zero. The function
can use the current geometry and level. Solution fields become available
later, in `user_get_adapt_flags!`. Refinement stops when the mesh stops
changing or reaches `:preadapt_max_level`.

In `CompEuler/3d_amr` any node strictly inside the x-z box marks its
element for refinement. The combined loop exits at the first hit.
`CompEuler/theta_amr` uses the corresponding x-y box in 2D.

```julia
function user_get_preadapt_flags!(adapt_flags, inputs, mesh, old_ad_lvl, connijk, nelem, ngl, max_level)
    for iel = 1:nelem
        adapt_flags[iel] = nothing_flag
        old_ad_lvl[iel] >= max_level && continue
        for i = 1:ngl, j = 1:ngl, k = 1:ngl
            ip = connijk[iel, i, j, k]
            if abs(mesh.coords[1, ip]) < 1500 && abs(mesh.coords[3, ip] - 5000) < 1500
                adapt_flags[iel] = refine_flag
                break
            end
        end
    end
end
```

`:lamr`, `:lpreadapt`, and `:linitial_refine` are independent switches and can
combine (e.g. pre-adapt to bias the initial mesh, then let runtime AMR take
over), but a case using `:lpreadapt` must define
`user_get_preadapt_flags!`, and any case using `:lamr` must define
`user_get_adapt_flags!` — both are simple `UndefVarError`/`MethodError`s at
runtime if missing, not caught at setup time.

## 3b. Periodic boundaries and load balancing

Meshes with physical boundary tags `"periodicx"`, `"periodicy"` or
`"periodicz"` use p4est periodic connectivity. AMR crosses a periodic seam
with the standard nonconforming mortar constraints (`:ncf`); no extra deck
keys are required. The 3D reference case is `problems/AdvDiff/3d_periodic`.

After each refinement/coarsening pass, leaves are repartitioned across ranks
(keeping sibling families together so they can coarsen later) and the nodal
state is copied/interpolated from the old elements to their new owners, with
shared nodes synchronized across ranks. After the transfer, coincident
copies of a node use the value from the highest global element ID. This
also applies on one rank, where coarse and fine elements can have separate
local copies of the same node.

### Interpolation on hanging faces

For 3D spatial constraints each parent node line uses the coordinate
with the largest span. Local and remote parent coordinates use the same rule.
Remote faces are matched by their ordered list of global node IDs. Each
position retains its physical coordinates even if periodic endpoints
share a global ID. For a face flattened at `(i-1)*ngl+j`, the first matrix
acts on `j` and the second on `i`. The lines must have distinct dominant
axes and each projected parent line must have distinct nodes.

Run the geometry and MPI step checks with the MPI launcher for this project.

```bash
mpiexecjl -n 4 julia --project=. test/test_amr_geometry.jl
mpiexecjl -n 4 julia --project=. test/test_mpi_adaptive.jl
```

## 4. Restart with AMR: `:lrestart_amr`

```julia
:lrestart_amr => true,
# :restart_vtk_iout => 12,   # optional: explicit iter_N to resume from;
                             # if omitted, restarts from the LAST entry in
                             # simulation.pvd (read_pvd_last_entry)
```

A diagnostic callback saves `iter_N/iter_N.p4est` and the matching VTK
fields **before** any adaptation due at that time. Keep the original
`:tinit`, `:amr_start_time`, `:amr_freq`, `:Δt` and diagnostic schedule in
the restart deck. Set `:restart_vtk_input_dir` to the directory containing
the original `iter_N` folders when writing to a separate output directory.
The restart can use a different number of MPI ranks. Keep the same base
mesh, polynomial order and fields. All ranks need access to the saved
forest and VTU pieces. Keep `iter_N.pvtu` next to `iter_N/` so the reader
can distinguish the saved pieces from stale files. Without the manifest
the directory must contain exactly the original numbered pieces.

1. `sem_setup` loads the saved JeGeom forest, reconstructs the mesh with
   empty adapt flags and restores `mesh.ad_lvl`.
2. Your case's `initialize.jl` must then read the matching solution data back
   in. Add this at the end of `initialize()`, after building/initializing
   `q` as normal:

   ```julia
   if get(inputs, :lrestart_amr, false)
       read_vtk_amr_restart!(q, mesh, inputs; output_dir=OUTPUT_DIR,
                        varnames=["ρ", "u", "w", "θ", "p"])  # your case's qoutvars
   end
   ```

   `read_vtk_amr_restart!` (in `src/io/write_output.jl`) is a case-agnostic
   utility — it takes the point-data variable names to read as `varnames`
   (defaulting to giga_les's 7-variable moist set if omitted), so pass your
   own case's `qoutvars` list here.

   The saved pieces follow the global leaf order of the p4est forest.
   Ranks share the work of reading the piece headers to determine their
   leaf ranges. Each rank then reads solution data only from pieces that
   overlap its new range. VTK cell connectivity maps tensor nodes to the
   new local point numbers. The reader checks coordinates and, when
   present, global element IDs and refinement levels against the forest.

3. You must also define `user_read_vtu_point_data!` in the case's
   `user_primitives.jl` — it's how `read_vtk_amr_restart!` turns the primitive
   VTK fields back into your conserved state `q.qn`:

   ```julia
   function user_read_vtu_point_data!(q, vars, ip_map, mesh)
       # Each field is already in local mesh order. ip_map is 1:mesh.npoin.
       for ip = 1:mesh.npoin
           j = ip_map[ip]
           ρ = vars["ρ"][j]
           q.qn[ip, 1] = ρ
           q.qn[ip, 2] = ρ * vars["u"][j]
           # ... reconstruct the rest of your conserved variables ...
           q.qn[ip, end] = vars["p"][j]
       end
   end
   ```

   `read_vtk_amr_restart!` raises a clear error naming this function if it's
   missing, rather than failing deep inside VTK parsing.

4. The driver keeps the restored solution and computes the reference state
   on the loaded mesh. At an AMR boundary with time left to integrate, it
   calls `amr_strategy!` once before the first step. Between boundaries it
   integrates on the saved mesh until the next scheduled pass.

For `CompEuler/3d_amr`, the base step is 0.2 s and the interval is 50 s.
Resuming `iter_5` at 400 s to reach 500 s runs AMR at 400 and 450 s.
A snapshot at 425 s would first advance to 450 s.

For a four-rank run that writes `iter_5` and continues to `iter_6`, set
`:lrestart_amr => true`, `:restart_vtk_iout => 5` and
`:restart_vtk_input_dir` to the four-rank output directory. Run the same
case with one and eight ranks in separate output directories. Compare
the three snapshots at 500 s with

```bash
julia --project=. test/test_amr_restart.jl saved4/iter_6 resumed1/iter_6 resumed8/iter_6
```

The test compares the forest, global element order, refinement levels,
coordinates and six fields in VTK subcell and corner order. For equal
rank counts it also checks local point numbering exactly. With different
rank counts a shared node can be computed from a different element, so
the coordinate tolerance is eight floating-point spacings at the domain
scale. Without arguments the test checks scheduling and partition changes
on a small mesh.

### Periodic scalar advection

`AdvDiff/3d_periodic` transports a compact scalar pulse at velocity
`(0.2, 0.2, 0)` on a box of side length 2. The reference field is zero.
On restart the case restores `u` directly from the VTU pieces. Keep
`:tinit => 0.0`, `:tend => 10.0` and `:diagnostics_at_times => 1:1:10`.

Run four ranks through 10 s. To resume at the periodic corner at 5 s,
set `:lrestart_amr => true`, `:restart_vtk_iout => 5` and point
`:restart_vtk_input_dir` at the directory containing `iter_5.pvtu`.
Use separate output directories for one and eight ranks. Pass the three
directories containing the `iter_N` folders to the regression test.

```bash
julia --project=. test/test_amr_restart.jl --periodic saved4 resumed1 resumed8
```

This compares the mesh and full scalar field at each second from 6 to 10.
The test also checks the pulse against the exact translating cone at 5 s
and every subsequent output. For this mesh and order the maximum absolute
nodal error must stay below 0.25 and the minimum above -0.1. These bounds
catch loss of the pulse or growing oscillations even when all runs agree.

### Two-dimensional thermal bubble

`CompEuler/theta_amr` writes a checkpoint at 400 s in `iter_5`. The test
restarts on one, four and eight ranks, repeating the adaptation due at
400 s. At each of the next six outputs through 1000 s it compares the
forest, quadrilateral coordinates and all five output fields
(`ρ`, `u`, `w`, `θ`, `p`) against the continuous four-rank run.

```bash
julia --project=. test/test_amr_restart.jl --theta saved4 resumed1 resumed4 resumed8
```

### Full restart regressions

Link the [sample meshes](../INSTALL.md#2-link-the-sample-meshes) and
allow eight MPI ranks on the same host. Start one Julia process in the
repository root. The script launches each run with `MPI.mpiexec()`.

```bash
julia --project=. test/run_amr_restart.jl 3d_amr
julia --project=. test/run_amr_restart.jl 3d_periodic
julia --project=. test/run_amr_restart.jl theta_amr
```

Omit the case name to run all three tests. Each case runs continuously on four
ranks, then resumes the same `iter_5` checkpoint on one and eight ranks.
The 2D case also checks a four-rank restart.
The script compares the resulting fields and meshes using the checks above.
It keeps a fresh directory under `TMPDIR` for each case and prints the
log paths. The input decks and existing simulation outputs stay untouched.
These runs are separate from the short checks in `Pkg.test()`.

## 5. Quick-reference: AMR-related `user_inputs.jl` keys

| Key | Default | Meaning |
|---|---|---|
| `:lamr` | `false` | Master AMR switch; also sets `:ladapt = true` internally |
| `:amr_freq` | `0` | Base timesteps between AMR passes |
| `:amr_max_level` | `0` | Max refinement level `user_get_adapt_flags!` may request |
| `:amr_start_time` | `0.0` | Delay before the first AMR pass (added into the first `tspan`) |
| `:linitial_refine` | `false` | Uniform static refinement before t=0, no user function |
| `:init_refine_lvl` | `0` | How many uniform refinement passes for `:linitial_refine` |
| `:lpreadapt` | `false` | Criterion-driven static refinement before t=0; also sets `:ladapt = true` |
| `:preadapt_max_level` | `0` | Max level for `:lpreadapt`; also used as the floor `user_get_adapt_flags!` coarsens back down to |
| `:lrestart_amr` | `false` | VTK + p4est forest restart (resumes the real adapted mesh) |
| `:restart_vtk_iout` | auto | Explicit `iter_N` to resume from; omit to restart from the last entry in `simulation.pvd` |

## 6. AMR and the mesh / SEM caches

Ordinary runs cache the mesh topology and the SEM preprocessing (metric terms
+ mass/Laplace matrices) in `<case_dir>/.jexpresso_cache/`, so the second run
of a case skips the gmsh read and the metric build. **Adaptive runs neither
read nor write those caches.** A deck that sets any of `:lamr`, `:ladapt`,
`:lpreadapt`, `:linitial_refine` or `:lrestart_amr` runs on a mesh that is not
the one the cache describes, so `sem_setup` rebuilds every time and prints

```
 # SEM cache: skipped for adaptive run (...) — rebuilding metric terms
```

Caches are also per case: the `<equations>_<case>` tag is part of both the
cache directory and the cache file name, and it is recorded in the
fingerprint stored inside the file. Running `ShallowWater/SoliWaveIsland_amr`
right after `ShallowWater/SoliWaveIsland` — same `.msh`, same `:nop` — cannot
pick up the non-AMR run's mesh or metrics. Three further guards catch anything
that slips through: the fingerprint of every preprocessing-relevant input, a
signature of the `St_mesh`/`St_metrics` field sets (so adding a field to
either struct invalidates every cache on disk automatically), and a shape
check of the loaded payload against the mesh actually in hand.

`clean_cache.sh` removes every cache in the tree if you ever want a clean
slate; `:luse_mesh_cache => false` in a deck turns caching off for that case.

## 7. Testing locally

Invoke as a script, not `-e '...include(...)'` — the latter leaves
`PROGRAM_FILE` unset and silently skips the whole driver (see the
`_LOADED_CASE_DIR`/lazy-loader ordering notes in `src/Jexpresso.jl` if this
ever regresses):

```bash
mpirun -np 1 julia --project=. src/Jexpresso.jl CompEuler theta_amr
mpirun -np 1 julia --project=. src/Jexpresso.jl CompEuler 3d_amr
```

Make sure the `mpirun`/`mpiexec` on your `PATH` matches the MPI
`MPIPreferences`/`MPI.jl` is actually bound to — see
[FAQ.md](../FAQ.md#a-parallel-run-hangs-forever-at-mpiinit--first-collective).
A mismatch here can surface as a confusing, unrelated-looking MPI error deep
inside a `p4est_*` call (e.g. `internal_Comm_size` / "before initializing or
after finalizing") rather than an obvious launcher error.
