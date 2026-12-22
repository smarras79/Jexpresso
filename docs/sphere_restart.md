# Spherical shallow-water AMR and restart

The North Atlantic reduced-gravity cases read the four conservative fields
`phi`, `phiu`, `phiv` and `phiw` from spherical VTK output. A checkpoint can
be written by a different number of MPI ranks. Keep the Gmsh file, geometry
settings, polynomial order and physical model unchanged.

## Curved elements

In `ShallowWater/NorthAtlanticReducedGravity20S75N/user_inputs.jl`, `lvl` sets
the uniform starting level and `adaptive` enables local adaptation. They
can be used separately or together. The default is level zero with
adaptation off. The case chooses a fixed step of 500 s divided by two
for each permitted refinement level. Check the CFL number for the target
mesh and forcing before using a long integration.

The mesh reader checks the original Gmsh vertices for a common radius,
projects the new LGL nodes onto the sphere and enforces the explicit
`(:latitude, 75.0)` boundary. Children inherit the root element's
Gordon-Hall displacement in reference coordinates. The optional
`:sphere_area` gives the reference area for metric check M4. The default
is `4πR²` for a full sphere. For this basin the reference is the signed
solid angle of the Gmsh boundary times `R²`, with each northern segment
contributing `Δlongitude * (1 - sin(75°))` to the solid angle. The other
segments follow great circles.

A shell case using `:lamr` defines
`user_sphere_adapt_flags!(flags, mesh, q, inputs, t)`. Fill the local
element flags with `refine_flag`, `coarsen_flag` or `nothing_flag`.
The North Atlantic hook measures the range of layer thickness over
each element. It refines above `:amr_depth_range` metres and requests
coarsening below one quarter of the threshold, respecting the initial
level and `:amr_max_level`. Coarsening requires a full sibling family.

The surface solver assembles a shared fine node once. The transpose
of the half-edge interpolation folds its residual and mass onto the
coarse edge. Interpolating back after division preserves a constant
field. After changing the mesh, the solver transfers the four state
components, reference fields and both DynSGS history layers. It applies
coastal wall constraints before interpolating the hanging nodes and
projects the resulting momenta onto their local tangent planes.
`:swe_conserve_volume` corrects the change in total volume from remeshing.

Use `:lcfl_dt => false` with a finite positive `:Δt`. Both the duration
and `:amr_start_time` must be whole numbers of steps. The first pass
occurs after the delay plus `:amr_freq` steps. Later passes are separated
by `:amr_freq` steps. The seasonal wind is rebuilt for the new grid.
POD recording and stochastic shell forcing require a fixed mesh. The
CPU implementation uses collective MPI exchanges for the hanging-edge
data. The [JACC path](sphere_jacc.md) applies these constraints on the GPU
and exchanges the required interface values through host MPI buffers.

## Continue a run

Keep the saved directory separate from the new output. For a parallel run,
keep the `.pvtu` manifest together with the subdirectory containing its VTU
pieces. A serial run writes a single `.vtu` file. Select the containing
directory and snapshot number in the case's input dictionary.

```julia
:lrestart_sphere_vtk      => true,
:restart_sphere_input_dir => "/path/to/saved/output",
:restart_sphere_iout      => 4,       # sphere_0004
:tend                     => 800.0,
:lcfl_dt                  => false,
:Δt                       => 100.0,
```

Index zero selects `sphere_grid_ho`. Output numbering starts again after a
restart. Compare files by `TimeValue`, which sets the new start time.
For a legacy file without that field, set `:restart_sphere_time` explicitly.

## What is restored

Each piece records the saved rank count, order and time. The reader uses
global element IDs (`gel_id`) and the VTK subcell connectivity to find
tensor nodes. It checks all three coordinates and shared copies. This also
works when a partition's element IDs are noncontiguous. Each rank reads the
field arrays of the pieces that overlap its elements.

A fixed, uniformly refined shell retains the original Gmsh cell order in
`gel_id`. Each root owns a consecutive block of `4^level` IDs in child Morton
order, even if p4est stores the roots in spatial order. Dynamic AMR uses the
global quadrant order restored from the matching forest checkpoint.

With shell DynSGS, the output includes two previous states in
`dsgs_qnm1_*` and `dsgs_qnm2_*`, the history count `dsgs_nhist` and the
actual fixed step `dsgs_dt`. The first RHS evaluation after restart uses
these states for BDF2. Use the same actual time step and choose a final time
an integer number of steps after the checkpoint. A changed step is rejected.
The solver takes the maximum viscosity over all incident elements for
`mu_dsgs`, including contributions from other ranks at shared nodes. This
field is a diagnostic. The restart reads the two saved state histories.

Legacy snapshots lack global element IDs. Each rank scans the saved pieces
and matches exact Cartesian coordinates. If no history is available, the
reader warns when DynSGS is enabled and starts its history from the saved
state. The resulting solution can differ from a continuous run.

For dynamic AMR, keep the matching `.p4est` file beside each VTK
snapshot. Set `:lamr => true` and `:lrestart_sphere_vtk => true`, keeping
the original `:tinit`, adaptation schedule and marking settings. Loading
repartitions the forest before the state is read. A checkpoint at an
adaptation time describes the mesh immediately before that pass. The
restart writes its initial frame on this mesh, then runs the pending
pass once. Stochastic forcing state is not recorded.

## Resume a CPU checkpoint on GPUs

For the North Atlantic 20S–75N case, set `adaptive = true`, enable the
restart keys above and set `:ljacc => true`. Retain the original step,
initial refinement level, marking threshold and adaptation interval.
Run the [JACC launcher](sphere_jacc.md) with one process per GPU. A
checkpoint from four CPU ranks can be read on two GPUs without merging
VTK pieces. At a 400 s checkpoint with 100 s steps, look for the restored
history count of 5 and the original step size in the log.

The [validation results](src/features/performance.md) include the comparison
with continuous CPU integration.

## Regression

Run the small synthetic restart test in serial or on two MPI ranks.

```sh
julia --project=. test/test_sphere_restart.jl
mpiexec -n 2 julia --project=. test/test_sphere_restart.jl
```

For a physical comparison, use `ShallowWater/NorthAtlanticReducedGravity20S75N`
with `nop=4`, no refinement, the supplied monthly wind and DynSGS. Set a
finite `Δt=100.0`, `lcfl_dt=false`, `lwrite_initial=true`, `tend=800.0`
and `ndiagnostics_outputs=8`. Start from rest on four ranks. Then use the
same 400 s checkpoint (index 4) for one, four and eight ranks, with
`ndiagnostics_outputs=4`. Pass the four output directories in that order.

```sh
julia --project=. test/check_sphere_restart.jl continuous4 restart1 restart4 restart8
```

The checker verifies the saved history against previous frames and compares
all 25 nodes of each spectral element at 400, 500, 600, 700 and 800 s.
The maximum allowed differences are 1e-9 m for depth, 1e-11 m/s for velocity
components and 1e-11 in each conservative or history component.

For the dynamic regression, use the same short run and set these inputs
on the continuous and restarted runs.

```julia
:lamr            => true,
:amr_freq        => 2,
:amr_max_level   => 1,
:amr_depth_range => 0.001,
```

```sh
julia --project=. test/check_sphere_restart.jl --amr continuous4 restart1 restart4 restart8
```

This test compares forests and the transferred history on the current
mesh. It also checks previous frames directly when the grid is unchanged.
The short two-rank CI test in `test/test_sphere_amr.jl` covers uniform
refinement, hanging-edge assembly and coarsening on a closed shell.
