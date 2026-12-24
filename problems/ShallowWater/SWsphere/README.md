# SWsphere — the Galewsky jet on a cubed sphere

This case solves the shallow water equations for the barotropically
unstable jet of Galewsky et al. (2004) using the formulation of Marras,
Kopera & Giraldo (2015). The default run uses continuous Galerkin spectral
elements (`:nop => 5`) on a fixed [600-element grid](cubed_sphere.msh).
`CarpenterKennedy2N54()` advances the solution for six simulated days.
A projection keeps momentum tangent to the sphere.

## Run it

Follow [steps 1–3 of the installation guide](../../../INSTALL.md) with
Julia 1.11. Run the commands from the Jexpresso root in a fresh Julia
session. The grid ships with the case. Restart Julia after pulling
changes so `run_case` loads the updated solver as well as the case files.

Choose a first run in [user_inputs.jl](user_inputs.jl).

| Goal | Settings |
|---|---|
| Inspect the grid | Set `:lgrid_only => true`. This takes precedence over `:linit_only`. |
| Inspect the initial jet | Set `:linit_only => true` and leave `:lgrid_only` off. |
| Run the six-day benchmark | Leave both flags at their default `false`. |
| Try eight steps with local refinement | Follow [Adaptive mesh refinement](#adaptive-mesh-refinement) before launching. |

### On the CPU

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --project=. -e 'using Jexpresso; Jexpresso.run_case("ShallowWater", "SWsphere")'
```

### In parallel

Use one Julia thread per rank. MPI.jl supplies the launcher for this
four-rank CPU run.

```bash
julia --project=. -e '
    using MPI
    code = "using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"SWsphere\")"
    run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. -e $code`)'
```

### GPU support

Leave `:ljacc` disabled (the default). The shell JACC solver currently accepts only the
[North Atlantic reduced-gravity case](../NorthAtlanticReducedGravity20S75N/README.md#one-or-two-nvidia-gpus).
Setting `:ljacc => true` in `SWsphere` stops the run during setup.

## Initial refinement

For one uniform refinement, add `:linitial_refine => true` and
`:init_refine_lvl => 1` to [user_inputs.jl](user_inputs.jl) and leave
`:lamr` off. Each quadrilateral splits into four, giving 2,400 elements
for the entire run. To change the base resolution, see
[Regenerate the grid](../../../docs/swsphere.md#regenerate-the-grid).

## Adaptive mesh refinement

The supplied case has no marking function. For a short CPU or MPI test,
start with the original files and make the two edits below. The example
uses a fixed step of 30 s, disables POD and allows refinement from level
0 to level 1.

**1. Set the schedule and thresholds.** In [user_inputs.jl](user_inputs.jl),
update existing entries in `Dict(...)` and add the missing ones.
**Checking every two steps is only for this eight-step test.**

```julia
:lamr                 => true,
:amr_max_level        => 1,
:amr_freq             => 2,
:amr_start_time       => 0.0,
:amr_depth_range      => 100.0,
:coarsen_depth_range  => 25.0,
:lcfl_dt              => false,
:Δt                   => 30.0,
:tend                 => 240.0,
:ndiagnostics_outputs => 8,
:ndiagnostics_prints  => 1,
:lpod                 => false,
```

**2. Define the marking rule.** Append this function at file scope in
[initialize.jl](initialize.jl). The first state component is geopotential
`φ = g h`. Dividing its nodal range by gravity gives the depth range
`Δh` in metres within each element.

```julia
function user_sphere_adapt_flags!(flags, mesh, q, inputs, t)
    refine = inputs[:amr_depth_range]
    coarsen = inputs[:coarsen_depth_range]
    0 <= coarsen < refine || error("Expected 0 <= coarsen < refine")
    floor_level = inputs[:linitial_refine] ? inputs[:init_refine_lvl] : 0
    for e in eachindex(flags)
        nodes = view(mesh.connijk, e, :, :, 1)
        lo, hi = extrema(view(q.qn, nodes, 1))
        Δh = (hi - lo) / inputs[:galewsky_gravity]
        if Δh > refine && mesh.ad_lvl[e] < inputs[:amr_max_level]
            flags[e] = refine_flag
        elseif Δh < coarsen && mesh.ad_lvl[e] > floor_level
            flags[e] = coarsen_flag
        else
            flags[e] = nothing_flag
        end
    end
end
```

**Run the [CPU](#on-the-cpu) or [MPI](#in-parallel) command.** Look for
`Shell AMR` at 60, 120 and 180 s. The first check changes the mesh from
600 to 840 elements. The next two leave it at 840.

### Adjust the marking rule and frequency

| Input | Effect in the example |
|---|---|
| `:amr_depth_range` | Refine above 100 m. Lower it to 50 m to mark more elements. |
| `:coarsen_depth_range` | Request coarsening below 25 m. Raise it to 40 m to coarsen sooner. All four siblings must qualify. |
| `:amr_max_level` | Cap refinement at level 1. The callback preserves the initial level as a lower bound. |
| `:amr_freq` | Check every N steps, independently of output. The first check follows `:amr_start_time` plus one interval. |

To use a different indicator, change the calculation of `Δh` and both
comparisons in `user_sphere_adapt_flags!`. Keep the level checks.
The rule requests no change for `25 m ≤ Δh ≤ 100 m`. Mesh balancing can
still refine an unmarked neighbor.

For longer runs, divide the desired interval by `:Δt` to get a positive
integer `:amr_freq`. With a 30 s step, set `:amr_freq => 120` for hourly
checks. Set `:tend` past the first check. Compare with a shorter interval
to check that refinement follows the jet, and recheck the CFL number on
finer meshes. See the [shell AMR requirements](../../../docs/sphere_restart.md#curved-elements).

## Output

Save any previous results before rerunning. The default directory is
`output/ShallowWater/SWsphere/output/`. Open `sphere_grid_ho` for the
initial state and `sphere_0001` onward for the time series. In ParaView,
open the `.vtu` files for one rank or the `.pvtu` files for MPI.

- **Six-day run.** Color by `vorticity` to see the jet roll up around
  days 4–6. Use `velocity` for glyphs and `w` to check radial drift.
- **AMR test.** Color by the cell field `ad_lvl`. Snapshots precede
  adaptation, so compare `sphere_0002` (60 s) with `sphere_0003` (90 s)
  to see the first refinement.
- **POD.** The default fixed-mesh run computes modes at the end. Set
  `:lpod => false` to skip this step. See [POD files and plots](../../../docs/POD.md#4-what-it-writes).

## References

- [Cubed-sphere geometry and numbering](../../../docs/swsphere.md#cubed-sphere-mesh)
  and [map selection](../../../docs/swsphere.md#cubed-sphere-maps)
- [Galewsky initial condition](../../../docs/swsphere.md#galewsky-initial-condition)
  and [shallow water equations](../../../docs/swsphere.md#shallow-water-equations)
- [Space and time discretization](../../../docs/swsphere.md#space-and-time-discretization)
  and [numerical checks](../../../docs/swsphere.md#numerical-checks)
- [MPI assembly and scaling](../../../docs/swsphere.md#mpi-assembly-and-scaling),
  [VTK fields](../../../docs/swsphere.md#vtk-fields) and [POD modes](../../../docs/swsphere.md#pod-modes)
- [Ten-day SSPRK33 test case](../../../test/CI-runs/ShallowWater/SWsphere/README.md)
