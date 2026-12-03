# North Atlantic seasonal wind-driven reduced gravity case

This case is the first Jexpresso step toward the North Atlantic experiment and
Figure 7 of Thiry et al. (2024). It runs a one-active-layer spherical
reduced-gravity model on the existing North Atlantic 100 km mesh, with the
monthly Hellerman--Rosenstein (1983) wind-stress climatology.

The default active-layer thickness is the 400 m top layer used by Thiry. The
reduced gravity is 0.015 m/s^2, water density is 1000 kg/m^3, linear drag is
1e-8 s^-1, and momentum viscosity is 300 m^2/s. Coastlines and the northern
and southern basin edges are solid walls. Positivity, velocity limiting, and
global volume redistribution are enabled so that the thin active layer can be
followed through the full spin-up without silently crossing zero depth.

The northern edge is the parallel 65N, a small circle. The radial projection
that puts the high-order nodes on the sphere leaves those of a straight-sided
edge on the great-circle arc between its two vertices: exact for the southern
edge, which is the equator, but up to 454 m poleward of 65N for the northern
one, which then meets the parallel at up to 1 degree at every vertex. The deck
therefore snaps the northern wall onto the parallel
(`:exact_geometry => Dict("north" => (:latitude, 65.0))`, see
`src/kernel/mesh/exact_geometry.jl`). The coastlines are polylines through
data points and are left as they are.

## Wind data and provenance

The case reads `data/raw/m01.12`, the original ASCII wind-stress archive from
NSF NCAR GDEX dataset d232000:

- dataset: <https://gdex.ucar.edu/datasets/d232000/>
- direct archive: <https://osdf-director.osg-htc.org/ncar/gdex/d232000/m01.12>
- citation: Hellerman, S. and M. Rosenstein (1983), *Normal Monthly Wind
  Stress Over the World Ocean with Error Estimates*, Journal of Physical
  Oceanography, DOI
  [10.1175/1520-0485(1983)013<1093:NMWSOT>2.0.CO;2](https://doi.org/10.1175/1520-0485%281983%29013%3C1093%3ANMWSOT%3E2.0.CO%3B2)
- data license: CC BY 4.0
- downloaded file SHA-256:
  `151d0a48a0ccad49761132a1a71bac5c4e0e559163721e82311a300399fbfc88`

The file contains eastward stress followed by northward stress for each of 12
months. Its native grid is 180 x 90: longitudes 1, 3, ..., 359 degrees east and
latitudes -89, -87, ..., 89 degrees north. Values are converted during input
from dyn/cm^2 to N/m^2 by multiplying by 0.1.

## Generic interpolation and time-dependent source

`src/kernel/operators/seasonal_wind_stress.jl` is independent of this mesh.
It provides:

1. `read_hellerman_rosenstein(path)`, which validates all month/component
   headers and reads the authoritative fixed-record archive;
2. `interpolate_wind_stress(climatology, longitude, latitude, month)`, a
   bilinear sampler for arbitrary longitude/latitude points, with periodic
   longitude and latitude clamped only at the native polar cell centres;
3. `build_seasonal_wind(mesh, inputs)`, which evaluates the sampler once for
   all 12 months at every local SEM node of any spherical mesh and rotates
   local east/north stress into Cartesian components; and
4. `seasonal_wind_apply!`, which linearly interpolates only the two surrounding
   precomputed months during each ODE right-hand-side evaluation.

The local tangent basis used in the rotation is

```text
e_east  = (-sin(lambda), cos(lambda), 0)
e_north = (-sin(phi) cos(lambda), -sin(phi) sin(lambda), cos(phi))
```

Monthly means are located at month centres. With 30-day months, January is
exact at day 15, February at day 45, and so on. At day 0 the source is halfway
between December and January. The cycle repeats every 360 days.

For prognostic geopotential momentum `phi*u`, where `phi = g'*h`, the assembled
source is

```text
d(phi*u)/dt = (g'/rho0) tau(t).
```

The source receives the ODE time directly, after continuous-Galerkin assembly
and inverse-mass scaling. This avoids putting file access, geographic lookup,
or dictionary access in the element/quadrature kernel. A smooth wet-depth ramp
is applied between the 1 mm depth floor and 50 m. It turns off wind stress as a
node dries, while a complementary relaxation damps momentum in the dry
fraction on a 4,800 s time scale.

## Validation

Run the focused reader, interpolation, calendar, and source-unit tests with:

```bash
julia --project=. --startup-file=no test/test_seasonal_wind_stress.jl
```

Generate the four-season mesh-node validation plot with:

```bash
julia --project=. --startup-file=no tools/plot_north_atlantic_seasonal_wind.jl
```

The resulting figure is
[`validation/hellerman_wind_on_north_atlantic_100km.png`](validation/hellerman_wind_on_north_atlantic_100km.png).
It shows January, April, July, and October stress magnitude and local
east/north vectors after bilinear interpolation onto the 4,800 vertices of the
100 km mesh. The SEM run applies the same routine to all high-order nodes.

Render a circulation snapshot from either a serial `.vtu` file or a parallel
`.pvtu` file with:

```bash
julia --project=. --startup-file=no tools/plot_north_atlantic_spinup.jl \
  output/.../sphere_0480.pvtu validation/spinup_year40_diagnostics.png
```

The four panels show relative vorticity, the one-layer reduced-gravity SSH
proxy `g'*(h-H0)/g`, upper-layer current speed, and active-layer thickness.
The first three are the fields available in this model that most closely match
the upper-layer quantities in Thiry et al. Figure 7; the thickness panel also
checks directly that the active layer remains positive. The plotting tool
removes duplicate points at MPI partition interfaces and uses robust colour
limits for the circulation panels while reporting the full numerical extrema.

An eight-rank 360-day validation at 600 s completed in 538 s. The active layer
remained positive: the lowest observed diagnostic was about 244 m, and the
final minimum was 264.9 m. Final maximum speed was 1.03 m/s and relative mass
drift was 4.29e-12. A 20-rank and a 12-rank launch were also tested, but the
x-y column partition (`:lxy_partition => true`) then assigned zero elements to
at least one rank (1 of 12, 5 of 20) and already put 2.1 times the ideal load
on one rank at 8. The deck now uses the p4est partition
(`:lxy_partition => false`: equal contiguous blocks of a Morton curve through
the cells), which gives every rank 574-575 of the 4593 elements at 8 ranks,
382-383 at 12 and 229-230 at 20, so that limit no longer applies. Runs above 8
ranks have not been repeated since the change.

## Runs

The default run is the 40-year, 400 m seasonal-wind spin-up:

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity
```

Environment variables control the run without editing the deck:

- `NORTH_ATLANTIC_H0`: initial layer thickness in metres (default 400)
- `NORTH_ATLANTIC_DT`: fixed time step in seconds (default 600)
- `NORTH_ATLANTIC_DAYS`: final model day (default 14400, i.e. 40 x 360)
- `NORTH_ATLANTIC_OUTPUT_DAYS`: output interval in days (default 30)

For the 40-year spin-up, 40 x 360 = 14,400 model days and monthly output gives:

```bash
NORTH_ATLANTIC_H0=400 NORTH_ATLANTIC_DT=600 \
NORTH_ATLANTIC_DAYS=14400 NORTH_ATLANTIC_OUTPUT_DAYS=30 \
  julia --project=. -e 'using MPI; run(`$(mpiexec()) -n 8 $(Base.julia_cmd()) \
  --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity`)'
```

The initial unprotected 400 m attempt completed 53 monthly outputs before
terminating at day 1598.4. Its minimum thickness fell from about 244 m during
year one to 1.54 m at the last diagnostic, while maximum speed rose to
2.81 m/s. Output 50 (day 1500, minimum depth 33.12 m) is therefore the restart
point for the safeguarded run.

The wet/dry treatment follows the measures already used by Jexpresso's flat
shallow-water solver on `mk/playground`, adapted to the spherical state
`[phi, phi*u_x, phi*u_y, phi*u_z]`:

1. every Runge--Kutta stage clips depth to `swe_hmin = 0.001 m` and removes
   momentum at a clipped node;
2. a `2 m/s` speed cap rescales momentum without changing depth;
3. the global excess depth above the floor is rescaled after clipping, using
   SEM mass weights and an MPI reduction, so total active-layer volume is
   conserved; and
4. wind stress tapers smoothly to zero near dry nodes and the dry fraction of
   momentum is relaxed.

For old output files without embedded time metadata, restart time is supplied
from the output number and its original interval. The continuation command is:

```bash
NORTH_ATLANTIC_H0=400 NORTH_ATLANTIC_DT=600 \
NORTH_ATLANTIC_DAYS=14400 NORTH_ATLANTIC_OUTPUT_DAYS=30 \
NORTH_ATLANTIC_RESTART_IOUT=50 NORTH_ATLANTIC_RESTART_OUTPUT_DAYS=30 \
NORTH_ATLANTIC_RESTART_DIR=/absolute/path/to/output-01Dec2026-220057 \
  ./jexp_mpich.sh 8 ShallowWater NorthAtlanticReducedGravity
```

A one-day restart rehearsal completed at day 1501 with minimum depth 34.52 m,
maximum speed 1.605 m/s, and relative volume drift `6.78e-14`. New output files
store both physical time and the writing rank count so later restarts do not
need to infer either quantity.

The production continuation crossed the former failure time at day 1598.6
with minimum depth 33.43 m, maximum speed 1.83 m/s, and relative volume drift
`5.58e-12`. It later became limiter-dominated and was stopped at day 2715:
the depth floor was active at thousands of nodes per diagnostic interval and
candidate velocities before the cap ranged from hundreds to more than
1,700 m/s. The conservative redistribution kept relative volume drift near
`8e-11`, but conservation alone did not make this state physically useful.

The fallback therefore uses 800 m. An earlier 800 m run had remained positive
through day 112.5 (minimum depth about 752 m); the production run restarts from
its third monthly output at day 90:

```bash
NORTH_ATLANTIC_H0=800 NORTH_ATLANTIC_DT=600 \
NORTH_ATLANTIC_DAYS=14400 NORTH_ATLANTIC_OUTPUT_DAYS=30 \
NORTH_ATLANTIC_RESTART_IOUT=3 NORTH_ATLANTIC_RESTART_OUTPUT_DAYS=30 \
NORTH_ATLANTIC_RESTART_DIR=/absolute/path/to/output-01Dec2026-231245 \
  ./jexp_mpich.sh 8 ShallowWater NorthAtlanticReducedGravity
```

This continuation wrote 162 new monthly files to `output-02Dec2026-020733`
before it too became limiter-dominated and was stopped at day 4974.7. At that
point the minimum depth was the 1 mm floor, several thousand floor and speed
corrections occurred per diagnostic interval, and uncapped candidate speeds
were tens to hundreds of metres per second. Relative volume drift remained
small (`1.76e-10`), confirming that volume conservation alone cannot repair
the underlying one-layer dynamical breakdown. A longer run needs a revised
physical configuration (for example a thicker layer, weaker effective wind,
or a multilayer formulation), not merely stronger clipping.

## Scope relative to Thiry Figure 7

This run is a reproducible forcing and spin-up experiment, but it is not yet a
like-for-like reproduction of Figure 7. Thiry et al. use a three-layer
quasi-geostrophic model with layer thicknesses (400, 1100, 2600) m, reduced
gravities (0.025, 0.0125) m/s^2, and approximately 8.5 km horizontal spacing.
This Jexpresso case currently has one active layer, g' = 0.015 m/s^2, and a
nominal 100 km mesh. It can reproduce the basin-scale seasonal wind-driven
circulation and provides the required forcing path, but the resolution and
vertical dynamics cannot reproduce the mesoscale eddy field in Figure 7.
The next fidelity steps are a multilayer formulation and a substantially finer
North Atlantic mesh, followed by the paper's 40-year spin-up and 20-year
statistics window.
