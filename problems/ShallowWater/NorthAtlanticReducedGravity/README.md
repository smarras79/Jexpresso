# North Atlantic wind-driven reduced gravity

From the checkout containing Ruize Sun’s spherical wall patch, run

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity
```

This case starts from rest with a uniform 150 m active layer. It advances the
spherical shallow-water fluxes with geopotential φ = g′H and g′ = 0.015 m/s².
The shell source supplies spherical Coriolis, f = 2Ω sin(latitude), and the
tangency constraint. The double-gyre wind blows along local east with signed
stress −0.03 cos(2π latitude / 65°) N/m². The layer receives the fraction
clamp(H / 50 m, 0, 1) of that stress. The geopotential-momentum tendency is g′
times this stress divided by 1000 kg/m³. Linear drag is 10⁻⁸ s⁻¹.
The continuity equation has zero mass source.

The mesh and wall settings are shared with NorthAtlanticTsunami. Coastlines,
the equator and the 65°N boundary are solid. The solver projects the momentum
at each RK stage, with free slip along smooth walls and no slip at sharp
corners. The spherical filter runs after each accepted step. The viscosity
300 m²/s acts on the three Cartesian momentum components. The original 30-day spin-up used one CPU rank. On multiple ranks, wall setup
exchanges edge tangents and assembles shared-node mass-flux weights. The shell viscosity and filter are the spherical solver’s operators.

The deck runs 30 days with degree 4, SSPRK33 and a fixed 600 s timestep. Each
daily VTK file contains layer thickness `h` (m), local east and north
velocities `u` and `v` (m/s), Cartesian `velocity`, and relative
`vorticity` (1/s). This initial spin-up tests the wind response and regional
walls. Longer integrations would need their own stability and thickness checks.

For the 20-year run, a model year has 360 days, matching
`ReducedGravity_working`. The eight-rank command below writes output every model
month. The timestep in seconds can be set with `NORTH_ATLANTIC_DT` (default 600).

```bash
NORTH_ATLANTIC_DAYS=7200 NORTH_ATLANTIC_OUTPUT_DAYS=30 \
  ./jexp_mpich.sh 8 ShallowWater NorthAtlanticReducedGravity
```

To repeat the deeper-layer experiment, use the same 100 km mesh and set
the initial active-layer thickness in metres with `NORTH_ATLANTIC_H0`.
The following run starts at rest at 4,000 m with reduced gravity
0.015 m/s², a 300 s step, and monthly snapshots. The depth equation has
no thickness floor or velocity cap.

```bash
NORTH_ATLANTIC_H0=4000 NORTH_ATLANTIC_DT=300 NORTH_ATLANTIC_DAYS=7200 \
  NORTH_ATLANTIC_OUTPUT_DAYS=30 ./jexp_mpich.sh 8 ShallowWater NorthAtlanticReducedGravity
```

### Long-run checks on the 100 km grid

On eight ranks at 600 s, the two-day validation matched the serial thickness
at all 74,316 nodes to 1.9 × 10⁻¹² m and all velocity components to
8 × 10⁻¹⁵ m/s. Both configurations classified 1,618 free-slip nodes and
38 no-slip corners. Recheck corresponding early snapshots with
`pvpython --no-mpi test/check_north_atlantic_mpi_walls.py serial.vtu parallel.pvtu`.

With the original unlimited depth equation, the 600 s serial integration
stopped at day 74.14. The eight-rank retry at 300 s reached day 73.81.
The minimum thickness was 3.59 m at day 72.92 and −9.39 m at day 73.61 in
the latter run. Its relative mass change was −2.28 × 10⁻¹³ at day 73.61.
The monthly files from these attempts cover days 0, 30 and 60.

## Tsunami comparison

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticTsunami | tee tsunami.log
pvpython --no-mpi tools/north_atlantic_crest.py tsunami.log
```

The 12-hour case uses the supplied 4,593-quadrilateral mesh with degree 5,
CFL 0.5 and momentum viscosity 150,000 m²/s. It starts from a 4000 m basin
with the 10 m, 0.1 radian Gaussian from the WorldTsunami report, moved to
30°N, 40°W. Both cases retain all grid-check output. The full-sphere area
comparison M4 is inapplicable to this regional mesh.
