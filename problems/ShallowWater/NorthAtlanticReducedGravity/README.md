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
300 m²/s acts on the three Cartesian momentum components. These runs used one
CPU rank. The shell viscosity and filter are the spherical solver’s operators.

The deck runs 30 days with degree 4, SSPRK33 and a fixed 600 s timestep. Each
daily VTK file contains layer thickness `h` (m), local east and north
velocities `u` and `v` (m/s), Cartesian `velocity`, and relative
`vorticity` (1/s). This initial spin-up tests the wind response and regional
walls. Longer integrations would need their own stability and thickness checks.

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
