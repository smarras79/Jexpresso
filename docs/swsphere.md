# SWsphere technical reference

The [SWsphere run guide](../problems/ShallowWater/SWsphere/README.md) covers
installation, CPU and MPI launches, initial refinement and a short AMR
example. This reference describes the global Galewsky jet on the cubed
sphere. The six-day benchmark uses the fixed mesh in
[user_inputs.jl](../problems/ShallowWater/SWsphere/user_inputs.jl).
The [ten-day test](../test/CI-runs/ShallowWater/SWsphere/README.md) uses
`SSPRK33()` and a separate input file.

| Topic | Sections |
|---|---|
| Geometry | [Mesh and numbering](#cubed-sphere-mesh), [maps](#cubed-sphere-maps), [corner singularities](#conformal-mapping-at-the-corners) |
| Model | [Initial condition](#galewsky-initial-condition), [equations](#shallow-water-equations), [Lagrange multiplier](#the-lagrange-multiplier) |
| Solver | [Discretization](#space-and-time-discretization), [MPI assembly and scaling](#mpi-assembly-and-scaling), [numerical checks](#numerical-checks) |
| Results | [VTK fields](#vtk-fields), [POD modes](#pod-modes) |

## Cubed-sphere mesh

The mesh is a two-dimensional manifold embedded in three dimensions.
The Gmsh reader keeps all three Cartesian coordinates when interpolating
the high-order points. Dropping `z` would collapse the sphere onto its
equatorial disc. The supplied equiangular grid has 10 elements per panel
edge, 600 quadrilaterals and 602 vertices.

* `src/kernel/mesh/mesh.jl` — `mod_mesh_read_gmsh!` sets `mesh.lmanifold`,
  interpolates the LGL nodes in (x,y,z) and snaps them onto the shell
  (`project_nodes_to_shell!`).
* `src/kernel/mesh/sphere_metrics.jl` — the **metric terms of the manifold**
  (contravariant basis, surface Jacobian) and the diagonal mass matrix.
* `src/kernel/operators/sphere_rhs.jl` — the **SEM right-hand side**: surface
  divergence + direct stiffness summation + `M⁻¹`, the artificial diffusion
  `δν∇ₛ²(φu)` in weak form, and the modal filter.
* `src/kernel/solvers/sphere_time_loop.jl` — **CarpenterKennedy2N54**, with the Lagrange
  projection applied after every stage, CFL time step, diagnostics and output.
* [initialize.jl](../problems/ShallowWater/SWsphere/initialize.jl) — the Galewsky et al. (2004) jet.
* [user_flux.jl](../problems/ShallowWater/SWsphere/user_flux.jl) and
  [user_source.jl](../problems/ShallowWater/SWsphere/user_source.jl) — the fluxes and sources.
* `src/io/write_output.jl` — `write_vtk_sphere_grid`, next to the existing
  `write_vtk_grid_only` writers.
* `test/test_sphere_mesh.jl`, `test/test_sphere_visc.jl` — standalone tests
  (`julia --project=. test/test_sphere_mesh.jl`). The second one checks the
  surface Laplacian against the spherical-harmonic eigenvalues `−l(l+1)/R²`.

### Regenerate the grid

To change the base resolution, edit `n` in
[cubed_sphere.geo](../problems/ShallowWater/SWsphere/cubed_sphere.geo).
From the repository root, run Gmsh to replace the case mesh.

```bash
gmsh -2 problems/ShallowWater/SWsphere/cubed_sphere.geo \
     -o problems/ShallowWater/SWsphere/cubed_sphere.msh
```

Use ASCII MSH 2.2 or 4.1 with linear quadrilaterals. JeGeom reads the
Cartesian coordinates of parametric nodes and builds the topology from
the Gmsh node IDs.

### Node numbering

Every edge of the closed, conforming shell belongs to two elements.
If the two sides of a panel seam receive different node numbers, the
grid may still look watertight in ParaView while the continuous Galerkin
assembly treats the panels as disconnected.

JeGeom constructs a unique edge table from the shared vertex IDs.
Jexpresso assigns the same Legendre–Gauss–Lobatto (LGL) node IDs to the
two elements touching each edge, reversing their local order when
required. Adjacent panels then share degrees of freedom along their seam.

1. **Share the seam nodes in Gmsh.** The supplied `.geo` builds all six
   surfaces from the same twelve arcs and eight corner points. Gmsh
   emits one node per seam location. If each panel uses independent
   curves, the reader sees six disconnected patches. Share the curves
   in the geometry file. The old `:lmerge_coincident_nodes` option has
   been removed.

2. **The node count is the check.** On a closed shell

   ```
   npoin = npoin_linear + nedges*(ngl-2) + nelem*(ngl-2)²
   ```

   holds *only* if every unique edge contributed its high-order nodes exactly
   once. For the shipped grid at `:nop => 5`: `602 + 1200·4 + 600·16 = 15002`,
   with `V - E + F = 602 - 1200 + 600 = 2`. `test/test_sphere_mesh.jl` asserts
   both, plus that no two nodes are coincident, at several polynomial orders and
   for both `MSH 2.2` and `MSH 4.1`-with-parametric-nodes files.

### Metric checks

With `:lcheck_grid => true`, `check_sphere_metrics` reports each residual.
The default `:lstop_on_bad_grid => true` stops the run if any check fails.

| Check | Quantity |
|---|---|
| M1 | Metric identities `aⁱ·a_j = δⁱⱼ` |
| M2 | Tangency of the contravariant basis |
| M3 | Alignment of the outward area normal with the radial direction |
| M4 | Quadrature of the full sphere area, `Σ M[ip] ≈ 4πR²` |
| M5 | Curvature identity `∇ₛ·(J aⁱ)/J = -(2/R) n̂` |
| M6 | Agreement of the curl-based normal with the geometric cross product |
| M7 | Zero surface divergence of rigid rotation, `∇ₛ·(Ω × x) = 0` |

M4 is sensitive to misplaced high-order nodes and double-counted seams.

### Geometry of the high-order points

Edge points are placed by **great-circle (slerp) interpolation** at the LGL
abscissae; element interiors by a **Coons transfinite patch** built from those
four great-circle edges, then projected radially onto the shell. Both are exactly
on the sphere, and the edge construction depends only on the edge's two
endpoints, so the two sides of a seam agree.

### Inspecting the numbering in ParaView

Colour `sphere_grid_ho.vtu` by the point field **`ip`** (the global node index).
Across a panel seam the field must look *continuous* — a jump there means the two
sides carry different node numbers, i.e. the shell was torn open. `node_type`
(0 vertex / 1 edge / 2 interior), `lon`, `lat` and `radius` are written too, and
the cell field `panel` shows the cube panel.

## Cubed-sphere maps

Gmsh spaces `Transfinite Line` points at equal angles along a `Circle`
arc in `cubed_sphere.geo`. This produces the equiangular map of Ronchi,
Iacono & Paolucci (1996). It reproduces
`tools/generate_cubed_sphere.jl`'s `:equiangular` output to 2.2e-16 of `R`, and
differs from the gnomonic grid by 535 km.

One input slides the nodes onto a different map *after* the grid is read.
Connectivity, the panel decomposition and the panel boundaries are untouched;
only where the nodes sit **inside** each panel changes, so this is safe to do
once `mod_mesh_read_gmsh!` has already built the topology.

```julia
:cubed_sphere_map => :none,   # :none (default) | :gnomonic | :equiangular | :conformal
```

`detect_cubed_sphere_map` identifies the source map automatically. It
projects each linear vertex through the candidate inverse maps and
measures the residual against a uniform panel lattice. On this grid the
correct map has a residual of 2e-16 and the others about 1e-1. Assuming a
gnomonic source and reapplying the equiangular transformation would cut
the shortest edge from 710 km to 562 km and reduce the time step by 21%.

| value | map | what it buys |
|---|---|---|
| `:none` | leave the grid as read | what this deck ships with — the grid is already equiangular |
| `:gnomonic` | equidistant central projection — Sadourny (1972) | remaps the grid to the coarser-cornered projection |
| `:equiangular` | face coordinate as an angle, `u = tan α`, `α ∈ [-π/4, π/4]` — Ronchi, Iacono & Paolucci (1996) | a no-op on this grid; the remap detects that and says so |
| `:conformal` | Rančić, Purser & Mesinger (1996) | grid lines at 90° into a cube corner — and **refused on this grid**, see below |

### Grid angles near a corner

Angle between the two families of grid lines, walking the face diagonal
`u = v = t` in to a cube corner. 90° is orthogonal:

| `t` | gnomonic | equiangular | conformal |
|---|---|---|---|
| 0.0 (face centre) | 90.000° | 90.000° | 90.000° |
| 0.9 | 116.584° | 114.947° | **90.000°** |
| 0.99 | 119.668° | 119.482° | **90.000°** |
| 0.9999 | 119.997° | 119.995° | **90.000°** |

Gnomonic and equiangular both open to a 120° corner; only the conformal map
holds 90° all the way in. Over the whole face the worst deviation from
orthogonality is 30.000° for both of the first two — attained *at* the corner —
and below the finite-difference floor (1e-6) for the conformal map.

### Conformal mapping at the corners

**The 120° is topological.** Three panels meet at a cube corner and 360° is all
there is to share, so each panel opens 120° there. Now let `r` be a face map that
is *differentiable* at the corner with a *non-singular* differential `A`. The two
grid lines through the corner are `u ↦ r(u,1)` and `v ↦ r(1,v)`, their tangents
are `A e₁` and `A e₂`, and those two curves are the two cube-edge arcs. Hence

> `∠(A e₁, A e₂) = 120°` for **every** differentiable, non-degenerate map.

So **30° is the smallest deviation from orthogonality any usable map can have at
a cube corner** — `:gnomonic` and `:equiangular` both attain it — and a map that
keeps the square's 90° there must have `det A = 0`. That is what the conformal
map does: near a corner it behaves like `ζ^(4/3)`, so its local scale `|∂r/∂u|`
falls off as `d^(1/3)`. Measured, as a fraction of the face-centre value:

| `d = 1-u` | 1e-1 | 1e-2 | 1e-3 | 1e-4 |
|---|---|---|---|---|
| conformal | 0.444 | 0.206 | 0.0957 | 0.0444 |
| equiangular | 0.925 | 0.940 | 0.943 | 0.943 |

Fitted exponent 0.333 over four decades — it goes to **zero** at the corner, and
the grid puts a mesh vertex on each of the eight cube corners (`Point(2)`…
`Point(9)`, shared by the panels). Measured on this grid remapped to the pure
map, the surface Jacobian at a corner node comes out *positive but collapsing* —
1/27, 1/51, 1/93 of the grid median at `nop = 3, 5, 8`, smaller the finer the
grid, because the nearest LGL node keeps closing on the singular point — so
`build_sphere_metrics` does not necessarily reject the element as degenerate. It
builds wrong metrics instead, and `check_sphere_metrics` says so: M6 = 0.10,
0.14, 0.17 (`:radial`) and 1.5, 1.8, 1.7 (`:cross_product`) at those same orders,
against a 5e-2 tolerance. A node landing exactly on the zero would give the
blunter failure,

```
ERROR sphere_metrics.jl: non-positive surface Jacobian in element 1
at node (1,1). The element is degenerate or wound inward.
```

`remap_cubed_sphere_nodes!` rejects this combination before building
the metrics. The map passes the conformality check in
`test/test_cubed_sphere_maps.jl` to 4e-9. The difficulty arises because
nodal spectral elements evaluate metrics at the singular point.
Cell-centred finite-volume codes such as Rančić's CCAM can place that
point at a cell corner and evaluate the solution at cell centers.

### Corner stretching

An earlier variant of `:conformal` reparametrised the face coordinate
diagonally, `r(u,v) = C(φ(u), φ(v))` with
`φ(t) = sign(t)(1-(1-|t|)^(3/4))`, the exponent picked to cancel the `d^(1/3)`
collapse. It does make the Jacobian at the corner node finite, and because `φ`
acts on each coordinate separately the grid lines stay orthogonal wherever the
derivatives exist. Both of those are true and neither is enough:

* orthogonality *plus* a non-zero Jacobian at the corner is precisely what the
  argument above forbids, so the 30° of shear gets spread over the angular
  sector and the corner becomes a **cone point** — the map turns positively
  homogeneous of degree 1 instead of differentiable. Measured `|dr/ds|` along
  the ray `(1-u, 1-v) = t(cos θ, sin θ)`: 0.639, 0.673, 0.705, 0.717 at
  `θ = 0°, 15°, 30°, 45°`, flat in `t` over `1e-2 … 1e-6`. No linear map fits
  that, so no polynomial element can represent it;
* a **separable** stretch cannot be confined to the corner. `φ` acts on `u`
  alone, so `φ'(1) = ∞` hits the whole cube edge: at `v = 0.5`,
  `|r_u| = 0.523·(1-u)^(-1/4)` — 0.94, 1.65, 2.94, 5.23, 9.30 at
  `1-u = 1e-1 … 1e-5`, against a flat 0.783 for `:equiangular`. The map is not
  `C¹` on any of the twelve cube edges.

`check_sphere_metrics` measures both, on this grid remapped
equiangular → stretched-conformal (`:radial`, tolerances in `sphere_metrics.jl`):

| nop | 3 | 4 | 5 | 7 | equiangular, nop = 4 |
|---|---|---|---|---|---|
| M3 `(J n̂)·x̂` | 3.2e-04 | 3.0e-04 | 8.3e-05 | 3.3e-05 | 1.5e-10 |
| M4 area | 2.8e-05 | 8.5e-06 | 3.3e-06 | 8.0e-07 | 1.3e-11 |
| M6 curl normal | 0.414 | 0.408 | 0.403 | 0.399 | 2.7e-05 |
| M7 rigid rotation | 1.3e-07 | 1.1e-07 | 7.0e-08 | 4.4e-08 | 2.3e-12 |

M6 does not move with `nop`, and it does not move with `h` either — 0.403,
0.408, 0.410, 0.412 at `n = 5, 10, 20, 40` elements per panel edge — and all of
it sits in the 24 corner elements (edge elements 2.6e-03, interior 4.3e-05 at
`nop = 4`). An O(1) error that neither `p`- nor `h`-refinement touches is not a
tolerance that needs loosening: the same tolerances leave the equiangular grid
four to nine orders of margin at every `nop` from 3 to 8.

Blending the conformal face coordinate into the equiangular one near the corners
— which the argument above says is the only direction left — does pass all seven
checks (best case, weight `w = u²v²`: M3 1.6e-08, M4 1.0e-12, M6 2.0e-03, M7
7.4e-10 at `nop = 5`), and is still not worth shipping: M6 stays ~100× the
equiangular grid's and converges only first-order in `nop`, and the blend has to
be wide enough that the map is no longer conformal over most of the panel. What
is left at that point is a worse `:equiangular`. **Use `:equiangular`** — i.e.
this grid, as read.

### Element sizes and the CFL limit

Element edge lengths over a panel (all six are congruent), `n = 10`,
`R = 6.37122e6` m. The minimum is what sets the explicit time step under
`:lcfl_dt`:

| map | min edge | max edge | ratio | Δt vs the grid as shipped |
|---|---|---|---|---|
| equiangular (as shipped) | **710.2 km** | 999.8 km | **1.41** | 1.00× |
| gnomonic | 641.1 km | 1255.6 km | 1.96 | 0.90× |
| conformal | 476.0 km | 1033.0 km | 2.17 | 0.67× (and refused) |

So the grid as shipped is both the most homogeneous and the cheapest of the
three, and `:cubed_sphere_map` has nothing to add to it. Do not generalise the
Δt column to finer grids: the conformal map's cell scale falls off toward a
corner, so the more elements per panel edge, the closer the corner-adjacent
nodes sit to the singular point and the more shrinkage a refined grid sees.
Re-measure if you refine.

The mechanics — the panel frames, the Rančić Table B1 coefficients and the
series reversion that gives the inverse — are in
`src/kernel/mesh/cubed_sphere_maps.jl`, and `test/test_cubed_sphere_maps.jl`
checks them (including that the conformal map really is conformal, and that
the two panels sharing a cube edge move a seam node to the same place, so the
shell stays watertight).

`:cubed_sphere_map` is part of the mesh-cache fingerprint, so changing it
re-reads and re-remaps the grid instead of reusing the previous run's node
positions out of `.jexpresso_cache/`.

## Galewsky initial condition

In the latitude profiles below, `φ` denotes latitude. In the Cartesian
state vector and governing equations, `φ` denotes geopotential.

**Galewsky, Scott & Polvani (2004)**, *An initial-value problem for testing
numerical models of the global shallow-water equations*, Tellus **56A**, 429-440
— the barotropically unstable mid-latitude jet.

The jet is naturally written in the tangent basis,

```
u(φ) zonal (eastward, +λ),   v = 0
```

and then pushed to the conservative Cartesian state `q = [φ, φu, φv, φw]` that
the equations use, through `e_λ = (-sin λ, cos λ, 0)` and
`e_φ = (-sin φ cos λ, -sin φ sin λ, cos φ)`. Being a combination of `e_λ` and
`e_φ`, the result is tangential to the shell **by construction** —
`initialize.jl` asserts `max|(φu)·x̂|` is at round-off before returning, and
refuses to start otherwise.

The jet is confined to `φ ∈ [π/7, π/2 - π/7]` and is `C^∞`: every derivative
vanishes at both edges, so it joins the motionless fluid smoothly.

```
u(φ) = (u_max/e_n) exp[ 1/((φ-φ₀)(φ-φ₁)) ]   in the band, 0 outside
v    = 0
h(φ) = h₀ - (1/g) ∫ a u [ f + tan(φ) u/a ] dφ',   f = 2Ω sin φ
```

`h₀` is **not hard-coded**. It is fixed by requiring the global mean depth to be
10 km, and since `h` is zonally symmetric that mean is a 1-D integral whose order
of integration can be swapped, collapsing the double integral to a single
quadrature:

```
mean(h) = ½ ∫ h cos φ dφ = h₀ - (1/2g) ∫ a u [f + tan(φ)u/a] (1 - sin φ) dφ
```

With the published parameters this returns **10158.1861704546 m**, the constant
quoted in the literature — which is the sharpest available check that the
parameters and the quadrature agree with the paper, and `test/test_sphere_mesh.jl`
asserts it to 1e-6 m. The balance integral itself is verified there too, by
finite-differencing `h(φ)` and comparing against its own integrand: that is what
certifies `h` and `u` are a *balanced pair* rather than two independently
plausible profiles.

The instability is seeded by

```
h'(λ,φ) = ĥ cos φ exp[-(λ/α)²] exp[-((φ₂-φ)/β)²],  ĥ=120 m, α=1/3, β=1/15, φ₂=π/4
```

Set `:lgalewsky_perturbation => false` for the **balanced control run** — an
exact steady solution of the inviscid equations.
The unperturbed state is stored in `q.qe` either way, so the drift can be
measured directly.

Every parameter (`:galewsky_umax`, `:galewsky_phi0`, `:galewsky_hhat`, …) is
overridable from `user_inputs.jl`; `initialize.jl` falls back to the published
values. `:sphere_radius => 6.37122e6` in the deck pins the shell to the Galewsky
Earth radius whatever the `.msh` carries — the balance is computed on the radius
the grid actually has, and `initialize.jl` warns if that is not the Earth.

## Shallow water equations

**Marras, Kopera & Giraldo (2015)**, *Simulation of shallow-water jets with a
unified element-based continuous/discontinuous Galerkin model with grid
flexibility on the sphere*, QJRMS **141**: 1727-1739, Eq. (8):

```
∂φ/∂t    + ∇·(φu)   = 0
∂(φu)/∂t + ∇·(φu⊗u) = -φ∇φ - f(x × φu) + μx + δν∇²(φu)
```

`φ = gh` is the geopotential, `u = (u,v,w)` the **full Cartesian** velocity,
`x` the position vector, `f = 2ωz/r²`, and `μ` the Lagrange multiplier.

The solver evolves four fields, `q = [φ, φu, φv, φw]`. Using three
Cartesian momentum components introduces one extra degree of freedom
compared with a two-component tangent basis. The multiplier and the
projection constrain the normal component.

### Fluxes and sources

| term | where | why |
|---|---|---|
| `∇·(φu)`, `∇·(φu⊗u)` | `user_flux.jl` | under a divergence |
| `φ∇φ` | `user_flux.jl` | as `∇·((φ²/2)I)` — see below |
| `-f(x × φu)` | `user_source.jl` | pointwise |
| `μx` | `user_source.jl` | pointwise, closed form — see below |
| `δν∇²(φu)` | `:lvisc`, `:μ` | a second derivative, Jexpresso's viscous path |

The paper carries the pressure as the **source** `-φ∇φ`. Jexpresso's
`user_source!` is a pointwise callback — one node, no derivatives — so that form
cannot be evaluated there. The identity `∇·((φ²/2)I) = φ∇φ` moves it into the
flux instead, giving the standard conservative momentum flux tensor
`T_ij = φ u_i u_j + (φ²/2)δ_ij`. Algebraically the same equation, and it fits
Jexpresso's split exactly. On the manifold it stays correct because the RHS
differentiates the **Cartesian components with surface derivatives**:
`∂ⱼ(δᵢⱼφ²/2) = ∂ᵢ(φ²/2)` is then the surface gradient, tangential by
construction, so no spurious normal pressure force appears.

### The Lagrange multiplier

The paper (section 3.2, after Coté 1988) presents `μ` as a **projection applied
to the state** after each step, Eqs (9)-(11):

```
(φu)ⁿ⁺¹_c = P (φu)ⁿ⁺¹_u ,   P = I - x xᵀ/r² ,   μ = -(φu)ⁿ⁺¹_u·x / r²
```

That is `project_momentum_to_sphere!` in `src/kernel/mesh/sphere_metrics.jl`.

But `μ` also has a **closed pointwise form**, which is what lets it live in a
pointwise source at all. Requiring `x·∂(φu)/∂t = 0` and taking `x·` of the
momentum equation kills the Coriolis term (`x·(x × φu) = 0`) and the pressure
term (a surface gradient is tangential), and leaves only the curvature part of
the flux divergence, `x·[∇ₛ·(φu⊗u)] = -φ|u|²`. Hence

```
μ = -φ|u|²/r²        μx = -(φ|u|²/r) n̂
```

— a **centripetal** force of magnitude `φ|u|²/r`, exactly what is needed to bend
a parcel of "mass" `φ` moving at speed `|u|` around a circle of radius `r`. That
physical reading is the quickest check on the sign: `μ` must be negative.

The term `μx` enforces tangency in the continuous equation. The projection
removes the normal drift introduced by the discrete operators.
`:llagrange_projection` controls the projection. Since `user_source!`
receives no `inputs`, disabling the source term requires editing the
two `μ*` terms in the case file.

The VTK file carries `momentum_normal` = `(φu)·x̂`, the very quantity being held
at zero: plot it and you can see whether the flow is leaving the shell.

### Balanced jet residual

The unperturbed Galewsky jet is an **exact steady inviscid solution**, so the whole
right-hand side must vanish on it — which only happens if the flux, the pressure
term, the Coriolis sign *and* the multiplier are all right at once.
`test/test_sphere_mesh.jl` evaluates `-∇ₛ·F(q) + S(q)` on the analytic balanced
state using the real `user_flux!` and `user_source!` with a finite-difference
surface divergence, and checks that the residual **converges to zero at second
order** under refinement (it cannot be exactly zero — it carries the stencil's
truncation error). Measured rate: 2.00, residual ~1e-4 of the size of the
individual terms that cancel. Each term is also checked separately against its
closed form, and the projection against its defining properties (kills the
normal component, leaves a tangential field untouched, idempotent).

## Space and time discretization

**Metrics** (`sphere_metrics.jl`). On a flat grid the map (ξ,η) → (x,y) is
square and `metric_terms.jl` stores its inverse. On a shell the map is
(ξ,η) → (x,y,z): a 3×2 Jacobian with no inverse. What replaces it is the
contravariant basis of the surface,

```
a_ξ = ∂x/∂ξ,  a_η = ∂x/∂η,  n = a_ξ × a_η,  J = |n|
a¹  = (a_η × n)/J²,          a² = (n × a_ξ)/J²
```

so `∇ₛf = a¹ ∂f/∂ξ + a² ∂f/∂η`, i.e. `a¹ = (dξdx, dξdy, dξdz)` — Jexpresso's
own naming with a third component. Both are tangential, which is why the
conservative pressure term produces no spurious normal force. The mass matrix is
diagonal (LGL/inexact integration) and assembled by direct stiffness summation.

**RHS** (`sphere_rhs.jl`). Continuous Galerkin, strong form, exactly the
convention of `_expansion_inviscid!` with the third flux component added:

```
rhs_el -= ω_i ω_j J [ (∂F/∂x + ∂G/∂y + ∂H/∂z) − S ]      then DSS, then M⁻¹
```

No boundary term: the shell is closed, so `∫_Γ` vanishes identically (the paper
notes this for the CG case). **All of it is SEM** — the differentiation is the
LGL differentiation matrix contracted with the metric terms; there are no finite
differences anywhere in the solver.

**Stabilization** (`sphere_rhs.jl`). Two independent mechanisms, and the run
needs **at least one** of them — the inviscid unfiltered high-order solution
grows grid-scale modes and blows up, which is exactly what the paper reports
for the cubed sphere. The time loop prints which are active at startup and
warns if both are off.

| deck | what it does |
|---|---|
| `:lfilter => true` | the exponential modal filter, applied once per step as the integrator's `step_limiter!`, followed by a mass-weighted DSS average, so it conserves `∫φ` exactly. The stand-in for the paper's Boyd-Vandeven filter; `:filter_alpha => 0.05` is its "reduce the highest modes by 5%". |
| `:lvisc => true`, `:μ => 1e5` | the artificial diffusion `δν∇²(φu)` of Eq. (8b), `ν = 1e5 m²/s` in the paper. `:ivisc_equations => [2,3,4]` puts it on the momentum only, where the paper has it. |

The default run combines the filter (`:lfilter => true`) with momentum
diffusion (`:lvisc => true`, `:μ => 1.5e5`, `:ivisc_equations => [2, 3, 4]`).
For a filter-only run, set `:lvisc => false` in [user_inputs.jl](../problems/ShallowWater/SWsphere/user_inputs.jl).
For diffusion alone, set `:lfilter => false` and keep `:lvisc => true`.

The diffusion is the **surface (Laplace-Beltrami) Laplacian**, built from the
same 3×2 manifold metrics as the divergence, and assembled in **weak** form —
integration by parts leaves no boundary term on a closed shell:

```
∫ ψ ν∇ₛ²q dΩ = −∫ ∇ₛψ·(ν ∇ₛq) dΩ ,     ∇ₛq = a¹ ∂q/∂ξ + a² ∂q/∂η
```

which needs only one derivative of the C⁰ solution and is symmetric negative
semi-definite by construction, so the term can only ever remove energy. This is
why it cannot go through the viscous path in `src/kernel/operators/rhs.jl`: that
one builds `∇q` from the flat 2×2 inverse Jacobian, which has no third metric
direction. Dropping the third component is not an approximation but a different
operator — it differentiates along the projection of the shell onto `z = 0`,
singular at the equator.

Diffusion is a second derivative, so it is explicit-stable only for
`Δt ~ Δ²/ν`; `sphere_cfl_dt` takes the min of that and the wave-speed limit. At
the shipped resolution the two are ~1e5 s and ~1e2 s, so `ν = 1e5` costs no time
step at all — the wave speed still sets `Δt`.

### Time integration

The shell time loop attaches stage and step limiters
to `CarpenterKennedy2N54()`. The stage limiter projects momentum onto the tangent
plane before the next flux evaluation. With `:lcfl_dt => true`, the solver
computes a CFL step and adjusts it to reach `:tend` in a whole number of
steps. For a prescribed step, set `:lcfl_dt => false` and a positive `:Δt`.

Diagnostics printed every `:ndiagnostics_prints` steps: mass, energy,
`max|(φu)·x̂|` (the constraint), `max|ζ|`, and `max|ζ-ζ₀|`.

The last one is the instability indicator. `max|ζ|` on its own is dominated by
the jet's own shear (~1e-4 across the band from t=0) and only rises ~30% over
six days, which understates what is happening; differencing against the initial
field isolates the growing perturbation.

The deck runs the full **144 h** of the published test. The perturbation is
linearly unstable but grows slowly: at one day the jet still looks laminar, and
the vortex train only appears around day 4–6. Shortening `:tend` hides the very
thing the test exists to show.

## MPI assembly and scaling

Each rank owns a subset of the elements and holds a copy of each node
shared with a neighbor. Metric terms are element-local. At partition
boundaries, the following quantities need contributions from every
element touching a node.

| assembled quantity | where |
|---|---|
| the mass matrix `M` | `build_sphere_metrics` |
| the RHS `∂q/∂t` | `sphere_rhs!`, every RK stage |
| the filter's mass-weighted average | `sphere_filter!`, every step |
| the relative vorticity | `sphere_relative_vorticity!`, every diagnostic |

`assemble_mpi!` completes the cross-rank part of direct stiffness
summation before division by `M`. The copies then agree at a shared
node without a separate halo exchange. The Lagrange projection and
Runge–Kutta update are node-local.

The CFL calculation uses a global maximum of wave speed so all ranks
advance together. Conserved integrals sum contributions from owned
nodes only. The drift, `max|ζ|` and all residuals in
`check_sphere_metrics` also use global reductions. For hanging-edge
constraints during adaptation, see the [shell AMR guide](sphere_restart.md#curved-elements).

### Historical MPI measurements

These numbers come from a ten-day Galewsky run with 11,521 steps at
`nop = 5`. The current production input ends at day six. The diagnostic
values below agree across ranks up to round-off in the mass residual.

| after 10 days | 1 rank | 2 ranks | 4 ranks |
|---|---|---|---|
| `δE/E` | -1.008e-03 | -1.008e-03 | -1.008e-03 |
| `max\|ζ\|` | 8.737e-05 | 8.737e-05 | 8.737e-05 |
| `max\|ζ-ζ₀\|` | 1.623e-04 | 1.623e-04 | 1.623e-04 |
| max drift removed | 1.361e+03 | 1.361e+03 | 1.361e+03 |
| `δmass/mass` | 9.555e-12 | 9.559e-12 | 9.561e-12 |

The mass residual is the only column that moves, in its last digits, because the
order of summation changes with the partition — that is round-off, not a
different answer. All seven metric checks pass at every rank count (M4, the
area, at 4.9e-14 / 5.7e-14 / 5.1e-14).

The same runs used a four-core machine with 600, 300 and 150 elements
per rank, respectively. The table reports wall time for the time loop.

| ranks | time loop | of which compiling | speed-up |
|---|---|---|---|
| 1 | 152.4 s | 5.0 % | — |
| 2 | 81.3 s | 9.6 % | **1.87×** |
| 4 | 46.9 s | 16.6 % | **3.25×** |

The earlier partition used boxes in the projected x-y plane. At four
ranks, the partitions held 15,404 local nodes in total for 15,002 global
nodes. Measure the partition and compilation time again for a new grid
or solver version.

## Numerical checks

The following results come from earlier Julia verification runs. They
cover several polynomial orders and mesh resolutions.

| what | result |
|---|---|
| metric identities `aⁱ·a_j = δⁱⱼ` | 6.7e-16 |
| contravariant basis tangential | 2.7e-15 |
| `Σ M[ip]` vs `4πR²` (SEM quadrature of the area) | 1.7e-12 relative |
| curvature identity `∇ₛ·(J aⁱ)/J = −(2/R)n̂` | 1.2e-5 at nop=4, 1.3e-8 at nop=6, 2.4e-11 at nop=8 |
| steady-state residual of the SEM operator | 6.2e-3 → 2.5e-3 → 2.7e-4 under refinement |
| mass conservation over a run | 6e-11 |
| `max\|(φu)·x̂\|` after integrating | 4e-10 against a momentum scale of 8e6 — **5e-17 relative** |
| error on the balanced (steady) jet | 60 m → 37 m → 3.3 m as resolution rises |
| filter mass conservation | 4e-13 |
| surface Laplacian vs `−l(l+1)/R²` for `l = 1…4` | 2.5e-7 → 2.9e-6 at nop=5; 1.5e-8 → 1.3e-7 at nop=6 |
| surface Laplacian annihilates constants | 1e-12 (times `R²`) |
| surface Laplacian symmetric / negative definite | 5e-15 asymmetry; `qᵀLq < 0` |

The **curvature identity** deserves a note. On a flat grid the free-stream
condition is `∇·(J aⁱ) = 0`. On a curved surface that is false: the surface
divergence of a constant vector leaves the mean-curvature term, `∇ₛ·c =
−H(c·n̂)` with `H = 2/R`. Asserting the flat identity flags correct metrics as
broken — it reads exactly `2/R`. This is not a formality: it is the *same*
curvature that produces `x·[∇ₛ·(φu⊗u)] = −φ|u|²`, which is what the multiplier
`μ = −φ|u|²/r²` cancels. If the discrete metrics got the curvature wrong, the
multiplier would not balance the discrete flux divergence and the flow would
leave the shell.

The unperturbed jet is an exact steady solution of the inviscid equations, so the residual of the SEM
operator on it must converge to zero — and it does, spectrally. That single test
covers the flux, the pressure term, the Coriolis sign, the multiplier *and* the
metrics at once.

## VTK fields

The default output path is `output/ShallowWater/SWsphere/output/`.
Save existing results before repeating the run. The default run
requests 48 snapshots over six days, one every three simulated hours.

| file | what it is |
|---|---|
| `sphere_grid_ho.vtu` | the initial state |
| `sphere_0001.vtu` … | one per output time, `:ndiagnostics_outputs` of them |

For MPI runs, open the `.pvtu` manifest and keep its directory of
per-rank `.vtu` pieces alongside it. The point field `ip` is the global
node number across partition and panel seams. The cell field `part`
identifies the owning partition, numbered from one.

The writer divides each spectral element into `(ngl-1)²` sub-cells, as
`write_vtk_grid_only` does for flat cases. Every LGL node becomes a
corner of at least one sub-cell. In ParaView, **Surface With Edges**
shows this nodal distribution.

| Field | Interpretation |
|---|---|
| `phi`, `phiu`, `phiv`, `phiw` | Conservative state used by the integrator |
| `h` | Water depth in metres |
| `u`, `v`, `w` | Eastward, northward and radial velocity. The radial component should remain close to zero. |
| `velocity` | Cartesian velocity vector for glyphs or streamlines |
| `vorticity` | Relative vorticity `ζ = n̂·(∇ₛ×u)`. Use it to see the jet roll up while the depth changes little. |
| `momentum_normal` | Radial momentum `(φu)·x̂`, a check on the tangency constraint |
| `ip`, `node_type`, `lon`, `lat`, `radius` | Global node ID, node classification and spherical coordinates |
| `iel`, `panel` | Element and cube panel for each sub-cell |

Plotting the Cartesian x component alone creates a dipole across the
prime meridian because the local tangent basis rotates with longitude.
Use the zonal component `u` to see the jet as a band. For vector glyphs,
use `velocity` since ParaView interprets vector components in Cartesian
coordinates.

Time-stamped snapshots also contain the global element ID `gel_id` and
refinement level `ad_lvl` on each sub-cell. The field data record the time,
rank count and polynomial order. See the
[AMR example](../problems/ShallowWater/SWsphere/README.md#adaptive-mesh-refinement)
for the order of output and adaptation.

## POD modes

This deck ships with **Proper Orthogonal Decomposition** switched on
(`:lpod => true`). At the end of the run the code decomposes the snapshots it
collected into the orthonormal basis that captures the most of the flow per
mode, writes the modes on the sphere and on an equirectangular map, and leaves
the basis on disk in a form a reduced-order model can read back.

Full documentation — the formulation, every `:pod_*` key, the file list, how to
read each figure, and the ROM hand-off — is in [the POD guide](POD.md).
For example, a serial run produces these vorticity files.

```
output/pod_vorticity_modes.png          the leading modes, as maps
output/pod_vorticity_spectrum.png       energy per mode, and cumulative
output/pod_vorticity_coefficients.png   a_i(t), and the (a₁,a₂) phase portrait
output/pod_vorticity.vtu                mean + modes as point data on the sphere
output/pod_vorticity.jld2               the basis, for a ROM
```

### Interpreting the modes

The Galewsky jet starts from a
balanced zonal jet that is *barotropically unstable*, so the flow is a small
perturbation growing on a steady background and then rolling up into a train of
vortices. That gives the decomposition something definite to find:

* the **mean** carries the jet, which is why `:pod_subtract_mean => true` —
  otherwise the first mode is essentially the mean and the dynamics hide behind
  it;
* the leading **pair** of modes is the unstable wave. A travelling structure
  cannot be written with one standing pattern, so POD splits it into two of
  nearly equal energy a quarter wavelength apart: look for `λ₁ ≈ λ₂` in the
  spectrum, and for a circle in the `(a₁,a₂)` phase portrait. The *radius* of
  that circle is the amplitude of the instability, and it grows exponentially
  before saturating — the growth rate of the barotropic instability, read off
  two numbers per snapshot instead of off a sequence of vorticity maps;
* the **spectrum** says how many degrees of freedom the flow actually has, and
  therefore how large a reduced-order model would have to be.

The solver computes POD during the run. The mass matrix needed for
the `L²` inner product is available in memory and absent from the VTK
files. The solver keeps snapshots in memory without writing them to disk.
For example, 101 snapshots of vorticity and depth alone occupy about
24 MB on this grid. The current case also records velocity. See the
[POD memory estimate](POD.md#cost) for the dependence on field count
and resolution.

Set `:lpod => false` to skip POD. Shell AMR requires this setting because
the mesh changes during integration.
