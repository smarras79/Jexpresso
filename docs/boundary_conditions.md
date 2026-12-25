# Boundary Conditions in JEXPRESSO

**Code structure and user-side workflow**

---

## 1. Overview

In JEXPRESSO the application of boundary conditions (BCs) is split between two layers:

1. A **kernel layer** located in `src/kernel/boundaryconditions/`, which contains the generic machinery that loops over boundary edges (2D) or faces (3D), reads the `tag` associated with every boundary entity in the Gmsh mesh, fetches normals, and pushes the boundary-node values either into `uaux` (for time-dependent problems with explicit time integration) or directly into the global linear system *L x = b* (for elliptic problems).

2. A **user layer** located in `problems/<EQUATION>/<CASE>/user_bc.jl`, where the user prescribes the actual boundary values or boundary fluxes by writing one (or two) Julia functions: `user_bc_dirichlet!` (essential conditions) and `user_bc_neumann` / `user_bc_neumann!` (natural conditions / surface fluxes).

The bridge between the two layers is provided by `src/kernel/boundaryconditions/custom_bcs.jl`, which contains the thin wrappers `dirichlet!` and `neumann` that simply forward the call to the user-defined `user_bc_*` functions.

The high-level driver in `problems/drivers.jl` chooses *which* BC entry point is invoked according to the type of problem (hyperbolic with explicit time integration, elliptic *A x = b*, or hyperbolic with implicit/IMEX time integration that places terms on the left-hand side).

---

## 2. Kernel-side structure

### Files in `src/kernel/boundaryconditions/`

**`BCs.jl`** — Defines the public entry points called by the driver and the time integrators:

- `apply_boundary_conditions_dirichlet!`
- `apply_boundary_conditions_neumann!`
- `apply_boundary_conditions_lin_solve!`
- `apply_periodicity!`

Each public entry point dispatches to a dimension-specific `build_custom_bcs_*!` method using the spatial-dimension type (`NSD_1D`, `NSD_2D`, `NSD_3D`). For the linear-solve case there is in addition a sparse variant (`build_custom_bcs_lin_solve_sparse!`) that mutates a `SparseMatrixCSC`.

**`custom_bcs.jl`** — Wrappers `dirichlet!` and `neumann` that simply forward to the user-defined `user_bc_dirichlet!` / `user_bc_neumann`.

**`surface_integral.jl`** — Helpers that build edge/face mass matrices and assemble surface integrals (`compute_surface_integral!`, `compute_segment_integral!`, `DSS_*_integral!`, `bulk_surface_flux!`). They are used by the Neumann path to add the boundary surface flux contribution to the RHS:

$$\text{RHS}_i \mathrel{+}= \int_{\partial \Omega} F_{\text{surf}}\,\psi_i\,dS$$

### 2.1 Dirichlet machinery

For 2D, `build_custom_bcs_dirichlet!(::NSD_2D, ...)` loops over every boundary edge `iedge`; for each edge it skips `periodicx`, `periodicz`, `periodic1`, `periodic2` and `Laguerre` tags, and for the remaining *ngl* Lagrange-Gauss-Lobatto (LGL) nodes it:

1. Fills a sentinel value `qbdy[ieq] = 4325789.0`;
2. Calls `user_bc_dirichlet!(@view(uaux[ip,:]), ..., bdy_edge_type[iedge], qbdy, nx, ny, @view(qe[ip,:]), inputs[:SOL_VARS_TYPE])`;
3. If the user changed the sentinel and the value differs from the current solution, overwrites `uaux[ip,ieq]` and zeroes `RHS[ip,ieq]` (so the time integrator does not modify the constrained DOF).

At the end the array `u` is repacked from `uaux` via `uaux2u!(u, uaux, neqs, npoin)`.

The 1D/2D versions (and the GPU and Laguerre paths) still work this way.

### 2.1.1 Constraints inferred from `user_bc_dirichlet!` (1D, 2D, 3D; CPU, CG)

On the CPU with continuous Galerkin, in 1D, 2D and 3D, the kernel no longer treats "the user wrote `qbdy[ieq]`" as "freeze this component". Instead it works out **what each boundary tag actually constrains** from what `user_bc_dirichlet!` does to a node value, once at setup (`build_bc_constraints` in `src/kernel/boundaryconditions/bc_constraints.jl`). No input parameter and no change to existing `user_bc.jl` files is needed.

**Detection rules (per boundary node, per tag):**

1. **Value constraint.** A component is constrained if `user_bc_dirichlet!` *changes* its value. The test is run on the initial state and on probe states (the initial state plus distinct, non-zero offsets on every component), so a constraint that the current state already satisfies — e.g. `w = 0` at a wall for a fluid at rest — is still detected. A component that is returned unchanged (passthrough, or tangential momentum on an axis-aligned wall) is *not* constrained.
2. **No-penetration (free slip; 2D and 3D).** If the returned *total* momentum (equations 2:3 in 2D, 2:4 in 3D, adding `qe` in `PERT` form) equals the tangential projection of the input momentum, $\mathbf m - (\mathbf m\cdot\mathbf n)\,\mathbf n$, with $\mathbf n$ the boundary normal, the node is treated as a no-penetration node. This covers flat walls and walls with topography. Such nodes get a **node normal** built from all incident constrained boundary edges (2D) or faces (3D): the kernel accumulates $\sum \mathbf n\mathbf n^T$, eigen-decomposes it, and removes every direction whose eigenvalue exceeds 20 % of the largest. Nearly parallel normals (smooth terrain) therefore merge into one averaged normal, while distinct walls meeting at a corner (2D) or an edge or corner (3D) are all removed. In 1D a wall is simply ρu = 0, which rule 1 already covers.
3. Periodic tags (`periodicx/y/z`, `periodic1/2/3`) and `Laguerre` edges are skipped, as before. In 1D the boundary nodes are the two end points, with tags `"left"` and `"right"`.

The resulting masks are assembled across MPI ranks and periodic copies, so every copy of a node is treated identically.

**What happens at every RHS evaluation:**

- *Before the RHS (state):* `user_bc_dirichlet!` is called as before and its values are written **only for the constrained components**. For no-penetration nodes the kernel projects the total momentum with the node normal itself (so state and tendency use the same normal, also where several faces meet).
- *After the global assembly (`DSS_global_RHS!`), before the mass-matrix division:* the tendency of every constrained component is zeroed, and for no-penetration nodes the normal part of the momentum tendency is removed, $\mathbf r \leftarrow (\mathbf I - \mathbf N\mathbf N^T)\,\mathbf r$. Tangential momentum is never frozen at a free-slip wall. Applying this after the assembly makes the result independent of how a wall node is split across MPI ranks.

Neumann contributions (`user_bc_neumann!`, MOST, bulk fluxes, `S_flux`) are unchanged; they are added to the RHS before the constraints are applied, exactly as before.

**Examples of what is inferred (no edits needed):**

| `user_bc_dirichlet!` does | Inferred constraint |
|---|---|
| `qbdy[2:4] = m - (m·n) n` (standard free slip, any wall orientation) | no-penetration; tangential momentum free |
| `qbdy[2:4] = 0` | no-slip (all momentum components fixed) |
| `qbdy[5] = f(q, x, t)` on a tag | component 5 fixed to the returned value on that tag |
| `qbdy[k] = q[k]` | nothing (passthrough) |

**Limitations to be aware of:**

- The constraint pattern is detected once at setup. A BC that switches which components it constrains *during* the run (e.g. inflow/outflow chosen by the sign of `u`) is detected with the probe states only; values are still applied every stage, but the set of zeroed tendencies does not change.
- Momentum is assumed to be equations 2:(1+d) (CompEuler and shallow-water convention, d = 2 or 3). The no-penetration test is attempted only when all of them are set; other equation sets fall back to the component-wise rule.
- Laguerre (semi-infinite) meshes, DG, GPU runs and periodic 1D keep the legacy behaviour described in §2.1: the returned values overwrite the state at every RHS evaluation.

**Boundary normals at edges (3D).** `DSS_global_normals!` replaces a face normal by the node-averaged normal only when *all three* components are within 0.25 of it (smooth surfaces). At sharp edges/corners the face keeps its own normal. Previously the components were replaced one at a time, which, where a tilted wall met another wall, produced a normal belonging to no face and a mass leak through the wall. Metric terms and normals are stored in the case's `.jexpresso_cache/` (keyed on mesh name and order, not on the code): after updating, clear it (`clean_cache.sh` in the case directory) so the normals are recomputed.

**Migration note for existing cases.** No file needs to change. Previously the returned values overwrote the state at the start of every RHS evaluation, and the zeroing of `RHS[ip, ieq]` done at that point was overwritten by the subsequent assembly, so boundary tendencies were effectively not constrained; values were only re-imposed at the next stage. Now the constrained tendencies are zeroed after the global assembly, so results at Dirichlet boundaries change slightly (more consistently with the imposed values), and free-slip walls constrain only the normal momentum. Coordinate-gated workarounds in `user_bc.jl` (e.g. setting only `qbdy[4]` for `z < 0.01`) are no longer needed.

### 2.2 Neumann machinery (boundary fluxes)

`build_custom_bcs_neumann!` runs at every RHS evaluation when `inputs[:bdy_fluxes] = true` (CPU, CG). It adds the boundary integral of the weak form,

$$\text{RHS}_i \mathrel{+}= \oint_{\partial \Omega} F\,\psi_i\,dS ,$$

to the assembled RHS, before the mass-matrix division and before the Dirichlet constraints of §2.1.1 are applied. For each boundary edge (2D) or face (3D):

1. Periodic tags (`periodicx/y/z`, `periodic1/2/3`) and `Laguerre` are skipped: they are not physical boundaries;
2. `F_surf` is filled at every node, by `bulk_surface_flux!` (`:bulk_fluxes`), by the Monin–Obukhov routine on the tag `"MOST"` (its arrays are allocated automatically when the mesh has a `"MOST"` boundary; there is no input flag, and the old `:lwall_model` is ignored), or otherwise by the user hook

   ```julia
   user_bc_neumann!(F, q, q1, qe, qe1, tag, coords, τ_f, wθ, SOL_VARS_TYPE, PhysConst;
                    t = 0.0, nx = 0.0, ny = 0.0, nz = 0.0, kwargs...)
   ```

   which writes the inward flux at the node into `F` (one entry per equation). It receives the node state `q` and reference `qe`, the same at the next node inward (`q1`, `qe1`), the boundary `tag`, the node `coords`, and as keywords the time `t` and the outward unit normal `(nx, ny, nz)`. `τ_f` and `wθ` are the wall-model arrays when the mesh has a `"MOST"` boundary, and zeroed work vectors otherwise. End the keyword list with `kwargs...`;
3. `compute_segment_integral!` / `compute_surface_integral!` multiply by the quadrature weights and the edge/face Jacobian, and the result is assembled into `S_flux` and added to `RHS`.

In 1D the "integral" is the flux at the two end nodes, tags `"left"` (normal −1) and `"right"` (normal +1); it is skipped for periodic 1D (`:lperiodic_1d`) and at an end attached to Laguerre elements.

Not covered: the GPU RHS, DG (whose boundary term lives in `surface_rhs_el!`), and the linear-solve path (§2.3), which builds only Dirichlet rows. There, a boundary without a Dirichlet value has the natural zero-flux condition.

Note that the volumetric SGS diffusion assembles its weak form **without** a
boundary term, so the natural condition there is zero diffusive flux at every
boundary and the wall flux is exactly what `CM_MOST!` supplies. The two do not
double-count.

#### 2.2.1 MOST guard rails

Businger-Dyer MOST is singular in two limits an LES surface layer visits at some
node on almost every step: `|u| -> 0` at a convergence line between thermals
(which sends `L ~ u*^2 -> 0` and `zeta = z/L -> -inf`), and `Q_H -> 0` near
neutral. Three deck keys bound them; all three have defaults, so no deck has to
set them.

| key | default | what it bounds |
|---|---|---|
| `:most_u_min` | `0.1` m/s | gustiness floor on the wind speed entering the **drag coefficient**. Not a floor on the stress: the stress direction is divided by the same floored speed, so `tau` stays linear in `u_i` and vanishes with it. `0` removes the floor and the guard with it. |
| `:most_zeta_min` | `-5.0` | lower bound on `zeta = z/L`. Must be `< 0`. |
| `:most_zeta_max` | `2.0` | upper bound on `zeta = z/L`. Must be `> 0`. |

`zeta` is **not** a height and not a z coordinate — `z` is always `>= 0`, and the
sign of `zeta` is the sign of the Obukhov length `L`, i.e. the stability:

| | `L` | `zeta = z/L` | regime |
|---|---|---|---|
| surface heats the air from below | `< 0` | `< 0` | unstable / convective |
| no surface flux | `+-inf` | `0` | neutral |
| surface cools the air | `> 0` | `> 0` | stable |

So `:most_zeta_min` bounds the **convective** side and `:most_zeta_max` the
stable one; `[-5, 2]` is the range Businger-Dyer was fitted over, and past it the
correction is evaluated *at* the bound rather than extrapolated. For a
convective boundary layer the negative bound is the one that binds — at
`z = 6.91 m`, `zeta = -5` is `L = -1.38 m`, i.e. free convection at a near-calm
node.

The iteration itself runs in `1/L` rather than `L`, so the neutral limit
(`1/L = 0`) is approached continuously from both sides and needs no special
case, and `zeta` and `zeta0` stay mutually consistent when a bound binds.

When a deck sets `:user_heatflux`, `mod_inputs.jl` puts `δhf` at 1 and the θ
surface term becomes `ρ·user_heatflux` — MOST's own `w'θ'` is discarded. In that
case the **dry** branch now also hands the imposed flux to `CM_MOST!`, so
`θ* = -w'θ'/u*` and the stability correction on the *drag* is built from the flux
the model actually applies rather than from a free surface node that nothing
pins. The moist branch builds its surface energy flux from MOST's own `w'θ'` and
has never consulted `δhf`, so it keeps the classic air/surface-difference
closure.

### 2.3 Linear-solve machinery

The variant used by elliptic problems is `apply_boundary_conditions_lin_solve!`, which dispatches to either the dense or the sparse kernel:

- **`build_custom_bcs_lin_solve!(::NSD_2D, ...)`** (dense `Matrix{Float64}`). For every Dirichlet boundary node `ip` it:
  1. Calls `user_bc_dirichlet!` *but writes the prescribed value into `RHS[ip,:]`* (and into the helper `qbdy`);
  2. Zeroes the row `L[ip, :] = 0`;
  3. Sets `L[ip, ip] = 1`;
  4. Assigns `RHS[ip, ieq] = qbdy[ieq]`.

  This is the standard "identity row" enforcement of essential BCs in *A x = b*.

- **`build_custom_bcs_lin_solve_sparse!`** does the same on a `SparseMatrixCSC`, calling `apply_dirichlet_bc_inplace!` which collects the unique boundary nodes from `poin_in_bdy_edge` and rewrites `L[ip,:] = 0; L[ip,ip] = 1`.

### 2.4 Periodic boundaries (3D)

Periodic faces carry the tags `periodicx`, `periodicy`, `periodicz`. At mesh setup, `restructure4periodicity_3D_sorted!` (`src/kernel/mesh/restructure_for_periodicity.jl`) matches each node on the min face to its partner on the max face. Matching uses the transverse coordinates rounded to 1e-5 m. The two then share one global id (`ip2gip`). They stay separate local nodes ("copies"), and `assemble_mpi!` / `DSS_global_RHS!` sum their contributions. Removing the tag (renaming `periodicx` in a copy of the `.msh`) turns the face into an ordinary boundary.

**Coordinates of periodic copies are unified.** A mesh generator can place the two faces independently. Gmsh transfinite meshing, for example, leaves differences of about 1e-8 m in the transverse coordinates. The copies are then not exactly the same point, which breaks exact periodicity:
- they get slightly different metric terms;
- anything evaluated pointwise at a node (reference state, forcing profiles, boundary data) can differ between copies. Where a piecewise profile has its breakpoint exactly on a node level, the two copies can even fall on different branches. In BOMEX, the subsidence profile w_s(z) has its kink at z = 1500 m, on a node level, and this gave a persistent source mismatch at the seam.

The restructure therefore moves each slave copy onto its master's transverse coordinates. The coordinate along the periodic axis is unchanged. The move is at most the 1e-5 m matching tolerance, in practice about 1e-8 m. It happens before metric terms are computed, so all metrics, normals and profiles are evaluated on exactly periodic geometry. No user action is needed, and a correctly built mesh is unaffected.

In a BOMEX rest-state test (2x2x19 gmsh mesh), the mismatched copies produced spurious lateral momentum: max|ρu′| reached 1.2e-8 after 100 s on the x-periodic faces. With the coordinates unified, it stays at round-off (about 1e-13).

**Reference state** (`params_setup.jl`). In perturbation form (`PERT()`), after `initialize` fills `qe`, the reference is projected to be identical on all copies of a node (`conformity4ncf_q!`). This includes the reference pressure column `qe[:, end]`. For periodic copies this is now a no-op, but it also covers MPI copies and non-conforming (AMR) faces. For moist runs, the reference pressure is then recomputed from the model's own equation of state (`reference_pressure_from_model_eos!`), so that p′ = 0 exactly in the rest state from the first step.

**Forcing profiles are a separate matter.** Mesh-generator noise affects every node height, not only periodic copies. A user profile that is discontinuous, or has a discontinuous slope, exactly at a node level is evaluated on different branches in different columns. BOMEX therefore evaluates its forcing at z rounded to 0.1 mm (`bomex_zlevel` in its `user_source.jl`). Without that, the subsidence kink at 1500 m produced a horizontally non-uniform forcing there.

Mesh and metric terms are cached in the case's `.jexpresso_cache/`, keyed on mesh name and order, not on the code. After updating to a version with these corrections, clear the cache once (`clean_cache.sh` in the case directory).

---

## 3. Driver-side dispatch

The function `driver(...)` in `problems/drivers.jl` performs the high-level dispatch:

```julia
if !inputs[:llinsolve]
    # Hyperbolic / parabolic:  M dq/dt = RHS
    solution = time_loop!(inputs, params, u, partitioned_model)
else
    # Elliptic:  L*q = M*RHS
    ...
    apply_boundary_conditions_lin_solve!(sem.matrix.L, ..., RHS, ...)
    sol = sem.matrix.L \ RHS
    write_output(...)
end
```

Therefore the same `user_bc_dirichlet!` that a user writes in `user_bc.jl` is reused in three different contexts:

1. **Hyperbolic with explicit time integration** — called from inside `time_loop!` via `apply_boundary_conditions_dirichlet!` (and `..._neumann!` when boundary fluxes are activated). The constraint is enforced on `uaux` and the corresponding row of the RHS is zeroed so that the explicit RK step does not drift the boundary values.

2. **Elliptic (*A x = b*)** — called from `apply_boundary_conditions_lin_solve!`. The same user routine is used, but the kernel writes the prescribed value into `RHS` and modifies the system matrix `L` (zeroing the row and putting a 1 on the diagonal).

3. **Hyperbolic with implicit / IMEX time integration** — the implicit operator is assembled in the same Laplace-style matrix `sem.matrix.L` that the elliptic path uses; the same `apply_boundary_conditions_lin_solve!` entry point is invoked at every implicit stage to constrain the rows that correspond to Dirichlet nodes. Neumann contributions are still assembled by `apply_boundary_conditions_neumann!` and added to the right-hand side.

---

## 4. User-side workflow

A user creates a problem under `problems/<EQUATION>/<CASE>/` and is required to provide `user_bc.jl`. The Gmsh `.msh` file declares physical groups whose names become the `tag` string passed to the BC function. Inside `user_bc.jl` the user uses an `if/elseif` ladder on `tag` to set the prescribed values:

```julia
if (tag == "inflow")
    qbdy[1] = 3.0
elseif (tag == "fix_temperature")
    qbdy[2] = 300.0
end
```

Any component that the user does not assign keeps the sentinel `4325789.0`, which the kernel detects and *leaves unchanged* — this is interpreted as a "do nothing" (natural) condition for that component.

### 4.1 Hyperbolic problems with explicit time integration

**Example:** `problems/CompEuler/theta/` (rising thermal bubble).

**`user_inputs.jl`** — The user selects an explicit ODE solver and leaves `:llinsolve` unset (i.e. false, the default), which selects the `time_loop!` branch in the driver:

```julia
:ode_solver    => CarpenterKennedy2N54(),
:Δt            => 0.5,
:tinit         => 0.0,
:tend          => 1000.0,
:SOL_VARS_TYPE => PERT(),
```

**`user_bc.jl`** — A free-slip wall is implemented by projecting out the normal component of the momentum (ρu, ρv). Both the `TOTAL` and the `PERT` variable formulations are provided:

```julia
function user_bc_dirichlet!(q, coords, t, tag, qbdy, nx, ny, qe, ::PERT)
    qnl = nx*(q[2]+qe[2]) + ny*(q[3]+qe[3])
    qbdy[2] = (q[2]+qe[2] - qnl*nx) - qe[2]
    qbdy[3] = (q[3]+qe[3] - qnl*ny) - qe[3]
end
```

The Neumann routine returns a zero flux because no surface flux is needed for this case:

```julia
function user_bc_neumann(q, gradq, coords, t, tag, inputs::Dict)
    return zeros(size(q,2),1)
end
```

**What the kernel does at every RK stage.** The integrator calls `apply_boundary_conditions_dirichlet!`, which for every boundary node `ip` invokes the user routine with the local normal *(n_x, n_y)* taken from `metrics.nx`, `metrics.ny`, copies the returned `qbdy` into `uaux[ip,:]` and zeroes `RHS[ip,:]`. The result is then mapped back into `u` via `uaux2u!`.

In 3D on the CPU the same `user_bc.jl` (with `nz` and `q[4]` added) is interpreted as described in §2.1.1: the projection is recognised as a free-slip wall, only the normal momentum and its tendency are constrained, and the tangential momentum evolves. The same function therefore works unchanged on flat walls, on terrain, and in closed boxes (edges and corners).

### 4.1.1 Flux, Neumann and Robin conditions

**Template:** `problems/AdvDiff/2d_robin/` (2D advection–diffusion, periodic in x, Robin walls at the bottom and top, with an exact solution to check against). Every row of the table below also has a small 1D example with an exact solution, all of them run in CI.

**The rule.** For a diffusive equation $\partial_t u = \nabla\cdot(\nu\nabla u) + \dots$, write the boundary condition as an expression for the diffusive flux along the **outward** normal,

$$\nu\,\frac{\partial u}{\partial n} = G(u, \mathbf x, t, \mathbf n),$$

and return $G$ from `user_bc_neumann!`: `F[ieq] = G`. $F$ is the flux **entering** the domain, so it is positive when the boundary heats (adds $u$). On those tags, do **not** set a value in `user_bc_dirichlet!` and do not name the tag `periodic*` or `Laguerre`. Set `:bdy_fluxes => true` in `user_inputs.jl`.

| Condition | Written as | `F[ieq] =` | Example (`problems/AdvDiff/`) |
|---|---|---|---|
| Neumann, prescribed inward flux $g$ | $\nu\,\partial u/\partial n = g$ | `g` | `1d_neumann` (time-dependent $g$, built with `t` and the normal) |
| Insulated wall | $\partial u/\partial n = 0$ | nothing: no hook, `:bdy_fluxes => false` | `1d_insulated` |
| Newton cooling, transfer coefficient $h$ | $-\nu\,\partial u/\partial n = h\,(u - u_\infty)$ | `h*(u∞ - u)` | `2d_robin` |
| General Robin, $b \ne 0$ | $a\,u + b\,\nu\,\partial u/\partial n = g$ | `(g - a*u)/b` | `1d_robin` |
| Nonlinear, e.g. radiation | $-\nu\,\partial u/\partial n = \epsilon\sigma(u^4 - u_\infty^4)$ | `ϵσ*(u∞^4 - u^4)` | `1d_radiation` |
| Dirichlet ($b = 0$) | $u = g$ | not a flux: set `qbdy[ieq] = g` in `user_bc_dirichlet!` | `1d_neumann` (right end), `1d_radiation` (left end) |

Here `u` is the boundary value of the variable: `q[ieq]` in `TOTAL` form, `q[ieq] + qe[ieq]` in `PERT` form. `a`, `b`, `g`, `h` and `u∞` may depend on position, time and the normal, which are passed in as below.

**Why not split it into a value plus a flux?** A Robin condition is a natural condition: in the weak form it enters only through $\oint\psi F\,dS$. Anything written into `user_bc_dirichlet!` on the same tag constrains that component (§2.1.1): its value is imposed every stage and its tendency zeroed. The wall then becomes a Dirichlet wall and the flux has no effect. Leave the value free and it settles where the flux balance puts it.

**The hook.**

```julia
function user_bc_neumann!(F, q, q1, qe, qe1, tag, coords, τ_f, wθ, SOL_VARS_TYPE, PhysConst;
                          t = 0.0, nx = 0.0, ny = 0.0, nz = 0.0, kwargs...)
    u = SOL_VARS_TYPE == PERT() ? q[1] + qe[1] : q[1]
    if tag == "bottom"
        F[1] = h * (u∞_bottom(coords[1], t) - u)
    elseif tag == "top"
        F[1] = h * (u∞_top - u)
    end
end
```

| Argument | Meaning |
|---|---|
| `F` | inward flux at the node, one entry per equation; zeroed before the call |
| `q`, `qe` | solution and reference state at the boundary node (all equations) |
| `q1`, `qe1` | the same at the next node inward (e.g. for a one-sided difference or a wall model) |
| `tag` | physical name of the boundary in the mesh (`"left"` / `"right"` in 1D) |
| `coords` | node coordinates `(x, y[, z])` |
| `t` | time (keyword) |
| `nx, ny, nz` | outward unit normal at the node (keywords; `ny = nz = 0` in 1D, `nz = 0` in 2D) |
| `τ_f, wθ, PhysConst`, `θ, θ1, qn0, qn1` | used by the atmospheric wall models; ignore otherwise (zeroed work vectors unless the MOST wall model is in use) |

Always end the keyword list with `kwargs...`, so new keywords added to the hook later do not break the case. The same hook serves 1D, 2D and 3D. It is called only for physical boundaries (§2.2), so it does not need to filter out periodic tags, only to tell its own tags apart.

**Several equations.** Set `F[ieq]` for every equation with a flux condition. $F$ is the boundary flux of the *conserved* variable, so for a variable stored as ρφ it is the flux of ρφ. "Diffusive" means whatever the viscous operator of that equation is (`:μ[ieq]` for `AV`, the eddy diffusivity for `SMAG`/`DSGS`). The boundary flux replaces the operator's own flux at the wall. It is not added to it.

**Time step.** The flux is explicit. A Robin coefficient $h$ adds a relaxation rate of about $2h/(\omega_0\,\Delta)$ at the boundary node, whose lumped mass per unit area is $\omega_0\Delta/2$ ($\omega_0$ = end LGL weight, $\omega_0 = 0.1$ for nop = 4; $\Delta$ = element size normal to the wall). This only matters when $h \gg \nu/\Delta$, and in that regime the condition is effectively Dirichlet, so impose it as one.

**Checks** (template, nop = 4, $t = 1$): with the decaying mode switched off, the steady linear profile stays exact to round-off ($\sim 10^{-12}$). The full solution converges at about 6th order: maximum error $1.8\times10^{-7}$ on 10×5 elements, $3.0\times10^{-9}$ on 20×10. Two MPI ranks reproduce the serial run.

### 4.2 Elliptic problems leading to *A x = b*

**Example:** `problems/Elliptic/case1/` (Laplace with non-homogeneous Dirichlet data on a 5 × π rectangle).

**`user_inputs.jl`** — The user activates the linear-solve path:

```julia
:llinsolve  => true,
:ldss_laplace => true,
:rconst     => [0.0],
```

which forces the driver into the `else` branch where the operator `sem.matrix.L` (the Laplacian) is assembled and the system `L * q = M * RHS` is solved by the chosen Krylov method (`:ode_solver => "BICGSTABLE"`) or by the direct backslash.

**`user_bc.jl`** — Only `user_bc_dirichlet!` is needed:

```julia
function user_bc_dirichlet!(q, coords, t, tag, qbdy, nx, ny, qe, ::TOTAL)
    L = 5.0
    if     (tag == "bottom") qbdy[1] = 100.0
    elseif (tag == "right")  qbdy[1] = 100.0
    elseif (tag == "top")    qbdy[1] = 100 + 20.0*sin(pi*coords[1]/L)
    elseif (tag == "left")   qbdy[1] = 100.0
    end
end
```

**What the kernel does once.** Before the linear solve, the driver calls `apply_boundary_conditions_lin_solve!(sem.matrix.L, ..., RHS, ...)`. For every node on a non-periodic boundary, the user routine fills `qbdy`; the kernel then sets

$$L[\text{ip},:] = 0, \qquad L[\text{ip},\text{ip}] = 1, \qquad \text{RHS}[\text{ip}] = \texttt{qbdy[1]}$$

so that the linear system enforces *q_ip = qbdy[1]* exactly. Internally this is the loop in `build_custom_bcs_lin_solve!` (or its sparse counterpart when `:lsparse => true`).

### 4.3 Hyperbolic problems with implicit / IMEX time integration

When part of the operator (typically a stiff diffusion or acoustic operator) is treated implicitly, that operator is assembled into the same matrix `sem.matrix.L` that the elliptic path uses, and the implicit (or IMEX) stage solves

$$(M + \Delta t\,\theta\,L)\,q^{n+1} = M\,q^{n} + \Delta t\,R(q^{n}, q^{n+1})$$

At every implicit stage the BC kernel is therefore called twice:

1. `apply_boundary_conditions_lin_solve!` on the implicit operator and on the right-hand side. This is the same routine described in Section 4.2: rows of the implicit operator corresponding to Dirichlet nodes are replaced by an identity row and the prescribed value is written into the RHS, so that the Krylov solver returns the exact boundary value at each implicit stage.

2. `apply_boundary_conditions_neumann!`, which, when `inputs[:bdy_fluxes] = true`, evaluates the user-defined surface flux through `user_bc_neumann!`, performs the surface quadrature and the DSS, and adds the result to the explicit part of the RHS:

$$\text{RHS}[:,ieq] \mathrel{+}= S_{\text{flux}}[:,ieq]$$

**User responsibility.** The user does *not* have to rewrite the BC code: the same `user_bc_dirichlet!` and `user_bc_neumann!` written for the explicit case are reused verbatim. The user only has to:

- Select an implicit or IMEX integrator in `user_inputs.jl`;
- Set `:llinsolve => true` when the chosen integrator requires the assembly of the implicit operator into `sem.matrix.L`;
- Set `:bdy_fluxes => true` (and optionally `:bulk_fluxes => true` for the built-in bulk surface flux, or `tag = "MOST"` for Monin-Obukhov) if surface fluxes have to be added to the RHS at every stage.

---

## 5. Sponge layers via `user_source.jl`

When wave reflections from domain boundaries must be suppressed (e.g. in large-eddy simulations or non-reflecting top boundaries in atmospheric models), JEXPRESSO implements sponge (Rayleigh-damping) layers entirely inside `user_source.jl`, **not** inside `user_bc.jl`. The sponge adds a linear relaxation term to the source vector *S* that drives the solution back toward a reference state *q_e*:

$$S_i \;\mathrel{-}=\; c_s(x,y,z)\,\bigl(q_i - q_{e,i}\bigr)$$

where $c_s \in [0,1]$ is a spatially varying damping coefficient built from smooth ramp functions.

### 5.1 Activation

The sponge is enabled by setting two keys in `user_inputs.jl`:

```julia
:lsponge => true,
:zsponge => 15000.0,   # height above which damping begins [m]
```

The flag `inputs[:lsponge]` is checked at the top of the sponge block inside `user_source!`; `inputs[:zsponge]` is the altitude *z_s* above which the vertical ramp is non-zero.

### 5.2 Damping-coefficient construction

The coefficient *c_s* is built as a product of complementary factors, one per spatial direction, so that sponge regions at different boundaries can be combined:

```julia
alpha = 0.5
if z >= zsponge
    betay_coe = alpha * sinpi(0.5*(z - zs)/(zmax - zs))
else
    betay_coe = 0.0
end
ctop = 1.0 * betay_coe   # vertical (top) sponge amplitude

# Horizontal sponge amplitudes (set to 0 when inactive)
cxr = 0.0 * betaxr_coe   # right-wall sponge
cxl = 0.0 * betaxl_coe   # left-wall sponge
cyr = 0.0
cyl = 0.0

cs = 1.0 - (1.0-ctop)*(1.0-cxr)*(1.0-cxl)*(1.0-cyr)*(1.0-cyl)
```

The sine-ramp

$$\beta_{\text{top}}(z) = \alpha\,\sin\!\left(\frac{\pi}{2}\frac{z - z_s}{z_{\max} - z_s}\right), \quad z \ge z_s$$

grows smoothly from 0 at $z = z_s$ to $\alpha$ at $z = z_{\max}$. Analogous ramps for lateral boundaries are available but zeroed in the reference case. The combined coefficient

$$c_s = 1 - \prod_{d}\bigl(1 - c_d\bigr)$$

equals zero outside every sponge region and approaches 1 where multiple sponges overlap.

### 5.3 Application to the source vector

Only the momentum equations are damped by default (density and potential temperature are left free):

```julia
S[2] -= cs * (q[2] - qe[2])   # ρu
S[3] -= cs * (q[3] - qe[3])   # ρv
S[4] -= cs * (q[4] - qe[4])   # ρw
```

The density source `S[1]` and the potential-temperature source `S[5]` are left unchanged (commented out in the reference implementation `problems/CompEuler/LESICP2/user_source.jl`).

### 5.4 Interaction with other source terms

Because the sponge is simply one block inside `user_source!`, it coexists naturally with other physics. In the LESICP2 case the same function also adds gravity $(-\rho g)$ and Coriolis/geostrophic forcing before returning *S*; the order of the blocks is irrelevant since all contributions are additive.

---

## 6. Summary table

| Problem class | Driver branch | Kernel entry point | Action |
|---|---|---|---|
| Hyperbolic, explicit (1D/2D, GPU, Laguerre) | `time_loop!` | `apply_boundary_conditions_dirichlet!` | Overwrite `uaux`, zero RHS row |
| Hyperbolic, explicit (3D, CPU) | `time_loop!` | `apply_boundary_conditions_dirichlet!` + `apply_bc_constraints_rhs!` | Write constrained values / project momentum; after `DSS_global_RHS!` zero constrained tendencies and remove normal momentum tendency (§2.1.1) |
| | | `apply_boundary_conditions_neumann!` | Add surface flux to RHS |
| Elliptic (*Ax = b*) | `llinsolve` branch | `apply_boundary_conditions_lin_solve!` | Zero *L* row, *L_ii = 1*, write RHS |
| Hyperbolic, IMEX/impl. | `time_loop!` + implicit stage | `apply_boundary_conditions_lin_solve!` | Same as elliptic on stage matrix |
| | | `apply_boundary_conditions_neumann!` | Add surface flux to RHS |

---

## 7. Files referenced

- `src/kernel/boundaryconditions/BCs.jl`
- `src/kernel/boundaryconditions/bc_constraints.jl` (3D constraint detection and application)
- `src/kernel/boundaryconditions/custom_bcs.jl`
- `src/kernel/boundaryconditions/surface_integral.jl`
- `src/kernel/mesh/restructure_for_periodicity.jl` (periodic matching and coordinate unification, §2.4)
- `src/kernel/infrastructure/params_setup.jl` (periodic projection of the reference state, §2.4)
- `problems/drivers.jl`
- `problems/CompEuler/theta/user_bc.jl`, `user_inputs.jl`
- `problems/Elliptic/case1/user_bc.jl`, `user_inputs.jl`
