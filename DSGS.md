# DynSGS — residual-based Dynamic Sub-Grid Scale stabilization in Jexpresso

> The equations exactly as implemented, with a term-by-term comparison against Dao & Nazarov (2022), are in [`docs/DSGS.tex`](docs/DSGS.tex) (compile with `pdflatex`).

This document describes the Marras–Nazarov Dynamic SGS model (`DSGS`), how it is
formulated for a general conservation law, and how it is implemented for each of
the four equation sets that use it in Jexpresso:

1. [The general conservation law](#1-the-general-conservation-law)
2. [1D CompEuler — `sod1d`, `case1`](#2-1d-compeuler--sod1d-case1)
3. [2D CompEuler θ-form — `theta_dsgs`](#3-2d-compeuler-θ-form--theta_dsgs)
4. [2D ideal GLM-MHD — `orszagTangBormanis2024`](#4-2d-ideal-glm-mhd--orszagtangbormanis2024)
5. [3D CompEuler θ-form — `rtb3d_dsgs`, `LESICP2-64x64x60-dynsgs`](#5-3d-compeuler-θ-form--rtb3d_dsgs-lesicp2-64x64x60-dynsgs)
6. [Code map, inputs and output](#6-code-map-inputs-and-output)
7. [Defects found and fixed](#7-defects-found-and-fixed)

**References**

- S. Marras, M. Nazarov, F. X. Giraldo, *Stabilized high-order Galerkin methods
  based on a parameter-free dynamic SGS model for LES*,
  J. Comput. Phys. **301** (2015) 77–101.
- M. Nazarov, J. Hoffman, *Residual-based artificial viscosity for simulation of
  turbulent compressible flow using adaptive finite element methods*,
  Int. J. Numer. Meth. Fluids **71** (2013) 339–357.
- S. Marras, M. A. Kopera, F. X. Giraldo, *Simulation of shallow-water jets with
  a unified element-based continuous/discontinuous Galerkin model with grid
  flexibility on the sphere*, Q. J. R. Meteorol. Soc. **141** (2015) 1727–1739.

---

## 1. The general conservation law

Take a system of conservation laws

$$
\frac{\partial \mathbf{q}}{\partial t} + \nabla\cdot\mathbf{F}(\mathbf{q}) = \mathbf{s}(\mathbf{q}),
\qquad \mathbf{q} = (q_1,\dots,q_{neqs})^T .
$$

A continuous-Galerkin spectral element discretization of this system carries no
numerical dissipation: there are no interface Riemann fluxes, and the weak form
is energy-neutral. Under-resolved features — shocks, sharp fronts, the small
scales of a turbulent cascade — therefore produce Gibbs oscillations that grow
until the solution leaves the realizable state space (negative density or
pressure) and the run dies.

The classical fix is an eddy-viscosity closure such as Smagorinsky,
$\mu_t = \rho\,C_s^2\Delta^2|S|$. Its defect for this purpose is that it depends
only on the *strain rate*: it cannot distinguish a well-resolved shear layer
from an under-resolved shock, so it damps both. Making it strong enough to
survive the shocks over-damps everything else.

**DynSGS instead measures how badly the discrete solution fails to satisfy the
PDE, and puts viscosity exactly there.** Define the residual of equation $i$,

$$
R_i = \frac{\partial q_i}{\partial t} + \nabla\cdot\mathbf{F}_i - s_i .
$$

For an exact solution $R_i \equiv 0$. For a discrete solution $R_i$ is small
wherever the solution is resolved and spikes by orders of magnitude at shocks
and under-resolved features. That makes $|R_i|$ a natural, *parameter-free*
sensor — no tuned constant decides where the model is active.

### 1.1 The model

Per element $e$:

$$
\boxed{\;
\mu_{res}\big|_e = C_1\,\Delta_e^2\,
\max_i \frac{\lVert R_i\rVert_{\infty,e}}{\lVert q_i - \langle q_i\rangle\rVert_{\infty,\Omega}},
\qquad
\mu_{max}\big|_e = C_{max}\,\Delta_e\,\big(\lVert\mathbf{v}\rVert + c\big)_{\infty,e},
\qquad
\mu\big|_e = \max\!\big(0,\ \min(\mu_{max},\ \mu_{res})\big)\;}
$$

with $C_1 \approx 1$ (the name of the DynSGS-MHD paper, eq. 14; Dao & Nazarov's $C_R$), $C_{max} \approx 0.5$ (Dao & Nazarov's name), and $\Delta_e$ the element length scale
divided by the polynomial count, $\Delta_e = \Delta_{elem}/(N+1)$.

The three ingredients:

- **Normalization.** Each residual is divided by the *global* spread of its own
  variable, $\lVert q_i - \langle q_i\rangle\rVert_{\infty,\Omega}$. This makes
  every ratio a frequency $[1/\mathrm{time}]$ regardless of the physical units
  or magnitude of $q_i$, so the $\max_i$ over equations compares like with like,
  and the whole model is dimensionally consistent without any tuned scale.

- **Units.** $R_i/\lVert\cdot\rVert$ has units $1/T$ and $\Delta^2$ has units
  $L^2$, so $\mu$ comes out as $L^2/T$ — a **kinematic** viscosity. The
  wave-speed cap $C_{max}\Delta(\lVert v\rVert+c)$ is $L \cdot L/T$, the same.
  Whether the applied coefficient must be multiplied by $\rho$ depends on which
  primitive variable the diffusion operator acts on — see §4.3.

- **The cap.** $\mu_{max}$ is the first-order upwind viscosity, the most any
  sane scheme should ever add at this resolution. Taking the min means DynSGS
  degrades gracefully to first-order-upwind-like dissipation at the strongest
  discontinuities and switches itself off in smooth regions, where $\mu_{res}$
  is tiny.

### 1.2 The residual in practice

$\partial q_i/\partial t$ is not directly available inside a Runge–Kutta stage,
so it is approximated by the second-order backward difference

$$
\frac{\partial q_i}{\partial t}\Big|^n \approx
\frac{3q_i^n - 4q_i^{n-1} + q_i^{n-2}}{2\Delta t},
$$

(at the first stage of a step; at a later stage the stage-consistent
three-point stencil of §4.4), and the spatial part $\nabla\cdot\mathbf{F}_i - s_i$
is read off the **element's own** weak RHS, `params.rhs_el`, divided by the
element's lumped mass entry $m_i^K = \omega_i(\omega_j)J_{K,i}$:

$$
R_i^K = \Big|\frac{\partial q_i}{\partial t} - \frac{\mathrm{rhs\_el}[K,i]}{m_i^K}\Big| .
$$

**Why the element residual and not the assembled one.** With the lumped LGL
mass matrix the assembled rate $M^{-1}\mathrm{RHS}_i$ *is* what the integrator
advances, so $\partial_t q_i - M^{-1}\mathrm{RHS}_i$ is the time-integration
error and nothing else: it vanishes on an under-resolved solution exactly as on
a resolved one (measured on sod1d once the time stencil was made consistent:
$\nu$ at the shock 0.5 % of the cap, oscillating plateaus). The element residual
equals the assembled one at the interior nodes of $K$ (the LGL operator is
summation-by-parts, so $\mathrm{rhs\_el}/m$ is the strong nodal divergence) and
differs from it at the interface nodes by the mass-weighted **jump of the flux
divergence** across the interface: $O(h^k)$ where the solution is smooth,
$O(1/h)$ at a discontinuity. That is Dao & Nazarov's
$\frac{1}{m_i}\int|\mathrm{BDF}(q) + \nabla\cdot f(q)|\phi_i$ with the absolute
value *inside* the integral, evaluated with the LGL rule. The element kernels
take $\max_{i\in K} R_i^K$; the nodal kernels the mass-weighted average
$\sum_K m_i^K R_i^K/\sum_K m_i^K$ over the elements containing the node
(`_dsgs_nodal_residual_*!` in SGS.jl). Before September 2026 the kernels used
the assembled RHS, and the sensor only worked through the inconsistent time
stencil of §4.4 (which made $R \approx |\partial_t q|$, a gradient sensor).

**The reference state.** A case that advances the *total* variables on top of
a non-trivial reference state $q_e$ (the hydrostatic atmosphere of the
CompEuler θ cases, whose flux and source are the full ones) has, at rest, an
element residual equal to the interpolation error of the hydrostatic balance
at every interface — 30 % of $\rho g$ on the 1 km elements of the rising
bubble, which drove $\nu$ to $7\times10^3$ m²/s and blew the run up. The
residual is therefore taken on the departure from $q_e$ when the deck sets
`:dsgs_reference => true` (the θ cases): the element RHS of $q_e$ itself,
time-independent, is evaluated once on the first call (`_dsgs_residual_rhs!`
in rhs.jl) and subtracted, $\mathrm{rhs\_el}(q) - \mathrm{rhs\_el}(q_e)$. It is
off by default because a shock tube's $q_e$ is its initial jump, whose element
RHS would plant a residual at the diaphragm for the whole run (measured on
sod1d). Cases whose flux and source are already written on the perturbation
(the well-balanced MHD and shallow-water splits, PERT variables) have a
vanishing reference RHS and need nothing.

A θ deck that runs DynSGS in place of a constant-coefficient model must also
revisit its `:μ` vector, because the two models differ by orders of magnitude in
what they put under those multipliers. Measured on `CompEuler/thetaTracers`
(464 quads, Δx_min = 48.9 m, 3 ranks, Δt = 0.2, to t = 1000):

| model / sensor | max ν over the run |
|---|---|
| `SMAG()` | 3.0 m²/s, flat |
| `DSGS()`, `:dsgs_sensor => "legacy"` | 1.0×10² - 1.8×10³ m²/s |
| `DSGS()`, `:dsgs_sensor => "residual"` | 2.8×10² - 2.0×10³ m²/s |
| `DSGS()`, `"residual"` + `:dsgs_reference => true` | 4.0×10² - 9.6×10² m²/s |

`:μ = [0, 1, 1, 2, 3, 1]`, tuned for the `SMAG()` row, means 6 and 9 m²/s there
and 2-6×10³ m²/s under the residual sensor: that deck dies before t = 50 with a
`DomainError` on ρθ < 0 in `p = C_0(ρθ)^γ`, while the same run at
`:dsgs_sensor => "legacy"` completes 1000 s and the same run at Δt = 0.1
completes as well. Note also what the third and fourth rows say about this
case: subtracting the hydrostatic reference does NOT lower ν here, so on a
mesh this coarse the residual is dominated by the bubble and not by the
hydrostatic imbalance the paragraph above describes.


**Dirichlet boundary nodes.** The boundary condition constrains the assembled
rate at those nodes (free-slip wall: the normal momentum stays zero; a 1D end:
the prescribed components stay put) while the element RHS carries the
unconstrained tendency, so the element residual there is the constraint force,
not an under-resolution: on the rising bubble the $-\partial_x p$ of the
atmosphere's adjustment at the free-slip wall, $0.05$ m/s², drove $\nu$ to the
cap along the whole wall column and blew the run up; on sod1d it was the
$9\times10^{-5}$ spike of the coefficient at $x = 0$. The residual of every
equation is therefore made to vanish at the Dirichlet boundary nodes
(`_dsgs_boundary_pairs!` in rhs.jl builds the list once; periodic and
Laguerre edges are not constrained and are left alone). A shock reaching a
wall is still sensed by the interior nodes of the same element.

### 1.3 Per-equation split

Marras et al. eq. (10) applies the single element coefficient $\mu|_e$ to each
equation with an equation-dependent factor: mass is normally left untouched so
the scheme stays strictly conservative, momentum takes $\mu$, and the
thermodynamic equation takes $\mu$ scaled by a turbulent Prandtl number. In
Jexpresso each slot is additionally multiplied by the user's `inputs[:μ][ieq]`
vector, so any equation's contribution can be scaled or switched off from the
case file without touching the kernel.

---

## 2. 1D CompEuler — `sod1d`, `case1`

`compute_dsgs_viscosity!(::DSGS, ::NSD_1D)` in `src/kernel/physics/SGS.jl`.

**State.** $\mathbf{q} = (\rho,\ \rho u,\ \rho E)$, `neqs = 3`, total-energy form.

**Coefficients.** $C_1 = 1$, $C_{max} = 0.5$, $\gamma = 1.4$ (hardcoded in the
function).

**Element scale.** $\Delta = \Delta x_e/n_{gl}$, from `mesh.Δx`.

**Residual.** All three equations enter the max, and the strong form is used:

```julia
R1 = abs((3*q[ip,1] - 4*q1[ip,1] + q2[ip,1])*inv2Δt - Mi*rhs[ip,1])
```

**Denominators.** $\lVert q_i - \langle q_i\rangle\rVert_\infty$ plus machine
`eps` only — no physical floor. This is adequate for the shock-tube cases, whose
initial condition already has an O(1) jump in every variable, so no denominator
starts at zero.

**Wave speed.** `uTmx = max(|u| + sqrt(γ(γ-1)·e_int))` with
`e_int = max(e - ½u², 0)` the specific internal energy. For a perfect gas
$p = (\gamma-1)\rho e_{int}$, hence $a^2 = \gamma p/\rho = \gamma(\gamma-1)e_{int}$.

**Split.** One coefficient shared by all three equations, scaled per equation:

$$
\mu_{dsgs}[e,i] = \texttt{inputs[:μ][i]}\cdot\mu\big|_e ,\qquad i=1,2,3
$$

Note `sod1d` runs with `:μ => [1.0, 1.0, 1.0]` — mass diffusion is **on** in 1D,
unlike the 2D paths.

**Output.** `μ_dsgs_pnode` feeds the 1D PNG writer, which renders the viscosity
as an extra panel alongside the solution.

---

## 3. 2D CompEuler θ-form — `theta_dsgs`

`compute_dsgs_viscosity!(::DSGS, ::NSD_2D)` in `src/kernel/physics/SGS.jl`.

**State.** $\mathbf{q} = (\rho,\ \rho u,\ \rho v,\ \rho\theta)$, `neqs = 4`.

**Coefficients.** $C_1 = 1$, $C_2 = 0.5$; $\gamma$ and $C_0$ from `PhysConst`.

**Element scale.** $\Delta = \Delta_{elem,e}/n_{gl}$, from `mesh.Δelem` (the
smallest corner-to-corner distance in the element).

**Equation of state.** The θ-form closure $p = C_0(\rho\theta)^\gamma$, hence
$c = \sqrt{\gamma p/\rho}$.

**Denominators.** Machine `eps` on all four, plus a **momentum floor**
$10^{-3}\,\rho_{avg}c_{avg}$ on the two momentum slots. This exists because the
rising-bubble initial condition is globally at rest, so
$\lVert\rho u - \langle\rho u\rangle\rVert_\infty$ starts at exactly zero; with
only `eps` to absorb it the ratio runs away and pins $\mu$ at the wave-speed cap
before any flow exists, which drives $\rho\theta$ negative in the first RK
substage.

**Residual.** $R_i = (3q^n-4q^{n-1}+q^{n-2})/(2\Delta t) - M^{-1}\mathrm{RHS}_i$, as
in §1.2. All four equations enter the max.

**Split.** `user_primitives!` hands `_expansion_visc!` the set
$(\rho, u, v, \theta)$, so the momentum and $\theta$ slots both take the
**dynamic** coefficient $\bar\rho\,\mu$ ($\bar\rho$ = element-mean density):

$$
\mu_{dsgs}[e,1] = 0,\quad
\mu_{dsgs}[e,2] = \texttt{:μ}[2]\,\bar\rho\mu,\quad
\mu_{dsgs}[e,3] = \texttt{:μ}[3]\,\bar\rho\mu,\quad
\mu_{dsgs}[e,4] = \texttt{:μ}[4]\,\frac{Pr}{\gamma-1}\,\bar\rho\mu,\quad
\mu_{dsgs}[e,q] = \texttt{:μ}[q]\,\mu\ \ (q \ge 5)
$$

$Pr$ is `:Pr`, the **artificial** Prandtl number of Nazarov & Hoffman / Marras
et al. (default 0.1, the value every DSGS deck of the repository sets; it is
not the turbulent Prandtl number of the Smagorinsky model, which is
`PhysConst.Pr_t`). Slots 5 and above are passive tracers
(`CompEuler/thetaTracers`: $q_{tr}$, $q_{tr2}$, transported un-weighted as
$\partial_t q + \nabla\cdot(q\mathbf{u}) = 0$ and handed to the viscous
operator as the scalar itself), so they take the **kinematic** $\mu$, as the
scalar branch of the Smagorinsky model does; they enter neither the residual
nor the normalization. The same holds for the energy form ($\mu_K/\max_K\rho$)
and for the nodal form ($\nu_i$).

### 3.1 3D θ-form — `CompEuler/3d`, the LES cases

`compute_dsgs_viscosity!(::DSGS, ::NSD_3D)`, the same model with
$\mathbf{q} = (\rho, \rho u, \rho v, \rho w, \rho\theta)$ and the node loop
over the three directions:

- **Residual**: all five equations enter the max, element-wise as in §1.2,
  with the lumped mass entry $m^K_i = \omega_i\omega_j\omega_k J_{K,ijk}$.
- **Normalization**: the domain (or, by default, rank) spreads of §1.1, with
  the momentum floor $10^{-3}\bar\rho\bar c$ on all three momenta — the
  atmospheric cases start globally at rest, so those three spreads start at
  exactly zero.
- **Element scale**: $\Delta = \Delta_K/(k+1)$ from `mesh.Δelem`;
  $\lambda_K = \max_{i\in K}(|\mathbf v_i| + c_i)$, $c$ from
  $p = C_0(\rho\theta)^\gamma$.
- **Split**: the primitives are $(\rho, u, v, w, \theta)$, so
  $\mu[1] = 0$, $\mu[2{:}4] = \texttt{:μ}[2{:}4]\,\bar\rho\nu$,
  $\mu[5] = \texttt{:μ}[5]\,\frac{Pr}{\gamma-1}\bar\rho\nu$, and
  $\mu[q\ge6] = \texttt{:μ}[q]\,\nu$ for passive tracers.
- **Boundary nodes**: the residual is zeroed on the nodes of the
  non-periodic boundary *faces* (`mesh.poin_in_bdy_face`), the 3D
  counterpart of the boundary-edge rule of §1.2.

Only the θ form exists in 3D; `:energy_equation => "energy"` with
`DSGS()` in 3D raises rather than building a θ-form coefficient from a
total-energy state. The nodal form (`:ldsgs_nodal`) has no 3D counterpart
either, and the 3D viscous operator is the per-slot Laplacian
$\nabla\cdot(\mu_q\nabla q)$ rather than the 2D path's stress form.

> Until September 2026 there was **no 3D kernel at all**, and this was
> silent: `params.sgs` is `nothing` for every model but Smagorinsky and
> Vreman, so a 3D case with `:visc_model => DSGS()` fell through to the
> constant-coefficient branch of `_viscous_rhs_el_3d!` and ran the deck's
> `:μ` as a plain Laplacian coefficient in m²/s. `CompEuler/3d` with
> `:μ = [1,1,1,1,1]` then blew up at $t \approx 750$ s — identically to
> the same deck with `:visc_model => AV()`, which is what it had in fact
> been running, with a mass diffusion on top whenever `:μ[1] ≠ 0`.

---

## 4. 2D ideal GLM-MHD — `orszagTangBormanis2024`

`compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_2D)` in `src/kernel/physics/SGS.jl`,
selected with `:visc_model => DSGS_MHD()`. Also used, with `:dsgs_gamma => 1.05`,
by the stratified flux-emergence case
[`problems/MHD/fluxEmergenceSon2025`](problems/MHD/fluxEmergenceSon2025/README.md),
where the same model regularizes the fast/slow/intermediate shocks of an
emerging loop across eight decades of density.

This is a separate `AbstractVT` tag rather than an extension of `DSGS()` because
the residual set, the equation of state and the wave speed all differ from the
θ-system, and because the θ-path carries the debugging state described above.

**State.** $\mathbf{q} = (\rho,\ \rho u,\ \rho v,\ E,\ \rho w,\ B_x,\ B_y,\ B_z,\ \psi)$,
`neqs = 9`. See
[`problems/MHD/orszagTangBormanis2024/EQUATIONS.md`](problems/MHD/orszagTangBormanis2024/EQUATIONS.md)
for the equation set.

**Coefficients.** From `inputs`, defaulted in `mod_inputs.jl`:
`:dsgs_C1` (1.0), `:dsgs_Cmax` (0.5), `:dsgs_gamma` (5/3), `:dsgs_Prt` (0.7).
$\gamma$ is a case input rather than `PhysConst.γ` because the latter is air's
1.4, not the monatomic plasma's 5/3.

**Equation of state and wave speed.**

$$
p = (\gamma-1)\Big(E - \tfrac12\rho\lVert\mathbf{v}\rVert^2 - \tfrac12\lVert\mathbf{B}\rVert^2 - \tfrac12\psi^2\Big),
\qquad
c_f \le \sqrt{\frac{\gamma p}{\rho} + \frac{\lVert\mathbf{B}\rVert^2}{\rho}}
$$

the fast magnetosonic speed bounded over all propagation directions.

### 4.1 Residual set

The max runs over the **eight genuine conservation laws** and excludes $\psi$.
The GLM field is a numerical constraint carrier, not a conserved quantity: its
residual is dominated by the Dedner damping source rather than by any
under-resolution of the flow, so including it would inject viscosity for a
reason unrelated to the sensor's purpose. $\psi$ still *receives* viscosity.

### 4.2 Denominator floors

Every field is uniform at $t=0$, and $\rho w$ and $B_z$ are identically zero for
all time in this problem, so $\lVert q_i - \langle q_i\rangle\rVert_{\infty,\Omega}$
is exactly zero for them. Each denominator is bounded from below ("floored":
`denom = max(denom, a)`, so it can never be smaller than `a`) at that field's
natural scale, built from the domain-mean state:

| slot | floor |
|---|---|
| $\rho$ | $c_{rel}\,\bar\rho$ |
| $\rho u,\ \rho v,\ \rho w$ | $c_{rel}\,\bar\rho\,\bar c$ |
| $E$ | $c_{rel}\,\bar\rho\,\bar c^2$ |
| $B_x, B_y, B_z$ | $c_{rel}\sqrt{\bar\rho}\,\bar c$ |

with $c_{rel} = $ **`:dsgs_rel`, default 1**. A degenerate field then
contributes $0/\text{floor} = 0$ rather than $0/\texttt{eps} = $ garbage.

**Why the floor is the scale and not a thousandth of it.** $c_{rel}$ was
$10^{-3}$ until the smooth-vortex test of `problems/MHD/smoothVortex` was
built, and that is a very different thing from a guard against dividing by
zero: *some* variable is always nearly uniform — $\rho$ in an isentropic
vortex, $B_x$ in a 1D shock tube, a tracer nobody has released — and for it the
floor **is** the normalization, so its ordinary numerical error was amplified
by up to 1000 and the max over the equations, eq. 4.8, was taken over the one
variable with nothing to say. Measured on the vortex, reading the sensor on
the clean viscosity-free solution ($C_1 = C_{max} = C_{min} = 0$), the $\rho$
ratio came out 40–60× every other equation's at every resolution, on its own
enough to hold $\nu$ at its cap $C_{max}\Delta\lambda$ — an $O(h)$ viscosity,
identical for every polynomial order, which flattened that case's convergence
to first order and made the Brio-Wu orders indistinguishable at equal DOFs.

Where a variable genuinely varies the spread exceeds the scale and wins, so
the change is invisible to the shock cases (`sod1d` and `brioWu1d` reproduce
to the digit). Dropping a below-floor equation from the max **altogether** was
tried first and is wrong: the deviation of a should-be-constant variable is a
real oscillation detector — $B_x$ is exactly that in `brioWu1d` — and without
it that case at `:nop => 7` loses the dissipation that keeps it stable and
aborts. `:dsgs_rel => 1.0e-3` restores the old behaviour for a case that wants
the hair trigger.

### 4.3 Per-equation split and units

$\mu$ from the model is **kinematic**. `_expansion_visc!` applies
`visc_coeff·∇²(primitive)` to each equation, and `user_primitives!` hands it
$u,v,w$ and $T$ for the momentum and energy slots but the raw $B$ components for
the magnetic slots. So:

| slot | coefficient | units |
|---|---|---|
| $\rho$ | $\texttt{:μ}[1]\cdot\mu$ | kinematic (a conservative mass diffusion $\nabla\cdot(\mu\nabla\rho)$, the $\nu\nabla\rho$ of Dao & Nazarov's eq. 4.4 that keeps $\rho$ positive; on in the Orszag–Tang and flux-emergence cases, 0 in KH) |
| $\rho u,\rho v,\rho w$ | $\texttt{:μ}[i]\cdot\bar\rho\,\mu$ | dynamic |
| $E$ | $\texttt{:μ}[4]\cdot\bar\rho\,\mu\cdot\dfrac{\gamma}{(\gamma-1)Pr_t}$, or $\texttt{:μ}[4]\cdot\bar\rho\,\mu/Pr_t$ with `:dsgs_nazarov_energy` | dynamic |
| $B_x,B_y,B_z$ | $\texttt{:μ}[i]\cdot\mu$ | kinematic (turbulent resistivity) |
| $\psi$ | $\texttt{:μ}[9]\cdot\mu$ | kinematic |

$\bar\rho$ is the element-mean density. The energy factor follows from slot 4's
primitive being $T = p/\rho\ (= R\,T_{phys})$: the physical flux is
$\nabla\cdot(k\nabla T_{phys})$ with $k = \mu_{dyn}c_p/Pr_t$, so rewriting in
terms of $T$ gives $k/R = \mu_{dyn}\gamma/((\gamma-1)Pr_t)$ since
$c_p = \gamma R/(\gamma-1)$. Dao & Nazarov (2022, §4.4) instead take
$\kappa = \mu_{dyn}/Pr$ directly on $T = p/\rho$, i.e. $c_p = 1$ in these
units, a conduction $\gamma/(\gamma-1)$ times weaker (2.5× at $\gamma = 5/3$);
`:dsgs_nazarov_energy => true` selects that, and the MHD cases use it with
$Pr = 1$ as in their runs. With `:μ[1] = 1` the slot coefficients are then
exactly their set by equation: $\nu$ on $\rho$, $\rho\nu$ on $\mathbf{u}$,
$\rho\nu/Pr$ on $T$, $\nu$ on $\mathbf{B}$. The energy equation of the
physical form also carries, next to the $\tau\cdot\mathbf{v}$ viscous work, the
resistive work $\nabla\cdot(\eta\,\mathbf{B}\cdot\nabla\mathbf{B})$ that matches the
component-Laplacian induction term, so that the magnetic energy removed from
$\mathbf{B}$ reappears as heat and the total energy is conserved (their
eq. 4.4 has the same term for their curl-curl form).

### 4.4 Step-cadenced history and the stage stencil

`params.qp.qnm1/qnm2` are advanced on every RK **stage** (`rhs.jl`, in
`_build_rhs!`), so they hold consecutive *stage* snapshots. A BDF2 stencil built
on them differences intermediate stage states over a full $\Delta t$ and is not
an approximation of $\partial q/\partial t$ at all.

DynSGS therefore carries its own triple $(q^n, q^{n-1}, q^{n-2})$,
`params.dsgs_qn/dsgs_qnm1/dsgs_qnm2`, rolled exactly once per time step by a
gate in `rhs!`:

```julia
if time - params.dsgs_thist[] >= 0.999*params.Δt
    params.dsgs_qnm2 .= params.dsgs_qnm1
    params.dsgs_qnm1 .= params.dsgs_qn
    params.dsgs_qn   .= params.uaux
    params.dsgs_thist[] = time
end
```

`time` sweeps $t^n + c_i\Delta t$ within a step, so the gate fires at the first
stage of every step, where `uaux` is $q^n$. The three buffers are initialized
to the initial state in `params_setup.jl`.

That holds while the steps sit on the grid $t^0 + n\Delta t$. The time loop
shortens a step to land on an output time (its `tstops`) and the steps after it
start from there, so the gate, which waits for a full $\Delta t$, then fires at
another stage of every step: the first one a full $\Delta t$ after its last
firing. The history holds the states of that stage, one $\Delta t$ apart, and
the sensors still difference over $\Delta t$. What changes is the phase $\tau$
of the stages against the history, and with it the legacy sensor's stage
factors $1.5(1 - \tau/\Delta t)$ (§1.2): their mean over the stages of
`CarpenterKennedy2N54`, weighted with the $b_i$, is 0.75 in phase and 0.78,
0.92, 0.97 or 1.11 with the history taken at stage 3, 5, 2 or 4; the
coefficient left in the output is the last stage's, 0.06 to 1.5 times
$\lvert\partial_t q\rvert$. `:dsgs_stages` (below) does not rely on the gate: the
time loop stamps the start of every step.

**The first two steps.** With the history seeded from the initial condition the
BDF2 returns $0$ on the first step and $1.5\,\partial_t q$ on the second: it is
not a time derivative yet. A zero time term does **not** make the residual zero
— it makes it $\lVert\nabla\cdot F\rVert$, the whole flux divergence, so the
sensor reads a smooth, fully resolved initial condition as unresolved
everywhere and puts $\nu$ on its cap at the very first call (measured on the
smooth vortex: $\nu = $ the cap exactly, on a solution the same scheme
integrates to seven digits without it). `params.dsgs_nhist` counts the
committed states and `_dsgs_residual_rhs!` holds the residual at zero, weights
included, until it reaches three, so those two steps carry the $C_{min}$
background and nothing else. They are shaped from `size(qp.qn)`, not `(npoin, neqs)` — `uaux` carries
one extra trailing column beyond the `neqs` solution slots.

**The stencil at a stage.** The residual is evaluated at every RK stage with
the stage state $q(\tau)$, $\tau = t - t^n \in [0, \Delta t]$. A BDF2 written
on $(q(\tau), q^n, q^{n-1})$ is the derivative only at $\tau = \Delta t$: at
$\tau = 0$ it reads $-\tfrac12\partial_t q$ and at mid-step $\tfrac14\partial_t q$,
so the residual of a *smooth moving* structure was $0.75$–$1.5\,|\partial_t q|$ at
every stage but the last, and the sensor drove the coefficient to the cap over
the whole solitary wave of `ShallowWater/SoliWaveIslandDSGS` (measured). The
kernels now receive the weights of the stage-consistent estimate
(`rhs.jl`, `_dsgs_stencil`):

$$
\partial_t q \approx w_1\,q(\tau) + w_2\,q_A + w_3\,q_B,\qquad
\begin{cases}
\tau = 0: & (q_A, q_B) = (q^{n-1}, q^{n-2}),\ w = \big(\tfrac{3}{2h}, -\tfrac{2}{h}, \tfrac{1}{2h}\big)\ \text{(BDF2)},\\[4pt]
\tau > 0: & (q_A, q_B) = (q^{n}, q^{n-1}),\ w = \Big(\tfrac{2\tau+h}{\tau(\tau+h)},\ -\tfrac{\tau+h}{\tau h},\ \tfrac{\tau}{h(\tau+h)}\Big),
\end{cases}
\qquad h = \Delta t,
$$

the second being the three-point derivative at $\tau$ through
$(q(\tau), q^n, q^{n-1})$: second order at every stage, equal to BDF2 at
$\tau = h$, weights summing to zero. Dao & Nazarov compute the coefficient once
per step from $t^n$ and freeze it over the stages; here it can be re-evaluated at
every stage, consistently. Since October 2026, `DSGS_MHD` and the CompEuler `DSGS`
with this sensor freeze it by default (`:dsgs_freeze_stage`, `src/io/mod_inputs.jl`;
the ShallowWater `DSGS` and `DSGS_SW` keep the per-stage coefficient): at $\tau > 0$ one of
the three values is an RK internal stage, whose own error is $O(\Delta t)$, so the
residual never falls below $O(\Delta t)$ on a resolved smooth solution. At $\tau = 0$
the three values are step-level states and the floor is the BDF2 truncation error,
$O(\Delta t^2)$. On the MHD Alfvén wave at $N = 4$ that is the difference between
order 3.2 and 4.8 (`problems/MHD/alfvenWaveBabbarRanocha2026`). That floor is also
the limit of the frozen coefficient: $\nu \approx C_1\,\Delta^2\,O(\Delta t^2)$, so at a
fixed Courant number DynSGS adds an error of order $h^4$, whatever $N$. On the same
wave it shows from $N = 5$ on: the DynSGS error converges at about 4 while the Galerkin
error converges at 6 to 8 ($N = 7$ on $16^2$: $4.2\cdot10^{-8}$ against
$5.5\cdot10^{-12}$), and halving $\Delta t$ alone divides it by 3.9 and 4.0 ($N = 6$ and
7 on $16^2$). The smoothness cutoff removes that floor: with `:dsgs_cutoff` $= 10^{-3}$
(the floor is $4\cdot10^{-6}$ to $7\cdot10^{-4}$ there) the DynSGS runs of $N = 5, 6, 7$
reproduce the Galerkin ones bit for bit on every mesh but the coarsest of $N = 5$; it is
that deck's default. On
Brio–Wu ($N = 4, 7$; 600 and 1200 DOFs) the frozen and per-stage density errors differ by
under 1% over the tube and by under 5% in the rarefaction fan, either way, with the
same total variation; without its background floor, where the residual alone sets
$\nu$ at the jumps, by under 3%, with slightly less excess total variation frozen. On
Sod (`sod1d`, its CI copy) the frozen density error against the exact solution is 2.3%
larger in $L^1$ (0.8% in $L^2$), with a pressure dip of 0.8% of the ambient value just
ahead of the shock that the per-stage run does not have. The
legacy sensor below must not be frozen (its stencil reads $-\tfrac12\partial_t q$ at
$\tau = 0$), and an explicit request for it is ignored.

**Selected stages: `:dsgs_stages`** (2D `DSGS_MHD`; `rhs.jl`, `_visc_lag`). The
DynSGS block is two thirds of a stage of a DynSGS-MHD run, and it is computed
at every stage. `:dsgs_stages => (1, 5)` computes the sensor and the coefficient
at the first stage of the step only, applies the operators at the listed stages
with that coefficient, and holds the assembled viscous right-hand side of the
last listed stage at the others; the work term of the `:dsgs_thermal_energy`
slot (`SGS.jl`, `_dsgs_energy_consistent_2d!`) is a nodal product of the held
rates and is taken again at every stage, so the pressure still sees nothing of
the momentum and field diffusion.
The DynSGS term is then first order in time, which a regularization can
afford. Two things follow. The legacy sensor is read where it is largest,
$1.5\lvert\partial_t q\rvert$ against a stage mean of 0.75: the same coefficient
needs `:dsgs_C1` halved (to leading order: the sensor is
$-1.5(1 - c_i)\,\partial_tq + V$ with $V$ the viscous tendency, which weighs
more at the later stages, and where the DynSGS is at work the five-stage mean
is nearer 0.9; in the kick test of the Leake 2010 case 0.6 times the
five-stage $C_1$ reproduces the five-stage run best). And the diffusion is integrated by another scheme
than the rest: by forward Euler with `(1,)`, stable on degree-4 elements in 2D
to a viscous number $\mu\Delta t/\Delta x_{min}^2$ of 0.18 (the five-stage
scheme: 0.42); with `(1, 5)` by $1 + z + b_5c_5z^2$, $b_5c_5 = 0.147$, close to
the two-stage Chebyshev polynomial $1 + z + z^2/8$ and stable to 0.6 at every
fast CFL number up to 1.6. `:dsgs_stab_cap` must stay below these. The step
clock is a callback of the time loop, not the gate above. Measured in
`problems/MHD/fluxEmergenceLeake2010/README.md`, *The DynSGS at two stages of
the five*.

**The order of the time difference: `:dsgs_bdf_order`.** `:dsgs_bdf_order => k`
(1 to 6, default 2) takes $\partial_t q$ at $\tau = 0$ with the backward-difference
formula of order $k$ on $(q^n, \dots, q^{n-k})$, whose truncation error is
$-\tfrac{\Delta t^k}{k+1}\,\partial_t^{k+1} q$, so the floor of $\nu$ above becomes
$C_1\,\Delta^2\,O(\Delta t^k)$; the default runs the BDF2 path exactly as before, bit
for bit. The states older than $q^{n-2}$ sit in `params.dsgs_qhist`, and the kernels
keep their three-term stencil because the history part of the difference is summed into
one array first (`rhs.jl`, `_dsgs_bdf_combine!`, weights $(w_0, 1, 0)$); the startup
hold is at least $k$ steps, and the legacy sensor always takes BDF2. Two things bound
what it buys. The residual of the integrated solution also carries the explicit
integrator's own defect, $O(\Delta t^p)$ ($p = 4$ for `CarpenterKennedy2N54`), so
$k > 4$ lowers the constant, not the order. And the residual subtracts the inviscid
element RHS only, so the sensor reads back the viscous tendency its own coefficient,
frozen over each step, put into the history: a step-to-step alternation of it comes back
multiplied by $\tfrac12\big|\sum_j c_j(-1)^j\big| = \sum_{j=1}^{k} 2^{j-1}/j$, which is
2 for BDF2 and 3.3, 5.3, 8.5 for $k = 3, 4, 5$. Where the sensor is genuinely active
that loop can cross unit gain — on the $\beta = 5$ isentropic vortex at $N = 5$ on
$8^2$ ($t = 0.1$) BDF2, BDF3 and BDF4 end with the same error and BDF5 grows $\nu$
step after step to 8× the Galerkin error. On the smooth MHD vortex at $32^2$, $N = 4$
to 7, BDF5 leaves DynSGS where BDF2 has it (1.055–1.085× Galerkin with either, equal
to the fifth digit); on the $\beta = 5$ isentropic vortex DynSGS is 6 to 1700× Galerkin
with either, from a $\nu$ that grows in time whatever the order. Halving $\Delta t$
moves the DynSGS excess over Galerkin by under 0.4 % (MHD) and 6 % (Euler), where a
BDF2 floor would fall 4×. On both, the excess is the spatial part of the residual,
not the time difference
(`problems/MHD/smoothVortex/README.md`, *The order of the sensor's time difference*).

Every DynSGS result obtained before this change (September 2026) used the
fixed BDF2 on $(q(\tau), q^n, q^{n-1})$ together with the assembled RHS
(§1.2): `:dsgs_sensor => "legacy"` reproduces that sensor, and the decks of
the cases validated with it (`theta_dsgs`, `ffs_step`, `shock_circle`,
`orszagTangBormanis2024`, both flux-emergence cases) select it explicitly. The consistent stencil removes the spurious
dissipation the old one added on smooth moving structures, so a case that was
clean with it may show element-scale ripples now and need a larger
`:dsgs_Cmin` (the Brio–Wu tube: see its README).

### 4.5 Stratified atmospheres: `:dsgs_norms => "element"`, `:dsgs_conserved`, `:dsgs_ref_weight`, `:dsgs_nazarov_energy`, `:dsgs_nodal_rho`

Two opt-in variants of the MHD kernel, both `false` by default (the
Orszag–Tang results below are unchanged), added for
[`fluxEmergenceSon2025`](problems/MHD/fluxEmergenceSon2025/README.md), whose
density spans eight decades between the photosphere and the corona:

- **`:dsgs_norms => "element"`** normalizes the residual of equation $i$ in
  element $e$ by the spread of $q_i$ over that element,
  $\lVert q_i - \langle q_i\rangle_e\rVert_{\infty,e}$, bounded from below at
  `:dsgs_local_rel` (default 1) times the *element-mean* scales of §4.2
  ($\rho_e$, $\rho_e c_e$, $\rho_e c_e^2$, $\sqrt{\rho_e}c_e$), instead of the
  domain spread. Unlike the domain norms, whose $10^{-3}$ floors only guard
  against a degenerate spread, here the floors *are* the normalization of a
  quiescent element (the spread of $\rho\mathbf{v}$ in an atmosphere at rest
  is zero): with a $10^{-3}$ floor a residual of $2.5\times10^{-3}\rho c$ per
  unit time already drove $\mu$ to the wave-speed cap over the whole quiet
  chromosphere of the flux-emergence case, whose sheet then eroded by
  resistive diffusion (12% of its peak field in $2\tau_0$) and sank at
  $0.05\,C_s$; at the default value the same run keeps $\mu \approx 4\times10^{-4}$
  in the sheet, its peak field to four digits, and a horizontal-mean vertical
  velocity below $10^{-4}$, while a grid-scale sawtooth (ratio $\sim v_{saw}/\Delta$)
  or a shock ($\sim c/\Delta$) still saturates the cap. With the domain norm the dense bottom of the atmosphere sets
  the scale of $\rho$, $\rho\mathbf{v}$ and $E$, and a residual in the corona
  — where those fields are $10^{-8}$ of it — is invisible: in the flux-emergence
  run a grid-scale sawtooth grew across the chromosphere–corona transition with
  $\mu = 10^{-11}$ there. The element spread of a smooth stratified field is
  $O(q_i)$ ($\rho$ changes by $e^{-1}$ across a $1H_0$ element), so the ratio
  keeps the meaning of a relative under-resolution rate. The Mach 800 beam of
  `astroJetWuShu2018` is blind to the domain norm in the same way: its $p/(\gamma-1)$ is
  $5.6\times10^{-6}$ of $E$, so a noise that moves $p$ from 1 to 800 reads 1% of the cap
  against the domain spread of $E$, and from the first refinement level on, elements above
  the nozzle reach inadmissible means. The case uses element norms.
- **`:dsgs_fast_floors => true`** (MHD, 1D and 2D, both norm scopes) builds those
  floors with the fast-speed bound $\bar c_f = \sqrt{(\gamma\bar p + |\bar{\mathbf B}|^2)/\bar\rho}$
  of the mean state instead of the sound speed: $\bar\rho\bar c_f$,
  $\gamma\bar p + |\bar{\mathbf B}|^2$, $\sqrt{\gamma\bar p + |\bar{\mathbf B}|^2}$.
  With $c_f/c = \sqrt{1 + 2/(\gamma\beta)}$, sound-speed floors read a resolved fast
  wave $c_f/c$ ($\rho\mathbf v$, $\mathbf B$) to $(c_f/c)^2$ ($E$) times too strong
  at low $\beta$: 12 and 144 in the ambient of `astroJetWuShu2018` ($\beta = 10^{-2}$),
  75 and 5,700 in that of `blastBalsaraSpicer1999` ($\beta = 2.5\times10^{-4}$). Both use it;
  the blast README records the trade-off (unsaturated $\mu$, a pressure undershoot at the fast front).
- **`:dsgs_thermal_residual => true`** (MHD 2D, either norm scope; it is always normalized per element) adds the thermal energy
  $\rho e = E - \tfrac12|\mathbf m|^2/\rho - \tfrac12|\mathbf B|^2 - \tfrac12\psi^2$ to the max, through the
  chain rule on the signed conserved residuals,
  $R_{\rho e} = R_E - \mathbf v\cdot R_{\mathbf m} + \tfrac12|\mathbf v|^2 R_\rho - \mathbf B\cdot R_{\mathbf B} - \psi R_\psi$,
  over $\max(\|\rho e - \langle\rho e\rangle_K\|_{\infty,K},\ \gamma\bar p_K)$. In a resolved fast wave $R_E$ and
  $\mathbf B\cdot R_{\mathbf B}$ cancel down to the thermal part; a ripple in $\mathbf B$ does not, and at low $\beta$
  one of relative size $\beta/(2(\gamma-1))$ costs all of $p$. On the blast at 128² it removes the fast-front
  undershoot (blast README), and the blast deck uses it. It is not for a hypersonic beam: in the Mach-800 jet,
  where $\frac12\rho|\mathbf v|^2$ is all of $E$, it puts $\nu$ at its cap along the beam and heats it (median $p$ 206
  against 9 at $y$ = 0.01–0.1, lvl 0). With domain norms it does not keep the full-width jet symmetric either
  (asymmetry $10^{-2}$ by $t = 10^{-4}$, as with element norms), so `astroJetWuShu2018` does not use it.
- **`:dsgs_conserved => true`** hands every slot the same kinematic $\mu$ and
  drops the $\tau\cdot u$ term; with a `user_primitives!` that returns the
  conserved variables the operator becomes a Laplacian on
  $(\rho, \rho\mathbf{v}, E, \mathbf{B}, \psi)$, the form in which an isobaric
  contact (the 25× density drop of the solar transition region) diffuses
  consistently: $\rho$ spreads, $E$ (constant across it) does not, $p$ stays
  what it was. Diffusing $\rho$ alone under the $T$-based energy closure drove
  $p$ negative within a few $\tau_0$. The flux-emergence case applies it to the
  *departure from its magnetostatic reference state*, $q - q_e$ (see its
  `user_primitives.jl`): on $q$ itself the Laplacian of the exponential
  stratification is a steady mass source that the sensor feeds on (sheet
  sinking at $0.3\,C_s$ by $t = 8\tau_0$, measured), on $q - q_e$ the operator
  vanishes at rest and reduces to the plain conserved-variable Laplacian
  wherever the state has left the reference.
- **`:dsgs_Cmin`** (default 0) floors the coefficient at $C_{min}\Delta(\lVert\mathbf{v}\rVert + c_f)$,
  a fraction of the $C_{max}$ cap (not in Dao & Nazarov). The residual cannot see a node-to-node mode
  (the discrete operator returns nearly nothing on it), and the CG
  discretization leaves such a mode undamped; the flux-emergence case uses
  $C_{min} = 0.03$, which damps it at a rate $C_{min}\Delta c(\pi/\Delta)^2 \approx 7/\tau_0$ in
  its corona while spreading a resolved structure by $\sqrt{C_{min}\Delta c\,t} \approx 1H_0$
  over the whole run.
- **`:dsgs_ref_weight => true`** (with `:dsgs_conserved`) diffuses the fluid
  slots as the *relative* departure from the reference state with the
  reference density as weight, $\nabla\cdot(\mu\rho_e\nabla((q - q_e)/\rho_e))$
  on $(\rho, \rho\mathbf{v}, E)$, the magnetic slots as before. The case's
  `user_primitives!` returns $(q - q_e)/\rho_e$ in slots 1–5 and stores
  $\rho_e$ in the spare slot `neqs+1` of `uprimitive`, which
  `_expansion_visc!` multiplies into the coefficient at the quadrature
  point. Like the $q - q_e$ form it vanishes at rest and is conservative;
  unlike it, it obeys a maximum principle across a reference jump: a
  $-10\%$ departure on the dense side of the solar transition region is,
  in absolute terms, more than the whole density of the light side, and
  the $q - q_e$ Laplacian carries it across — that is how the
  flux-emergence case lost positivity at $t \approx 14\tau_0$ with $\mu$
  already at its cap and came to need its floors. The weighted form pulls
  $\rho/\rho_e$ toward its neighbours and no further. Where $q_e$ is
  negligible (the emerged loop) it reduces to the conserved-variable
  Laplacian. Used by
  [`fluxEmergenceSon2025DSGS`](problems/MHD/fluxEmergenceSon2025DSGS/README.md),
  the limiter-free version of the flux-emergence case.
- **`:dsgs_nazarov_energy => true`** (with `:dsgs_conserved`) gives the
  slots the coefficients of Dao & Nazarov (2022, *J. Sci. Comput.* 92:77,
  §4.4): one kinematic $\nu$ from the maximum of the normalized residuals
  (their eq. 4.8, the $\mu$ of §4.1), then $\nu$ on $\nabla\rho$, $\rho\nu$ in
  the momentum stress, $\kappa = \rho\nu/\mathrm{Pr}$ on the temperature and
  $\eta = \nu$ on $\mathbf{B}$. In conserved variables the $\rho$, $\rho\mathbf{v}$
  and $\mathbf{B}$ slots already are that ($\nu\nabla(\rho\mathbf{v}) \approx \rho\nu\nabla\mathbf{v}$),
  the energy slot is not: $\nu\nabla E$ conducts the internal energy
  $\rho T/(\gamma(\gamma-1))$ at $\nu$, a heat conduction
  $\rho\nu/(\gamma(\gamma-1))$ that is $19\times$ Nazarov's at $\gamma = 1.05$,
  $\mathrm{Pr} = 1$. The option therefore **splits the energy flux**: the
  case's `user_primitives!` hands slot 4 the non-thermal part
  $\delta(\tfrac12\rho|\mathbf{v}|^2 + \tfrac12|\mathbf{B}|^2)$, which the
  kernel diffuses with the $\rho\mathbf{v}$ slot's $\nu$ so that its
  magnetic and kinetic fluxes keep matching the $\mathbf{B}$ and
  $\rho\mathbf{v}$ Laplacians, and the spare slot `neqs+2` the thermal part
  $\delta(p/(\gamma-1))$, diffused with $\max(\gamma(\gamma-1)/\mathrm{Pr}_t\cdot\nu_{res},\ \nu_{floor})$
  — Nazarov's $\kappa = \rho\nu/\mathrm{Pr}$ on the residual viscosity with
  the $C_{min}$ floor of §4.5 kept in full (`dsgs_split_energy` in SGS.jl,
  `_expansion_visc!` in rhs.jl). Scaling the whole energy slot instead —
  the first implementation — let $\nu\nabla\mathbf{B}$ spread the flux
  sheet's field while 95 % of its magnetic energy stayed put, and cut the
  floor that damps the node-to-node mode: on the flux-emergence case the
  sheet core overheated, a temperature sawtooth grew across the corona by
  $t = 10\tau_0$ and the emergence stalled (measured; with the slot back
  at $\nu$ the validated result returned). Their $\kappa\nabla T$ itself cannot be used in a
  two-temperature atmosphere: at rest it conducts across the reference
  temperature jump of the transition region, and on $T - T_e$ it heats loop
  gas crossing the fixed height of that jump; $E$ has no such jump (the
  contact is isobaric), which is why the conserved form is kept and only
  the coefficient is Nazarov's.
- **`:dsgs_nodal_rho => true`** forms the dynamic coefficient of the momentum
  and energy slots with the density of the quadrature point (in
  `SGS_diffusion(::DSGS_MHD)`) instead of the element mean $\bar\rho$, i.e.
  the viscous flux is $\nabla\cdot(\rho\mu\nabla u)$. With $\bar\rho$ the
  effective diffusivity at the light side of an element is $(\bar\rho/\rho)\mu$
  — up to $25\mu$ across the transition region — and breaks the explicit
  viscous stability limit as soon as the model switches on there. With this
  option the `mu_dsgs_ρu`, `mu_dsgs_ρv`, `mu_dsgs_ρw` and `mu_dsgs_ρE` output
  fields hold the kinematic coefficient, like the magnetic slots.
- **`:dsgs_velocity_viscosity => true`** (2D, with `:dsgs_conserved`,
  `:dsgs_ref_weight` and `:dsgs_thermal_energy`; `_dsgs_velocity_viscosity_2d!`
  in SGS.jl). The conserved form's momentum flux,
  $\rho_e\mu\nabla(\rho\mathbf v/\rho_e) = \rho\mu\nabla\mathbf v + \mathbf v\,\rho_e\mu\nabla(\rho/\rho_e)$,
  is a viscous stress plus the momentum of a mass flux, and is a viscosity
  only where the mass slot diffuses with the same coefficient (Guermond &
  Popov 2014). With `:μ[1]` below the momentum multipliers, or an explicit ν
  (`:mhd_dissipation`), the excess is momentum taken out of dense plasma that
  moves through thin plasma: the operator relaxes $\rho\mathbf v/\rho_e$, not
  $\mathbf v$, and a structure of thickness $\delta$ is braked at
  $\sim\mu\lvert\mathbf v\rvert/\delta^2$. The option replaces the momentum
  contributions by
  $\nabla\cdot(\rho_e\mu_\rho\nabla(\rho\mathbf v/\rho_e)) + \nabla\cdot(\rho_e s_{min}(\mu-\mu_\rho)_+\nabla\mathbf v)$:
  the momentum diffused with the mass slot's coefficient $\mu_\rho$, and the
  rest of the viscosity as a stress on the velocity gradient, weighted with
  the element's smallest $\rho/\rho_e$ so that no node is diffused faster than
  before. A uniform velocity is left alone to round-off; both terms have
  non-negative coefficients (writing the mass flux's momentum by itself does
  not, and failed); the heat returned is what the two dissipate. The kernel
  verifies itself at the first right-hand side with a mass flux. Measured on
  `problems/MHD/fluxEmergenceLeake2010` (README, "The viscosity on the
  velocity"): a cold blob 10³ times the coronal density falls along the field
  at 14.2 km/s after 93 s where free fall gives 14.7 and the default form
  11.2. Default false: every other case is unchanged to the bit.
- **In 3D** (`compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D)`, conserved form
  only), `:dsgs_induction_sensor`, `:dsgs_stab_cap` and `:dsgs_thermal_energy`
  with `:dsgs_heating` do what they do in 2D (`_dsgs_energy_consistent_3d!`;
  it needs `:dsgs_ref_weight`, whose heat it adds, and the case's
  `user_primitives!` must put the thermal departure in slot 4, as
  `problems/MHD/fluxEmergenceLeake2022` does with `LK22_DSGS=lk10`). The B
  slots stay component Laplacians (there is no curl form in 3D), so their
  heat is $\sum_c\eta_c\lvert\nabla\delta B_c\rvert^2$; the explicit ν, η of
  `:mhd_dissipation` are added after the stability cap. Off by default: the
  3D cases are unchanged to the bit.

### 4.6 The 1D kernel: `brioWu1d`

`compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_1D)` is the same model for the
8-variable 1D system $(\rho, \rho u, \rho v, \rho E, \rho w, B_x, B_y, B_z)$
(no GLM field in 1D): the same residual, normalization, cap with the
1D fast speed, floor and slot assignment as §4.1–4.5, called from the 1D
viscous path (`viscous_rhs_el!(…, ::NSD_1D)`), which then applies one scalar
Laplacian per slot exactly as the Euler `DSGS()` path does. Used by
[`problems/MHD/brioWu1d`](problems/MHD/brioWu1d/README.md) in the conserved
form; the physical-form coefficients are available but the 1D loop carries no
$\tau\cdot u$ or $\eta\mathbf{B}\cdot\nabla\mathbf{B}$ work terms, so
only the conserved form conserves total energy in 1D.

### 4.7 Element or nodal coefficient: `:ldsgs_nodal`

Every kernel above computes **one coefficient per element** (Marras's form):
the maximum of the normalized residual over the element's nodes, applied
as a constant over the element, so that $\nu$ is a staircase with a jump
at every element interface. `:ldsgs_nodal => true` (default `false`, i.e.
element form) selects instead the **nodal form**, which is Dao & Nazarov's
(2022) formulation itself, for the 1D and 2D kernels, `DSGS` (θ and
total-energy forms) and `DSGS_MHD` alike (`compute_dsgs_viscosity_nodal!`):

- the residual is the element-wise residual averaged at the node with the element mass entries (§1.2)
  $R_i = |\mathrm{BDF2}(q)_i - M_i^{-1}\,\mathrm{rhs}_i|$;
- it is normalized by $n(w)_i = \bar S(w)\,(1 - C_l\,(\max_{I(i)} w - \min_{I(i)} w)/(\max w - \min w))$,
  their eq. 4.7: $\bar S$ the global spread of §4.2 (with its floors), $I(i)$
  the support of node $i$ (the elements containing it), `:dsgs_Cl` their
  $C_l$ (0 = the classical $\bar S$, 0.4 in their runs), with the
  $n^2/(n^2+\epsilon)$ guard of eq. 4.8;
- $\nu_i = \min(C_{max}h_i\lambda_i,\ C_1 h_i^2 R_i)$ at every node (eq. 4.10),
  $h_i = \max \Delta_K/(k+1)$ over the support (the element form's $\Delta$;
  the paper's $h_K/k$ with the circumradius is $\Delta_K/(\sqrt2 k)$ on a
  square, within 12 % of it at $k = 4$, while $\Delta_K/k$ put the
  rising-bubble case past the explicit viscous limit at start-up),
  $C_{max} =$ `:dsgs_Cmax`, $C_1 =$ `:dsgs_C1`,
  bounded from below by $C_{min} h_i\lambda_i$ (a `max`, the counterpart of the `min` cap);
- the slot coefficients from $\nu_i$ exactly as in the element kernels, with
  the **nodal** density in the dynamic coefficients;
- $\nu$ is a continuous ($C^0$, DSS'd) field: the element loop gathers the
  element's nodal values (`params.dsgs_μloc`, preallocated) and the viscous
  expansion uses $\nu$ at each quadrature point, so the diffusive flux has
  no jump at element interfaces. `μ_dsgs_pnode` holds the nodal field
  itself and `μ_dsgs[ie,:]` its element means (for the staircase output).

The whole path is allocation-free (`params.dsgs_qmin/qmax/nmin/nmax/hnod`
are its scratch). The element form remains the default of every case,
`brioWu1d` included (its deck carries the nodal switch commented out; with
the $C_{min}$ floor both forms give the same profile). The 3D kernel
(§3.1) is element-form only, so the switch has no 3D counterpart yet. Measured on the Brio–Wu tube: both forms give the same
solution, and the element-scale ripples the compound wave radiates into
the plateau behind it are damped by neither — the residual viscosity
scales with their amplitude — and need the $C_{min}$ floor: $C_{min} = 0.06$,
the deck's default (6 % of $\Delta(|u|+c_f)$, 12 % of the cap; 0.03 leaves the
ripples, see the case README).

### 4.8 MPI

$\langle q_i\rangle$ and $\lVert q_i - \langle q_i\rangle\rVert_{\infty,\Omega}$
are **domain** norms in the papers, and that is the default here
(`:dsgs_norms => "domain"`): two or three `MPI.Allreduce` of a few doubles per
RHS call, which is nothing next to the RHS itself, and the same answer however
the domain is cut.

`:dsgs_norms => "rank"` takes them over the rank's own elements and
communicates nothing. It was the default until September 2026, on the argument
that these quantities only set the scale the residual is measured against and
that a partition of a connected domain resolves that scale as well as the
whole domain does — so the viscosity would depend on the partition only at
round-off. **That argument is wrong**, and it fails on the ordinary case: a
rank holding none of the interesting flow sees only its own quiet background,
normalizes by that, and applies a different viscosity to the same solution
than its neighbour does. Measured on `problems/MHD/smoothVortex` (nop 6, 32²
elements, `ck54`, $\Delta t = 3.3333\times10^{-4}$, $t = 1$, absolute velocity
$L^1$):

| ranks | error |
|---|---|
| 1–2 | 3.935e-07 |
| 4 | 7.155e-06 |
| 8 | 7.155e-06 |

an 18× difference from nothing but the partition, and a floor no mesh
refinement goes below — which is what made that case's convergence study look
broken at every order past 32² elements. On a 2D field the same mechanism
draws the partition into the coefficient: on Orszag–Tang at 120² elements over
128 ranks, $\nu$ jumps at every rank boundary and `mu_SGS` bands vertically.
It saturates in the rank count because the outcome is bimodal — ranks holding
the structure normalize by the structure, ranks holding nothing normalize by
their floor, and more ranks only changes how many of each there are.

Use `"rank"` only where the subdomains are known to be statistically alike and
the reductions have been measured to matter.

### 4.9 Measured effect

On the Orszag–Tang vortex at $128^2$, run to $t = 1$ (see
`problems/MHD/orszagTangBormanis2024/README.md` for the full table):

| | Smagorinsky ×8 | **DynSGS** |
|---|---|---|
| $\max\lvert B_x\rvert$ @ $t=0.55$ | 0.577 | **0.607** |
| $\max\lvert B_x\rvert$ @ $t=1$ | 0.448 | **0.476** |
| $\max\lvert B_y\rvert$ @ $t=1$ | 0.504 | **0.538** |
| $\rho$ range @ $t=1$ | [0.084, 0.364] | **[0.060, 0.360]** |
| $\min p$ @ $t=0.55$ | 4.3e-2 | 3.1e-2 |
| $\max\lvert\psi\rvert$ | 3.2e-3 | 3.4e-3 |

For reference the *under-dissipated* Smagorinsky run (`:μ = 1`), which aborts at
$t\approx0.55$, reaches $\max|B_x| = 0.648$ just before dying. DynSGS recovers
most of the magnetic field strength that the 8× multiplier was destroying while
staying stable, at the cost of a thinner (but still comfortable) pressure
margin — which is exactly what putting less viscosity in the smooth regions
should look like.


---

### 4.10 Shallow water: `SoliWaveIslandDSGS`

`compute_dsgs_viscosity!(::DSGS_SW, ::NSD_2D)` (and its nodal form) is the
same model for the 2D non-linear shallow-water system $(H, Hu, Hv)$: the
BDF2 residual of the three equations, normalized by the spread of the
**departure from the lake at rest** $\delta q = q - q_e$ (the cone-shaped
depth would otherwise set the scale of $H$), bounded from below at $10^{-3}$
of the still-water scales $\bar H$, $\bar H\sqrt{g\bar H}$; the cap with
$|\mathbf v| + \sqrt{gH}$, the velocity desingularized as $Hu/\max(H, h_{min})$
(`:dsgs_swe_hmin`, the case's wet/dry threshold; `:dsgs_swe_g` its $g$); one
kinematic $\nu$ on the three slots, applied on $(H - H_e, Hu, Hv)$ as the
sibling's constant viscosity is. Selected with `:visc_model => DSGS_SW()`;
[`problems/ShallowWater/SoliWaveIslandDSGS`](problems/ShallowWater/SoliWaveIslandDSGS/README.md)
is `SoliWaveIsland` with it in place of `AV()`;
[`problems/ShallowWater/SW_DSGS.md`](problems/ShallowWater/SW_DSGS.md) describes
the kernel on its own.

### 4.11 Molecular viscosity alongside the sensor: `:lsutherland`

DynSGS is a **sensor**: $\mu$ is proportional to the residual, so it is
$\approx 0$ wherever the solution is smooth and resolved. For an inviscid
problem — `ffs_step`, `orszagTangBormanis2024` — that is the whole point. For a
problem with a real Reynolds number it is a hole: a laminar boundary layer
*is* the smooth, resolved region, so under DynSGS alone it never forms and the
case degenerates to inviscid flow over the same geometry.

`:lsutherland => true` (default `false`, 2D total-energy form only) adds the
molecular viscosity of Sutherland's law

$$\mu(T)=\mu_{ref}\left(\frac{T}{T_{ref}}\right)^{3/2}\frac{T_{ref}+S}{T+S}$$

at every node, on top of whatever the sensor asked for. It has to be nodal:
over the boundary layer of
[`problems/CompEuler/rampCaoEtAl2021`](problems/CompEuler/rampCaoEtAl2021)
$T$ runs from the 293 K wall to $\sim$1200 K, a factor 5 in $\mu$, which a
per-element coefficient cannot carry. The air defaults
$\mu_{ref} = 1.716\times10^{-5}$ Pa s, $T_{ref} = 273.15$ K, $S = 110.4$ K are
`:sutherland_muref`, `:sutherland_Tref`, `:sutherland_S`.

**Which slot gets what.** The 2D assembly this feeds is already the real
Navier–Stokes viscous operator — `_expansion_visc!(::NSD_2D)` builds the
deviatoric stress $\tau_{ij}=\mu(2S_{ij}-\tfrac23\delta_{ij}\nabla\!\cdot\mathbf u)$
on the two momentum slots and adds the viscous work $\tau\!\cdot\!\mathbf u$ to
the energy slot — so $\mu$ enters slots 2 and 3 unchanged. Slot 4 multiplies
$\nabla(\texttt{uprimitive[4]})$, and on the total-energy path that is the
**specific internal energy** $e = c_v T$ (§4.3; Nazarov & Hoffman scale
$c_v = 1$). Fourier's law $-k\nabla T$ is therefore $-(k/c_v)\nabla e$, so the
slot-4 addition is

$$\frac{k}{c_v}=\frac{\mu c_p}{Pr\,c_v}=\frac{\gamma\mu}{Pr},\qquad Pr = \texttt{:Pr\_lam}\ (0.71).$$

`:Pr_lam` is the **molecular** Prandtl number and is not `:Pr`, the artificial
Prandtl number of eq. (3.7); the two coefficients are added on the same slot and
are separately meaningful. Slot 1 gets nothing: physical Navier–Stokes has no
mass diffusion, and the $\beta\nabla\rho$ sitting there is the sensor's own.

$\mu(T)$ is added **raw**, not through the deck's `:μ` multipliers: those tune
how much *artificial* dissipation the sensor is allowed, and scaling the
molecular viscosity with them would silently change the case's Reynolds number.
A deck that raises `:μ[2:4]` to hold a shock keeps the same physical $\mu$
underneath it.

The per-node coefficient rides the same `μloc` buffer the nodal form of §4.7
uses, so the assembly is unchanged: `SGS_diffusion` is bypassed and
`μnod[k,l,ieq]` read instead. With `:lsutherland => false` nothing runs and the
path is bit-for-bit what it was.

## 5. Code map, inputs and output

| file | contents |
|---|---|
| `src/kernel/abstractTypes.jl` | `struct DSGS`, `struct DSGS_MHD`, `struct DSGS_SW` |
| `src/kernel/physics/SGS.jl` | `compute_dsgs_viscosity!` (1D, 2D-θ, 3D-θ, 2D-MHD, 2D shallow water) and the nodal forms, `broadcast_dsgs_to_nodes!`, the `SGS_diffusion` accessors |
| `src/kernel/operators/rhs.jl` | dispatch in `viscous_rhs_el!`, `_viscous_rhs_el_2d_dsgs!` / `_viscous_rhs_el_3d_dsgs!`, the step-cadenced history gate in `_build_rhs!` |
| `src/kernel/infrastructure/params_setup.jl` | `μ_dsgs`, `μ_dsgs_pnode`, `visc_coeff_dsgs`, `dsgs_qnm1/2`, `dsgs_avg/denom`, `dsgs_thist` |
| `src/io/mod_inputs.jl` | `:dsgs_C1`, `:dsgs_Cmax`, `:dsgs_gamma`, `:dsgs_Prt`, `:lsutherland`, `:sutherland_*`, `:Pr_lam` defaults |
| `src/io/write_output.jl` | the `mu_dsgs_*` VTK fields |
| `tools/plot_orszag_tang.jl` | off-line figures from a finished MHD run, including the viscosity map |
| `tools/vtu_reader.jl` | the minimal `.pvtu`/`.vtu` reader that script uses |

**Case inputs**

```julia
:lvisc      => true,
:visc_model => DSGS(),        # 1D CompEuler / 2D and 3D CompEuler θ
:visc_model => DSGS_MHD(),    # 2D ideal GLM-MHD
:visc_model => DSGS_SW(),     # 2D non-linear shallow water
:μ          => [0.0, 1.0, …], # per-equation multipliers, length neqs
:dsgs_C1    => 1.0,           # DSGS_MHD only
:dsgs_Cmax    => 0.5,
:dsgs_gamma => 5.0/3.0,
:dsgs_Prt   => 0.7,
:lsutherland => true,         # §4.11, molecular μ(T) on top of the sensor
:Pr_lam      => 0.71,         # molecular Pr — NOT :Pr
```

**`JEXPRESSO_DSGS_MONITOR=1`** prints one line per step with $\nu$ max/mean,
the normalising denominators, and the coordinates of the node that produced
the worst ratio — flagged if that node is on a boundary. It is what found
defect 9, and it is the first thing to turn on when a DynSGS run misbehaves.

**On `:dsgs_C1`.** Because the default sensor is a *tendency* sensor and not
the paper's residual, the paper's $C_1 = 1$ carries no authority. It over-fires
during a spin-up from rest by roughly 4× — measured on both bubble cases —
and `CompEuler/rtb3d_dsgs` therefore runs at `:dsgs_C1 => 0.25`, with the
sweep that established it recorded in the deck.

**Output.** The per-element coefficients are broadcast to nodes by
`broadcast_dsgs_to_nodes!` and written to VTK as one point-data field per
equation, named after the solution variable each one damps:
`mu_dsgs_ρ`, `mu_dsgs_ρu`, …, `mu_dsgs_ψ`. Slots that carry the same
coefficient are written once, under a name listing them
(`mu_dsgs_ρ_ρu_ρv_ρw_Bx_By_Bz_ψ` and `mu_dsgs_ρE` in the conserved form of
§4.5, or a single `mu_dsgs` when all nine agree). They are piecewise constant per
element by construction, and shared (DSS) nodes take the value of the last
element that writes them — fine for visualization, not a nodal field.

⚠ The slots are **not all in the same units** (see §4.3): momentum and energy
carry the dynamic $\bar\rho\mu$, the magnetic and $\psi$ slots the kinematic
$\mu$. Compare a slot against itself over time, not against a different slot.

In 1D the same data also drives an extra panel in the PNG writer. In 2D, setting
`:outformat => "png"` renders one `μ_dsgs_<var>` filled-contour panel per output
time alongside the solution fields; with the default `:outformat => "vtk"` the
fields go to the `.pvtu` only, and

```bash
julia --project=. tools/plot_orszag_tang.jl
```

renders the multi-time composite used in the documentation
(`assets/MHD_OT_mu_dsgs_By.png`, the viscosity of the $B_y$ equation with $B_y$
isolines on top) from a finished Orszag–Tang run.

---

## 7. Defects found and fixed

Writing this document meant reading the three paths side by side, which turned
up five defects. All are now fixed; they are recorded here because the fixes
change the behaviour of `sod1d`, `case1` and `theta_dsgs`, and because the
reasoning matters if the model is revisited.

1. **The 2D θ-path dropped $M^{-1}$ from the residual.** It differenced the
   BDF2 $\partial q/\partial t$ against the raw **weak-form** RHS, two
   quantities separated by a factor of the mass matrix, so the "residual" was
   not one. A source comment defended this: the dimensionally-correct
   $M^{-1}\cdot$RHS "shrinks the residual by ~10³ on 2D atmospheric meshes and
   effectively turns DSGS off".

   *Fixed*, and the concern turns out not to apply to the corrected code —
   see the measurements below. The most likely explanation is that the old
   comment was written while defect 4 was also present: with a stage-cadenced
   history the BDF2 term is not a time derivative at all, so removing $M^{-1}$
   was compensating for a broken numerator. Had it still under-stabilized, the
   fix would have been to raise $C_1$, not to restore wrong units.

2. **The 2D θ-path had its momentum slots zeroed** by a leftover diagnostic
   (`# DIAG: momentum DSGS forced to zero …`), so only $\rho\theta$ was
   stabilized. *Fixed* — slots 2 and 3 now carry Marras eq. (10a).

   Doing so exposed a units bug that would otherwise have been silent: the
   θ-path had the same kinematic-vs-dynamic mismatch as the MHD one. $\mu$ from
   the model is kinematic, but `user_primitives!` supplies $(\rho,u,v,\theta)$,
   so the momentum and θ slots need $\bar\rho\mu$. Restoring the momentum
   slots without that factor would have applied a coefficient wrong by $\rho$.

3. **`SGS_diffusion(::DSGS, ::NSD_2D)` defined only the `inputs` signature.**
   The generic 2D `_expansion_visc!` calls it both ways —
   `(…, PhysConst, Δ2, VT, SD)` from the momentum and scalar branches,
   `(…, PhysConst, Δ2, inputs, VT, SD)` from the τ·u viscous-work term. Verified
   against a live run: `theta_dsgs` raised

   ```
   MethodError: no method matching SGS_diffusion(…, ::DSGS, ::NSD_2D)
   ```

   at `rhs.jl:2207` — the *"other scalars"* branch, reached by `ieq = 1`
   (density) on the very first RHS call. The path did not fail partway through;
   **it could not start at all**, so `theta_dsgs` had evidently not been run
   since the calling convention diverged. *Fixed* by adding the missing method;
   the case now runs to its final time.

   (`SMAG`/`VREM` in 2D were unaffected — they go through the separate
   cache-reading `_expansion_visc!` at `rhs.jl:2249`, which calls the
   `(…, ρ, ip, sgs, ltheta_eqn, SD)` accessor instead.)

4. **The BDF2 history was stage-cadenced.** `qp.qnm1/qnm2` advance on every RK
   *stage*, so the 1D and 2D-θ residuals differenced consecutive stage snapshots
   over a full $\Delta t$ — not an approximation of $\partial q/\partial t$.
   *Fixed*: the `dsgs_qnm1/qnm2` buffers built for `DSGS_MHD` (§4.4) are now
   allocated and used for `DSGS()` as well.

5. **The normalization floor was $10^{-3}$ of the physical scale.** It was
   meant as a guard against a degenerate spread, but for any variable that is
   nearly uniform — and there always is one — it *is* the normalization, and
   it amplified that variable's ordinary numerical error by up to 1000. The
   max over the equations (eq. 4.8) was then taken over the variable with the
   least to say, and it was enough on its own to hold $\nu$ at the cap
   $C_{max}\Delta\lambda$: an $O(h)$ viscosity, the same for every polynomial
   order. *Fixed* (§4.2): the floor is the scale itself, `:dsgs_rel` default 1.

6. **The residual was evaluated before its time stencil existed.** With the
   history seeded from the initial condition the BDF2 returns zero on the
   first step, which makes the residual the whole flux divergence rather than
   zero — $\nu$ went to the cap at the first call of every run, on smooth and
   discontinuous initial conditions alike. *Fixed* (§4.4): held at zero until
   three states are committed.

   Together, 5 and 6 are why `problems/MHD/smoothVortex` converged at rate 1
   with DynSGS and at 4–5.5 without it, and why the Brio-Wu orders were
   indistinguishable at equal degrees of freedom. Measured after the fix, the
   vortex at `:nop => 4` (velocity $L^1$ at $t = 1$, 4/8/16/32 elements per
   side):

   | | 4 | 8 | 16 | 32 | rate |
   |---|---|---|---|---|---|
   | DynSGS, before | 1.004e-2 | 5.240e-3 | 2.678e-3 | 1.142e-3 | 1.0 |
   | DynSGS, after | 4.26e-3 | 5.220e-5 | 2.208e-6 | 1.639e-7 | 4.6, 3.8 |
   | plain Galerkin | 1.570e-3 | 3.541e-5 | 2.039e-6 | 1.631e-7 | 4.1, 3.6 |

   — the residual viscosity costs 0.5 % of the error at the finest mesh
   instead of 7000×, and $\max\nu$ falls as $h^{5.6}$ instead of sitting on
   the cap.

7. **The 1D wave-speed cap used `sqrt(γ·e_int)`.** For a perfect gas
   $p = (\gamma-1)\rho e_{int}$, so $a^2 = \gamma(\gamma-1)e_{int}$; the cap was
   inflated by $1/\sqrt{\gamma-1} \approx 1.58$ at $\gamma = 1.4$, letting
   $\mu_{res}$ govern more often than the Marras bound intends. *Fixed.*

6. **The sensor is a TENDENCY sensor, not the strict residual — and that is
   now said out loud rather than assumed.** `_build_rhs!` advances the
   step-cadenced pair *above* the viscous block and writes `uaux` (the current
   state) into `dsgs_qnm2`, while every call site passes
   `(q, q1, q2) = (uaux, dsgs_qnm2, dsgs_qnm1)`. So `q1` holds the same
   contents as `q` and the stencil collapses:

   $$3q^n - 4q^1 + q^2 \;\to\; 3q^n - 4q^n + q^{n-1} = -(q^n - q^{n-1})$$

   giving $R \approx 1.5\lvert\partial q/\partial t\rvert$.

   That was found and "fixed" — and the fix was reverted, because it makes the
   model worse and the measurement says so. Rolling *after* the read gives the
   literal BDF2, so $R = \lvert\partial q/\partial t - M^{-1}\mathrm{RHS}\rvert$;
   but `params.RHS` at that point holds the **inviscid** flux divergence only
   (the viscous term is added a few lines later) while $\partial q/\partial t$
   is the derivative of the solution the viscous term helped produce. So the
   strict residual equals **the artificial viscosity's own contribution**, and
   the model reads itself. On a weak-form Galerkin RHS that is a contraction.
   Measured on `CompEuler/sod1d` at $t = 0.2$ (element 85 is the shock,
   element 1 is $x=0$):

   | | $\mu_{max}$ | where |
   |---|---|---|
   | tendency (default) | $1.83\times10^{-3}$ | element 85 — **the shock** |
   | strict BDF2 | $1.19\times10^{-4}$ | element 1 — the boundary |

   with visible oscillations in $\rho$ and $\rho E$ in the second. So the
   default is `:dsgs_residual => :tendency`, named for what it is, and
   `:strict` is kept as an option because the question of how to get a true
   residual out of a weak-form RHS is worth returning to — the answer is
   probably to compare against `RHS_inviscid + RHS_visc` from the *previous*
   step, which is the consistency error of the scheme rather than either of
   these.

7. **There was no warm-up guard.** The stencil needs three step-cadenced
   levels and a run starts with one, so the first two steps produce nothing
   meaningful. `params.dsgs_hist` holds the model at $\mu = 0$ until
   $t \ge t_{init} + 2\Delta t$. Written in `time` rather than as a roll
   counter because `time` is already snapshotted and restored by the
   integrator warm-up, the precompile pass and the restart path.

8. **The denominator floors were used as values where they should be gates
   (3D only).** The floors exist so a field with $\lVert q-\langle q\rangle\rVert = 0$
   gives $0/\mathrm{floor} = 0$ rather than $0/\varepsilon$. But for the
   momenta the floor is an **acoustic** scale, $10^{-3}\bar\rho\bar c = 0.25$
   kg/(m²s), i.e. $\lvert u\rvert = 0.33$ m/s in an atmosphere whose flow
   speeds are 10 m/s. A bubble starting from rest therefore divides a real
   vertical-momentum tendency by a floor 40× below the scale the flow will
   reach. *Fixed* in the 3D workers by setting $\mathrm{denom}_i = \infty$
   while the measured norm is still below the floor, so that equation is
   excluded from the max until its own field develops structure. **Not**
   applied to the 1D or 2D paths: 1D carries no floors at all, and the 2D ones
   are what `sod1d`, `theta_dsgs` and `ffs_step` were tuned against.

9. **The residual was taken at boundary nodes, where it is the boundary
   condition.** The largest single defect in the *picture* the model produces,
   and it affects every path.

   `apply_boundary_conditions_dirichlet!` runs at the **top** of every RHS
   call and projects the wall-normal momentum out of `uaux` at every free-slip
   node. The inviscid RHS then puts it straight back, and the next call
   projects it out again. So at a wall node

   | | |
   |---|---|
   | $\mathrm{BDF2}(q^n, q^{n-1}, q^{n-2})$ | sees the **projected** states |
   | $M^{-1}\mathrm{RHS}$ | does **not** contain the projection |

   and the two differ by the whole projected flux, every step, for ever.

   Measured on `CompEuler/rtb2d_dsgs`: the worst residual in the domain was on
   a boundary node at **every step of the run**, always on the wall-normal
   momentum equation, driving the element coefficient to ≈ 700 m²/s against
   ≈ 14 in the interior. Since the coefficient is constant per element, every
   element touching a wall lit up — a picture of red squares along the walls,
   where there is no gradient at all, with the bubble the model is supposed to
   be tracking two colour-bar decades down and invisible.

   *Fixed*: `params.dsgs_wres` (built in `params_setup.jl` from the mesh's own
   boundary-node lists) masks those nodes out of the per-element $L^\infty$.
   The **denominators are not masked** — they are domain norms of the
   *solution*, which is perfectly well defined on a boundary. An element keeps
   its interior nodes (16 of 25 in 2D at `nop = 4`, 75 of 125 in 3D), and only
   the max over the element is being taken.

   After the fix, on the same case, $\nu_{max}$ drops from ≈ 700–1300 to
   ≈ 130–210 and the worst residual moves to the bubble's edge — which is
   where the initial condition's linear taper $\theta_c(1-r/r_0)$ has its
   slope discontinuity, i.e. the actual under-resolved feature.

> ⚠ Defect 9 (the boundary mask) changes the coefficient on **every** DynSGS
> path, including `CompEuler/sod1d`, which has a committed reference in
> `test/CI-ref/`. That reference has to be regenerated
> (`.github/workflows/generate-ci-ref.yml`, or `test/generate_ci_ref.jl`)
> before the CI suite will pass. Defect 8 is 3D-only. Defects 6 and 7 leave
> the 1D and 2D coefficient unchanged in the default configuration — verified
> by running `sod1d` and reproducing its published $\mu = 1.8\times10^{-3}$ at
> the shock. The measurements in the tables below predate all of this.

### Verification

All three cases run to completion with the fixes in place:

| case | result |
|---|---|
| `CompEuler/sod1d` (1D) | completes, $t = 0.2$ |
| `CompEuler/theta_dsgs` (2D θ) | completes, $t = 1000$ — previously could not start |
| `MHD/orszagTangBormanis2024` (2D GLM-MHD) | completes, $t = 1$ |

The corrected model is **active and residual-governed**, not switched off — the
worry attached to defect 1. Measured DynSGS coefficients:

| case | $\mu$ range | vs. the $C_{max}\Delta(\lVert v\rVert+c)$ cap |
|---|---|---|
| MHD, $t=0.55$ | mean 1.6e-4, max 9.9e-4 (kinematic) | ≈ 10% of cap |
| `theta_dsgs`, $t=1000$ | mean 74, max 321 (dynamic $\bar\rho\mu$) | ≈ 10% of cap |

In both cases $\mu$ sits an order of magnitude below the first-order-upwind
bound, i.e. $\mu_{res}$ is doing the work and $\min(\mu_{max},\mu_{res})$ is not
saturating — exactly the regime the model is designed for. `theta_dsgs` shows
the expected cold-start spike (max $\mu \approx 9.7\times10^3$ at $t=0$, when
every denominator is at its floor) decaying to $O(10^2)$ once the flow develops,
and the rising thermal bubble itself behaves physically ($w$ up to 10 m/s, the
2 K perturbation intact at 1.45 K after 1000 s).
