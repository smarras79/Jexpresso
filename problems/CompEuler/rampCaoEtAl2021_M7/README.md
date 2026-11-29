# rampCaoEtAl2021_M7

Mach-7.7 flow over a 15-degree compression ramp with laminar separation —
Cao, Hao, Klioutchnikov, Olivier & Wen, *J. Fluid Mech.* **912**, A3 (2021).

This is a fork of `problems/CompEuler/rampCaoEtAl2021` carrying the three
things that came out of the Mach-7 debugging campaign (`ffs_step_M7`,
`ffs_step_M7_round`, `shock_circle_M7`). The original is untouched and is
still the paper-faithful reference deck; run both if you want the
comparison — that is the point of the fork.

## What is different, and nothing else

| | change | where |
|---|---|---|
| **(a)** | `:lkep => true`, `:volume_flux => ranocha()` — entropy-conservative two-point flux differencing replaces the aliased collocation volume term | `user_inputs.jl`, and `user_fluxaux!` / `flux_turbo` / `FLUXAUX_FLOOR` in `user_flux.jl` |
| **(b)** | `:lpositivity => true` with floors at 1e-6 of the free stream, plus its self-audit | `user_inputs.jl` |
| **(c)** | `const RAMP_MACH = 7.7`, read by both the free stream and the recovery temperature of the starting profile (it used to be written twice) | `initialize.jl` |

Plus one deprecation fix: `initialize.jl` reads `mesh.coords[dim,ip]`
instead of `mesh.x[ip]` / `mesh.y[ip]`.

**Every DynSGS setting is unchanged** — `:dsgs_sensor => "legacy"`,
`:dsgs_Cmax => 0.1`, `:μ => [1,1,1,1]`, `:ldsgs_nodal => false`. Changing
the sensor at the same time as adding (a) and (b) would make the outcome
unattributable. If this deck survives longer than the original, (a) is why.

## Why (a) is the one aimed at the actual mechanism

`p = (γ-1)(ρE - ρ|u|²/2)` is a difference of two nearly equal numbers, so a
relative error in `ρE` or `ρu` comes out of that subtraction amplified by
`(γ-1)ρE/p = 1 + γ(γ-1)M²/2` — **3.5 at M = 3, 17.5 at M = 7.7**. The same
aliasing error buys five times the pressure error here; the pressure drives
the momentum flux; the loop closes. Flux differencing removes the
aliasing-driven transfer by construction. Artificial viscosity only damps
the symptom, and enough of it to hold a Mach-7.7 shock also drowns the
boundary layer this case exists to resolve.

## Why (b) is a floor and not a scheme

`src/kernel/positivity/` repairs `ρ` and the internal energy in `uaux` once
per RHS call. It is **not** a positivity-preserving scheme — Zhang–Shu
cannot be built on a continuous Galerkin space; the CG-native answer is
invariant-domain preservation with convex limiting (Guermond–Popov–Tomas).
Read `src/kernel/positivity/README.md` before trusting a run it engaged on.

Its value here is as much diagnostic as numerical. The MPI-collective
report on stdout says how many node-visits were repaired out of how many
RHS calls, how much mass and energy that injected, the smallest `ρ` and `p`
seen anywhere, and **where and when the first repair happened**:

```
# POSITIVITY REPAIR ENGAGED — repaired N node-visits in M RHS calls
  [ρ-floor a, momentum-scaled b, energy-RAISED c]
  injected: mass ..., energy ...
  min ρ seen ..., min p seen ...
  first at (x, y, t) = (..., ..., ...)
```

If repairs appear away from the first few startup steps, **the run is
wrong**. Do not raise the floors to silence it — the message is the finding.

## Starting-field fix 2: the free stream was tilted 15° (the big one)

`ramp_profile_at` returns `su = 1` for every node **outside** the layer, and
the old line

```julia
u, v = su*u∞*cα, su*u∞*sα        # for every node with x > L
```

therefore turned the **undisturbed free stream** by 15° over the whole of
block B — up to the top boundary 60 mm above the ramp, where nothing turns
the flow before the shock exists. At t = 0 that made two things true:

- along the entire line `x = 0.1`, from the wall to `y = 60 mm`, `v` jumped
  `0 → u∞·sin15° = 446.4 m/s`;
- along the entire **top** boundary of block B, `user_bc.jl` prescribes the
  free stream (`v = 0`) while the node one LGL interval below carried
  446.4 m/s.

A 446 m/s shear across 2.58e-5 m, held open by a Dirichlet condition — the
same illegal starting field this case's header warns about for the no-slip
wall, at the top of the domain instead.

**Measured.** The global first positivity repair was at
`(x, y) = (0.10036588, 0.06007220)` on **RHS call 180** — 0.37 mm past the
ramp corner, **2.5836e-5 m below the top boundary (exactly one LGL
interval)**, on step 36, when the fastest signal had travelled 0.07 mm and
the wall was 60 mm away. Nothing propagated there; the line put it there.

Now the direction turns as `θ(n) = α·(1 − su)`: wall-tangent where `su = 0`,
horizontal where `su = 1`. Continuous in `n`, reduces to the old plate
behaviour at `α = 0`, and outside the layer it is the exact free stream — so
it agrees with the inflow and top Dirichlet conditions to the last bit
instead of fighting them.

> **The original `rampCaoEtAl2021` carries this bug too.** It is left alone
> here on purpose, as the untouched reference; port the two lines if you want
> it fixed.

## Starting-field fix 1 (measured on a 1-rank run)

A 1-rank run named the first negative pressure in the **whole domain** at
`(x, y) = (7.103784e-4, 1.496259e-4)` — the mid-LGL node of streamwise
element 2, at the top of the first wall element, `y/δ = 0.988`. Two defects
met in that one cell, both in `initialize.jl`, neither in the scheme:

1. **`δ = max(δfloor, δref√(s/sref))` is a kink.** The branches cross at
   `s = 6.0723e-4`, which is **28% along that same element**. A C⁰-but-not-C¹
   field inside a spectral element rings, and at M = 7.7 the ringing reaches
   `p` amplified 17.5×. Now `δ = √(δfloor² + δref²·s/sref)` — same asymptotes,
   no kink.
2. **The floor was one element thick.** `δ = 1.514e-4` against an element
   height of `0.06/401 = 1.496e-4`, so the whole boundary layer was 5 LGL
   nodes. At x = 100 mm it spans 12 elements — the leading edge was **12×
   less resolved** than the rest of the plate. `δfloor` is now `6.0e-4`,
   four element heights, dominant over the first 11 mm (separation is at
   59 mm, untouched).

Still not fixed: the leading edge sits *on* the inflow plane because this
deck removed the paper's 1 mm upstream strip. That jump is inherent to the
no-strip choice.

## Running

```julia
using Jexpresso
Jexpresso.run_case("CompEuler", "rampCaoEtAl2021_M7")
```

Meshes are **not** duplicated into this directory; `:gmsh_filename` points at
`../rampCaoEtAl2021/ramp15_uniform.msh` (401 uniform wall-normal elements —
the deck's own measurements say the wall stretching of `ramp15.msh` is what
breaks this case). Regenerate them in the original directory with
`python3 generate_mesh.py`.

`:Δt => 1.0e-9` and `:tend => 2.0e-3` are inherited unchanged, i.e. 2,000,000
steps. Score (a) on **how far it gets**, not on reaching `tend` — the
original dies early, and the first useful number is whether this one dies
later, and whether the positivity report fires before it does.

## Stepping stone at M = 7.0

Set `RAMP_MACH = 7.0` in `initialize.jl`; nothing else needs to change and
the free-stream banner reports back what you chose. Note that everything
else in the case (`δ_ref = 1.38 mm` at `s = 59 mm`, `T_w = 293 K`, the mesh)
is calibrated on 7.7, so a lower Mach is a numerics experiment, not the
paper's flow.

---

## Starting-field fix 3: the inlet datum, and the wall line (carried over from the MHD jet)

`problems/MHD/astroJetWuShu2018` is a Mach 800 magnetized jet whose gas pressure
is 5.6 ppm of its total energy. Getting it to run produced one lesson that turns
out to be this case's remaining defect, stated twice in this very directory and
then left:

> **A Dirichlet condition must agree with the field it is handed** — with its free
> neighbours in space, and with the initial condition at `t = 0`. Where it does
> not, the discretization sees a discontinuity it cannot represent, and no amount
> of viscosity repairs it.

On the jet that showed up as a repair at `(−0.075, 0)` on **RHS call 3** — on the
boundary, before anything could propagate — and then, once the first jump was
fixed, at `(−0.05, 0.025)` on **RHS call 3** again: a second jump, in time rather
than in space. Both were boundary data fighting the interior.

Fix 2 above diagnosed exactly this, for the top boundary, and called the inflow
case **"inherent to the no-strip choice"**. It is not inherent. Three measured
disagreements, all now closed:

### (i) The inflow plane carried the bare free stream down onto the wall

No upstream strip means the inflow plane **is** the leading edge. The starting
field took `s_wall = -1` on the `x = 0` column, forcing the free-stream branch,
and `user_bc.jl` clamped the same column to the free stream — while `"wall"`
clamped `(0,0)` to `u = v = 0`, `T = 293 K`. So along `x = 0`:

| node | datum | |
|---|---|---|
| `y = 0` | `u = 0`, `T = 293 K` | Dirichlet (`"wall"`) |
| `y = 5.18e-5` | `u = 1725.6 m/s`, `T = 125 K` | Dirichlet (`"inflow"`) |

**1726 m/s and a 168 K inversion between two clamped nodes.** That is fix 2's
"446 m/s shear across 2.58e-5 m held open by a Dirichlet condition" at 3.9× the
velocity — and `T` fell *away* from a hot wall, which no boundary layer does.

**Fixed:** the inflow plane carries the same laminar profile the interior does,
at `s = 0`, where `δ = δ_floor`. `ramp_profile_at(0, δ, …)` returns `su = 0` and
`T = T_w` *exactly*, so the inlet datum at the wall **is** the no-slip isothermal
wall; at `y ≥ δ_floor` it returns the free stream exactly, so it agrees with
`"top"` and the interior. One function, `ramp_inlet_state()` in `initialize.jl`,
is read by both the boundary condition and the starting field, so they cannot
drift apart again. Measured on the coarse grid: the velocity jump at the first LGL
node above the wall falls **1725.6 → 143.0 m/s, 12.1×**, and `T` now rises off
the 293 K wall toward `T_aw = 1374 K` instead of dropping to 125 K.

This is what the paper's 1 mm strip was for, done without the strip — and without
the strip's own cost, the worst cell on the grid.

### (ii) The whole wall line started at the free stream

Worse, and not previously noticed: the starting field tested `n_wall <= 0.0` for
its free-stream branch, and `n_wall == 0` **is the wall**. So every node on the
plate and the ramp began at 1725.6 m/s and 125 K and was clamped to 0 m/s and
293 K on the first RHS evaluation — an impulsive start along the *entire* wall,
not just at the leading edge. The test is now strict, so `n_wall == 0` takes the
profile and the starting field satisfies the wall condition identically at `t = 0`.

### (iii) `δ_floor` was hard-coded to one mesh's element height

`δfloor = 6.0e-4`, commented "4 element heights (0.06/401)" — true of
`ramp15_uniform.msh` and of no other grid. On the graded `ramp15.msh` it is 13
element heights; on anything coarser it is a *fraction* of one, which is the thing
the floor exists to prevent, and nothing would have said so.

It now comes from **`mesh.Δelem_s`** — `MPI.Allreduce(minimum(Δelem), MIN)`, the
globally smallest element, the same quantity the CFL report prints — so every rank
gets the same floor. **`mesh.nelem` would not do: it is rank-local**, and on 64
ranks each rank would pick a different boundary-layer thickness. (That is not
hypothetical; it is the bug the jet's lip smoothing hit first.) On
`ramp15_uniform.msh` it evaluates to `5.985e-4`, i.e. the `6.0e-4` it replaces, so
the production grid is unchanged to three digits.

---

## The corner shock, in the starting field

The `C_max = 0.1` run above got further and failed differently, and the failure
named its own cause. First repair at `(0.11635148, 0.00648136)` on **RHS call 287
(step 57)** — convert that to height above the wall and it is **2.1000 mm above the
ramp surface** at `s = 117 mm`, where `δ = 2.2835 mm`: inside the element holding
the boundary-layer edge, 16 mm along the ramp.

I checked the profile for a slope kink at `n = δ` and **there is none** (`su → 1`
with `d(su)/dn → 0`, continuous). The starting field was clean there. What was
missing was the **shock**.

The IC carried the undisturbed free stream everywhere outside the layer — including
over the ramp, where a *horizontal* stream is pointed into a wall inclined at 15°.
Measured wall-normal velocity in the outer flow at `(0.170, 0.020)`:

```
OLD  -446.6 m/s      straight into the wall
NEW     +0.0 m/s
```

That is the same 446 m/s magnitude as the fix-2 defect at the top boundary, except
it filled the whole outer region of block B. There is no oblique shock in that
field and the geometry requires one, so the solution was not even approximately a
solution on block B at `t = 0`.

### What the repair then did, and why it is not the villain

```
momentum-scaled 1127622 | ρ-floor 0 | energy-RAISED 0 | injected: mass 0.0, energy 0.0
```

Exactly conserving — **unlike** the astro jet, where `energy-RAISED` dominated. But
the repair fixes `p < p_min` by *scaling momentum at fixed* `ρE`, which converts
kinetic energy into heat. By step 280 it had run 1 127 622 node-visits = **2.60× the
whole domain** (433 341 nodes), engagement rate growing 29.7 → 168 → 805 per RHS
call. The result:

| step | 100 | 200 | 300 | 400 | 500 |
|---|---|---|---|---|---|
| T from `max c` | 567 K | 2316 K | 4038 K | 5120 K | **7882 K** |
| `max ν` (m²/s) | 0.099 | 0.115 | 0.305 | 0.636 | 0.536 |
| viscous CFL | 0.147 | 0.171 | **0.455** | **0.948** | **0.799** |

`T_aw = 1374 K` is the ceiling; step 200 already doubles it. That heat feeds
straight back into the DynSGS cap through `w_max = |u| + √(γT)`, so `ν` climbs, the
viscous CFL passes the ~0.4 an explicit 2D step carries, and it dies at step 517 —
**with no repair at all after step 280**, because `p_min = 7.6e-4 Pa` is absolute
and nothing trips an absolute floor once the field is at thousands of kelvin. The
field goes *valid* and wrong.

### The fix

`initialize.jl` now solves the **weak oblique-shock relation for the deck's own
`RAMP_MACH` and ramp angle** and paints it into the IC:

| | |
|---|---|
| `β` | **21.055°** (ramp 15°, Mach angle 7.46°) |
| `M₂` | 4.651 |
| `p₂/p₁` | 8.762 → 6658.9 Pa |
| `ρ₂/ρ₁` | 3.629 |
| `T₂` | **301.8 K** (comfortably under `T_aw`) |

Two rules, and the second is the one that matters:

* **outside the layer** (`n ≥ δ`) the node takes the free stream above the shock
  line and the post-shock state below it, blended over `2·mesh.Δelem_s` normal to
  the shock — the astro jet's nozzle-lip rule, because a discontinuity inside an
  LGL element is a Gibbs oscillation, not a shock;
* **inside the layer** (`n < δ`) the profile is scaled to the state at the layer
  **edge** `(s_wall, δ)`, not at the node.

The second rule exists because the shock leaves the corner only **6.06° above the
ramp surface**, so for the first ~22 mm of ramp it sits *inside* the boundary layer:

| `s−L` (mm) | 2 | 5 | 10 | 20 | 30 | 50 | 96 |
|---|---|---|---|---|---|---|---|
| shock `n` (mm) | 0.21 | 0.53 | 1.06 | 2.12 | 3.18 | 5.30 | 10.18 |
| `δ` (mm) | 2.18 | 2.20 | 2.23 | 2.31 | 2.37 | 2.51 | 2.79 |
| | *in* | *in* | *in* | *in* | out | out | out |

and that region is the viscous interaction, the separation bubble and the
separation/reattachment shocks this paper is **about** — not an inviscid oblique
shock. Painting one there would be inventing the answer. So the layer keeps its
profile and only its edge state follows the shock.

**Verified**, with Julia 1.11.9: upstream of the corner and above the shock the
outer state is the free stream *bit for bit* (`===`, not a blend that rounds to
it — the `top` condition prescribes exactly that); well below the shock `θ = α` to
1e-12 and `p = p₂` to 1e-12; `φ` is monotone along the shock normal and reaches 0
and 1 exactly at ±2 mm; `ramp_edge_point` inverts the deck's own `(s,n)` map to
0 (so the layer-edge and node states coincide at `n = δ` and the field is
continuous across the edge); the shock leaves through the **outflow**, reaching
`y = 0.06` above the contour at `x = 0.2559 m` against `x_end = 0.1966 m`, and
`initialize.jl` warns if a future grid changes that; and with `φ = 0` the three
assembled lines reduce *exactly* to the previous `θ = α(1−su)`, `u = su·u_∞ cos θ`,
`p = p_∞`, so every earlier invariant (inlet datum, wall, top) still holds.

### `:dsgs_Cmin`, and why the startup hold is the wrong way round

`SGS.jl:1500` takes `μ = max(μ_fl, min(μ_cap, μ_res))` with
`μ_fl = C_min·h·ρ_max·w_max`, so a floor applies **even when the residual sensor
sees nothing**. That is the gap this case falls into: the sensor is seeded from the
IC and needs a developed gradient, while a Mach-7.7 stream over a cold wall has its
most violent steps *first*. `:dsgs_Cmin => 0.01` (a tenth of `C_max`) costs a
viscous CFL of about 0.002 — negligible against 0.4, but not zero on step one.

The startup hold is **not** the instrument: `rhs.jl:220` holds the coefficient **at
zero** for its first steps. Turning it up would integrate exactly the steps that
need dissipation with none at all. `:dsgs_hold_steps` stays `0`.

A time ramp on the inflow is also not the instrument, which is worth recording
because it is the obvious thing to reach for after the jet. The starting field
already equals the inflow datum on `x = 0` exactly (verified), so the inflow was
never the discontinuity — the IC lacking a shock was, and no boundary condition can
ramp that away.

---

## The `C_max` correction, and what it does to `Δt`

The `Δt` block derives everything from `ν_cap = C_max·Δ_elem·(|u|+c)` and
concludes that the implied diffusion number is `5.8·C_max` times the advective
CFL — which is why `:dsgs_Cmax` was lowered to `0.1`.

`_dsgs_2d_energy!` (`SGS.jl`) caps on

```
h = Δelem[ie]/ngl          μ_cap = C_max · h · ρ_max|K · w_max|K
```

so `Δ_elem` **is** already divided by the polynomial count, and `h/Δx_min = 1.1583`
on this grid. That part of the correction stands.

**The rest of it was wrong, and a run proved it.** The claim was that the cap is
dynamic so `ρ` cancels, giving a kinematic cap `C_max·(Δelem/5)·(|u|+c)` and an
implied diffusion number of `1.1583·C_max`. Two factors were dropped, and both are
large precisely because this case has a **cold wall under a hypersonic stream**:

1. `w_max = |u| + √(γT)`, and `T` in that kernel is the cv = 1 **scaled** internal
   energy `p/((γ−1)ρ)`. So `√(γT) = c/√(γ−1) = 1.581·c`, not `c`. → **1.81×**
2. `μ_cap` is keyed to `ρ_max` over the element, but the `ν = μ/ρ` the explicit
   integrator actually feels acts where `ρ` is **smallest**. `ρ` does not cancel; it
   amplifies by `ρ_max/ρ`, which the wall's 125 K → 1374 K swing makes ≈ 3.5. → **3.54×**

Product **6.39×**, so the real ratio is `1.1583·C_max·6.39 = 7.4·C_max` — close to the
`5.8·C_max` the original `Δt` block asserted, and nowhere near `1.1583·C_max`.

**Measured, coarse grid, `Δt = 4e-9`, `C_max = 0.5`** (the run that found this):

```
Advective CFL 0.157   max|u| = 2.034e+03 m/s
Viscous   CFL 0.582   max ν  = 3.902e-01 m²/s      <- over the ~0.4 explicit 2D limit
max c = 1.330e+03 m/s at step 500  ->  T = 4401 K   (T_aw = 1374 K)
died at step 597
```

| `C_max` | viscous CFL (coarse, `Δt=4e-9`) | |
|---|---|---|
| `0.1` | `0.116` | the value this deck started with |
| `0.2` | `0.233` | |
| `0.5` | `0.582` | **unstable — measured** |

So `C_max = 0.1` is **restored as the default**, and Nazarov's parameter-free `0.5`
is not available on a cold-wall hypersonic case with an explicit integrator at this
`Δt`. `JEXPRESSO_RAMP_CMAX` overrides it. The uniform grid's `Δt/Δx²` is within 0.5 %
of the coarse grid's, so the same `C_max` should land at a similar viscous CFL there
— inferred, not measured.

The `Δt` ladder ("5.0e-9 died at step 3 and 1.0e-9 ran 304 steps") was still taken
against a starting field that was illegal at the inflow plane, so a death at step 3
at CFL 0.19 was that datum, not a Courant violation. That part has to be
re-measured, now against `C_max = 0.1`.

---

## The coarse diagnostic grid

`JEXPRESSO_RAMP_MESH` selects it, and `Δt` moves **with** it:

| grid | elements | `dy` | LGL gap | `Δt` | adv. CFL | visc. CFL (`C_max=0.1`) | steps to `2e-3` |
|---|---|---|---|---|---|---|---|
| `coarse` 135×200 **(default)** | 27 000 | `3.00e-4` | `5.18e-5` | `4e-9` | 0.157 ᵐ | **0.116** ᵐ | 500 000 |
| `uniform` 269×401 | 107 869 | `1.496e-4` | `2.584e-5` | `1e-9` | 0.076 | ≈ 0.12 (inferred) | 2 000 000 |

ᵐ measured at step 400 of a live run, not estimated. The earlier `diff. no.`
column in this table came from the superseded identity and was 6.4× too small; see
the `C_max` section.

4× fewer elements **and** 4× fewer steps — **16× cheaper per unit physical time**,
which is what makes this case something one can iterate on. Both grids are
unstretched (the stretching is what this fork exists to avoid), and they sit at the
same operating point, so only the resolution differs.

```
python3 ../rampCaoEtAl2021/generate_mesh.py \
        --nx-plate 69 --nx-ramp 66 --ny 200 --py 1.0 -o ramp15_coarse.msh
```

**What the coarse grid costs:** `δ_floor` is 4 element heights = `1.2e-3 m`
against `δ_ref = 1.38e-3 m` at separation, so the boundary layer is
floor-dominated over the whole plate. **It is a stability test, not a prediction
of the separation bubble.** `initialize.jl` prints the `floor/ref` ratio every run
and warns if the floor exceeds `δ_ref`. Go to `uniform` once it survives.

### Other knobs

```
JEXPRESSO_RAMP_MESH  coarse (default) | uniform
JEXPRESSO_RAMP_STEPS run this many TIME STEPS, converted with the selected mesh's
                     Δt; wins over _TEND. The one to use for a diagnostic run.
JEXPRESSO_RAMP_DT    overrides the per-mesh Δt
JEXPRESSO_RAMP_TEND  final time (default 2e-3, the paper's)
JEXPRESSO_RAMP_CMAX  DynSGS cap (default 0.1; 0.5 measured unstable -- see above)
JEXPRESSO_RAMP_CMIN  DynSGS background floor (default 0.01 -- see above; this is
                     the knob the startup hold is NOT)
JEXPRESSO_RAMP_HOLD  :dsgs_hold_steps (default 0 — ffs_step measures the hold as
                     fatal on an impulsively started wall case)
```

**Why `_STEPS` exists and `_TEND` is not enough.** The table above is the reason:
the two grids run at `Δt` 4e-9 and 1e-9, so the *same* `_TEND` is four times the
work on the fine grid and, worse, a *different* number of steps — which is the
quantity a diagnostic run is actually measured in. Every failure of this case so
far has been inside the first few hundred steps — the top-boundary shear above
put the first repair on **step 36** (RHS call 180, § above) and the upstream strip
killed the case on **step 304** (`user_bc.jl`) — so `_STEPS=5000` is the same test
on either grid, while `_TEND=2e-5` is 5 000 steps on one and 20 000 on the other.
`_STEPS` is converted inside the deck, where `Δt` is already known, so the `Δt`
table lives in exactly one place.

### Submitting

`auxiliary/wulver/submit_ramp.sh` carries the four combinations worth running as
one word, because mesh and run length are the pair that must move together:

```
sbatch --time=00:30:00 auxiliary/wulver/submit_ramp.sh                      # probe
sbatch --export=ALL,RAMP_STAGE=coarse  auxiliary/wulver/submit_ramp.sh
sbatch --export=ALL,RAMP_STAGE=probeU  auxiliary/wulver/submit_ramp.sh
sbatch --export=ALL,RAMP_STAGE=uniform auxiliary/wulver/submit_ramp.sh
```

| `RAMP_STAGE` | mesh | `Δt` | steps |
|---|---|---|---|
| `probe` **(default)** | `coarse` | `4e-9` | 5 000 |
| `coarse` | `coarse` | `4e-9` | 500 000 |
| `probeU` | `uniform` | `1e-9` | 5 000 |
| `uniform` | `uniform` | `1e-9` | 2 000 000 |

`RAMP_CMAX`, `RAMP_HOLD`, `RAMP_DT` and `NRANKS` are optional and otherwise left to
the deck; an unknown stage exits 1 before submitting, and so does a missing `.msh`,
which prints the `generate_mesh.py` line for the mesh the stage selected (both
sets of arguments were checked to reproduce the committed meshes byte for byte).
The variables are `export`ed before `mpirun` because the deck reads them at include
time *inside each rank*; that is enough under MPICH's Hydra, which forwards the
environment, but **not** under OpenMPI, which needs `-x VAR` — noted in the script.

### Reading the next run

The output cadence is now built **from `Δt`**, so "every 100 steps" stays every 100
steps when the mesh changes; hard-coded times would have become every 25 steps on
the coarse grid.

* **`GLOBAL first repair at (x, y) … on RHS call N`.** `N ≤ 5` is the *first time
  step*: a boundary datum, not propagation. `(0, 0)` or the wall line means an
  inlet/wall datum is still inconsistent. A repair that has moved to the
  separation shock or the reattachment shock is physics, and the fixes above have
  done their job.
* **`injected energy`** against the domain's own energy. Much larger means the
  repair wrote the answer, not a correction to it.
* **`Viscous CFL` / `max ν`** against `C_max·(Δelem/5)·(|u|+c)`. Equal means the
  cap binds and `C_max` is the lever; below it means `:dsgs_CR` binds and raising
  `C_max` does nothing. That line is already MPI-reduced and printed by rank 0, so
  it needs no debug flag — and `JEXPRESSO_DSGS_DEBUG` is **not** worth setting on a
  many-rank run, because its `@printf` in `SGS.jl` has no rank guard and prints 64
  interleaved streams of rank-local numbers.
* `:dsgs_norms => "domain"` does two `Allreduce` per RHS call, so **one `Inf`
  anywhere becomes a `NaN` in `ν` on every element of every rank in one step**.
  When the abort says 100 % of the field is non-finite, that is this mechanism: the
  failure was local and the reduction globalized it. The first-repair coordinate is
  the locator, not the field.

### Verified, and not

Checked with Julia 1.11.9: all six `user_*.jl`/`initialize.jl` parse and
**execute**; the deck returns the coarse mesh paired with `Δt = 4e-9`, `C_max = 0.5`,
`hold = 0`, and a cadence whose first frames are at steps 0/100/200/300;
`JEXPRESSO_RAMP_MESH=uniform` moves `Δt` to `1e-9` and an unknown name errors;
`ramp_inlet_state` errors before `initialize` fills it; the inlet datum is
`u = 0, ρE = ρ·c_v·T_w` at `y = 0` (identical to the wall condition) and exactly
the free stream at `y ≥ δ_floor`, with `p = p_∞` at all 501 heights tested and
`u(y)` monotone; the starting field equals the inlet datum at every height on
`x = 0` and satisfies the wall condition at a wall node; the largest `ρu` step
between `x = 0` and the first interior column is `0.009` against the free stream's
`36.6`; and the four boundary tags do what they say.

**Not** verified: no time integration. The ~100-package dependency set is not
installable in the environment this was prepared in, so nothing exercised `rhs!`,
the DSGS kernel or the positivity repair on this case. The coarse mesh was
validated structurally (all nodes used, all quads positively oriented, extents,
the five physical names including `"domain"`, boundary counts scaling exactly) and
comes from the same generator as the two shipped meshes with only the resolution
constants changed — but it has not been read by GridapGmsh here.
