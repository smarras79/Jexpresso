---
title: "Discretization of the Poisson and parametric heat benchmarks, and the Jexpresso functions behind each step"
subtitle: "Branch `claude/project-thread-ovzcn4`, the commit after `e573ba73`, 22 December 2026. 2D only."
---

# Summary

- Both benchmarks take the mesh, the LGL nodes and weights, the Lagrange basis, the metric terms, the mass matrix, the element stiffness matrices and their assembly from the existing Jexpresso infrastructure. None of these is rebuilt.
- New code is limited to what Jexpresso did not have: static condensation, the backward Euler loop with a reused matrix, the sine and Chebyshev solvers, and the benchmark drivers.
- A check of the code against the rule "never recode what Jexpresso already has" found three repeats in my code. All three are replaced: the interpolation to the error points, the Chebyshev nodes, and the mass term of the heat matrix. Section 8 gives the details.
- Two points touched timed code and were decided by Simone Marras on 22 December 2026: the mass term reads the diagonal of the Jexpresso mass matrix, and the Chebyshev transform stays on FFTW.

File paths are relative to the repository root. Line numbers refer to commit `25407a18` and may be off by a few lines later.

# 1. The two problems

Both are posed on $\Omega=(0,1)^2$ with $u=0$ on $\partial\Omega$.

**Problem 1, steady Poisson** (`problems/Elliptic/staticCondensation2d`):

$$-\nabla^2 u = 2\pi^2\sin(\pi x)\sin(\pi y), \qquad u_{\text{exact}}=\sin(\pi x)\sin(\pi y).$$

**Problem 2, parametric heat equation** (`problems/Parabolic/heatParametric2d`):

$$u_t = \nabla\cdot\big(\alpha(\mathbf{x};\boldsymbol\mu)\nabla u\big) + q, \qquad u(\mathbf{x},0)=0,\quad q=1,$$

with three conductivities $\alpha$: uniform ($\alpha=1$), smooth (15 parameters), and blocks (16 parameters, piecewise constant on a $4\times4$ partition). The parameters, their ranges and the sampling are described in the results document.

# 2. Spectral element discretization

## 2.1 Weak form and basis

Find $u_h\in V_h\subset H^1_0(\Omega)$ such that, for all $v_h \in V_h$,

$$\int_\Omega \alpha\,\nabla u_h\cdot\nabla v_h\,d\Omega = \int_\Omega f\,v_h\,d\Omega \quad\text{(Problem 1, } \alpha=1\text{)},$$

$$\int_\Omega \partial_t u_h\,v_h\,d\Omega+\int_\Omega \alpha\,\nabla u_h\cdot\nabla v_h\,d\Omega = \int_\Omega q\,v_h\,d\Omega \quad\text{(Problem 2)}.$$

The mesh has $16\times16$ quadrilaterals. On each element $u_h$ is a tensor product of Lagrange polynomials of order $p$ through the Legendre-Gauss-Lobatto (LGL) points,

$$u_h(\xi,\eta)=\sum_{i,j=0}^{p}u_{ij}\,\psi_i(\xi)\,\psi_j(\eta).$$

Integrals use the LGL rule on the same points (inexact integration, $Q=N=p$). The mass matrix is then diagonal:

$$M^e_{IJ}=\delta_{IJ}\,\omega_k\omega_l\,J^e_{kl}, \qquad
K^e_{IJ}(\alpha)=\sum_{k,l}\omega_k\omega_l\,J^e_{kl}\,\alpha^e_{kl}\,\nabla\Psi_I\cdot\nabla\Psi_J\big|_{kl},$$

with $\nabla\Psi=(\partial_\xi\Psi\,\xi_x+\partial_\eta\Psi\,\eta_x,\ \partial_\xi\Psi\,\xi_y+\partial_\eta\Psi\,\eta_y)$. The conductivity is given per element and quadrature point, so it may jump across element edges.

## 2.2 Jexpresso functions used for the spectral element setup

Everything in this table exists in Jexpresso and is called, not rebuilt. It runs in `sem_setup` (`src/kernel/infrastructure/sem_setup.jl:132`) before either benchmark starts.

| Step | Jexpresso function | File |
|---|---|---|
| Read the GMSH mesh, connectivity `connijk`, coordinates, boundary edges | `mod_mesh_mesh_driver` | `src/kernel/mesh/mesh.jl:6379` |
| LGL nodes $\xi$ and weights $\omega$ | `basis_structs_ξ_ω!` → `LegendreGaussLobattoNodesAndWeights!` | `src/kernel/bases/basis_structs.jl:115, 387` |
| Lagrange basis $\psi$ and derivative $d\psi$ at the quadrature points | `build_Interpolation_basis!` → `LagrangeInterpolatingPolynomials_classic` | `src/kernel/bases/basis_structs.jl:187, 596` |
| Metric terms $\xi_x,\xi_y,\eta_x,\eta_y$ and Jacobian $J^e$ | `build_metric_terms!` (2D, `COVAR`) | `src/kernel/mesh/metric_terms.jl:233` |
| Element mass matrices `sem.matrix.Me` | `build_mass_matrix!` (2D, `Inexact`), called by `matrix_wrapper` | `src/kernel/infrastructure/element_matrices.jl:139, 1399` |
| Global diagonal mass matrix `sem.matrix.M` | `DSS_mass!` (2D, `Inexact`) | `src/kernel/infrastructure/element_matrices.jl:686` |
| Element stiffness matrices $K^e(\alpha)$ | `build_laplace_matrix` (2D) | `src/kernel/infrastructure/element_matrices.jl:379` |
| Assembly (direct stiffness summation) into a sparse matrix | `DSS_laplace_sparse` | `src/kernel/infrastructure/element_matrices.jl:798` |
| Node sets: wall nodes $\Gamma$, element-edge nodes $\partial O$, element-interior nodes $I_o$, free nodes $O$ | element-learning block of `sem_setup`, with `unroll_positive_unique` | `src/kernel/infrastructure/sem_setup.jl:551-572` |
| Dirichlet values and reference solve of Problem 1 | `apply_boundary_conditions_lin_solve!`, then `sem.matrix.L \ RHS` | `src/kernel/boundaryconditions/BCs.jl:203` |
| Output of fields | `write_output` | `src/io/write_output.jl` |

Two existing functions were modified, not duplicated:

- `build_laplace_matrix` (2D) has a new optional keyword `α`, the conductivity per element and quadrature point. Without it the result is identical to before, bit for bit (checked).
- `sem_setup` builds the node sets also when `:lstatic_condensation` or `:lparametric_parabolic` is set.

## 2.3 Problem 1: full and condensed solves

File `src/kernel/solvers/static_condensation.jl`, driver `static_condensation_linsolve!` (line 500).

**Full.** The assembled system restricted to the free nodes $O$:

$$A_{OO}\,u_O = b_O - A_{O\Gamma}\,g_\Gamma, \qquad A = \mathrm{DSS}(K^e),\quad b = M f.$$

- `sc_element_matrices` (127): calls `build_laplace_matrix`; the load vector is `sem.matrix.M .* f`, with $f$ from the case's `user_source!`.
- `sc_full_solve` (196): calls `DSS_laplace_sparse`, restricts to `mesh.O`.

**Condensed.** In each element the nodes are split into edge nodes $b$ and interior nodes $o$:

$$\begin{pmatrix}A_{bb}&A_{bo}\\A_{ob}&A_{oo}\end{pmatrix}\begin{pmatrix}u_b\\u_o\end{pmatrix}=\begin{pmatrix}f_b\\f_o\end{pmatrix},\qquad
S^e=A_{bb}-A_{bo}A_{oo}^{-1}A_{ob},\qquad \hat f_b=f_b-A_{bo}A_{oo}^{-1}f_o .$$

The element Schur complements are assembled on the skeleton (all element-edge nodes), the skeleton system is solved, and the interiors follow from $u_o=A_{oo}^{-1}(f_o-A_{ob}u_b)$.

| Step | Function | New or existing |
|---|---|---|
| Element matrices | `build_laplace_matrix` | existing |
| Local numbering, edge nodes first | `sc_local_maps` (68), from `mesh.conn` and `mesh.connijk` | new |
| Blocks $A_{oo},A_{ob},A_{bb}$ of one element | `sc_local_blocks!` (239) | new |
| Assembly of $S^e$ on the skeleton | `sc_assemble_skeleton` (266) | new |
| Elimination, skeleton solve, recovery | `sc_condensed_solve` (294) | new |
| Node sets $\Gamma$, $\partial O$ | `mesh.Γ`, `mesh.∂O`, `mesh.∂τ` | existing |

`DSS_laplace_sparse` cannot assemble the skeleton matrix, because it takes full tensor-product element matrices and the global numbering. This is why `sc_assemble_skeleton` exists.

**Linear solvers**, the same for the full and the condensed system (`sc_solver_setup`, 142; `sc_solver_apply`, 172). They call libraries and contain no solver code of their own:

| Solver | Library call |
|---|---|
| Sparse Cholesky | `cholesky(Symmetric(A))` (CHOLMOD, through SparseArrays) |
| Jacobi-CG | `Krylov.cg` with the diagonal as preconditioner |
| AMG-CG | `Krylov.cg` with `AlgebraicMultigrid.smoothed_aggregation`, V-cycle |

CG stops at a relative residual of $10^{-12}$.

## 2.4 Problem 2: backward Euler, full and condensed

File `src/kernel/solvers/parametric_parabolic.jl`, driver `parametric_parabolic_solve!` (line 471).

Backward Euler gives, at every step,

$$\Big(\tfrac{1}{\Delta t}M+K(\boldsymbol\mu)\Big)u^{n+1}=M\Big(\tfrac{1}{\Delta t}u^n+q^{n+1}\Big).$$

The matrix depends on $\boldsymbol\mu$ and $\Delta t$ only. Each method is therefore split into a **setup**, done once, and a **step**, repeated.

| Step | Function | New or existing |
|---|---|---|
| $\alpha$ at the quadrature points of every element | `pp_diffusivity` (59), from the case's `user_pp_diffusivity` and `mesh.coords`, `mesh.connijk` | new |
| $K^e(\alpha)$ | `build_laplace_matrix(...; α)` in `pp_element_matrices` (75) | existing |
| $+\,M^e/\Delta t$ on the diagonal | `_pp_add_mass!` (84): reads the diagonal of `sem.matrix.Me`, built by `build_mass_matrix!` | existing matrix (switched, Section 8) |
| Full: assembly and restriction to free nodes | `DSS_laplace_sparse`, `mesh.O`, in `pp_full_setup` (95) | existing |
| Full and condensed: factorization or preconditioner | `sc_solver_setup` | shared with Problem 1 |
| Condensed setup: $A_{oo}^{-1}$, $A_{oo}^{-1}A_{ob}$, skeleton matrix | `_pp_condensed_setup` (128), with `sc_local_maps`, `sc_local_blocks!`, `sc_assemble_skeleton` | shared with Problem 1 |
| Condensed step: $\hat f_b$, skeleton solve, interiors | `_pp_condensed_step!` (155), with `sc_solver_apply` | new |
| Right-hand side $M(u^n/\Delta t+q)$ | `sem.matrix.M` in `pp_march` (446) | existing matrix |
| Time loop | `pp_march` (446) | new, see Section 8 |

`static_condensation.jl` was reorganized so that both problems share one implementation of the solvers, the local blocks and the skeleton assembly. Nothing is copied between the two files.

# 3. Sine series (FFT)

Uniform grid $x_j=j/N$, $j=0,\dots,N$, with $N$ the next power of two at or above $16p$. The unknowns are the coefficients of

$$u=\sum_{j,l=1}^{N-1}c_{jl}\,\sin(j\pi x)\,\sin(l\pi y),$$

which satisfies the boundary conditions term by term. The equations are collocated at the interior grid points.

**Uniform conductivity (Problem 1, and Problem 2 with $\alpha=1$).** The sine modes are eigenfunctions, so the solve is a division in coefficient space:

$$c_{jl}=\frac{\hat r_{jl}}{\tfrac{1}{\Delta t}+\pi^2(j^2+l^2)}\qquad(\tfrac{1}{\Delta t}=0\ \text{for Problem 1}).$$

**Varying conductivity.** $\nabla\cdot(\alpha\nabla u)$ is evaluated pseudo-spectrally: $u_x$ is a cosine series in $x$ and a sine series in $y$ (and the reverse for $u_y$); both are transformed to the grid, multiplied by $\alpha$, transformed back and differentiated in coefficient space. The system is solved by CG in coefficient space, preconditioned with the division above for the geometric mean of $\alpha$.

| Step | Function | Source |
|---|---|---|
| Sine transform (RODFT00) and cosine transform (REDFT00) | `fft_real_plan` (`fft_laplace.jl:220`) → `FFTW.plan_r2r!` | FFTW library, new dependency |
| Problem 1 solve | `fft_dirichlet_setup` (226), `fft_dirichlet_solve` (234) | new |
| Problem 2 setup and step | `pp_fft_setup` (198), `pp_sine_operator!` (231), `pp_fft_step!` (249) | new |

Before today these solvers used Jexpresso's own radix-2 FFT (`Radix2FFT`, `Forward2DFFT` in `src/kernel/infrastructure/Kopriva_functions.jl`). They were switched to FFTW on request. The Jexpresso routines are untouched and still used elsewhere.

# 4. Chebyshev tau

Chebyshev-Gauss-Lobatto grid $x_j=\tfrac12(1+\cos(j\pi/N))$. The unknowns are Chebyshev coefficients, $u=\sum_{k,m=0}^{N}a_{km}T_k(2x-1)T_m(2y-1)$. The tau method enforces the equation for the modes $0,\dots,N-2$ in each direction and uses the two highest modes to satisfy $u=0$ on the walls (Haidvogel and Zang, 1979). With the one-dimensional second-derivative operator $T=P\Lambda P^{-1}$ on the reduced modes, the constant-coefficient problem is diagonal in the eigenbasis:

$$\Big(\tfrac{1}{\Delta t}-4(\lambda_i+\lambda_j)\Big)\tilde a_{ij}=\tilde r_{ij}.$$

For varying $\alpha$, the flux $\alpha\nabla u$ is formed at the nodes and the system is solved by GMRES, preconditioned from the left with the constant-coefficient solver.

| Step | Function | Source |
|---|---|---|
| CGL nodes | `cheb_cgl_nodes` (`cheb_laplace.jl:44`) → `ChebyshevGaussLobattoNodesAndWeights!` (`basis_structs.jl:320`) | existing (switched today) |
| Transform nodes ↔ modes | `cheb_nodes_to_modes!` (157), `cheb_modes_to_nodes!` (163) → FFTW REDFT00 | FFTW, by decision (Section 8) |
| Tau operator, its eigen-decomposition | `cheb_tau_operator` (110), `cheb_fast_setup` (170), `eigen` from LinearAlgebra | new |
| Problem 1 solve | `cheb_fast_poisson_solve_nd` (183) | new |
| Problem 2 setup, operator and step | `pp_cheb_setup` (284), `pp_cheb_operator` (311), `pp_cheb_step!` (331), `Krylov.gmres` | new |
| Chebyshev collocation solver of the `:lcheb` option (not part of the benchmarks) | `cheb_second_derivative_matrix` (53) → `CGLDerivativeMatrix` (`Kopriva_functions.jl:984`) | existing |

# 5. Errors and output

- Problem 1: error against the exact solution at the nodes of each method.
- Problem 2: all methods are evaluated on one common $97\times97$ grid of points that are not nodes of any method, and compared there with the exact solution or with a reference run ($p=12$, $32\times32$ elements).
- Interpolation to the common grid for the spectral elements and Chebyshev: `pp_interpolation` (358) → `BarycentricWeights` and `PolynomialInterpolationMatrix` (`Kopriva_functions.jl:580, 675`), existing (switched today).
- Interpolation for the sine series: evaluation of the sine series at the points, new (`pp_methods`, 391).
- Fields for plots: `write_output`, existing.

# 6. What is timed

- Problem 1: assembly, condensation, preparation, setup, solve, recovery, as in the reference report.
- Problem 2: the setup (everything that depends on $\boldsymbol\mu$ and $\Delta t$) and the step.
- Not timed: the mesh and basis setup of Section 2.2, the evaluation of sources, the interpolation for the errors, and output.

# 7. New code, by file

| File | Content | Status |
|---|---|---|
| `src/kernel/solvers/static_condensation.jl` | Static condensation, solver wrappers, Problem 1 driver | existed on `sm/static-condensation-benchmark`; reorganized for sharing |
| `src/kernel/solvers/parametric_parabolic.jl` | Problem 2: setup and step of the four methods, time loop, drivers | new |
| `src/kernel/solvers/fft_laplace.jl`, `cheb_laplace.jl` | Sine and Chebyshev solvers | existed; transforms now FFTW |
| `problems/Parabolic/heatParametric2d/` | Case files and meshes | new |
| `tools/parametric_parabolic_sweep.jl`, `tools/plot_parametric_parabolic_snapshots.py` | Sweep and plot scripts | new |

# 8. Check against the rule "never recode what exists in Jexpresso"

## 8.1 Replaced

| Was | Now |
|---|---|
| Hand-written barycentric Lagrange interpolation (`pp_lagrange_row`, weights by hand) | `BarycentricWeights`, `PolynomialInterpolationMatrix` |
| Chebyshev nodes written as `cospi(j/N)` in three places | `ChebyshevGaussLobattoNodesAndWeights!` through `cheb_cgl_nodes` |
| Mass term of the heat matrix formed as $\omega_k\omega_l J^e_{kl}$ by hand | diagonal of `sem.matrix.Me` from `build_mass_matrix!` |

After the switches, all errors above $10^{-9}$ changed by less than 5 parts in $10^{9}$, and those at rounding level by less than $3\times10^{-15}$. The first two are outside the timed stages. The mass term is inside the timed setup; its cost is given below.

## 8.2 Inside timed code: options and decisions

**A. Mass term of the heat matrix** (`_pp_add_mass!`, setup stage of the full and condensed methods).

| Option | Timing effect, $p=8$, cloud machine | Note |
|---|---|---|
| 1. Read the diagonal of `sem.matrix.Me` | $+0.03$ ms on a setup of 63 to 203 ms: none | Uses the Jexpresso matrix. Valid with inexact integration, the setting of the benchmark. **Chosen and implemented.** |
| 2. Add the whole `sem.matrix.Me` | $+10$ to $11$ ms: 6% (full) to 15% (condensed) of the setup | Also correct with exact integration. The cost comes from `Me` being stored dense, $81\times81$ per element, although it is diagonal. |
| 3. Leave as it is | none | Rule not met in this place. |

A possible optimization of the existing code, outside this work: `build_mass_matrix!` could store only the diagonal when integration is inexact. That would make options 1 and 2 the same.

**B. Chebyshev transform.** Jexpresso has `FastChebyshevTransform` (`Kopriva_functions.jl:548`), built on its radix-2 FFT. The switch to FFTW was requested for the FFT; the Chebyshev solver was switched with it so that both transform methods use the same kind of library.

| Option | Timing effect | Note |
|---|---|---|
| 1. Keep FFTW for both | Chebyshev step, uniform material, $p=8$, cloud: about 1.0 ms | Consistent with the FFT solver. **Chosen.** |
| 2. Go back to `FastChebyshevTransform` | about 3.1 ms for the same step | Uses the existing routine. Needs $N$ to be a power of two. |
| 3. Optimize `FastChebyshevTransform` itself to call FFTW | as option 1 | Changes existing infrastructure used by other code. |

## 8.3 Written new because nothing usable exists

- **Backward Euler loop** (`pp_march`). Jexpresso's `time_loop!` (`src/kernel/solvers/TimeIntegrators.jl:222`) integrates a right-hand-side function with OrdinaryDiffEq. It has no path that builds one matrix, factorizes it once and reuses it at every step, which is what the benchmark measures.
- **Derivative in Chebyshev coefficient space** (in `pp_cheb_setup`). `ChebyshevDerivativeCoefficients` exists (`Kopriva_functions.jl:98`) but cannot run: it refers to variables that are not defined (`f`, `f̅_1`). Fixing it is a change to existing code and was not done.
- **Dirichlet values in Problem 2.** Problem 1 gets them from `apply_boundary_conditions_lin_solve!`. Problem 2 imposes $u=0$ by restricting to the free nodes `mesh.O` and does not read `user_bc.jl`. It is correct for this problem but would ignore a nonzero wall value.
- **Source and initial values in Problem 2** come from the new case functions `user_pp_source` and `user_pp_solution`, because they depend on the parameters $\boldsymbol\mu$, which `user_source!` and `initialize.jl` do not receive.

## 8.4 Not checked

The 3D branch of `static_condensation.jl` and the code that existed before this work in `fft_laplace.jl` and `cheb_laplace.jl` (the standalone `:lfft` and `:lcheb` options) were not reviewed against the rule, except for the Chebyshev nodes.
