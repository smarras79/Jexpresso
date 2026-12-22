# Create a case

Start with the [installation instructions](../getting_started.md) and
run the [thermal bubble example](running-jexpresso.md) once. Each case
lives in `problems/<equations>/<case>`. The following commands create a
new Euler case named `Hello` from the existing `theta` source files.
Run them from the Jexpresso root and choose an unused directory name.

```bash
mkdir problems/CompEuler/Hello &&
    cp problems/CompEuler/theta/*.jl problems/CompEuler/Hello/
```

## Initialize the state

Edit `problems/CompEuler/Hello/initialize.jl`. The solution layout
depends on the spatial dimension and the conserved variables. Keep the
function signatures from the corresponding files in your checkout.

### Density, momentum and potential temperature

The two-dimensional Euler initializer takes the mesh, input dictionary,
output directory and floating-point type.

```
function initialize(SD::NSD_2D, 
                    PT, 
                    mesh::St_mesh, 
                    inputs::Dict, 
                    OUTPUT_DIR::String, 
                    TFloat)
```

The number of names in `qvars` determines the equation count. Use
`qoutvars` to name diagnostic fields, which may have a different length.

```julia
    qvars    = ["ρ", "ρu", "ρv", "ρθ"]
    qoutvars = ["ρ", "u", "w", "θ", "p"]
```
Pass these names to the existing state allocator.
```
    q = define_q(SD, 
                 mesh.nelem, 
                 mesh.npoin, 
                 mesh.ngl, 
                 qvars, 
                 TFloat, 
                 inputs[:backend]; 
                 neqs=length(qvars), 
                 qoutvars=qoutvars)
```

Keep the reference atmosphere and the initial state consistent. The
thermal bubble uses perturbation variables by default. Its initializer
computes the density and pressure of both the background and the warm
bubble and fills `q.qe` and `q.qn` accordingly. To change the shape,
edit the perturbation inside the existing node loop. Retain both the
`PERT()` and `TOTAL()` branches if both modes will be used.

### Fluxes

The following equations use total variables. In the 2D compressible Euler system with gravity, the two fluxes act along the horizontal and vertical axes.

$${\bf q}=\begin{bmatrix}
\rho \\
\rho u\\
\rho v\\
\rho \theta
\end{bmatrix}\quad {\bf F}1=\begin{bmatrix}
\rho u\\
\rho u^2 + p\\
\rho u v\\
\rho u \theta
\end{bmatrix}\quad {\bf F}2=\begin{bmatrix}
\rho v\\
\rho v u\\
\rho v^2 + p\\
\rho v \theta
\end{bmatrix}\quad {\bf S}=\begin{bmatrix}
0\\
0\\
-\rho g\\
0
\end{bmatrix}\quad \mu\nabla^2{\bf q}=\mu\begin{bmatrix}
0\\
u_{xx} + u_{zz}\\
v_{xx} + v_{zz}\\
\theta_{xx} + \theta_{zz}
\end{bmatrix},$$

For the `TOTAL()` method in `user_flux.jl`, compute the two fluxes at a
single node. For `PERT()` use the template's separate method, which
reconstructs the total density and subtracts the reference pressure.

```
function user_flux!(F, 
                    G, 
                    SD::NSD_2D, 
                    q, qe,
                    mesh::St_mesh, 
                    ::CL, 
                    ::TOTAL; 
                    neqs=4, ip=1)

    PhysConst = PhysicalConst{Float64}()
    
    ρ  = q[1]
    ρu = q[2]
    ρv = q[3]
    ρθ = q[4]
    θ  = ρθ/ρ
    u  = ρu/ρ
    v  = ρv/ρ
    Pressure = perfectGasLaw_ρθtoP(PhysConst, ρ=ρ, θ=θ)
    
    F[1] = ρu
    F[2] = ρu*u .+ Pressure
    F[3] = ρv*u
    F[4] = ρθ*u

    G[1] = ρv
    G[2] = ρu*v
    G[3] = ρv*v .+ Pressure
    G[4] = ρθ*v
end
```
### Sources

Define `user_source!` in `user_source.jl`. For gravity in the total
formulation, put the vertical force in the third component and zero
the other three.

#### Sources that contain derivatives
`user_source!` is called node by node, so by itself it cannot take a spatial derivative.
If your source needs one (a gradient, a divergence, a curl), switch it on in `user_inputs.jl`:
```
:lsource             => true,
:lsource_derivatives => true,
:nsource_fields      => 2,     # how many fields you want differentiated
```
and add two functions to `user_source.jl`. The first defines, at one node, the fields to differentiate;
they can be any function of the state, the reference state and the coordinates:
```
function user_source_fields!(f, q, qe, ::CL, ::TOTAL; neqs=1, x=0.0, y=0.0, z=0.0, ip=1)
    f[1] = q[2]/q[1]    # u
    f[2] = q[3]/q[1]    # v
end
```
The second is a method of `user_source!` with extra arguments: the fields at the node and their derivatives there.
```
# 2D: f, dfdx, dfdy
function user_source!(S, q, qe, f, dfdx, dfdy, npoin, ::CL, ::TOTAL; neqs=1, kwargs...)
    S[1] = 0.0
    S[2] = 0.0
    S[3] = 0.0
    S[4] = -q[4]*(dfdx[1] + dfdy[2])    # e.g. -ρθ ∇·u
end

```

In 3D and on the spherical shell, add the derivative vector `dfdz` immediately after `dfdy`.
`f`, `dfdx`, `dfdy`, `dfdz` have length `:nsource_fields`, and the keyword arguments are the same ones the ordinary `user_source!` receives.
The derivatives are taken inside each element with the same basis and metric terms used for the flux divergence.
On the spherical shell they are the Cartesian components of the surface gradient.
As everywhere in the user functions, write to the entries directly (`f[1] = ...`) and do not create arrays or tuples inside them: these functions are called at every node of every element at every stage.

This is available in 2D, 3D and on the spherical shell, on the CPU, with inexact integration.

## Output and execution

See [output variables](define_output_variables.md) for the mapping
between the conservative state and the fields written to disk.
Check the mesh path and the output settings in `user_inputs.jl`, then
launch from the solver root.

```bash
julia --project=. -e 'using Jexpresso; Jexpresso.run_case("CompEuler", "Hello")'
```
