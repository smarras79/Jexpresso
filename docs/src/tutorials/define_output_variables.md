# Define output variables

An Euler case can evolve four conserved variables and write five
diagnostic fields. The output names and the order of the values returned
by the case must match.

## Declare the fields

In `problems/CompEuler/Hello/initialize.jl`, pass the output names to
`define_q`. This example uses the same vertical velocity label as
`CompEuler/theta`.

```julia
qvars = ["ρ", "ρu", "ρv", "ρθ"]
qoutvars = ["ρ", "u", "w", "θ", "p"]
q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat,
             inputs[:backend]; neqs=length(qvars), qoutvars=qoutvars)
```

## Convert the state at one node

Implement `user_uout!` in `user_primitives.jl`. For a total-state run,
the first four inputs are density, the two momenta and density times
potential temperature. Fill every requested output slot.

```julia
function user_uout!(ip, ::TOTAL, uout, u, qe; kwargs...)
    ρ = u[1]
    θ = u[4] / ρ
    uout[1] = ρ
    uout[2] = u[2] / ρ
    uout[3] = u[3] / ρ
    uout[4] = θ
    uout[5] = perfectGasLaw_ρθtoP(PhysicalConst{Float64}(); ρ=ρ, θ=θ)
end
```

For a perturbation case, implement the `::PERT` method and reconstruct
the total state with `qe` before computing pressure. Match the case's
choice of total or perturbation output. Verify the names and values
in the first output frame. When changing a field used by an AMR restart,
also check the case's reconstruction of the conserved state in the
[restart instructions](../../amr_setup.md).
