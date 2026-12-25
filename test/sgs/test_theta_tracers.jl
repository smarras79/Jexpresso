# Run in a fresh process with julia --project=. test/sgs/test_theta_tracers.jl
using Test
import Jexpresso as JE

const deck = joinpath(@__DIR__, "..", "CI-runs", "CompEuler", "thetaTracers")
Base.include(JE, joinpath(deck, "user_inputs.jl"))
Base.include(JE, joinpath(deck, "user_primitives.jl"))

function check_diffusion(model, ρ)
    inputs = JE.user_inputs()
    p = inputs[:nop]
    n = p + 1
    cpu = JE.CPU()
    quad = JE.basis_structs_ξ_ω!(JE.LGL(), p, cpu)
    x = quad.ξ
    basis = JE.build_Interpolation_basis!(JE.LagrangeBasis(), x, x, Float64, cpu)
    sgs = JE.allocate_SGS(n^2, Float64, cpu, JE.PhysicalConst{Float64}(), model)
    sgs.Sc_t = 0.9
    conn = reshape(collect(1:n^2), 1, n, n, 1)
    u = zeros(n^2, 6)
    for j in 1:n, i in 1:n
        u[conn[1,i,j,1],:] .= (ρ, ρ*x[i], -ρ*x[j], ρ*(300+x[i]), 1+x[i], 1+x[i])
    end
    a, b = ones(1,n,n), zeros(1,n,n)
    coeff = inputs[:μ]
    rhs = zeros(1,n,n,6)
    inputs[:entropy_variables] = false
    inputs[:visc_model] = model
    mesh = (; nelem=1, ngl=n, nop=p, connijk=conn, Δelem_filter=[2.0], Δeffective_l=10.0)
    metrics = (; Je=a, dξdx=a, dξdy=b, dηdx=b, dηdy=a)
    params = (; inputs, mesh, metrics, basis, quad.ω, sgs, mp=(Tabs=zeros(1), qn=nothing, qsatt=nothing),
              uaux=u, uprimitive=zeros(n,n,6), neqs=6, visc_coeff=coeff, rhs_el=zero(rhs),
              rhs_diff_el=rhs, rhs_diffξ_el=zero(rhs), rhs_diffη_el=zero(rhs),
              QT=JE.Inexact(), VT=model, AD=JE.ContGal(), SOL_VARS_TYPE=JE.TOTAL())
    JE.viscous_rhs_el!(vec(u), params, conn, zero(u), JE.NSD_2D())

    # Testing the weak flux with x on [-1,1]² gives -4 times the diffusivity.
    flux(q) = -sum(x[i]*rhs[1,i,j,q] for i in 1:n, j in 1:n)/(4*coeff[q])
    μ = first(sgs.μ_turb)
    # For (u,v) = (x,-y) the filter length is the local side length divided by p.
    rate = model isa JE.SMAG ? 2*sgs.C_s2 : sgs.C_vrem/sqrt(2)
    @test μ ≈ ρ*rate*(2/p)^2
    @test flux(4) ≈ μ/sgs.Pr_t
    for q in (5, 6)
        @test flux(q) ≈ sgs.κ_mol + μ/(ρ*sgs.Sc_t)
        weighted = JE.SGS_diffusion(coeff, q, ρ, 1, sgs, true, JE.NSD_2D())
        @test weighted ≈ ρ*flux(q)*coeff[q]
    end
    return μ/ρ
end

@testset "2D SGS heat and unweighted tracers" begin
    for model in (JE.SMAG(), JE.VREM())
        @test check_diffusion(model, 0.5) ≈ check_diffusion(model, 2.0)
    end
end
