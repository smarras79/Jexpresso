# julia --startup-file=no --project=. --compiled-modules=existing test/test_swe_velocity_viscosity.jl
using Test
module AVKernelTest
using LoopVectorization
struct Inexact end
struct AV end
struct NSD_2D end
struct ContGal end
# Load the production AV wrapper and kernel without initializing the solver.
source = read(joinpath(@__DIR__, "..", "src", "kernel", "operators", "rhs.jl"), String)
start = findfirst("function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,\n                          uprimitiveieq, visc_coeffieq, ω,\n                          Tabs, qn, qs,", source)
stop = findnext("\n#\n# viscous RHS 2D", source, first(start))
include_string(@__MODULE__, source[first(start):prevind(source, first(stop))], "rhs_av_kernel")
end
const K = AVKernelTest
const nodes = [-1.0, 0.0, 1.0]
const weights = [1/3, 4/3, 1/3]
const dψ = [-1.5 -0.5 0.5; 2.0 0.0 -2.0; -0.5 0.5 1.5]
const conn = reshape(collect(1:9), 1, 3, 3)
const one_metric = ones(1, 3, 3)
const zero_metric = zeros(1, 3, 3)
const ν = [0.0, 300.0, 300.0, 300.0]

function assemble(primitive, depth; weighted=true, energy=false)
    uaux = zeros(9, 4)
    uaux[:, 1] .= vec(depth)
    rx = zeros(1, 3, 3, 4); ry = similar(rx); fill!(ry, 0)
    inputs = Dict(:swe_velocity_viscosity=>weighted, :energy_equation=>energy ? "total" : "theta")
    for ieq in 1:4
        K._expansion_visc!(rx, ry, primitive, ν, weights, nothing, nothing, nothing,
            uaux, 3, dψ, one_metric, one_metric, zero_metric, zero_metric,
            one_metric, conn, inputs, nothing, 1, ieq,
            K.Inexact(), K.AV(), K.NSD_2D(), K.ContGal())
    end
    return dropdims(rx+ry; dims=1)
end

# Independent weak-form quadrature reference on a Cartesian element.
function reference(p, h; weighted=true, energy=false)
    r = zeros(3, 3, 4)
    for eq in 1:4, l in 1:3, k in 1:3
        dx = sum(dψ[a,k]*p[a,l,eq] for a in 1:3)
        dy = sum(dψ[a,l]*p[k,a,eq] for a in 1:3)
        coefficient = ν[eq] * (weighted && eq in (2,3) ? max(h[k,l],0) : 1)
        fx = coefficient*dx; fy = coefficient*dy
        if energy && eq == 4
            ux = sum(dψ[a,k]*p[a,l,2] for a in 1:3)
            uy = sum(dψ[a,l]*p[k,a,2] for a in 1:3)
            vx = sum(dψ[a,k]*p[a,l,3] for a in 1:3)
            vy = sum(dψ[a,l]*p[k,a,3] for a in 1:3)
            txx = ν[2]*(2ux - (2/3)*(ux+vy))
            tyy = ν[2]*(2vy - (2/3)*(ux+vy))
            txy = ν[2]*(uy+vx)
            fx += txx*p[k,l,2] + txy*p[k,l,3]
            fy += txy*p[k,l,2] + tyy*p[k,l,3]
        end
        for a in 1:3
            r[a,l,eq] -= dψ[a,k]*fx*weights[k]*weights[l]
            r[k,a,eq] -= dψ[a,l]*fy*weights[k]*weights[l]
        end
    end
    return r
end

@testset "Depth-weighted velocity viscosity" begin
    h = [2 + 0.25x + 0.125y for x in nodes, y in nodes]
    p = zeros(3,3,4)
    p[:,:,1] .= h .- 2
    p[:,:,2] .= 2
    p[:,:,3] .= -3
    @test maximum(abs, assemble(p,h)) < 1e-12 # varying H, constant velocity
    for (i,x) in enumerate(nodes), (j,y) in enumerate(nodes)
        p[i,j,2] = x^2 + x + 0.2y
        p[i,j,3] = y^2 - y + 0.3x
        p[i,j,4] = x + y^2
    end
    for weighted in (false,true), energy in (false,true)
        @test assemble(p,h; weighted,energy) ≈ reference(p,h; weighted,energy)
    end
    uniform = fill(7.0,3,3)
    @test assemble(p,uniform)[:,:,2:3] ≈ 7 .* assemble(p,uniform; weighted=false)[:,:,2:3]
    r = assemble(p,h)
    @test sum(p[:,:,2].*r[:,:,2]) + sum(p[:,:,3].*r[:,:,3]) < 0
    @test all(iszero, r[:,:,1]) # no continuity diffusion
    @test all(iszero, assemble(p,fill(-0.01,3,3))[:,:,2:3])
    @test all(isfinite, assemble(p,fill(1e-3,3,3)))
end
