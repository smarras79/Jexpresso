# Standalone check of build_gradient_el!, the SEM nodal gradient of one element
# (src/kernel/operators/operators.jl). It is the operator behind build_gradient
# and behind :lsource_derivatives => true, the derivatives a case can use inside
# user_source!. Methods: 1D, planar 2D and 3D, and the sphere shell.
#
# Each is checked for (1) exactness against analytic derivatives on a deformed
# element and (2) zero allocations after compilation.
#
# Run from the repository root with:
#   julia --project=. --startup-file=no test/test_source_derivatives.jl

using Test, LinearAlgebra, MPI
MPI.Initialized() || MPI.Init()
using Jexpresso

const J   = Jexpresso
const NOP = 4
const NGL = NOP + 1
const TOL = 1e-11

# The solver's own LGL nodes and basis derivative, dψ[k,i] = dψ_k/dξ at node i.
const LGL = J.basis_structs_ξ_ω!(J.LGL(), NOP, J.CPU())
const ξ   = Vector{Float64}(LGL.ξ)
const dψ  = Matrix{Float64}(J.build_Interpolation_basis!(J.LagrangeBasis(), ξ, ξ, Float64, J.CPU()).dψ)

# ∂/∂ξ, ∂/∂η, ∂/∂ζ of nodal values, with the convention of the solver.
dξ(a, i, j)    = sum(dψ[k,i]*a[k,j]   for k = 1:NGL)
dη(a, i, j)    = sum(dψ[k,j]*a[i,k]   for k = 1:NGL)
dξ(a, i, j, l) = sum(dψ[k,i]*a[k,j,l] for k = 1:NGL)
dη(a, i, j, l) = sum(dψ[k,j]*a[i,k,l] for k = 1:NGL)
dζ(a, i, j, l) = sum(dψ[k,l]*a[i,j,k] for k = 1:NGL)

alloc1d(a...) = @allocated J.build_gradient_el!(a...)
alloc2d(a...) = @allocated J.build_gradient_el!(a...)
alloc3d(a...) = @allocated J.build_gradient_el!(a...)
allocsh(a...) = @allocated J.build_gradient_el!(a...)

# The element index is deliberately not 1: the metrics are element-indexed and
# the fields are not, and the operator must pick the right element.
const NELEM = 3
const IEL   = 2

@testset "source-term derivatives" begin

    @testset "1D: quartics on a stretched element" begin
        x = @. 1.5 + 0.7*ξ                      # affine map, dx/dξ = 0.7
        dξdx = zeros(NELEM, NGL, 1, 1)
        dξdx[IEL,:,1,1] .= 1/0.7

        nf = 2
        f  = zeros(NGL, nf)
        f[:,1] .= @. x^4 - 2x^3 + x
        f[:,2] .= @. -3x^2 + 4x - 1
        dfdx = fill(NaN, NGL, nf)

        args = (dfdx, f, dψ, dξdx, IEL, NGL, nf, J.NSD_1D())
        J.build_gradient_el!(args...)

        @test dfdx[:,1] ≈ @.(4x^3 - 6x^2 + 1)  atol = TOL
        @test dfdx[:,2] ≈ @.(-6x + 4)          atol = TOL

        @test alloc1d(args...) == 0
    end

    @testset "2D: quadratics on a bilinear (non-affine) quadrilateral" begin
        # corners of a skewed quadrilateral, counter-clockwise
        X = (0.0, 2.0, 2.6, -0.3)
        Y = (0.0, 0.2, 1.7,  1.4)
        N1(a, b) = (0.25*(1-a)*(1-b), 0.25*(1+a)*(1-b), 0.25*(1+a)*(1+b), 0.25*(1-a)*(1+b))
        x = [sum(N1(ξ[i], ξ[j]) .* X) for i = 1:NGL, j = 1:NGL]
        y = [sum(N1(ξ[i], ξ[j]) .* Y) for i = 1:NGL, j = 1:NGL]

        dξdx = zeros(NELEM, NGL, NGL, 1); dξdy = zero(dξdx)
        dηdx = zero(dξdx);                dηdy = zero(dξdx)
        for j = 1:NGL, i = 1:NGL
            Jm = [dξ(x,i,j) dη(x,i,j); dξ(y,i,j) dη(y,i,j)]   # ∂(x,y)/∂(ξ,η)
            Ji = inv(Jm)                                      # ∂(ξ,η)/∂(x,y)
            dξdx[IEL,i,j,1] = Ji[1,1]; dξdy[IEL,i,j,1] = Ji[1,2]
            dηdx[IEL,i,j,1] = Ji[2,1]; dηdy[IEL,i,j,1] = Ji[2,2]
        end

        f1(x, y) = 2x^2 + 3x*y - 4y^2 + 5x - 2y + 1
        f2(x, y) = -x^2 + 2x*y + 0.5y^2 - 3x + 4y
        nf = 2
        f  = zeros(NGL, NGL, nf)
        f[:,:,1] .= f1.(x, y);  f[:,:,2] .= f2.(x, y)
        dfdx = fill(NaN, NGL, NGL, nf); dfdy = fill(NaN, NGL, NGL, nf)

        args = (dfdx, dfdy, f, dψ, dξdx, dξdy, dηdx, dηdy, IEL, NGL, nf, J.NSD_2D())
        J.build_gradient_el!(args...)

        @test dfdx[:,:,1] ≈ @.(4x + 3y + 5)   atol = TOL
        @test dfdy[:,:,1] ≈ @.(3x - 8y - 2)   atol = TOL
        @test dfdx[:,:,2] ≈ @.(-2x + 2y - 3)  atol = TOL
        @test dfdy[:,:,2] ≈ @.(2x + y + 4)    atol = TOL

        @test alloc2d(args...) == 0
    end

    @testset "3D: quadratics on a trilinear (non-affine) hexahedron" begin
        # the unit cube's corners, each one displaced
        s  = (-1.0, 1.0)
        cx(a, b, c) = a + 0.15*b*c + 0.10*a*b*c
        cy(a, b, c) = 1.3b + 0.20*a*c - 0.05*a*b*c
        cz(a, b, c) = 0.8c + 0.10*a*b + 0.07*a*b*c
        tri(g, a, b, c) = sum(g(sa, sb, sc)*0.125*(1+sa*a)*(1+sb*b)*(1+sc*c)
                              for sa in s, sb in s, sc in s)
        x = [tri(cx, ξ[i], ξ[j], ξ[k]) for i = 1:NGL, j = 1:NGL, k = 1:NGL]
        y = [tri(cy, ξ[i], ξ[j], ξ[k]) for i = 1:NGL, j = 1:NGL, k = 1:NGL]
        z = [tri(cz, ξ[i], ξ[j], ξ[k]) for i = 1:NGL, j = 1:NGL, k = 1:NGL]

        m() = zeros(NELEM, NGL, NGL, NGL)
        dξdx = m(); dξdy = m(); dξdz = m()
        dηdx = m(); dηdy = m(); dηdz = m()
        dζdx = m(); dζdy = m(); dζdz = m()
        for k = 1:NGL, j = 1:NGL, i = 1:NGL
            Jm = [dξ(x,i,j,k) dη(x,i,j,k) dζ(x,i,j,k);
                  dξ(y,i,j,k) dη(y,i,j,k) dζ(y,i,j,k);
                  dξ(z,i,j,k) dη(z,i,j,k) dζ(z,i,j,k)]
            Ji = inv(Jm)
            dξdx[IEL,i,j,k] = Ji[1,1]; dξdy[IEL,i,j,k] = Ji[1,2]; dξdz[IEL,i,j,k] = Ji[1,3]
            dηdx[IEL,i,j,k] = Ji[2,1]; dηdy[IEL,i,j,k] = Ji[2,2]; dηdz[IEL,i,j,k] = Ji[2,3]
            dζdx[IEL,i,j,k] = Ji[3,1]; dζdy[IEL,i,j,k] = Ji[3,2]; dζdz[IEL,i,j,k] = Ji[3,3]
        end

        # degree 1 in (x,y,z) is degree ≤ 3 per reference direction on a
        # trilinear map, so it is represented exactly at nop = 4
        f1(x, y, z) = 2x - 3y + 0.5z + 1
        f2(x, y, z) = -x + 4y + 7z
        nf = 2
        f  = zeros(NGL, NGL, NGL, nf)
        f[:,:,:,1] .= f1.(x, y, z);  f[:,:,:,2] .= f2.(x, y, z)
        nan() = fill(NaN, NGL, NGL, NGL, nf)
        dfdx = nan(); dfdy = nan(); dfdz = nan()

        args = (dfdx, dfdy, dfdz, f, dψ,
                dξdx, dξdy, dξdz, dηdx, dηdy, dηdz, dζdx, dζdy, dζdz,
                IEL, NGL, nf, J.NSD_3D())
        J.build_gradient_el!(args...)

        @test all(v -> isapprox(v,  2.0; atol = TOL), dfdx[:,:,:,1])
        @test all(v -> isapprox(v, -3.0; atol = TOL), dfdy[:,:,:,1])
        @test all(v -> isapprox(v,  0.5; atol = TOL), dfdz[:,:,:,1])
        @test all(v -> isapprox(v, -1.0; atol = TOL), dfdx[:,:,:,2])
        @test all(v -> isapprox(v,  4.0; atol = TOL), dfdy[:,:,:,2])
        @test all(v -> isapprox(v,  7.0; atol = TOL), dfdz[:,:,:,2])

        @test alloc3d(args...) == 0
    end

    @testset "shell: ∇ₛ(x,y,z) is the tangential projector I − n̂n̂ᵀ" begin
        # one element of a gnomonic patch of the unit sphere
        g(a, b) = (v = [0.4a + 0.1, 0.5b - 0.2, 1.0]; v ./ norm(v))
        P  = [g(ξ[i], ξ[j]) for i = 1:NGL, j = 1:NGL]
        x  = getindex.(P, 1); y = getindex.(P, 2); z = getindex.(P, 3)

        m() = zeros(NELEM, NGL, NGL)
        dξdx = m(); dξdy = m(); dξdz = m()
        dηdx = m(); dηdy = m(); dηdz = m()
        nrm = Array{Vector{Float64}}(undef, NGL, NGL)
        for j = 1:NGL, i = 1:NGL
            # covariant basis a₁, a₂ of the discrete surface, and its dual a¹, a²
            a1 = [dξ(x,i,j), dξ(y,i,j), dξ(z,i,j)]
            a2 = [dη(x,i,j), dη(y,i,j), dη(z,i,j)]
            Gi = inv([dot(a1,a1) dot(a1,a2); dot(a1,a2) dot(a2,a2)])
            c1 = Gi[1,1]*a1 + Gi[1,2]*a2
            c2 = Gi[2,1]*a1 + Gi[2,2]*a2
            dξdx[IEL,i,j], dξdy[IEL,i,j], dξdz[IEL,i,j] = c1
            dηdx[IEL,i,j], dηdy[IEL,i,j], dηdz[IEL,i,j] = c2
            n = cross(a1, a2)
            nrm[i,j] = n ./ norm(n)
        end

        nf = 3
        f  = zeros(NGL, NGL, nf)
        f[:,:,1] .= x; f[:,:,2] .= y; f[:,:,3] .= z
        nan() = fill(NaN, NGL, NGL, nf)
        dfdx = nan(); dfdy = nan(); dfdz = nan()

        args = (dfdx, dfdy, dfdz, f, dψ, dξdx, dξdy, dξdz, dηdx, dηdy, dηdz, IEL, NGL, nf)
        J.build_gradient_el!(args...)

        err = 0.0
        tan = 0.0
        for j = 1:NGL, i = 1:NGL
            n    = nrm[i,j]
            Proj = I - n*n'
            for c = 1:3
                grad = [dfdx[i,j,c], dfdy[i,j,c], dfdz[i,j,c]]
                err  = max(err, maximum(abs, grad .- Proj[c,:]))
                tan  = max(tan, abs(dot(grad, n)))   # no normal component
            end
        end
        @test err <= TOL
        @test tan <= TOL

        @test allocsh(args...) == 0
    end
end
