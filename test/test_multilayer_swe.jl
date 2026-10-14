# Unit tests for the two-layer hydrostatic operator. No mesh, MPI startup or
# package load is required.
using Test
using LinearAlgebra

module TwoLayerSWETest
struct NSD_2D end
struct St_mesh end
struct CL end
struct TOTAL end
struct PERT end
const TInt = Int64
const CASE_DIR = joinpath(@__DIR__, "..", "problems", "ShallowWater",
                          "TwoLayerReducedGravity")
include(joinpath(CASE_DIR, "user_flux.jl"))
include(joinpath(CASE_DIR, "user_source.jl"))
include(joinpath(CASE_DIR, "user_primitives.jl"))
include(joinpath(CASE_DIR, "user_bc.jl"))
end

module MultilayerLimiterTest
using Printf
struct CPU end
include(joinpath(@__DIR__, "..", "src", "kernel", "physics",
                 "shallow_water_limiter.jl"))
end

const ML = TwoLayerSWETest
const MLL = MultilayerLimiterTest

@testset "multilayer shallow-water clip layout" begin
    # Field-major storage for two points and six equations.
    u = [-1.0, 2.0,     # h1
          4.0, 5.0,     # h1u1
         -6.0, 7.0,     # h1v1
          3.0, -2.0,    # h2
          8.0, 9.0,     # h2u2
         10.0, 11.0]    # h2v2
    params = (mesh=(npoin=2,), neqs=6,
              inputs=Dict(:swe_hmin => 0.1,
                          :swe_layer_depth_indices => (1,4),
                          :swe_limiter_diagnostic => false))
    MLL.apply_shallow_water_limiter!(u, params, 0.0)
    @test u[1:2] == [0.1, 2.0]
    @test u[3:4] == [0.0, 5.0]
    @test u[5:6] == [0.0, 7.0]
    @test u[7:8] == [3.0, 0.1]
    @test u[9:10] == [8.0, 0.0]
    @test u[11:12] == [10.0, 0.0]
end

@testset "two-layer state, flux and local forcing" begin
    qe = [1500.0, 0.0, 0.0, 8500.0, 0.0, 0.0]
    q = copy(qe)
    F = fill(NaN, 6)
    G = fill(NaN, 6)
    ML.user_flux!(F, G, ML.NSD_2D(), q, qe, ML.St_mesh(), ML.CL(), ML.TOTAL())
    @test F == zeros(6)
    @test G == zeros(6)

    q[1] += 1.0
    ML.user_flux!(F, G, ML.NSD_2D(), q, qe, ML.St_mesh(), ML.CL(), ML.TOTAL())
    @test F[2] ≈ 0.5*ML._ML_G*(q[1]^2 - qe[1]^2)
    @test G[3] ≈ F[2]
    @test all(iszero, F[[1,3,4,5,6]])
    @test all(iszero, G[[1,2,4,5,6]])

    S = zeros(6)
    q .= qe
    ML.user_source!(S, q, qe, 1, ML.CL(), ML.TOTAL();
                    y=1.0e6, ymin=0.0, ymax=2.0e6)
    @test S[2] ≈ ML._ML_TAU0/ML._ML_RHO[1]
    @test all(iszero, S[[1,3,4,5,6]])

    q[2], q[3], q[5], q[6] = 2.0, -3.0, 5.0, -7.0
    ML.user_source!(S, q, qe, 1, ML.CL(), ML.TOTAL();
                    y=1.0e6, ymin=0.0, ymax=2.0e6)
    @test S[2] ≈ ML._ML_F0*q[3] + ML._ML_TAU0/ML._ML_RHO[1]
    @test S[3] ≈ -ML._ML_F0*q[2]
    @test S[5] ≈ ML._ML_F0*q[6] - ML._ML_BOTTOM_DRAG*q[5]
    @test S[6] ≈ -ML._ML_F0*q[5] - ML._ML_BOTTOM_DRAG*q[6]

    primitive = zeros(6)
    ML.user_primitives!(q, qe, primitive, ML.TOTAL())
    @test primitive == [0.0, 2.0, -3.0, 0.0, 5.0, -7.0]

    # Output work rows carry one extra non-physical column.  The VTK callback
    # must ignore it rather than trying to copy seven values into six fields.
    u_with_workspace = [q; 1234.0]
    uout = fill(NaN, 6)
    ML.user_uout!(1, ML.TOTAL(), uout, u_with_workspace, qe)
    @test uout == q

    ML.user_uout!(1, ML.PERT(), uout, u_with_workspace, qe)
    @test uout == [q[1] - qe[1], q[2], q[3],
                   q[4] - qe[4], q[5], q[6]]

    qbdy = copy(q)
    ML.user_bc_dirichlet!(q, nothing, 0.0, "wall", qbdy,
                          1.0, 0.0, qe, ML.TOTAL())
    @test qbdy[[2,5]] == [0.0, 0.0]
    @test qbdy[[3,6]] == q[[3,6]]
end

@testset "two-layer element-gradient pressure coupling" begin
    ngl = 2
    conn = Array{Int64}(undef, 1, ngl, ngl)
    conn[1,1,1] = 1
    conn[1,2,1] = 2
    conn[1,1,2] = 3
    conn[1,2,2] = 4

    qe = zeros(4, 6)
    qe[:,1] .= 1500.0
    qe[:,4] .= 8500.0
    q = copy(qe)
    for j in 1:ngl, i in 1:ngl
        ip = conn[1,i,j]
        x, y = i - 1.0, j - 1.0
        q[ip,1] += x + 2y
        q[ip,4] += 3x - 4y
    end

    # Linear nodal basis on [0,1]. dpsi[k,i] is derivative of basis k at i.
    dpsi = [-1.0 -1.0; 1.0 1.0]
    dxidx = ones(1,ngl,ngl)
    dxidy = zeros(1,ngl,ngl)
    detadx = zeros(1,ngl,ngl)
    detady = ones(1,ngl,ngl)
    S = zeros(ngl,ngl,6)
    ML.user_gradient_source!(S, q, qe, conn, 1, dpsi,
                             dxidx, dxidy, detadx, detady, ML.TOTAL())

    ratio = ML._ML_RHO[1]/ML._ML_RHO[2]
    for j in 1:ngl, i in 1:ngl
        ip = conn[1,i,j]
        h1, h2 = q[ip,1], q[ip,4]
        @test S[i,j,1] == 0.0
        @test S[i,j,2] ≈ -3ML._ML_G*h1
        @test S[i,j,3] ≈  4ML._ML_G*h1
        @test S[i,j,4] == 0.0
        @test S[i,j,5] ≈ -ML._ML_G*h2*ratio
        @test S[i,j,6] ≈ -2ML._ML_G*h2*ratio

        # Density-weighted total pressure is conservative even though each
        # layer contains a nonconservative h_k*grad(h_l) product.
        dh1dx, dh1dy = 1.0, 2.0
        dh2dx, dh2dy = 3.0, -4.0
        lhs_x = ML._ML_RHO[1]*(ML._ML_G*h1*dh1dx - S[i,j,2]) +
                ML._ML_RHO[2]*(ML._ML_G*h2*dh2dx - S[i,j,5])
        lhs_y = ML._ML_RHO[1]*(ML._ML_G*h1*dh1dy - S[i,j,3]) +
                ML._ML_RHO[2]*(ML._ML_G*h2*dh2dy - S[i,j,6])
        rhs_x = ML._ML_G*(ML._ML_RHO[1]*h1*dh1dx +
                          ML._ML_RHO[2]*h2*dh2dx +
                          ML._ML_RHO[1]*(h1*dh2dx + h2*dh1dx))
        rhs_y = ML._ML_G*(ML._ML_RHO[1]*h1*dh1dy +
                          ML._ML_RHO[2]*h2*dh2dy +
                          ML._ML_RHO[1]*(h1*dh2dy + h2*dh1dy))
        @test lhs_x ≈ rhs_x
        @test lhs_y ≈ rhs_y
    end

    # q == qe is an exact lake-at-rest state for the perturbation split.
    fill!(S, 0.0)
    ML.user_gradient_source!(S, qe, qe, conn, 1, dpsi,
                             dxidx, dxidy, detadx, detady, ML.TOTAL())
    @test all(iszero, S)
end

@testset "JCP two-layer double-gyre configuration" begin
    h1, h2 = 1500.0, 8500.0
    r = ML._ML_RHO[1]/ML._ML_RHO[2]
    gprime = ML._ML_G*(1-r)
    @test ML._ML_RHO == (1027.01037, 1027.22136)
    @test h1 + h2 == 10_000.0
    @test ML._ML_F0 == 9.3e-4
    @test ML._ML_BETA == 2.0e-11
    @test ML._ML_TAU0 == 0.1
    @test ML._ML_BOTTOM_DRAG == 1.0e-7
    @test gprime ≈ 0.002053987662406 atol=1e-14

    discriminant = (h1+h2)^2 - 4*(1-r)*h1*h2
    c2_external = 0.5ML._ML_G*((h1+h2) + sqrt(discriminant))
    c2_internal = 0.5ML._ML_G*((h1+h2) - sqrt(discriminant))
    c_reduced = sqrt(gprime*h1*h2/(h1+h2))
    @test c2_external > c2_internal > 0.0
    @test abs(sqrt(c2_internal) - c_reduced)/c_reduced < 1.0e-4

    # Eigenvalues of the implemented linearized flux + coupling operator are
    # the analytical external/internal wave speeds.
    A = [0.0 1.0 0.0 0.0;
         ML._ML_G*h1 0.0 ML._ML_G*h1 0.0;
         0.0 0.0 0.0 1.0;
         ML._ML_G*r*h2 0.0 ML._ML_G*h2 0.0]
    waves = sort(real.(eigvals(A)))
    expected = sort([-sqrt(c2_external), -sqrt(c2_internal),
                      sqrt(c2_internal),  sqrt(c2_external)])
    @test waves ≈ expected rtol=1e-12
end
