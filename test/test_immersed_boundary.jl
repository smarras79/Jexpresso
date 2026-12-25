#---------------------------------------------------------------------------------
# test/test_immersed_boundary.jl — immersed boundary, penalization method
# (src/kernel/boundaryconditions/immersed_boundary.jl).
#
#   julia test/test_immersed_boundary.jl
#
# NO `using Jexpresso`. Like test_exact_geometry.jl this includes the source
# directly: the geometry, the masks, the classification and the two per-stage
# kernels use nothing from the package. Only build_ibm (the setup wrapper, which
# reads the mesh struct and MPI) is left to the case runs.
#
# What is pinned down:
#
#   1. Signed distance and normal of the built-in shapes, and the union.
#   2. The mask touches the solid side only, and the exact-integration factors
#      have the right limits (η → 0 projection, η → ∞ nothing).
#   3. Classification on a Cartesian node set: fluid / slip band / solid.
#   4. The state kernel: fluid nodes bit-for-bit untouched; in the band the
#      normal momentum is gone and the tangential one intact; in the solid the
#      momentum is gone; ρ and ρE are never touched; the flat state u agrees
#      with uaux. The tendency kernel does the same to the RHS.
#   5. PERT(): the wall acts on the total momentum q + qe.
#---------------------------------------------------------------------------------
using Test

include(joinpath(@__DIR__, "..", "src", "kernel", "boundaryconditions", "immersed_boundary.jl"))

# nodes of a uniform nx x ny grid on [x0,x1] x [y0,y1], as coords[(1|2), ip]
function node_grid(x0, x1, y0, y1, nx, ny)
    coords = zeros(2, nx*ny)
    ip = 0
    for j = 1:ny, i = 1:nx
        ip += 1
        coords[1, ip] = x0 + (x1 - x0)*(i - 1)/(nx - 1)
        coords[2, ip] = y0 + (y1 - y0)*(j - 1)/(ny - 1)
    end
    return coords
end

@testset "immersed boundary" begin

    @testset "signed distance" begin
        circle = (:circle, 1.0, 0.0, 0.2)
        φ, nx, ny = ibm_signed_distance(circle, 1.5, 0.0)
        @test φ ≈ 0.3 && nx ≈ 1.0 && ny ≈ 0.0
        φ, nx, ny = ibm_signed_distance(circle, 1.0, -0.1)
        @test φ ≈ -0.1 && nx ≈ 0.0 && ny ≈ -1.0
        φ, nx, ny = ibm_signed_distance(circle, 1.0, 0.0)          # centre: no normal
        @test φ ≈ -0.2 && nx == 0.0 && ny == 0.0

        plane = (:halfplane, 0.0, 0.0, 1.0, 1.0)                    # normal is normalized
        φ, nx, ny = ibm_signed_distance(plane, 1.0, 1.0)
        @test φ ≈ sqrt(2) && nx ≈ 1/sqrt(2) && ny ≈ 1/sqrt(2)
        @test ibm_signed_distance(plane, -1.0, 0.0)[1] ≈ -1/sqrt(2)

        # union: the nearest surface wins
        both = [circle, (:circle, 2.0, 0.0, 0.2)]
        @test ibm_signed_distance(both, 2.1, 0.0)[1] ≈ -0.1
        @test ibm_signed_distance(both, 1.5, 0.0)[1] ≈ 0.3

        # user function
        f = (x, y) -> (y - 0.5, 0.0, 1.0)
        @test ibm_signed_distance(f, 3.0, 0.75) == (0.25, 0.0, 1.0)

        @test_throws ErrorException ibm_signed_distance((:banana, 1.0), 0.0, 0.0)
    end

    @testset "mask and factors" begin
        @test ibm_mask( 0.1, 0.0) == 0.0
        @test ibm_mask( 0.0, 0.0) == 1.0          # sharp: the surface node is in the body
        @test ibm_mask(-0.1, 0.0) == 1.0
        @test ibm_mask( 0.1, 0.2) == 0.0          # smoothing never reaches the fluid
        @test ibm_mask( 0.0, 0.2) == 0.0
        @test ibm_mask(-0.1, 0.2) ≈ 0.5
        @test ibm_mask(-0.2, 0.2) == 1.0
        @test ibm_mask(-0.5, 0.2) == 1.0

        @test ibm_factors(0.0, 1.0e-7, 0.0)  == (1.0, 1.0)     # fluid
        @test ibm_factors(1.0, 1.0e-7, 0.0)  == (0.0, 0.0)     # projection
        @test ibm_factors(0.25, 1.0e-7, 0.0) == (0.75, 0.75)
        d, g = ibm_factors(1.0, 1.0, 1.0)                      # a = 1
        @test d ≈ exp(-1) && g ≈ 1 - exp(-1)
        d, g = ibm_factors(1.0, 1.0e-7, 1.0e6)                 # η ≫ Δt: nothing
        @test d ≈ 1.0 && g ≈ 1.0
        d, g = ibm_factors(1.0, 1.0, 1.0e-6)                   # η ≪ Δt: projection
        @test d < 1.0e-12 && g ≈ 1.0e-6
    end

    # 31 x 21 nodes, spacing 0.1, on [0,3] x [-1,1]; disc of radius 0.35 at (1,0)
    coords = node_grid(0.0, 3.0, -1.0, 1.0, 31, 21)
    npoin  = size(coords, 2)
    geom   = (:circle, 1.0, 0.0, 0.35)
    depth  = 0.17
    ibm    = ibm_classify(coords, npoin, geom, 1.0e-7; depth = depth)

    @testset "classification" begin
        for ip = 1:npoin
            r = hypot(coords[1, ip] - 1.0, coords[2, ip])
            @test ibm.φ[ip] ≈ r - 0.35 atol = 1.0e-14
            expected = r > 0.35 ? IBM_FLUID : (r - 0.35 > -depth ? IBM_BAND : IBM_SOLID)
            @test ibm.ntype[ip] == expected
        end
        @test count(==(IBM_BAND),  ibm.ntype) > 0
        @test count(==(IBM_SOLID), ibm.ntype) > 0
        @test length(ibm.ip) == count(!=(IBM_FLUID), ibm.ntype)
        @test issorted(ibm.ip)

        # no solid zone when the depth is Inf: band only
        ibm∞ = ibm_classify(coords, npoin, geom, 1.0e-7; depth = Inf)
        @test count(==(IBM_SOLID), ibm∞.ntype) == 0
        @test count(==(IBM_BAND),  ibm∞.ntype) == length(ibm.ip)

        # a body the grid does not see
        none = ibm_classify(coords, npoin, (:circle, 10.0, 10.0, 0.1), 1.0e-7)
        @test isempty(none.ip) && all(==(IBM_FLUID), none.ntype)
    end

    @testset "state and tendency kernels" begin
        neqs = 4
        uaux = zeros(npoin, neqs)
        for ip = 1:npoin
            uaux[ip, 1] = 1.2 + 0.01*ip
            uaux[ip, 2] = 3.0 + sin(ip)
            uaux[ip, 3] = -1.0 + cos(2ip)
            uaux[ip, 4] = 2.5e5 + ip
        end
        u = vec(copy(uaux))
        qe = zeros(npoin, neqs + 1)
        ref = copy(uaux)

        ibm_apply_state!(u, uaux, qe, ibm, npoin, false)

        @test uaux[:, 1] == ref[:, 1]                 # ρ never touched
        @test uaux[:, 4] == ref[:, 4]                 # ρE never touched
        @test u == vec(uaux)                          # flat state follows
        for ip = 1:npoin
            nx = ibm.nx[ip]; ny = ibm.ny[ip]
            mn  = uaux[ip, 2]*nx + uaux[ip, 3]*ny
            mt  = -uaux[ip, 2]*ny + uaux[ip, 3]*nx
            mt0 = -ref[ip, 2]*ny + ref[ip, 3]*nx
            if ibm.ntype[ip] == IBM_FLUID
                @test uaux[ip, 2] == ref[ip, 2] && uaux[ip, 3] == ref[ip, 3]
            elseif ibm.ntype[ip] == IBM_BAND
                @test abs(mn) < 1.0e-13               # no penetration
                @test mt ≈ mt0                        # slip
            else
                @test abs(uaux[ip, 2]) < 1.0e-13 && abs(uaux[ip, 3]) < 1.0e-13
            end
        end

        # idempotent in the projection limit
        again = copy(uaux)
        ibm_apply_state!(u, uaux, qe, ibm, npoin, false)
        @test uaux ≈ again atol = 1.0e-13

        # the tendency gets the same split
        RHS = copy(ref)
        ibm_apply_rhs!(RHS, ibm)
        @test RHS[:, 1] == ref[:, 1] && RHS[:, 4] == ref[:, 4]
        for ip = 1:npoin
            rn = RHS[ip, 2]*ibm.nx[ip] + RHS[ip, 3]*ibm.ny[ip]
            if ibm.ntype[ip] == IBM_FLUID
                @test RHS[ip, 2] == ref[ip, 2] && RHS[ip, 3] == ref[ip, 3]
            elseif ibm.ntype[ip] == IBM_BAND
                @test abs(rn) < 1.0e-13
            else
                @test abs(RHS[ip, 2]) < 1.0e-13 && abs(RHS[ip, 3]) < 1.0e-13
            end
        end
    end

    @testset "finite η" begin
        # a = Δt/η = 1 in the body: the normal component is scaled by e^{-1}
        plane = (:halfplane, 1.0, 0.0, 1.0, 0.0)      # body: x ≤ 1, normal +x
        ibmη  = ibm_classify(coords, npoin, plane, 1.0; η = 1.0, depth = Inf)
        uaux  = ones(npoin, 4)
        u     = vec(copy(uaux))
        ibm_apply_state!(u, uaux, zeros(npoin, 5), ibmη, npoin, false)
        for ip = 1:npoin
            inbody = coords[1, ip] <= 1.0
            @test uaux[ip, 2] ≈ (inbody ? exp(-1) : 1.0)     # normal (x)
            @test uaux[ip, 3] == 1.0                         # tangential (y)
        end
    end

    @testset "PERT: the wall acts on q + qe" begin
        plane = (:halfplane, 1.0, 0.0, 1.0, 0.0)
        ibmp  = ibm_classify(coords, npoin, plane, 1.0e-7; depth = Inf)
        uaux  = zeros(npoin, 4)                       # zero perturbation
        qe    = zeros(npoin, 5); qe[:, 2] .= 5.0; qe[:, 3] .= 2.0
        u     = vec(copy(uaux))
        ibm_apply_state!(u, uaux, qe, ibmp, npoin, true)
        for ip = 1:npoin
            if coords[1, ip] <= 1.0
                @test uaux[ip, 2] + qe[ip, 2] ≈ 0.0 atol = 1.0e-14   # total normal momentum
                @test uaux[ip, 3] + qe[ip, 3] ≈ 2.0
            else
                @test uaux[ip, 2] == 0.0 && uaux[ip, 3] == 0.0
            end
        end
        @test u == vec(uaux)
    end
end
