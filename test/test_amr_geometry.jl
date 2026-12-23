# julia --project=. test/test_amr_geometry.jl
using Test
using KernelAbstractions: CPU
import Jexpresso as JE

@testset "Hanging face interpolation" begin
    nodes = [-1., 0., 1.]
    child_j = @. (1 - nodes) / 2
    child_i = @. (nodes - 1) / 2
    f(x, y) = 1 + x + 3y + x^2 - 2x*y^2
    parent_values = [f(x, y) for x in nodes, y in nodes]
    expected = [f(x, y) for x in child_j, y in child_i]
    parent, child = collect(1:9), collect(10:18)
    gids = parent .+ 100
    mesh = JE.St_mesh{Int,Float64,CPU()}(SD=JE.NSD_3D(), npoin=18, coords=zeros(3, 18))
    xyz = mesh.coords
    for (face, (a, b)) in enumerate(((1, 3), (3, 1), (1, 2), (2, 1), (2, 3), (3, 2)))
        fill!(xyz, 4.)
        for i in 1:3, j in 1:3
            k = (i-1)*3 + j
            xyz[a, k], xyz[b, k] = nodes[j], nodes[i]
            xyz[a, k+9], xyz[b, k+9] = child_j[j], child_i[i]
        end
        cache = Dict{Int,NTuple{3,Float64}}(gids[k] => Tuple(xyz[:, k]) for k in parent)
        L1, L2 = JE.build_spatial_interpolation_matrices_from_facet_nodes(1, 2, face, child, parent, mesh, 3)
        remote = JE.build_spatial_interpolation_matrices_with_coord_cache(face, child, gids, mesh, cache, 3)
        @test remote == (L1, L2)
        @test all(isfinite, L1) && all(isfinite, L2)
        @test L1 * ones(3, 3) * L2' ≈ ones(3, 3)
        @test L1 * parent_values * L2' ≈ expected
    end
    fill!(xyz, 0.)
    @test_throws ErrorException JE.build_spatial_interpolation_matrices_from_facet_nodes(1, 2, 1, child, parent, mesh, 3)
end

module ThetaAMR
using KernelAbstractions
using Jexpresso: NSD_2D, St_mesh, refine_flag, nothing_flag
include(joinpath(@__DIR__, "..", "problems", "CompEuler", "theta_amr", "initialize.jl"))
end

module ThreeDAMR
using KernelAbstractions
using Jexpresso: NSD_3D, St_mesh, refine_flag, nothing_flag
include(joinpath(@__DIR__, "..", "problems", "CompEuler", "3d_amr", "initialize.jl"))
end

@testset "Geometry before each refinement" begin
    for (d, hook) in ((2, ThetaAMR.user_get_preadapt_flags!), (3, ThreeDAMR.user_get_preadapt_flags!))
        vertical = [5000., 5000., 1000.]
        mesh = JE.St_mesh{Int,Float64,CPU()}(SD=d == 2 ? JE.NSD_2D() : JE.NSD_3D(),
                  npoin=3, x=[0., 1800., 0.], y=d == 2 ? vertical : zeros(3),
                  z=d == 3 ? vertical : Float64[])
        JE.fill_coords_from_xyz!(mesh)
        @test size(mesh.coords) == (3, 3)
        @test mesh.coords[d, :] == vertical
        d == 2 && @test all(iszero, mesh.coords[3, :])

        # The first element's first node is inside. Its last node is outside.
        conn = fill(2, 3, ntuple(_ -> 2, d)...)
        conn[1] = 1
        conn[2] = 3
        conn[3] = 1
        flags = fill(JE.refine_flag, 3)
        hook(flags, nothing, mesh, [0, 0, 1], conn, 3, 2, 1)
        @test flags == [JE.refine_flag, JE.nothing_flag, JE.nothing_flag]
        mesh.x[1] = 1500.
        JE.fill_coords_from_xyz!(mesh)
        hook(flags, nothing, mesh, [0, 0, 1], conn, 3, 2, 1)
        @test all(==(JE.nothing_flag), flags)
    end
end

using MPI
MPI.Initialized() || MPI.Init()
@testset "Periodic parent coordinates across MPI ranks" begin
    comm = MPI.COMM_WORLD
    rank = Int(MPI.Comm_rank(comm))
    owner = MPI.Comm_size(comm) - 1
    mesh = JE.St_mesh{Int,Float64,CPU()}(SD=JE.NSD_3D(), nsd=3, nop=2,
              npoin=36, coords=zeros(3, 36), ip2gip=zeros(Int, 36))
    # The two ends of each y-line share a value but have different coordinates.
    for z in 0:1, y in 0:2, x in 0:2
        ip = 1 + x + 3y + 9z
        mesh.coords[:, ip] .= (x, y, z)
        mesh.coords[:, ip+18] .= (x/2, y/2, z)
        mesh.ip2gip[ip] = 1 + x + 3 * mod(y, 2) + 6z
    end
    if rank == owner
        mesh.IPp_list_cg = [10:18 1:9]  # send faces in reverse order
        mesh.cgip_owner = fill(0, 18)
    end
    if rank == 0
        mesh.num_ncf_pg = 2
        mesh.IPc_list_pg = [19:27 28:36]
        mesh.lfid_pg = [3, 4]
        mesh.pgip_ghost = mesh.ip2gip[1:18]
        mesh.pgip_owner = fill(owner, 18)
    end
    coords = JE.fetch_parent_face_coordinates(mesh, rank, comm; by_face=true)
    cache = JE.SpatialAMRCache()
    JE.build_spatial_constraints_parent_ghost(mesh, cache, nothing, nothing, 3, rank, comm)
    if rank == 0
        @test coords == [Tuple(mesh.coords[:, i]) for i in 1:18]
        f(x, y, z) = (1+x) * y * (2-y) + 3z
        values = Dict(mesh.ip2gip[i] => f(mesh.coords[:, i]...) for i in 1:18)
        weights = cache.cross_rank_parent_weights
        coincident = cache.cross_rank_coincident_nodes
        @test length(weights) + length(coincident) == 18
        for ip in 19:36
            result = haskey(coincident, ip) ? values[coincident[ip]] :
                     sum(values[g] * w for (g, w) in weights[ip])
            @test result ≈ f(mesh.coords[:, ip]...) atol=1e-13
        end
    else
        @test isempty(coords)
    end
end
