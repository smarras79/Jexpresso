# julia --project=. test/test_sphere_amr.jl (also under mpiexec -n 2)
using Test, MPI
import Jexpresso as JE

MPI.Initialized() || MPI.Init()
const comm = MPI.COMM_WORLD
const rank = MPI.Comm_rank(comm)
const np = MPI.Comm_size(comm)
const partition = JE.je_partition(comm)
@eval JE begin
    parsed_equations = "ShallowWater"
    parsed_equations_case_name = "SWsphere"
    user_input_file = "test/test_sphere_amr.jl"
end

@testset "Shell mass used for volume correction" begin
    q = ones(6,4)
    weights = [1.0; fill(eps()/4, 4); 1.0]
    owners = [fill(rank,5); rank+1]
    mass, _ = JE._sphere_integrals(q, weights, owners, rank, length(weights))
    @test mass == nextfloat(1.0)
end

if "--jacc" in ARGS
    import CUDA, JACC
    CUDA.allowscalar(false)
    JE._sphere_bind_device!()
    @testset "Nested constraints and ranks without interfaces" begin
        rows = [(4,[1,2],[0.25,0.75]), (5,[2,3],[0.75,0.25]),
                (6,[4,5],[0.5,0.5]), (7,[4,3],[0.125,0.875])]
        for distributed in (true, false)
            ids = [k for k in 1:7 if rank == (distributed ? mod(k,np) : 0)]
            nodes = collect(enumerate(ids))
            nc = JE.SphereConstraints(nodes, nodes, rows, zeros(7,4),
                                      [0.5,0.25,0.75,0.0,0.0,0.0,0.0])
            invmass = fill(0.2, length(ids)+1)
            c = (; nc=JE._sphere_jacc_constraints(nc), n=length(invmass),
                   invmass=JE._sphere_upload(invmass), nodes=JE._sphere_launch())
            @test (c.nc === nothing) == isempty(ids)
            for residual in (true, false)
                a = [sin(k*j) for k in [ids;8], j in 1:5]
                device = JE._sphere_upload(a)
                if residual
                    JE._sphere_dss_scale!(a, invmass, c.n, 4, nothing, nc)
                else
                    JE._sphere_conform!(a, nc, 4)
                end
                JE._sphere_jacc_constrain!(device, c, residual)
                JACC.synchronize()
                @test Array(device) ≈ a atol=1e-14 rtol=0
            end
        end
    end
end

function shell_inputs()
    file = joinpath(@__DIR__, "..", "problems", "ShallowWater", "SWsphere", "cubed_sphere.msh")
    inputs = Dict{Symbol,Any}(:lspherical_shell=>true, :lproject_to_sphere=>true,
        :gmsh_filename=>file, :lread_gmsh=>true, :backend=>JE.CPU(), :nop=>4,
        :interpolation_nodes=>"lgl", :sphere_radius=>6.37122e6, :lamr=>true,
        :linitial_refine=>true, :init_refine_lvl=>1, :amr_freq=>2, :amr_max_level=>2)
    JE.mod_inputs_user_inputs!(inputs, 1)
    inputs[:gmsh_filename] = file
    return inputs
end

@testset "Fixed shell restart IDs follow input roots" begin
    opts = shell_inputs()
    opts[:lamr] = opts[:ladapt] = false
    opts[:init_refine_lvl] = 2
    mesh, model = JE.mod_mesh_mesh_driver(opts, np, partition)
    function original_id(c)
        x, y = c.x .÷ JE.JeGeom.cell_length(2)
        child = (x & 1) + 2*(y & 1) + 4*(x >> 1) + 8*(y >> 1)
        return 16 * (c.tree - 1) + child + 1
    end
    @test mesh.el2gel == original_id.(model.local_cells)
    @test mesh.gnelem == 600 * 16
end

@testset "Curved initial refinement and hanging edges" begin
    opts = shell_inputs()
    mesh, model = JE.mod_mesh_mesh_driver(opts, np, partition)
    @test mesh.gnelem == 2400
    @test all(==(1), mesh.ad_lvl)
    @test maximum(abs.(sqrt.(sum(abs2, mesh.coords; dims=1)) .- mesh.radius)) < 1e-6
    met = JE.build_sphere_metrics(mesh, opts; verbose=false)
    @test JE.check_sphere_metrics(mesh, met; verbose=false)
    @test !JE.check_sphere_metrics(mesh, met; verbose=false, reference_area=1.0)
    interp, proj = JE.build_projection_1d(met.ξ)
    # Cross panel seams and partition boundaries.
    flags = JE.TInt.(mesh.el2gel .% 7 .== 1)
    fine, model, u = JE.mod_mesh_mesh_driver(opts, np, partition, flags, model, mesh,
                                               interp, proj, ones(mesh.npoin, 1))
    @test fine.gnelem > mesh.gnelem
    shared = [fine.x, fine.y, fine.z, fine.lon, fine.lat]
    @test JE._cross_rank_mismatch(shared, fine, comm) == 0
    @test maximum(abs, u .- 1) < 1e-12
    @test maximum(abs.(sqrt.(sum(abs2, fine.coords; dims=1)) .- fine.radius)) < 1e-6
    met = JE.build_sphere_metrics(fine, opts; verbose=false)
    @test JE.check_sphere_metrics(fine, met; verbose=false)
    sp = JE._sphere_amr_params(fine, model, met, opts, interp, 4)
    @test sp.nc !== nothing
    owned = fine.gip2owner .== rank
    total(a) = MPI.Allreduce(sum(a[owned]), MPI.SUM, comm)
    a = hcat(met.M, met.M .* (1 .+ fine.coords[1,:] ./ fine.radius), met.M, met.M)
    original = total(a[:,2])
    a[.!owned,:] .= 0
    JE._sphere_dss_scale!(a, met.Minv, Int(fine.npoin), 4, sp.dss, sp.nc)
    @test maximum(abs, a[:,1] .- 1) < 1e-12
    @test total(a[:,2] .* met.M) ≈ original rtol=1e-12
    before = copy(a)
    JE._sphere_conform!(a, sp.nc, 4)
    @test a ≈ before rtol=1e-13

    flags = JE.TInt.(2 .* (fine.ad_lvl .== 2))
    coarse, _, v = JE.mod_mesh_mesh_driver(opts, np, partition, flags, model, fine, interp, proj, u)
    @test coarse.gnelem == mesh.gnelem
    @test maximum(abs, v .- 1) < 1e-12
end
