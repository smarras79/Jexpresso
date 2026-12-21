# julia --project=. test/test_amr_restart.jl [continuous/iter_6 restart/iter_6 ...]
# julia --project=. test/test_amr_restart.jl --periodic saved4 resumed1 resumed8
using Test
using MPI, WriteVTK
using Jexpresso: _amr_piece_files, _amr_piece_layout, _amr_local_fields, _vtu_connectivity
using Jexpresso: _je_sync_transfer_gips!
using Jexpresso: _initial_time_window, build_tspan, read_vtu_point_data, read_vtu_cell_data

module PeriodicAdvDiff
using Jexpresso: TOTAL, PERT
include(joinpath(@__DIR__, "..", "problems", "AdvDiff", "3d_periodic", "user_primitives.jl"))
end

@testset "Periodic scalar restart" begin
    q = (; qn=zeros(4, 2), qe=zeros(4, 2))
    vars = Dict("u" => [0.7, -0.02, 0.1])
    PeriodicAdvDiff.user_read_vtu_point_data!(q, vars, [2, 3, 1, 2], (; npoin=4))
    @test q.qn[:, 1] == [-0.02, 0.1, 0.7, -0.02]
    @test all(iszero, q.qn[:, 2])
    @test all(iszero, q.qe)
end

@testset "AMR checkpoint timing" begin
    inputs = Dict{Symbol,Any}(:lamr => true, :Δt => 0.2, :amr_freq => 250,
                              :amr_start_time => 0., :tinit => 0., :tend => 500.)
    @test build_tspan(inputs, Float64) == [0., 50.]
    @test !_initial_time_window(inputs, Float64, 0.).adapt_now
    inputs[:lrestart_amr] = true
    function resume(t; origin = 0., T = Float64)
        inputs[:tinit] = t
        _initial_time_window(inputs, T, origin)
    end

    @test resume(400.) == (tspan = [400., 450.], adapt_now = true)
    @test resume(425.) == (tspan = [425., 450.], adapt_now = false)
    @test resume(450.) == (tspan = [450., 500.], adapt_now = true)
    @test !resume(500.).adapt_now
    @test !resume(0.).adapt_now
    @test resume(prevfloat(400.)).adapt_now
    @test !resume(399.999).adapt_now
    @test resume(400.; T = Float32).adapt_now

    # A delayed first pass occurs at 10 + 15 + 50, then every 50 seconds.
    inputs[:amr_start_time] = 15.
    @test resume(20.; origin = 10.) == (tspan = [20., 75.], adapt_now = false)
    @test resume(75.; origin = 10.) == (tspan = [75., 125.], adapt_now = true)
    @test resume(110.; origin = 10.) == (tspan = [110., 125.], adapt_now = false)
    @test resume(475.; origin = 10.) == (tspan = [475., 500.], adapt_now = true)

    inputs[:amr_freq] = 0
    @test_throws ArgumentError resume(400.)
    inputs[:lamr] = false
    @test resume(400.) == (tspan = [400., 500.], adapt_now = false)
end

# Three adjacent unit cubes, with the saved partition cut after cube two.
function cube_strip(gids)
    nx = length(gids) + 1
    xyz = [Float64[x, y, z] for x in first(gids)-1:last(gids), y in 0:1, z in 0:1]
    conn = [e + i + nx*(j + 2k) for e in eachindex(gids), i in 0:1, j in 0:1, k in 0:1]
    return (; ngl=2, nsd=3, gnelem=3, nelem=length(gids), npoin=length(xyz),
            el2gel=gids, ad_lvl=zeros(Int, length(gids)), coords=hcat(vec(xyz)...), connijk=conn)
end

@testset "AMR partition changes" begin
    MPI.Initialized() || MPI.Init()
    mktempdir() do dir
        folder = mkdir(joinpath(dir, "iter_5"))
        value(m) = vec([1. 10. 100.] * m.coords)
        for (part, gids) in enumerate((1:2, 3:3))
            m = cube_strip(gids)
            cells = [MeshCell(VTKCellTypes.VTK_HEXAHEDRON, vec(m.connijk[e,:,:,:])[[1,2,4,3,5,6,8,7]])
                     for e in 1:m.nelem]
            vtk_grid(joinpath(folder, "iter_5_$part"), m.coords, cells; compress=false) do vtk
                vtk["u", VTKPointData()] = value(m)
                vtk["gel_id", VTKCellData()] = Float64.(gids)
                vtk["ad_lvl", VTKCellData()] = Float64.(m.ad_lvl)
            end
        end
        files = _amr_piece_files(dir, 5)
        write(joinpath(dir, "iter_5.pvtu"), join(["<Piece Source=\"iter_5/$(basename(f))\"/>" for f in files], "\n"))
        touch(joinpath(folder, "iter_5_3.vtu"))
        paths, ends = _amr_piece_layout(dir, 5, cube_strip(1:3), MPI.COMM_SELF)
        @test paths == files
        @test ends == [2, 3]
        for gids in (1:3, 2:2, 2:3)
            m = cube_strip(gids)
            @test _amr_local_fields(m, paths, ends, ["u"])["u"] == value(m)
        end
        m = cube_strip(2:2)
        m.ad_lvl[1] = 1
        @test_throws ErrorException _amr_local_fields(m, paths, ends, ["u"])
        m.ad_lvl[1] = 0
        m.coords[1,1] += 1.
        @test_throws ErrorException _amr_local_fields(m, paths, ends, ["u"])
        @test_throws ErrorException _amr_piece_layout(dir, 5, (; m..., gnelem=4), MPI.COMM_SELF)
    end
end

@testset "AMR quad without cell metadata" begin
    mktempdir() do dir
        xyz = hcat((Float64[x,y,0] for y in 0:2 for x in 0:2)...)
        cells = [MeshCell(VTKCellTypes.VTK_QUAD, i .+ [0,1,4,3]) for i in (1,4,2,5)]
        file = joinpath(dir, "quad")
        vtk_grid(file, xyz, cells; compress=false) do vtk
            vtk["u", VTKPointData()] = Float64.(1:9)
        end
        m = (; nsd=2, ngl=3, nelem=1, npoin=9, el2gel=[1],
              coords=reverse(xyz; dims=2), connijk=reshape(9:-1:1, 1,3,3,1))
        q = _amr_local_fields(m, [file * ".vtu"], [1], ["u"])
        @test q["u"] == 9:-1:1
    end
end

@testset "AMR transfer at coincident nodes" begin
    # A coarse and a fine element may have separate copies even on one rank.
    mesh = (; npoin=4, x=[1., 2., nextfloat(1.), 1.], y=zeros(4), z=zeros(4))
    q = [1. 10.; 2. 20.; 3. 30.; 4. 40.]
    _je_sync_transfer_gips!(q, mesh, [6, 8, 7, 5], size(q, 2))
    @test q == [3. 30.; 2. 20.; 3. 30.; 3. 30.]
end

# File order follows global leaves. Expand each subcell in VTK corner order
# so each partition can number shared points independently.
function amr_snapshot(dir, fields; corners=8)
    stem = basename(normpath(dir))
    iout = parse(Int, last(split(stem, '_')))
    files = _amr_piece_files(dirname(normpath(dir)), iout)
    pieces = map(files) do file
        t, _ = read_vtu_point_data(file, ["TimeValue"]; field_data=true)
        c, nc = read_vtu_cell_data(file, ["gel_id", "ad_lvl"])
        q, _ = read_vtu_point_data(file, [fields; "__coords__"])
        if corners == 8
            @test haskey(c, "gel_id") && haskey(c, "ad_lvl")
        end
        p = _vtu_connectivity(file, corners*nc) .+ 1
        xyz = reshape(q["__coords__"], 3, :)[:, p]
        (; time=only(t["TimeValue"]), ids=get(c, "gel_id", Float64[]), levels=get(c, "ad_lvl", Float64[]), xyz,
           local_xyz=q["__coords__"],
           values=Dict(key => q[key][p] for key in fields))
    end
    return (; time=only(unique(piece.time for piece in pieces)),
            forest=read(joinpath(dir, "$stem.p4est")),
            local_xyz=[piece.local_xyz for piece in pieces],
            ids=vcat((piece.ids for piece in pieces)...), levels=vcat((piece.levels for piece in pieces)...),
            xyz=hcat((piece.xyz for piece in pieces)...),
            values=Dict(key => vcat((piece.values[key] for piece in pieces)...) for key in fields))
end

# A shared instability can pass a comparison between MPI runs. Check the
# translating unit cone separately, allowing for the under-resolved tip.
function check_periodic_pulse(snapshot, t)
    @test snapshot.time == t
    u = snapshot.values["u"]
    err = 0.0
    for i in eachindex(u)
        dx = mod(snapshot.xyz[1,i] - 0.2t + 1, 2) - 1
        dy = mod(snapshot.xyz[2,i] - 0.2t + 1, 2) - 1
        r = sqrt(dx^2 + dy^2 + snapshot.xyz[3,i]^2)
        err = max(err, abs(u[i] - max(0.0, 1 - 2r)))
    end
    @test err < 0.25
    @test minimum(u) > -0.1
end

function compare_amr_outputs(dirs, fields; corners=8, periodic_time=nothing)
    ref = amr_snapshot(first(dirs), fields; corners)
    isnothing(periodic_time) || check_periodic_pulse(ref, periodic_time)
    @testset "AMR restart vs $dir" for dir in dirs[2:end]
        resumed = amr_snapshot(dir, fields; corners)
        isnothing(periodic_time) || check_periodic_pulse(resumed, periodic_time)
        @test ref.time == resumed.time
        @test isequal(ref.forest, resumed.forest)
        @test isequal(ref.ids, resumed.ids)
        @test isequal(ref.levels, resumed.levels)
        if length(ref.local_xyz) == length(resumed.local_xyz)
            @test ref.local_xyz == resumed.local_xyz
            @test ref.xyz == resumed.xyz
        else
            # A shared node can be evaluated from a different adjacent element.
            tol = 8 * eps(maximum(abs, ref.xyz))
            @test maximum(abs, ref.xyz .- resumed.xyz) <= tol
        end
        for key in fields
            a, b = ref.values[key], resumed.values[key]
            @test all(isfinite, a) && all(isfinite, b)
            @test maximum(abs, a .- b) <= 1e-10 * max(1.0, maximum(abs, a))
        end
    end
end

if !isempty(ARGS) && first(ARGS) == "--periodic"
    length(ARGS) >= 3 || error("Expected a reference and at least one restarted output directory")
    check_periodic_pulse(amr_snapshot(joinpath(ARGS[2], "iter_5"), ["u"]), 5)
    @testset "AdvDiff/3d_periodic at $t s" for t in 6:10
        dirs = joinpath.(ARGS[2:end], "iter_$t")
        compare_amr_outputs(dirs, ["u"]; periodic_time=t)
    end
elseif !isempty(ARGS) && first(ARGS) == "--theta"
    length(ARGS) >= 3 || error("Expected a reference and at least one restarted output directory")
    @testset "CompEuler/theta_amr at $(100*(i-1)) s" for i in 6:11
        dirs = joinpath.(ARGS[2:end], "iter_$i")
        compare_amr_outputs(dirs, ["ρ", "u", "w", "θ", "p"]; corners=4)
    end
elseif length(ARGS) >= 2
    compare_amr_outputs(ARGS, ["ρ", "u", "v", "w", "θ", "p"])
end
