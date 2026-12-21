# julia --project=. test/check_sphere_restart.jl [--amr] continuous4 restart1 restart4 restart8
using Test, Printf
using Jexpresso: _sphere_pieces, read_vtu_point_data, read_vtu_cell_data, _vtu_connectivity

const state_names = ["phi", "phiu", "phiv", "phiw"]
const fields = [state_names; "h"; "u"; "v"; "w";
                ["dsgs_$(lag)_$v" for lag in ("qnm1", "qnm2") for v in state_names]]
const adaptive = !isempty(ARGS) && first(ARGS) == "--amr"
forest(dir, i) = joinpath(dir, i == 0 ? "sphere_grid_ho.p4est" : @sprintf("sphere_%04d.p4est", i))

# Compare by global element and VTK corner, independent of the reader's node map.
function frame(dir, index, ranks, step)
    files = _sphere_pieces(dir, index)
    @test length(files) == ranks
    nelem = sum(last(read_vtu_cell_data(file, String[])) for file in files) ÷ 16
    if adaptive
        @test isfile(forest(dir,index))
        @test nelem >= 26968
    else
        @test nelem == 26968
    end
    seen = falses(nelem)
    out = Array{Float64}(undef, 25, nelem, 3 + length(fields))
    for file in files
        meta, _ = read_vtu_point_data(file, ["TimeValue","restart_nparts","restart_nop",
                                            "dsgs_nhist","dsgs_dt"]; field_data=true)
        @test only(meta["TimeValue"]) == 100step
        @test only(meta["restart_nparts"]) == ranks
        @test only(meta["restart_nop"]) == 4
        @test only(meta["dsgs_nhist"]) == step + 1
        @test only(meta["dsgs_dt"]) == 100.0
        c, nc = read_vtu_cell_data(file, ["gel_id"])
        gids = Int.(c["gel_id"][1:16:end])
        @test repeat(gids; inner=16) == c["gel_id"]
        @test allunique(gids) && !any(seen[gids])
        seen[gids] .= true
        conn = reshape(_vtu_connectivity(file, 4nc), 4, 16, :) .+ 1
        # First corners, east edge, north edge, then the far corner.
        nodes = vcat(conn[1,:,:], conn[2,4:4:16,:], conn[4,13:16,:], conn[3,16:16,:])
        data, n = read_vtu_point_data(file, [fields; "__coords__"])
        @test sort!(unique(vec(nodes))) == 1:n
        xyz = reshape(data["__coords__"], 3, :)
        for d in 1:3
            out[:,gids,d] = xyz[d,nodes]
        end
        for (v,k) in enumerate(fields)
            out[:,gids,v+3] = data[k][nodes]
        end
    end
    @test all(seen) && all(isfinite,out)
    @test maximum(abs.(sqrt.(sum(abs2, view(out,:,:,1:3); dims=3)) .- 6.37122e6)) < 1e-6
    @test minimum(@view out[:,:,8]) > 0
    @test out[:,:,8] == out[:,:,4] ./ 0.015
    return out
end

function compare(dirs)
    length(dirs) == 4 || error("Expected continuous4 restart1 restart4 restart8 output directories")
    prev2 = frame(first(dirs), 2, 4, 2)[:,:,4:7]
    prev1 = frame(first(dirs), 3, 4, 3)[:,:,4:7]
    for step in 4:8
        ref = frame(first(dirs), step, 4, step)
        for (lag, values, columns) in ((1,prev1,12:15), (2,prev2,16:19))
            if !adaptive || read(forest(first(dirs),step)) == read(forest(first(dirs),step-lag))
                @test ref[:,:,columns] == values
            end
        end
        if adaptive
            @test size(ref,2) > 26968
            step in (5,7) && @test size(ref,2) != size(prev1,2)
        end
        @test maximum(abs, @view(ref[:,:,9:11])) > 0
        for (dir, ranks) in zip(dirs[2:end], (1,4,8))
            trial = frame(dir, step-4, ranks, step)
            if adaptive
                @test isequal(read(forest(first(dirs),step)), read(forest(dir,step-4)))
            end
            @test size(ref) == size(trial)
            err = [maximum(abs, view(trial,:,:,k) .- view(ref,:,:,k)) for k in axes(ref,3)]
            println("t=$(100step) ranks=$ranks max |Δh|=$(err[8]) max |Δvelocity|=$(maximum(err[9:11])) max |Δq|=$(maximum(err[4:7])) max |Δhistory|=$(maximum(err[12:19]))")
            @test maximum(err[1:3]) < 1e-6
            @test maximum(err[4:7]) < 1e-11
            @test err[8] < 1e-9
            @test maximum(err[9:11]) < 1e-11
            @test maximum(err[12:19]) < 1e-11
        end
        prev2, prev1 = prev1, ref[:,:,4:7]
    end
end

@testset "North Atlantic shell restart" begin
    compare(adaptive ? ARGS[2:end] : ARGS)
end
