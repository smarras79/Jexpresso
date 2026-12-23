# julia --project=. test/test_sphere_restart.jl (also under mpiexec -n 2)
using Test, MPI, WriteVTK
import Jexpresso as JE

MPI.Initialized() || MPI.Init()
const comm = MPI.COMM_WORLD
const rank = MPI.Comm_rank(comm)
const nranks = MPI.Comm_size(comm)
const directory = MPI.bcast(rank == 0 ? mktempdir() : "", 0, comm)
const vars = ("phi", "phiu", "phiv", "phiw")

# Two rows of subcells per spectral element expose transposed i,j traversal.
function strip(gids)
    xs = sort!(unique!([2g+i for g in gids for i in 0:2]))
    xindex = Dict(x=>i for (i,x) in enumerate(xs))
    coords = hcat(([x, y, sqrt(400.0-x^2-y^2)] for y in 0:2 for x in xs)...)
    conn = [xindex[2g+i] + j*length(xs) for g in gids, i in 0:2, j in 0:2, k in 1:1]
    global_ids = [x + 11*y for y in 0:2 for x in xs]
    owner(x) = mod(max(1, cld(x, 2)-1)-1, nranks)
    (; ngl=3, nsd=2, gnelem=4, nelem=length(gids), npoin=size(coords,2),
       SD=JE.NSD_2D(), ip2gip=global_ids, gip2owner=[owner(x) for y in 0:2 for x in xs],
       el2gel=gids, coords, connijk=conn)
end

state(m, lag=0) = [m.coords[1,i] + 100 * m.coords[2,i] + v + 1000 * lag for i in 1:m.npoin, v in 1:4]

function write_frame(parts; bad=:none)
    rank == 0 && begin
        stem = joinpath(directory, "sphere_0001")
        names = String[]
        for (p, gids) in enumerate(parts)
            m = strip(gids)
            cells = [MeshCell(VTKCellTypes.VTK_QUAD,
                              [m.connijk[e,i,j,1],m.connijk[e,i+1,j,1],
                               m.connijk[e,i+1,j+1,1],m.connijk[e,i,j+1,1]])
                     for e in 1:m.nelem for j in 1:2 for i in 1:2]
            file = length(parts)==1 ? stem : stem*"_$p"
            push!(names, basename(file)*".vtu")
            p == 2 && bad === :z && (m.coords[3,1] += 1)
            vtk_grid(file, m.coords, cells; compress=false) do vtk
                vtk["TimeValue",VTKFieldData()] = p == 2 && bad === :time ? 42.0 : 40.0
                vtk["restart_nparts",VTKFieldData()] = Float64(length(parts))
                for (k, name) in enumerate(vars)
                    vtk[name,VTKPointData()] = state(m)[:,k]
                end
                bad === :legacy && return
                vtk["restart_nop",VTKFieldData()] = 2.0
                vtk["gel_id",VTKCellData()] = repeat(Float64.(gids); inner=4)
                p == 2 && bad === :partial && return
                history = (qnm1=state(m,1), qnm2=state(m,2), nhist=5, h=10.0)
                p == 2 && bad === :nan && (history.qnm2[1,1] = NaN)
                p == 2 && bad === :conflict && (history.qnm1[1,2] += 1)
                JE._write_sphere_history!(vtk, history)
            end
        end
        if length(parts)>1
            open(stem * ".pvtu","w") do io
                for name in reverse(names)
                    println(io, "<Piece Source=\"$name\"/>")
                end
            end
        end
    end
    MPI.Barrier(comm)
end

function load_frame(m)
    inputs = Dict{Symbol,Any}(:lvisc=>true, :visc_model=>JE.DSGS_SW(),
        :restart_sphere_input_dir=>directory, :restart_sphere_iout=>1)
    q = (; qn=zeros(m.npoin,4))
    JE.read_sphere_shallow_water_vtk_restart!(q,m,inputs)
    @test inputs[:tinit] == 40.0
    @test q.qn == state(m)
    return get(inputs, :_sphere_dsgs_history, nothing)
end

@testset "Spherical VTK restart" begin
    mesh = strip(collect(rank+1:nranks:4))
    parts = [[4,1],[2],[3]]
    for pieces in ([[2,4,1,3]], parts)
        write_frame(pieces)
        h = load_frame(mesh)
        @test h.nhist == 5 && h.h == 10.0
        @test h.qnm1 == state(mesh,1)
        @test h.qnm2 == state(mesh,2)
        MPI.Barrier(comm)
    end
    write_frame(parts; bad=:legacy)
    @test isnothing(load_frame(mesh))
    for bad in (:z, :time, :partial, :nan, :conflict)
        MPI.Barrier(comm)
        write_frame(parts; bad)
        @test_throws ErrorException load_frame(mesh)
    end
    MPI.Barrier(comm)
    write_frame([[1,2],[2,4]])
    @test_throws ErrorException load_frame(mesh)
end
