using Test, MPI, Jexpresso
using Jexpresso: SMAG, IMEX_ARK

MPI.Initialized() || MPI.Init()
include("../../problems/CompEuler/LESICP-imex/lesicp_inputs.jl")

@testset "LESICP production inputs" begin
    for id in 1:6
        c = lesicp_config("LESICP$id", Dict{String,String}())
        inputs = lesicp_inputs(c)
        @test c.grid == (id == 2 ? "128x128x60" : "64x64x60")
        @test inputs[:ode_solver] isa IMEX_ARK
        @test inputs[:Δt] == 0.2
        @test inputs[:les_filter_width] == :geometric
        @test inputs[:lwall_damping] == (id in (2, 4))
        @test inputs[:imex_rtol] == (id in (2, 4) ? 1e-6 : 1e-4)
        @test inputs[:lfilter_upper] == (id <= 4)
        @test inputs[:filter_basis] == (id <= 4 ? "hierarchical" : "orthogonal_xy")
        @test !inputs[:lrestart_vtk]
    end
    for (id, frame) in ((2, 3), (4, 9))
        env = Dict("DBG_RESTART_VTK"=>"true", "DBG_RESTART_IOUT"=>string(frame),
                   "DBG_RESTART_DIR"=>"previous/output")
        inputs = lesicp_inputs(lesicp_config("LESICP$id", env))
        @test inputs[:lrestart_vtk]
        @test inputs[:restart_vtk_iout] == frame
        @test inputs[:restart_vtk_input_dir] == "previous/output"
    end
end

@testset "SGS wall distance" begin
    # Two interleaved columns on a 100 m ridge.
    mesh = (SD=Jexpresso.NSD_3D(), coords=[0. 1 0 1; 0 0 0 0; 0 100 4 105])
    comm = MPI.COMM_SELF
    @test Jexpresso.sgs_wall_distance(mesh, Dict(), comm) == [2, 100, 4, 105]
    cfg = Dict{Symbol,Any}(:lwarp=>true, :lxy_partition=>true)
    @test Jexpresso.sgs_wall_distance(mesh, cfg, comm) == [2, 2, 4, 5]
    cfg[:wall_zfloor_frac] = 1.0
    @test Jexpresso.sgs_wall_distance(mesh, cfg, comm) == [4, 4, 4, 5]
end
