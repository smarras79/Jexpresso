#---------------------------------------------------------------------------------
# test/test_mesh_partition.jl — the two cell partitions of a gmsh grid must give
# the SAME discretization.
#
#   mpiexec -n 8 julia --project=. test/test_mesh_partition.jl
#
# (any rank count works; from a Julia session,
#  `using MPI; run(`$(mpiexec()) -n 8 $(Base.julia_cmd()[1]) --project=. test/test_mesh_partition.jl`)`.)
#
# :lxy_partition only decides which rank integrates which cell of a gmsh grid:
# true cuts the grid into x-y columns, false cuts it along a Morton curve the
# way p4est partitions a forest. With continuous Galerkin and a complete
# direct stiffness summation every assembled nodal quantity is the sum over
# the elements around the node, whoever integrates them, so the two partitions
# must produce the same discretization to round-off. The global ids of the
# high-order nodes are offset by a partition-dependent count, so the two are
# compared node by node through the node POSITIONS (matched to 1 mm, on a grid
# whose closest nodes are 11 m apart).
#
# Before the fix, :lxy_partition => false gave each rank a layer of ghost cells
# on top of the cells it owns, and Jexpresso integrated them as elements: on 4
# ranks this grid's 4593 elements became 4954, its 414 coast edges 428, its
# area came out 8.4% too large, and every assembled quantity near a partition
# cut was weighted by the number of copies of each element. A fluid at rest still had a zero RHS, so the run
# started cleanly and blew up once the wind had spun up a circulation. Each
# check below fails on that grid:
#
#   1. every element is an element of exactly ONE rank (count and global ids);
#   2. every boundary edge is on exactly one rank (the file has 414);
#   3. the assembled mass matrix, node by node, hence the basin area;
#   4. the mass-consistent coast normals of sphere_walls.jl, which are a sum
#      over the elements around a wall node that only cancels in the interior
#      if every element is counted once;
#   5. the assembled RHS (flux divergence, Coriolis, drag, viscosity) of a
#      FLOWING state, and the filtered state.
#
# The fixture is the North Atlantic 100 km grid that the NorthAtlanticTsunami
# and NorthAtlanticReducedGravity cases read: a curved shell with coastlines,
# with its 65N wall snapped onto the parallel as the NorthAtlanticReducedGravity
# deck does (:exact_geometry), so the snap's exchange between ranks is covered.
#---------------------------------------------------------------------------------

using Test
using Jexpresso
using Jexpresso: mod_mesh_mesh_driver, build_sphere_metrics, build_sphere_walls,
                 build_sphere_params, sphere_rhs!, sphere_filter!
using MPI
using Printf

MPI.Initialized() || MPI.Init()

const CASE_MSH = joinpath(@__DIR__, "..", "problems", "ShallowWater", "NorthAtlanticTsunami",
                          "north_atlantic_100km.msh")

# mod_inputs_user_inputs! reads three module globals that run.jl normally sets
# from the command line before it includes a case.
@eval Jexpresso begin
    parsed_equations           = "ShallowWater"
    parsed_equations_case_name = "NorthAtlanticReducedGravity"
    user_input_file            = "test/test_mesh_partition.jl"
end

# The case hooks (user_flux!, user_source!, initialize, ...) are ordinary
# functions that run.jl `include`s INTO the Jexpresso module; the RHS below
# calls them, so do what run.jl does.
const CASE_DIR = joinpath(@__DIR__, "..", "problems", "ShallowWater", "NorthAtlanticReducedGravity")
for _f in ("user_flux.jl", "user_source.jl", "user_bc.jl",
           "initialize.jl", "user_primitives.jl")
    Base.include(Jexpresso, joinpath(CASE_DIR, _f))
end

function basin_inputs(lxy::Bool)
    inputs = Dict{Symbol,Any}(
        :lread_gmsh           => true,
        :gmsh_filename        => CASE_MSH,
        :nop                  => 4,
        :interpolation_nodes  => "lgl",
        :backend              => Jexpresso.CPU(),
        :SOL_VARS_TYPE        => Jexpresso.TOTAL(),
        :initial_layer_depth  => 400.0,
        :lspherical_shell     => true,
        :sphere_radius        => 6.37122e6,
        :lproject_to_sphere   => true,
        :cubed_sphere_map     => :none,
        :sphere_metrics       => :curl_invariant,
        :lsphere_walls        => true,
        :sphere_wall_normals  => :consistent,
        :exact_geometry       => Dict("north" => (:latitude, 65.0)),   # as the deck
        :lvisc                => true,
        :μ                    => 300.0,
        :ivisc_equations      => [2, 3, 4],
        :lfilter              => true,
        :filter_alpha         => 0.05,
        :filter_order         => 8,
        :filter_kcut          => 2/3,
        :lgrid_only           => true,
        :lxy_partition        => lxy,
        :luse_mesh_cache      => false,   # always build: a cache would hide the partitioner
    )
    Jexpresso.mod_inputs_user_inputs!(inputs, 1)   # rank 1 => no banner spam
    inputs[:gmsh_filename]   = CASE_MSH
    inputs[:nop]             = 4
    inputs[:sphere_metrics]  = :curl_invariant
    inputs[:lxy_partition]   = lxy
    inputs[:luse_mesh_cache] = false
    return inputs
end

#
# Gather [x y z vals...] rows on rank 0, keyed by global id. A node shared by k
# ranks arrives k times; after the DSS every copy holds the complete sum, so the
# copies are compared (each column relative to its largest magnitude) and one is
# kept. Returns the Dict (empty on the other ranks) and that worst disagreement.
#
function gather_rows(gids::AbstractVector{<:Integer}, xyz::AbstractMatrix,
                     vals::AbstractMatrix, comm)
    rows   = hcat(Matrix{Float64}(xyz), Matrix{Float64}(vals))
    m      = size(rows, 2)
    counts = MPI.Allgather(Int32(length(gids)), comm)
    allg   = MPI.Gatherv!(collect(Int64, gids),
                          MPI.VBuffer(Vector{Int64}(undef, sum(counts)), counts), 0, comm)
    flat   = vec(permutedims(rows))                                    # row by row
    allv   = MPI.Gatherv!(flat,
                          MPI.VBuffer(Vector{Float64}(undef, m*sum(counts)), Int32.(m .* counts)), 0, comm)
    table  = Dict{Int64,Vector{Float64}}()
    worst  = 0.0
    if MPI.Comm_rank(comm) == 0
        scale = zeros(m)
        for k in eachindex(allg), c in 1:m
            scale[c] = max(scale[c], abs(allv[(k-1)*m + c]))
        end
        scale = max.(scale, floatmin(Float64))
        for (k, g) in enumerate(allg)
            row = allv[(k-1)*m+1:k*m]
            if haskey(table, g)
                worst = max(worst, maximum(abs.(row .- table[g]) ./ scale))
            else
                table[g] = row
            end
        end
    end
    return table, MPI.bcast(worst, 0, comm)
end

#
# Match the rows of two gathered tables by node position (within `tol` metres)
# and return (every node matched one to one, largest difference of the value
# columns relative to each column's largest magnitude).
#
function compare_by_position(a::Dict, b::Dict; tol = 1.0e-3)
    length(a) == length(b) || return (false, Inf)
    isempty(a) && return (true, 0.0)
    cell(r) = (floor(Int64, r[1]), floor(Int64, r[2]), floor(Int64, r[3]))   # 1 m bins
    bins = Dict{NTuple{3,Int64},Vector{Vector{Float64}}}()
    for r in values(b)
        push!(get!(bins, cell(r), Vector{Vector{Float64}}()), r)
    end
    m     = length(first(values(a)))
    scale = zeros(m)
    for r in values(a), c in 4:m
        scale[c] = max(scale[c], abs(r[c]))
    end
    scale = max.(scale, floatmin(Float64))
    worst = 0.0
    used  = Set{UInt64}()
    for r in values(a)
        (i, j, k) = cell(r)
        hit = nothing
        for di in -1:1, dj in -1:1, dk in -1:1, q in get(bins, (i+di, j+dj, k+dk), ())
            if sqrt((q[1]-r[1])^2 + (q[2]-r[2])^2 + (q[3]-r[3])^2) < tol
                hit = q
                break
            end
        end
        hit === nothing && return (false, Inf)
        push!(used, objectid(hit))
        for c in 4:m
            worst = max(worst, abs(r[c] - hit[c])/scale[c])
        end
    end
    return (length(used) == length(b), worst)
end

#
# Everything one partition produces that the other must reproduce.
#
function discretize(lxy::Bool, nparts, distribute, comm)
    rank   = MPI.Comm_rank(comm)
    inputs = basin_inputs(lxy)
    mesh, _ = mod_mesh_mesh_driver(inputs, nparts, distribute)
    npoin  = Int(mesh.npoin)
    nelem  = Int(mesh.nelem)
    gips   = @view mesh.ip2gip[1:npoin]

    out = Dict{Symbol,Any}()
    out[:nelem_sum]  = MPI.Allreduce(nelem, MPI.SUM, comm)
    out[:gnelem]     = Int(mesh.gnelem)
    out[:nbdy_sum]   = MPI.Allreduce(Int(mesh.nedges_bdy), MPI.SUM, comm)
    elgids, _        = gather_rows(collect(Int64, mesh.el2gel[1:nelem]), zeros(nelem, 3), zeros(nelem, 1), comm)
    allel            = MPI.Allgather(Int32(nelem), comm)
    out[:nelem_ids]  = MPI.bcast(length(elgids), 0, comm)     # distinct global element ids
    out[:nelem_max]  = maximum(allel)
    out[:nelem_min]  = minimum(allel)

    metrics = build_sphere_metrics(mesh, inputs; verbose = false)
    owned   = [ip for ip = 1:npoin if mesh.gip2owner[ip] == rank]
    out[:area]   = MPI.Allreduce(sum(@view(metrics.M[owned]); init = 0.0), MPI.SUM, comm)
    xyz     = permutedims(mesh.coords[:, 1:npoin])
    out[:M], out[:M_copies] = gather_rows(gips, xyz, reshape(metrics.M[1:npoin], :, 1), comm)

    walls = build_sphere_walls(mesh, inputs; verbose = false, metrics = metrics)
    wnodes = walls === nothing ? Int[] : walls.nodes
    wnorm  = walls === nothing ? zeros(0, 3) : permutedims(walls.normal)
    # The sign of a wall normal is irrelevant (m·n̂ n̂ removes the same part), so
    # compare a canonical orientation: the largest component made positive.
    for j in axes(wnorm, 1)
        c = argmax(abs.(wnorm[j, :]))
        wnorm[j, c] < 0 && (wnorm[j, :] .*= -1)
    end
    out[:normal], out[:normal_copies] = gather_rows(mesh.ip2gip[wnodes], xyz[wnodes, :], wnorm, comm)
    corners = walls === nothing ? Int[] : walls.corners
    out[:corners], _ = gather_rows(mesh.ip2gip[corners], xyz[corners, :], zeros(length(corners), 1), comm)

    # A flowing state, defined pointwise so that it is the same on every
    # partition: a smooth thickness anomaly and a solid-body rotation about a
    # tilted axis (tangent to the shell by construction).
    q   = Jexpresso.initialize(mesh.SD, 0, mesh, inputs, mktempdir(), Float64)
    R   = mesh.radius
    ax  = (0.3, -0.5, 0.81) ./ sqrt(0.3^2 + 0.5^2 + 0.81^2)
    U   = 0.4                                            # m/s
    gp  = 0.015
    for ip = 1:npoin
        x, y, z = mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip]
        h  = 400.0 + 60.0*sin(3.0*x/R)*cos(2.0*y/R + 0.4) + 25.0*z/R
        φ  = gp*h
        u  = U .* (ax[2]*z - ax[3]*y, ax[3]*x - ax[1]*z, ax[1]*y - ax[2]*x) ./ R
        q.qn[ip, 1] = φ
        q.qn[ip, 2] = φ*u[1]; q.qn[ip, 3] = φ*u[2]; q.qn[ip, 4] = φ*u[3]
    end
    sp  = build_sphere_params(mesh, metrics, inputs; neqs = q.neqs)
    RHS = zeros(Float64, npoin, q.neqs + 1)
    sphere_rhs!(RHS, q.qn, q.qe, mesh, metrics, sp, inputs[:SOL_VARS_TYPE])
    out[:rhs], out[:rhs_copies] = gather_rows(gips, xyz, RHS[1:npoin, 1:q.neqs], comm)

    qf = copy(q.qn)
    sphere_filter!(qf, mesh, metrics, sp)
    out[:filt], out[:filt_copies] = gather_rows(gips, xyz, qf[1:npoin, 1:q.neqs], comm)

    return out
end


let distribute = Jexpresso.je_partition(MPI.COMM_WORLD)

    comm   = MPI.COMM_WORLD
    rank   = MPI.Comm_rank(comm)
    nparts = MPI.Comm_size(comm)
    isfile(CASE_MSH) || error("missing $CASE_MSH — it ships with the NorthAtlanticTsunami case")

    # What the file itself says.
    nquad = 0; nline = 0
    if rank == 0
        lines = readlines(CASE_MSH)
        i = findfirst(==("\$Elements"), lines)
        for l in lines[i+2:i+1+parse(Int, lines[i+1])]
            t = split(l)[2]
            t == "3" && (nquad += 1)
            t == "1" && (nline += 1)
        end
    end
    nquad = MPI.bcast(nquad, 0, comm); nline = MPI.bcast(nline, 0, comm)

    rank == 0 && @info "North Atlantic basin on $nparts MPI rank(s): $nquad elements, $nline boundary edges"

    res = Dict{Bool,Dict{Symbol,Any}}()
    for lxy in (true, false)
        name = lxy ? "x-y columns" : "p4est"
        res[lxy] = discretize(lxy, nparts, distribute, comm)
        r = res[lxy]
        @testset "$name partition on $nparts rank(s)" begin
            rank == 0 && @printf(" #   %-11s elements Σ = %d (distinct %d, %d to %d per rank) ; coast edges Σ = %d ; area = %.10e\n",
                                 name, r[:nelem_sum], r[:nelem_ids], r[:nelem_min], r[:nelem_max],
                                 r[:nbdy_sum], r[:area])
            @test r[:gnelem]    == nquad
            @test r[:nelem_sum] == nquad        # 1. no element on two ranks ...
            @test r[:nelem_ids] == nquad        #    ... and none missing
            @test r[:nbdy_sum]  == nline        # 2.
            # after the DSS every copy of a shared node holds the same value
            @test r[:M_copies]      < 1.0e-13
            @test r[:normal_copies] < 1.0e-13
            @test r[:rhs_copies]    < 1.0e-12
            @test r[:filt_copies]   < 1.0e-13
        end
    end

    # The p4est partition balances this basin; the x-y bins do not.
    if nparts > 1
        @test res[false][:nelem_max] - res[false][:nelem_min] <= 1
    end

    @testset "x-y columns and p4est give the same discretization ($nparts rank(s))" begin
        a, b = res[true], res[false]
        darea = abs(a[:area] - b[:area])/abs(a[:area])
        sM, dM = compare_by_position(a[:M], b[:M])
        sN, dN = compare_by_position(a[:normal], b[:normal])
        sC, _  = compare_by_position(a[:corners], b[:corners])
        sR, dR = compare_by_position(a[:rhs], b[:rhs])
        sF, dF = compare_by_position(a[:filt], b[:filt])
        if rank == 0
            @printf(" #   area          rel diff %.2e\n", darea)
            @printf(" #   mass matrix   same nodes %s, worst rel diff %.2e\n", sM, dM)
            @printf(" #   coast normals same nodes %s, worst diff %.2e (%d wall nodes, %d corners)\n",
                    sN, dN, length(a[:normal]), length(a[:corners]))
            @printf(" #   RHS           same nodes %s, worst rel diff %.2e\n", sR, dR)
            @printf(" #   filtered q    same nodes %s, worst rel diff %.2e\n", sF, dF)
        end
        @test darea < 1.0e-12               # 3.
        @test sM && dM < 1.0e-12
        @test sN && sC && dN < 1.0e-10      # 4.
        @test sR && dR < 1.0e-10            # 5.
        @test sF && dF < 1.0e-12
    end
end
