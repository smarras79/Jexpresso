#=============================================================================
 crash_guard.jl -- catch a blow-up on every rank at once, dump the last good
 state and the offending nodes, then abort instead of hanging.

 Without it, SciMLBase's "Instability detected" only stops the ranks that see
 a NaN; the others wait forever in the next collective and the job hangs until
 its time limit.

 INPUT (user_inputs.jl)
     :lcrash_guard => true          # default false
     :crash_guard_inject_at => t    # test only: put a NaN into rank 0's state at time t

 Every step (DiscreteCallback in time_loop!) each rank checks its state for
 non-finite values and, with TOTAL variables, ρ ≤ 0; one MPI.Allreduce makes the
 result global. The state at the end of the previous step is kept in memory.
 On a hit, all ranks
   1. write that last good state as a normal VTK snapshot iter_99990 (plus the
      p4est forest with AMR) in <output_dir>. Fields computed from the
      conserved variables (ρ, u, v, w, hl, qt, qp, perturbations) are those of
      the last good step; T, qn and pressure come from the microphysics arrays,
      i.e. from the failing step;
   2. ranks with bad nodes write crash_report_rank<r>.txt: per node (first 200)
      coordinates, global id, the elements holding it with their AMR level,
      whether it is a hanging child node, and all conserved variables at the
      last good and at the failing step; rank 0 writes crash_summary.txt;
   3. MPI.Abort.
=============================================================================#

mutable struct CrashGuard
    uprev ::Vector{Float64}
    tprev ::Float64
    valid ::Bool
end
CrashGuard() = CrashGuard(Float64[], NaN, false)

# local check: any non-finite value, or ρ ≤ 0 (TOTAL variables: u[1:npoin] is ρ)
function crash_guard_bad(u, npoin, ltotal::Bool)
    @inbounds for i in eachindex(u)
        isfinite(u[i]) || return true
    end
    if ltotal
        @inbounds for ip in 1:npoin
            u[ip] > 0 || return true
        end
    end
    return false
end

function crash_guard_bad_nodes(u, npoin, neqs, ltotal::Bool)
    bad = Int[]
    for ip in 1:npoin
        b = ltotal && !(u[ip] > 0)
        for ieq in 1:neqs
            isfinite(u[(ieq-1)*npoin + ip]) || (b = true)
        end
        b && push!(bad, ip)
    end
    return bad
end

function write_crash_report(params, u, uprev, t, tprev, ltotal, outdir; maxnodes = 200)
    comm  = MPI.COMM_WORLD
    rank  = MPI.Comm_rank(comm)
    mesh  = params.mesh
    npoin = mesh.npoin
    neqs  = params.neqs
    bad   = crash_guard_bad_nodes(u, npoin, neqs, ltotal)

    counts = MPI.Gather(Int32(length(bad)), 0, comm)
    if rank == 0
        open(joinpath(outdir, "crash_summary.txt"), "w") do io
            println(io, "crash guard: last good step t = $tprev, failing step t = $t")
            println(io, "ranks with bad nodes (rank => count): ",
                    join(["$(r-1) => $(counts[r])" for r in eachindex(counts) if counts[r] > 0], ", "))
            println(io, "last good state: iter_99990.pvtu; per-rank details: crash_report_rank<r>.txt")
        end
    end
    isempty(bad) && return nothing

    # elements holding each bad node, and hanging child nodes (non-coincident nodes of hanging facets)
    holders = Dict{Int, Vector{Int}}(ip => Int[] for ip in bad)
    conn = mesh.connijk
    for e in 1:mesh.nelem, k in 1:mesh.ngl, j in 1:mesh.ngl, i in 1:mesh.ngl
        ip = Int(conn[e,i,j,k])
        haskey(holders, ip) && !(e in holders[ip]) && push!(holders[ip], e)
    end
    hanging = Set{Int}()
    if size(mesh.IPc_list, 2) > 0
        for idx in axes(mesh.IPc_list, 2), i in axes(mesh.IPc_list, 1)
            mesh.IPc_list[i,idx] != mesh.IPp_list[i,idx] && push!(hanging, Int(mesh.IPc_list[i,idx]))
        end
    end
    ngl2 = mesh.ngl^2
    for idx in axes(mesh.IPc_list_pg, 2), i in axes(mesh.IPc_list_pg, 1)
        ipc = Int(mesh.IPc_list_pg[i,idx])
        mesh.ip2gip[ipc] != mesh.pgip_ghost[(idx-1)*ngl2 + i] && push!(hanging, ipc)
    end

    gid(ip) = length(mesh.ip2gip) >= ip ? Int(mesh.ip2gip[ip]) : ip
    open(joinpath(outdir, "crash_report_rank$(rank).txt"), "w") do io
        println(io, "# rank $rank: $(length(bad)) bad nodes (showing $(min(length(bad), maxnodes))); t_prev = $tprev, t = $t")
        println(io, "# per node: x y z gip hanging | elements(ad_lvl) | u_prev[1:$neqs] | u[1:$neqs]")
        for ip in bad[1:min(end, maxnodes)]
            els = join(["$(e)($(mesh.ad_lvl[e]))" for e in holders[ip]], ",")
            up  = length(uprev) == length(u) ?
                  join([string(uprev[(ieq-1)*npoin + ip]) for ieq in 1:neqs], " ") : "n/a (first step after a re-mesh)"
            un  = join([string(u[(ieq-1)*npoin + ip]) for ieq in 1:neqs], " ")
            println(io, "$(mesh.x[ip]) $(mesh.y[ip]) $(mesh.z[ip]) $(gid(ip)) $(ip in hanging) | $els | $up | $un")
        end
    end
    return nothing
end
