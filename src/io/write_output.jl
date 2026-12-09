using WriteVTK
using P4est_wrapper

include("./plotting/jeplots.jl")

#------------------------------------------------------------------
# Write PVD file for ParaView time series
#------------------------------------------------------------------
function init_pvd_file(path)
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\"?>")
        println(io, "<VTKFile type=\"Collection\" version=\"0.1\">")
        println(io, "  <Collection>")
        println(io, "  </Collection>")
        println(io, "</VTKFile>")
    end
end

function append_pvd_entry(path, time, filename)
    lines = readlines(path)
    insert_pos = length(lines) - 1  # insert before last 2 lines
    insert!(lines, insert_pos, "    <DataSet timestep=\"$time\" file=\"$filename\"/>")
    open(path, "w") do io
        for line in lines
            println(io, line)
        end
    end
end

"""
    read_pvd_last_entry(pvd_path) -> (last_time::Float64, last_iout::Int)

Return the simulation time and output index of the last `<DataSet>` entry
in a `simulation.pvd` file.  Used to auto-configure VTK restarts.
"""
function read_pvd_last_entry(pvd_path::String)
    last_time = NaN
    last_iout = -1
    for line in readlines(pvd_path)
        m = match(r"timestep=\"([^\"]+)\"[^>]*file=\"iter_(\d+)\.pvtu\"", line)
        if m !== nothing
            last_time = parse(Float64, m[1])
            last_iout = parse(Int,     m[2])
        end
    end
    isnan(last_time) && error("No DataSet entries found in $pvd_path")
    return last_time, last_iout
end

#------------------------------------------------------------------
# Callback for missing user_uout!()
#------------------------------------------------------------------
function call_user_uout(uout, u, qe, mp, ET, npoin, nvar, noutvar; μ_dsgs_pnode=nothing)

    if function_exists(@__MODULE__, :user_uout!)
        # JEXPRESSO_DEV_STORAGE=1: the microphysics fields live on the device and
        # user_uout! reads them per point on the host, so hand it a host view
        # (one D2H per field, output time only).  No-op for host allocation.
        mp = host_microphysics(mp)
        for ip=1:npoin
            user_uout!(ip, ET, @view(uout[ip,1:noutvar]), @view(u[ip,:]), @view(qe[ip,:]);
                       mp=mp, μ_dsgs_pnode=μ_dsgs_pnode)
        end
    else
        for ip=1:npoin
            callback_user_uout!(@view(uout[ip,1:noutvar]), @view(u[ip,1:nvar]))
        end
    end
end

@inline function callback_user_uout!(uout, usol)
    uout[1:end] = usol[1:end]
end

function function_exists(module_name::Module, function_name::Symbol)
    return isdefined(module_name, function_name) &&
           isa(getfield(module_name, function_name), Function) &&
           !isempty(methods(getfield(module_name, function_name)))
end
#------------------------------------------------------------------
# END Callback for missing user_uout!()
#------------------------------------------------------------------


function write_output(SD, sol::SciMLBase.LinearSolution, uaux, mesh::St_mesh,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::NONE;
                      nvar=1, qexact=zeros(1,nvar), case="")
    nothing
end

function write_output(SD, sol, uaux, t, iout,  mesh::St_mesh, mp,
                      connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::NONE;
                      nvar=1, qexact=zeros(1,nvar), case="",
                      μ_dsgs_pnode=nothing, schlieren=nothing,
                      Minv=nothing)   # the 2D PNG path hands it to user_plot_2d; ignored elsewhere
    nothing
end


function write_output(SD::NSD_1D, q::Array, t, iout, mesh::St_mesh, OUTPUT_DIR::String, inputs, varnames, outformat::PNG; nvar=1, qexact=zeros(1,nvar), case="")
    #OK
    nvar = length(varnames)
    qout = zeros(mesh.npoin)
    
    plot_results(SD, mesh, q[:], "initial", OUTPUT_DIR, varnames, inputs; iout=1, nvar=nvar, PT=nothing)
end

function write_output(SD::NSD_1D, sol, uaux, t, iout,  mesh::St_mesh, mp,
                      connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::PNG;
                      nvar=1, qexact=zeros(1,nvar), case="",
                      μ_dsgs_pnode=nothing, schlieren=nothing,
                      Minv=nothing)   # the 2D PNG path hands it to user_plot_2d; ignored elsewhere
        
    #
    # 1D PNG of q(t) from dq/dt = RHS
    #
    if (inputs[:plot_overlap])
        fig = nothing  # Plot figure will be created in plot_results!
        colors = ["Blue","Red","Green","Yellow","Black","Purple","Orange"]
        markers = [:circle, :rect, :diamond,:hexagon,:cross,:xcross,:utriangle,:dtriangle,:pentagon,:star4,:star8]
        p = []
        #for iout = 1:size(sol.t[:], 1)
            icolor = mod(iout,size(colors,1))+1
            color = colors[icolor]
            imarker = mod(iout,size(markers,1))+1
            marker = markers[imarker]
            title = string("sol.u at time ", t)
            if (inputs[:backend] == CPU())
                plot_results!(SD, mesh, sol, title, OUTPUT_DIR, varnames, inputs; iout=iout, nvar=nvar, fig=fig,color = color,p=p,marker=marker,PT=nothing)
            else
                uout = KernelAbstractions.allocate(CPU(),Float32, Int64(mesh.npoin))
                KernelAbstractions.copyto!(CPU(), uout, sol)
                plot_results!(SD, mesh, uout, title, OUTPUT_DIR, varnames, inputs; iout=iout, nvar=nvar, fig=fig,color = color,p=p,marker=marker,PT=nothing)
            end
        #end
    else
        #for iout = 1:size(sol.t[:], 1)
        title = @sprintf "t = %.4f" t
        # DSGS runs render the viscosity staircase as one more panel of
        # the same output time (the per-node broadcast is in μ_dsgs_pnode)
        μ_nodes = (μ_dsgs_pnode !== nothing && inputs[:backend] == CPU()) ? μ_dsgs_pnode : nothing
        # A case whose qoutvars differ from its solution variables (it
        # defines user_uout!, e.g. problems/MHD/brioWu1d: ρ, u, v, p, By from
        # the conserved (ρ, ρu, ρv, ρE, …)) gets those output variables
        # plotted, as the 2D writer does; otherwise the solution itself.
        if (isa(outvarnames, Tuple) || isa(outvarnames, String)) outvarnames = collect(outvarnames) end
        npoin_1d = mesh.npoin
        if inputs[:backend] == CPU() && outvarnames !== nothing && length(outvarnames) > 0 &&
           collect(outvarnames) != collect(varnames)
            noutvar = length(outvarnames)
            qout1d  = zeros(Float64, npoin_1d, noutvar)
            qe1d = (size(qexact, 1) == npoin_1d) ? qexact : zeros(Float64, npoin_1d, max(nvar, 1))
            call_user_uout(qout1d, uaux, qe1d, mp, inputs[:SOL_VARS_TYPE], npoin_1d, nvar, noutvar;
                           μ_dsgs_pnode=μ_dsgs_pnode)
            plot_results(SD, mesh, vec(qout1d), title, OUTPUT_DIR, outvarnames, inputs; iout=iout, nvar=noutvar, PT=nothing, μ_nodes=μ_nodes, t=t)
        elseif (inputs[:backend] == CPU())
                plot_results(SD, mesh, sol, title, OUTPUT_DIR, varnames, inputs; iout=iout, nvar=nvar, PT=nothing, μ_nodes=μ_nodes, t=t)
            else
                uout = KernelAbstractions.allocate(CPU(), TFloat, Int64(mesh.npoin*nvar))
                KernelAbstractions.copyto!(CPU(), uout, sol)
                convert_mesh_arrays_to_cpu!(SD, mesh, inputs)
                plot_results(SD, mesh, uout, title, OUTPUT_DIR, varnames, inputs; iout=iout, nvar=nvar, PT=nothing, μ_nodes=μ_nodes, t=t)
            end
        #end
    end
    MPI.Comm_rank(get_mpi_comm()) == 0 && println(string(" # Writing output to PNG file:", OUTPUT_DIR, "*.png ...  DONE ") )
end

function write_output(SD::NSD_2D, sol, uaux, t, iout,  mesh::St_mesh, mp,
                      connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::PNG;
                      nvar=1, qexact=zeros(1,nvar), case="",
                      μ_dsgs_pnode=nothing, schlieren=nothing, Minv=nothing)

    #
    # 2D PNG of q(t): one colored map per variable and output time.
    # inputs[:lplot_surf3d] selects the Spline2D-interpolated surface view
    # (plot_surf3d), otherwise the nodal point map (plot_triangulation) is
    # used -- the latter is the safer choice for solutions with kinks such
    # as the shallow water wet/dry front, where a global spline overshoots.
    #
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    if (inputs[:backend] == CPU())
        q = sol
    else
        q = KernelAbstractions.allocate(CPU(), TFloat, Int64(mesh.npoin*nvar))
        KernelAbstractions.copyto!(CPU(), q, sol)
        convert_mesh_arrays_to_cpu!(SD, mesh, inputs)
    end

    #
    # Render the OUTPUT variables (qoutvars, filled by the case's
    # user_uout!) exactly as the VTK writer does, so that a case can plot
    # derived quantities (velocity, pressure, temperature, ...) and not only
    # the conserved set. Cases without user_uout! get their solution
    # variables back unchanged (callback_user_uout!).
    #
    if (isa(outvarnames, Tuple) || isa(outvarnames, String)) outvarnames = collect(outvarnames) end
    qplot     = q
    nplot     = nvar
    plotnames = varnames
    if (inputs[:backend] == CPU())
        npoin   = mesh.npoin
        noutvar = length(outvarnames)
        qout    = zeros(Float64, npoin, noutvar)
        u2uaux!(uaux, q, nvar, npoin)
        call_user_uout(qout, uaux, qexact, mp, inputs[:SOL_VARS_TYPE], npoin, nvar, noutvar;
                       μ_dsgs_pnode=μ_dsgs_pnode)
        qplot     = vec(qout)
        nplot     = noutvar
        plotnames = outvarnames
    end

    # Silent per-variable PNGs want no screen workstation at all. Under MPI
    # only rank 0 renders, and a GR that tries to open a gksqt window there
    # (no display, a remote shell, a batch job) blocks rank 0 while the other
    # ranks wait at the next collective — the run looks hung right after
    # "Write initial condition". GKSwstype=100 (workstation "no output")
    # keeps the file export and drops the window; honour a user setting.
    if !get(inputs, :plot_matrix, true) && !haskey(ENV, "GKSwstype")
        ENV["GKSwstype"] = "100"
    end

    title = @sprintf("t = %.4f%s", t, string(get(inputs, :plot_time_unit, " s")))
    if (inputs[:lplot_surf3d])
        plot_surf3d(SD, mesh, qplot, title, OUTPUT_DIR;
                    iout=iout, nvar=nplot,
                    smoothing_factor=inputs[:smoothing_factor], varnames=plotnames)
    else
        # DSGS runs render the per-equation eddy viscosity as extra panels
        # of the same output time (the per-node broadcast is μ_dsgs_pnode).
        μ_nodes = (μ_dsgs_pnode !== nothing && inputs[:backend] == CPU()) ? μ_dsgs_pnode : nothing
        _dump_mu_nodes(OUTPUT_DIR, mesh, μ_nodes, iout)
        _dump_rsplit(OUTPUT_DIR, mesh, iout)
        plot_triangulation(SD, mesh, qplot, title, OUTPUT_DIR, inputs;
                           iout=iout, nvar=nplot, varnames=plotnames,
                           μ_nodes=μ_nodes, μ_names=varnames, Minv=Minv, t=t)
    end

    println_rank(string(" # writing ", OUTPUT_DIR, "/<var>-it", iout, ".png at t=", t, " s... DONE"); msg_rank = rank)
end



function write_output(SD, sol::SciMLBase.LinearSolution, uaux, mesh::St_mesh,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::VTK;
                      nvar=1, qexact=zeros(1,nvar), case="")

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    #
    # 2D VTK of x from Ax=b
    #    
    if (inputs[:backend] == CPU())

        title = @sprintf "Solution-Axb"
        write_vtk(SD, mesh, sol.u, uaux, nothing, 
                  nothing, nothing,
                  0.0, 0.0, 0.0, 0.0, title, OUTPUT_DIR, inputs,
                  varnames, outvarnames;
                  iout=1, nvar=nvar, qexact=qexact, case=case) 
        
    else
        u = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin*nvar)
        KernelAbstractions.copyto!(CPU(),u,sol.u)

        u_exact = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin,nvar+1)
        KernelAbstractions.copyto!(CPU(),u_exact,qexact)

        convert_mesh_arrays_to_cpu!(SD, mesh, inputs)        
        title = @sprintf "Solution"
        write_vtk(SD, mesh, u, "1", title, OUTPUT_DIR, inputs, varnames; iout=1, nvar=nvar, qexact=u_exact, case=case)
    end
    
    MPI.Comm_rank(get_mpi_comm()) == 0 && println(string(" # Writing output to VTK file:", OUTPUT_DIR, "*.pvtu ... DONE") )

end

function write_output(SD, sol, uaux, t, iout,  mesh::St_mesh, mp,
                      connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::VTK;
                      nvar=1, qexact=zeros(1,nvar), case="",
                      μ_dsgs_pnode=nothing, schlieren=nothing,
                      Minv=nothing)   # the 2D PNG path hands it to user_plot_2d; ignored elsewhere

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    title = @sprintf "final solution at t=%6.4f" iout
    if (inputs[:backend] == CPU())

        write_vtk(SD, mesh, sol, uaux, mp,
                  connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                  t, title, OUTPUT_DIR, inputs,
                  varnames, outvarnames;
                  iout=iout, nvar=nvar, qexact=qexact, case=case,
                  μ_dsgs_pnode=μ_dsgs_pnode, schlieren=schlieren)
        
    else
        #VERIFY THIS on GPU
        u = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin*(nvar+1))
        KernelAbstractions.copyto!(CPU(),u, u_sol)
        u_exact = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin,nvar+1)
        KernelAbstractions.copyto!(CPU(),u_exact,qexact)
        convert_mesh_arrays_to_cpu!(SD, mesh, inputs)
        write_vtk(SD, mesh, u, mp, t, title, OUTPUT_DIR, inputs, varnames; iout=iout, nvar=nvar, qexact=u_exact, case=case)
    end

    println_rank(string(" # writing ", OUTPUT_DIR, "/iter_", iout, ".pvtu at t=", t, " s... DONE"); msg_rank = rank )

end

function write_output(SD, sol, uaux, t, iout,  mesh::St_mesh, mp,
                    connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                    OUTPUT_DIR::String, inputs,
                    varnames, outvarnames,
                    outformat::NETCDF;
                    nvar=1, qexact=zeros(1,nvar), case="",
                    μ_dsgs_pnode=nothing, schlieren=nothing,
                    Minv=nothing)   # the 2D PNG path hands it to user_plot_2d; ignored elsewhere

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    title = @sprintf "final solution at t=%6.4f" iout
    if (inputs[:backend] == CPU())

        write_NetCDF(SD, mesh, sol, uaux, mp, 
                     connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                     t, title, OUTPUT_DIR, inputs,
                     varnames, outvarnames;
                     iout=iout, nvar=nvar, qexact=qexact, case=case) 

    else
        #VERIFY THIS on GPU
        u = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin*(nvar+1))
        KernelAbstractions.copyto!(CPU(),u, u_sol)
        u_exact = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin,nvar+1)
        KernelAbstractions.copyto!(CPU(),u_exact,qexact)
        convert_mesh_arrays_to_cpu!(SD, mesh, inputs)
        write_NetCDF(SD, mesh, u, uaux, mp, 
                     connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                     t, title, OUTPUT_DIR, inputs,
                     varnames, outvarnames;
                     iout=iout, nvar=nvar, qexact=u_exact, case=case)
    end

    println_rank(string(" # writing ", OUTPUT_DIR, "/iter_", iout, ".pvtu at t=", t, " s... DONE"); msg_rank = rank )

end

#------------
# VTK writer
#------------
#
# JEXPRESSO_DSGS_DUMP=1 writes the nodal DynSGS viscosity as plain numbers
# beside the figures: x y mu_1 ... mu_neqs, one line per node, one file per
# rank and output. A RENDERED field cannot separate an artefact of the data
# from an artefact of the renderer (a raster that samples fewer pixels than
# there are nodes, a ParaView interpolation of a per-element constant), and
# a pattern that a picture suggests has to be measured in the numbers before
# it is chased in the kernel.
#
# The companion of the nu dump: WHERE the residual that set nu came from.
# One line per element — its centroid, the normalized ratio, and the two
# halves of R at the node where that ratio peaked: the time difference and
# this element's own weak RHS per unit mass.
function _dump_rsplit(OUTPUT_DIR, mesh, iout)
    (_DSGS_RSPLIT[] && length(_DSGS_RR) == mesh.nelem) || return nothing
    try
        mkpath(OUTPUT_DIR)
        f = string(OUTPUT_DIR, "/rsplit-it", iout, "-rank",
                   MPI.Comm_rank(get_mpi_comm()), ".txt")
        ngl = mesh.ngl
        open(f, "w") do io
            println(io, "# xc yc ratio time_term space_term")
            for ie = 1:mesh.nelem
                xc = 0.0; yc = 0.0
                for j = 1:ngl, i = 1:ngl
                    ip = mesh.connijk[ie,i,j,1]
                    xc += mesh.coords[1,ip]; yc += mesh.coords[2,ip]
                end
                xc /= ngl*ngl; yc /= ngl*ngl
                println(io, xc, " ", yc, " ", _DSGS_RR[ie], " ", _DSGS_RT[ie], " ", _DSGS_RS[ie])
            end
        end
        @info " wrote $f"
    catch err
        @warn "could not dump the DynSGS residual split" exception=err
    end
    return nothing
end

function _dump_mu_nodes(OUTPUT_DIR, mesh, μ_nodes, iout)
    (μ_nodes !== nothing && get(ENV, "JEXPRESSO_DSGS_DUMP", "") == "1") || return nothing
    try
        mkpath(OUTPUT_DIR)
        f = string(OUTPUT_DIR, "/mu_nodes-it", iout, "-rank",
                   MPI.Comm_rank(get_mpi_comm()), ".txt")
        npoin = min(mesh.npoin, size(μ_nodes, 1))
        open(f, "w") do io
            println(io, "# x y ", join(string.("mu_", 1:size(μ_nodes, 2)), " "))
            for ip = 1:npoin
                print(io, mesh.coords[1,ip], " ", mesh.coords[2,ip])
                for ieq = 1:size(μ_nodes, 2); print(io, " ", μ_nodes[ip, ieq]); end
                println(io)
            end
        end
        @info " wrote $f"
    catch err
        @warn "could not dump the nodal DynSGS viscosity" exception=err
    end
    return nothing
end

function write_vtk(SD::NSD_2D, mesh::St_mesh, q::Array, qaux::Array, mp,
                   connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                   t, title::String, OUTPUT_DIR::String, inputs, varnames, outvarnames;
                   iout=1, nvar=1, qexact=zeros(1,nvar), case="",
                   μ_dsgs_pnode=nothing, schlieren=nothing)

    if (isa(varnames, Tuple)    || isa(varnames, String) )   varnames    = collect(varnames) end
    if (isa(outvarnames, Tuple) || isa(outvarnames, String)) outvarnames = collect(outvarnames) end
    
    nvar     = size(varnames, 1)
    noutvar  = size(outvarnames,1) #max(nvar, size(outvarnames,1))
    new_size = size(@view(mesh.coords[1,:]),1)

    npoin          = mesh.npoin
    nelem          = mesh.nelem
    nelem_semi_inf = mesh.nelem_semi_inf
    ngl            = mesh.ngl
    ngr            = mesh.ngr
    
    #
    # PERF: ONE allocation per sub-element instead of three. This list used to be
    # built by a comprehension and then have every entry overwritten in the loop
    # below, and each overwrite allocated again for the `subelem[isel, :]` slice.
    # write_vtk runs once per output snapshot, so on a 100-element nop=4 grid that
    # was ~4800 throw-away allocations per file. `subelem` itself was write-only.
    #
    ncells = nelem*(ngl-1)^2 + nelem_semi_inf*(ngl-1)*(ngr-1)
    cells  = Vector{typeof(MeshCell(VTKCellTypes.VTK_QUAD, Int64[1, 2, 4, 3]))}(undef, ncells)
    
    isel = 1
    for iel = 1:nelem
        for i = 1:ngl-1
            for j = 1:ngl-1
                ip1 = mesh.connijk[iel,i,j]
                ip2 = mesh.connijk[iel,i+1,j]
                ip3 = mesh.connijk[iel,i+1,j+1]
                ip4 = mesh.connijk[iel,i,j+1]
cells[isel] = MeshCell(VTKCellTypes.VTK_QUAD, Int64[ip1, ip2, ip3, ip4])
                
                isel = isel + 1
            end
        end
    end

    for iel = 1:nelem_semi_inf
        for i = 1:ngl-1
            for j = 1:ngr-1
                ip1 = mesh.connijk_lag[iel,i,j]
                ip2 = mesh.connijk_lag[iel,i+1,j]
                ip3 = mesh.connijk_lag[iel,i+1,j+1]
                ip4 = mesh.connijk_lag[iel,i,j+1]
cells[isel] = MeshCell(VTKCellTypes.VTK_QUAD, Int64[ip1, ip2, ip3, ip4])
                
                isel = isel + 1
            end
        end
    end

    #
    # Fetch user-defined diagnostic vars or take them from the solution vars:
    #
    qout = zeros(Float64, npoin, noutvar)
    u2uaux!(qaux, q, nvar, npoin)
    call_user_uout(qout, qaux, qexact, mp, inputs[:SOL_VARS_TYPE], npoin, nvar, noutvar;
                   μ_dsgs_pnode=μ_dsgs_pnode)


    #
    # Write solution to vtk:
    #
    fout_name = string(OUTPUT_DIR, "/iter_", iout)
    vtkfile = map(mesh.parts) do part
        vtkf = pvtk_grid(fout_name,
                         mesh.coords[1, 1:mesh.npoin],
                         mesh.coords[2, 1:mesh.npoin],
                         mesh.coords[2, 1:mesh.npoin]*TFloat(0.0),
                         cells,
                         compress=false;
                         part=part, nparts=mesh.nparts, ismain=(part==1))
        vtkf["part", VTKCellData()] = ones(isel -1) * part

        # Simulation time of this snapshot. The file name only carries the
        # output counter (iter_1, iter_2, ...), so without this the physical
        # time is not recoverable from the output alone. "TimeValue" is the
        # name ParaView looks for; tools/plot_orszag_tang.jl reads it back to
        # match a snapshot to a requested time.
        vtkf["TimeValue", VTKFieldData()] = t

        for ivar = 1:noutvar
            idx = (ivar - 1)*npoin
            vtkf[string(outvarnames[ivar]), VTKPointData()] = @view(qout[1:npoin,ivar])
        end
        # log10 fields, as the PNG writer renders them (:plot_log10, floored
        # at 1e-300): one extra field log10_<var> per listed variable, next
        # to the linear one, so ParaView shows the decades the literature
        # plots (the flux-emergence cases: ρ, p, β over eight decades).
        for var in get(inputs, :plot_log10, String[])
            ivar = findfirst(==(string(var)), string.(outvarnames))
            ivar === nothing && continue
            vtkf[string("log10_", var), VTKPointData()] = log10.(max.(@view(qout[1:npoin,ivar]), 1.0e-300))
        end

        # DynSGS: write the per-equation eddy viscosity actually applied on
        # this step, one field per equation, named after the solution
        # variable it damps (mu_dsgs_ρu, mu_dsgs_Bx, ...). These are the
        # per-element coefficients broadcast to nodes by
        # broadcast_dsgs_to_nodes!, so they are piecewise constant per
        # element by construction.
        #
        # NOTE the coefficients are not all in the same units: the momentum
        # and energy slots carry the DYNAMIC coefficient ρ̄·μ (because their
        # primitives are u, v, w, T) while the magnetic and ψ slots carry
        # the KINEMATIC μ as a turbulent resistivity. Compare a slot against
        # itself over time, not against a different slot.
        #
        # A DynSGS-MHD run in its conserved form (:dsgs_conserved, e.g. the
        # flux-emergence cases) gives every slot the same kinematic μ, so
        # when all columns are identical one field, mu_dsgs, is written
        # instead of nine copies of it.
        _dump_mu_nodes(OUTPUT_DIR, mesh, μ_dsgs_pnode, iout)
        _dump_rsplit(OUTPUT_DIR, mesh, iout)
        if μ_dsgs_pnode !== nothing && size(μ_dsgs_pnode, 1) == npoin
            nμ = size(μ_dsgs_pnode, 2)
            # one field per DISTINCT coefficient: a slot identical to an
            # earlier one is not written again (its name lists the slots)
            written = Int[]
            for ieq = 1:nμ
                dup = any(j -> view(μ_dsgs_pnode, 1:npoin, ieq) == view(μ_dsgs_pnode, 1:npoin, j), written)
                dup && continue
                push!(written, ieq)
            end
            for ieq in written
                slots = [j for j = ieq:nμ if view(μ_dsgs_pnode, 1:npoin, j) == view(μ_dsgs_pnode, 1:npoin, ieq)]
                mu_name = (length(written) == 1) ? "mu_dsgs" :
                    string("mu_dsgs_", join([(j <= length(varnames)) ? string(varnames[j]) : string(j) for j in slots], "_"))
                vtkf[mu_name, VTKPointData()] = @view(μ_dsgs_pnode[1:npoin, ieq])
                # log₁₀ of the coefficient floored at :plot_dsgs_floor, the
                # field the PNG writer renders with :plot_dsgs_log10
                if get(inputs, :plot_dsgs_log10, false)
                    μfloor = get(inputs, :plot_dsgs_floor, 1.0e-6)
                    vtkf[string("log10_", mu_name), VTKPointData()] = log10.(max.(@view(μ_dsgs_pnode[1:npoin, ieq]), μfloor))
                end
            end
        end

        # Numerical schlieren (see kernel/physics/schlieren.jl). Written
        # straight to the file rather than through user_uout!, so switching
        # it on is one line in user_inputs.jl and needs no change to the
        # case's qoutvars or its user_uout! — which matters because not
        # every case's user_uout! accepts extra keyword arguments.
        #
        #   schlieren_grad_rho : |∇ρ| [kg/m⁴], quantitative
        #   schlieren          : exp(-k|∇ρ|/max|∇ρ|) ∈ [e^-k, 1], the image
        #                        — plot greyscale REVERSED for the familiar
        #                        dark-shock schlieren look
        if schlieren !== nothing && size(schlieren, 1) == npoin
            vtkf["schlieren_grad_rho", VTKPointData()] = @view(schlieren[1:npoin, 1])
            vtkf["schlieren",          VTKPointData()] = @view(schlieren[1:npoin, 2])
        end

        # Numerical schlieren (see kernel/physics/schlieren.jl). Written
        # straight to the file rather than through user_uout!, so switching
        # it on is one line in user_inputs.jl and needs no change to the
        # case's qoutvars or its user_uout! — which matters because not
        # every case's user_uout! accepts extra keyword arguments.
        #
        #   schlieren_grad_rho : |∇ρ| [kg/m⁴], quantitative
        #   schlieren          : exp(-k|∇ρ|/max|∇ρ|) ∈ [e^-k, 1], the image
        #                        — plot greyscale REVERSED for the familiar
        #                        dark-shock schlieren look
        if schlieren !== nothing && size(schlieren, 1) == npoin
            vtkf["schlieren_grad_rho", VTKPointData()] = @view(schlieren[1:npoin, 1])
            vtkf["schlieren",          VTKPointData()] = @view(schlieren[1:npoin, 2])
        end

        vtkf
    end

    outfiles = map(vtk_save, vtkfile)

end

function write_vtk(SD::NSD_3D, mesh::St_mesh, q::Array, qaux::Array, mp,
                   connijk_original, poin_in_bdy_face_original,
                   x_original, y_original, z_original,
                   t, title::String, OUTPUT_DIR::String, inputs,
                   varnames, outvarnames;
                   iout=1, nvar=1, qexact=zeros(1,nvar), case="",
                   μ_dsgs_pnode=nothing, schlieren=nothing)

    if (isa(varnames, Tuple)    || isa(varnames, String) )   varnames    = collect(varnames) end
    if (isa(outvarnames, Tuple) || isa(outvarnames, String)) outvarnames = collect(outvarnames) end
    
    nvar    = size(varnames, 1)
    noutvar = size(outvarnames,1) #max(nvar, size(outvarnames,1))
    npoin   = mesh.npoin
    
    #
    # PERF: ONE allocation per sub-element instead of three. This list used to be
    # built by a comprehension and then have every entry overwritten in the loop
    # below, and each overwrite allocated again for the `subelem[isel, :]` slice.
    # write_vtk runs once per output snapshot, so on a 100-element nop=4 grid that
    # was ~4800 throw-away allocations per file. `subelem` itself was write-only.
    #
    cells = Vector{typeof(MeshCell(VTKCellTypes.VTK_HEXAHEDRON, Int64[1, 2, 3, 4, 5, 6, 7, 8]))}(
                undef, mesh.nelem*(mesh.ngl-1)^3)

    gelm_id = zeros(mesh.nelem*(mesh.ngl-1)^3)
    ad_lvl  = zeros(mesh.nelem*(mesh.ngl-1)^3)
    
    isel = 1
    for iel = 1:mesh.nelem
        for i = 1:mesh.ngl-1
            for j = 1:mesh.ngl-1
                for k = 1:mesh.ngl-1
                    ip1 = mesh.connijk[iel,i,j,k]
                    ip2 = mesh.connijk[iel,i+1,j,k]
                    ip3 = mesh.connijk[iel,i+1,j+1,k]
                    ip4 = mesh.connijk[iel,i,j+1,k]
                    
                    ip5 = mesh.connijk[iel,i,j,k+1]
                    ip6 = mesh.connijk[iel,i+1,j,k+1]
                    ip7 = mesh.connijk[iel,i+1,j+1,k+1]
                    ip8 = mesh.connijk[iel,i,j+1,k+1]

cells[isel] = MeshCell(VTKCellTypes.VTK_HEXAHEDRON, Int64[ip1, ip2, ip3, ip4, ip5, ip6, ip7, ip8])

                    gelm_id[isel] = mesh.el2gel[iel]
                    ad_lvl[isel]  = mesh.ad_lvl[iel]
                    
                    isel = isel + 1
                end
            end
        end
    end
    
    #
    # Fetch user-defined diagnostic vars or take them from the solution vars:
    #
    qout = zeros(Float64, npoin, noutvar)
    u2uaux!(qaux, q, nvar, npoin)
    call_user_uout(qout, qaux, qexact, mp, inputs[:SOL_VARS_TYPE], npoin, nvar, noutvar;
                   μ_dsgs_pnode=μ_dsgs_pnode)


    #
    # Write solution:
    #
    fout_name = string(OUTPUT_DIR, "/iter_", iout)
    vtkfile = map(mesh.parts) do part
        vtkf = pvtk_grid(fout_name,
                         mesh.coords[1, 1:mesh.npoin],
                         mesh.coords[2, 1:mesh.npoin],
                         mesh.coords[3, 1:mesh.npoin],
                         cells,
                         compress=false;
                         part=part, nparts=mesh.nparts, ismain=(part==1))
        vtkf["part", VTKCellData()] = ones(isel -1) * part
        vtkf["gel_id", VTKCellData()] = gelm_id
        vtkf["ad_lvl", VTKCellData()] = ad_lvl

        # Simulation time of this snapshot; see the 2D writer above.
        vtkf["TimeValue", VTKFieldData()] = t

        for ivar = 1:noutvar
            idx = (ivar - 1)*npoin
            vtkf[string(outvarnames[ivar]), VTKPointData()] = @view(qout[1:npoin,ivar])
        end
        # log10 fields, as the PNG writer renders them (:plot_log10, floored
        # at 1e-300): one extra field log10_<var> per listed variable, next
        # to the linear one, so ParaView shows the decades the literature
        # plots (the flux-emergence cases: ρ, p, β over eight decades).
        for var in get(inputs, :plot_log10, String[])
            ivar = findfirst(==(string(var)), string.(outvarnames))
            ivar === nothing && continue
            vtkf[string("log10_", var), VTKPointData()] = log10.(max.(@view(qout[1:npoin,ivar]), 1.0e-300))
        end

        # DynSGS: write the per-equation eddy viscosity actually applied on
        # this step, one field per equation, named after the solution
        # variable it damps (mu_dsgs_ρu, mu_dsgs_Bx, ...). These are the
        # per-element coefficients broadcast to nodes by
        # broadcast_dsgs_to_nodes!, so they are piecewise constant per
        # element by construction.
        #
        # NOTE the coefficients are not all in the same units: the momentum
        # and energy slots carry the DYNAMIC coefficient ρ̄·μ (because their
        # primitives are u, v, w, T) while the magnetic and ψ slots carry
        # the KINEMATIC μ as a turbulent resistivity. Compare a slot against
        # itself over time, not against a different slot.
        #
        # A DynSGS-MHD run in its conserved form (:dsgs_conserved, e.g. the
        # flux-emergence cases) gives every slot the same kinematic μ, so
        # when all columns are identical one field, mu_dsgs, is written
        # instead of nine copies of it.
        _dump_mu_nodes(OUTPUT_DIR, mesh, μ_dsgs_pnode, iout)
        _dump_rsplit(OUTPUT_DIR, mesh, iout)
        if μ_dsgs_pnode !== nothing && size(μ_dsgs_pnode, 1) == npoin
            nμ = size(μ_dsgs_pnode, 2)
            # one field per DISTINCT coefficient: a slot identical to an
            # earlier one is not written again (its name lists the slots)
            written = Int[]
            for ieq = 1:nμ
                dup = any(j -> view(μ_dsgs_pnode, 1:npoin, ieq) == view(μ_dsgs_pnode, 1:npoin, j), written)
                dup && continue
                push!(written, ieq)
            end
            for ieq in written
                slots = [j for j = ieq:nμ if view(μ_dsgs_pnode, 1:npoin, j) == view(μ_dsgs_pnode, 1:npoin, ieq)]
                mu_name = (length(written) == 1) ? "mu_dsgs" :
                    string("mu_dsgs_", join([(j <= length(varnames)) ? string(varnames[j]) : string(j) for j in slots], "_"))
                vtkf[mu_name, VTKPointData()] = @view(μ_dsgs_pnode[1:npoin, ieq])
                # log₁₀ of the coefficient floored at :plot_dsgs_floor, the
                # field the PNG writer renders with :plot_dsgs_log10
                if get(inputs, :plot_dsgs_log10, false)
                    μfloor = get(inputs, :plot_dsgs_floor, 1.0e-6)
                    vtkf[string("log10_", mu_name), VTKPointData()] = log10.(max.(@view(μ_dsgs_pnode[1:npoin, ieq]), μfloor))
                end
            end
        end

        vtkf
    end
    
    outfiles = map(vtk_save, vtkfile)
    
end

function write_vtk_grid_only(SD::NSD_2D, mesh::St_mesh, file_name::String, OUTPUT_DIR::String, parts, nparts)
    
    #
    # PERF: ONE allocation per sub-element instead of three. This list used to be
    # built by a comprehension and then have every entry overwritten in the loop
    # below, and each overwrite allocated again for the `subelem[isel, :]` slice.
    # write_vtk runs once per output snapshot, so on a 100-element nop=4 grid that
    # was ~4800 throw-away allocations per file. `subelem` itself was write-only.
    #
    cells = Vector{typeof(MeshCell(VTKCellTypes.VTK_QUAD, Int64[1, 2, 4, 3]))}(
                undef, mesh.nelem*(mesh.ngl-1)^2)
    
    isel = 1
    for iel = 1:mesh.nelem
        for i = 1:mesh.ngl-1
            for j = 1:mesh.ngl-1
                ip1 = mesh.connijk[iel,i,j]
                ip2 = mesh.connijk[iel,i+1,j]
                ip3 = mesh.connijk[iel,i+1,j+1]
                ip4 = mesh.connijk[iel,i,j+1]
cells[isel] = MeshCell(VTKCellTypes.VTK_QUAD, Int64[ip1, ip2, ip3, ip4])
                
                isel = isel + 1
            end
        end
    end
    
    for iel = 1:mesh.nelem_semi_inf
        for i = 1:mesh.ngl-1
            for j = 1:mesh.ngr-1
                ip1 = mesh.connijk_lag[iel,i,j]
                ip2 = mesh.connijk_lag[iel,i+1,j]
                ip3 = mesh.connijk_lag[iel,i+1,j+1]
                ip4 = mesh.connijk_lag[iel,i,j+1]
cells[isel] = MeshCell(VTKCellTypes.VTK_QUAD, Int64[ip1, ip2, ip3, ip4])
                
                isel = isel + 1
            end
        end
        #end
    end
    
    #Reference values only (definied in initial conditions)
    # The DIRECTORY has to be part of the name handed to pvtk_grid: WriteVTK
    # resolves a bare basename against the process's working directory, not
    # against anything this function knows. Passing `file_name` here wrote
    # `grid_ho.pvtu` next to wherever Julia happened to be started while the
    # caller printed that it had written it to OUTPUT_DIR -- a file that exists,
    # says it succeeded, and is not where it says it is.
    #
    # No ".vtu" either: pvtk_grid appends its own extension (".pvtu" for the
    # main file, and one ".vtu" per part inside a directory it names after the
    # base). Handing it a name that already ends in ".vtu" yields
    # "grid_ho.vtu.pvtu".
    fout_name = string(OUTPUT_DIR, "/", file_name)

    vtkfile = map(parts) do part
        vtkf = pvtk_grid(fout_name, view(mesh.coords,1,1:mesh.npoin), view(mesh.coords,2,1:mesh.npoin), view(mesh.coords,2,1:mesh.npoin)*TFloat(0.0), cells, compress=false;
                        part=part, nparts=nparts, ismain=(part==1))
        vtkf["part", VTKCellData()] = ones(isel -1) * part
        vtkf
    end

    
    outfiles = map(vtk_save, vtkfile)
end



function write_vtk_grid_only(SD::NSD_3D, mesh::St_mesh, file_name::String, OUTPUT_DIR::String, parts, nparts)

    #
    # PERF: ONE allocation per sub-element instead of three. This list used to be
    # built by a comprehension and then have every entry overwritten in the loop
    # below, and each overwrite allocated again for the `subelem[isel, :]` slice.
    # write_vtk runs once per output snapshot, so on a 100-element nop=4 grid that
    # was ~4800 throw-away allocations per file. `subelem` itself was write-only.
    #
    cells = Vector{typeof(MeshCell(VTKCellTypes.VTK_HEXAHEDRON, Int64[1, 2, 3, 4, 5, 6, 7, 8]))}(
                undef, mesh.nelem*(mesh.ngl-1)^3)
        
    isel = 1
    for iel = 1:mesh.nelem
        for i = 1:mesh.ngl-1
            for j = 1:mesh.ngl-1
                for k = 1:mesh.ngl-1
                    ip1 = mesh.connijk[iel,i,j,k]
                    ip2 = mesh.connijk[iel,i+1,j,k]
                    ip3 = mesh.connijk[iel,i+1,j+1,k]
                    ip4 = mesh.connijk[iel,i,j+1,k]
                    
                    ip5 = mesh.connijk[iel,i,j,k+1]
                    ip6 = mesh.connijk[iel,i+1,j,k+1]
                    ip7 = mesh.connijk[iel,i+1,j+1,k+1]
                    ip8 = mesh.connijk[iel,i,j+1,k+1]

cells[isel] = MeshCell(VTKCellTypes.VTK_HEXAHEDRON, Int64[ip1, ip2, ip3, ip4, ip5, ip6, ip7, ip8])
                    
                    isel = isel + 1
                end
            end
        end
    end
    
    #Reference values only (definied in initial conditions)
    # The DIRECTORY has to be part of the name handed to pvtk_grid: WriteVTK
    # resolves a bare basename against the process's working directory, not
    # against anything this function knows. Passing `file_name` here wrote
    # `grid_ho.pvtu` next to wherever Julia happened to be started while the
    # caller printed that it had written it to OUTPUT_DIR -- a file that exists,
    # says it succeeded, and is not where it says it is.
    #
    # No ".vtu" either: pvtk_grid appends its own extension (".pvtu" for the
    # main file, and one ".vtu" per part inside a directory it names after the
    # base). Handing it a name that already ends in ".vtu" yields
    # "grid_ho.vtu.pvtu".
    fout_name = string(OUTPUT_DIR, "/", file_name)

    vtkfile = map(parts) do part
        vtkf = pvtk_grid(fout_name, view(mesh.coords,1,1:mesh.npoin), view(mesh.coords,2,1:mesh.npoin), view(mesh.coords,3,1:mesh.npoin), cells, compress=false;
                        part=part, nparts=nparts, ismain=(part==1))
        vtkf["part", VTKCellData()] = ones(isel -1) * part
        vtkf
    end
    outfiles = map(vtk_save, vtkfile)
    # outfiles = vtk_save(vtkfile)
end


#---------------------------------------------------------------------------------
# VTK output of the HIGH-ORDER SPHERICAL SHELL grid.
#
# The shell is an ordinary St_mesh with `lmanifold == true`, built by the same
# gmsh path as every other grid. This is a separate writer only because it
# draws the LGL sub-cells in 3D and adds the shell diagnostics below; the
# convention is otherwise identical
# to write_vtk_grid_only above: each spectral element (ngl × ngl LGL nodes) is
# written as (ngl-1)² linear VTK_QUAD sub-cells whose corners ARE the LGL
# nodes. That is what lets you SEE the actual node distribution in ParaView —
# a VTK_LAGRANGE_QUADRILATERAL would be re-tessellated by ParaView and would
# hide exactly the thing we want to inspect.
#
# One PIECE PER RANK when the run is parallel: pvtk_grid writes
# <name>/<name>_<part>.vtu plus the <name>.pvtu that lists them, which is the
# same convention write_vtk_grid_only uses for the flat cases. Every rank writes
# the nodes it holds — including the mirrored copies of nodes owned by a
# neighbour, so a seam node appears in two pieces with the same value, which is
# what ParaView expects of a partitioned mesh. On one rank it stays a single
# .vtu, unchanged.
#
# What is written, and why it is the useful thing to look at when debugging
# the numbering of a CLOSED shell:
#
#   point data
#     ip         global node index — colour by it and the seams between gmsh
#                panels must show a CONTINUOUS field: a jump means the two
#                sides of the seam carry different node numbers, i.e. the
#                shell was silently torn open.
#     node_type  0 = linear vertex, 1 = edge node, 2 = element interior.
#     lon, lat   degrees.
#     radius     |x|; must be flat at R everywhere.
#   cell data
#     iel        owning element
#     panel      cubed-sphere panel 1..6, derived from the element centroid
#
# ONE file per run, like write_vtk_grid_only for the flat cases. The
# sub-elements carry the high-order structure: open it in ParaView with
# representation "Surface With Edges" and the LGL point distribution is drawn.
#---------------------------------------------------------------------------------
export write_vtk_sphere_grid

# Which of the six cubed-sphere panels an element belongs to: the face of the
# inscribed cube its centroid points at, i.e. whichever Cartesian component
# dominates, and its sign. 1..6 = +x, -x, +y, -y, +z, -z.
function _cubed_sphere_panel(mesh::St_mesh, iel::Int)
    ngl = mesh.ngl
    crd = mesh.coords          # (x,y,z); @view(mesh.coords[1,:])/y/z are deprecated
    cx = cy = cz = 0.0
    @inbounds for j = 1:ngl, i = 1:ngl
        ip = mesh.connijk[iel, i, j]
        cx += crd[1, ip]; cy += crd[2, ip]; cz += crd[3, ip]
    end
    ax, ay, az = abs(cx), abs(cy), abs(cz)
    if ax >= ay && ax >= az
        return cx >= 0 ? 1 : 2
    elseif ay >= az
        return cy >= 0 ? 3 : 4
    else
        return cz >= 0 ? 5 : 6
    end
end

function write_vtk_sphere_grid(mesh::St_mesh,
                               file_name::String,
                               OUTPUT_DIR::String;
                               q       = nothing,
                               extra   = nothing,
                               verbose = true)

    if !isdir(OUTPUT_DIR)
        mkpath(OUTPUT_DIR)
    end

    ngl    = mesh.ngl
    nelem  = mesh.nelem
    nsub   = nelem*(ngl-1)*(ngl-1)

    cells    = [MeshCell(VTKCellTypes.VTK_QUAD, Int64[1, 2, 3, 4]) for _ = 1:nsub]
    cell_iel = Vector{Float64}(undef, nsub)
    cell_pan = Vector{Float64}(undef, nsub)

    isel = 1
    for iel = 1:nelem
        for j = 1:ngl-1
            for i = 1:ngl-1
                #
                # Counter-clockwise as seen from OUTSIDE the sphere, because
                # the elements were re-oriented that way in
                # orient_elements_outward!. Keeping that order here means the
                # VTK normals also point outward and ParaView's "backface
                # culling"/lighting shows a lit sphere, not a black one.
                #
                ip1 = mesh.connijk[iel, i,   j  ]
                ip2 = mesh.connijk[iel, i+1, j  ]
                ip3 = mesh.connijk[iel, i+1, j+1]
                ip4 = mesh.connijk[iel, i,   j+1]

                cells[isel]    = MeshCell(VTKCellTypes.VTK_QUAD, Int64[ip1, ip2, ip3, ip4])
                cell_iel[isel] = Float64(iel)
                # Cubed-sphere panel id, derived from the element centroid
                # rather than carried on the mesh: the panel is whichever
                # Cartesian axis dominates, and its sign. This used to be the
                # gmsh physical tag stored in St_mesh_sphere.elem_tag; deriving
                # it here keeps the panel field in ParaView without putting a
                # sphere-only column on the shared St_mesh.
                cell_pan[isel] = Float64(_cubed_sphere_panel(mesh, iel))
                isel += 1
            end
        end
    end

    fout_name = string(OUTPUT_DIR, "/", file_name)

    comm   = get_mpi_comm()
    nparts = MPI.Comm_size(comm)
    part   = MPI.Comm_rank(comm) + 1        # WriteVTK parts are 1-indexed

    vtkf = if nparts > 1
        pvtk_grid(fout_name,
                  mesh.coords[1, 1:mesh.npoin],
                  mesh.coords[2, 1:mesh.npoin],
                  mesh.coords[3, 1:mesh.npoin],
                  cells, compress = false;
                  part = part, nparts = nparts, ismain = (part == 1))
    else
        vtk_grid(fout_name,
                 mesh.coords[1, 1:mesh.npoin],
                 mesh.coords[2, 1:mesh.npoin],
                 mesh.coords[3, 1:mesh.npoin],
                 cells, compress = false)
    end

    # The GLOBAL node number, not the local one: across a panel seam — or a
    # PARTITION seam — this field must look continuous, and the local index is
    # meaningless from one piece to the next.
    vtkf["ip",        VTKPointData()] =
        length(mesh.ip2gip) >= mesh.npoin ? Float64.(@view mesh.ip2gip[1:mesh.npoin]) :
                                            Float64.(collect(1:mesh.npoin))
    # 0 = linear vertex, 1 = edge node, 2 = element interior. Read off the
    # global numbering rather than stored: mod_mesh_read_gmsh! lays the nodes
    # out as [vertices | edge nodes | interior nodes], in that order.
    _nedge_nodes = mesh.nedges*(mesh.ngl - 2)
    vtkf["node_type", VTKPointData()] =
        [ip <= mesh.npoin_linear                 ? 0.0 :
         ip <= mesh.npoin_linear + _nedge_nodes  ? 1.0 : 2.0
         for ip = 1:mesh.npoin]
    vtkf["lon",       VTKPointData()] = mesh.lon .* (180.0/π)
    vtkf["lat",       VTKPointData()] = mesh.lat .* (180.0/π)
    vtkf["radius",    VTKPointData()] = sqrt.(mesh.coords[1,:].^2 .+ mesh.coords[2,:].^2 .+ mesh.coords[3,:].^2)

    vtkf["iel",   VTKCellData()] = cell_iel
    vtkf["panel", VTKCellData()] = cell_pan
    # Which rank owns each element — colour by it to see the partition.
    nparts > 1 && (vtkf["part", VTKCellData()] = fill(Float64(part), nsub))

    #
    # Solution fields, when a state vector is handed in (the initial condition,
    # for now). They ride on the SAME file as the grid — one file per run, like
    # write_vtk_grid_only for the flat cases.
    #
    # BOTH sets are written:
    #   q.qn   under q.qvars      the CONSERVATIVE state actually integrated
    #                             (for SWsphere: phi, phiu, phiv, phiw)
    #   q.qout under q.qoutvars   the PRIMITIVE fields a human reads
    #                             (for SWsphere: h, u, v, w)
    # A plot of phiu is unreadable; a plot of h is what the test is judged on,
    # and keeping the conservative state too means what the scheme integrates
    # is never hidden.
    #
    nq = 0
    if q !== nothing

        for (vars, data) in ((q.qvars, q.qn), (q.qoutvars, q.qout))
            for ieq = 1:length(vars)
                name = vars[ieq]
                name === nothing && continue
                ieq <= size(data, 2) || continue
                vtkf[String(name), VTKPointData()] = Float64.(@view data[1:mesh.npoin, ieq])
                nq += 1
            end
        end

        #
        # The velocity as a genuine VTK VECTOR, so it can be glyphed or
        # streamlined without a Calculator filter.
        #
        # It is built from the CONSERVATIVE state, u = (φu,φv,φw)/φ, NOT from
        # q.qout: qout holds the velocity projected onto the shell (zonal,
        # meridional, radial), which is what a human wants to read but is NOT a
        # Cartesian triple — glyphing it would point every arrow in a
        # meaningless direction.
        #
        iφ  = findfirst(isequal("phi"),  q.qvars)
        iφu = findfirst(isequal("phiu"), q.qvars)
        if iφ !== nothing && iφu !== nothing && iφu+2 <= size(q.qn, 2)
            vx = Vector{Float64}(undef, mesh.npoin)
            vy = Vector{Float64}(undef, mesh.npoin)
            vz = Vector{Float64}(undef, mesh.npoin)
            for ip = 1:mesh.npoin
                φp = q.qn[ip, iφ]
                vx[ip] = q.qn[ip, iφu]/φp
                vy[ip] = q.qn[ip, iφu+1]/φp
                vz[ip] = q.qn[ip, iφu+2]/φp
            end
            vtkf["velocity", VTKPointData()] = (vx, vy, vz)
        end

        #
        # The off-shell momentum, (phi u)·x̂. This is the quantity the Lagrange
        # multiplier holds at zero; plotting it is how you SEE the flow leaving
        # the spherical shell if it ever does.
        #
        if length(q.qvars) >= 4
            nrm = Vector{Float64}(undef, mesh.npoin)
            for ip = 1:mesh.npoin
                x, y, z = mesh.coords[1,ip], mesh.coords[2,ip], mesh.coords[3,ip]
                nrm[ip] = (q.qn[ip,2]*x + q.qn[ip,3]*y + q.qn[ip,4]*z)/sqrt(x*x + y*y + z*z)
            end
            vtkf["momentum_normal", VTKPointData()] = nrm
        end
    end

    #
    # Anything else the caller wants on the file (relative vorticity, …).
    #
    if extra !== nothing
        for (name, vals) in extra
            vtkf[String(name), VTKPointData()] = Float64.(@view vals[1:mesh.npoin])
            nq += 1
        end
    end

    out = vtk_save(vtkf)

    verbose && println(" # Wrote high-order spherical shell grid: ", fout_name,
                       nparts > 1 ? ".pvtu  (" : ".vtu  (",
                       mesh.npoin, " nodes, ", nsub, " sub-cells",
                       nq == 0 ? "" : string(", ", nq, " solution fields"), ")")

    return out
end


#------------
# HDF5 writer/reader
#------------
function write_output(SD, sol, uaux, t, iout,  mesh::St_mesh, mp,
                      connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                      OUTPUT_DIR::String, inputs,
                      varnames, outvarnames,
                      outformat::HDF5;
                      nvar=1, qexact=zeros(1,nvar), case="",
                      μ_dsgs_pnode=nothing, schlieren=nothing,
                      Minv=nothing)   # the 2D PNG path hands it to user_plot_2d; ignored elsewhere
    
    # println(string(" # Writing restart HDF5 file:", OUTPUT_DIR, "*.h5 ...  ") )
    iout = size(t,1)
    title = @sprintf "Final solution at t=%6.4f" t
    if !isdir(OUTPUT_DIR)
        mkpath(OUTPUT_DIR)
    end
    if (inputs[:backend] == CPU())
    
        write_hdf5(SD, mesh, sol, qexact, t, title, OUTPUT_DIR, inputs, varnames; iout=iout, nvar=nvar, case=case)
    else
        u_gpu = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin*nvar)
        KernelAbstractions.copyto!(CPU(),u_gpu, u)
        u_exact = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin,nvar+1)
        KernelAbstractions.copyto!(CPU(),u_exact,qexact)
        convert_mesh_arrays_to_cpu!(SD, mesh, inputs)
        write_hdf5(SD, mesh, u_gpu, u_exact, title, OUTPUT_DIR, inputs, varnames; iout=iout, nvar=nvar, case=case)
        convert_mesh_arrays!(SD, mesh, inputs[:backend], inputs)
    end

    
    # println(string(" # Writing restart HDF5 file:", OUTPUT_DIR, "*.h5 ... DONE") )
    
end
function write_output(SD, sol::ODESolution, mesh::St_mesh, OUTPUT_DIR::String, inputs, varnames, outformat::HDF5; nvar=1, qexact=zeros(1,nvar), case="")
    
    #println(string(" # Writing restart HDF5 file:", OUTPUT_DIR, "*.h5 ...  ") )
    
    iout = size(sol.t[:],1)
    title = @sprintf "Final solution at t=%6.4f" sol.t[iout]

    if (inputs[:backend] == CPU())
        write_hdf5(SD, mesh, sol.u[iout][:], qexact, title, OUTPUT_DIR, inputs, varnames; iout=iout, nvar=nvar, case=case)
    else
        u_gpu = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin*nvar)
        KernelAbstractions.copyto!(CPU(),u_gpu, sol.u[iout][:])
        u_exact = KernelAbstractions.allocate(CPU(),TFloat,mesh.npoin,nvar+1)
        KernelAbstractions.copyto!(CPU(),u_exact,qexact)
        convert_mesh_arrays_to_cpu!(SD, mesh, inputs)
        write_hdf5(SD, mesh, u_gpu, u_exact, title, OUTPUT_DIR, inputs, varnames; iout=iout, nvar=nvar, case=case)
        convert_mesh_arrays!(SD, mesh, inputs[:backend], inputs)
    end
    
    MPI.Comm_rank(get_mpi_comm()) == 0 && println(string(" # Writing restart HDF5 file:", OUTPUT_DIR, "*.h5 ... DONE") )

end
function read_output(SD, INPUT_DIR::String, inputs, npoin, outformat::HDF5; nvar=1)
    
    #println(string(" # Reading restart HDF5 file:", INPUT_DIR, "*.h5 ...  ") )
    q, qe = read_hdf5(SD, INPUT_DIR, inputs, npoin, nvar)
    println_rank(string(" # Reading restart HDF5 file:", INPUT_DIR, "*.h5 ... DONE") ; msg_rank = rank)

    return q, qe
end


function write_hdf5(SD, mesh::St_mesh, q::AbstractArray, qe::AbstractArray, t, title::String, OUTPUT_DIR::String, inputs, varnames; iout=1, nvar=1, case="")
    # PERF: pull HDF5 into Jexpresso's namespace on first use; no-op
    # after that. Eager-loading HDF5 in src/Jexpresso.jl cost every
    # non-HDF5 run (city2d uses VTK output) tens of MB and seconds.
    _ensure_hdf5_loaded!()

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    mpi_size = MPI.Comm_size(comm)
    #Write one HDF5 file timestep
    #
    # PERF note above explains why HDF5 is loaded lazily via @eval; that
    # `@eval` bumps the global world age, but this very function (write_hdf5)
    # was already compiled/entered in the OLDER world before the bump, so a
    # direct `h5open(...)` call here would raise a world-age MethodError
    # ("running in world age N, while current world is N+1"). Base.invokelatest
    # forces the call to resolve against the current (post-@eval) world.
    if rank == 0
        fout_name = string(OUTPUT_DIR, "/t.h5")
        Base.invokelatest(h5open, fid -> write(fid, "time", t), fout_name, "w")
    end
    #Write one HDF5 file per variable
    for ivar = 1:nvar
        fout_name = string(OUTPUT_DIR, "/var_", ivar,"_",rank, ".h5")
        idx = (ivar - 1)*mesh.npoin

        # NOTE the shape of this call. `invokelatest(h5open, name, "w") do fid`
        # would pass the do-block as invokelatest's FIRST argument, i.e. call
        # the closure with (h5open, name, "w") and fail with
        #   MethodError: no method matching (::var"#…")(::typeof(h5open), …)
        # The closure has to be invokelatest's second argument, so that it
        # lands where h5open(f, name, mode) expects it — as at the t.h5 write
        # above.
        write_var = function (fid)
            write(fid, "q",  q[idx+1:ivar*mesh.npoin])
            write(fid, "qe", qe[1:mesh.npoin, ivar])
        end
        Base.invokelatest(h5open, write_var, fout_name, "w")

    end
end

function read_hdf5(SD, INPUT_DIR::String, inputs, npoin, nvar)
    _ensure_hdf5_loaded!()
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    mpi_size = MPI.Comm_size(comm)

    q  = zeros(Float64, npoin, nvar+1)
    qe = zeros(Float64, npoin, nvar+1)
    
    #read one HDF5 file time
    #
    # Base.invokelatest needed here too: _ensure_hdf5_loaded!() lazily
    # @eval's `using HDF5` at runtime, which bumps the world age past the
    # one this function was compiled/entered in (see write_hdf5 above).
    fout_name = string(INPUT_DIR, "/t.h5")
    time = rank == 0 ? convert(Float64, Base.invokelatest(h5read, fout_name, "time")) : 0.0
    time = MPI.bcast(time, 0, comm)
    if inputs isa AbstractDict
        inputs[:tinit] = time
    else
        @warn "read_hdf5: cannot write :tinit into a NamedTuple inputs; " *
              "restart time = $time will be ignored unless you rebind " *
              "inputs in the caller."
    end
    #Write one HDF5 file per variable
    for ivar = 1:nvar
        fout_name   = string(INPUT_DIR, "/var_", ivar,"_",rank, ".h5")
        idx         = (ivar - 1)*npoin
        q[:, ivar]  = convert(Array{Float64, 1}, Base.invokelatest(h5read, fout_name, "q"))
        qe[:, ivar] = convert(Array{Float64, 1}, Base.invokelatest(h5read, fout_name, "qe"))
    end
    
    return q, qe
end

"""
    read_vtu_cell_data(filename, varnames) -> (Dict{String,Vector{Float64}}, Int)

Read cell-data arrays from a VTK unstructured grid file (.vtu) written in
appended raw-binary format (as produced by WriteVTK.jl with `compress=false`).

Returns `(data_dict, ncells)`.
"""
function read_vtu_cell_data(filename::String, varnames::Vector{String})
    raw_start, hdr = open(filename, "r") do f
        buf    = read(f, 8192)
        needle = codeunits("<AppendedData")
        idx    = findfirst(needle, buf)
        idx === nothing && error("No <AppendedData> section in $filename")
        gt  = findnext(==(UInt8('>')), buf, last(idx))
        pos = findnext(==(UInt8('_')), buf, gt)
        pos === nothing && error("No '_' marker after <AppendedData> in $filename")
        pos, String(buf[1:gt-1])
    end

    m = match(r"header_type=\"(\w+)\"", hdr)
    HeaderT = (m !== nothing && m[1] == "UInt32") ? UInt32 : UInt64

    m = match(r"NumberOfCells=\"(\d+)\"", hdr)
    m === nothing && error("NumberOfCells not found in $filename")
    ncells = parse(Int, m[1])

    var_offsets = Dict{String,Int}()
    in_cell_section = false
    for line in split(hdr, '\n')
        if   occursin("<CellData",  line); in_cell_section = true  end
        if   occursin("</CellData", line); in_cell_section = false end
        if in_cell_section
            m = match(r"<DataArray[^>]+Name=\"([^\"]+)\"[^>]*offset=\"(\d+)\"", line)
            if m !== nothing
                var_offsets[String(m[1])] = parse(Int, m[2])
            end
        end
    end

    result = Dict{String,Vector{Float64}}()
    open(filename, "r") do f
        for vname in varnames
            haskey(var_offsets, vname) || continue
            seek(f, raw_start + var_offsets[vname])
            read(f, HeaderT)
            data = Vector{Float64}(undef, ncells)
            read!(f, data)
            result[vname] = data
        end
    end
    return result, ncells
end

"""
    read_vtu_point_data(filename, varnames) -> (Dict{String,Vector{Float64}}, Int)

Read point-data arrays from a VTK unstructured grid file (.vtu) written in
appended raw-binary format (as produced by WriteVTK.jl with `compress=false`).

Returns `(data_dict, npoin)`.  `data_dict[name]` is a `Vector{Float64}` of
length `npoin` for each name in `varnames` that exists in the file.
Also searches the `<Points>` element; pass `"__coords__"` in `varnames` to get
the interleaved (x,y,z) array of length `3*npoin`.
"""
function read_vtu_point_data(filename::String, varnames::Vector{String})

    # --- Read the XML header (everything before the binary AppendedData block) ---
    # WriteVTK.jl always puts the XML header in the first few KB.
    raw_start, hdr = open(filename, "r") do f
        buf    = read(f, 8192)
        needle = codeunits("<AppendedData")
        idx    = findfirst(needle, buf)
        idx === nothing &&
            error("No <AppendedData> section found in first 8192 bytes of $filename")
        gt  = findnext(==(UInt8('>')), buf, last(idx))
        # The '_' marker may be separated from '>' by a newline; scan forward.
        pos = findnext(==(UInt8('_')), buf, gt)
        pos === nothing &&
            error("Could not find '_' marker after <AppendedData ...> in $filename")
        # pos is the 1-based index of '_'; first data byte is at 0-based file offset = pos
        pos, String(buf[1:gt-1])
    end

    # --- Extract metadata from the XML header via regex ---
    # header_type (UInt32 or UInt64)
    m = match(r"header_type=\"(\w+)\"", hdr)
    HeaderT = (m !== nothing && m[1] == "UInt32") ? UInt32 : UInt64

    # NumberOfPoints
    m = match(r"NumberOfPoints=\"(\d+)\"", hdr)
    m === nothing && error("NumberOfPoints not found in VTU header of $filename")
    npoin = parse(Int, m[1])

    # All DataArray entries: extract Name, optional NumberOfComponents, and offset.
    # We scan every <DataArray .../> tag regardless of which section it belongs to,
    # then use context (preceding section tag) to distinguish Points from PointData.
    var_offsets = Dict{String,Int}()
    var_ncomps  = Dict{String,Int}()

    in_points_section = false
    for line in split(hdr, '\n')
        if   occursin("<Points",   line); in_points_section = true  end
        if   occursin("</Points",  line) ||
             occursin("<Cells",    line) ||
             occursin("<CellData", line) ||
             occursin("<PointData",line); in_points_section = false end
        m = match(r"<DataArray[^>]+Name=\"([^\"]+)\"[^>]*offset=\"(\d+)\"", line)
        if m !== nothing
            nm  = in_points_section ? "__coords__" : String(m[1])
            nc  = in_points_section ? 3 : 1
            var_offsets[nm] = parse(Int, m[2])
            var_ncomps[nm]  = nc
        end
    end

    # --- Read each requested variable ---
    result = Dict{String,Vector{Float64}}()
    open(filename, "r") do f
        for vname in varnames
            haskey(var_offsets, vname) || continue
            off    = var_offsets[vname]
            ncomp  = var_ncomps[vname]
            n_vals = npoin * ncomp
            seek(f, raw_start + off)
            byte_count = read(f, HeaderT)
            byte_count == UInt64(n_vals * sizeof(Float64)) ||
                error("Unexpected byte count for '$vname' in $filename " *
                      "(got $byte_count, expected $(n_vals * sizeof(Float64)))")
            data = Vector{Float64}(undef, n_vals)
            read!(f, data)
            result[vname] = data
        end
    end

    return result, npoin
end

"""
    vtk_to_mesh_ipmap(vtk_xyz, mesh_x, mesh_y, mesh_z) -> index_vector

Build a mapping from Jexpresso mesh point index `ip` (1-based) to the
corresponding 1-based index in the VTK arrays.

Fast path (O(N)): if every VTK point already sits at `(mesh_x[ip], mesh_y[ip],
mesh_z[ip])` within `tol`, returns an identity range with zero allocation.

Slow path (O(N log N)): coordinates differ in ordering (e.g. different MPI
rank count).  Builds a coordinate hash-map and finds the matching VTK index
for every mesh point.  An error is raised if any mesh point has no match.

`vtk_xyz` is the flat interleaved vector `[x₁,y₁,z₁, x₂,y₂,z₂, …]` returned
by `read_vtu_point_data` when `"__coords__"` is requested.
"""
function vtk_to_mesh_ipmap(vtk_xyz::Vector{Float64},
                            mesh_x::AbstractVector, mesh_y::AbstractVector,
                            mesh_z::AbstractVector)
    npoin = length(mesh_x)
    tol   = 1e-8 * (maximum(abs, mesh_x) + 1.0)   # absolute tolerance

    # --- Fast path: verify VTK ordering matches mesh ordering ---
    fast = true
    for ip = 1:npoin
        j = 3*(ip - 1)
        if abs(vtk_xyz[j+1] - mesh_x[ip]) > tol ||
           abs(vtk_xyz[j+2] - mesh_y[ip]) > tol ||
           abs(vtk_xyz[j+3] - mesh_z[ip]) > tol
            fast = false
            break
        end
    end
    fast && return 1:npoin   # identity, no allocation

    # --- Slow path: coordinate hash-map ---
    @warn "VTK point ordering differs from current mesh — building coordinate map " *
          "(this is normal when restarting with a different MPI rank count)"

    # Key: (x, y, z) bit-cast to UInt64 triple — exact match on IEEE-754 bits
    # This works because the coordinates were written from the same Float64 values.
    key3(x, y, z) = (reinterpret(UInt64, Float64(x)),
                     reinterpret(UInt64, Float64(y)),
                     reinterpret(UInt64, Float64(z)))

    vtk_map = Dict{Tuple{UInt64,UInt64,UInt64}, Int}()
    sizehint!(vtk_map, npoin)
    for j = 1:npoin
        k = 3*(j - 1)
        vtk_map[key3(vtk_xyz[k+1], vtk_xyz[k+2], vtk_xyz[k+3])] = j
    end

    ip_map = Vector{Int}(undef, npoin)
    for ip = 1:npoin
        k = key3(mesh_x[ip], mesh_y[ip], mesh_z[ip])
        ip_map[ip] = get(vtk_map, k) do
            error("No VTK point found for mesh point $ip at " *
                  "($(mesh_x[ip]), $(mesh_y[ip]), $(mesh_z[ip])). " *
                  "Ensure the VTK files were produced on the same grid.")
        end
    end
    return ip_map
end

"""
    read_vtk_restart!(q, mesh, inputs, PhysConst)

Populate `q.qn` and `q.qe` from a VTK output snapshot of a LESICP* case.

Reads the primitive variables (ρ, u, v, w, θ) stored by `user_uout!` and
converts back to the conserved state vector [ρ, ρu, ρv, ρw, ρθ], overwriting
`q.qn` only.  `q.qe` is left untouched so the caller can initialise it from
the background sounding first.

Required entry in `inputs`:
  - `:restart_vtk_input_dir`  path to the OUTPUT_DIR containing `iter_N/` subdirs

Optional (auto-detected from `simulation.pvd` if absent):
  - `:restart_vtk_iout`  iteration index N of the snapshot to read
  - `:tinit`             simulation time at the restart point

Each MPI rank reads its own piece file `iter_N/iter_N_<part>.vtu`
where `part = MPI.Comm_rank + 1`.
"""
# --- restart on a DIFFERENT rank count -------------------------------------------
# The dump has one piece per writing rank (iter_N/iter_N_k.vtu). On another rank count
# each rank reads the pieces whose bounding box overlaps its own points and maps them by
# COORDINATES: a 1 mm lattice key with the 26 neighbours searched (the same node can
# differ in the last bits between partitions) and, failing that, shifted by the
# horizontal period (a seam node may carry x = xmin or xmax depending on its element).
function _vtk_dump_pieces(vtk_dir, iout)
    d  = joinpath(vtk_dir, "iter_$(iout)")
    rx = Regex("^iter_$(iout)_(\\d+)\\.vtu\$")
    fs = [f for f in readdir(d) if occursin(rx, f)]
    sort!(fs; by = f -> parse(Int, match(rx, f)[1]))
    return [joinpath(d, f) for f in fs]
end

function _vtk_gather_pieces(files, names, mesh, comm)
    pad = 1.0
    xmin, xmax = extrema(mesh.x); ymin, ymax = extrema(mesh.y); zmin, zmax = extrema(mesh.z)
    Lx = MPI.Allreduce(xmax, MPI.MAX, comm) - MPI.Allreduce(xmin, MPI.MIN, comm)
    Ly = MPI.Allreduce(ymax, MPI.MAX, comm) - MPI.Allreduce(ymin, MPI.MIN, comm)
    out = Dict(n => Float64[] for n in names); xyz = Float64[]; nread = 0
    for f in files
        c, _ = read_vtu_point_data(f, ["__coords__"])
        X = c["__coords__"]
        px = @view X[1:3:end]; py = @view X[2:3:end]; pz = @view X[3:3:end]
        # overlap test, periodic in x and y (a seam piece may sit at the far side)
        okx = any(s -> maximum(px) + s >= xmin - pad && minimum(px) + s <= xmax + pad, (0.0, Lx, -Lx))
        oky = any(s -> maximum(py) + s >= ymin - pad && minimum(py) + s <= ymax + pad, (0.0, Ly, -Ly))
        okz = maximum(pz) >= zmin - pad && minimum(pz) <= zmax + pad
        (okx && oky && okz) || continue
        v, _ = read_vtu_point_data(f, vcat(names, ["__coords__"]))
        for nm in names; append!(out[nm], Float64.(v[nm])); end
        append!(xyz, Float64.(v["__coords__"]))
        nread += 1
    end
    return out, xyz, nread, Lx, Ly
end

function _vtk_coord_map(xyz, mesh, Lx, Ly)
    h = 1.0e-3
    key(x, y, z) = (round(Int, x / h), round(Int, y / h), round(Int, z / h))
    D = Dict{NTuple{3,Int}, Int}(); sizehint!(D, length(xyz) ÷ 3)
    for j = 1:length(xyz) ÷ 3
        D[key(xyz[3j-2], xyz[3j-1], xyz[3j])] = j
    end
    function find(x, y, z)
        k = key(x, y, z)
        j = get(D, k, 0); j > 0 && return j
        for a = -1:1, b = -1:1, c = -1:1
            j = get(D, (k[1] + a, k[2] + b, k[3] + c), 0); j > 0 && return j
        end
        return 0
    end
    npoin = length(mesh.x); ip_map = Vector{Int}(undef, npoin)
    for ip = 1:npoin
        x, y, z = mesh.x[ip], mesh.y[ip], mesh.z[ip]
        j = find(x, y, z)
        if j == 0
            for sx in (0.0, Lx, -Lx), sy in (0.0, Ly, -Ly)
                (sx == 0.0 && sy == 0.0) && continue
                j = find(x + sx, y + sy, z); j > 0 && break
            end
        end
        j > 0 || error("VTK restart: no dump point for mesh point $ip at ($x, $y, $z)")
        ip_map[ip] = j
    end
    return ip_map
end

# VTK restart for the GIGALES energy decks (rho, rho u, ..., hl, rho qt, rho qp, p),
# ported from hw/giga_les_sgsfix (Jexpresso_2): the deck unpacks the fields in its
# user_read_vtu_point_data!, and AMR levels come back from the cell data.
function read_vtk_restart_gigales!(q, mesh, inputs; output_dir="")
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    part = rank + 1

    vtk_dir = get(inputs, :restart_vtk_input_dir, output_dir)

    # Auto-detect iout and tinit from simulation.pvd if not provided
    if !haskey(inputs, :restart_vtk_iout)
        pvd_path = joinpath(vtk_dir, "simulation.pvd")
        time_arr = [0.0]
        iout_arr = [0.0]
        if rank == 0
            t_pvd, i_pvd = read_pvd_last_entry(pvd_path)
            time_arr[1]  = t_pvd
            iout_arr[1]  = Float64(i_pvd)
        end
        MPI.Bcast!(time_arr, 0, comm)
        MPI.Bcast!(iout_arr, 0, comm)
        inputs[:tinit]            = time_arr[1]
        inputs[:restart_vtk_iout] = Int(iout_arr[1])
        if rank == 0
            @info " VTK restart (giga_les): last snapshot is iter_$(inputs[:restart_vtk_iout]) at t=$(inputs[:tinit]) s"
        end
    else
        # iout is already known (typically cached by sem_setup's pvd probe).  Take
        # the restart time from the timestamp the pvd recorded for THAT dump, not
        # from the current output schedule: :diagnostics_at_times is built from the
        # *current* DBG_DIAG_DT, so its iout-th slot equals the dump's time only
        # when the cadence has not changed since the dump was written (restarting
        # with a different cadence silently shifted tinit, e.g. 43200 -> 4800).
        t_pvd = [-1.0]
        if rank == 0
            pvd_path = joinpath(vtk_dir, "simulation.pvd")
            if isfile(pvd_path)
                for line in eachline(pvd_path)
                    m = match(r"timestep=\"([0-9eE+\-.]+)\"\s+file=\"iter_(\d+)\.pvtu\"", line)
                    if m !== nothing && parse(Int, m.captures[2]) == inputs[:restart_vtk_iout]
                        t_pvd[1] = parse(Float64, m.captures[1])
                        break
                    end
                end
            end
        end
        MPI.Bcast!(t_pvd, 0, comm)
        if t_pvd[1] >= 0.0
            inputs[:tinit] = t_pvd[1]
        else
            inputs[:tinit] = collect(Float64, inputs[:diagnostics_at_times])[inputs[:restart_vtk_iout]]
        end
        if rank == 0
            @info " VTK restart: snapshot is iter_$(inputs[:restart_vtk_iout]) at t=$(inputs[:tinit]) s"
        end
    end

    iout     = inputs[:restart_vtk_iout]
    nparts   = MPI.Comm_size(comm)
    part_str = lpad(part, ndigits(nparts), '0')
    fname    = joinpath(vtk_dir, "iter_$(iout)", "iter_$(iout)_$(part_str).vtu")
    pieces   = _vtk_dump_pieces(vtk_dir, iout)
    names    = ["ρ", "ρu", "ρv", "ρw", "hl", "ρqt", "ρqp", "pressure"]
    # a different writing rank count (or a piece that does not match this rank's points):
    # gather the overlapping pieces and map by coordinates
    lsame = length(pieces) == nparts && isfile(fname)
    if lsame
        _, npv = read_vtu_point_data(fname, ["__coords__"])
        lsame = npv == mesh.npoin
    end
    lsame = MPI.Allreduce(lsame ? 1 : 0, MPI.MIN, comm) == 1

    if rank == 0
        @info lsame ? " Reading VTK restart (giga_les) from: $fname" :
            " VTK restart (giga_les): $(length(pieces)) dump pieces for $nparts ranks -- mapping by coordinates"
    end

    if !function_exists(@__MODULE__, :user_read_vtu_point_data!)
        error("""
user_read_vtu_point_data! not found. Define it in your problem's user_primitives.jl:

    function user_read_vtu_point_data!(q, vars, ip_map, mesh)
        # vars is the Dict returned by read_vtu_point_data — keys are VTK variable names
        # ip_map maps mesh point index to VTK array index
        for ip = 1:mesh.npoin
            j = ip_map[ip]
            ρ = vars["ρ"][j]
            # ... unpack and reconstruct conserved state ...
            q.qn[ip, 1]   = ρ
            q.qn[ip, end] = vars["pressure"][j]
        end
    end
""")
    end

    if !lsame
        vars, xyz, nread, Lx, Ly = _vtk_gather_pieces(pieces, names, mesh, comm)
        ip_map = _vtk_coord_map(xyz, mesh, Lx, Ly)
        user_read_vtu_point_data!(q, vars, ip_map, mesh)
        nmax = MPI.Allreduce(nread, MPI.MAX, comm)
        rank == 0 && @info " VTK restart (giga_les) complete by coordinates (up to $nmax pieces per rank, iout=$iout); ad_lvl from the p4est forest"
        return nothing
    end

    vars, npoin_vtk = read_vtu_point_data(fname, vcat(names, ["__coords__"]))

    npoin_vtk == mesh.npoin ||
        error("Rank $rank: VTK point count ($npoin_vtk) ≠ mesh.npoin ($(mesh.npoin)).")

    ip_map = vtk_to_mesh_ipmap(vars["__coords__"], mesh.x, mesh.y, mesh.z)

    user_read_vtu_point_data!(q, vars, ip_map, mesh)

    cdata, _ = read_vtu_cell_data(fname, ["gel_id", "ad_lvl"])
    if haskey(cdata, "ad_lvl") && haskey(cdata, "gel_id")
        stride = (mesh.ngl - 1)^3
        for iel = 1:mesh.nelem
            icell = (iel - 1) * stride + 1
            @assert Int(cdata["gel_id"][icell]) == mesh.el2gel[iel] "gel_id mismatch at iel=$iel"
            mesh.ad_lvl[iel] = Int(cdata["ad_lvl"][icell])
        end
    end

    if rank == 0
        @info " VTK restart (giga_les) complete (npoin=$(mesh.npoin), iout=$iout)"
    end
end

function read_vtk_restart!(q, mesh, inputs, PhysConst; output_dir="")
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    part = rank + 1   # WriteVTK parts are 1-indexed

    vtk_dir = get(inputs, :restart_vtk_input_dir, output_dir)

    # --- Auto-detect iout and tinit from simulation.pvd if not provided ---
    if !haskey(inputs, :restart_vtk_iout)
        pvd_path      = joinpath(vtk_dir, "simulation.pvd")
        time_arr      = [0.0]
        iout_arr      = [0.0]
        if rank == 0
            t_pvd, i_pvd  = read_pvd_last_entry(pvd_path)
            time_arr[1]   = t_pvd
            iout_arr[1]   = Float64(i_pvd)
        end
        MPI.Bcast!(time_arr, 0, comm)
        MPI.Bcast!(iout_arr, 0, comm)
        inputs[:tinit]            = time_arr[1]
        inputs[:restart_vtk_iout] = Int(iout_arr[1])
        if rank == 0
            @info " VTK restart: last snapshot is iter_$(inputs[:restart_vtk_iout]) at t=$(inputs[:tinit]) s"
        end
    else
        # iout is already known (typically cached by sem_setup's pvd probe).  Take
        # the restart time from the timestamp the pvd recorded for THAT dump, not
        # from the current output schedule: :diagnostics_at_times is built from the
        # *current* DBG_DIAG_DT, so its iout-th slot equals the dump's time only
        # when the cadence has not changed since the dump was written (restarting
        # with a different cadence silently shifted tinit, e.g. 43200 -> 4800).
        t_pvd = [-1.0]
        if rank == 0
            pvd_path = joinpath(vtk_dir, "simulation.pvd")
            if isfile(pvd_path)
                for line in eachline(pvd_path)
                    m = match(r"timestep=\"([0-9eE+\-.]+)\"\s+file=\"iter_(\d+)\.pvtu\"", line)
                    if m !== nothing && parse(Int, m.captures[2]) == inputs[:restart_vtk_iout]
                        t_pvd[1] = parse(Float64, m.captures[1])
                        break
                    end
                end
            end
        end
        MPI.Bcast!(t_pvd, 0, comm)
        if t_pvd[1] >= 0.0
            inputs[:tinit] = t_pvd[1]
        else
            inputs[:tinit] = collect(Float64, inputs[:diagnostics_at_times])[inputs[:restart_vtk_iout]]
        end
        if rank == 0
            @info " VTK restart: snapshot is iter_$(inputs[:restart_vtk_iout]) at t=$(inputs[:tinit]) s"
        end
    end

    iout   = inputs[:restart_vtk_iout]
    nparts = MPI.Comm_size(comm)
    # WriteVTK.jl zero-pads the part number to ndigits(nparts) digits
    part_str = lpad(part, ndigits(nparts), '0')
    fname    = joinpath(vtk_dir, "iter_$(iout)", "iter_$(iout)_$(part_str).vtu")

    if rank == 0
        @info " Reading VTK restart from: $fname"
    end

    vars, npoin_vtk = read_vtu_point_data(fname, ["ρ", "u", "v", "w", "θ", "__coords__"])

    npoin_vtk == mesh.npoin ||
        error("Rank $rank: VTK point count ($npoin_vtk) ≠ mesh.npoin ($(mesh.npoin)). " *
              "Restart requires the same MPI rank count and the same grid.")

    # Build a safe index map: vtk_ip = ip_map[mesh_ip]
    # Fast O(N) identity check; falls back to coordinate hash-map if ordering differs.
    ip_map = vtk_to_mesh_ipmap(vars["__coords__"], @view(mesh.coords[1,:]), @view(mesh.coords[2,:]), @view(mesh.coords[3,:]))

    ρ_arr = vars["ρ"]
    u_arr = vars["u"]
    v_arr = vars["v"]
    w_arr = vars["w"]
    θ_arr = vars["θ"]

    for ip = 1:mesh.npoin
        j = ip_map[ip]   # index into VTK arrays
        ρ = ρ_arr[j]
        u = u_arr[j]
        v = v_arr[j]
        w = w_arr[j]
        θ = θ_arr[j]
        P = perfectGasLaw_ρθtoP(PhysConst; ρ=ρ, θ=θ)

        # Only overwrite qn; qe retains the reference state from the normal init
        q.qn[ip, 1] = ρ
        q.qn[ip, 2] = ρ * u
        q.qn[ip, 3] = ρ * v
        q.qn[ip, 4] = ρ * w
        q.qn[ip, 5] = ρ * θ
        q.qn[ip, end] = P
    end

    if rank == 0
        @info " VTK restart complete (npoin=$(mesh.npoin), iout=$iout)"
    end
end

"""
    write_p4est_checkpoint(output_dir, iter, partitioned_model)

Save the p4est forest topology to `output_dir/iter_N/iter_N.p4est`.
Called alongside each VTK write to enable AMR restarts.
Only called when `inputs[:lamr] == true`.
"""
function write_p4est_checkpoint(output_dir::String, iter::Int, partitioned_model)
    comm  = MPI.COMM_WORLD
    rank  = MPI.Comm_rank(comm)
    dir   = joinpath(output_dir, "iter_$(iter)")
    fname = joinpath(dir, "iter_$(iter).p4est")
    if rank == 0
        mkpath(dir)
    end
    MPI.Barrier(comm)
    # save_data=0: no per-quadrant payload, forest topology only
    # Dispatch on 2D (p4est_save) vs 3D (p8est_save) to avoid passing the wrong struct type.
    if partitioned_model.pXest_type isa GridapP4est.P4estType
        @outputrootonly P4est_wrapper.p4est_save(fname, partitioned_model.ptr_pXest, Cint(0))
    else
        @outputrootonly P4est_wrapper.p8est_save(fname, partitioned_model.ptr_pXest, Cint(0))
    end
end

"""
    read_vtk_amr_restart!(q, mesh, inputs; output_dir="", varnames=<gigales 7-var set>)

VTK + p4est-forest AMR restart, usable by any case (2D or 3D) — pair with
`:lrestart_amr`/`load_p4est_checkpoint_model`. Not to be confused with
`read_vtk_restart!` (plain, non-AMR VTK restart for LESICP-style cases).
Reads primitive point-data fields written by `user_uout!` (named `varnames`
— must match the case's own `qoutvars`) and reconstructs the conserved state
in q.qn by calling `user_read_vtu_point_data!` from the problem's
user_primitives.jl.

Required entry in `inputs`:
  - `:restart_vtk_input_dir`  path to OUTPUT_DIR containing iter_N/ subdirs

Optional (auto-detected from simulation.pvd if absent):
  - `:restart_vtk_iout`  iteration index
  - `:tinit`             simulation time at restart
"""
function read_vtk_amr_restart!(q, mesh, inputs; output_dir="",
                           varnames=["ρ", "ρu", "ρv", "ρw", "hl", "ρqt", "ρqp", "pressure"])
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    part = rank + 1

    vtk_dir = get(inputs, :restart_vtk_input_dir, output_dir)

    # Auto-detect iout and tinit from simulation.pvd if not provided
    if !haskey(inputs, :restart_vtk_iout)
        pvd_path = joinpath(vtk_dir, "simulation.pvd")
        time_arr = [0.0]
        iout_arr = [0.0]
        if rank == 0
            t_pvd, i_pvd = read_pvd_last_entry(pvd_path)
            time_arr[1]  = t_pvd
            iout_arr[1]  = Float64(i_pvd)
        end
        MPI.Bcast!(time_arr, 0, comm)
        MPI.Bcast!(iout_arr, 0, comm)
        inputs[:tinit]            = time_arr[1]
        inputs[:restart_vtk_iout] = Int(iout_arr[1])
        if rank == 0
            @info " VTK restart: last snapshot is iter_$(inputs[:restart_vtk_iout]) at t=$(inputs[:tinit]) s"
        end
    else
        # iout is already known (typically cached by sem_setup's pvd probe).  Take
        # the restart time from the timestamp the pvd recorded for THAT dump, not
        # from the current output schedule: :diagnostics_at_times is built from the
        # *current* DBG_DIAG_DT, so its iout-th slot equals the dump's time only
        # when the cadence has not changed since the dump was written (restarting
        # with a different cadence silently shifted tinit, e.g. 43200 -> 4800).
        t_pvd = [-1.0]
        if rank == 0
            pvd_path = joinpath(vtk_dir, "simulation.pvd")
            if isfile(pvd_path)
                for line in eachline(pvd_path)
                    m = match(r"timestep=\"([0-9eE+\-.]+)\"\s+file=\"iter_(\d+)\.pvtu\"", line)
                    if m !== nothing && parse(Int, m.captures[2]) == inputs[:restart_vtk_iout]
                        t_pvd[1] = parse(Float64, m.captures[1])
                        break
                    end
                end
            end
        end
        MPI.Bcast!(t_pvd, 0, comm)
        if t_pvd[1] >= 0.0
            inputs[:tinit] = t_pvd[1]
        else
            inputs[:tinit] = collect(Float64, inputs[:diagnostics_at_times])[inputs[:restart_vtk_iout]]
        end
        if rank == 0
            @info " VTK restart: snapshot is iter_$(inputs[:restart_vtk_iout]) at t=$(inputs[:tinit]) s"
        end
    end

    iout     = inputs[:restart_vtk_iout]
    nparts   = MPI.Comm_size(comm)
    part_str = lpad(part, ndigits(nparts), '0')
    fname    = joinpath(vtk_dir, "iter_$(iout)", "iter_$(iout)_$(part_str).vtu")

    if rank == 0
        @info " Reading VTK restart from: $fname"
    end

    if !function_exists(@__MODULE__, :user_read_vtu_point_data!)
        error("""
user_read_vtu_point_data! not found. Define it in your problem's user_primitives.jl:

    function user_read_vtu_point_data!(q, vars, ip_map, mesh)
        # vars is the Dict returned by read_vtu_point_data — keys are VTK variable names
        # ip_map maps mesh point index to VTK array index
        for ip = 1:mesh.npoin
            j = ip_map[ip]
            ρ = vars["ρ"][j]
            # ... unpack and reconstruct conserved state ...
            q.qn[ip, 1]   = ρ
            q.qn[ip, end] = vars["pressure"][j]
        end
    end
""")
    end

    vars, npoin_vtk = read_vtu_point_data(fname, vcat(varnames, "__coords__"))

    npoin_vtk == mesh.npoin ||
        error("Rank $rank: VTK point count ($npoin_vtk) ≠ mesh.npoin ($(mesh.npoin)).")

    ip_map = vtk_to_mesh_ipmap(vars["__coords__"], @view(mesh.coords[1,:]), @view(mesh.coords[2,:]), @view(mesh.coords[3,:]))

    user_read_vtu_point_data!(q, vars, ip_map, mesh)

    cdata, _ = read_vtu_cell_data(fname, ["gel_id", "ad_lvl"])
    if haskey(cdata, "ad_lvl") && haskey(cdata, "gel_id")
        stride = (mesh.ngl - 1)^mesh.nsd
        for iel = 1:mesh.nelem
            icell = (iel - 1) * stride + 1
            @assert Int(cdata["gel_id"][icell]) == mesh.el2gel[iel] "gel_id mismatch at iel=$iel"
            mesh.ad_lvl[iel] = Int(cdata["ad_lvl"][icell])
        end
    end

    if rank == 0
        @info " VTK restart complete (npoin=$(mesh.npoin), iout=$iout)"
    end
end

function write_NetCDF(SD::NSD_2D, mesh::St_mesh, q::Array, qaux::Array, mp,
                   connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                   t, title::String, OUTPUT_DIR::String, inputs, varnames, outvarnames;
                   iout=1, nvar=1, qexact=zeros(1,nvar), case="")
    # PERF: pull NCDatasets into Jexpresso's namespace on first use.
    _ensure_netcdf_loaded!()

    if (isa(varnames, Tuple)    || isa(varnames, String) )   varnames    = collect(varnames) end
    if (isa(outvarnames, Tuple) || isa(outvarnames, String)) outvarnames = collect(outvarnames) end

    xx      = @view(mesh.coords[1,:])
    yy      = @view(mesh.coords[2,:])
    nvar    = size(varnames, 1)
    noutvar = max(nvar, size(outvarnames,1))

    ngr            = mesh.ngr
    ngl            = mesh.ngl
    npoin          = mesh.npoin
    nelem          = mesh.nelem
    nelem_semi_inf = mesh.nelem_semi_inf
    if (nelem_semi_inf > 0)
        subelem = Array{Int64}(undef, nelem*(ngl-1)^2+nelem_semi_inf*(ngl-1)*(ngr-1), 4)
    else
        subelem = Array{Int64}(undef, nelem*(ngl-1)^2, 4)
    end

    nsubelem = size(subelem, 1)
    isel = 1
    for iel = 1:nelem
        for i = 1:ngl-1
            for j = 1:ngl-1
                ip1 = mesh.connijk[iel,i,j]
                ip2 = mesh.connijk[iel,i+1,j]
                ip3 = mesh.connijk[iel,i+1,j+1]
                ip4 = mesh.connijk[iel,i,j+1]
                subelem[isel, 1] = mesh.ip2gip[ip1]
                subelem[isel, 2] = mesh.ip2gip[ip2]
                subelem[isel, 3] = mesh.ip2gip[ip3]
                subelem[isel, 4] = mesh.ip2gip[ip4]
                
                
                isel = isel + 1
            end
        end
    end
    
    for iel = 1:nelem_semi_inf
        for i = 1:ngl-1
            for j = 1:ngr-1
                ip1 = mesh.connijk_lag[iel,i,j]
                ip2 = mesh.connijk_lag[iel,i+1,j]
                ip3 = mesh.connijk_lag[iel,i+1,j+1]
                ip4 = mesh.connijk_lag[iel,i,j+1]
                subelem[isel, 1] = mesh.ip2gip[ip1]
                subelem[isel, 2] = mesh.ip2gip[ip2]
                subelem[isel, 3] = mesh.ip2gip[ip3]
                subelem[isel, 4] = mesh.ip2gip[ip4]
                
                isel = isel + 1
            end
        end
    end

    #
    # Fetch user-defined diagnostic vars or take them from the solution vars:
    #
    qout = zeros(Float64, npoin, noutvar)
    u2uaux!(qaux, q, nvar, npoin)
    call_user_uout(qout, qaux, qexact, mp, inputs[:SOL_VARS_TYPE], npoin, nvar, noutvar)
    
    comm   = get_mpi_comm()
    rank   = MPI.Comm_rank(comm)
    nprocs = MPI.Comm_size(comm)

    local_list = findall(x->x == rank, mesh.gip2owner)
    # Gather data from all processes
    all_ip2gip  = MPI.gather(mesh.ip2gip[local_list], comm)
    all_xx      = MPI.gather(xx[local_list], comm)
    all_yy      = MPI.gather(yy[local_list], comm)
    all_subelem = MPI.gather(subelem, comm)
    all_qout    = MPI.gather(qout[local_list,:], comm)
    
    # Only rank 0 writes the file
    if rank == 0

        # Reshape all data
        global_ip2gip       = vcat(all_ip2gip...)
        global_xx           = vcat(all_xx...)[global_ip2gip]
        global_yy           = vcat(all_yy...)[global_ip2gip]
        global_qout_flat    = vcat(all_qout...)
        global_subelem_flat = vcat(all_subelem...)
        
        global_npoin::Int64    = length(global_xx)
        global_nsubelem::Int64 = length(global_subelem_flat) / 4

        global_subelem = reshape(global_subelem_flat, global_nsubelem, 4)
        global_qout    = reshape(global_qout_flat, global_npoin, noutvar)[global_ip2gip,:]
        
        # Write NetCDF file
        fout_name_global = string(OUTPUT_DIR, "/iter_", iout, ".nc")
        NCDataset(fout_name_global, "c") do ds
            
            # dimensions
            defDim(ds, "nMesh2_node", global_npoin)
            defDim(ds, "nMesh2_face", global_nsubelem)
            defDim(ds, "nMaxMesh2_face_nodes", 4)

            # mesh topology
            mesh = defVar(ds, "mesh", Int32, ())
            mesh.attrib["cf_role"]                = "mesh_topology"
            mesh.attrib["long_name"]              = "Topology of a 2-d unstructured mesh"
            mesh.attrib["topology_dimension"]     = 2
            mesh.attrib["node_coordinates"]       = "Mesh2_node_x Mesh2_node_y"
            mesh.attrib["face_node_connectivity"] = "Mesh2_face_nodes"
            mesh.attrib["face_dimension"]         = "nMesh2_face"

            # coordinates
            nx = defVar(ds, "Mesh2_node_x", Float64, ("nMesh2_node",))
            ny = defVar(ds, "Mesh2_node_y", Float64, ("nMesh2_node",))
            nx.attrib["standard_name"] = "longitude"
            nx.attrib["units"]         = "degrees_east"
            ny.attrib["standard_name"] = "latitude"
            ny.attrib["units"]         = "mdegrees_north"

            # connectivity
            FILL = Int32(2_147_483_647)
            f2n = defVar(ds, "Mesh2_face_nodes", Int32, ("nMesh2_face", "nMaxMesh2_face_nodes"); fillvalue=FILL)
            f2n.attrib["cf_role"]     = "face_node_connectivity"
            f2n.attrib["start_index"] = 1

            # data variables
            for ivar = 1:noutvar
                data_var = defVar(ds, "q$(ivar)", Float64, ("nMesh2_node",))
                data_var.attrib["long_name"] = "q$(ivar) field"
                data_var.attrib["location"]  = "node"
                data_var.attrib["mesh"]  = "mesh"
                data_var.attrib["units"]     = "N/A"

                data_var[:] = global_qout[:, ivar]
            end

            # global attributes
            ds.attrib["title"]       = "Unstructured data (MPI gathered)"
            ds.attrib["Conventions"] = "CF-1.11 UGRID-1.0"

            # write coordinate and connectivity data
            nx[:]  = global_xx
            ny[:]  = global_yy
            f2n[:] = global_subelem
            
        end
        
        println("Rank 0: Wrote global NetCDF file with $global_npoin nodes, $global_nsubelem elements")
    end
    
    MPI.Barrier(comm)
    
end

function write_NetCDF(SD::NSD_3D, mesh::St_mesh, q::Array, qaux::Array, mp,
                      connijk_original, poin_in_bdy_face_original, x_original, y_original, z_original,
                      t, title::String, OUTPUT_DIR::String, inputs::Dict, varnames, outvarnames;
                      iout=1, nvar=1, qexact=zeros(1,nvar), case="",
                      comm=MPI.COMM_WORLD)
    _ensure_netcdf_loaded!()

    if (isa(varnames, Tuple)    || isa(varnames, String))    varnames    = collect(varnames) end
    if (isa(outvarnames, Tuple) || isa(outvarnames, String)) outvarnames = collect(outvarnames) end

    nvar    = size(varnames, 1)
    noutvar = max(nvar, size(outvarnames, 1))

    rank   = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)

    # ----------------------------------------------------------------
    # local sizes
    # ----------------------------------------------------------------
    local_npoin    = mesh.npoin
    local_nsubelem = mesh.nelem * (mesh.ngl - 1)^3

    # ----------------------------------------------------------------
    # global sizes
    # ----------------------------------------------------------------
    global_npoin    = MPI.Allreduce(local_npoin,    +, comm)
    global_nsubelem = MPI.Allreduce(local_nsubelem, +, comm)

    # ----------------------------------------------------------------
    # local coordinates
    # ----------------------------------------------------------------
    xx = copy(@view(mesh.coords[1,:]))
    yy = copy(@view(mesh.coords[2,:]))
    zz = copy(@view(mesh.coords[3,:]))

    # ----------------------------------------------------------------
    # build local subelement connectivity using ip2gip for global node indices
    # ----------------------------------------------------------------
    subelem = Array{Int64}(undef, local_nsubelem, 8)
    isel = 1
    for iel = 1:mesh.nelem
        for i = 1:mesh.ngl-1
            for j = 1:mesh.ngl-1
                for k = 1:mesh.ngl-1
                    subelem[isel, :] = [
                        mesh.ip2gip[mesh.connijk[iel,i,  j,  k  ]],
                        mesh.ip2gip[mesh.connijk[iel,i+1,j,  k  ]],
                        mesh.ip2gip[mesh.connijk[iel,i+1,j+1,k  ]],
                        mesh.ip2gip[mesh.connijk[iel,i,  j+1,k  ]],
                        mesh.ip2gip[mesh.connijk[iel,i,  j,  k+1]],
                        mesh.ip2gip[mesh.connijk[iel,i+1,j,  k+1]],
                        mesh.ip2gip[mesh.connijk[iel,i+1,j+1,k+1]],
                        mesh.ip2gip[mesh.connijk[iel,i,  j+1,k+1]],
                    ]
                    isel += 1
                end
            end
        end
    end

    # ----------------------------------------------------------------
    # diagnostic output vars
    # ----------------------------------------------------------------
    qout = zeros(Float64, local_npoin, noutvar)
    u2uaux!(qaux, q, nvar, local_npoin)
    call_user_uout(qout, qaux, qexact, mp, inputs[:SOL_VARS_TYPE], local_npoin, nvar, noutvar)

    # ----------------------------------------------------------------
    # gather everything to rank 0
    # ----------------------------------------------------------------
    all_ip2gip  = MPI.gather(mesh.ip2gip, comm; root=0)
    all_xx      = MPI.gather(xx,          comm; root=0)
    all_yy      = MPI.gather(yy,          comm; root=0)
    all_zz      = MPI.gather(zz,          comm; root=0)
    all_subelem = MPI.gather(subelem,     comm; root=0)
    all_qout    = [MPI.gather(qout[:,ivar], comm; root=0) for ivar in 1:noutvar]

    # ----------------------------------------------------------------
    # rank 0 writes serially
    # ----------------------------------------------------------------
    if rank == 0
        all_ip2gip  = vcat(all_ip2gip...)
        all_xx      = vcat(all_xx...)
        all_yy      = vcat(all_yy...)
        all_zz      = vcat(all_zz...)
        all_subelem = vcat(all_subelem...)
        all_qout    = [vcat(all_qout[ivar]...) for ivar in 1:noutvar]

        perm = sortperm(all_ip2gip)
        # reorder node data by global index
        perm = sortperm(all_ip2gip)

        fout_name = string(OUTPUT_DIR, "/iter_", iout, ".nc")
        mkpath(dirname(fout_name))

        NCDataset(fout_name, "c") do ds

            # ---- dimensions ----
            defDim(ds, "nMesh3d_node",            global_npoin)
            defDim(ds, "nMesh3d_volume",          global_nsubelem)
            defDim(ds, "nMaxMesh3d_volume_nodes", 8)

            # ---- mesh topology ----
            mesh_var = defVar(ds, "mesh", Int32, ())
            mesh_var.attrib["cf_role"]                  = "mesh_topology"
            mesh_var.attrib["long_name"]                = "Topology of a 3-d unstructured mesh"
            mesh_var.attrib["topology_dimension"]       = 3
            mesh_var.attrib["node_coordinates"]         = "Mesh3d_node_x Mesh3d_node_y Mesh3d_node_z"
            mesh_var.attrib["volume_node_connectivity"] = "Mesh3d_volume_nodes"
            mesh_var.attrib["volume_shape_type"]        = "Mesh3d_vol_types"
            mesh_var.attrib["volume_dimension"]         = "nMesh3d_volume"

            # ---- volume types ----
            vol_types = defVar(ds, "Mesh3d_vol_types", Int32, ("nMesh3d_volume",))
            vol_types.attrib["cf_role"]       = "volume_shape_type"
            vol_types.attrib["long_name"]     = "Specifies the shape of the individual volumes."
            vol_types.attrib["flag_range"]    = [0, 2]
            vol_types.attrib["flag_values"]   = [0, 1, 2]
            vol_types.attrib["flag_meanings"] = "tetrahedron wedge hexahedron"

            # ---- node coordinates ----
            nx = defVar(ds, "Mesh3d_node_x", Float64, ("nMesh3d_node",))
            ny = defVar(ds, "Mesh3d_node_y", Float64, ("nMesh3d_node",))
            nz = defVar(ds, "Mesh3d_node_z", Float64, ("nMesh3d_node",))
            nx.attrib["standard_name"] = "projection_x_coordinate"
            nx.attrib["units"]         = "m"
            ny.attrib["standard_name"] = "projection_y_coordinate"
            ny.attrib["units"]         = "m"
            nz.attrib["standard_name"] = "projection_z_coordinate"
            nz.attrib["units"]         = "m"

            # ---- connectivity ----
            FILL = Int32(2_147_483_647)
            v2n = defVar(ds, "Mesh3d_volume_nodes", Int32,
                         ("nMesh3d_volume", "nMaxMesh3d_volume_nodes"); fillvalue=FILL)
            v2n.attrib["cf_role"]     = "volume_node_connectivity"
            v2n.attrib["start_index"] = 1

            # ---- solution variables ----
            data_vars = [defVar(ds, "q$(ivar)", Float64, ("nMesh3d_node",)) for ivar = 1:noutvar]
            for ivar = 1:noutvar
                data_vars[ivar].attrib["long_name"] = "q$(ivar) field"
                data_vars[ivar].attrib["location"]  = "node"
                data_vars[ivar].attrib["units"]     = "N/A"
            end

            # ---- global attributes ----
            ds.attrib["title"]       = "Unstructured data"
            ds.attrib["Conventions"] = "CF-1.11 UGRID-1.0"

            # ---- write data (nodes reordered by global index) ----
            vol_types[:] = fill(Int32(2), global_nsubelem)
            nx[:]        = all_xx[perm]
            ny[:]        = all_yy[perm]
            nz[:]        = all_zz[perm]
            v2n[:]       = all_subelem
            for ivar = 1:noutvar
                data_vars[ivar][:] = all_qout[ivar][perm]
            end

        end
    end

    MPI.Barrier(comm)

end
