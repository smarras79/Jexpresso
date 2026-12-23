using Crayons.Box
using PrettyTables

function mod_inputs_user_inputs!(inputs, rank = 0)

    error_flag::Int8 = 0
    
    #Store parsed arguments xxx into inputs[:xxx]
    _parsedToInputs(inputs, parsed_equations, parsed_equations_case_name)
    
    print_rank(GREEN_FG(string(" # Read inputs dict from ", user_input_file, " ... \n")); msg_rank = rank)
    if rank == 0
        # Wrap long values across multiple lines so nothing is cropped — the
        # default pretty_table truncates wide cells with "…" and hides the
        # tail of long paths / vectors / NamedTuples that users need to see.
        term_cols = try displaysize(stdout)[2] catch; 120 end
        key_w     = 32
        # Leave room for the two outer borders, the column separator, and the
        # padding PrettyTables adds around each cell (≈ 7 chars total).
        val_w     = max(40, term_cols - key_w - 7)
        pretty_table(inputs;
                     sortkeys       = true,
                     border_crayon  = crayon"yellow",
                     linebreaks     = true,
                     autowrap       = true,
                     columns_width  = [key_w, val_w],
                     crop           = :none)
    end
    print_rank(GREEN_FG(string(" # Read inputs dict from ", user_input_file, " ... DONE\n")); msg_rank = rank)
    
    #
    # Check that necessary inputs exist in the Dict inside .../IO/user_inputs.jl
    #
    get(inputs, :AD, nothing) == FV() || mod_inputs_check(inputs, :nop, Int8(4), "w")  #Polynomial order (none for FV)
    
    if(!haskey(inputs, :backend))
        inputs[:backend] = CPU()
    end
    
    if (inputs[:backend] != CPU())
        if (inputs[:backend] == CUDABackend())
            global TInt   = Int32
            global TFloat = Float32
            global cpu    = false
        else
            global TInt   = Int32
            global TFloat = Float32
            global cpu    = false
        end
    end


    if(!haskey(inputs, :RT_atmos_coupling))
       inputs[:RT_atmos_coupling] = false
    end

    if (inputs[:RT_atmos_coupling])
        inputs[:RT_radiative_heating] = true
    end


    if(!haskey(inputs, :RT_radiative_heating))
       inputs[:RT_radiative_heating] = false
    end

    if(!haskey(inputs, :lmanufactured_solution))
       inputs[:lmanufactured_solution] = false
    end

    if(!haskey(inputs, :RT_amr_threshold))
       inputs[:lRT_amr_threshold] = [1.0]
    end

    if(!haskey(inputs, :lRT_problem))
       inputs[:lRT_problem] = false
    end

    if(!haskey(inputs, :lRT_from_data))
       inputs[:lRT_from_data] = false
    end
    if (inputs[:lRT_from_data])
       if (!(haskey(inputs, :RT_shortwave)))
            inputs[:RT_longwave] = true
            inputs[:RT_shortwave] = false
       elseif inputs[:RT_shortwave]
            inputs[:RT_longwave] = false
       else
            inputs[:RT_longwave] = true
       end

    end

    if (!(haskey(inputs, :RT_shortwave)))
        inputs[:RT_shortwave] = false
    end
    
    if (!(haskey(inputs, :RT_longwave)))
        inputs[:RT_longwave] = false
    end

    if(!haskey(inputs, :RT_S0_flux))
        inputs[:RT_S0_flux] = 1361.0
    end
    if(!haskey(inputs, :RT_μ0))
        inputs[:RT_μ0] = 0.5
    end
    if(!haskey(inputs, :RT_ϕ0))
        inputs[:RT_ϕ0] = 3*π/4
    end
    if(!haskey(inputs, :RT_δ_beam))
        inputs[:RT_δ_beam] = 0.05
    end
    if(!haskey(inputs, :RT_ϵ_surface))
        inputs[:RT_ϵ_surface] = 0.97
    end
    if(!haskey(inputs, :RT_T_space))
        inputs[:RT_T_space] = 0.0
    end

    if(!haskey(inputs, :RT_data_file))
       inputs[:RT_data_file] = ""
    end

    if(!haskey(inputs, :lcubed_sphere_angular_mesh))
       inputs[:lcubed_sphere_angular_mesh] = false
    end

    if(!haskey(inputs, :rad_HG_g))
      inputs[:rad_HG_g] = 0.0
    end

    if(!haskey(inputs, :extra_dimensions))
      inputs[:extra_dimensions] = 0
    end
    
    if(!haskey(inputs, :adaptive_extra_meshes))
      inputs[:adaptive_extra_meshes] = false
    end

    if(!haskey(inputs, :RT_precond))
      inputs[:RT_precond] = :global_lu
    end

    if(!haskey(inputs, :RT_gmres_tol))
      inputs[:RT_gmres_tol] = 1e-4
    end

    if(!haskey(inputs, :RT_gmres_restart))
      inputs[:RT_gmres_restart] = 100
    end

    if(!haskey(inputs, :RT_asm_ilu_tau))
      inputs[:RT_asm_ilu_tau] = 0.1
    end

    if(!haskey(inputs, :extra_dimensions_order))
      inputs[:extra_dimensions_order] = 0
    end

    if(!haskey(inputs, :extra_dimensions_nelemx))
      inputs[:extra_dimensions_nelemx] = 2
    end

    if(!haskey(inputs, :extra_dimensions_nelemy))
      inputs[:extra_dimensions_nelemy] = 2
    end

    if(!haskey(inputs, :extra_dimensions_xmin))
      inputs[:extra_dimensions_xmin] = 0
    end

    if(!haskey(inputs, :extra_dimensions_xmax))
        inputs[:extra_dimensions_xmax] = 2*π
    end

    if(!haskey(inputs, :extra_dimensions_ymin))
      inputs[:extra_dimensions_ymin] = 0
    end

    if(!haskey(inputs, :extra_dimensions_ymax))
        inputs[:extra_dimensions_ymax] = 2*π
    end

    if(!haskey(inputs, :lwall_model))
       inputs[:lwall_model] = false
    end

    # :lxy_partition chooses how the cells of a gmsh grid are divided
    # among the MPI ranks; nothing else. Both values read the .msh once
    # on rank 0, broadcast it, and give every rank its OWNED cells only
    # (je_DiscreteModel, Geom.jl):
    #
    #   true   x-y COLUMNS. _compute_xy_partition (mesh.jl) bins cells
    #          into a uniform nx × ny grid by centroid so each rank owns
    #          a rectangular block of the bounding box. That partition is
    #          what a 1D-implicit scheme (IMEX, HEVI) needs, since a
    #          vertical column has to live on one rank, and it is the only
    #          thing it is for.
    #
    #   false  p4est. _compute_p4est_partition (mesh.jl) orders the cells
    #          along a Morton curve through their centroids and cuts the
    #          sequence into equal contiguous blocks, as p4est partitions
    #          a forest: every rank owns floor(N/P) or ceil(N/P) cells on
    #          any grid, flat, 3D or a curved shell.
    #
    # `false` uses the Morton-curve partition (p4est convention).
    # `GmshDiscreteModel(parts, file)` instead. Besides parsing the file
    # on every rank (and SIGBUSing on Apple Silicon + Open MPI), it gave
    # each rank a layer of GHOST cells on top of the ones it owns, and
    # mod_mesh_read_gmsh! integrated them as ordinary elements: every
    # element near a partition cut was counted on two or three ranks.
    # The run started cleanly (a state at rest has a zero RHS whatever the
    # weights) and blew up once the flow developed. Fixed; mesh caches
    # written before the fix are invalidated (_CACHE_SCHEMA_VERSION 5).
    #
    # WHY THE DEFAULT IS STILL `true`.
    #
    # A uniform geometric bin only balances a UNIFORM mesh. Running the
    # same algorithm over three meshes in this repo, max load / ideal:
    #
    #                                        16      32      64 ranks
    #   ffs_step_M7        uniform h        1.19x   1.19x   1.27x
    #   ffs_step_M7_round  unstructured     1.27x   1.31x   1.36x
    #   shock_circle_M7    2.2 mm wall,
    #                      77 mm far field  5.68x   6.66x   7.55x
    #
    # i.e. on a wall-clustered grid at 64 ranks one rank owns 1687 cells
    # against an ideal 223 and every other rank waits for it. Any graded
    # mesh has that problem — a boundary layer, a refined shock region,
    # AMR — and the more graded the grid, the worse it gets. A deck on
    # such a mesh should set `:lxy_partition => false`; CompEuler/
    # shock_circle_M7 and CompEuler/rampCaoEtAl2021 do.
    #
    # A column partition is a column-solver choice, not a global one, and
    # since the flag no longer carries the read strategy with it, `false`
    # could now be the default. It is left `true` because flipping it
    # moves every gmsh-reading deck onto a different partition: answers
    # change at round-off everywhere, and outright in the decks whose
    # DynSGS norms are partition-dependent (`:dsgs_norms => "rank"`:
    # MHD/smoothVortex, ShallowWater/SoliWaveIslandDSGS), while column
    # solvers would have to opt back in. That is a separate decision.
    if(!haskey(inputs, :lxy_partition))
        inputs[:lxy_partition] = true
    end
    #   :lxy_partition_balanced  with :lxy_partition => true: the nx × ny bins hold equal NUMBERS
    #                      of cells (x-rank columns, y-rank blocks within each) instead of equal
    #                      extents, so a graded mesh is balanced to within one cell, with the same
    #                      rank-0 read and local meshes without ghost cells (mesh.jl,
    #                      _compute_xy_partition). Off unless the deck sets it (not defaulted here:
    #                      the key is part of the mesh-cache fingerprint).

    if(!haskey(inputs, :ifirst_wall_node_index))
         inputs[:ifirst_wall_node_index] = 2 #default is the first LGL point above the surface node along the vertical direction of the surface element
    end
    
    if(!haskey(inputs, :lkep))
       inputs[:lkep] = false
    end
    
    if(!haskey(inputs, :bdy_fluxes))
       inputs[:bdy_fluxes] = false
    end

    if(!haskey(inputs, :bulk_fluxes))
        inputs[:bulk_fluxes] = false
    else
        if inputs[:bulk_fluxes]  == true
            if inputs[:bdy_fluxes]  == false
                inputs[:bdy_fluxes]  = true
            end
        end
    end
    
    if(!haskey(inputs, :LST))
       inputs[:LST] = false
    end

    if(!haskey(inputs, :LST_files))
        inputs[:LST_files] = ("./data_files/LS_heat_forcing.dat","./data_files/LS_rad_cooling.dat","./data_files/LS_vapor_forcing.dat")
    end

    if(!haskey(inputs, :nlay_pg))
       inputs[:nlay_pg] = 10
    end

    if(!haskey(inputs, :nx_pg))
       inputs[:nx_pg] = 10
    end

    if(!haskey(inputs, :ny_pg))
       inputs[:ny_pg] = 10
    end

    if(!haskey(inputs, :ltwo_stream_radiation))
       inputs[:ltwo_stream_radiation] = false
    end

    if(!haskey(inputs, :lphysics_grid))
       inputs[:lphysics_grid] = false
    end

    if(!haskey(inputs, :sounding_file))
       inputs[:sounding_file] = "empty"
    end

    if(!haskey(inputs, :topo_database))
       inputs[:topo_database] = "empty"
    end

    if(!haskey(inputs, :read_topo_latmin))
        inputs[:read_topo_latmin] = -89.99
    end

    if(!haskey(inputs, :read_topo_latmax))
        inputs[:read_topo_latmax] = 89.99
    end
    
    if(!haskey(inputs, :read_topo_lonmin))
        inputs[:read_topo_lonmin] = -179.99
    end

    if(!haskey(inputs, :read_topo_lonmax))
        inputs[:read_topo_lonmax] = 179.99
    end

    if(!haskey(inputs, :read_topo_zone))
        inputs[:read_topo_zone] = 20
    end

    if(!haskey(inputs, :llinsolve))
      inputs[:llinsolve] = false
    end

    if(!haskey(inputs, :lsparse))
        inputs[:lsparse] = true

        if(haskey(inputs, :lelementLearning) &&
            inputs[:lelementLearning] == true)
           # inputs[:lsparse] = false
        end
    else
        if(inputs[:lsparse] == true &&
            haskey(inputs, :lelementLearning) &&
            inputs[:lelementLearning] == true)
            #inputs[:lsparse] = false
        end
    end
    
    if(!haskey(inputs, :NNfile))
      inputs[:NNfile] = nothing
    end


    if(!haskey(inputs, :plot_vlines))
      inputs[:plot_vlines] = "empty"
    end

    if(!haskey(inputs, :plot_hlines))
      inputs[:plot_hlines] = "empty"
    end

    # Colormap for the 2D PNG writer (any ColorSchemes.jl name). The
    # default is cmocean's desaturated diverging "balance", which renders
    # wave fields better than highly saturated maps like viridis.
    if(!haskey(inputs, :plot_colormap))
      inputs[:plot_colormap] = :balance
    end

    # PNG writers: true (default) renders all variables of an output time
    # as ONE plot-matrix figure -- the gksqt window is updated in place and
    # fields-it<n>.png is written. false writes one silent PNG per variable
    # instead (<var>-it<n>.png) and opens no window; see render_plot_matrix
    # in jeplots.jl for why the two modes are mutually exclusive under GR.
    if(!haskey(inputs, :plot_matrix))
      inputs[:plot_matrix] = true
    end

    # 2D PNG writer extras (plot_triangulation in plotting/jeplots.jl):
    # variable selection, log10 rendering, fixed color ranges, magnetic
    # field-line and velocity-vector overlays, a vertical-profile figure.
    # All optional; these defaults reproduce the plain behaviour. See
    # problems/MHD/fluxEmergenceSon2025/user_inputs.jl for a full use.
    for (key, val) in (
        (:plot_vars,             nothing),            # names to render (nothing = all output variables)
        (:plot_log10,            String[]),           # names rendered as log10(var) (PNG); VTK adds a log10_<var> field
        (:plot_markers,          20),                 # 1D PNG: number of markers drawn along each curve (0 = lines only)
        (:plot_clims,            Dict{String,Any}()), # name => (lo, hi) fixed color range
        (:plot_fieldlines,       nothing),            # (Bx, By) names -> vector-potential isocontours
        (:plot_fieldlines_levels, 40),
        (:plot_vectors,          nothing),            # (u, v) names -> arrow overlay
        (:plot_vectors_ref,      nothing),            # speed of the reference arrow (nothing = max)
        (:plot_vectors_n,        (30, 13)),           # arrows per direction
        (:plot_overlay_on,       nothing),            # panels that get the overlays (nothing = all)
        (:plot_xlabel,           "x"),
        (:plot_ylabel,           "y"),
        (:plot_time_unit,        " s"),               # appended to "t = ..." in the titles
        (:plot_user,             true),               # 1D: the case's user_plot_1d figure, if it ships one
        (:plot_dsgs,             true),               # μ_dsgs panels of a DynSGS run
        (:plot_dsgs_vars,        nothing),            # damped variables whose μ_dsgs panel is written (nothing = all)
        (:plot_dsgs_log10,       false),              # log₁₀ μ_dsgs panels (PNG) / log10_mu_dsgs fields (VTK), floored at :plot_dsgs_floor
        (:plot_dsgs_floor,       1.0e-6),
        (:plot_raster_nmax,      400),                # raster points along the longer side
        (:plot_profile_x,        nothing),            # x of the vertical-profile figure (nothing = none)
        (:plot_profile_vars,     nothing),
        (:plot_profile_log10,    String[]),
        (:plot_profile_ylims,    Dict{String,Any}()),
        (:plot_profile_vlines,   Float64[]))
        if(!haskey(inputs, key))
            inputs[key] = val
        end
    end

    if(!haskey(inputs, :plot_axis))
      inputs[:plot_axis] = "empty"
    end
   
    if(!haskey(inputs, :plot_overlap))
      inputs[:plot_overlap] = false
    end

    if(!haskey(inputs, :lperiodic_1d))
      inputs[:lperiodic_1d] = false
    end
    
    if(!haskey(inputs, :llaguerre_bc))
      inputs[:llaguerre_bc] = false
    end

    if(!haskey(inputs, :laguerre_tag))
      inputs[:laguerre_tag] = "none"
    end

    if(!haskey(inputs, :lperiodic_laguerre))
      inputs[:lperiodic_laguerre] = false
    end

    if(!haskey(inputs,:llaguerre_1d_right))
      inputs[:llaguerre_1d_right] = false
    end

    if(!haskey(inputs,:llaguerre_1d_left))
      inputs[:llaguerre_1d_left] = false
    end

    if(!haskey(inputs,:laguerre_beta))
      inputs[:laguerre_beta] = 1.0
    end
    
    if(!haskey(inputs,:nop_laguerre))
        inputs[:nop_laguerre] = 18
    end
    
    if(!haskey(inputs,:xfac_laguerre))
        inputs[:xfac_laguerre] = 1.0
    end

    if(!haskey(inputs,:yfac_laguerre))
        inputs[:yfac_laguerre] = 1.0
    end
     
    # Node-wise realizability repair (src/kernel/positivity/). OFF by default,
    # so no existing case changes. The two floors are ABSOLUTE and have no safe
    # default — a deck that turns the repair on must state them from its own
    # scales, and positivity_validate errors if it does not.
    if(!haskey(inputs, :lpositivity))
        inputs[:lpositivity] = false
    end
    if(!haskey(inputs, :positivity_rho_min))
        inputs[:positivity_rho_min] = 0.0
    end
    if(!haskey(inputs, :positivity_p_min))
        inputs[:positivity_p_min] = 0.0
    end
    if(!haskey(inputs, :positivity_report))
        inputs[:positivity_report] = true
    end
    # How often (in RHS calls) the ranks meet to reduce the audit counters.
    # The trigger must be identical on every rank — it is a collective — so it
    # is a call count, not an engagement count.
    if(!haskey(inputs, :positivity_report_every))
        inputs[:positivity_report_every] = 1000
    end

    if(!haskey(inputs,:lfilter))
        inputs[:lfilter] = false
    end

    # Modal-filter placement. Preserve the historical RHS-stage behavior by
    # default; cases can opt into filtering the accepted solution once every
    # `:filter_every_k_steps` completed timesteps.
    if !haskey(inputs, :filter_schedule)
        inputs[:filter_schedule] = "stage"
    end
    if !haskey(inputs, :filter_every_k_steps)
        inputs[:filter_every_k_steps] = 1
    end
    inputs[:filter_schedule] = lowercase(string(inputs[:filter_schedule]))
    inputs[:filter_schedule] in ("stage", "accepted_step") ||
        error(":filter_schedule must be \"stage\" or \"accepted_step\".")
    inputs[:filter_every_k_steps] isa Integer && inputs[:filter_every_k_steps] >= 1 ||
        error(":filter_every_k_steps must be a positive integer.")
    inputs[:filter_schedule] == "accepted_step" && inputs[:backend] != CPU() &&
        error("accepted-step modal filtering is currently implemented for the CPU backend only.")

    if(!haskey(inputs,:mu_x))
        inputs[:mu_x] = 0.0
    end

    if(!haskey(inputs,:mu_y))
        inputs[:mu_y] = 0.0
    end

    if(!haskey(inputs,:mu_z))
        inputs[:mu_z] = 0.0
    end

    if(!haskey(inputs,:lwarp))
        inputs[:lwarp] = false
    end

    if inputs[:lwarp] == true
        if(!haskey(inputs,:z_transition_start))
            inputs[:z_transition_start] = -1000.0
        end
        if(!haskey(inputs,:z_transition_end))
             inputs[:z_transition_end] = 2200.0
        end
    end
    
    if(!haskey(inputs,:lstretch))
        inputs[:lstretch] = false
    end
    
    if inputs[:lstretch] == true
        if(!haskey(inputs,:stretch_type))
            inputs[:stretch_type] = "powerlaw"
        else
            if inputs[:stretch_type] == "fixed_first"
                if(!haskey(inputs, :first_zelement_size))
                    inputs[:first_zelement_size] = 1.0;
                end
            elseif (inputs[:stretch_type] == "fixed_first_twoblocks_weak" ||
                inputs[:stretch_type] == "fixed_first_twoblocks_strong" ||
                inputs[:stretch_type] == "fixed_first_twoblocks_strong_weak")
                
                if(!haskey(inputs, :first_zelement_size))
                    inputs[:first_zelement_size] = 1.0;
                end
                if(!haskey(inputs, :max_zelement_size_bottom))
                    inputs[:max_zelement_size_bottom] = 1.0;
                end
                if(!haskey(inputs, :zlevel_transition))
                    inputs[:zlevel_transition] = 1000000000.0
                end
                if(!haskey(inputs, :uniform_zelement_size))
                    inputs[:uniform_zelement_size] = 1.0
                end
                if(!haskey(inputs, :max_zelement_size_top))
                    inputs[:max_zelement_size_top] = 1.0;
                end
            end
            
        end
    end
    
    if(!haskey(inputs,:mount_type))
        inputs[:lagnesi] = "agnesi"
    end

    if(!haskey(inputs,:a_mount))
        inputs[:a_mount] = 10000.0
    end

    if(!haskey(inputs,:h_mount))
        inputs[:h_mount] = 1.0
    end
    
    if(!haskey(inputs,:c_mount))
        inputs[:c_mount] = 0.0
    end

    if(!haskey(inputs,:luser_bc))
        inputs[:luser_bc] = true
    end
    
    if(!haskey(inputs,:xscale))
        inputs[:xscale] = 1.0
    end

    if(!haskey(inputs,:yscale))
        inputs[:yscale] = 1.0
    end
    
    if(!haskey(inputs, :xdisp))
        inputs[:xdisp] = 0.0
    end
    
    if(!haskey(inputs, :ydisp))
        inputs[:ydisp] = 0.0
    end

    if(!haskey(inputs, :filter_type))
        inputs[:filter_type] = "erf"
    end
    #
    # Plotting parameters:
    #
    if(!haskey(inputs, :outformat))
        inputs[:outformat] = NONE()
    else
        if lowercase(inputs[:outformat]) == "png"
            inputs[:outformat] = PNG()
        elseif lowercase(inputs[:outformat]) == "vtk"
            inputs[:outformat] = VTK()
        elseif lowercase(inputs[:outformat]) == "hdf5" || lowercase(inputs[:outformat]) == "h5"
            inputs[:outformat] = HDF5()
        elseif lowercase(inputs[:outformat]) == "netcdf" || lowercase(inputs[:outformat]) == "netcdf"
            inputs[:outformat] = NETCDF()
        else
            inputs[:outformat] = NONE()
        end
    end

    # Write png to surface using Spline2D interpolation of unstructured data:
    if(!haskey(inputs, :lplot_surf3d))
        inputs[:lplot_surf3d] = false
    end
    if(!haskey(inputs, :lvolume3d))
        inputs[:lvolume3d] = false
    end
    if(!haskey(inputs, :smoothing_factor))
        #This is the spline2d smoothing factor. Too small and it may break the spline2d, but it should be as small as possible for precision
        inputs[:smoothing_factor] = 1.0e-1
    end
    
    #
    # END Plotting parameters:
    #

    #Restart:
    if (!haskey(inputs, :lrestart))
        inputs[:lrestart] = false
    end
    
    if (!haskey(inputs, :lrestart_vtk))
        inputs[:lrestart_vtk] = false
    end


    if (!haskey(inputs, :lrestart_amr))
        inputs[:lrestart_amr] = false
    end
    #
    # Time:
    #
    if(!haskey(inputs, :ndiagnostics_outputs))
        inputs[:ndiagnostics_outputs] = 0
    end
    inputs[:lstep_heartbeat] = get(inputs, :lstep_heartbeat, false) == true   # per-step progress line
    # Discrete totals of the :conservation_slots every :conservation_every steps (0: off) to
    # <output_dir>/<:conservation_file>; plot with tools/plot_conservation.py. The file name is a
    # String, or a Function of the completed inputs that returns one, evaluated when the file is
    # opened: one name per run for cases whose runs share an output directory (MHD/smoothVortex,
    # MHD/alfvenWaveBabbarRanocha2026).
    inputs[:conservation_every] = Int(get(inputs, :conservation_every, 0))
    inputs[:conservation_slots] = Int.(collect(get(inputs, :conservation_slots, [1])))
    inputs[:conservation_file]  = get(inputs, :conservation_file, "conservation.dat")
    # problems/MHD/blastBalsaraSpicer1999: ambient |B| along x (Heaviside-Lorentz); ambient β = 0.2/B0².
    # 100/√(4π) is Balsara & Spicer's B = 100 (β = 2.51e-4). Change only this for a β sweep.
    inputs[:blast_B0] = Float64(get(inputs, :blast_B0, 100.0/sqrt(4.0*π)))
    # problems/MHD/shockCloudDaiWoodward1998 (and shockCloudMach15DaiWoodward1998): which test ("letters",
    # Fig. 20, or "cloud", Fig. 23), the initial shock position, and the width over which the shock and the
    # cloud edges are spread (0: DW's sharp data).
    inputs[:sc_problem] = String(get(inputs, :sc_problem, "letters"))
    inputs[:sc_shock_x] = Float64(get(inputs, :sc_shock_x, 0.2))
    inputs[:sc_smooth]  = Float64(get(inputs, :sc_smooth, 0.0))
    if(!haskey(inputs, :Δt))
        inputs[:Δt] = 0.1  #Initial time is 0.0 by default
    end
    
    if(!haskey(inputs, :radiation_time_step))
        inputs[:radiation_time_step] = inputs[:Δt]*100
    end

    if(!haskey(inputs, :restart_time))
        inputs[:restart_time] = 0.0
    end


    #mod_inputs_check(inputs, :Δt, Float64(0.1), "w") #Δt --> this will be computed from CFL later on
    if(!haskey(inputs, :tinit))
        inputs[:tinit] = 0.0  #Initial time is 0.0 by default
    end
    if(!haskey(inputs, :tend))
        inputs[:tend] = 0.0  #end time is 0.0 by default
    end
    # Δt must be positive, finite and nonzero in Float32 (warm-up); checked on all ranks
    if !inputs[:llinsolve] && Float64(inputs[:tend]) > Float64(inputs[:tinit])
        Δt = inputs[:Δt]
        ok = Δt isa Real && isfinite(Δt) && Δt > 0 && Float32(Δt) > 0
        ok || error(" # :Δt => " * repr(Δt) * " (" * string(typeof(Δt)) * ") is not a usable time step for " *
                    "tinit = " * string(inputs[:tinit]) * ", tend = " * string(inputs[:tend]) *
                    ": it must be a positive, finite number, at least 1e-38. Check the :Δt line of the case's user_inputs.jl (an expression " *
                    "or a pasted Unicode minus sign − instead of - can turn 5.0e-5 into something else).")
    end

    if( !haskey(inputs, :diagnostics_at_times) )
        inputs[:diagnostics_at_times] = inputs[:tend]
        if (!haskey(inputs, :ndiagnostics_outputs))
            inputs[:ndiagnostics_outputs] = 1 #Force this to none to avoid double output
        end
    else
        inputs[:ndiagnostics_outputs] = 0
    end



    #---------------------------------------------------------------------------
    #LES statistics
    #---------------------------------------------------------------------------
    if(!haskey(inputs, :statistics_time))
        inputs[:statistics_time] = Float64[]
    end

    if(!haskey(inputs, :statistics_online_start))
        inputs[:statistics_online_start] = Inf
    end

    if(!haskey(inputs, :statistics_online_interval))
        inputs[:statistics_online_interval] = Float32(inputs[:Δt])
    end

    if(!haskey(inputs, :lesprofile_vars))
        inputs[:lesprofile_vars] = []
    end

    if(!haskey(inputs, :lesstress_vars))
        inputs[:lesstress_vars] = []
    end


    #---------------------------------------------------------------------------
    #END LES statistics
    #---------------------------------------------------------------------------

    
    if(!haskey(inputs, :lexact_integration))
        inputs[:lexact_integration] = false #Default integration rule is INEXACT
    end
    if(!haskey(inputs, :llump))
        inputs[:llump] = false #Default no-mass lumping (this is only useful if we use Exact integration)
    end
    
    if(haskey(inputs, :interpolation_nodes))
        
        if(lowercase(inputs[:interpolation_nodes]) == "llg"  ||
            lowercase(inputs[:interpolation_nodes]) == "gll" ||
            lowercase(inputs[:interpolation_nodes]) == "lgl")
            inputs[:interpolation_nodes] = LGL()

        elseif(lowercase(inputs[:interpolation_nodes]) == "lg" ||
            lowercase(inputs[:interpolation_nodes]) == "gl")
            inputs[:interpolation_nodes] = LG()
            
        elseif(lowercase(inputs[:interpolation_nodes]) == "cg" ||
            lowercase(inputs[:interpolation_nodes]) == "gc")
            inputs[:interpolation_nodes] = CG()
            
        elseif(lowercase(inputs[:interpolation_nodes]) == "cgl" ||
            lowercase(inputs[:interpolation_nodes]) == "gcl")
            inputs[:interpolation_nodes] = CGL()
        else
            s = """
                    ERROR in user_inputs.jl --> :interpolation_nodes
                    
                        Chose among:
                         - "lgl"
                         - "lg"
                         - "cg"
                         - "cgl"
                  """
            
            error(s)
        end
    else
        #default are LGL
        inputs[:interpolation_nodes] = LGL()
    end

    if(haskey(inputs, :quadrature_nodes))
        
        if(lowercase(inputs[:quadrature_nodes]) == "llg" ||
            lowercase(inputs[:quadrature_nodes]) == "gll" ||
            lowercase(inputs[:quadrature_nodes]) == "lgl")
            inputs[:quadrature_nodes] = LGL()

        elseif(lowercase(inputs[:quadrature_nodes]) == "lg" ||
            lowercase(inputs[:quadrature_nodes]) == "gl")
            inputs[:quadrature_nodes] = LG()
            
        elseif(lowercase(inputs[:quadrature_nodes]) == "cg" ||
            lowercase(inputs[:quadrature_nodes]) == "gc")
            inputs[:quadrature_nodes] = CG()
            
        elseif(lowercase(inputs[:quadrature_nodes]) == "cgl" ||
            lowercase(inputs[:quadrature_nodes]) == "gcl")
            inputs[:quadrature_nodes] = CGL()
        else
            s = """
                    ERROR in user_inputs.jl --> :quadrature_nodes
                    
                        Chose among:
                         - "lgl"
                         - "lg"
                         - "cg"
                         - "cgl"
                  """
            
            error(s)            
        end
    else
        #default are LGL
        inputs[:quadrature_nodes] = LGL()
    end

    #
    # Element learning (lelemLearning)
    #
    if (!haskey(inputs, :Nsamp))
    	inputs[:Nsamp] = 1
    end
    if (!haskey(inputs, :lelementLearning))
        inputs[:lelementLearning] = false
    end
    
    if !haskey(inputs, :lEL_Sample)
        inputs[:lEL_Sample] = false
    end
        
    #
    # DifferentialEquations.jl is used to solved the ODEs resulting from the method-of-lines
    # https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/
    #
    if(!haskey(inputs, :ode_solver))
        s = """
                        WARNING in user_inputs.jl --> :ode_solver
                        
                            See usable solvers at
                            https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/

                        SSPRK53 will be used by default.
                            """            
            inputs[:ode_solver] = SSPRK54()
        
            @warn s
    end
    if(!haskey(inputs, :ode_adaptive_solver))
        inputs[:ode_adaptive_solver] = false
    end

    # Shallow-water positivity limiting. The limiter is opt-in so existing
    # cases retain bit-for-bit time-integration behavior. `stage` requires an
    # algorithm with a stage_limiter! hook; `step` uses a universal accepted-
    # step callback; `stage_and_step` enables both; `auto` prefers stages and
    # falls back to accepted steps.
    if !haskey(inputs, :swe_limiter)
        inputs[:swe_limiter] = "none"
    end
    if !haskey(inputs, :swe_limiter_schedule)
        inputs[:swe_limiter_schedule] = "none"
    end
    if !haskey(inputs, :swe_hmin)
        inputs[:swe_hmin] = 1.0e-3
    end
    # Spherical shell only: :swe_limiter => "conservative" is the element
    # limiter of sphere_time_loop.jl (the shell counterpart of
    # :positivity_method => "conservative"): elements with a node below
    # :swe_hmin, or faster than |u_e| + :swe_limiter_froude*sqrt(g h_e) (element
    # means; default 2), are contracted towards their mean, conserving mass and
    # momentum. The "clip" floor stays behind it as the fallback.
    # Velocity cap applied by the same limiter after the depth floor:
    # |(Hu, Hv)| <= swe_umax * H, momentum rescaled, H untouched. 0 = off.
    # Needs :swe_limiter => "clip" (it runs inside that limiter).
    # :swe_velocity_wet_depth => h_wet (spherical shell, default 0): the
    # diagnostics report the desingularized speed √2 φ|φu|/√(φ⁴ + max(φ, g h_wet)⁴)
    # instead of |φu|/φ, for a case whose flux advects with it.
    if !haskey(inputs, :swe_umax)
        inputs[:swe_umax] = 0.0
    end
    # Keep the total volume ∫H dA exactly constant by removing the basin mean of
    # the continuity tendency at every RHS evaluation (a uniform detrainment that
    # balances e.g. a deep-water entrainment source). CPU, CG, lumped mass, no
    # AMR. See src/kernel/physics/shallow_water_volume.jl.
    if !haskey(inputs, :swe_conserve_volume)
        inputs[:swe_conserve_volume] = false
    end
    # Mass-conservation writer: <output_dir>/mass.csv, one line every
    # :mass_diagnostic_interval accepted steps (src/io/mass_diagnostic.jl);
    # follow it live with tools/plot_mass_live.py.
    if !haskey(inputs, :lmass_diagnostic)
        inputs[:lmass_diagnostic] = false
    end
    if !haskey(inputs, :mass_diagnostic_interval)
        inputs[:mass_diagnostic_interval] = 1
    end
    # Debugging aid for the non-conservative clip limiter. Events are
    # accumulated during stages and summarized after accepted timesteps.
    if !haskey(inputs, :swe_limiter_diagnostic)
        inputs[:swe_limiter_diagnostic] = false
    end
    if !haskey(inputs, :swe_limiter_diagnostic_interval)
        inputs[:swe_limiter_diagnostic_interval] = 1
    end
    # :lpositivity method: "repair" (node floors inside rhs!) or "conservative" (element limiter
    # run as the RK stage limiter, src/kernel/positivity/positivity_driver.jl).
    if(!haskey(inputs, :positivity_method))
        inputs[:positivity_method] = "repair"
    end
    inputs[:positivity_method] = lowercase(string(inputs[:positivity_method]))
    inputs[:positivity_method] in ("repair", "conservative") ||
        error(" # ERROR mod_inputs.jl: :positivity_method must be \"repair\" or \"conservative\"")
    if inputs[:lpositivity] == true && inputs[:positivity_method] == "conservative"
        inputs[:ode_solver] = positivity_conservative_alg(inputs[:ode_solver])
    end
    if(!haskey(inputs, :output_dir))
        inputs[:output_dir] = "none"
    end
    if(!haskey(inputs, :loutput_pert))
        inputs[:loutput_pert] = false
    end
    if(!haskey(inputs, :lwrite_initial))
        inputs[:lwrite_initial] = true
    end

    if (!haskey(inputs, :gmsh_filename_c))
        if haskey(inputs, :gmsh_filename)
            inputs[:gmsh_filename_c] = inputs[:gmsh_filename]
        else
            inputs[:gmsh_filename_c] = "none"
        end
    end
    
    #Grid entries:
    if(!haskey(inputs, :lread_gmsh) || inputs[:lread_gmsh] == false)
        
        mod_inputs_check(inputs, :nsd,  Int8(1), "-")
        mod_inputs_check(inputs, :nelx, "e")
        mod_inputs_check(inputs, :xmin, "e")
        mod_inputs_check(inputs, :xmax, "e")
        mod_inputs_check(inputs, :nely,  Int8(2), "-")
        mod_inputs_check(inputs, :ymin, Float64(-1.0), "-")
        mod_inputs_check(inputs, :ymax, Float64(+1.0), "-")
        mod_inputs_check(inputs, :nelz,  Int8(2), "-")
        mod_inputs_check(inputs, :zmin, Float64(-1.0), "-")
        mod_inputs_check(inputs, :zmax, Float64(+1.0), "-")
        
    else
        mod_inputs_check(inputs, :gmsh_filename, "e")
        mod_inputs_check(inputs, :gmsh_filename_c, "e")
        
        mod_inputs_check(inputs, :nsd,  Int8(3), "-")
        mod_inputs_check(inputs, :nelx,  Int8(2), "-")
        mod_inputs_check(inputs, :xmin, Float64(-1.0), "-")
        mod_inputs_check(inputs, :xmax, Float64(+1.0), "-")
        mod_inputs_check(inputs, :nely,  Int8(2), "-")
        mod_inputs_check(inputs, :ymin, Float64(-1.0), "-")
        mod_inputs_check(inputs, :ymax, Float64(+1.0), "-")
        mod_inputs_check(inputs, :nelz,  Int8(2), "-")
        mod_inputs_check(inputs, :zmin, Float64(-1.0), "-")
        mod_inputs_check(inputs, :zmax, Float64(+1.0), "-")

        s= string("jexpresso: Some undefined (but unnecessary) user inputs 
                                  MAY have been given some default values.
                                  User needs not to worry about them.")
        
        #@warn s
        
    end #lread_gmsh

    #
    # Grid-only runs and the spherical-shell (2D manifold in 3D) grid.
    #
    #   :lspherical_shell  solve on a CLOSED quadrilateral shell: the manifold
    #                      metrics, RHS and time loop replace the flat ones.
    #                      The GRID itself is read by the ordinary gmsh path in
    #                      mesh.jl, which detects a 2D manifold embedded in 3D
    #                      from the model and keeps z (see `lmanifold` there).
    #   :lgrid_only        build the grid, dump it to VTK, and STOP — no
    #                      initial condition, no time integration. This is the
    #                      switch a user flips while the equations for a new
    #                      geometry are still being written.
    #   :linit_only        one step further: build the grid AND the initial
    #                      condition, write both, and STOP before the time
    #                      integration. :lgrid_only wins if both are set.
    #
    if(!haskey(inputs, :lspherical_shell))
        inputs[:lspherical_shell] = false
    end
    if(!haskey(inputs, :lgrid_only))
        inputs[:lgrid_only] = false
    end
    if(!haskey(inputs, :linit_only))
        inputs[:linit_only] = false
    end
    if(!haskey(inputs, :lcheck_grid))
        inputs[:lcheck_grid] = true
    end
    if(!haskey(inputs, :lstop_on_bad_grid))
        inputs[:lstop_on_bad_grid] = true
    end
    # NOTE :lmerge_coincident_nodes / :node_merge_tol are gone with the bespoke
    # shell reader. A watertight gmsh grid carries one node per seam location
    # already, and the topology is built from the node ids in the file, so
    # there is nothing to merge. A grid that really does duplicate its seam
    # nodes is a broken grid: fix it in gmsh (share the curves between panels)
    # rather than stitching it back together at read time.
    if(!haskey(inputs, :lproject_to_sphere))
        inputs[:lproject_to_sphere] = true
    end
    #
    #   :cubed_sphere_map         move the shell's nodes onto a different
    #                             cube-face → sphere map after the grid is read.
    #                             Connectivity, panel decomposition and panel
    #                             boundaries are untouched — only where the
    #                             nodes sit inside each panel changes. See
    #                             src/kernel/mesh/cubed_sphere_maps.jl.
    #
    #     :none         (default) leave the grid exactly as the .msh has it.
    #     :gnomonic     equidistant central projection, Sadourny (1972).
    #                   (:equidistant is an accepted alias.)
    #     :equiangular  central projection with the face coordinate measured as
    #                   an angle, Ronchi, Iacono & Paolucci (1996). The most
    #                   HOMOGENEOUS of the three: largest minimum grid distance,
    #                   so the largest explicit time step.
    #     :conformal    Rančić, Purser & Mesinger (1996). ORTHOGONAL AND ISOTROPIC
    #                   everywhere, corner included — and REFUSED on any grid with
    #                   a node on a cube corner, which is every structured panel
    #                   grid, because its Jacobian is zero there. Three panels meet
    #                   at a corner and each opens 120°, so a map that keeps the
    #                   square's 90° can only do it by collapsing its derivative;
    #                   there is no regularisation of it a nodal scheme can use
    #                   (THE 120° CORNER in src/kernel/mesh/cubed_sphere_maps.jl
    #                   has the argument and the measurements). Use :equiangular.
    #                   (:conformal_exact is a deprecated alias.)
    #
    # The grid the remap starts FROM is MEASURED by detect_cubed_sphere_map, not
    # assumed, so there is deliberately no input for it: a "source map" switch is
    # a claim about the .msh that nothing can check, and getting it wrong silently
    # produces a grid that is neither map. (It used to be assumed gnomonic, and
    # that was wrong — gmsh spaces `Transfinite Line` points at equal ANGLE along
    # a `Circle` arc, so cubed_sphere.geo emits the EQUIANGULAR grid.)
    #
    if(!haskey(inputs, :cubed_sphere_map))
        inputs[:cubed_sphere_map] = :none
    end
    let _m = inputs[:cubed_sphere_map]
        (_m === :none || _m in CUBED_SPHERE_MAPS) ||
            error(string(" # ERROR mod_inputs.jl: :cubed_sphere_map => ", _m,
                         " is not recognised. Use :none or one of ", CUBED_SPHERE_MAPS, "."))
    end
    #
    #   :exact_geometry    2D ONLY (flat, or the spherical shell). Curve the
    #                      high-order nodes of the named boundaries onto the
    #                      exact shape the .geo defined, instead of leaving them
    #                      on the straight-sided chords gmsh wrote. See
    #                      src/kernel/mesh/exact_geometry.jl for the
    #                      construction (isoparametric boundary + Gordon-Hall
    #                      blend) and why it is the one Kopriva (2006) sanctions.
    #
    #                      Absent (the default) nothing is curved and every case
    #                      behaves exactly as before. Otherwise it is a Dict
    #                      from gmsh `Physical Curve` name to shape:
    #
    #                        Dict("circle_boundary" => :circle)
    #                                centre and radius FITTED from the boundary
    #                                vertices the mesh file already carries, and
    #                                refused if they do not lie on a circle.
    #
    #                        Dict("circle_boundary" => (:circle, 1.0, 0.0, 0.2))
    #                                centre and radius stated outright.
    #
    #                      On a spherical-shell grid the shape is a parallel of
    #                      latitude instead. (A great circle — a meridian, the
    #                      equator — needs no entry: the radial projection onto
    #                      the sphere already makes it exact.)
    #
    #                        Dict("north" => :latitude)
    #                                latitude FITTED from the boundary vertices,
    #                                and refused if they are not on one parallel.
    #
    #                        Dict("north" => (:latitude, 65.0))
    #                                latitude (degrees north) stated outright.
    #
    #                      The grid must still resolve the curvature: an element
    #                      thinner than the sagitta of its own boundary arc folds,
    #                      and exact_geometry.jl stops the run rather than hand a
    #                      negative Jacobian to the metrics.
    #
    if haskey(inputs, :exact_geometry)
        _eg = inputs[:exact_geometry]
        _eg isa AbstractDict ||
            error(string(" # ERROR mod_inputs.jl: :exact_geometry must be a Dict of ",
                         "\"boundary tag\" => shape, got ", typeof(_eg), "."))
        for (_tag, _sh) in _eg
            _ok = _sh === :circle || _sh === :latitude ||
                  (_sh isa Tuple && length(_sh) == 4 && _sh[1] === :circle &&
                   all(v -> v isa Real, _sh[2:4]) && _sh[4] > 0) ||
                  (_sh isa Tuple && length(_sh) == 2 && _sh[1] === :latitude &&
                   _sh[2] isa Real && abs(_sh[2]) < 90)
            _ok || error(string(" # ERROR mod_inputs.jl: :exact_geometry[\"", _tag,
                                "\"] => ", _sh, " is not a shape I know. On a flat grid ",
                                "use :circle (fitted) or (:circle, xc, yc, r) with r > 0; ",
                                "on a spherical shell :latitude (fitted) or (:latitude, φ0) ",
                                "with -90 < φ0 < 90."))
        end
    end
    #
    #   :sphere_metrics    the 2D-manifold metric terms of build_sphere_metrics.
    #                      Kopriva's curl-invariant form (J. Sci. Comput. 26(3),
    #                      301, 2006, Eq. 15; Sec. 3.2.3 of Kelly, Alves,
    #                      Eckermann et al., JCP 552, 2026, 114683) DEGENERATES
    #                      on a surface: it fixes the in-surface metric terms
    #                      only up to the direction v in which the surface is
    #                      extended off itself, and both choices below are
    #                      curl-invariant. See the header of sphere_metrics.jl.
    #
    #     :cross_product   (default) v = n̂, the discrete surface normal — which
    #                      is what the textbook cross-product formulas give.
    #                      Uniquely, its strong-form divergence annihilates a
    #                      rigid rotation exactly.
    #     :radial          v = x̂, the exact radial. ∇ₛ is then tangent to the
    #                      TRUE sphere rather than to the interpolant of it, at
    #                      the cost of the rigid-rotation property.
    #                      (:curl_invariant is an accepted alias.)
    #
    if(!haskey(inputs, :sphere_metrics))
        inputs[:sphere_metrics] = :cross_product
    end


    if (!haskey(inputs, :lwarmup))
        inputs[:lwarmup] = false
    else
        if !haskey(inputs, :gmsh_filename_c)
            if haskey(inputs, :gmsh_filename)
                inputs[:gmsh_filename_c] = inputs[:gmsh_filename]
            else
                inputs[:gmsh_filename_c] = "none"
            end
        end
    end
    
    #
    # Some physical constants and parameters:
    #
    if(!haskey(inputs, :μ))
        inputs[:μ] = (Float64(0.0)) #default kinematic viscosity
    end

#if(!haskey(inputs, :ivisc_equations))
#        inputs[:ivisc_equations] = [1]
#    end

    #
    # DSGS
    #
    if(!haskey(inputs, :C1))
        inputs[:C1] = 0.0
    end
    if(!haskey(inputs, :C2))
        inputs[:C2] = 0.0
    end
    # :Pr is the ARTIFICIAL Prandtl number of the DynSGS Euler kernels
    # (Nazarov & Hoffman 2013, Marras et al. 2015: κ = Pr/(γ-1)·μ on the
    # energy/θ slot), read only there (rhs.jl, compute_dsgs_viscosity!(::DSGS,
    # ::NSD_2D)). Its default is the references' P ≈ 0.1, the value every
    # DSGS deck of the repository sets; the turbulent Prandtl number of the
    # Smagorinsky/Vreman models is PhysConst.Pr_t, not this key. (Before
    # September 2026 the default was 0.7: a deck that switched
    # :visc_model to DSGS() without setting :Pr got a θ diffusivity 7×
    # the references' — 3.5·ν with :μ[4] = 2 — and blew up at the first
    # step, CompEuler/thetaTracers.)
    if(!haskey(inputs, :Pr))
        inputs[:Pr] = 0.1
    end

    #
    # Marras-Nazarov DynSGS (visc_model = DSGS_MHD()) parameters, named as
    # in Dao & Nazarov (2022):
    #   :dsgs_C1    C_1,   coefficient of the residual viscosity C_1·Δ²·‖R‖/‖q−⟨q⟩‖
    #               (their eq. 4.10, typical range [0.1, 1], paper 1)
    #   :dsgs_Cmax  C_max, coefficient of the first-order viscosity C_max·Δ·(|v|+c_f)
    #               (their §4.2, typical range [0.15, 0.5], paper 0.5)
    #   :dsgs_gamma ratio of specific heats used by the MHD EOS and the fast
    #               magnetosonic speed (5/3 for the monatomic plasma cases;
    #               deliberately NOT PhysConst.γ, which is air's 1.4)
    #   :dsgs_Prt   turbulent Prandtl number for the energy slot
    #
    for (old, new) in ((:dsgs_CR, :dsgs_C1), (:dsgs_C2, :dsgs_Cmax), (:dsgs_C0, :dsgs_Cmin))
        if haskey(inputs, old)
            error(" user_inputs.jl: $(old) has been renamed $(new) (C_1, the residual coefficient of the DynSGS-MHD paper, eq. 14, " *
                  "Dao & Nazarov's C_R; C_max, theirs; C_min, the background floor).")
        end
    end
    if(!haskey(inputs, :dsgs_C1))
        inputs[:dsgs_C1] = 1.0
    end
    if(!haskey(inputs, :dsgs_Cmax))
        inputs[:dsgs_Cmax] = 0.5
    end
    if(!haskey(inputs, :dsgs_gamma))
        inputs[:dsgs_gamma] = 5.0/3.0
    end
    if(!haskey(inputs, :dsgs_Prt))
        inputs[:dsgs_Prt] = 0.7
    end
    # Scope of the DynSGS normalising scales ⟨q⟩ and ‖q−⟨q⟩‖.
    #
    #   true (default)  : the domain norms of Marras eq. (9) / Nazarov &
    #                     Hoffman eq. (3.5). Costs 2-3 MPI Allreduce of a few
    #                     doubles per RHS call — 10-15 per step under a
    #                     five-stage RK, and negligible beside the RHS.
    #   false           : rank-local. No communication, but the solution then
    #                     depends on the partition (see below).
    #
    # These two quantities set the SCALE the element residual is measured
    # against, and it was long assumed here that a partition of a connected
    # domain resolves that scale as well as the whole domain does — that
    # "rank" was free and changed the solution only at round-off. IT IS NOT.
    # A rank that holds none of the interesting flow measures a spread that
    # is only its own quiet background, normalizes by that, and applies a
    # different viscosity to the same solution than its neighbour does.
    # Measured on problems/MHD/smoothVortex (nop 6, 32² elements, ck54,
    # Δt = 3.3333e-4, t = 1, absolute velocity L¹):
    #
    #     1-2 ranks     3.935e-07
    #     4, 8 ranks    7.155e-06      identical to each other, 18x worse
    #
    # — an error floor no mesh refinement can go below, and on a 2D field it
    # draws the partition into the coefficient as banding at the rank
    # boundaries (seen on orszagTangBormanis2024 at 120² elements over 128
    # ranks). The saturation is the shape of it: ranks holding the structure
    # normalize by the structure, ranks holding nothing normalize by their
    # floor, and adding more ranks only changes how many of each.
    #
    # ONE user-facing key sets that scope, :dsgs_norms:
    #   "domain"  (default) the whole domain — the papers' definition; under
    #             MPI the mean and spread are Allreduce'd across the ranks
    #             (2-3 collectives of a few doubles per RHS call, which is
    #             nothing next to the RHS itself). The solution is then the
    #             same however the domain is cut.
    #   "rank"    this rank's part of the domain only: no reductions, but the
    #             solution then depends on the partition — as above. Identical
    #             to "domain" on one rank. Use it only where the subdomains
    #             are known to be statistically alike.
    #   "element" the element itself (DSGS_MHD only; :dsgs_local_rel floors
    #             the element spread) — strongly stratified atmospheres
    # This is the only key: params_setup.jl turns it into the two typed
    # Bools (params.dsgs_global_norms, params.dsgs_local_norms) the RHS
    # call sites hand the kernels. The former deck keys :ldsgs_global_norms
    # and :dsgs_local_norms are rejected.
    if haskey(inputs, :ldsgs_global_norms) || haskey(inputs, :dsgs_local_norms)
        error(" user_inputs.jl: :ldsgs_global_norms and :dsgs_local_norms have been replaced by the single key :dsgs_norms => \"rank\" | \"domain\" | \"element\".")
    end
    if(!haskey(inputs, :dsgs_norms))
        inputs[:dsgs_norms] = "domain"
    end
    dsgs_norms = lowercase(string(inputs[:dsgs_norms]))
    if !(dsgs_norms in ("domain", "rank", "element"))
        error(" user_inputs.jl: :dsgs_norms must be \"domain\", \"rank\" or \"element\" (got $(inputs[:dsgs_norms])).")
    end
    inputs[:dsgs_norms] = dsgs_norms

    # DSGS_MHD variants for strongly stratified atmospheres (see
    # compute_dsgs_viscosity!(::DSGS_MHD) in kernel/physics/SGS.jl and
    # problems/MHD/fluxEmergenceSon2025). Both default to the original model.
    #   :dsgs_norms => "element" (above) normalizes each element's residual
    #                      by the spread of the variable over that element
    #                      instead of over the domain (otherwise the dense
    #                      layers hide the corona from the sensor)
    #   :dsgs_nodal_rho    dynamic coefficient ρ·μ with the density of the
    #                      quadrature point instead of the element mean
    #                      (otherwise the light side of a stratified element
    #                      gets (ρ̄/ρ)·μ and breaks the viscous CFL)
    #   :dsgs_local_rel    with :dsgs_norms => "element", the floor of the element
    #                      spread as a fraction of the element's natural
    #                      scales (ρ, ρc, ρc², √ρ c); 1 = the residual is
    #                      measured against the local physical rate ρc/τ
    if(!haskey(inputs, :dsgs_local_rel))
        inputs[:dsgs_local_rel] = 1.0
    end
    #   :dsgs_fast_floors  DSGS_MHD (1D, 2D, 3D): the floors ρc, ρc², √ρ c of the normalization (domain and
    #                      element) use the fast-speed bound √((γp + |B|²)/ρ) in place of the sound
    #                      speed c; for low-β plasma, where c ≪ c_f
    if(!haskey(inputs, :dsgs_fast_floors))
        inputs[:dsgs_fast_floors] = false
    end
    #   :dsgs_thermal_residual  DSGS_MHD 2D, 3D: add the residual of ρe = E − ½|m|²/ρ − ½|B|² − ½ψ² (chain rule on the
    #                      conserved residuals) over max(its element spread, local_rel·γp̄), per element for any :dsgs_norms
    if(!haskey(inputs, :dsgs_thermal_residual))
        inputs[:dsgs_thermal_residual] = false
    end
    #   DSGS_MHD in 3D (compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D)): element form and conserved
    #                      form only (:dsgs_conserved => true), domain or element norms.
    #   :mhd_dissipation   optional function (x, y, z) -> (ν, η) in 3D, (x, y) -> (ν, η) in 2D (y the
    #                      vertical coordinate of the 2D cases): explicit kinematic viscosity and
    #                      magnetic diffusivity of a visco-resistive MHD case (physics, not
    #                      stabilization), added per element (at its centroid) to the DynSGS coefficient
    #                      of the momentum and B slots (problems/MHD/fluxEmergenceLeake2014, -2022,
    #                      -2022_2D, -2010). Element form only (not :ldsgs_nodal); in 2D with :dsgs_conserved
    #                      the kinematic ν is added as is, otherwise as the dynamic ρ̄ν. Unset: none.
    #   :mhd_anomalous_eta optional (η₀, j_crit), DSGS_MHD 2D: current-dependent diffusivity
    #                      η₀ max(0, |∇×B|/j_crit − 1) per element (largest nodal |j|), added to the B
    #                      slots on top of :mhd_dissipation (problems/MHD/fluxEmergenceLeake2010).
    #                      Element form only. Unset: none.
    #   :dsgs_curl_resistivity  DSGS_MHD 2D, element form: diffuse the in-plane field with the curl form
    #                      ∂ₜB = −∇ₕ×(η j_z ẑ) (strong form, nodal η j_z summed over the ranks) instead of
    #                      the component Laplacian, so that the DynSGS (and :mhd_dissipation) resistivity
    #                      keeps the discrete divergence of B (SGS.jl, _dsgs_curl_resistive_2d!).
    #                      Default false.
    #   :dsgs_induction_sensor  DSGS_MHD 2D and 3D, element form: the coefficient of the B slots (the DynSGS
    #                      resistivity) from the residuals of the induction equation alone; the other
    #                      slots keep the max over all equations. For low-β plasmas, where one
    #                      coefficient makes the field as resistive as an acoustic front makes the gas
    #                      viscous (SGS.jl, linduction; problems/MHD/fluxEmergenceLeake2010). Default false.
    #   :dsgs_stages       DSGS_MHD 2D: the Runge-Kutta stages at which the DynSGS block is evaluated,
    #                      a list of stage numbers that starts with 1, e.g. (1, 5) (rhs.jl, _visc_lag).
    #                      The sensor and the coefficient are computed at the first stage of the step
    #                      only; the operators are applied at the listed stages with that coefficient;
    #                      at the other stages the right-hand side of the last listed stage is held
    #                      (the work term of the :dsgs_thermal_energy slot is still taken at each). The
    #                      block is two thirds of a DynSGS-MHD stage. The deck must then halve :dsgs_C1
    #                      with the "legacy" sensor (it reads twice its stage mean at the first stage)
    #                      and keep :dsgs_stab_cap below the stable viscous number of the list, with
    #                      CarpenterKennedy2N54 on degree-4 elements: 0.6 for (1, 5), 0.18 for (1,)
    #                      (0.42 with every stage). CPU, time loop without AMR. Default: every stage.
    #   :dsgs_velocity_viscosity  DSGS_MHD 2D, with :dsgs_conserved, :dsgs_ref_weight and
    #                      :dsgs_thermal_energy: the momentum slots get a viscous stress on the VELOCITY
    #                      gradient, ∇·(ρ_e s_min μ ∇v), plus the momentum of the mass the DynSGS diffuses,
    #                      ∇·(v F_ρ), instead of the diffusion of ρv/ρ_e (SGS.jl,
    #                      _dsgs_velocity_viscosity_2d!; Guermond & Popov 2014). The two are the same only
    #                      where mass and momentum diffuse with one coefficient; with :μ[1] < 1, or an
    #                      explicit ν, the diffusion of ρv/ρ_e takes momentum out of dense plasma moving
    #                      through thin plasma (problems/MHD/fluxEmergenceLeake2010). Default false.
    #   :dsgs_velocity_weight  with :dsgs_velocity_viscosity: the density the stress weighs a node with.
    #                      "smin" (default): ρ_e s_min, the smallest ρ/ρ_e of the element for all its nodes.
    #                      "node": ρ_e min(s, h s_min), each node's own density up to
    #                      h = (μ_stab − μ_ρ)/(μ − μ_ρ) times the lightest, μ_stab the stability limit of
    #                      :dsgs_stab_cap (which it needs): one drained node no longer takes the stress
    #                      of its elements down with it (SGS.jl, _dsgs_scap).
    #   :dsgs_stab_cap     DSGS_MHD 2D and 3D, element form: the coefficient never above stab·Δx²/Δt, Δx the
    #                      smallest LGL gap of the element (0, the default: no cap). The first-order
    #                      cap C_max Δ (|v| + c_f) follows the fast speed, and an explicit step
    #                      integrates a diffusivity only up to a viscous number μ Δt/Δx² of ~0.4
    #                      (CarpenterKennedy2N54, degree 4, 2D): where the fast speed has more than
    #                      doubled since Δt was chosen the capped coefficient alone makes the run
    #                      unstable, from a fast CFL number of ~0.6. 0.2 keeps it stable to ~1.4
    #                      (SGS.jl; problems/MHD/fluxEmergenceLeake2010). With :dsgs_conserved the cap
    #                      also holds after the :μ multipliers, so that one above 1 cannot pass it (in 3D,
    #                      where only the conserved form exists, always; the explicit ν, η of
    #                      :mhd_dissipation are added after it in both).
    #                      DSGS_SW on the spherical shell (sphere_dsgs.jl): Δx is the element's viscous
    #                      length instead, read off its own viscous operator (the smallest gap on a
    #                      square element, shorter on a sheared one), and the default is 0.15.
    #   :dsgs_eta_flow_cap  DSGS_MHD 2D, element form: the coefficient of the B slots capped at
    #                      C_max Δ ‖v‖∞,e (the flow speed: the first-order diffusivity of a field carried
    #                      by v) instead of C_max Δ (‖v‖ + c_f)∞,e, which at a coronal current sheet is a
    #                      Lundquist number of a few hundred (SGS.jl, lflowcap). Default false.
    #   :dsgs_thermal_energy  DSGS_MHD 2D and 3D, conserved element form, no split energy flux (in 3D
    #                      also :dsgs_ref_weight, which the heat it adds assumes): the E slot
    #                      diffuses the thermal energy departure (the case's user_primitives! puts
    #                      δ(p/(γ−1)) in slot 4 when SGS.jl's dsgs_thermal_energy[] is set) and gets the
    #                      work of the other slots' DynSGS terms and the heat they dissipate, so that the
    #                      DynSGS changes p only by diffusing the internal energy and by heating
    #                      (SGS.jl, _dsgs_energy_consistent_2d!, _3d!; problems/MHD/fluxEmergenceLeake2010,
    #                      fluxEmergenceLeake2022 with LK22_DSGS=lk10). Default false.
    #   :dsgs_heating      with :dsgs_thermal_energy: what becomes of the heat the DynSGS dissipates
    #                      (SGS.jl, dsgs_heat_factor, dsgs_heat_shock). A number: the fraction that goes
    #                      into the internal energy (default 1, energy conserving; 0 loses it).
    #                      "shock": the explicit ν, η (:mhd_dissipation, :mhd_anomalous_eta) heat in
    #                      full, the DynSGS viscosity only where the flow is compressed, ρ μ (∇·v)₋²,
    #                      and the DynSGS resistivity not at all (a scalar shock viscosity).
    #                      "viscous": all the viscous dissipation (DynSGS and ν) and the explicit η
    #                      heat, the DynSGS resistivity not at all: Lare's default tensor shock
    #                      viscosity, which acts in every cell and heats in shear too.
    if(!haskey(inputs, :dsgs_nodal_rho))
        inputs[:dsgs_nodal_rho] = false
    end
    #   :dsgs_conserved    one kinematic coefficient on every slot and no
    #                      τ·u term: with a user_primitives! that returns the
    #                      conserved variables, a Laplacian on (ρ, ρv, E, B, ψ)
    #                      — contacts diffuse consistently, p stays positive
    if(!haskey(inputs, :dsgs_conserved))
        inputs[:dsgs_conserved] = false
    end
    #   :dsgs_Cmin         C_min, background floor C_min·Δ·(|v|+c_f) on the
    #                      coefficient (a fraction of the C_max first-order
    #                      viscosity; not in Dao & Nazarov) for the
    #                      node-to-node modes the residual cannot sense
    if(!haskey(inputs, :dsgs_Cmin))
        inputs[:dsgs_Cmin] = 0.0
    end
    #   :dsgs_ref_weight   with :dsgs_conserved, slots 1-5 diffuse the
    #                      relative departure (q − q_e)/w with coefficient
    #                      μ·w, w = the weight user_primitives! stores in
    #                      uprimitive[neqs+1] (fluxEmergenceSon2025DSGS: ρ_e)
    if(!haskey(inputs, :dsgs_ref_weight))
        inputs[:dsgs_ref_weight] = false
    end
    #   :ldsgs_nodal       DynSGS coefficient per NODE (Dao & Nazarov 2022:
    #                      ν at every node from the element residuals, a
    #                      continuous field) instead of the default per
    #                      ELEMENT (one ν per element, Marras's form). true
    #                      implies the element form off. 1D and 2D kernels
    #                      (DSGS and DSGS_MHD); the 3D DSGS kernel is
    #                      element-form only.
    #   :dsgs_Cl           its local-jump normalization constant C_l (their eq.
    #                      4.7; 0 = classical global spread, the paper uses 0.4)
    if(!haskey(inputs, :ldsgs_nodal))
        inputs[:ldsgs_nodal] = false
    end
    if(!haskey(inputs, :dsgs_Cl))
        inputs[:dsgs_Cl] = 0.0
    end
    #   :dsgs_freeze_stage  compute the coefficient ONCE PER TIME STEP, at the
    #                      stage that sits on tⁿ, and hold it for the rest of
    #                      the step instead of computing it at every stage.
    #                      Default: true with the "residual" sensor for
    #                      DSGS_MHD and for the CompEuler DSGS, false
    #                      otherwise (ShallowWater DSGS, DSGS_SW); the
    #                      "legacy" sensor ignores it (set below, after
    #                      :dsgs_sensor).
    #
    #                      ν = C_1 h² R̃, and R̃ is a three-point time
    #                      difference across the stages. At an intermediate
    #                      stage one of those three values is an RK internal
    #                      stage, whose own error is O(Δt) — explicit RK
    #                      schemes have low stage order — so R̃ never falls
    #                      below O(Δt) however smooth and however well
    #                      resolved the solution is. ν then stalls at
    #                      C_1 h²·O(Δt), the RV solution departs from the
    #                      Galerkin one by O(h²), and the measured order of a
    #                      smooth accuracy test is capped at 2 as soon as the
    #                      spatial error drops under it — measured on the
    #                      smooth vortex, where P6 and P7 bend to p = 2.4 and
    #                      2.1 at 50k-200k DOFs while their Galerkin curves
    #                      hold 5.7 and 9.8.
    #
    #                      At tⁿ the three values are step-level states, R̃ is
    #                      the BDF2 truncation error O(Δt²), and the floor
    #                      drops by a factor Δt. It also removes the stage
    #                      cost of the sensor. Measured on the MHD Alfvén
    #                      wave (problems/MHD/alfvenWaveBabbarRanocha2026),
    #                      N = 4, 16² -> 32²: order 3.2 per stage, 4.8 frozen,
    #                      the same as Vern9 per stage.
    #
    #                      The "legacy" sensor must not be frozen: its BDF2 on
    #                      (q_stage, qⁿ, qⁿ⁻¹) reads -½∂ₜq at τ = 0, which is
    #                      the very stage the freeze keeps (the Alfvén wave,
    #                      N = 4 on 16²: error 3.5e-3 per stage, 6.7e-3 frozen).
    #   :dsgs_cutoff       smoothness cutoff on the NORMALIZED residual:
    #                      ratio -> max(0, ratio - cutoff), so nu is exactly
    #                      zero below it, continuous across it, and unchanged
    #                      above it (default 0: no cutoff).
    #
    #                      On a smooth, resolved solution the sensor does not
    #                      read zero. The residual is element-local, and where
    #                      the flow is flat the element's own weak RHS is
    #                      dominated by the inter-element jump of a grid-scale
    #                      residue that assembly cancels — measured on the
    #                      smooth vortex at P6/32^2: far from the vortex the
    #                      element term is 2.2e-6 against an assembled rate of
    #                      1.2e-7, eighteen times larger, and BOTH halve when
    #                      dt halves. nu therefore carries a floor
    #                      proportional to dt, which caps the measured order of
    #                      a smooth accuracy test at 2 (fixed dt) or 3 (dt ~ h)
    #                      while the Galerkin solution keeps design order.
    #
    #                      Normalized ratios measured there: 1.6e-6 in the far
    #                      field, 1.9e-5 in the vortex core. At a shock the
    #                      ratio is O(10^2), so a cutoff of 1e-3 removes the
    #                      floor and changes a shock's coefficient in the sixth
    #                      digit. Validate on brioWu1d and orszagTang before
    #                      using it on a case with discontinuities.
    if(!haskey(inputs, :dsgs_cutoff))
        inputs[:dsgs_cutoff] = 0.0
    end
    #   :dsgs_hold_steps   steps the coefficient is held at zero at the START
    #                      of a run (default 2, the minimum the BDF2 history
    #                      needs and the behaviour this code has always had).
    #
    #                      A probe beyond that. On the smooth vortex a cutoff
    #                      removes every bit of nu that survives to the final
    #                      time and STILL leaves most of the excess over
    #                      Galerkin, so the dose is given early — while the
    #                      sensor's normalized score is above any usable
    #                      threshold even though the initial condition is
    #                      smooth and fully resolved.
    #
    #                      0 TURNS THE HOLD OFF, and a shock case with an
    #                      impulsive start needs that. The hold exists because
    #                      the sensor read a SMOOTH, fully resolved initial
    #                      condition as unresolved everywhere and pinned nu at
    #                      its cap on step one. Where the initial condition is
    #                      genuinely violent — CompEuler/ffs_step starts a
    #                      Mach-3 stream against a forward-facing step, with
    #                      the whole transient at the step face and the convex
    #                      corner — those first steps are the ones that most
    #                      need the viscosity, and integrating them at nu = 0
    #                      plants an oscillation at the corner that the rest of
    #                      the run carries. ffs_step is reported to run to
    #                      t = 8e-3 on sm/newmaster, which predates the hold
    #                      and so never holds; on this branch, with the hold
    #                      on, it dies at t = 1.46e-3 in exactly that corner.
    #                      That pair also differs in Dt (1.0e-7 there, 1.25e-7
    #                      here), so the hold is the leading suspect, not a
    #                      one-variable measurement.
    if(!haskey(inputs, :dsgs_hold_steps))
        inputs[:dsgs_hold_steps] = 2
    end
    #   :dsgs_bdf_order    order k of the backward difference the "residual"
    #                      sensor takes ∂ₜq with (default 2, BDF2: the sensor
    #                      as it has always been, bit for bit). 1 to 6.
    #
    #                      At the stage that sits on tⁿ the residual is
    #                      BDF-k(qⁿ, …, qⁿ⁻ᵏ) − M_e⁻¹R_e(qⁿ), and on a smooth,
    #                      resolved solution what is left of it is the
    #                      truncation error of that difference,
    #                      −Δtᵏ/(k+1)·∂ₜᵏ⁺¹q, which no mesh refinement removes:
    #                      ν ∝ Δ²Δtᵏ, i.e. ∝ h^(k+2) at a fixed Courant
    #                      number. With BDF2 that is the h⁴ floor that caps
    #                      DynSGS near order 4 from N = 5 on
    #                      (problems/MHD/setup_notes/dsgsCutoff.pdf, §3);
    #                      k = 4 or 5 moves it to h⁶ or h⁷ (with an explicit
    #                      integrator of order p the residual also carries the
    #                      integrator's own defect, O(Δtᵖ): p = 4 for
    #                      CarpenterKennedy2N54).
    #
    #                      The difference only estimates a derivative — the
    #                      integrator is untouched — so the zero-stability
    #                      limit of BDF as a time integrator (k ≤ 6) is not a
    #                      constraint here; the cap at 6 only bounds the
    #                      round-off its growing weights amplify. The history
    #                      needs k steps, so the startup hold is at least k
    #                      (:dsgs_hold_steps). The "legacy" sensor always takes
    #                      its BDF2.
    #
    #                      Measured on both smooth vortices (their READMEs):
    #                      the floor is not what makes DynSGS exceed Galerkin
    #                      there (BDF4/5 change the error in its fifth digit
    #                      from 16² on, and halving Δt moves the excess by
    #                      under 6 %), and where the sensor is active a higher
    #                      k costs accuracy: the residual reads back the
    #                      viscous tendency of its own step-frozen coefficient,
    #                      and BDF-k amplifies a step-to-step swing of it by
    #                      Σⱼ 2^(j−1)/j (2 for BDF2, 5.3 for BDF4, 8.5 for
    #                      BDF5) — up to 4× the error of BDF2 on 8²–16².
    if(!haskey(inputs, :dsgs_bdf_order))
        inputs[:dsgs_bdf_order] = 2
    end
    let k = inputs[:dsgs_bdf_order]
        (k isa Integer && 1 <= k <= 6) ||
            error(" user_inputs.jl: :dsgs_bdf_order must be an integer from 1 to 6 (got $(k)).")
    end
    #   :dsgs_nazarov_energy  heat conduction of the energy slot is Dao &
    #                      Nazarov's κ = ρν/Pr (JSC 2022, §4.4) instead of
    #                      the Fourier-law c_p ρν/Pr: ρν/Pr_t on ∇T in the
    #                      physical form; in the conserved form the energy
    #                      flux is split: ν on the non-thermal part of E,
    #                      max(γ(γ−1)/Pr_t·ν_res, ν_floor) on p/(γ−1)
    #                      (kernel/physics/SGS.jl, dsgs_split_energy;
    #                      :dsgs_conserved_prandtl = alias)
    if(!haskey(inputs, :dsgs_nazarov_energy))
        inputs[:dsgs_nazarov_energy] = get(inputs, :dsgs_conserved_prandtl, false)
    end
    if(!haskey(inputs, :dsgs_conserved_prandtl))
        inputs[:dsgs_conserved_prandtl] = false
    end
    #   :dsgs_swe_g, :dsgs_swe_hmin   DSGS_SW (2D shallow water): the gravity of
    #                      the wave speed |v| + √(gH) and the depth below which
    #                      the velocity Hu/H is desingularized (keep them equal
    #                      to the case's g and wet/dry threshold)
    if(!haskey(inputs, :dsgs_swe_g))
        inputs[:dsgs_swe_g] = 9.81
    end
    if(!haskey(inputs, :dsgs_swe_hmin))
        inputs[:dsgs_swe_hmin] = 1.0e-3
    end
    #   :dsgs_sensor       "residual" (default): the element-wise strong
    #                      residual with the stage-consistent time stencil
    #                      (rhs.jl, _dsgs_residual_rhs!, _dsgs_stencil;
    #                      DSGS.md §1.2, §4.4). "legacy": the sensor of every
    #                      DynSGS run before Sep 2026 — the assembled RHS
    #                      against a fixed BDF2 of the stage state, which
    #                      amounts to a |∂ₜq| gradient sensor — kept for the
    #                      cases validated with it (their decks set it).
    if(!haskey(inputs, :dsgs_sensor))
        inputs[:dsgs_sensor] = "residual"
    end
    #   :dsgs_reference    with the "residual" sensor and TOTAL variables:
    #                      subtract the element RHS of the reference state qe
    #                      (evaluated once) so that the residual is that of the
    #                      departure from it — for a hydrostatic atmosphere
    #                      advanced in total variables (CompEuler theta cases),
    #                      whose full-flux residual at rest is the
    #                      interpolation error of the balance. Off by default:
    #                      a shock tube's qe is its initial jump.
    if(!haskey(inputs, :dsgs_reference))
        inputs[:dsgs_reference] = false
    end
    #   :lwell_balanced    TOTAL variables, CG: evaluate the inviscid element
    #                      RHS of the reference state qe (fluxes and sources)
    #                      once and subtract it at every stage, so that qe is an
    #                      exact discrete steady state (rhs.jl,
    #                      _well_balanced_reference!). For equilibria the
    #                      discrete operator balances only to the interpolation
    #                      error: a strongly stratified atmosphere, a low-β
    #                      potential field (problems/MHD/fluxEmergenceLeake2014).
    #                      Supersedes :dsgs_reference, which it implies.
    if(!haskey(inputs, :lwell_balanced))
        inputs[:lwell_balanced] = false
    end
    #   :mhd_internal_energy  "off" | "lowbeta" | "all". 2D MHD, CG, TOTAL variables, the
    #                      nine slots (ρ, ρu, ρv, ρE, ρw, Bx, By, Bz, ψ): the inviscid
    #                      energy slot as the chain rule of the other slots plus the
    #                      internal energy's own equation, ∂ₜe + ∇·(e u) + p∇·u = S_e, so
    #                      that the pressure no longer is the remainder of two large
    #                      energies (rhs.jl, _mhd_internal_energy_2d!). "lowbeta" where
    #                      the internal energy is a small share of the total
    #                      (:mhd_internal_energy_fraction), "all" everywhere.
    #   :mhd_internal_energy_fraction  (r_on, r_off): the form is on where e/E <= r_on
    #                      and off where e/E >= r_off, log-linear in between [(1e-3, 1e-2)]
    if(!haskey(inputs, :mhd_internal_energy))
        inputs[:mhd_internal_energy] = "off"
    end
    inputs[:mhd_internal_energy] = lowercase(string(inputs[:mhd_internal_energy]))
    if !(inputs[:mhd_internal_energy] in ("off", "lowbeta", "all"))
        error(" user_inputs.jl: :mhd_internal_energy must be \"off\", \"lowbeta\" or \"all\" (got $(inputs[:mhd_internal_energy])).")
    end
    if(!haskey(inputs, :mhd_internal_energy_fraction))
        inputs[:mhd_internal_energy_fraction] = (1.0e-3, 1.0e-2)
    end
    #   :dsgs_rho_sensor   DSGS_MHD 2D, element form: nothing (default), or (a₀, a₁, C). The mass slot of an
    #                      element whose density has a node-to-node part — the highest Legendre mode of
    #                      log₁₀(ρ/ρ_e) (log₁₀ ρ without :dsgs_ref_weight) along any of its lines, a [dex] —
    #                      gets at least C Δ ‖(u, v)‖∞, the first-order diffusivity of a field carried by
    #                      the flow, ramped from a = a₀ to a₁ and held to the limit of :dsgs_stab_cap: for
    #                      the contacts that the residual sensor does not see and :μ[1] < 1 leaves
    #                      under-damped (SGS.jl, _dsgs_logrho_mode; problems/MHD/fluxEmergenceLeake2010).
    if haskey(inputs, :dsgs_rho_sensor) && inputs[:dsgs_rho_sensor] !== nothing
        r = inputs[:dsgs_rho_sensor]
        (r isa Tuple && length(r) == 3 && all(x -> x isa Real, r) && 0 <= r[1] < r[2] && r[3] >= 0) ||
            error(" user_inputs.jl: :dsgs_rho_sensor must be nothing or (a0, a1, C) with 0 <= a0 < a1 and C >= 0 (got $(r)).")
        inputs[:dsgs_rho_sensor] = (Float64(r[1]), Float64(r[2]), Float64(r[3]))
    else
        inputs[:dsgs_rho_sensor] = nothing
    end
    if(!haskey(inputs, :dsgs_velocity_weight))
        inputs[:dsgs_velocity_weight] = "smin"
    end
    inputs[:dsgs_velocity_weight] = lowercase(string(inputs[:dsgs_velocity_weight]))
    if !(inputs[:dsgs_velocity_weight] in ("smin", "node"))
        error(" user_inputs.jl: :dsgs_velocity_weight must be \"smin\" or \"node\" (got $(inputs[:dsgs_velocity_weight])).")
    end
    if haskey(inputs, :dsgs_legacy_stencil)
        error(" user_inputs.jl: :dsgs_legacy_stencil has been replaced by :dsgs_sensor => \"legacy\" | \"residual\".")
    end
    inputs[:dsgs_sensor] = lowercase(string(inputs[:dsgs_sensor]))
    if !(inputs[:dsgs_sensor] in ("residual", "legacy"))
        error(" user_inputs.jl: :dsgs_sensor must be \"residual\" or \"legacy\" (got $(inputs[:dsgs_sensor])).")
    end
    # :dsgs_freeze_stage (documented above): on by default with the residual
    # sensor for the MHD model and the CompEuler DSGS (the equation set
    # tells the CompEuler DSGS() from the ShallowWater one); never with the
    # legacy sensor.
    if !haskey(inputs, :dsgs_freeze_stage)
        vm = get(inputs, :visc_model, nothing)
        inputs[:dsgs_freeze_stage] = inputs[:dsgs_sensor] == "residual" &&
            (vm isa DSGS_MHD ||
             (vm isa DSGS && string(get(inputs, :_parsed_equations, "")) == "CompEuler"))
    elseif inputs[:dsgs_freeze_stage] == true && inputs[:dsgs_sensor] == "legacy"
        rank == 0 && @warn " user_inputs.jl: :dsgs_freeze_stage is ignored with :dsgs_sensor => \"legacy\" (its stencil reads -∂ₜq/2 at the stage the freeze keeps); computing the coefficient at every stage."
        inputs[:dsgs_freeze_stage] = false
    end
    # :dsgs_bdf_order (documented above) is the residual sensor's: the legacy
    # one always takes its BDF2 of the stage state.
    if inputs[:dsgs_sensor] == "legacy" && inputs[:dsgs_bdf_order] != 2
        rank == 0 && @warn " user_inputs.jl: :dsgs_bdf_order is ignored with :dsgs_sensor => \"legacy\" (it always takes its BDF2 of the stage state); using 2."
        inputs[:dsgs_bdf_order] = 2
    end

    #
    # Viscous models:
    #
    if(!haskey(inputs, :lvisc))
        inputs[:lvisc] = false
    end
    if(!haskey(inputs, :visc_model))
        inputs[:visc_model] = AV() #Default is artificial viscosity with constant coefficient
    end

    
    if(!haskey(inputs, :lrichardson))
        inputs[:lrichardson] = false #Default is artificial viscosity with constant coefficient
    end

    #
    # Molecular (laminar) viscosity from Sutherland's law, added on top of
    # the DynSGS coefficient by _viscous_rhs_el_2d_dsgs! (rhs.jl). Off by
    # default: a shock-capturing-only case such as CompEuler/ffs_step wants
    # nothing here, a viscous one such as CompEuler/rampCaoEtAl2021 cannot
    # do without it. See the header of that function for which slot gets
    # what. Currently 2D, total-energy form only.
    #
    if(!haskey(inputs, :lsutherland))
        inputs[:lsutherland] = false
    end
    if(!haskey(inputs, :sutherland_muref))
        inputs[:sutherland_muref] = 1.716e-5   # Pa.s, air
    end
    if(!haskey(inputs, :sutherland_Tref))
        inputs[:sutherland_Tref]  = 273.15     # K
    end
    if(!haskey(inputs, :sutherland_S))
        inputs[:sutherland_S]     = 110.4      # K
    end
    if(!haskey(inputs, :Pr_lam))
        inputs[:Pr_lam]           = 0.71       # molecular Prandtl number
    end

    #
    # Kinetic Energy or Entropy Preserving
    #
    if(!haskey(inputs, :lkep))
        inputs[:lkep] = false
    end
        
    if inputs[:lkep] == true
        if(!haskey(inputs, :volume_flux))
            inputs[:volume_flux] = ranocha()
        end
    else
        if(!haskey(inputs, :volume_flux))
            inputs[:volume_flux] = nothing
        end
    end

    if(!haskey(inputs, :entropy_variables))
        inputs[:entropy_variables] = false
    end

    #
    # saturation adjustment:
    #
    if(!haskey(inputs, :lsaturation))
        inputs[:lsaturation] = false
    end

    

    #
    # Array of user-defined constant with a user-given meaning. For example, this is used in drivers for the elliptic problems
    #
    if(!haskey(inputs, :rconst))
        inputs[:rconst] = Float64(0.0)
    end
    if(!haskey(inputs, :iconst))
        inputs[:iconst] = Int32(1)
    end

    #
    # BC
    #
    if(!haskey(inputs, :luser_bc))
        inputs[:luser_bc] = false
    end
    if(!haskey(inputs, :lneumann))
        inputs[:lneumann] = false
    end

    #
    # Correct quantities based on a hierarchy of input variables
    #
    # Define default npx,y,z for native grid given
    # values for the user's nelx,y,z
    if(haskey(inputs, :nelx))
        inputs[:npx] = inputs[:nelx] + 1
    else
        inputs[:npx] = UInt8(2)
    end
    if(haskey(inputs, :nely))
        inputs[:npy] = inputs[:nely] + 1
    else
        inputs[:npy] = UInt8(2)
    end
    if(haskey(inputs, :nelz))
        inputs[:npz] = inputs[:nelz] + 1
    else
        inputs[:npz] = UInt8(2)
    end
    
    if (inputs[:nsd] == 1)
        inputs[:npy] = UInt8(1)
        inputs[:npz] = UInt8(1)
    elseif(inputs[:nsd] == 2)
        inputs[:npz] = UInt8(1)
    end

    #Penalty constant for SIPG
    if(!haskey(inputs, :penalty))
        inputs[:penalty] = Float16(0.0) #default kinematic viscosity
    end
    
    
    #------------------------------------------------------------------------
    #To add a new set of governing equations, add a new equations directory
    #to src/equations and call it `ANY_NAME_YOU_WANT` 
    #and add the following lines 
    #
    #elseif (lowercase(equations) == "ANY_NAME_YOU_WANT")
    #inputs[:equations] = ANY_NAME_YOU_WANT()
    #
    #neqs = INTEGER VALUE OF THE NUMBER OF UNKNOWNS for this equations.
    #prinetln( " # neqs     ", neqs)
    #end
    #------------------------------------------------------------------------
    
    #------------------------------------------------------------------------
    # Define neqs based on the equations being solved
    #------------------------------------------------------------------------
    neqs::Int8 = 1
    
    if(!haskey(inputs, :lsponge))
        inputs[:lsponge] = false
    end
    if(!haskey(inputs, :zsponge))
        inputs[:zsponge] = 14000.0
    end
    # the case source terms read these at every node with a type assertion
    # (inputs[:lsponge]::Bool, inputs[:zsponge]::Float64: a bare read of the
    # global Dict boxes and allocates 176 bytes per node per stage), so the
    # deck's values are normalized to those types here
    inputs[:lsponge] = Bool(inputs[:lsponge])
    inputs[:zsponge] = Float64(inputs[:zsponge])

    if(!haskey(inputs, :lmoist))
        inputs[:lmoist] = false
    end

    if(!haskey(inputs, :lprecip))
        inputs[:lprecip] = false
    end
    
    if(!haskey(inputs, :energy_equation))
        inputs[:energy_equation] = "theta"
        inputs[:δtotal_energy] = 0.0
    end

    if(!haskey(inputs, :lrichardson))
        inputs[:lrichardson] = false
    end
    if(!haskey(inputs, :CL))
        # :CL stands for Conservation Law.
        # :CL => CL()  means that we solve dq/dt + \nabla.F(q) = S(q)
        # :CL => NCL() means that we solve dq/dt + u.\nabla(q)= S(q)        
        inputs[:CL] = CL()
    end

    if(!haskey(inputs, :AD))
        inputs[:AD] = ContGal()
    else
        if inputs[:AD] != ContGal() && inputs[:AD] != FD() && inputs[:AD] != DiscGal() && inputs[:AD] != FV()
            @mystop(" :AD can only be ContGal(), DiscGal(), FV() or FD() at the moment.")
        end
    end
    # :AD => FV(): order-zero DG on the :nop => 2 DG layout (lowest the mesh builder supports)
    inputs[:lfv] = inputs[:AD] == FV()
    if inputs[:lfv]
        inputs[:AD]  = DiscGal()
        inputs[:nop] = 2
        inputs[:lexact_integration] = false
        get(inputs, :lvisc, false) &&
            @mystop(" :AD => FV() is inviscid for now: set :lvisc => false.")
        get(inputs, :lsource, false) &&
            @mystop(" :AD => FV() has no source term yet: set :lsource => false.")
        get(inputs, :lkep, false) &&
            @mystop(" :AD => FV() has no volume term: :lkep does not apply (set it false).")
    end

    if(!haskey(inputs, :numerical_flux))
        if inputs[:AD] == DiscGal()
            inputs[:numerical_flux] = upwind_flux()
        else
            inputs[:numerical_flux] = nothing
        end
    end
    
    if(!haskey(inputs, :loverwrite_output))
        inputs[:loverwrite_output] = false
    end

    if(!haskey(inputs, :SOL_VARS_TYPE))
        inputs[:SOL_VARS_TYPE] = TOTAL() #vs PERT()
    end

    if(!haskey(inputs, :sol_vars_names))
        inputs[:sol_vars_names] = ("q1", "q2", "q3", "q4")
    end
    
    if(!haskey(inputs, :case))
        inputs[:case] = ""
    else
        inputs[:case] = lowercase(inputs[:case])
    end
    if(!haskey(inputs, :lsource))
        inputs[:lsource] = false
    end
    #
    # Sources that contain derivative operators.
    #   :lsource_derivatives => true   the case defines user_source_fields! (the
    #                                  fields to differentiate at a node) and the
    #                                  derivative-aware method of user_source!
    #   :nsource_fields      => n      how many fields user_source_fields! defines
    # See build_gradient_el! in src/kernel/operators/operators.jl.
    #
    if(!haskey(inputs, :lsource_derivatives))
        inputs[:lsource_derivatives] = false
    end
    if(!haskey(inputs, :nsource_fields))
        inputs[:nsource_fields] = 0
    end
    if inputs[:lsource_derivatives] == true
        inputs[:lsource] == true ||
            @mystop(" :lsource_derivatives => true needs :lsource => true.")
        (inputs[:nsource_fields] isa Integer && inputs[:nsource_fields] >= 1) ||
            @mystop(" :lsource_derivatives => true needs :nsource_fields => n with n >= 1, the number of fields user_source_fields! defines.")
        inputs[:backend] == CPU() ||
            @mystop(" :lsource_derivatives => true is implemented on the CPU backend only.")
        get(inputs, :nsd, 0) == 1 &&
            @mystop(" :lsource_derivatives => true is implemented in 2D, 3D and on the sphere shell, not in 1D.")
        get(inputs, :lexact_integration, false) == true &&
            @mystop(" :lsource_derivatives => true needs inexact integration (:lexact_integration => false): the derivatives are taken at the LGL nodes.")
        (get(inputs, :llaguerre_bc, false) == true ||
         get(inputs, :llaguerre_1d_right, false) == true ||
         get(inputs, :llaguerre_1d_left, false) == true) &&
            @mystop(" :lsource_derivatives => true is not implemented for Laguerre semi-infinite elements.")
        get(inputs, :mhd_internal_energy, "off") == "off" ||
            @mystop(" :lsource_derivatives => true is not implemented with :mhd_internal_energy.")
    else
        inputs[:nsource_fields] = 0
    end
    if(!haskey(inputs, :luser_function))
        inputs[:luser_function] = false
    end

    if(!haskey(inputs, :ldss_differentiation))
        inputs[:ldss_differentiation] = false
    end
    if(!haskey(inputs, :ldss_laplace))
        inputs[:ldss_laplace] = false
    end

    # AMR
    if(!haskey(inputs, :lamr))
        inputs[:lamr] = false
    end

    # HDF5 solution restart (:lrestart/:restart_time) does not know about the
    # p4est forest and cannot reconstruct the adapted mesh it was written
    # against, so it's incompatible with AMR. Force it off rather than
    # silently corrupting/erroring on a shape mismatch; use :lrestart_amr
    # (VTK + p4est forest restart) for AMR restarts instead.
    if inputs[:lamr] == true
        inputs[:lrestart]     = false
        inputs[:restart_time] = 0.0
    end

    # LES statistics defaults (used by giga_les TimeIntegrators.jl callbacks).
    if(!haskey(inputs, :statistics_time))
        inputs[:statistics_time] = Float64[]
    end
    if(!haskey(inputs, :statistics_online_start))
        inputs[:statistics_online_start] = Inf
    end
    if(!haskey(inputs, :statistics_online_interval))
        inputs[:statistics_online_interval] = Float32(inputs[:Δt])
    end

    # VTK / AMR restart defaults (used by giga_les TimeIntegrators.jl).
    if(!haskey(inputs, :lrestart_vtk))
        inputs[:lrestart_vtk] = false
    end
    if(!haskey(inputs, :lrestart_amr))
        inputs[:lrestart_amr] = false
    end

    # LES profile/stress var defaults (used by giga_les params_setup.jl).
    if(!haskey(inputs, :lesprofile_vars))
        inputs[:lesprofile_vars] = []
    end
    if(!haskey(inputs, :lesstress_vars))
        inputs[:lesstress_vars] = []
    end

    if(!haskey(inputs, :amr_freq))
        inputs[:amr_freq] = 0
    end

    if(!haskey(inputs, :amr_max_level))
        inputs[:amr_max_level] = 0
    end
     
    if(!haskey(inputs, :ladapt))
        inputs[:ladapt] = false
    end

    if inputs[:lamr] == true
        inputs[:ladapt] = true
    end

    if(!haskey(inputs, :amr_start_time))
        inputs[:amr_start_time] = Float32(0.0)
    end

    if(!haskey(inputs, :linitial_refine))
        inputs[:linitial_refine] = false
    end
        
    if(!haskey(inputs, :init_refine_lvl))
        inputs[:init_refine_lvl] = 0
    end
        
    if(!haskey(inputs, :amr_max_level))
        inputs[:amr_max_level] = 0
    end

    if(!haskey(inputs, :lpreadapt))
        inputs[:lpreadapt] = false
    end

    if(!haskey(inputs, :preadapt_max_level))
        inputs[:preadapt_max_level] = 0
    end

    if(!haskey(inputs, :amr_start_time))
        inputs[:amr_start_time] = Float32(0.0)
    end

    if(!haskey(inputs, :user_heatflux))
        inputs[:user_heatflux] = 0.0
        inputs[:δhf] = 0.0
    else
        inputs[:δhf] = 1.0
    end

    if inputs[:lpreadapt] == true
        inputs[:ladapt] = true
    end
    # DG with mesh adaptivity is not supported yet: the DG mass matrix and the
    # interface fluxes are built for a conforming mesh only. Refuse the run
    # rather than let it proceed -- the CG non-conforming projections would
    # otherwise be applied to the DG assembly and produce plausible-looking
    # wrong numbers without any error.
    if inputs[:AD] == DiscGal() && inputs[:ladapt] == true
        @mystop(" :AD => DiscGal() does not support mesh adaptivity yet: :lamr, :ladapt and :lpreadapt must all be false.")
    end
    #------------------------------------------------------------------------
    # The following quantities stored in the inputs[] dictionary are only
    # auxiliary and are NEVER to be defined by the user
    #------------------------------------------------------------------------
    if inputs[:μ] != (0.0)
        inputs[:δvisc] = 1.0
    else
        inputs[:δvisc] = 0.0
    end


    return inputs
end


function _parsedToInputs(inputs, parsed_equations, parsed_equations_case_name)
    #
    # USER: DO NOT MODIFY inputs[:parsed_equations] and inputs[:parsed_equations_case_name]
    #
    inputs[:parsed_equations]           = parsed_equations
    inputs[:parsed_equations_case_name] = parsed_equations_case_name
end


function mod_inputs_check(inputs, key, error_or_warning::String)
    
    if (!haskey(inputs, key))
        s = """
              jexpresso: $key is missing in problems/equations/PROBLEM_NAME/PROBLEM_CASE_NAME/user_inputs.jl
                    """
        if (error_or_warning=="e")
            error(s)
        elseif (error_or_warning=="w")
            @warn s
        end
        error_flag = 1
    end
    
end


function mod_inputs_check(inputs, key, value, error_or_warning::String)

    if (!haskey(inputs, key))
        s = """
                    jexpresso: $key is missing in .../IO/user_inputs.jl
                    The default value $key=$value will be used.
                    """
        if (error_or_warning=="e")
            error(s)
        elseif (error_or_warning=="w")
            @warn s
        end
        
        #assign a dummy default value
        inputs[key] = value
    end

end

function _initial_time_window(inputs, T, run_start)
    t, tend = T(inputs[:tinit]), T(inputs[:tend])
    get(inputs, :lamr, false) || return (tspan = [t, tend], adapt_now = false)

    interval = inputs[:amr_freq] * inputs[:Δt]
    interval > 0 || throw(ArgumentError("AMR requires a positive :amr_freq * :Δt"))
    restarting = get(inputs, :lrestart_amr, false) && inputs[:tinit] > run_start
    origin = restarting ? run_start : inputs[:tinit]
    next_adapt = T(origin + inputs[:amr_start_time] + interval)
    adapt_now = false
    if restarting
        # Diagnostic checkpoints precede the AMR pass at the same time.
        k = max(0, round(Int, (t - next_adapt) / interval))
        nearest = T(next_adapt + k * interval)
        tol = min(interval / 4, 8 * eps(max(abs(t), abs(nearest))))
        adapt_now = t < tend && abs(t - nearest) <= tol
        next_adapt = (adapt_now || nearest <= t) ? T(nearest + interval) : nearest
    end
    return (tspan = [t, min(tend, next_adapt)], adapt_now = adapt_now)
end

build_tspan(inputs, TFloat) = _initial_time_window(inputs, TFloat, inputs[:tinit]).tspan

function mod_inputs_print_welcome(rank = 0)
    if rank == 0
        print(BLUE_FG(" #--------------------------------------------------------------------------------\n"))
        print(BLUE_FG(" # Welcome to ", RED_FG("jexpresso\n")))
        print(BLUE_FG(" # A Julia code to solve conservation laws with continuous spectral elements\n"))
        print(BLUE_FG(" #--------------------------------------------------------------------------------\n"))
    end

end
