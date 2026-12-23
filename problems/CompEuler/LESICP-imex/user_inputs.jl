# Run Jexpresso.run_case("CompEuler", "LESICP-imex") for every case below.
# Leave exactly ONE line active. To run LESICP1, comment out "LESICP2",
# and uncomment "LESICP1", including its trailing comma. Start Julia again.
# Batch jobs can set LESICP_PRESET to one of these names before starting Julia.
const LESICP_CONFIG = let
    choices = (
        # Original settings. The name of the directory does not select the integrator.
        # "LESICP1",  # flat,       0 m/s, 64x64x60, IMEX
          "LESICP2",  # flat,      10 m/s, 16x16x125, explicit (baseline)
        # "LESICP3",  # 100 m ridge,  0 m/s, 128x128x125, explicit, VTK restart
        # "LESICP4",  # 100 m ridge, 10 m/s, 128x128x125, explicit
        # "LESICP5",  # 1 km ridge,   0 m/s, 128x128x125, explicit, VTK restart
        # "LESICP6",  # 1 km ridge,  10 m/s, 128x128x125, explicit, VTK restart

        # Grid-specific IMEX runs. Keep the same wind and terrain as above.
        # "LESICP1-64x64x60",  # upper filter, looser tolerance than LESICP1
        # "LESICP2-64x64x60",
        # "LESICP3-64x64x60",
        # "LESICP4-64x64x60",
        # "LESICP5-64x64x60",
        # "LESICP6-64x64x60",
        # "LESICP2-128x128x60",
        # "LESICP6-128x128x60",
        # "LESICP2-coarse",    # 10x1x60, short stability runs
    )
    length(choices) == 1 || error("Uncomment exactly one LESICP preset in user_inputs.jl")
    name = get(ENV, "LESICP_PRESET", only(choices))
    m = match(r"^LESICP([1-6])(?:-(64x64x60|128x128x60|coarse))?$", name)
    isnothing(m) && error("Unknown LESICP preset: $name")
    id = parse(Int, m[1])
    grid = something(m[2], "")
    if (grid == "128x128x60" && !(id in (2, 6))) || (grid == "coarse" && id != 2)
        error("Unsupported LESICP case and grid: $name")
    end
    # LESICP1 already used the 64x64x60 grid before its separate IMEX preset.
    original_one = id == 1 && isempty(grid)
    production = original_one || grid in ("64x64x60", "128x128x60")
    (; id, grid, original_one, production, coarse = grid == "coarse",
       high_ridge = id in (5, 6), wind = isodd(id) ? 0.0 : 10.0)
end

# Set DBG_GMSH to a local mesh and JEXPRESSO_OUTDIR to a writable output root.
# The coarse run writes to ./output_<scheme>/.
function lesicp_paths(c, scheme)
    id = c.id
    if c.coarse
        mesh = "./problems/CompEuler/LESICP-imex/LESICP_10x1x60_6400mX1600mX5000m.msh"
        return mesh, "./output_$(scheme)/"
    elseif c.production
        grid = c.original_one ? "64x64x60" : c.grid
        mesh = "./problems/CompEuler/LESICP-imex/LESICP_$(grid)_10240mX10240mX5000m.msh"
        root = id == 2 && grid == "128x128x60" ? "/scratch/smarras/smarras/output_new" :
                                                  "/scratch/smarras/smarras/output_AFTER_HW"
        # The case directory used to keep the two LESICP1 runs separate.
        tag = c.original_one ? "_u00_original" : id == 1 ? "_u00" : ""
        run = "LESICP$(id)_$(grid)$(tag)_10240mX10240mX5000m"
    elseif id == 2
        mesh = "/scratch/smarras/smarras/large_meshes/LESICP_16x16x125_10240mX10240mX5000m.msh"
        root = "/scratch/smarras/smarras/output_new"
        run = "LESICP2_16x16x125_10240mX10240mX5000m"
    else
        mesh = "./meshes/gmsh_grids/LESICP_128x128x125_10kmX10kmX5km.msh"
        root = id == 4 ? "/scratch/smarras/hw59/output_reproduce" : "/scratch/smarras/hw59/output_new"
        run = c.high_ridge ? "LESICP$(id)_64x64x36_10kmX10kmX3dot5km-smag15" :
                             "LESICP$(id)_scaling-8nodes-64x64x36_10kmX10kmX3dot5km"
    end
    return mesh, joinpath(get(ENV, "JEXPRESSO_OUTDIR", root), "$(run)_$(scheme)") * "/"
end

function lesicp_diagnostics(c, tend)
    if c.coarse
        return 0:100:tend
    elseif c.production
        if c.grid == "128x128x60" && c.id == 2
            return (2000.0:2000.0:min(8000.0, tend)..., 9000.0:600.0:tend...)
        end
        sparse_tail = !c.original_one && (isodd(c.id) || c.grid == "128x128x60")
        step = parse(Float64, get(ENV, "DBG_DIAG_TAIL", sparse_tail ? "600" : "60"))
        times = (0.0:1000.0:9000.0..., 9000.0:step:tend...)
        if c.original_one
            extra = Float64[]
            if haskey(ENV, "DBG_DIAG_EARLY")
                start, stride, stop = parse.(Float64, split(ENV["DBG_DIAG_EARLY"], ':'))
                append!(extra, start:stride:stop)
            end
            return Tuple(sort!(unique!(append!(extra, times))))
        end
        return times
    elseif c.id == 2
        return (100:100:1000..., 1000:1000:9000.0..., 10800)
    elseif c.id == 3
        return (100.0, 1000:1000:9000...)
    elseif c.id == 4
        return (0:10:100..., 1250:500:5000..., 5000:250:8500..., 9000:10:10800.0...)
    else
        return (1000:1000:9000..., 10800.0)
    end
end

function user_inputs()
    c = LESICP_CONFIG
    id = c.id
    original = !c.production && !c.coarse
    small_ridge = id in (3, 4)
    terrain = id <= 2 ? "flat" : small_ridge ? "ridge100" : "ridge1000"
    wind = c.wind == 0 ? "u00" : "u10"
    sounding = "./data_files/input_sounding_teamx_$(wind)_$(terrain)_noheader.dat"

    # Use DBG_SCHEME=imex for ARS343, hevi for ARS232 or explicit for CK54.
    # The original LESICP2 uses 0.02 s even with IMEX. Check the stability
    # report for the chosen grid before increasing DBG_DT.
    scheme = Symbol(get(ENV, "DBG_SCHEME", original ? "explicit" : "imex"))
    scheme in (:imex, :hevi, :explicit) || error("Invalid DBG_SCHEME: $scheme")
    if c.coarse
        dt = scheme == :imex ? "0.9" : scheme == :hevi ? "0.165" : "0.01"
    elseif c.production
        dt = scheme == :imex ? "0.2" : scheme == :hevi ? "0.024" : "0.02"
    else
        dt = c.high_ridge ? "0.01" : "0.02"
    end
    tend = parse(Float64, get(ENV, "DBG_TEND", c.coarse ? "2000.0" : "10800.0"))
    mesh, outdir = lesicp_paths(c, scheme)
    vdiff = parse(Bool, get(ENV, "DBG_VDIFF", "false"))
    lin = Symbol(get(ENV, "DBG_LIN", vdiff ? "PS" : "RS"))
    verify = parse(Bool, get(ENV, "DBG_VERIFY", "true"))
    update_freq = parse(Int, get(ENV, "DBG_UPDFREQ", "5"))
    rtol = !c.production ? "1.0e-8" : isodd(id) && !c.original_one ? "1.0e-4" : "1.0e-6"
    wall_damping = id == 2 || (c.production && id == 4)

    # Shared settings from LESICP2. Add only the options used by each preset
    # below so that absent options still take the solver's own defaults.
    inputs = Dict{Symbol,Any}(
        :ode_solver           => scheme == :imex ? IMEX_ARK(:ARS343) :
                                 scheme == :hevi ? HEVI_ARK(:ARS232) : CarpenterKennedy2N54(),
        :implicit_vdiff       => vdiff,
        :lcfl_report          => true,
        :lcfl_report_every    => parse(Int, get(ENV, "DBG_CFL_EVERY", c.production ? "500" : "0")),
        :lstep_heartbeat      => parse(Bool, get(ENV, "DBG_HEARTBEAT", "true")),
        :hevi_verify          => verify,
        :hevi_linearization   => lin,
        :hevi_update_freq     => update_freq,
        :hevi_wall_flux       => true,
        :imex_verify          => verify,
        :imex_umax            => parse(Float64, get(ENV, "DBG_UMAX", "15.0")),
        :imex_rtol            => parse(Float64, get(ENV, "DBG_RTOL", rtol)),
        :imex_warm_start      => parse(Bool, get(ENV, "DBG_WARM", "true")),
        :imex_restart         => parse(Int, get(ENV, "DBG_RESTART", c.production ? "30" : "20")),
        :imex_maxiter         => parse(Int, get(ENV, "DBG_MAXITER", c.production ? "600" : "200")),
        :imex_precond         => Symbol(get(ENV, "DBG_PRECOND", "column")),
        :imex_lateral_walls   => Symbol(get(ENV, "DBG_LATWALL", "auto")),
        :imex_wall_flux       => true,
        :imex_linearization   => lin,
        :imex_update_freq     => update_freq,
        :imex_monitor         => parse(Bool, get(ENV, "DBG_IMEXMON", "true")),
        :imex_monitor_every   => parse(Int, get(ENV, "DBG_IMEXMONEVERY", "200")),
        :Δt                   => parse(Float64, get(ENV, "DBG_DT", dt)),
        :tinit                => original && c.high_ridge ? 0 : 0.0,
        :tend                 => tend,
        :diagnostics_at_times => lesicp_diagnostics(c, tend),
        :lsource              => true,
        :sounding_file        => get(ENV, "DBG_SOUNDING", sounding),
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        :user_heatflux        => parse(Float64, get(ENV, "DBG_HEATFLUX", "0.12")),
        :lxy_partition        => true,
        # The mesh's MOST surface tag activates the wall model.
        :ifirst_wall_node_index => 2,
        :bdy_fluxes           => true,
        :lvisc                => true,
        :visc_model           => SMAG(),
        :C_s                  => c.production ? 0.18 : 0.16,
        :lrichardson          => parse(Bool, get(ENV, "DBG_RICH", "true")),
        :lwall_damping        => parse(Bool, get(ENV, "DBG_WALLDAMP", string(wall_damping))),
        :μ                    => [0.0, 1.0, 1.0, 1.0, parse(Float64, get(ENV, "DBG_VISC_TH", "1.0"))],
        :Pr_t                 => parse(Float64, get(ENV, "DBG_PRT", "0.3333333333333333")),
        :statistics_time      => c.coarse ? (10.0:100:1000.0) : (9000.0:10:10800.0),
        :lesprofile_vars      => ["u_mean", "v_mean", "w_mean", "t_mean", "p_mean"],
        :lesstress_vars       => ["upup_res", "upvp_res", "upwp_res", "vpvp_res", "vpwp_res", "wpwp_res",
                                  "tptp_res", "uptp_res", "vptp_res", "wptp_res",
                                  "upup_sfs", "upvp_sfs", "upwp_sfs", "vpvp_sfs", "vpwp_sfs", "wpwp_sfs",
                                  "tptp_sfs", "uptp_sfs", "vptp_sfs", "wptp_sfs",
                                  "uppp", "vppp", "wppp", "eps", "eps_t", "rho",
                                  "upupup", "upupvp", "upupwp", "vpvpup", "vpvpvp", "vpvpwp",
                                  "wpwpup", "wpwpvp", "wpwpwp", "upuptp", "vpvptp", "wpwptp"],
        :lesspectra_vars      => [],
        :lread_gmsh           => true,
        :gmsh_filename        => get(ENV, "DBG_GMSH", mesh),
        :lstretch             => !original,
        :stretch_factor       => 1.15,
        :stretch_type         => original ? "fixed_first_twoblocks_strong" : "two_block uniformish",
        :first_zelement_size  => c.coarse ? 40.0 : 10.0,
        :zlevel_transition    => 2000.0,
        :outformat            => "vtk",
        :output_dir           => outdir,
        :loverwrite_output    => true,
        :lwrite_initial       => parse(Bool, get(ENV, "DBG_WRITE_INITIAL", string(!haskey(ENV, "DBG_TEND")))),
        :linitial_refine      => false,
    )

    # LESICP3/4 use a 100 m ridge. LESICP5/6 use a 1 km ridge with a deeper
    # transition on the 60-layer grids. LESICP2 retains its inactive warp settings.
    if id >= 3 || original
        inputs[:lwarp] = id >= 3
        inputs[:mount_type] = "LESICP"
        inputs[:h_mount] = small_ridge ? 100.0 : 1000.0
        inputs[:a_mount] = 10240.0
        inputs[:z_transition_start] = id == 2 ? -1000.0 : 0.0
        inputs[:z_transition_end] = c.high_ridge ? (original ? 3000.0 : 5000.0) : 2200.0
    end
    if original && id >= 3
        inputs[:gmsh_filename_c] = small_ridge ? "./meshes/gmsh_grids/scaling_32x32x32.msh" :
                                                "./meshes/gmsh_grids/LESICP_64x16x36_10kmX5kmX3dot5km.msh"
    end
    if original && small_ridge
        inputs[:lwarmup] = false
    else
        merge!(inputs, Dict{Symbol,Any}(
            :init_refine_lvl => original && c.high_ridge ? 0 : 1,
            :ladapt          => false,
            :amr_freq        => 20,
            :amr_max_level   => 1,
            :lrestart        => false,
        ))
        c.coarse || (inputs[:amr] = original)
    end
    original && id == 5 && (inputs[:ivisc_equations] = [1, 2, 3, 4, 5])

    # setup_les_run.sh sets these options for the generated job only.
    if haskey(ENV, "LESICP_REFINE_LVL")
        level = parse(Int, ENV["LESICP_REFINE_LVL"])
        inputs[:linitial_refine] = level > 0
        inputs[:init_refine_lvl] = level
        inputs[:lxy_partition] = level == 0
    end

    # Original LESICP3/5/6 resume VTK data. Set DBG_RESTART_DIR to the old
    # snapshot directory after changing case names, or DBG_RESTART_VTK=false
    # for a fresh start. The grid-specific IMEX settings start from scratch.
    resume = original && id in (3, 5, 6)
    if c.production || resume || haskey(ENV, "DBG_RESTART_VTK")
        inputs[:lrestart_vtk] = parse(Bool, get(ENV, "DBG_RESTART_VTK", string(resume)))
    end
    if c.coarse || (original && id != 4) || (id == 2 && c.grid == "128x128x60")
        inputs[:restart_time] = original && id == 3 ? 9000 : 9000.0
    end
    haskey(ENV, "DBG_RESTART_DIR") && (inputs[:restart_vtk_input_dir] = ENV["DBG_RESTART_DIR"])
    haskey(ENV, "DBG_RESTART_IOUT") && (inputs[:restart_vtk_iout] = parse(Int, ENV["DBG_RESTART_IOUT"]))

    if !original
        inputs[:les_filter_width] = :geometric
    end
    if c.production
        # Schur reduction assumes explicit vertical diffusion.
        inputs[:imex_schur] = parse(Bool, get(ENV, "DBG_SCHUR", string(!vdiff)))
        inputs[:most_u_min] = 0.1
        inputs[:most_zeta_min] = -5.0
        inputs[:most_zeta_max] = 2.0
        small_ridge && (inputs[:wall_zfloor_frac] = 1.0)
        inputs[:les_projection] = [(plane = "xz", npts = (513, 300), range2 = (5.0, 2995.0))]
        interval = parse(Float64, get(ENV, "DBG_STAT_EVERY", "10"))
        inputs[:statistics_time] = Tuple(9000.0:interval:10800.0)
        inputs[:luse_mesh_cache] = parse(Bool, get(ENV, "JEXPRESSO_MESH_CACHE", "false"))
    end

    # Original LESICP3/4 leave filtering to the solver. The coarse grid
    # disables it. The 1 km ridge has its own strengths and upper filter.
    if !(original && small_ridge)
        mu = original ? (id == 2 ? "0.25" : "0.1") : c.high_ridge ? "0.15" : "0.05"
        muz = original || c.high_ridge || c.coarse ? mu : "0.1"
        inputs[:lfilter] = !c.coarse
        inputs[:filter_type] = "erf"
        inputs[:mu_x] = inputs[:mu_y] = parse(Float64, get(ENV, "DBG_MU", mu))
        inputs[:mu_z] = parse(Float64, get(ENV, "DBG_MUZ", muz))
    end
    if c.production && !c.original_one && !(id == 2 && c.grid == "64x64x60")
        if c.high_ridge
            basis = c.grid == "64x64x60" && id == 6 ? "hierarchical" : "orthogonal_xy"
            inputs[:filter_basis] = get(ENV, "DBG_FILTER_BASIS", basis)
        end
        upper = !c.high_ridge || (id == 6 && c.grid == "64x64x60")
        inputs[:lfilter_upper] = parse(Bool, get(ENV, "DBG_FUP", string(upper)))
        inputs[:filter_upper_deg] = parse(Int, get(ENV, "DBG_FUP_DEG", "2"))
        inputs[:filter_upper_mu] = parse(Float64, get(ENV, "DBG_FUP_MU", c.high_ridge ? "0.01" : "0.05"))
        inputs[:filter_upper_z0] = parse(Float64, get(ENV, "DBG_FUP_Z0", c.high_ridge ? "1800" : "1150"))
        inputs[:filter_upper_z1] = parse(Float64, get(ENV, "DBG_FUP_Z1", c.high_ridge ? "2100" : "1350"))
        eqs = get(ENV, "DBG_FUP_EQS", c.high_ridge ? "2:4" : "1:5")
        first_eq, last_eq = parse.(Int, split(eqs, ':'))
        inputs[:filter_upper_eqs] = first_eq:last_eq
    end
    return inputs
end
