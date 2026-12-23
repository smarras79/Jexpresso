function lesicp_config(name, env=ENV)
    m = match(r"^LESICP([1-6])(?:-(64x64x60|128x128x60))?$", name)
    isnothing(m) && error("Unknown LESICP preset: $name")
    id = parse(Int, m[1])
    # The profiling scripts can still request the 64-grid LESICP2 explicitly.
    grid = something(m[2], id == 2 ? "128x128x60" : "64x64x60")
    grid == "128x128x60" && id != 2 && error("Unsupported grid for $name")
    (; id, grid, env, high_ridge = id in (5, 6), wind = isodd(id) ? 0.0 : 10.0)
end

function lesicp_diagnostics(c, tend)
    if c.grid == "128x128x60"
        return (2000.0:2000.0:min(8000.0, tend)..., 9000.0:600.0:tend...)
    end
    step = parse(Float64, get(c.env, "DBG_DIAG_TAIL", isodd(c.id) ? "600" : "60"))
    return (0.0:1000.0:min(8000.0, tend)..., 9000.0:step:tend...)
end

function lesicp_inputs(c)
    (; id, grid, env) = c
    small_ridge = id in (3, 4)
    terrain = id <= 2 ? "flat" : small_ridge ? "ridge100" : "ridge1000"
    wind = c.wind == 0 ? "u00" : "u10"
    sounding = "./data_files/input_sounding_teamx_$(wind)_$(terrain)_noheader.dat"
    mesh = "./problems/CompEuler/LESICP-imex/LESICP_$(grid)_10240mX10240mX5000m.msh"
    scheme = Symbol(get(env, "DBG_SCHEME", "imex"))
    scheme in (:imex, :hevi, :explicit) || error("Invalid DBG_SCHEME: $scheme")
    dt = scheme == :imex ? "0.2" : scheme == :hevi ? "0.024" : "0.02"
    tend = parse(Float64, get(env, "DBG_TEND", "10800.0"))
    tag = id == 1 ? "_u00" : ""
    run = "LESICP$(id)_$(grid)$(tag)_10240mX10240mX5000m_$(scheme)"
    outdir = joinpath(get(env, "JEXPRESSO_OUTDIR", "./output"), run) * "/"
    vdiff = parse(Bool, get(env, "DBG_VDIFF", "false"))
    lin = Symbol(get(env, "DBG_LIN", vdiff ? "PS" : "RS"))
    verify = parse(Bool, get(env, "DBG_VERIFY", "true"))
    update_freq = parse(Int, get(env, "DBG_UPDFREQ", "5"))
    rtol = id in (2, 4) ? "1.0e-6" : "1.0e-4"
    wall_damping = id in (2, 4)
    mu = c.high_ridge ? "0.15" : "0.05"
    basis = c.high_ridge ? "orthogonal_xy" : "hierarchical"
    upper = !c.high_ridge && !(id == 2 && grid == "64x64x60")
    eqs = get(env, "DBG_FUP_EQS", c.high_ridge ? "2:4" : "1:5")
    first_eq, last_eq = parse.(Int, split(eqs, ':'))

    interval = parse(Float64, get(env, "DBG_STAT_EVERY", "10"))
    inputs = Dict{Symbol,Any}(
        :ode_solver           => scheme == :imex ? IMEX_ARK(:ARS343) :
                                 scheme == :hevi ? HEVI_ARK(:ARS232) : CarpenterKennedy2N54(),
        :implicit_vdiff       => vdiff,
        :lcfl_report          => true,
        :lcfl_report_every    => parse(Int, get(env, "DBG_CFL_EVERY", "500")),
        :lstep_heartbeat      => parse(Bool, get(env, "DBG_HEARTBEAT", "true")),
        :hevi_verify          => verify,
        :hevi_linearization   => lin,
        :hevi_update_freq     => update_freq,
        :hevi_wall_flux       => true,
        :imex_verify          => verify,
        :imex_umax            => parse(Float64, get(env, "DBG_UMAX", "15.0")),
        :imex_rtol            => parse(Float64, get(env, "DBG_RTOL", rtol)),
        :imex_warm_start      => parse(Bool, get(env, "DBG_WARM", "true")),
        :imex_restart         => parse(Int, get(env, "DBG_RESTART", "30")),
        :imex_maxiter         => parse(Int, get(env, "DBG_MAXITER", "600")),
        :imex_precond         => Symbol(get(env, "DBG_PRECOND", "column")),
        :imex_lateral_walls   => Symbol(get(env, "DBG_LATWALL", "auto")),
        :imex_wall_flux       => true,
        :imex_linearization   => lin,
        :imex_update_freq     => update_freq,
        :imex_monitor         => parse(Bool, get(env, "DBG_IMEXMON", "true")),
        :imex_monitor_every   => parse(Int, get(env, "DBG_IMEXMONEVERY", "200")),
        :Δt                   => parse(Float64, get(env, "DBG_DT", dt)),
        :tinit                => 0.0,
        :tend                 => tend,
        :diagnostics_at_times => lesicp_diagnostics(c, tend),
        :lsource              => true,
        :sounding_file        => get(env, "DBG_SOUNDING", sounding),
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        :user_heatflux        => parse(Float64, get(env, "DBG_HEATFLUX", "0.12")),
        :lxy_partition        => true,
        # The mesh's MOST surface tag activates the wall model.
        :ifirst_wall_node_index => 2,
        :bdy_fluxes           => true,
        :lvisc                => true,
        :visc_model           => SMAG(),
        :C_s                  => 0.18,
        :lrichardson          => parse(Bool, get(env, "DBG_RICH", "true")),
        :lwall_damping        => parse(Bool, get(env, "DBG_WALLDAMP", string(wall_damping))),
        :μ                    => [0.0, 1.0, 1.0, 1.0, parse(Float64, get(env, "DBG_VISC_TH", "1.0"))],
        :Pr_t                 => parse(Float64, get(env, "DBG_PRT", "0.3333333333333333")),
        :statistics_time      => Tuple(9000.0:interval:10800.0),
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
        :gmsh_filename        => get(env, "DBG_GMSH", mesh),
        :lstretch             => true,
        :stretch_factor       => 1.15,
        :stretch_type         => "two_block uniformish",
        :first_zelement_size  => 10.0,
        :zlevel_transition    => 2000.0,
        :outformat            => "vtk",
        :output_dir           => outdir,
        :loverwrite_output    => true,
        :lwrite_initial       => parse(Bool, get(env, "DBG_WRITE_INITIAL", string(!haskey(env, "DBG_TEND")))),
        :linitial_refine      => false,
        :init_refine_lvl      => 1,
        :ladapt               => false,
        :amr                  => false,
        :amr_freq             => 20,
        :amr_max_level        => 1,
        :lrestart             => false,
        :lrestart_vtk         => parse(Bool, get(env, "DBG_RESTART_VTK", "false")),
        :les_filter_width     => :geometric,
        :allow_geometric_filter => true,
        :imex_schur           => parse(Bool, get(env, "DBG_SCHUR", string(!vdiff))),
        :most_u_min           => 0.1,
        :most_zeta_min        => -5.0,
        :most_zeta_max        => 2.0,
        :les_projection       => [(plane = "xz", npts = (513, 300), range2 = (5.0, 2995.0))],
        :luse_mesh_cache      => parse(Bool, get(env, "JEXPRESSO_MESH_CACHE", "false")),
        :lfilter              => true,
        :filter_type          => "erf",
        :filter_basis         => get(env, "DBG_FILTER_BASIS", basis),
        :mu_x                 => parse(Float64, get(env, "DBG_MU", mu)),
        :mu_y                 => parse(Float64, get(env, "DBG_MU", mu)),
        :mu_z                 => parse(Float64, get(env, "DBG_MUZ", c.high_ridge ? "0.15" : "0.1")),
        :lfilter_upper        => parse(Bool, get(env, "DBG_FUP", string(upper))),
        :filter_upper_deg     => parse(Int, get(env, "DBG_FUP_DEG", "2")),
        :filter_upper_mu      => parse(Float64, get(env, "DBG_FUP_MU", c.high_ridge ? "0.01" : "0.05")),
        :filter_upper_z0      => parse(Float64, get(env, "DBG_FUP_Z0", c.high_ridge ? "1800" : "1150")),
        :filter_upper_z1      => parse(Float64, get(env, "DBG_FUP_Z1", c.high_ridge ? "2100" : "1350")),
        :filter_upper_eqs     => first_eq:last_eq,
    )

    if id >= 3
        inputs[:lwarp] = true
        inputs[:mount_type] = "LESICP"
        inputs[:h_mount] = small_ridge ? 100.0 : 1000.0
        inputs[:a_mount] = 10240.0
        inputs[:z_transition_start] = 0.0
        inputs[:z_transition_end] = c.high_ridge ? 5000.0 : 2200.0
    end
    if wall_damping || small_ridge
        inputs[:wall_zfloor_frac] = parse(Float64, get(env, "DBG_ZFLOOR_FRAC", small_ridge ? "1.0" : "0.5"))
    end
    # setup_les_run.sh sets these options for the generated job only.
    if haskey(env, "LESICP_REFINE_LVL")
        level = parse(Int, env["LESICP_REFINE_LVL"])
        inputs[:linitial_refine] = level > 0
        inputs[:init_refine_lvl] = level
        inputs[:lxy_partition] = level == 0
    end

    haskey(env, "DBG_RESTART_DIR") && (inputs[:restart_vtk_input_dir] = env["DBG_RESTART_DIR"])
    haskey(env, "DBG_RESTART_IOUT") && (inputs[:restart_vtk_iout] = parse(Int, env["DBG_RESTART_IOUT"]))

    return inputs
end
