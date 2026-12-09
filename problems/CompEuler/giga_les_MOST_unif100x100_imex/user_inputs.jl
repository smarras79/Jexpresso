#=============================================================================
 giga_les_MOST_unif100x100_imex -- GIGALES (GATE idealised, SAM 1-moment
 microphysics, MOST surface, energy equation ρhl) on the uniform 60 x 60 km
 mesh of 6 km x 833 m elements (~1.5 km nodes), for the IMEX-vs-explicit
 comparison on the energy-linearised implicit acoustics (hw/imex_energy).

 Physics is the hw/giga_les_sgsfix "v2" production set (Pr_t = Sc_t = 1/3,
 Lilly f_Ri with the moist N², C_s = 0.21, filter 0.15, sponge above 19 km),
 with two differences from the v2 code that come from mainline itself:
   - MOST limiters u_min = 0.1 m/s and ζ in [-5, 2] (v2 had none);
   - the SGS cache path (compute_sgs_cache!) instead of the legacy one.
 :les_filter_width => :min reproduces v2's Δ = min element edge / nop
 (833/4 = 208 m here); mainline's default :max would give 1500 m, i.e. ν_t
 ~50x larger.

 Switches (environment):
   DBG_SCHEME  imex (default) | explicit
   DBG_DT      step (s): imex default 2.0, explicit default 0.8 (the v2 value)
   DBG_TEND    end time (s), default 21600 (6 h: through deep-convection onset)
   DBG_PRECOND column (default) | none
   DBG_UMAX    expected max |v| for the IMEX stability estimate, default 30
   JEXPRESSO_OUTDIR  root of the output directory

 :lxy_partition is REQUIRED by IMEX on more than one rank: ranks must divide
 the 10 x 10 = 100 element columns (e.g. 25, 50, 100).
=============================================================================#
function user_inputs()

    scheme = Symbol(get(ENV, "DBG_SCHEME", "imex"))
    scheme in (:imex, :explicit, :hevi) ||
        error("giga_les_MOST_unif100x100_imex: DBG_SCHEME must be imex, hevi or explicit; got $scheme")
    Δt      = parse(Float64, get(ENV, "DBG_DT", scheme === :imex ? "2.0" : "0.8"))
    tend    = parse(Float64, get(ENV, "DBG_TEND", "21600.0"))
    # DBG_PREADAPT=n: refine once at setup to level n; DBG_AMR=m: re-adapt every DBG_AMR_FREQ
    # steps up to level m (user_get_adapt_flags!). Either one puts IMEX on the p4est path.
    prelvl  = parse(Int, get(ENV, "DBG_PREADAPT", "0"))
    amrlvl  = parse(Int, get(ENV, "DBG_AMR", "0"))
    lamrany = prelvl > 0 || amrlvl > 0
    precond = Symbol(get(ENV, "DBG_PRECOND", lamrany ? "algebraic" : "column"))
    umax    = parse(Float64, get(ENV, "DBG_UMAX", "30.0"))
    outroot = get(ENV, "JEXPRESSO_OUTDIR", "./output")
    # DBG_DRY=true: a DRY test of the moist set -- qv = 0 initially everywhere (initialize.jl), no
    # surface evaporation, no large-scale moistening; :lmoist stays on because the energy
    # pressure comes from the moist saturation adjustment. Temperature forcing unchanged.
    ldry    = parse(Bool, get(ENV, "DBG_DRY", "false"))
    # DBG_REST=true: atmosphere at rest -- no surface fluxes, no large-scale forcing, no initial
    # noise (initialize.jl); only the reference state, geostrophic wind, Coriolis and the sponge.
    lrest   = parse(Bool, get(ENV, "DBG_REST", "false"))
    # DBG_MESH: mesh file in this case directory (default the 102.4 x 102.4 km, 64 x 64 x 31 SAM-vertical one)
    meshf   = get(ENV, "DBG_MESH", "hexa_TFI_giga_les_64x64x31samgridY_102p4kmx102p4kmx25km.msh")
    # DBG_P4EST=true: build/partition the mesh the v2 way (p4est, linitial_refine at level 0,
    # space-filling-curve partition) instead of gmsh + :lxy_partition. Explicit only: IMEX
    # refuses that partition.
    lp4est  = parse(Bool, get(ENV, "DBG_P4EST", "false"))

    inputs = Dict(
        #--- time integration ---------------------------------------------------
        :ode_solver           => scheme === :imex ? IMEX_ARK(Symbol(get(ENV, "DBG_TAB", "ARS343"))) :
                                 scheme === :hevi ? HEVI_ARK(:ARS232) : CarpenterKennedy2N54(),
        :hevi_verify          => true,
        :hevi_linearization   => :RS,
        :hevi_wall_flux       => true,
        :Δt                   => Δt,
        :tinit                => 0.0,
        :tend                 => tend,
        :lcfl_report          => true,
        :lcfl_report_every    => parse(Int, get(ENV, "DBG_CFL_EVERY", "500")),
        :lstep_heartbeat      => true,
        #--- IMEX3D (ignored by the explicit scheme) ------------------------------
        # DBG_SCHUR=false: solve the 5-field stage system (flux-form energy row, no advective-row split error)
        :imex_schur           => parse(Bool, get(ENV, "DBG_SCHUR", "true")),   # true forces the advective energy row
        :implicit_vdiff       => get(ENV, "DBG_VDIFF", "false") == "true",     # incompatible with :imex_schur
        :imex_verify          => parse(Bool, get(ENV, "DBG_VERIFY", "true")),
        :imex_umax            => umax,
        :imex_rtol            => parse(Float64, get(ENV, "DBG_RTOL", "1.0e-6")),
        :imex_warm_start      => true,
        :imex_restart         => parse(Int, get(ENV, "DBG_RESTART", "30")),
        :imex_maxiter         => parse(Int, get(ENV, "DBG_MAXITER", "600")),
        :imex_precond         => precond,
        # DBG_IMPQT=true: rho*qt in the implicit acoustics (pressure depends on it)
        :imex_implicit_qt     => get(ENV, "DBG_IMPQT", "false") == "true",
        # DBG_IMPQP=true: rho*qp as well (T carries (Lc/cp) qp; implies DBG_IMPQT)
        :imex_implicit_qp     => get(ENV, "DBG_IMPQP", "false") == "true",
        # DBG_COLPART: AMR repartition keeps coarse columns whole (needs a *_col mesh)
        :amr_column_partition => lamrany && precond === :algebraic && String(scheme) == "imex" &&
                                 get(ENV, "DBG_COLPART", "true") == "true",
        # DBG_ALGNC_W: nc coupling in the algebraic precond, full | nearest
        :imex_algprec_ncw     => Symbol(get(ENV, "DBG_ALGNC_W", "full")),
        :imex_lateral_walls   => :auto,
        :imex_wall_flux       => true,
        # DBG_DIRWALL (default true): implicit operator keeps w = 0 on floor/lid itself (HEVI_DIRICHLET_WALLS)
        :imex_dirichlet_walls => parse(Bool, get(ENV, "DBG_DIRWALL", "true")),
        # DBG_FILTMODE: step (default, filter once per ARK step) | stage (filter inside every rhs!, old behaviour)
        :imex_filter_mode     => Symbol(get(ENV, "DBG_FILTMODE", "step")),
        # DBG_LIN: RS (default) = coefficients frozen at qe; PS = refreshed from the current state every :imex_update_freq steps
        :imex_linearization   => Symbol(get(ENV, "DBG_LIN", "RS")),
        :imex_update_freq     => parse(Int, get(ENV, "DBG_UPDFREQ", "5")),
        :imex_monitor         => true,
        :imex_monitor_every   => parse(Int, get(ENV, "DBG_IMEXMONEVERY", "200")),
        :lxy_partition        => !lp4est && !lamrany,   # (pre)adaptation needs the p4est path
        #--- output -----------------------------------------------------------------
        :qn_profile_interval  => 30.0,
        :qn_profile_dz        => 100.0,
        # DBG_GSTAT_START (s): SAM-style statistics from then on, every DBG_GSTAT_DT s (src/io/gigales_stats.jl)
        :gstat_start          => parse(Float64, get(ENV, "DBG_GSTAT_START", "Inf")),
        :gstat_interval       => parse(Float64, get(ENV, "DBG_GSTAT_DT", "60.0")),
        :gstat_dz             => 100.0,
        :positive_water       => get(ENV, "DBG_POSITIVE_WATER", "false") == "true",
        # DBG_NUDGE_TAU (s): relax the horizontal mean u, v to the sounding (SAM donudging_uv,
        # src/kernel/physics/uv_nudging.jl; the paper: 2 h, no Coriolis -> DBG_CORIOLIS=false); 0 = off
        :uv_nudge_tau         => parse(Float64, get(ENV, "DBG_NUDGE_TAU", "0")),
        # DBG_SFC=ccm: SAM's CCM ocean flux on the MOST faces (CM_MOST.jl ccm_ocean_flux) instead of
        # the z0 = 2e-4 MOST solve
        :most_sfc_scheme      => Symbol(get(ENV, "DBG_SFC", "most")),
        # DBG_SGS_N2V=false: clear-air SGS N² without the water-vapour buoyancy (the pre-10-26 behaviour)
        :sgs_n2_virtual       => get(ENV, "DBG_SGS_N2V", "true") == "true",
        # DBG_N2DQW=false: the old cloudy N² with -g/(1+qn) dqn/dz (drops dqs/dz)
        :sgs_n2_dqw           => get(ENV, "DBG_N2DQW", "true") == "true",
        # DBG_XBUOY=true: the old extra moist buoyancy g(0.61 ρqv' - ρ(qn+qp)) in the w equation (double counted)
        :moist_xbuoy          => get(ENV, "DBG_XBUOY", "false") == "true",
        :lcrash_guard         => true,
        # DBG_DIAG_TIMES="2252,2260": extra dump times on top of the DBG_DIAG_DT period
        :diagnostics_at_times => Tuple(sort(unique(vcat(collect(0.0:parse(Float64, get(ENV, "DBG_DIAG_DT", "1800.0")):tend),
                                          [parse(Float64, x) for x in split(get(ENV, "DBG_DIAG_TIMES", ""), ",") if !isempty(x)])))),
        :outformat            => "vtk",
        :output_dir           => joinpath(outroot, "giga_les_MOST_unif100x100_imex_" * String(scheme) *
                                          "_dt" * string(Δt) *
                                          (isempty(get(ENV, "DBG_TAG", "")) ? "" : "_" * ENV["DBG_TAG"])) * "/",
        :loverwrite_output    => true,
        :lwrite_initial       => true,
        # DBG_RESTART_AMR=true: continue from the last dump in output_dir (DBG_OUTDIR overrides it)
        :lrestart_amr         => get(ENV, "DBG_RESTART_AMR", "false") == "true",
        # DBG_PREADAPT=n (n >= 1): refine once at setup up to level n (:lpreadapt), no
        # re-adaptation (:lamr false); IMEX runs on it under :imex_allow_static_amr.
        :lpreadapt            => prelvl > 0,
        :preadapt_max_level   => prelvl,
        :amr_max_level        => max(prelvl, amrlvl),
        :lamr                 => amrlvl > 0,
        :amr_freq             => parse(Int, get(ENV, "DBG_AMR_FREQ", "125")),
        :amr_start_time       => 0.0,
        :imex_allow_static_amr => prelvl > 0 || get(ENV, "DBG_ALLOW_STATIC_AMR", "0") == "1",   # 2026-11-04: 让 0-PREADAPT 的贴体网格也能走 device rhs 路径
        :imex_allow_amr       => amrlvl > 0,
        :imex_keep_dt_amr     => lamrany && get(ENV, "DBG_KEEPDT", "true") == "true",
        #--- physics (v2 production set) --------------------------------------------
        :lsource              => true,
        :lmoist               => true,
        :lprecip              => get(ENV, "DBG_PRECIP", "true") == "true",   # DBG_PRECIP=false: no precipitation
        :SOL_VARS_TYPE        => TOTAL(),
        :LST                  => !lrest,
        :most_moisture_flux   => !ldry,
        :LST_files            => ldry ? ("./data_files/LS_heat_forcing.dat", "./data_files/LS_rad_cooling.dat",
                                         "./problems/CompEuler/giga_les_MOST_unif100x100_imex/LS_vapor_forcing_zero.dat") :
                                        ("./data_files/LS_heat_forcing.dat", "./data_files/LS_rad_cooling.dat",
                                         "./data_files/LS_vapor_forcing.dat"),
        :lsponge              => true,
        :zsponge              => 19000.0,
        :sounding_file        => "./data_files/GIGALES_GATE_IDEAL_sounding.dat",
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        :lwall_model          => true,
        :ifirst_wall_node_index => 2,
        :bdy_fluxes           => !lrest,
        :lvisc                => parse(Bool, get(ENV, "DBG_VISC", "true")),
        :visc_model           => SMAG(),
        # DBG_CS: Smagorinsky constant (default 0.21, the v2 value; SAM 6.10.9 uses 0.15)
        :C_s                  => parse(Float64, get(ENV, "DBG_CS", "0.21")),
        # DBG_LES_FW (min | max): SGS filter width. :geometric was DELETED 2026-11-03. :min (default) = v2's min element edge / nop,
        # set by the vertical spacing in the anisotropic cloud elements (52 m at L2); SAM uses the
        # :max = coarsest edge. (:geometric: DELETED -- 3.8x SAM, nu_t 15x too strong)
        :les_filter_width     => Symbol(get(ENV, "DBG_LES_FW", "min")),
        # DBG_SGS_GRDF: SAM-CEM horizontal flux factors min(16,(dx/dz)^2) on the GPU SGS path.
        # Only flux directions change; def2, N2, stability, base viscosity, and weak SEM assembly stay unchanged.
        :sgs_sam_direction    => get(ENV, "DBG_SGS_GRDF", "false") == "true",
        :sgs_sam_direction_momentum => parse(Bool, get(ENV, "DBG_SGS_GRDF_MOM", get(ENV, "DBG_SGS_GRDF", "false"))),
        :sgs_sam_direction_scalar => parse(Bool, get(ENV, "DBG_SGS_GRDF_SCALAR", get(ENV, "DBG_SGS_GRDF", "false"))),
        :lwall_damping        => false,
        :μ                    => [0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        # DBG_PRT: turbulent Prandtl = Schmidt number (default 1/3, kappa = 3 nu; SAM 6.10.9 tke_full uses Pr = 1)
        :Pr_t                 => parse(Float64, get(ENV, "DBG_PRT", string(1.0/3.0))),
        :Sc_t                 => parse(Float64, get(ENV, "DBG_PRT", string(1.0/3.0))),
        :energy_equation      => "energy",
        :lrichardson          => true,
        :lfilter              => parse(Bool, get(ENV, "DBG_FILTER", "true")),
        # DBG_FILTER_MU: filter strength per application (default 0.15). The filter acts once
        # per step, so a step n times the explicit one wants 1 - (1 - 0.15)^n (0.80 at dt 2
        # vs the explicit 0.2) to damp the grid scale at the same rate per unit time.
        :mu_x                 => parse(Float64, get(ENV, "DBG_FILTER_MU", "0.15")),
        :mu_y                 => parse(Float64, get(ENV, "DBG_FILTER_MU", "0.15")),
        :mu_z                 => parse(Float64, get(ENV, "DBG_FILTER_MU", "0.15")),
        :filter_type          => "erf",
        # DBG_FILTER_POWER=n: fold n filter applications into one (filter.jl, init_filter)
        :filter_power         => parse(Int, get(ENV, "DBG_FILTER_POWER", "1")),
        # DBG_FILTER_BASIS=orthogonal: erf weights on the orthogonal Legendre modes (filter.jl,
        # init_filter); the default hierarchical basis leaks mu*c4 into P2 every application.
        :filter_basis         => get(ENV, "DBG_FILTER_BASIS", "hierarchical"),
        # Independent M0/M1 experiment: only rho*u/rho*v physical-z filter.
        :momentum_z_filter    => get(ENV, "DBG_MOMZ_FILTER", "0") == "1",
        :momentum_z_tau2      => parse(Float64, get(ENV, "DBG_MOMZ_TAU2", "Inf")),
        :momentum_z_audit_interval => parse(Float64, get(ENV, "DBG_MOMZ_AUDIT_DT", "60")),
        # DBG_FILTER_V2 (default true): filter ρ, ρhl, ρqt, ρqp as totals and only the momenta as deviations from qe (the v2 filter);
        # false = mainline (all equations as deviations), which heats the lid of this case until it crashes at ~3.6 h
        :filter_dev_eqs       => parse(Bool, get(ENV, "DBG_FILTER_V2", "true")) ? (2:4) : (1:7),   # default v2: the all-deviation filter heats the lid (1415118)
        # DBG_FUP=1: upper-layer horizontal filter (08a0d7e8): damps in-element Legendre modes of degree
        # >= DBG_FUP_DEG along xi/eta in the momenta, ramping 0 -> DBG_FUP_MU between element-mean
        # z = DBG_FUP_Z0 and DBG_FUP_Z1. IMEX on 60x60 grows a degree-2 element bump in w above ~12 km.
        :lfilter_upper        => get(ENV, "DBG_FUP", "0") == "1",
        :filter_upper_mu      => parse(Float64, get(ENV, "DBG_FUP_MU", "0.05")),
        :filter_upper_deg     => parse(Int, get(ENV, "DBG_FUP_DEG", "2")),
        :filter_upper_z0      => parse(Float64, get(ENV, "DBG_FUP_Z0", "10000.0")),
        :filter_upper_z1      => parse(Float64, get(ENV, "DBG_FUP_Z1", "12000.0")),
        #--- mesh ---------------------------------------------------------------------
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/CompEuler/giga_les_MOST_unif100x100_imex/" * meshf,
        :lwarp                => false,
        :lstretch             => false,
        :linitial_refine      => lp4est,    # IMEX refuses runtime refinement on > 1 rank
        :init_refine_lvl      => 0,
        :ladapt               => true,
    )
    # JEXPRESSO_DEV_STORAGE=1: allocate the storage arrays that the host only READS
    # (the microphysics / reference-state fields the device rhs re-uploads on every
    # call) on the GPU. The key is added only when the flag is set, so the default
    # inputs Dict -- and therefore the default run -- is bit-for-bit unchanged.
    #
    # :backend MUST stay CPU(): rhs! has to keep taking the CUDA device branch
    # (rhs.jl, `if backend == CPU() ... _build_rhs!`), not the older
    # KernelAbstractions branch. :storage_backend only chooses where the arrays
    # are allocated; every kernel launch, MPI and host-side algorithm still runs
    # on :backend.
    if get(ENV, "JEXPRESSO_DEV_STORAGE", "0") == "1"
        isdefined(@__MODULE__, :CUDABackend) || @eval using CUDA
        isdefined(@__MODULE__, :CUDABackend) ||
            error("JEXPRESSO_DEV_STORAGE=1 needs CUDA.jl loaded (JEXPRESSO_SCHUR_GPU=1 or JEXPRESSO_FILTER_GPU=1)")
        inputs[:storage_backend] = CUDABackend()
    end
    return inputs
end
