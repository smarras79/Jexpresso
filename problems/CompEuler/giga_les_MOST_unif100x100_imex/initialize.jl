# DBG_DRY_ABOVE (m): initial state AND reference state have qv = 0 at and above this height
# (Inf = off; 0 = an initially dry atmosphere). For the lid-heating test.
# DBG_DRY=true: the whole case starts dry (qv = 0 everywhere; see user_inputs for the other sources)
const GIGALES_DRY_ABOVE = parse(Bool, get(ENV, "DBG_DRY", "false")) ? 0.0 :
                          parse(Float64, get(ENV, "DBG_DRY_ABOVE", "Inf"))

using Random
include(joinpath(@__DIR__, "sam0_noise.jl"))
function initialize(SD::NSD_3D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    """

            """
    #@info " Initialize fields for 3D CompEuler with θ equation ........................ "
    
    #---------------------------------------------------------------------------------
    # Solution variables:
    #
    # NOTICE: while these names can be arbitrary, the length of this tuple
    # defines neqs, which is the second dimension of q = define_q()
    # 
    #---------------------------------------------------------------------------------
    qvars = ("ρ", "ρu", "ρv", "ρw", "hl", "ρqt", "ρqp")
    qoutvars = ["ρ", "ρu", "ρv", "ρw", "hl", "ρqt", "ρqp", "T", "qn", "qc", "qi", "qr", "qs", "qg", "qsatt","u_prime", "v_prime", "w_prime", "hl_prime", "pressure"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars), qoutvars=qoutvars)
    #---------------------------------------------------------------------------------
    
    if (inputs[:backend] == CPU())
        PhysConst = PhysicalConst{Float64}()
        if inputs[:lrestart] == true
            #
            # READ RESTART HDF5:
            #
            q.qn, q.qe = read_output(mesh.SD, inputs[:restart_input_file_path], inputs, mesh.npoin, HDF5(); nvar=length(qvars))
            PhysConst = PhysicalConst{Float64}()
        
            for ip=1:mesh.npoin
                z = mesh.z[ip]
                if inputs[:SOL_VARS_TYPE] == PERT()
                    ρ  = q.qn[ip,1] + q.qe[ip,1]
                    hl = (q.qn[ip,5] + q.qe[ip,5]) / ρ
                    qv = (q.qn[ip,6] + q.qe[ip,6]) / ρ
                else
                    ρ  = q.qn[ip,1]
                    hl = q.qn[ip,5] / ρ
                    qv = q.qn[ip,6] / ρ
                end
                T  = (hl - PhysConst.g*z) / PhysConst.cp
                Tv = T*(1+0.61*qv)
                q.qn[ip,end] = ρ*Tv*PhysConst.Rair

                ρe  = q.qe[ip,1]
                hle = q.qe[ip,5] / ρe
                qve = q.qe[ip,6] / ρe
                Te  = (hle - PhysConst.g*z) / PhysConst.cp
                Tve = Te*(1+0.61*qve)
                q.qe[ip,end] = ρe*Tve*PhysConst.Rair
            end
        
        else
            #
            # INITIAL STATE from scratch:
            #
            data       = read_sounding(inputs[:sounding_file])
            background = interpolate_sounding(inputs[:backend],mesh.npoin,mesh.z,data) 
            # pressure from the hydrostatic equation (DBG_HYDRO_P, default on; _gigales_hydro_table)
            zmin0 = minimum(mesh.z)
            htab = GIGALES_HYDRO_P ? _gigales_hydro_table(data, maximum(mesh.z) - zmin0 + 10.0, PhysConst) : nothing
            
            # data_u                 = read_sounding("./data_files/GLES_initial_u.dat")
            # data_u_reordered       = zeros(size(data_u))
            # data_u_reordered[:,1] .= data_u[:,2]*1000
            # data_u_reordered[:,2] .= data_u[:,1]
            # background_u           = interpolate_sounding(inputs[:backend],mesh.npoin,mesh.z,data_u_reordered)

            # data_qv                 = read_sounding("./data_files/GLES_initial_qv.dat")
            # data_qv_reordered       = zeros(size(data_qv))
            # data_qv_reordered[:,1] .= data_qv[:,2]*1000
            # data_qv_reordered[:,2] .= data_qv[:,1]
            # background_qv           = interpolate_sounding(inputs[:backend],mesh.npoin,mesh.z,data_qv_reordered)
            
            amp = parse(Bool, get(ENV, "DBG_REST", "false")) ? 0.0 : 0.05 #K  (DBG_REST: no noise)
            seed_upper = parse(Float64, get(ENV, "DBG_SEED_UPPER", "0.0"))
            if GIGALES_NOISE_SAM0 && get(ENV, "PMI_RANK", "0") == "0"
                println(" [sam0 noise] temperature-only uniform white noise; z bands 0:50:250 m; amplitudes 0.10,0.08,0.06,0.04,0.02 K; periodic coordinate seed ", GIGALES_SAM0_SEED)
            end

            # Gaussian Random Field via random Fourier features.
            # k ~ N(0, 1/lc²) gives a GRF with Gaussian covariance kernel of
            # length scale lc.  Dividing by sqrt(n_modes/2) normalises variance
            # to 1; multiplying by amp sets σ = amp.
            n_modes   = 200
            # DBG_GRF_LH / DBG_GRF_LZ: correlation lengths [m] of DBG_NOISE=grf
            lc_h      = parse(Float64, get(ENV, "DBG_GRF_LH", "500.0"))
            lc_z      = parse(Float64, get(ENV, "DBG_GRF_LZ", "200.0"))
            # Fixed seed so every MPI rank draws identical wavenumbers/phases;
            # each rank then evaluates the same analytic field at its own points.
            grf_rng   = Random.MersenneTwister(42)
            grf_kx    = randn(grf_rng, n_modes) ./ lc_h
            grf_ky    = randn(grf_rng, n_modes) ./ lc_h
            grf_kz    = randn(grf_rng, n_modes) ./ lc_z
            grf_phase = 2π .* rand(grf_rng, n_modes)
            # DBG_GRF_SIGMA [K]: standard deviation of DBG_NOISE=grf; the default matches the
            # variance of the uniform white noise below (+-amp: sigma = amp / sqrt(3))
            grf_sigma = amp == 0.0 ? 0.0 : parse(Float64, get(ENV, "DBG_GRF_SIGMA", string(amp / sqrt(3.0))))
            grf_norm  = grf_sigma / sqrt(n_modes / 2)

            #for ip = 1:mesh.npoin

             #   z = mesh.z[ip]

             #   rand_noise = 0.0
             #   if z < 300.0
             #       s = 0.0
             #       for m = 1:n_modes
             #           s += cos(grf_kx[m]*mesh.x[ip] + grf_ky[m]*mesh.y[ip] +
             #                    grf_kz[m]*mesh.z[ip] + grf_phase[m])
             #       end
             #       rand_noise = grf_norm * s
             #   end

            for ip = 1:mesh.npoin
            
                x, y, z = mesh.x[ip], mesh.y[ip], mesh.z[ip]

                rand_noise = 0.0 #K
                if GIGALES_NOISE_SAM0
                    rand_noise = amp == 0.0 ? 0.0 : gigales_sam0_noise(x, y, z, GIGALES_SAM0_SEED)
                elseif z < 300.0 # original perturbation modes
                    if GIGALES_NOISE_GRF
                        # DBG_NOISE=grf: Gaussian random field (random Fourier features, seed 42):
                        # an analytic field, so it is the same on every rank and for any mesh
                        sg = 0.0
                        for m = 1:n_modes
                            sg += cos(grf_kx[m]*x + grf_ky[m]*y + grf_kz[m]*z + grf_phase[m])
                        end
                        rand_noise = grf_norm * sg
                    elseif GIGALES_NOISE_HASH
                        # DBG_NOISE=hash: the same white noise for every run, rank count and
                        # partition (a hash of the coordinates; shared nodes agree)
                        hn = sin(x*12.9898e-3 + y*78.233e-3 + z*37.719e-3 + 0.5) * 43758.5453
                        rand_noise = 2*amp*((hn - floor(hn)) - 0.5)
                    else
                        rand_noise = 2*amp*(rand() - 0.5)
                    end
                end
                # DBG_SEED_UPPER (K): deterministic white noise in T at 10-24 km, the same on every
                # rank for a shared node (hash of the coordinates), to seed upper-level modes.
                if seed_upper > 0.0 && 10000.0 <= z <= 24000.0
                    h = sin(x*12.9898e-3 + y*78.233e-3 + z*37.719e-3) * 43758.5453
                    rand_noise += seed_upper * (2.0*(h - floor(h)) - 1.0)
                end

                # #else
                # qv_ref = background_qv[ip,1]/1000
                # #end
                # u_ref  = background_u[ip,1]
                # pref   = background[ip,1]
                # T      = T_ref + rand_noise
                # Tv     = T*(1+0.61*qv_ref) 
                # Tv_ref = T_ref*(1+0.61*qv_ref) 
                # ρ      = perfectGasLaw_TPtoρ(PhysConst; Temp=T,    Press=pref)    #kg/m³
                # # ρ      = perfectGasLaw_TPtoρ(PhysConst; Temp=Tv,    Press=pref)    #kg/m³
                # # ρref   = perfectGasLaw_TPtoρ(PhysConst; Temp=Tv_ref, Press=pref) #kg/m³
                # ρref   = perfectGasLaw_TPtoρ(PhysConst; Temp=T_ref, Press=pref) #kg/m³
                # # hl is the liqui/ice static energy used in SAM
                # # use potential is less conservative
                # hl     = PhysConst.cp*T + PhysConst.g*z
                # hl_ref = PhysConst.cp*T_ref + PhysConst.g*z
                # u      = u_ref
                # v_ref  = 0.0
                # v      = v_ref
                # w      = 0.0
                # # pref_m = ρref*Tv_ref*PhysConst.Rair
                # # dry pressure
                # pref_m = ρref*T_ref*PhysConst.Rair#ρref*PhysConst.Rair*Tref + ρref*qv_ref*PhysConst.Rvap*Tref

                

                u_ref  = background[ip,4]
                v_ref  = background[ip,5]
                if get(ENV, "DBG_NOWIND", "false") == "true"   # DBG_NOWIND: reference and initial wind = 0
                    u_ref = 0.0; v_ref = 0.0
                end
                w_ref  = 0.0
                pref   = htab === nothing ? background[ip,1] : _gigales_hydro_p(htab, z - zmin0)
                θ_ref  = background[ip,2]
                qv_ref = background[ip,3]/1000

                # the sounding θ is SAM-s, referenced to 1000 hPa (setdata.f90: ta = tt*(pp/1000)^(R/cp));
                # PhysConst.pref (1012 hPa) here made the whole initial column ~1 K too cold
                T_ref  = θ_ref*(pref/GIGALES_THETA_P0)^(1/PhysConst.cpoverR)
		qv_ref = min(qv_ref, 0.99 * qsatw(T_ref, pref/100))  # clip to saturation: sounding constant-qv layer crosses qsatw near z~500m
                z >= GIGALES_DRY_ABOVE && (qv_ref = 0.0)   # DBG_DRY_ABOVE: no water above this height
                
                Tv_ref = T_ref*(1+0.61*qv_ref)

                
                ρref   = perfectGasLaw_TPtoρ(PhysConst; Temp=Tv_ref, Press=pref) #kg/m³
                hl_ref = PhysConst.cp*T_ref + PhysConst.g*z
                pref_m = ρref*Tv_ref*PhysConst.Rair

                u      = u_ref
                v      = v_ref
                w      = w_ref
                qv     = qv_ref

                T      = T_ref + rand_noise
		qv     = min(qv_ref, 0.99 * qsatw(T, pref_m/100))  # re-clip at actual noisy T: noise is always ≤0, so T < T_ref near z~500m
                z >= GIGALES_DRY_ABOVE && (qv = 0.0)
                
                Tv     = T*(1+0.61*qv)

                ρ      = perfectGasLaw_TPtoρ(PhysConst; Temp=Tv, Press=pref) #kg/m³
                hl     = PhysConst.cp*T + PhysConst.g*z

                # u     = 0.0
                # u_ref = 0.0
                # v     = 0.0
                # v_ref = 0.0




                if inputs[:SOL_VARS_TYPE] == PERT()
                    q.qn[ip,1] = ρ - ρref
                    q.qn[ip,2] = ρ*u - ρref*u
                    q.qn[ip,3] = ρ*v - ρref*v
                    q.qn[ip,4] = ρ*w - ρref*w
                    q.qn[ip,5] = ρ*hl - ρref*hl_ref#ρ*θ - ρref*θref
                    q.qn[ip,6] = ρ*qv_ref-ρref*qv_ref
                    q.qn[ip,7] = 0.0
                    q.qn[ip,end] = pref_m #+ ρ*qv_ref*PhysConst.Rvap*T

                
                    #Store initial background state for plotting and analysis of pertuebations
                    q.qe[ip,1] = ρref
                    q.qe[ip,2] = ρref*u_ref
                    q.qe[ip,3] = ρref*v_ref
                    q.qe[ip,4] = ρref*w
                    q.qe[ip,5] = ρref*hl_ref
                    q.qe[ip,6] = ρref*qv_ref
                    q.qe[ip,7] = 0.0
                    q.qe[ip,end] = pref_m #+ ρref*qv*PhysConst.Rvap*Tref
                else
                    q.qn[ip,1] = ρ
                    q.qn[ip,2] = ρ*u
                    q.qn[ip,3] = ρ*v
                    q.qn[ip,4] = ρ*w
                    q.qn[ip,5] = ρ*hl
                    # q.qn[ip,6] = 0.0
                    q.qn[ip,6] = ρ*qv#0.0
                    q.qn[ip,7] = 0.0
                    q.qn[ip,end] = pref_m #+ ρ*qv*PhysConst.Rvap*T

                    #Store initial background state for plotting and analysis of pertuebations
                    q.qe[ip,1] = ρref
                    q.qe[ip,2] = ρref*u_ref
                    q.qe[ip,3] = ρref*v_ref
                    q.qe[ip,4] = ρref*w_ref
                    q.qe[ip,5] = ρref*hl_ref
                    # q.qe[ip,6] = 0
                    q.qe[ip,6] = ρref*qv_ref
                    q.qe[ip,7] = 0.0
                    q.qe[ip,end] = pref_m #+ ρref*qv*PhysConst.Rvap*Tref
                end
                #end
            end
        end


    else
        if (inputs[:SOL_VARS_TYPE] == PERT())
            lpert = true
        else
            lpert = false
        end
        data = read_sounding(inputs[:sounding_file])
        background = interpolate_sounding(inputs[:backend],mesh.npoin,mesh.z,data)
        PhysConst = PhysicalConst{TFloat}()
        xc = TFloat((maximum(mesh.x) + minimum(mesh.x))/2)
        zc = TFloat(2000.0) #m
        rz = TFloat(1500.0) #m
        rx = TFloat(10000.0)
        θref = TFloat(300.0) #K
        θc   =   TFloat(2.0) #K
        k = initialize_gpu!(inputs[:backend])
        k(q.qn, q.qe, background, mesh.x, mesh.y, mesh.z, xc, rx, rz, zc, θc, PhysConst, lpert; ndrange = (mesh.npoin))
    end
    
    #@info maximum(q.qe[:,end]), minimum(q.qe[:,end])
    #@info " Initialize fields for 3D CompEuler with θ equation ........................ DONE "
    if get(inputs, :lrestart_amr, false)
        read_vtk_restart_gigales!(q, mesh, inputs; output_dir=OUTPUT_DIR)
    end
    return q
end

@kernel function initialize_gpu!(qn, qe, background, x, y, z, xc, rx, rz, zc, θc, PhysConst, lpert)
    ip = @index(Global, Linear)

    T = eltype(x)
    x1 = x[ip]
    y1 = y[ip]
    z1 = z[ip]

    r = T(sqrt( (x1 - xc)^2/(rx^2) + (z1 - zc)^2/(rz^2) ))

    Δθ = T(0.0) #K
    if r <= 1
        Δθ = T(θc*cospi(r/2)^2)
    end
    θ_ref = background[ip,1]
    qv_ref = T(background[ip,2]/T(1000))
    u_ref = background[ip,3]
    v_ref = background[ip,4]
    pref = background[ip,5]
    θv_ref = θ_ref*(T(1) + T(0.608)*qv_ref)
    θ = θ_ref + Δθ
    θv = θv_ref + Δθ
    p    = PhysConst.pref*(T(1.0) - PhysConst.g*T(z1/(PhysConst.cp*θv)))^(PhysConst.cpoverR) #Pa
    Tref = T(θ_ref / (GIGALES_THETA_P0/pref)^(PhysConst.Rair/PhysConst.cp))
    Tabs = T(θ / (GIGALES_THETA_P0/pref)^(PhysConst.Rair/PhysConst.cp))
    ρ    = perfectGasLaw_θPtoρ(PhysConst; θ=θv,    Press=pref)    #kg/m³
    ρref = perfectGasLaw_θPtoρ(PhysConst; θ=θv_ref, Press=pref) #kg/m³
    hl = PhysConst.cp*Tabs + PhysConst.g*z1
    hl_ref = PhysConst.cp*Tref + PhysConst.g*z1
    u = u_ref
    v = v_ref
    w = T(0.0)
    pref_m = ρref*PhysConst.Rair*Tref + ρref*qv_ref*PhysConst.Rvap*Tref

    if (lpert)
        qn[ip,1] = T(ρ - ρref)
        qn[ip,2] = ρ*u - ρref*u
        qn[ip,3] = ρ*v - ρref*v
        qn[ip,4] = ρ*w - ρref*w
        qn[ip,5] = ρ*hl - ρref*hl_ref
        qn[ip,6] = ρ*qv_ref - ρref*qv_ref
        qn[ip,7] = T(0.0)
        qn[ip,end] = pref_m
    else
        qn[ip,1] = ρ
        qn[ip,2] = ρ*u
        qn[ip,3] = ρ*v
        qn[ip,4] = ρ*w
        qn[ip,5] = ρ*hl
        qn[ip,6] = ρ*qv_ref
        qn[ip,7] = T(0.0)
        qn[ip,end] = pref_m
    end

                    #Store initial background state for plotting and analysis of pertuebations
    qe[ip,1] = ρref
    qe[ip,2] = ρref*u
    qe[ip,3] = ρref*v
    qe[ip,4] = ρref*w
    qe[ip,5] = ρref*hl_ref
    qe[ip,6] = ρref*qv_ref
    qe[ip,7] = 0.0
    qe[ip,end] = pref_m

end


# DBG_NOISE=hash: deterministic initial noise (default: unseeded rand(), differs per run and rank)
const GIGALES_NOISE_SAM0 = get(ENV, "DBG_NOISE", "rand") == "sam0"
const GIGALES_SAM0_SEED = parse(UInt64, get(ENV, "DBG_SAM_SEED", "42"))
const GIGALES_NOISE_HASH = get(ENV, "DBG_NOISE", "rand") == "hash"
const GIGALES_NOISE_GRF  = get(ENV, "DBG_NOISE", "rand") == "grf"   # Gaussian random field, see below
# DBG_AMR_FORCE=true: x < 0, z < 6 km; =blob: x < 0, 500 m < z < 3 km (does not touch the floor)
const GIGALES_AMR_FORCE      = get(ENV, "DBG_AMR_FORCE", "false") in ("true", "blob", "box")
const GIGALES_AMR_FORCE_BLOB = get(ENV, "DBG_AMR_FORCE", "false") == "blob"
# DBG_AMR_FORCE=box: refine to max_level the elements lying wholly inside DBG_AMRBOX="x0,x1,y0,y1,z0,z1" (m)
const GIGALES_AMR_FORCE_BOX  = get(ENV, "DBG_AMR_FORCE", "false") == "box"
const GIGALES_AMR_BOX        = parse.(Float64, split(get(ENV, "DBG_AMRBOX", "-3000,0,-1500,0,800,2600"), ","))
# DBG_AMR_ZTOP (m): cloudy elements refine (and coarsen back) only when wholly below it (default 14 km;
# 19000 = the sponge base, user_source.jl)
const GIGALES_AMR_ZTOP       = parse(Float64, get(ENV, "DBG_AMR_ZTOP", "14000"))
# DBG_AMR_MIN_LVL (2026-11-05): lowest level the coarsening may reach. Default 1 = never coarsen below the
# PREADAPT level, i.e. the mesh stays at the SAM-equivalent resolution everywhere (L1 = 1500 m x 200-1032 m),
# instead of the old behaviour that dropped the clear air above 6 km to L0 (3000 m x 400-2063 m). L0 is 2x
# coarser than SAM aloft, which raised Delta_SGS to 516 m at the top and let the 14-15 km moisture band sit
# in an over-damped layer. Set 0 to recover the old behaviour.
const GIGALES_AMR_MIN_LVL    = parse(Int, get(ENV, "DBG_AMR_MIN_LVL", "1"))
# DBG_PREADAPT_Z2 (m; default 0 = off; use with DBG_PREADAPT=2): elements wholly below this height are
# pre-refined to level 2 and kept there (the SAM-like boundary layer of the *16sam meshes: a level-2 element
# spans 4 SAM levels); level 1 below 6 km and level 0 above, as with DBG_PREADAPT=1, and the cloud AMR
# coarsens back to those levels.
const GIGALES_PRE_Z2         = parse(Float64, get(ENV, "DBG_PREADAPT_Z2", "0"))
# DBG_PREADAPT_ZALL (m; default 0 = off): every element wholly below this height is pre-refined to
# DBG_PREADAPT (uniform static refinement, e.g. the SAM-grid run: 20x4x31 base -> 40x8x62 at level 1)
const GIGALES_PRE_ZALL       = parse(Float64, get(ENV, "DBG_PREADAPT_ZALL", "0"))
# --- height-zone level ladder (100 km deck) ----------------------------------------------
# Target level by element-CENTRE height zc (one centre height per element, so the zones are
# exhaustive -- the old all(z_el .< h) / all(z_el .>= h) pair left straddling elements in
# neither zone and they could never be coarsened again):
#   zc <  DBG_ZINV     -> level 2  (shallow-convection zone, below the trade inversion; the
#                                   sounding's qv drops to half its BL value at ~2.4 km)
#   zc <  DBG_ZSPONGE  -> level 1  (deep-convection layer background + the UTLS up to the sponge)
#   zc >= DBG_ZSPONGE  -> level 0  (sponge layer and above)
# Clouds (qn > tol) refine to max_level while zc < DBG_ZCONVTOP (deep-convection cap, the
# sounding's undiluted-parcel EL is ~12 km); they coarsen back to the background when they decay.
const GIGALES_ZINV           = parse(Float64, get(ENV, "DBG_ZINV", "2400.0"))
const GIGALES_ZCONVTOP       = parse(Float64, get(ENV, "DBG_ZCONVTOP", "12000.0"))
const GIGALES_ZSPONGE        = parse(Float64, get(ENV, "DBG_ZSPONGE", "19000.0"))
# DBG_ZL0 (m; default 0 = the sponge base): height above which the background drops to L0.
# V1 uses 15000 -- above the measured cirrus top (nothing above 15 km in the 12 h dump) and
# above the deep-convection anvil, so the L0 background never touches a cloud layer.
const GIGALES_ZL0            = parse(Float64, get(ENV, "DBG_ZL0", "0.0"))
# --- three-tier cloud refinement (entrainment/detrainment study) -------------------------
# dense cloud / anvil (qn > DBG_AMR_TOL) below DBG_ZCONVTOP          -> level 2 (= paper BASE)
# thin cirrus (qn > DBG_AMR_CIRRUS_TOL) in [DBG_ZCONVTOP, DBG_AMR_CIRRUS_TOP] -> level 2
# convective core (dense cloud AND |w| > DBG_AMR_WMIN) below DBG_ZCONVTOP    -> level 3
# The 12 h production dump has: anvil 6-12 km 17.5% at qn>1e-5 (4% at 1e-4); thin cirrus
# 12-15 km 29.8% at qn>1e-6, nothing above 15 km; cores (cloud & |w|>2) 1.8% of points.
const GIGALES_AMR_CLOUD_LVL  = parse(Int,    get(ENV, "DBG_AMR_CLOUD_LVL", "2"))
const GIGALES_AMR_CIRRUS_TOL = parse(Float64, get(ENV, "DBG_AMR_CIRRUS_TOL", "1e-6"))
const GIGALES_AMR_CIRRUS_TOP = parse(Float64, get(ENV, "DBG_AMR_CIRRUS_TOP", "15000.0"))
const GIGALES_AMR_WMIN       = parse(Float64, get(ENV, "DBG_AMR_WMIN", "2.0"))
# background level of an element from its centre height
# Background level of an element from its centre height.  DBG_ZINV=0 disables the
# shallow-convection L2 background (integer L1 below zsp, L0 above); DBG_ZL0 sets the
# L1/L0 boundary (default the sponge base).
@inline _gigales_bg_level(zc, zsp) =
    (GIGALES_ZINV > 0.0 && zc < GIGALES_ZINV) ? 2 : (zc < zsp ? 1 : 0)
# reference pressure of the sounding potential temperature (SAM: 1000 hPa); DBG_THETA_P0=101200 = the old, too-cold init
const GIGALES_THETA_P0       = parse(Float64, get(ENV, "DBG_THETA_P0", "100000"))
# DBG_HYDRO_P (default true): initial pressure by integrating the hydrostatic equation over the sounding's
# theta and qv, as SAM (pressz.f90), instead of interpolating the sounding p linearly in z. The linear
# interpolation is off the exponential profile between sounding levels (100-700 m apart): residual
# accelerations up to 0.08 m/s^2 (0.8% g), which set off a domain-wide vertical oscillation (mean w up
# to 5 m/s, +-7 hPa at the surface, theta +-0.6 K in the BL) lasting ~1.5 h.
const GIGALES_HYDRO_P        = get(ENV, "DBG_HYDRO_P", "true") == "true"

# Exner function pi(z) on a 1 m table: dpi/dz = -g/(cp theta_v), theta_v = theta (1 + 0.61 qv) to match the
# model's p = rho Rd T (1 + 0.61 qv) in clear air, pi(0) from the sounding's surface pressure. theta and qv
# are interpolated linearly in z as interpolate_sounding does (constant beyond the ends).
function _gigales_hydro_table(data, ztop, PhysConst; dz = 1.0)
    zs = Float64.(data[:, 1]); ps = Float64.(data[:, 2]); ths = Float64.(data[:, 3]); qs = Float64.(data[:, 4]) ./ 1000
    o = sortperm(zs); zs = zs[o]; ps = ps[o]; ths = ths[o]; qs = qs[o]
    function lin(zz, y)
        zz <= zs[1] && return y[1]
        zz >= zs[end] && return y[end]
        k = searchsortedlast(zs, zz)
        f = (zz - zs[k]) / (zs[k+1] - zs[k])
        return (1 - f) * y[k] + f * y[k+1]
    end
    κ = 1 / PhysConst.cpoverR; g = PhysConst.g; cp = PhysConst.cp
    n = ceil(Int, ztop / dz) + 2
    π = zeros(n)
    π[1] = (lin(0.0, ps) / GIGALES_THETA_P0)^κ
    thv(zz) = lin(zz, ths) * (1 + 0.61 * (zz >= GIGALES_DRY_ABOVE ? 0.0 : lin(zz, qs)))
    tprev = 1 / thv(0.0)
    for k = 2:n
        tk = 1 / thv((k - 1) * dz)
        π[k] = π[k-1] - g / cp * dz * 0.5 * (tprev + tk)
        tprev = tk
    end
    return (dz = dz, π = π, κ = κ)
end

@inline function _gigales_hydro_p(h, zz)
    r = max(zz, 0.0) / h.dz
    k = min(floor(Int, r), length(h.π) - 2)
    f = r - k
    πz = (1 - f) * h.π[k+1] + f * h.π[k+2]
    return GIGALES_THETA_P0 * πz^(1 / h.κ)
end

function user_get_adapt_flags!(adapt_flags, inputs, old_ad_lvl, q, qe, 
                               Tabs, qn, qc, qi, qr,
                               qs, qg, Pr, Ps, Pg,
                               S_micro, qsatt,
                               connijk, nelem, ngl, 
                               coords,
                               max_level)
    ips         = KernelAbstractions.zeros(CPU(), TInt, ngl * ngl * ngl)
    # 2026-11-08: the refine threshold was hard-coded at 1e-4 kg/kg. DBG_AMR_TOL makes it tunable so the
    # thin high-level cloud (qn ~ 1e-6) can also be refined. Default unchanged (1e-4).
    tol         = parse(Float64, get(ENV, "DBG_AMR_TOL", "1e-4"))
    # mesh.coords is 3 x npoin on this branch (npoin x 3 in the v2 code this came from)
    rowmajor    = size(coords, 1) == 3 && size(coords, 2) != 3
    x           = rowmajor ? coords[1,:] : coords[:,1]
    y           = rowmajor ? coords[2,:] : coords[:,2]
    z           = rowmajor ? coords[3,:] : coords[:,3]

    for iel = 1:nelem
        m = 1
        for i = 1:ngl
            for j = 1:ngl
                for k = 1:ngl
                    ips[m] = connijk[iel, i, j, k]
                    m += 1
                end
            end
        end
        # @info q[ips,4] - qe[ips,4]
        qn_el      = qn[ips]
        z_el       = z[ips]
        # Element-centre height. The region tests below used to be `all(z_el .< 6000)`
        # and `all(z_el .>= 6000)`: an element whose nodes straddle a threshold
        # satisfied NEITHER, so once a cloud had refined it, no branch could ever
        # coarsen it -- a thin refined line left at the threshold for the rest of
        # the run. A single centre height makes the two regions exhaustive.
        zc         = sum(z_el) / length(z_el)
        # DBG_AMR_FORCE=1 (test): refine x < 0, z < 6 km to max_level at the first AMR call, keep it
        if GIGALES_AMR_FORCE
            x_el = x[ips]
            if GIGALES_AMR_FORCE_BOX
                y_el = y[ips]; bx = GIGALES_AMR_BOX
                inbox = all(x_el .>= bx[1]) && all(x_el .<= bx[2]) && all(y_el .>= bx[3]) &&
                        all(y_el .<= bx[4]) && all(z_el .>= bx[5]) && all(z_el .<= bx[6])
                adapt_flags[iel] = (inbox && old_ad_lvl[iel] < max_level) ? refine_flag : nothing_flag
                continue
            end
            inz = GIGALES_AMR_FORCE_BLOB ? (all(z_el .>= 500.0) && all(z_el .<= 3000.0)) : all(z_el .< 6000.0)
            if all(x_el .<= 0.0) && inz
                adapt_flags[iel] = old_ad_lvl[iel] < max_level ? refine_flag : nothing_flag
            else
                adapt_flags[iel] = nothing_flag
            end
            continue
        end
        # Height-zone ladder (100 km deck): keep every element at the background level of
        # its height band, and refine cloud-bearing elements to max_level below the
        # deep-convection cap. Cloud-free elements coarsen back to the background when the
        # cloud decays; elements that ended up below the background (e.g. after a
        # balance-driven coarsen) refine back to it.
        z_l0   = GIGALES_ZL0 > 0.0 ? GIGALES_ZL0 : Float64(inputs[:zsponge])
        target = _gigales_bg_level(zc, z_l0)
        if zc < GIGALES_ZCONVTOP
            if any(qn_el .> tol)
                if GIGALES_AMR_WMIN > 0.0 &&
                   any(abs.(q[4, ips] ./ q[1, ips]) .> GIGALES_AMR_WMIN)
                    target = max(target, max_level)            # active convective core
                else
                    target = max(target, GIGALES_AMR_CLOUD_LVL) # dense cloud / anvil
                end
            end
        elseif zc < GIGALES_AMR_CIRRUS_TOP
            if any(qn_el .> GIGALES_AMR_CIRRUS_TOL)
                target = max(target, GIGALES_AMR_CLOUD_LVL)     # thin cirrus layer
            end
        end
        adapt_flags[iel] = old_ad_lvl[iel] < target ? refine_flag :
                           old_ad_lvl[iel] > target ? coarsen_flag : nothing_flag
    end
end

function user_get_preadapt_flags!(adapt_flags, inputs, mesh, old_ad_lvl, connijk, nelem, ngl, max_level)

    # DBG_AMR_FORCE=box with DBG_PREADAPT=n: level 1 below 6 km as usual, and the elements
    # lying wholly inside DBG_AMRBOX refined to n at setup (no AMR rebuilds needed to get there)
    if GIGALES_AMR_FORCE_BOX
        bx = GIGALES_AMR_BOX
        for iel = 1:nelem
            xs = Float64[]; ys = Float64[]; zs = Float64[]
            for i = 1:ngl, j = 1:ngl, k = 1:ngl
                ip = connijk[iel, i, j, k]; push!(xs, mesh.x[ip]); push!(ys, mesh.y[ip]); push!(zs, mesh.z[ip])
            end
            inbox = all(xs .>= bx[1]) && all(xs .<= bx[2]) && all(ys .>= bx[3]) && all(ys .<= bx[4]) &&
                    all(zs .>= bx[5]) && all(zs .<= bx[6])
            low = maximum(zs) <= 6000.0
            adapt_flags[iel] = (inbox && old_ad_lvl[iel] < max_level) || (low && old_ad_lvl[iel] < 1) ? refine_flag : nothing_flag
        end
        return nothing
    end

    for iel = 1:nelem
        if GIGALES_PRE_ZALL > 0.0            # uniform: level max_level below DBG_PREADAPT_ZALL
            zt = -Inf
            for i = 1:ngl, j = 1:ngl, k = 1:ngl
                zt = max(zt, mesh.z[connijk[iel, i, j, k]])
            end
            adapt_flags[iel] = (zt <= GIGALES_PRE_ZALL + 1.0 && old_ad_lvl[iel] < max_level) ? refine_flag : nothing_flag
            continue
        end
        if GIGALES_PRE_Z2 > 0.0              # level 2 below DBG_PREADAPT_Z2, 1 below 6 km, 0 above
            zt = -Inf
            for i = 1:ngl, j = 1:ngl, k = 1:ngl
                zt = max(zt, mesh.z[connijk[iel, i, j, k]])
            end
            target = zt <= GIGALES_PRE_Z2 + 1.0 ? 2 : zt < 6000.0 ? 1 : 0
            adapt_flags[iel] = old_ad_lvl[iel] < target ? refine_flag : nothing_flag
            continue
        end
        # Height-zone ladder: refine each element to the background level of its band,
        # judged by the element-CENTRE height (a single zc makes the bands exhaustive --
        # the old per-node `z < 6000` loop let the last node decide, which left elements
        # straddling a threshold in whichever band their last node happened to fall in).
        zc = 0.0
        for i = 1:ngl, j = 1:ngl, k = 1:ngl
            zc += mesh.z[connijk[iel, i, j, k]]
        end
        zc /= ngl * ngl * ngl
        z_l0   = GIGALES_ZL0 > 0.0 ? GIGALES_ZL0 : Float64(inputs[:zsponge])
        target = _gigales_bg_level(zc, z_l0)
        adapt_flags[iel] = old_ad_lvl[iel] < target ? refine_flag : nothing_flag
    end
    
end
