# Measure height above each terrain column when it belongs to a single rank.
function sgs_wall_distance(mesh, inputs, comm)
    coords = Array(mesh.coords)
    dim = mesh.SD isa NSD_3D ? 3 : 2
    z = @view coords[dim, :]
    if get(inputs, :lwarp, false) && (get(inputs, :lxy_partition, false) || MPI.Comm_size(comm) == 1)
        column(i) = ntuple(k -> round(coords[k, i]; digits=3), dim - 1)
        surface = Dict{NTuple{dim-1,eltype(coords)},eltype(coords)}()
        for i in eachindex(z)
            key = column(i)
            surface[key] = min(get(surface, key, z[i]), z[i])
        end
        distance = [z[i] - surface[column(i)] for i in eachindex(z)]
    else
        if get(inputs, :lwarp, false) && MPI.Comm_rank(comm) == 0
            @warn "Split terrain columns use height above the domain floor for SGS wall damping."
        end
        floor_z = MPI.Allreduce(minimum(z; init=Inf), MPI.MIN, comm)
        distance = z .- floor_z
    end

    # A nonzero wall-node height keeps the MOST surface coupled to the interior.
    z1 = MPI.Allreduce(minimum((h for h in distance if h > 0); init=Inf), MPI.MIN, comm)
    fraction = Float64(get(inputs, :wall_zfloor_frac, 0.5))
    isfinite(z1) && (distance .= max.(distance, fraction * z1))
    return distance
end

function params_setup(sem,
                      qp::St_SolutionVars,
                      inputs::Dict,
                      OUTPUT_DIR::String,
                      T,
                      tspan = [T(inputs[:tinit]), T(inputs[:tend])];
                      coupling = nothing)
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    println_rank(" # Build arrays and params ................................ "; msg_rank = rank, suppress = sem.mesh.msg_suppress)
    if rank == 0 && tspan[1] == T(inputs[:tinit])
        @info " " inputs[:ode_solver] inputs[:tinit] inputs[:tend] inputs[:Δt]
    elseif rank == 0 && tspan[1] != T(inputs[:tinit])
        @info " " tspan[1] tspan[end]
    end

    backend = inputs[:backend]
    # JEXPRESSO_DEV_STORAGE=1 (:storage_backend => CUDABackend(), user_inputs.jl):
    # the arrays the host only READS live on the GPU, everything the host mutates
    # stays on `backend`.  Only allocate_SamMicrophysics is switched over: it is
    # re-uploaded on every device rhs call (rhs_device.jl `_gpu_rhs_inviscid!`),
    # while u/uaux/RHS/rhs_el/vaux/filter/nc arrays are written by host code every
    # step (the per-step host filter owns uaux, the DSS the nc arrays).
    sb = get(inputs, :storage_backend, backend)
    if sb !== backend && rank == 0
        println(" # storage_backend = ", sb, " (JEXPRESSO_DEV_STORAGE=1): microphysics on the device")
    end
    _amrt!("  params_setup: entry")
    
    uODE = allocate_uODE(sem.mesh.SD,
                         sem.mesh.npoin,
                         T, backend;
                         neqs=qp.neqs)
    
    rhs    = allocate_rhs(sem.mesh.SD,
                          sem.mesh.nelem,
                          sem.mesh.npoin,
                          sem.mesh.ngl,
                          T, backend;
                          neqs=qp.neqs)
    
    fluxes = allocate_fluxes(sem.mesh.SD,
                             sem.mesh.npoin,
                             sem.mesh.ngl,
                             T, backend;
                             neqs=qp.neqs)

    fijk   = allocate_fijk(sem.mesh.SD,
                           sem.mesh.ngl,
                           T, backend;
                           neqs=qp.neqs)

    ∇f     = allocate_∇f(sem.mesh.SD,
                         sem.mesh.nelem,
                         sem.mesh.ngl,
                         T, backend;
                         neqs=qp.neqs)
    
    gpuAux = allocate_gpuAux(sem.mesh.SD,
                             sem.mesh.nelem,
                             sem.mesh.nedges_bdy,
                             sem.mesh.nfaces_bdy,
                             sem.mesh.ngl,
                             T, backend;
                             neqs=qp.neqs)

    gpuMoist = allocate_gpuMoist(sem.mesh.SD,
                             sem.mesh.npoin,
                             sem.mesh.nelem,
                             sem.mesh.ngl,
                             T, backend, inputs[:lmoist];
                             neqs=qp.neqs)

    _amrt!("  params alloc: uODE, rhs, fluxes, fijk, gpu aux")
    ncf_arrays = allocate_ncfArrays(sem.mesh.SD,
                                    sem.mesh.num_ncf_pg,
                                    sem.mesh.num_ncf_cg,
                                    sem.mesh.ngl,
                                    T, backend;
                                    neqs=qp.neqs)

    _amrt!("  params alloc: nc arrays")
    if inputs[:lvisc] == true && inputs[:visc_model] != AV()
        viscsgs = allocate_visc(sem.mesh.SD, sem.mesh.nelem, sem.mesh.npoin, sem.mesh.ngl, T, backend; neqs=qp.neqs)
    else
        viscsgs = allocate_visc(sem.mesh.SD, 1, 1, 1, T, backend; neqs=1)
    end
    u            = uODE.u
    uaux         = uODE.uaux
    vaux         = uODE.vaux
    utmp         = uODE.utmp
    fluxaux      = uODE.fluxaux
    F            = fluxes.F
    G            = fluxes.G
    H            = fluxes.H
    S            = fluxes.S
    fijk         = fijk.fijk
    ∇f_el        = ∇f.∇f_el
    RHS          = rhs.RHS
    RHS_visc     = rhs.RHS_visc
    rhs_el       = rhs.rhs_el
    rhs_diff_el  = rhs.rhs_diff_el
    rhs_diffξ_el = rhs.rhs_diffξ_el
    rhs_diffη_el = rhs.rhs_diffη_el
    rhs_diffζ_el = rhs.rhs_diffζ_el
    μsgs         = viscsgs.μ
    μ_max        = viscsgs.μ_max
    # per-call scratch of the DG surface term (St_dg_scratch, dg_fluxes.jl);
    # 1-sized under any discretization but DiscGal
    dg_scratch   = allocate_dg_scratch(sem.AD, sem.mesh.ngl, qp.neqs, size(uaux, 2), T)

    rhs_el_tmp   = rhs.rhs_el_tmp
    
    #------------------------------------------------------------------------------------
    # non conforming faces arrays and mpi cache
    #------------------------------------------------------------------------------------
    q_el      = ncf_arrays.q_el
    q_el_pro  = ncf_arrays.q_el_pro 
    q_ghost_p = ncf_arrays.q_ghost_p 
    q_ghost_c = ncf_arrays.q_ghost_c 
    # mpi cache for ncf
    # JEXPRESSO_CANON_GHOST=1: replace periodic-image parent ids by the parent ranks' own ids.
    # OFF by default: on P60L3 (10-22) it made the periodic nc faces unstable (a 4 K, 10-18 m/s
    # near-surface hot spot at the y-periodic corner from t = 2700 s); the mainline code is
    # consistent with the image ids as they are.
    get(ENV, "JEXPRESSO_CANON_GHOST", "0") == "1" && canonical_ghost_gids!(sem.mesh, comm)
    _amrt!("  params alloc: visc arrays")
    cache_ghost_p = SendReceiveCache(comm, @view(q_ghost_p[:, 1]), sem.mesh.pgip_owner)
    cache_ghost_c = SendReceiveCache(comm, q_ghost_c, sem.mesh.cgip_owner)
    _amrt!("  params alloc: ghost send/receive caches")
    #------------------------------------------------------------------------------------
    # boundary flux arrays
    #------------------------------------------------------------------------------------
    bdy_fluxes = allocate_bdy_fluxes(sem.mesh.SD,
                          sem.mesh.nfaces_bdy,
                          sem.mesh.nedges_bdy,
                          sem.mesh.npoin,
                          sem.mesh.ngl,
                          T, backend;
                          neqs=qp.neqs)
    
    F_surf = bdy_fluxes.F_surf
    S_face = bdy_fluxes.S_face
    S_flux = bdy_fluxes.S_flux
    #------------------------------------------------------------------------------------
    # GPU arrays
    #------------------------------------------------------------------------------------
    flux_gpu       = gpuAux.flux_gpu
    source_gpu     = gpuAux.source_gpu
    qbdy_gpu       = gpuAux.qbdy_gpu
    uprimitive     = fluxes.uprimitive
    flux_micro     = gpuMoist.flux_micro
    source_micro   = gpuMoist.source_micro
    adjusted       = gpuMoist.adjusted
    Pm             = gpuMoist.Pm
    #------------------------------------------------------------------------------------
    # filter arrays
    #------------------------------------------------------------------------------------
    filter = allocate_filter(sem.mesh.SD, sem.mesh.nelem, sem.mesh.npoin, sem.mesh.ngl, T, backend; neqs=qp.neqs, lfilter=inputs[:lfilter], ladapt=inputs[:ladapt])
    fy_t   = transpose(sem.fy)
    fz_t   = transpose(sem.fz)
    q_t    = filter.q_t
    q_ti   = filter.q_ti
    q_tij  = filter.q_tij
    fqf    = filter.fqf
    b      = filter.b
    B      = filter.B

    #------------------------------------------------------------------------------------  
    # B.C. arrays
    #------------------------------------------------------------------------------------
    gradu    = KernelAbstractions.zeros(backend, T, 2, 1, 1)
    ubdy     = KernelAbstractions.zeros(backend, T, Int64(qp.neqs))
    bdy_flux = KernelAbstractions.zeros(backend, T, Int64(qp.neqs),1)    

    #------------------------------------------------------------------------------------
    # Some domain parameters
    #------------------------------------------------------------------------------------
    xmax = sem.mesh.xmax; xmin = sem.mesh.xmin
    ymax = sem.mesh.ymax; ymin = sem.mesh.ymin
    zmax = sem.mesh.zmax; zmin = sem.mesh.zmin
        
    #------------------------------------------------------------------------------------
    # Laguerre arrays
    #------------------------------------------------------------------------------------
    if ( sem.mesh.lLaguerre ||
        inputs[:llaguerre_1d_right] == true   ||
        inputs[:llaguerre_1d_left]  == true )
        
        rhs_lag = allocate_rhs_lag(sem.mesh.SD,
                                   sem.mesh.nelem_semi_inf,
                                   sem.mesh.npoin,
                                   sem.mesh.ngl,
                                   sem.mesh.ngr,
                                   T,
                                   backend;
                                   neqs = qp.neqs)


        fluxes_lag = allocate_fluxes_lag(sem.mesh.SD,
                                         sem.mesh.ngl,
                                         sem.mesh.ngr,
                                         T,
                                         backend;
                                         neqs = qp.neqs)

        filter_lag =  allocate_filter_lag(sem.mesh.SD,
                                          sem.mesh.nelem_semi_inf,
                                          sem.mesh.npoin,
                                          sem.mesh.ngl,
                                          sem.mesh.ngr,
                                          T,
                                          backend;
                                          neqs = qp.neqs,
                                          lfilter = inputs[:lfilter])

        gpuAux_lag = allocate_gpuAux_lag(sem.mesh.SD,
                                         sem.mesh.nelem_semi_inf,
                                         sem.mesh.nedges_bdy,
                                         sem.mesh.nfaces_bdy,
                                         sem.mesh.ngl,
                                         sem.mesh.ngr,
                                         T, backend;
                                         neqs=qp.neqs)

        

        RHS_lag          = rhs_lag.RHS_lag
        RHS_visc_lag     = rhs_lag.RHS_visc_lag
        rhs_el_lag       = rhs_lag.rhs_el_lag
        rhs_diff_el_lag  = rhs_lag.rhs_diff_el_lag
        rhs_diffξ_el_lag = rhs_lag.rhs_diffξ_el_lag
        rhs_diffη_el_lag = rhs_lag.rhs_diffη_el_lag
        rhs_diffζ_el_lag = rhs_lag.rhs_diffζ_el_lag
        
        F_lag            = fluxes_lag.F_lag
        G_lag            = fluxes_lag.G_lag
        H_lag            = fluxes_lag.H_lag
        S_lag            = fluxes_lag.S_lag
        uprimitive_lag   = fluxes_lag.uprimitive_lag
        
        flux_lag_gpu     = gpuAux_lag.flux_lag_gpu
        source_lag_gpu   = gpuAux_lag.source_lag_gpu
        qbdy_lag_gpu     = gpuAux_lag.qbdy_lag_gpu
        lag_side_n, lag_far_n = laguerre_bc_normals_gpu(sem.mesh, T, backend)
        
        fy_t_lag         = transpose(sem.fy_lag)
        q_t_lag          = filter_lag.q_t_lag
        q_ti_lag         = filter_lag.q_ti_lag
        fqf_lag          = filter_lag.fqf_lag
        b_lag            = filter_lag.b_lag
        B_lag            = filter_lag.B_lag
    end
    
    #------------------------------------------------------------------------------------
    # Allocate micophysics arrays
    #------------------------------------------------------------------------------------
    _amrt!("  params alloc: Laguerre / misc")
    mp = allocate_SamMicrophysics(sem.mesh.nelem, sem.mesh.npoin, sem.mesh.ngl, T, sb, sem.mesh.SD; lmoist=inputs[:lmoist])
    _amrt!("  params alloc: microphysics arrays")
    #------------------------------------------------------------------------------------
    # Allocate large scale tendencies arrays
    #------------------------------------------------------------------------------------
    LST = allocate_LargeScaleTendencies(sem.mesh.npoin, sem.mesh, inputs, T, backend; lLST=inputs[:LST])
    _amrt!("  params alloc: large-scale tendencies (files)")
    #------------------------------------------------------------------------------------
    # Allocate wall model arrays
    #------------------------------------------------------------------------------------
    # Allocated when the mesh has a "MOST" boundary (there is no input flag): CM_MOST! writes the
    # wall stress and surface fluxes into them, and the LES statistics read the MOST surface.
    inputs[:_has_most] = mesh_has_most_tag(sem.mesh)
    WM = allocate_Wall_model(sem.mesh.nfaces_bdy, sem.mesh.ngl, T, backend; lwall_model=inputs[:_has_most], lmoist=inputs[:lmoist])
    #------------------------------------------------------------------------------------
    # Allocate Thermodynamic params for bomex case
    #------------------------------------------------------------------------------------
    PhysConst = PhysicalConst{TFloat}()
    thermo_params = create_updated_TD_Parameters(PhysConst.potential_temperature_reference_pressure)
    # nelem/neqs/SD are read only by the DSGS allocator: DynSGS carries one
    # coefficient per ELEMENT plus neqs-long reduction buffers, and it returns
    # a closure struct only in 3D (in 1D/2D viscous_rhs_el! has its own DSGS
    # branch that never looks at params.sgs -- see sgsStructs.jl).
    _amrt!("params_setup: allocations (thermodynamic parameters)")
    sgs        = allocate_SGS(sem.mesh.npoin, TFloat, backend, PhysConst, inputs[:visc_model];
                              C_s   = inputs[:C_s],
                              nelem = sem.mesh.nelem,
                              neqs  = qp.neqs,
                              SD    = sem.mesh.SD,
                              C1    = get(inputs, :dsgs_C1, 1.0),
                              C2    = get(inputs, :dsgs_C2, 0.5))
    if sgs isa AbstractSGSModel
        sgs.lrichardson = get(inputs, :lrichardson, true)  # default true for SMAG/VREM
        sgs.ltheta_eqn  = !(haskey(inputs, :energy_equation) && inputs[:energy_equation] == "energy")
        # Turbulent Prandtl (energy/θ, ieq 5) and Schmidt (other scalars) numbers of SMAG/VREM:
        # scalar eddy diffusivity = μ_turb/(ρ Pr_t) or μ_turb/(ρ Sc_t). Default PhysConst values (0.7).
        haskey(inputs, :Pr_t) && (sgs.Pr_t = TFloat(inputs[:Pr_t]))
        haskey(inputs, :Sc_t) && (sgs.Sc_t = TFloat(inputs[:Sc_t]))
        sgs.lwall_damping = get(inputs, :lwall_damping, false)
        if sgs.lwall_damping
            distance = sgs_wall_distance(sem.mesh, inputs, comm)
            KernelAbstractions.copyto!(backend, sgs.zwall, TFloat.(distance))
        end
    end
    sgs_stress = zeros(TFloat, Int64(sem.mesh.npoin), 12)
    
    #------------------------------------------------------------------------------------
    # Populate solution arrays
    #------------------------------------------------------------------------------------
    if (sem.mesh.SD != NSD_1D()) && !(sem.mesh.lLaguerre)
        if rank == 0
            println(" # start conformity4ncf_q!")
        end
        g_dss_cache_qp = setup_assembler(sem.mesh.SD, qp.qn, sem.mesh.ip2gip, sem.mesh.gip2owner)
        conformity4ncf_q!(qp.qn, rhs_el_tmp, @view(utmp[:,:]), vaux,
                          g_dss_cache_qp,
                          sem.mesh.SD, 
                          sem.QT, sem.mesh.connijk,
                          sem.mesh, sem.matrix.Minv, 
                          sem.metrics.Je, sem.ω, sem.AD, 
                          q_el, q_el_pro,
                          cache_ghost_p, q_ghost_p,
                          cache_ghost_c, q_ghost_c,
                          sem.interp; ladapt=inputs[:ladapt], neqs=qp.neqs)
        conformity4ncf_q!(qp.qe, rhs_el_tmp, @view(utmp[:,:]), vaux, 
                          g_dss_cache_qp,
                          sem.mesh.SD, 
                          sem.QT, sem.mesh.connijk, 
                          sem.mesh, sem.matrix.Minv, 
                          sem.metrics.Je, sem.ω, sem.AD, 
                          q_el, q_el_pro,
                          cache_ghost_p, q_ghost_p,
                          cache_ghost_c, q_ghost_c,
                          sem.interp; ladapt=inputs[:ladapt], neqs=qp.neqs)
        #
        # Keep the reference pressure qe[:,end] consistent with the projected reference state.
        # The projection above averages qe[:,1:neqs] over all copies of a node (periodic images,
        # MPI copies, non-conforming faces). If copies carry different initial values and the
        # pressure column is left untouched, p' = P(q+qe) - qe[:,end] is nonzero at rest and its
        # gradient forces the flow. For periodic copies the root cause (mesh-generator coordinate
        # noise, ~1e-8 m) is removed by the coordinate unification in restructure4periodicity_*;
        # this step remains as a safeguard for the other kinds of copies:
        #  1) project the pressure column with the same operator (consistent to second order in
        #     any copy mismatch for EOS without explicit z dependence, e.g. dry P(ρ, ρθ));
        #  2) moist PERT: recompute qe[:,end] with the model's own saturation adjustment at zero
        #     perturbation (exactly what the RHS evaluates), so p' = 0 exactly at rest from t = 0.
        #
        conformity4ncf_q!(@view(qp.qe[:, end:end]), rhs_el_tmp, @view(utmp[:,:]), vaux,
                          g_dss_cache_qp,
                          sem.mesh.SD,
                          sem.QT, sem.mesh.connijk,
                          sem.mesh, sem.matrix.Minv,
                          sem.metrics.Je, sem.ω, sem.AD,
                          q_el, q_el_pro,
                          cache_ghost_p, q_ghost_p,
                          cache_ghost_c, q_ghost_c,
                          sem.interp; ladapt=inputs[:ladapt], neqs=1)
        if inputs[:lmoist] && sem.SOL_VARS_TYPE == PERT() && backend == CPU()
            reference_pressure_from_model_eos!(qp.qe, @view(sem.mesh.coords[end, :]), sem.mesh.npoin, sem.mesh.SD)  # same height as do_micro_physics!
        end
        MPI.Barrier(comm)
        if rank == 0
            println(" # end conformity4ncf_q!")
        end
    end
    
    # qe is final from here on, so this is where the SGS base-state θ gets
    # filled (see the flag and the long note further up, and the field's
    # comment in sgsStructs.jl). Computed once: qe is the static reference
    # state.
    if sgs isa AbstractSGSModel && sgs.lpert && inputs[:lrichardson] == true
        qe_h = Array(qp.qe)
        iθ   = sem.mesh.SD == NSD_3D() ? 5 : 4
        if size(qe_h, 2) >= iθ
            # A zero or absent reference ρ leaves the node at 0, which the
            # SGS_THETA_FLOOR guard in SGS.jl then reads as "no usable θ" and
            # answers with N² = 0 rather than with a division by it.
            θb = [qe_h[ip, 1] > 0.0 ? qe_h[ip, iθ] / qe_h[ip, 1] : 0.0
                  for ip = 1:sem.mesh.npoin]
            KernelAbstractions.copyto!(backend, sgs.theta_base, TFloat.(θb))
        elseif rank == 0
            @warn("PERT() with :lrichardson => true, but qe has no θ column " *
                  "($(size(qe_h,2)) < $iθ): N² would be built from the θ " *
                  "perturbation. Leaving the base state at zero, which the SGS " *
                  "θ floor turns into N² = 0 (no buoyancy correction).")
        end
    end

    for i=1:qp.neqs

        idx = (i-1)*sem.mesh.npoin
        u[idx+1:i*sem.mesh.npoin] = @view qp.qn[:,i]
        qp.qnm1[:,i] = @view(qp.qn[:,i])
        qp.qnm2[:,i] = @view(qp.qn[:,i])
        
    end
    deps  = KernelAbstractions.zeros(backend, T, 1,1)
    Δt    = inputs[:Δt]
    #if (backend == CPU())
    #    visc_coeff = zeros(TFloat, qp.neqs)
    #    if inputs[:lvisc]
    #        visc_coeff .= inputs[:μ]
    #    end
    #else
    if inputs[:lvisc]
        coeffs = zeros(TFloat, qp.neqs)
        if size(inputs[:μ]) > size(coeffs)
            coeffs .= inputs[:μ][1:qp.neqs]
        elseif size(inputs[:μ]) <= size(coeffs)
            coeffs .= inputs[:μ]
        end
        visc_coeff = KernelAbstractions.allocate(backend,TFloat, qp.neqs)
        KernelAbstractions.copyto!(backend,visc_coeff,coeffs)
    else
        visc_coeff = KernelAbstractions.allocate(backend, TFloat, 1)
        visc_coeff = [0.0]
    end

    # Per-element, per-equation DSGS viscosity buffer.
    #   μ_dsgs[iel, ieq] is filled by compute_dsgs_viscosity! every RHS
    #   call (allocation-free). For 1D E-form Marras gives a single μ
    #   shared by all equations; the same value is written to every
    #   column so the VTU / PNG output sees per-equation slots. For 2D
    #   θ-form the columns carry distinct per-equation indicators:
    #     [:,1] = ν_ρ (diagnostic, not applied)
    #     [:,2] = μ_ρu          [:,3] = μ_ρv
    #     [:,4] = κ_θ  (already scaled by Pr/(γ-1))
    #
    # In 3D the matrix is DIAGNOSTIC ONLY. What the RHS applies there comes
    # from sgs.μ_el through SGS_diffusion (the same path Smagorinsky takes),
    # and these columns just mirror that split so write_output.jl has a
    # mu_dsgs_<var> field per equation:
    #     [:,1]   = :μ[1]·μ/Sc_t          (0 with the usual :μ[1] = 0)
    #     [:,2:4] = :μ[ieq]·μ             momentum
    #     [:,5]   = :μ[5]·μ/Pr_t          θ
    ldsgs     = inputs[:lvisc] == true && inputs[:visc_model] == DSGS()
    ldsgs_mhd = inputs[:lvisc] == true && (inputs[:visc_model] == DSGS_MHD() || inputs[:visc_model] == DSGS_SW())
    # order of the residual sensor's backward difference (mod_inputs.jl,
    # :dsgs_bdf_order; 2 for the legacy sensor, which mod_inputs enforces)
    dsgs_k    = Int(get(inputs, :dsgs_bdf_order, 2))
    if ldsgs || ldsgs_mhd
        μ_dsgs       = KernelAbstractions.zeros(backend, TFloat,
                                                Int64(sem.mesh.nelem), Int64(qp.neqs))
        μ_dsgs_pnode = KernelAbstractions.zeros(backend, TFloat,
                                                Int64(sem.mesh.npoin), Int64(qp.neqs))
    else
        μ_dsgs       = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        μ_dsgs_pnode = KernelAbstractions.zeros(backend, TFloat, 1, 1)
    end

    # DynSGS-MHD extras.
    #
    # dsgs_qn/qnm1/qnm2 are the history (qⁿ, qⁿ⁻¹, qⁿ⁻²) the residual's time
    # derivative is built on (rhs.jl, _dsgs_stencil). They
    # exist separately from qp.qnm1/qnm2 because those are advanced on
    # every RK *stage* — fine as generic scratch, useless as a time
    # derivative. rhs! advances this pair exactly once per time step, and
    # dsgs_thist records when it last did. Both start at the initial state
    # so the very first residual is identically zero rather than 3q/(2Δt).
    #
    # dsgs_avg / dsgs_denom are the per-equation domain-reduction scratch,
    # preallocated so compute_dsgs_viscosity! stays allocation-free.
    if ldsgs || ldsgs_mhd
        # Shaped like qp.qn / uaux, NOT (npoin, neqs): uaux carries one
        # extra trailing column (pressure) beyond the neqs solution slots,
        # which is why qp.qnm1/qnm2 are allocated from dims1 too. Sizing
        # these to neqs makes `dsgs_qnm2 .= uaux` a DimensionMismatch.
        dsgs_qn   = KernelAbstractions.zeros(backend, TFloat,
                                             Int64(size(qp.qn,1)), Int64(size(qp.qn,2)))
        dsgs_qnm1 = KernelAbstractions.zeros(backend, TFloat,
                                             Int64(size(qp.qn,1)), Int64(size(qp.qn,2)))
        dsgs_qnm2 = KernelAbstractions.zeros(backend, TFloat,
                                             Int64(size(qp.qn,1)), Int64(size(qp.qn,2)))
        for i = 1:size(qp.qn,2)
            dsgs_qn[:,i]   = @view(qp.qn[:,i])
            dsgs_qnm1[:,i] = @view(qp.qn[:,i])
            dsgs_qnm2[:,i] = @view(qp.qn[:,i])
        end
        # :dsgs_bdf_order = k ≠ 2 (mod_inputs.jl). BDF-k needs qⁿ⁻³ … qⁿ⁻ᵏ as
        # well — dsgs_qhist[j] is qⁿ⁻⁽ʲ⁺²⁾, seeded like the three above — and
        # the kernels keep their three-term stencil wt[1]·q + wt[2]·qA + wt[3]·qB
        # because the history part of the difference, Σⱼ wⱼqⁿ⁻ʲ, is summed
        # into dsgs_hcomb first and handed to them with the weights (w₀, 1, 0)
        # (rhs.jl, _dsgs_bdf_combine!). BDF2 keeps its own path, so k = 2
        # allocates nothing here and runs exactly as before.
        dsgs_qhist = [copy(dsgs_qn) for _ in 1:max(0, dsgs_k - 2)]
        dsgs_hcomb = dsgs_k == 2 ? KernelAbstractions.zeros(backend, TFloat, 1, 1) :
                                   KernelAbstractions.zeros(backend, TFloat,
                                                            Int64(size(qp.qn,1)), Int64(size(qp.qn,2)))
        dsgs_avg   = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))
        dsgs_denom = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))
        # Scratch of the kernels (allocation-free RHS): element mean/spread
        # of the local norms, global min/max per equation, per-node local
        # range and mesh function of the nodal form, and the element's nodal
        # coefficients gathered for the viscous expansion.
        dsgs_avg_e = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))
        dsgs_den_e = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))
        dsgs_qmin  = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))
        dsgs_qmax  = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))
        dsgs_nmin  = KernelAbstractions.zeros(backend, TFloat, Int64(sem.mesh.npoin), Int64(qp.neqs))
        dsgs_nmax  = KernelAbstractions.zeros(backend, TFloat, Int64(sem.mesh.npoin), Int64(qp.neqs))
        dsgs_hnod  = KernelAbstractions.zeros(backend, TFloat, Int64(sem.mesh.npoin))
        dsgs_Rnod  = KernelAbstractions.zeros(backend, TFloat, Int64(sem.mesh.npoin), Int64(qp.neqs))
        # reference element RHS (the residual is taken on the departure from qe)
        dsgs_rhs_ref = KernelAbstractions.zeros(backend, TFloat, size(rhs.rhs_el)...)
        dsgs_rhs_res = KernelAbstractions.zeros(backend, TFloat, size(rhs.rhs_el)...)
        dsgs_qe_flat = KernelAbstractions.zeros(backend, TFloat, Int64(sem.mesh.npoin*qp.neqs))
        dsgs_mnod  = KernelAbstractions.zeros(backend, TFloat, Int64(sem.mesh.npoin))
        ngl_       = Int64(sem.mesh.ngl)
        dsgs_μloc  = sem.mesh.SD == NSD_1D() ? KernelAbstractions.zeros(backend, TFloat, ngl_, Int64(qp.neqs)) :
                     sem.mesh.SD == NSD_2D() ? KernelAbstractions.zeros(backend, TFloat, ngl_, ngl_, Int64(qp.neqs)) :
                                               KernelAbstractions.zeros(backend, TFloat, ngl_, ngl_, ngl_, Int64(qp.neqs))
    else
        dsgs_qn    = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_qnm1  = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_qnm2  = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_qhist = typeof(dsgs_qn)[]
        dsgs_hcomb = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_avg   = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_denom = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_avg_e = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_den_e = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_qmin  = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_qmax  = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_nmin  = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_nmax  = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_hnod  = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_Rnod  = KernelAbstractions.zeros(backend, TFloat, 1, 1)
        dsgs_rhs_ref = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_rhs_res = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_qe_flat = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_mnod  = KernelAbstractions.zeros(backend, TFloat, 1)
        dsgs_μloc  = KernelAbstractions.zeros(backend, TFloat, 1, 1)
    end
    dsgs_thist = Ref{Float64}(-1.0e30)
    # How many states the history has committed. The BDF2 of (qⁿ, qⁿ⁻¹, qⁿ⁻²)
    # is a time derivative only once three DISTINCT states are in it: with the
    # history seeded from the initial condition it returns 0 on the first step
    # (so the residual is the whole flux divergence, i.e. the sensor reports a
    # fully unresolved field and ν jumps to its cap on a smooth initial
    # condition — measured on problems/MHD/smoothVortex) and 1.5·∂ₜq on the
    # second. rhs.jl counts the rotations here and holds the residual at zero
    # until the stencil means something.
    dsgs_nhist = Ref{Int}(0)
    # stage stencil of the residual's time derivative (rhs.jl, _dsgs_stencil)
    dsgs_wt    = Ref{NTuple{3,Float64}}((0.0, 0.0, 0.0))
    dsgs_stage = Ref{Bool}(false)
    # true while the stencil is the precombined BDF-k one (dsgs_hcomb, weights
    # (w₀, 1, 0)); set at every call by rhs.jl, read by _dsgs_stencil
    dsgs_hcomb_on = Ref{Bool}(false)
    dsgs_ref_done = Ref{Bool}(false)
    dsgs_have_ref = Ref{Bool}(false)
    dsgs_bdy_done  = Ref{Bool}(false)
    dsgs_legacy    = Ref{Bool}(get(inputs, :dsgs_sensor, "residual") == "legacy")
    # Scope of the DynSGS normalizing scales, from the single deck key
    # :dsgs_norms ("domain" default | "rank" | "element"); typed here so the
    # RHS call sites read a Bool, not a String in the inputs Dict.
    dsgs_global_norms = (get(inputs, :dsgs_norms, "domain") == "domain")::Bool
    dsgs_local_norms  = (get(inputs, :dsgs_norms, "domain") == "element")::Bool
    dsgs_bdy_pairs = NTuple{4,Int}[]

    # Per-equation scratch the 2D DSGS path uses to pack the
    # per-element coefficient before calling _expansion_visc!:
    #   visc_coeff_dsgs[1] = 0                          (mass)
    #   visc_coeff_dsgs[2..end-1] = μ_dsgs[iel]         (momentum)
    #   visc_coeff_dsgs[end]      = Pr/(γ-1)·μ_dsgs[iel] (energy/θ)
    visc_coeff_dsgs = KernelAbstractions.zeros(backend, TFloat, Int64(qp.neqs))

    # setup timer
    timers = Dict{String, MPIFunctionTimer}()

    # LES statistics z-level cache (computed once, shared across timesteps)
    nprofiles        = length(inputs[:lesprofile_vars])
    nstress          = length(inputs[:lesstress_vars])
    _amrt!("params_setup: SGS, conformity, qe, visc, DynSGS")
    les_stat_cache    = build_les_stat_cache(sem.mesh, nprofiles, nstress, TFloat, backend)
    les_cross_section = build_les_cross_section(sem.mesh, nprofiles, nstress, TFloat)
    les_bottom_cache  = build_les_bottom_cache(sem.mesh, sem.metrics, inputs)

    # Non-conforming (hanging) facets anywhere in the partitioned mesh? Only then do the
    # non-conforming gather/scatter and the conformity projection in rhs! have work to do.
    # With :ladapt => true on a mesh that was never refined there are none, the projection
    # is the identity, and skipping it saves a global DSS per RK stage.
    lnc_facets = (inputs[:ladapt] == true) && any_nonconforming_facets(sem.mesh)

    #------------------------------------------------------------------------------------
    # Populate params tuple to carry global arrays and constants around
    #------------------------------------------------------------------------------------
    #------------------------------------------------------------------------------------
    # Dirichlet constraints inferred from user_bc_dirichlet! (1D/2D/3D, CPU, continuous
    # Galerkin; see bc_constraints.jl), including meshes with semi-infinite Laguerre
    # elements in 1D and 2D. DG, GPU runs and periodic 1D keep the legacy path
    # (bc_cons = nothing).
    #------------------------------------------------------------------------------------
    bc_cons = nothing
    if backend == CPU() && sem.AD isa ContGal &&
        !(sem.mesh.SD == NSD_1D() && inputs[:lperiodic_1d])
        bc_cons = build_bc_constraints(sem.mesh, sem.metrics, qp.qn, qp.qe, inputs, qp.neqs,
                                       xmin, xmax, ymin, ymax, zmin, zmax; t = tspan[1])
        nfix = MPI.Allreduce(length(bc_cons.fix_ip), MPI.SUM, comm)
        nnp  = MPI.Allreduce(length(bc_cons.np_ip), MPI.SUM, comm)
        println_rank(" # Dirichlet constraints: $(nfix) (node, component) value constraints, $(nnp) no-penetration nodes (incl. copies)"; msg_rank = rank, suppress = sem.mesh.msg_suppress)
    end

    if (sem.mesh.lLaguerre ||
        inputs[:llaguerre_1d_right] || inputs[:llaguerre_1d_left])
        g_dss_cache = setup_assembler(sem.mesh.SD, RHS, sem.mesh.ip2gip, sem.mesh.gip2owner)
        params = (backend, T, F, G, H, S,
                  uaux, vaux, utmp, fluxaux,
                  ubdy, gradu, bdy_flux, #for B.C.
                  rhs_el, rhs_diff_el, rhs_el_tmp,
                  rhs_diffξ_el, rhs_diffη_el,rhs_diffζ_el, μ_max,
                  uprimitive,
                  flux_gpu, source_gpu, qbdy_gpu,
                  q_t, q_ti, q_tij, fqf, b, B,
                  q_t_lag, q_ti_lag, fqf_lag, b_lag, B_lag,
                  flux_lag_gpu, source_lag_gpu,
                  qbdy_lag_gpu, lag_side_n, lag_far_n,
                  RHS, RHS_visc,
                  F_lag, G_lag, S_lag, 
                  F_surf, S_face, S_flux, M_surf_inv = sem.matrix.M_surf_inv, M_edge_inv = sem.matrix.M_edge_inv,
                  rhs_el_lag,
                  rhs_diff_el_lag,
                  rhs_diffξ_el_lag, rhs_diffη_el_lag,
                  RHS_lag, RHS_visc_lag, uprimitive_lag, 
                  SD=sem.mesh.SD, sem.QT, sem.CL, sem.AD,
                  sem.SOL_VARS_TYPE, sem.volume_flux,
                  neqs=qp.neqs,
                  sem.mesh,
                  sem.connijk_original, sem.poin_in_bdy_face_original, sem.x_original, sem.y_original, sem.z_original,
		  basis=sem.basis[1], basis_lag = sem.basis[2],
                  ω = sem.ω[1], ω_lag = sem.ω[2],
                  metrics = sem.metrics[1], metrics_lag = sem.metrics[2], 
                  inputs, VT = inputs[:visc_model], visc_coeff, μ_dsgs, μ_dsgs_pnode, visc_coeff_dsgs,
                  dsgs_qn, dsgs_qnm1, dsgs_qnm2, dsgs_avg, dsgs_denom, dsgs_thist, dsgs_nhist, dsgs_wt, dsgs_stage,
                  dsgs_bdf_order = dsgs_k, dsgs_qhist, dsgs_hcomb, dsgs_hcomb_on,
                  dsgs_avg_e, dsgs_den_e, dsgs_qmin, dsgs_qmax, dsgs_nmin, dsgs_nmax, dsgs_hnod, dsgs_Rnod, dsgs_mnod, dsgs_μloc, dsgs_rhs_ref, dsgs_rhs_res, dsgs_qe_flat, dsgs_ref_done, dsgs_have_ref, dsgs_bdy_done, dsgs_bdy_pairs, dsgs_legacy, dsgs_global_norms, dsgs_local_norms,
                  WM,
                  sem.matrix.M, sem.matrix.Minv, g_dss_cache=g_dss_cache, tspan,
                  Δt, deps, xmax, xmin, ymax, ymin, zmin, zmax,
                  qp, mp, sem.fx, sem.fy, fy_t, sem.fy_lag, fy_t_lag, sem.fz, fz_t, laguerre=true,
                  les_stat_cache,
                  les_cross_section,
                  les_bottom_cache,
                  sgs,
                  sgs_stress,
                  timers,
                  bc_cons = bc_cons,
                  lnc_facets,
                  dg_scratch,
                  coupling = coupling)

    else
        g_dss_cache = setup_assembler(sem.mesh.SD, RHS, sem.mesh.ip2gip, sem.mesh.gip2owner)
        
        params = (backend,
                  T, inputs,
                  uaux, vaux, utmp, fluxaux,
                  ubdy, gradu, bdy_flux,
                  RHS, RHS_visc,
                  fijk, ∇f_el,
                  rhs_el, rhs_diff_el, rhs_el_tmp,
                  rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el, μ_max,
                  uprimitive,
                  F, G, H, S,
                  F_surf, S_face, S_flux, M_surf_inv = sem.matrix.M_surf_inv, M_edge_inv = sem.matrix.M_edge_inv,
                  flux_gpu, source_gpu, qbdy_gpu,
                  flux_micro, source_micro, adjusted, Pm,
                  q_el, q_el_pro, q_ghost_p, q_ghost_c,
                  cache_ghost_p, cache_ghost_c,
                  q_t, q_ti, q_tij, fqf, b, B,
                  SD=sem.mesh.SD, sem.QT, sem.CL, sem.AD,
                  sem.SOL_VARS_TYPE, sem.volume_flux,
                  neqs=qp.neqs,
                  sem.connijk_original, sem.poin_in_bdy_face_original, sem.x_original, sem.y_original, sem.z_original,
                  sem.basis, sem.ω, sem.mesh, sem.metrics,
                  thermo_params, VT = inputs[:visc_model], visc_coeff, μ_dsgs, μ_dsgs_pnode, visc_coeff_dsgs,
                  dsgs_qn, dsgs_qnm1, dsgs_qnm2, dsgs_avg, dsgs_denom, dsgs_thist, dsgs_nhist, dsgs_wt, dsgs_stage,
                  dsgs_bdf_order = dsgs_k, dsgs_qhist, dsgs_hcomb, dsgs_hcomb_on,
                  dsgs_avg_e, dsgs_den_e, dsgs_qmin, dsgs_qmax, dsgs_nmin, dsgs_nmax, dsgs_hnod, dsgs_Rnod, dsgs_mnod, dsgs_μloc, dsgs_rhs_ref, dsgs_rhs_res, dsgs_qe_flat, dsgs_ref_done, dsgs_have_ref, dsgs_bdy_done, dsgs_bdy_pairs, dsgs_legacy, dsgs_global_norms, dsgs_local_norms,
                  sem.matrix.M, sem.matrix.Minv, g_dss_cache=g_dss_cache,
                  tspan, Δt, xmax, xmin, ymax, ymin, zmin, zmax,
                  WM,
                  phys_grid = sem.phys_grid,
                  atmos_data = sem.atmos_data,
                  qp, mp, LST, sem.fx, sem.fy, fy_t, sem.fz, fz_t, laguerre=false,
                  les_stat_cache,
                  les_cross_section,
                  les_bottom_cache,
                  sgs,
                  sgs_stress,
                  OUTPUT_DIR,
                  timers,
                  sem.interp, sem.project, sem.nparts, sem.distribute,
                  bc_cons = bc_cons,
                  lnc_facets,
                  dg_scratch,
                  coupling = coupling)
    end

    #------------------------------------------------------------------------------------
    # HEVI: the vertical implicit operator reads the mesh, the metrics, the
    # basis and the reference state off `params`, so it can only be built once
    # `params` exists -- and it has to live ON `params`, because the integrator
    # reaches it as `p.hevi`. NamedTuple merge makes a new object; that happens
    # exactly once, here.
    #
    # Built eagerly rather than on first use: setup does global reductions and
    # an all-to-all, and putting a collective behind a lazily-taken branch is
    # how a run deadlocks on the rank that took the other one.
    #------------------------------------------------------------------------------------
    if hevi_enabled(inputs)
        if sem.mesh.SD != NSD_3D()
            error("HEVI is 3D only; this case is $(typeof(sem.mesh.SD)). ",
                  "Use an explicit integrator, or drop :lhevi / :ode_solver => HEVI_ARK.")
        elseif backend != CPU()
            error("HEVI has no GPU path: the column solve is a LAPACK banded LU on the ",
                  "host, and the gather/scatter moves host arrays. Run with CPU(), or ",
                  "use an explicit integrator on the GPU.")
        end
        params = merge(params, (hevi = build_hevi(params, inputs),))
    end

    #------------------------------------------------------------------------------------
    # IMEX3D: same story as HEVI, and for the same reasons -- the 3D acoustic
    # operator, its column preconditioner and the Krylov workspace all read the
    # mesh, the metrics, the basis and the reference state off `params`, and the
    # integrator reaches them as `p.imex`.
    #
    # Eagerly, not lazily: setup does global reductions, an all-to-all and (with
    # :imex_verify on) a full Krylov solve. Putting collectives behind a lazily
    # taken branch is how a run deadlocks on the rank that took the other one.
    #------------------------------------------------------------------------------------
    if imex3d_enabled(inputs)
        if sem.mesh.SD != NSD_3D()
            error("IMEX3D is 3D only; this case is $(typeof(sem.mesh.SD)). ",
                  "Use an explicit integrator, or drop :limex / :ode_solver => IMEX_ARK.")
        elseif backend != CPU()
            error("IMEX3D has no GPU path: the column preconditioner is a LAPACK banded ",
                  "LU on the host and the gather/scatter moves host arrays. Run with ",
                  "CPU(), or use an explicit integrator on the GPU.")
        end
        _amrt!("params_setup: les caches, assembler, params tuple")
        params = merge(params, (imex = build_imex3d(params, inputs),))
        _amrt!("params_setup: build_imex3d (columns, 3D operator, Schur)")
    end

    # SPLIT_EXPLICIT: same story as HEVI -- the fast operator reads the mesh,
    # the metrics, the basis and the reference state off `params`, and the
    # integrator reaches it as `p.substep`.
    if inputs[:ode_solver] isa SPLIT_EXPLICIT
        if sem.mesh.SD != NSD_3D()
            error("SPLIT_EXPLICIT is 3D only; this case is $(typeof(sem.mesh.SD)).")
        elseif backend != CPU()
            error("SPLIT_EXPLICIT has no GPU path.")
        end
        params = merge(params, (substep = build_substep(params, inputs, inputs[:Δt]),))
    end

    println_rank(" # Build arrays and params ................................ DONE"; msg_rank = rank, suppress = sem.mesh.msg_suppress)

    return params, u
    
end
