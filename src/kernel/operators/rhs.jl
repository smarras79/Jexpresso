# FILTER_IN_RHS: the CG filter is normally applied to the state handed to rhs!,
# i.e. once per explicit stage. The IMEX/HEVI ARK stepper turns this off and
# filters once per STEP instead (ark.jl, ark_step_filter!): filtering a stage
# value in place after its implicit solve makes the re-evaluated f_imp differ
# from the one the solve used by A*(F(U)-U) -- the acoustic operator on the
# filtered-out modes -- a stiff error injected explicitly every stage, which
# destabilised GIGALES (energy eq, mu 0.15) in the stratosphere.
const FILTER_IN_RHS = Ref(true)

# Jexpresso.jl only does `using CUDA` when a device path is switched on
# (JEXPRESSO_SCHUR_GPU / JEXPRESSO_FILTER_GPU), and this file is included long
# before that conditional.  On a plain CPU run the module therefore has no
# `CUDA` binding, and a bare `x isa CUDA.CuArray` throws UndefVarError the first
# time rhs! runs -- which is what turned every CI case red once the device layer
# landed.  Resolve the name at run time and short-circuit: without CUDA loaded
# the device branch is unreachable anyway.
@inline _is_cuda_array(x) = isdefined(@__MODULE__, :CUDA) && x isa CUDA.CuArray

# PERF: `using Distributions` removed — the file never references
# Distributions.* (the few random draws use Base.rand directly).
# Distributions pulls in StatsBase / StatsFuns / SpecialFunctions and
# adds ~100 MB to the per-rank startup baseline for nothing.
using StaticArrays

# Float64 to match the Float64 arithmetic inside user_source! / user_flux! /
# add_micro_precip_sources!. With Float32 here, every const-field access
# inside those callbacks triggered Float32->Float64 promotion in the inner
# loop, breaking inference in a few spots. sm/alyacouple-merge uses Float64.
const PHYS_CONST = PhysicalConst{Float64}()
const MicroConst = MicrophysicalConst{Float64}()

function RHStoDU!(du, RHS, neqs, npoin)
    # Scalar (not range/@view) assignment so `du` can be an
    # OrdinaryDiffEq low-storage RK ArrayFuse, which only supports
    # setindex!(::ArrayFuse, v, ::Int) - not range setindex!. Range
    # form was incompatible with FullSpecialize'd ODEProblem and also
    # less cache-friendly than the straight scalar loop. RHS keeps
    # its [npoin, neqs] layout.
    for i=1:neqs
        idx = (i-1)*npoin
        for j=1:npoin
            du[idx+j] = RHS[j,i]
        end
    end
end

function u2uaux!(uaux, u, neqs, npoin)
    for i=1:neqs
        idx = (i-1)*npoin
        uaux[:,i] = view(u, idx+1:i*npoin)
    end
    
end


function uaux2u!(u, uaux, neqs, npoin)

    for i=1:neqs
        idx = (i-1)*npoin
        for j=1:npoin
            u[idx+j] = uaux[j,i]
        end
    end
    
end

function micro2rhs!(rhs,dhldt,dqtdt,dqpdt,::NSD_2D)

    @view(rhs[:,:,:,4]) .= @view(rhs[:,:,:,4]) .- @view(dhldt[:,:,:])
    @view(rhs[:,:,:,5]) .= @view(rhs[:,:,:,5]) .+ @view(dqtdt[:,:,:])
    @view(rhs[:,:,:,6]) .= @view(rhs[:,:,:,6]) .+ @view(dqpdt[:,:,:])

end


function micro2rhs!(rhs,dhldt,dqtdt,dqpdt,::NSD_3D)

    @view(rhs[:,:,:,:,5]) .= @view(rhs[:,:,:,:,5]) .- @view(dhldt[:,:,:,:])
    @view(rhs[:,:,:,:,6]) .= @view(rhs[:,:,:,:,6]) .+ @view(dqtdt[:,:,:,:])
    @view(rhs[:,:,:,:,7]) .= @view(rhs[:,:,:,:,7]) .+ @view(dqpdt[:,:,:,:])

end 



function resetRHSToZero_inviscid!(params)
    fill!(params.rhs_el, zero(params.T))
    # perf/device-opt: on the device path _gpu_rhs_assemble! ends with
    #   copyto!(RHS, (q-1)*npoin+1, Rs[q], 1, npoin)
    # i.e. it OVERWRITES every slice of params.RHS, so the host memset of RHS
    # (npoin*neqs = 6.6 MB per RHS call, ~30 MB/step) buys nothing.  The host
    # path accumulates into RHS and still needs it.
    if !(get(ENV, "JEXPRESSO_RHS_GPU", "0") == "1" && get(ENV, "JEXPRESSO_STATE_DEV", "0") == "1")
        fill!(params.RHS, zero(params.T))
    end
end

function reset_filters!(params)
    # NOTE: params.b is deliberately NOT zeroed here.
    #
    # `b` is the element-local filter scratch, dimensioned
    # (nelem, ngl^d, neqs) -- tens to hundreds of MB on an LES mesh. It is
    # only written at all when AMR is active (ladapt == true), and in that
    # case filter! assigns every entry exactly once with `=`, so the memset
    # was pure wasted bandwidth on every single RHS evaluation. Without AMR
    # the array is never touched: filter! sums straight into `B`.
    #
    # `B` still has to be zeroed: the direct-stiffness sum accumulates into
    # it with `+=` from every element sharing a point.
    fill!(params.B, zero(params.T))
end

function reset_laguerre_filters!(params)
    # Same reasoning as above: params.b_lag is no longer written by filter!
    # (2D Laguerre + AMR is unsupported), so only B_lag needs zeroing.
    fill!(params.B_lag, zero(params.T))
end

function resetRHSToZero_viscous!(params, SD::NSD_1D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end


function resetRHSToZero_viscous!(params, SD::NSD_2D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.rhs_diffη_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end

function resetRHSToZero_viscous!(params, SD::NSD_3D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.rhs_diffη_el, zero(params.T))
    fill!(params.rhs_diffζ_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end

function resetbdyfluxToZero!(params)
    fill!(params.F_surf,  zero(params.T))
    fill!(params.S_face,  zero(params.T))
    fill!(params.S_flux,  zero(params.T))
end

function reset∇fToZero!(params, SD::NSD_1D)
    fill!(params.rhs_diff_el,  zero(params.T))
    fill!(params.rhs_diffξ_el, zero(params.T))
    fill!(params.RHS_visc,     zero(params.T))
end

function reset∇fToZero!(params)
    fill!(params.∇f,  zero(params.T))
end

# S3: rhs! with the state and the result on the device (no H2D/D2H on this path)
function rhs_dev!(du, u, params, time)
    # Match rhs!'s forcing refresh, including stage-time rollback and AMR.
    # The host layer-integration plan only needs a transfer when refresh is due.
    uv_nudge_maybe!(params, u, time; host_state = Array)
    _RHS_DEV[] = true
    try
        _build_rhs!(du, u, params, time)
    finally
        _RHS_DEV[] = false
    end
    return du
end

function rhs!(du, u, params, time)
    backend = params.inputs[:backend]
    # for @timers, do not delete
    timers = params.timers

    if (backend == CPU())
        # the mean wind profile of the uv nudging, once per :uv_nudge_interval (uv_nudging.jl)
        uv_nudge_maybe!(params, u, time)
        if RHS_GPU[] && RHS_GPU_DUAL[] > 0 && rhs_gpu_on(params)
            # device and host from the same state, compared (rhs_device.jl); continues with the device's
            @timeit_debug JEXPRESSO_TIMER "build_rhs" _rhs_gpu_dual!(u, params, time)
        else
        @timeit_debug JEXPRESSO_TIMER "build_rhs" _build_rhs!(@view(params.RHS[:,:]), u, params, time)
        end

        if (params.laguerre)
            @timeit_debug JEXPRESSO_TIMER "build_rhs_laguerre" build_rhs_laguerre!(@view(params.RHS_lag[:,:]), u, params, time)
            params.RHS .= @views(params.RHS .+ params.RHS_lag)
        end

        @timeit_debug JEXPRESSO_TIMER "RHStoDU" RHStoDU!(du, @view(params.RHS[:,:]), params.neqs, params.mesh.npoin)
        isdefined(@__MODULE__, :_wb_capturing) && _wb_capturing() && _wb_rhs_done!(du, u, params)
    else
        if (params.SOL_VARS_TYPE == PERT())
            lpert = true
        else
            lpert = false
        end

        if (params.SD == NSD_1D())
            params.RHS .= TFloat(0.0)
            #PhysConst = PhysicalConst{Float32}()

            k1 = utouaux_gpu!(backend)
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.neqs))

            k = _build_rhs_gpu_v0!(backend,(Int64(params.mesh.ngl)))
            k(params.RHS, u, params.uaux, params.qp.qe, params.mesh.x, TFloat(time),
              params.mesh.connijk , params.basis.dψ, params.ω, params.Minv, 
              params.flux_gpu, params.source_gpu, 
              PHYS_CONST, params.xmax, params.xmin, params.mesh.ngl, params.neqs,
              lpert, inputs[:lperiodic_1d], params.mesh.npoin_linear, params.mesh.npoin; 
              ndrange = params.mesh.nelem*params.mesh.ngl,workgroupsize = params.mesh.ngl)

            if (params.laguerre)
                params.RHS_lag .= TFloat(0.0)
                k = _build_rhs_gpu_v0!(backend,(Int64(params.mesh.ngr)))
                k(params.RHS, u, params.uaux, params.qp.qe, params.mesh.x, TFloat(time),
                  params.mesh.connijk_lag , params.basis_lag.dψ, params.ω_lag, params.Minv, 
                  params.flux_lag_gpu, params.source_lag_gpu,
                  PHYS_CONST, params.xmax, params.xmin, params.mesh.ngr, params.neqs,
                  lpert, inputs[:lperiodic_1d], params.mesh.npoin_linear, params.mesh.npoin;
                  ndrange = params.mesh.nelem_semi_inf*params.mesh.ngr,workgroupsize = params.mesh.ngr)
                
                @inbounds  params.RHS .+= params.RHS_lag
            end
            k1 = RHStodu_gpu!(backend)
            k1(params.RHS,du,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl,params.neqs))
        elseif (params.SD == NSD_3D())
            
            params.RHS .= TFloat(0.0)
            
            k1 = utouaux_gpu!(backend)
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.neqs))
            
            if (params.inputs[:lfilter])
                params.B .= TFloat(0.0)
                kf = filter_gpu_3d!(backend,(Int64(params.mesh.ngl), Int64(params.mesh.ngl), Int64(params.mesh.ngl)))
                kf(@view(params.uaux[:,:]), params.qp.qe, params.B, params.fx, params.fy_t, params.fz_t,
                   params.metrics.Je, params.ω, params.ω, params.ω, params.mesh.connijk, params.Minv,
                   params.mesh.ngl, params.mesh.ngl, params.mesh.ngl, params.neqs, lpert;
                   ndrange = (params.mesh.nelem * params.mesh.ngl, params.mesh.ngl, params.mesh.ngl),
                   workgroupsize = (params.mesh.ngl, params.mesh.ngl, params.mesh.ngl))
                
                KernelAbstractions.synchronize(backend)
                if (lpert)
                    params.uaux[:,1:params.neqs] .= params.B
                else
                    params.uaux .= params.B .+ params.qp.qe
                end
                kf = uauxtou_gpu!(backend)
                kf(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
                   workgroupsize = (params.mesh.ngl,params.neqs))
                
                KernelAbstractions.synchronize(backend)
            end

            k = apply_boundary_conditions_gpu_3D!(backend)
            k(@view(params.uaux[:,:]), @view(u[:]), params.qp.qe, params.mesh.x, params.mesh.y, params.mesh.z,
              TFloat(time),params.metrics.nx,params.metrics.ny, params.metrics.nz,
              params.mesh.poin_in_bdy_face,params.qbdy_gpu,params.mesh.ngl,TInt(params.neqs),
              params.mesh.npoin, lpert;
              ndrange = (params.mesh.nfaces_bdy*params.mesh.ngl,params.mesh.ngl),
              workgroupsize = (params.mesh.ngl,params.mesh.ngl))

            KernelAbstractions.synchronize(backend)
            
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs), workgroupsize = (params.neqs))
            
            if (inputs[:lmoist])
                k_moist = do_micro_physics_gpu_3D!(backend)
                k_moist(@view(params.uaux[:,:]), params.qp.qe, params.mp.Tabs, params.mp.qn, params.mp.qi, params.mp.qc,
                        params.mp.qr, params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
                        params.mp.S_micro, PHYS_CONST, MicroConst, lpert, params.neqs, params.mesh.npoin, params.mesh.z,
                        params.adjusted, params.Pm; ndrange = (params.mesh.npoin))
                
                k_precip = _build_precipitation_rhs_gpu_3D_v0!(backend, (Int64(params.mesh.ngl),
                                                                         Int64(params.mesh.ngl),
                                                                         Int64(params.mesh.ngl)))
                
                k_precip(params.RHS, @view(params.uaux[:,:]), params.qp.qe,
                         params.mesh.x, params.mesh.y, params.mesh.z, params.mesh.connijk,
                         params.metrics.dξdz, params.metrics.dηdz, params.metrics.dζdz, params.metrics.Je,
                         params.basis.dψ, params.ω, params.Minv, params.flux_micro, params.source_micro,
                         params.mesh.ngl, TInt(params.neqs), PHYS_CONST, params.mesh.xmax, params.mesh.xmin,
                         params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert,
                         params.mp.Pr, params.mp.Ps, params.mp.Pg, params.mp.qi, params.mp.qn, params.mp.Tabs,
                         params.mp.S_micro, MicroConst;
                         ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                         workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            end
            KernelAbstractions.synchronize(backend)
            k = _build_rhs_gpu_3D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
            k(params.RHS, params.uaux, params.qp.qe, params.mesh.x, params.mesh.y, params.mesh.z,
              params.mesh.connijk, params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz, params.metrics.dηdx, 
              params.metrics.dηdy, params.metrics.dηdz, params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
              params.metrics.Je,
              params.basis.dψ, params.ω, params.Minv, params.flux_gpu, params.source_gpu,
              params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
              params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert;
              ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
              workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            if (params.inputs[:case] != "bomex")
                k = _build_rhs_gpu_3D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                k(params.RHS, params.uaux, params.qp.qe, params.mesh.x, params.mesh.y, params.mesh.z,
                  params.mesh.connijk, params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz, params.metrics.dηdx, 
                  params.metrics.dηdy, params.metrics.dηdz, params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                  params.metrics.Je,
                  params.basis.dψ, params.ω, params.Minv, params.flux_gpu, params.source_gpu,
                  params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
                  params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert;
                  ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                  workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            else
                k = _build_rhs_gpu_3D_v1!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                k(params.RHS, params.uaux, params.qp.qe, params.mesh.x, params.mesh.y, params.mesh.z,
                  params.mesh.connijk, params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz, params.metrics.dηdx, 
                  params.metrics.dηdy, params.metrics.dηdz, params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                  params.metrics.Je,
                  params.basis.dψ, params.ω, params.Minv, params.flux_gpu, params.source_gpu,
                  params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
                  params.thermo_params,
                  params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, params.mesh.zmax, params.mesh.zmin, lpert;
                  ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                  workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
            end

            KernelAbstractions.synchronize(backend)
            if (params.inputs[:lvisc])
                params.RHS_visc     .= TFloat(0.0)
                params.rhs_diffξ_el .= TFloat(0.0)
                params.rhs_diffη_el .= TFloat(0.0)
                params.rhs_diffζ_el .= TFloat(0.0)
                params.source_gpu   .= TFloat(0.0)

                if params.VT == AV() #Default is artificial viscosity with constant coefficient

                    k = _build_rhs_diff_gpu_3D_av!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                    k(params.RHS_visc, params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                      params.uaux, params.qp.qe, params.source_gpu, 
                      params.mesh.x, params.mesh.y, params.mesh.z, params.mesh.connijk, 
                      params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                      params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                      params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                      params.metrics.Je,
                      params.basis.dψ, params.ω, params.Minv,
                      params.visc_coeff,
                      params.mesh.ngl, TInt(params.neqs), PHYS_CONST, lpert; 
                      ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                      workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))

                elseif params.VT == SMAG()
                    k = _build_rhs_diff_gpu_3D_smag!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
                    k(params.RHS_visc, params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                      params.uaux, params.qp.qe, params.source_gpu,
                      params.mesh.x, params.mesh.y, params.mesh.z, params.mesh.connijk, 
                      params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                      params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                      params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                      params.metrics.Je, params.basis.dψ, params.ω, params.Minv,
                      params.visc_coeff,
                      params.mesh.ngl, TInt(params.neqs), params.mesh.Δeffective_s, PHYS_CONST, lpert; 
                      ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                      workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))

                end
                KernelAbstractions.synchronize(backend)
                if (params.inputs[:case] == "bomex")
                    # param_set = TP.ThermodynamicsParameters(TFloat)
                    k_sa = saturation_adjustment_gpu_3D!(backend)
                    k_sa(params.uaux, params.qp.qe, params.mesh.z, params.mesh.connijk, TInt(params.neqs), params.thermo_params, lpert;
                         ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl,params.mesh.ngl),
                         workgroupsize = (params.mesh.ngl,params.mesh.ngl,params.mesh.ngl))
                    
                    KernelAbstractions.synchronize(backend)
                    
                    kf = uauxtou_gpu!(backend)
                    kf(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
                       workgroupsize = (params.mesh.ngl,params.neqs))
                    KernelAbstractions.synchronize(backend)
                end
                
                @inbounds params.RHS .+= params.RHS_visc
            end
            KernelAbstractions.synchronize(backend)

            k1 = RHStodu_gpu!(backend)
            k1(params.RHS,du,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl,params.neqs))

        elseif (params.SD == NSD_2D())
            params.RHS .= TFloat(0.0)

            #PhysConst = PhysicalConst{Float32}()
            
            k1 = utouaux_gpu!(backend)
            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl, params.neqs))

            if (params.inputs[:lfilter])
                params.B .= TFloat(0.0)
                kf = filter_gpu_2d!(backend,(Int64(params.mesh.ngl), Int64(params.mesh.ngl)))
                kf(params.uaux, params.qp.qe, params.B, params.fx, params.fy_t, params.metrics.Je,
                   params.ω, params.ω,
                   params.mesh.connijk, params.Minv, 
                   params.mesh.ngl, params.mesh.ngl, params.neqs, lpert;
                   ndrange = (params.mesh.nelem * params.mesh.ngl, params.mesh.ngl),
                   workgroupsize = (params.mesh.ngl, params.mesh.ngl))
                KernelAbstractions.synchronize(backend)
                if (params.laguerre)
                    params.B_lag .= TFloat(0.0)
                    kf = filter_gpu_2d!(backend,(Int64(params.mesh.ngl), Int64(params.mesh.ngr)))
                    kf(params.uaux, params.qp.qe, params.B_lag, params.fx, params.fy_t_lag, params.metrics_lag.Je, 
                       params.ω, params.ω_lag,
                       params.mesh.connijk_lag, params.Minv,
                       params.mesh.ngl, params.mesh.ngr, params.neqs, lpert;
                       ndrange = (params.mesh.nelem_semi_inf * params.mesh.ngl, params.mesh.ngr),
                       workgroupsize = (params.mesh.ngl, params.mesh.ngr))

                    KernelAbstractions.synchronize(backend)

                    params.B .+= params.B_lag
                end
                if (lpert)
                    params.uaux .= params.B
                else
                    params.uaux .= params.B .+ params.qp.qe
                end
                kf = uauxtou_gpu!(backend)
                kf(u,params.uaux,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
                   workgroupsize = (params.mesh.ngl,params.neqs))
                KernelAbstractions.synchronize(backend)
            end
            k = apply_boundary_conditions_gpu!(backend)
            k(@view(params.uaux[:,:]), @view(u[:]), params.qp.qe,
              params.mesh.x, params.mesh.y, TFloat(time),
              params.metrics.nx, params.metrics.ny,
              params.mesh.poin_in_bdy_edge,params.qbdy_gpu,
              params.mesh.ngl, TInt(params.neqs), params.mesh.npoin,lpert;
              ndrange = (params.mesh.nedges_bdy*params.mesh.ngl),
              workgroupsize = (params.mesh.ngl))
            
            KernelAbstractions.synchronize(backend)
            if (params.laguerre)

                k = apply_boundary_conditions_lag_gpu!(backend)
                k(@view(params.uaux[:,:]), @view(u[:]), params.qp.qe,
                  params.mesh.x, params.mesh.y, TFloat(time),
                  params.mesh.connijk_lag,
                  params.qbdy_lag_gpu,
                  params.mesh.ngl, params.mesh.ngr,
                  TInt(params.neqs), params.mesh.npoin, params.mesh.nelem_semi_inf, 
                  params.inputs[:lperiodic_laguerre], lpert;
                  ndrange = (params.mesh.nelem_semi_inf*params.mesh.ngl,params.mesh.ngr),
                  workgroupsize = (params.mesh.ngl,params.mesh.ngr))
                
                KernelAbstractions.synchronize(backend)
            end

            k1(u,params.uaux,params.mesh.npoin,TInt(params.neqs);
               ndrange = (params.mesh.npoin,params.neqs),
               workgroupsize = (params.mesh.ngl,params.neqs))
            
            k = _build_rhs_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
            
            k(params.RHS, params.uaux, params.qp.qe, params.mesh.x, params.mesh.y, params.mesh.connijk, 
              params.metrics.dξdx, params.metrics.dξdy,
              params.metrics.dηdx, params.metrics.dηdy,
              params.metrics.Je,
              params.basis.dψ, params.ω, params.Minv, params.flux_gpu,
              params.source_gpu, params.mesh.ngl, TInt(params.neqs), PHYS_CONST,
              params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, lpert;
              ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl),
              workgroupsize = (params.mesh.ngl,params.mesh.ngl))
            
            KernelAbstractions.synchronize(backend)
            if (params.laguerre)
                params.RHS_lag .= TFloat(0.0)
                
                k_lag = _build_rhs_lag_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngr)))
                k_lag(params.RHS_lag, params.uaux, params.qp.qe,
                      params.mesh.x, params.mesh.y,
                      params.mesh.connijk_lag,
                      params.metrics_lag.dξdx, params.metrics_lag.dξdy,
                      params.metrics_lag.dηdx, params.metrics_lag.dηdy,
                      params.metrics_lag.Je,
                      params.basis.dψ, params.basis_lag.dψ, params.ω,
                      params.ω_lag, params.Minv, params.flux_lag_gpu, params.source_lag_gpu,
                      params.mesh.ngl, params.mesh.ngr, TInt(params.neqs), PHYS_CONST,
                      params.mesh.xmax, params.mesh.xmin, params.mesh.ymax, params.mesh.ymin, lpert;
                      ndrange = (params.mesh.nelem_semi_inf*params.mesh.ngl,params.mesh.ngr),
                      workgroupsize = (params.mesh.ngl,params.mesh.ngr))
                
                KernelAbstractions.synchronize(backend)
                
                @inbounds params.RHS .+= params.RHS_lag
                if (params.inputs[:lvisc])
                    params.RHS_visc_lag .= TFloat(0.0)
                    params.rhs_diffξ_el_lag .= TFloat(0.0)
                    params.rhs_diffη_el_lag .= TFloat(0.0)
                    params.source_lag_gpu .= TFloat(0.0)

                    k_diff_lag = _build_rhs_visc_lag_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngr)))
                    k_diff_lag(params.RHS_visc_lag,
                               params.rhs_diffξ_el_lag, params.rhs_diffη_el_lag,
                               params.uaux, params.qp.qe, params.source_lag_gpu,
                               params.mesh.x, params.mesh.y,
                               params.mesh.connijk_lag,
                               params.metrics_lag.dξdx, params.metrics_lag.dξdy,
                               params.metrics_lag.dηdx, params.metrics_lag.dηdy,
                               params.metrics_lag.Je, params.basis.dψ, params.basis_lag.dψ,
                               params.ω, params.ω_lag, params.Minv, params.visc_coeff,
                               params.mesh.ngl, params.mesh.ngr, TInt(params.neqs), PHYS_CONST, lpert;
                               ndrange = (params.mesh.nelem_semi_inf*params.mesh.ngl,params.mesh.ngr),
                               workgroupsize = (params.mesh.ngl,params.mesh.ngr))
                    
                    @inbounds params.RHS .+= params.RHS_visc_lag
                    
                end
                
            end

if (params.inputs[:lvisc])
    params.RHS_visc     .= TFloat(0.0)
    params.rhs_diffξ_el .= TFloat(0.0)
    params.rhs_diffη_el .= TFloat(0.0)
    params.source_gpu   .= TFloat(0.0)
    
    k = _build_rhs_diff_gpu_2D_v0!(backend, (Int64(params.mesh.ngl),Int64(params.mesh.ngl)))
    k(params.RHS_visc, params.rhs_diffξ_el, params.rhs_diffη_el,
      params.uaux, params.qp.qe, params.source_gpu,
      params.mesh.x, params.mesh.y, params.mesh.connijk, 
      params.metrics.dξdx, params.metrics.dξdy,
      params.metrics.dηdx, params.metrics.dηdy,
      params.metrics.Je, params.basis.dψ, params.ω, params.Minv, 
      params.visc_coeff, params.mesh.ngl, TInt(params.neqs), PHYS_CONST, lpert;
      ndrange = (params.mesh.nelem*params.mesh.ngl,params.mesh.ngl), workgroupsize = (params.mesh.ngl,params.mesh.ngl))
    KernelAbstractions.synchronize(backend)

    @inbounds params.RHS .+= params.RHS_visc
end
#@info maximum(params.RHS), maximum(params.RHS_lag), maximum(params.RHS_visc_lag)
DSS_global_RHS!(@view(params.RHS[:,:]), params.g_dss_cache, params.neqs)

k1 = RHStodu_gpu!(backend)
k1(params.RHS,du,params.mesh.npoin,TInt(params.neqs);ndrange = (params.mesh.npoin,params.neqs),
   workgroupsize = (params.mesh.ngl,params.neqs))

end
end
end

# the MOST / Neumann face integrals onto the element nodes (host; reference of the device MOST)
function _rhs_neumann_el_host!(u, params, time)
    SD = params.SD; AD = params.AD; neqs = params.neqs
    xmin = params.mesh.xmin; xmax = params.mesh.xmax
    ymin = params.mesh.ymin; ymax = params.mesh.ymax
    zmin = params.mesh.zmin; zmax = params.mesh.zmax
    apply_boundary_conditions_neumann!(u, params.uaux, time, params.qp.qe,
                                       params.mesh.coords,
                                       params.metrics.nx, params.metrics.ny, params.metrics.nz,
                                       params.mesh.npoin, params.mesh.npoin_linear,
                                       params.mesh.poin_in_bdy_edge, params.mesh.poin_in_bdy_face,
                                       params.mesh.nedges_bdy, params.mesh.nfaces_bdy, params.mesh.ngl,
                                       params.mesh.ngr, params.mesh.nelem_semi_inf, params.basis.ψ, params.basis.dψ,
                                       xmax, ymax, zmax, xmin, ymin, zmin, params.RHS, params.rhs_el, params.ubdy,
                                       params.mesh.connijk_lag, params.mesh.bdy_edge_in_elem, 
                                       params.mesh.bdy_edge_type, params.mesh.bdy_face_in_elem, params.mesh.bdy_face_type,
                                       params.mesh.connijk, params.metrics.Jef, params.S_face, 
                                       params.S_flux, params.F_surf, params.M_surf_inv, params.M_edge_inv, params.Minv,
                                       params.WM.τ_f, params.WM.wθ, params.WM.wqv,
                                       params.mp.Tabs, params.mp.qn,
                                       params.ω, neqs, params.inputs, AD, SD; to_el = true)
    return nothing
end

# Dirichlet walls + microphysics + the precipitation terms of _build_rhs! (host), after the
# conformity projection; also the reference of the device front end (rhs_device.jl)
function _rhs_bc_micro_host!(u, params, time)
    SD = params.SD; AD = params.AD; neqs = params.neqs
    xmin = params.mesh.xmin; xmax = params.mesh.xmax
    ymin = params.mesh.ymin; ymax = params.mesh.ymax
    zmin = params.mesh.zmin; zmax = params.mesh.zmax
    @timeit_debug JEXPRESSO_TIMER "reset_bdyflux" resetbdyfluxToZero!(params)
    @timeit_debug JEXPRESSO_TIMER "BC_dirichlet" apply_boundary_conditions_dirichlet!(u, params.uaux, time, params.qp.qe,
                                         params.mesh.coords,
                                         params.metrics.nx, params.metrics.ny, params.metrics.nz,
                                         params.mesh.npoin, params.mesh.npoin_linear, 
                                         params.mesh.poin_in_bdy_edge, params.mesh.poin_in_bdy_face,
                                         params.mesh.nedges_bdy, params.mesh.nfaces_bdy, params.mesh.ngl, 
                                         params.mesh.ngr, params.mesh.nelem_semi_inf, params.basis.ψ, params.basis.dψ,
                                         xmax, ymax, zmax, xmin, ymin, zmin, params.RHS, params.rhs_el, params.ubdy,
                                         params.mesh.connijk_lag, params.mesh.bdy_edge_in_elem, 
                                         params.mesh.bdy_edge_type, params.mesh.bdy_face_in_elem, params.mesh.bdy_face_type,
                                         params.mesh.connijk, params.metrics.Jef, params.S_face, 
                                         params.S_flux, params.F_surf, params.M_surf_inv, params.M_edge_inv, params.Minv,
                                         params.mp.Tabs, params.mp.qn,
                                         params.ω, neqs, params.inputs, AD, SD)

    if (params.inputs[:lmoist])
        
        @timeit_debug JEXPRESSO_TIMER "do_micro_physics" do_micro_physics!(params.mp.Tabs, params.mp.qn, params.mp.qc, params.mp.qi, params.mp.qr,
                          params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
                          params.mp.S_micro, params.mp.qsatt, params.mesh.npoin,
                          params.uaux, @view(params.mesh.coords[end, :]),
                          params.qp.qe, SD, params.SOL_VARS_TYPE)

        # if inputs[:ladapt] == true
        #     conformity4ncf_mp!(params.mp.Tabs, params.mp.qn, params.mp.qc, params.mp.qi, params.mp.qr,
        #                     params.mp.qs, params.mp.qg, params.mp.Pr, params.mp.Ps, params.mp.Pg,
        #                     params.mp.S_micro, params.mp.qsatt,
        #                     @view(params.uaux[:,end]), params.rhs_el_tmp, @view(params.utmp[:,1]), params.vaux,
        #                     params.g_dss_cache,
        #                     params.mesh.SD,
        #                     params.QT, params.mesh.connijk,
        #                     params.mesh, params.Minv,
        #                     params.metrics.Je, params.ω, params.AD,
        #                     params.neqs,
        #                     params.q_el, params.q_el_pro,
        #                     params.cache_ghost_p, params.q_ghost_p,
        #                     params.cache_ghost_c, params.q_ghost_c,
        #                     params.interp)
        # end
            
        if (params.inputs[:lprecip])
            @timeit_debug JEXPRESSO_TIMER "precip_derivs" compute_precipitation_derivatives!(params.mp.dqpdt, params.mp.dqtdt, params.mp.dhldt, params.mp.Pr, params.mp.Ps,
                                               params.mp.Pg, params.mp.Tabs, params.mp.qi,
                                               @view(params.uaux[:,1]), @view(params.qp.qe[:,1]), 
                                               params.mesh.nelem, params.mesh.ngl, params.mesh.connijk, params.H,
                                               params.metrics, params.ω, params.basis.dψ, SD, params.SOL_VARS_TYPE)
            
            @timeit_debug JEXPRESSO_TIMER "micro2rhs" micro2rhs!(params.rhs_el,params.mp.dhldt, params.mp.dqtdt, params.mp.dqpdt, SD)
        end
        @timeit_debug JEXPRESSO_TIMER "uaux2u" uaux2u!(u, params.uaux, params.neqs, params.mesh.npoin)
    end
    return nothing
end

function _build_rhs!(RHS, u, params, time)

    T       = Float64
    SD      = params.SD
    VT      = params.VT
    QT      = params.QT
    CL      = params.CL
    AD      = params.AD
    neqs    = params.neqs
    ngl     = params.mesh.ngl
    nelem   = params.mesh.nelem
    npoin   = params.mesh.npoin
    lsource = params.inputs[:lsource]
    xmin    = params.mesh.xmin
    xmax    = params.mesh.xmax
    ymin    = params.mesh.ymin
    ymax    = params.mesh.ymax
    zmin    = params.mesh.zmin
    zmax    = params.mesh.zmax
    Δt      = params.Δt
    # for @timers, do not delete
    timers  = params.timers
# @time begin
    if SD == NSD_1D()
        comm = get_mpi_comm()
    else
        comm = params.mesh.parts.comm
    end
    mpisize = MPI.Comm_size(comm)
    #-----------------------------------------------------------------------------------
    # Inviscid rhs:
    #-----------------------------------------------------------------------------------    
    @timeit_debug JEXPRESSO_TIMER "resetRHS_inv" resetRHSToZero_inviscid!(params)
    if (params.inputs[:lfilter] && FILTER_IN_RHS[])
        reset_filters!(params)
        if (params.laguerre)
            reset_laguerre_filters!(params)
            @timeit_debug JEXPRESSO_TIMER "filter" filter!(u, params, time, params.uaux, params.mesh.connijk, params.metrics.Je, SD, params.SOL_VARS_TYPE;
                    connijk_lag = params.mesh.connijk_lag, Je_lag = params.metrics_lag.Je, ladapt = inputs[:ladapt])
        else
            @timeit_debug JEXPRESSO_TIMER "filter" filter!(u, params, time, params.uaux, params.mesh.connijk, params.metrics.Je, SD, params.SOL_VARS_TYPE; ladapt = inputs[:ladapt])
        end
        # filter! was handed params.uaux itself and finishes with
        # uaux2u!(u, uaux, ...), so params.uaux already holds the filtered
        # state and u was written from it. Reloading uaux from u here is an
        # exact no-op that costs a full 2*npoin*neqs sweep per RHS evaluation.
    else
        if _is_cuda_array(u)
            # S3: the state already lives on the device; copy it into the rhs ctx
            c = _rhs_ctx!(params)
            @inbounds for q = 1:params.neqs
                copyto!(c.Q, (q - 1) * npoin + 1, u, (q - 1) * npoin + 1, npoin)
            end
        else
            @timeit_debug JEXPRESSO_TIMER "u2uaux" u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)
        end
    end

    # The filter is itself a conforming projection (nc gather/scatter), so when it runs
    # here it replaces this. Under IMEX's per-step filter (FILTER_IN_RHS[] false) it does
    # not run here, and the stage state must still be made conforming.
    # 3D AMR: the nc maps as the sparse matrices of schur_kernel.jl (JEXPRESSO_RHS_NCMAT=0: the loops)
    lncm = inputs[:ladapt] == true && SD == NSD_3D() && rhs_ncmat_on()
    lsurf_el = SD == NSD_3D() && get(ENV, "JEXPRESSO_SURF_FLUX_EL", "1") == "1"
    lncm && rhs_gpu_on(params) && _rhs_gpu_begin!()
    # RHS_CTX_RELOAD_DEV (2026-11-04): _rhs_gpu_begin!() 刚把 _RHS_CTX_FRESH[] 置 false，
    # 而 _gpu_rhs_front! 里的 _rhs_ctx! 会用 host 的 params.uaux 覆盖 c.Q（device 状态下它是陈旧的）。
    # 这里在 _rhs_gpu_begin!() 之后把真实状态 u 重新灌进 c.Q。
    if _is_cuda_array(u)
        # PERF: the block below overwrites all of c.Q from `u`, so the upload of the
        # stale host mirror that _rhs_ctx! would do (npoin*neqs*T = 6.6 MB/rank per
        # rhs! call) is pure waste.  FRESH=true skips exactly that copy; the ctx is
        # still rebuilt if the mesh changed (that path sets FRESH itself).
        _RHS_CTX_FRESH[] = true
        let c2 = _rhs_ctx!(params), np2 = params.mesh.npoin
            for q = 1:params.neqs
                copyto!(c2.Q, (q - 1) * np2 + 1, u, (q - 1) * np2 + 1, np2)
            end
        end
    end
    if lncm && lsurf_el && !(params.inputs[:lfilter] && FILTER_IN_RHS[]) && rhs_gpu_on(params) && rhs_gpu_front_on(params)
        # conformity, Dirichlet walls, microphysics and the precipitation terms on the device (rhs_device.jl)
        @timeit_debug JEXPRESSO_TIMER "reset_bdyflux" resetbdyfluxToZero!(params)
        @timeit_debug JEXPRESSO_TIMER "rhs_front_gpu" _gpu_rhs_front_checked!(u, params, time)
    else
    if (inputs[:ladapt] == true) && !(params.inputs[:lfilter] && FILTER_IN_RHS[]) && lncm && rhs_gpu_on(params)
        @timeit_debug JEXPRESSO_TIMER "conformity4ncf_q" _gpu_rhs_project_checked!(params.uaux, neqs, params)
    elseif (inputs[:ladapt] == true) && !(params.inputs[:lfilter] && FILTER_IN_RHS[]) && lncm
        @timeit_debug JEXPRESSO_TIMER "conformity4ncf_q" _ncm_project!(params.uaux, neqs, _schur_ncmats(params),
                                                                       params, params.g_dss_cache, params.vaux)
    elseif (inputs[:ladapt] == true) && !(params.inputs[:lfilter] && FILTER_IN_RHS[])
        @timeit_debug JEXPRESSO_TIMER "conformity4ncf_q" conformity4ncf_q!(params.uaux, params.rhs_el_tmp, @view(params.utmp[:,1:neqs]), params.vaux,
                          params.g_dss_cache,
                          params.mesh.SD,
                          params.QT, params.mesh.connijk,
                          params.mesh, params.Minv,
                          params.metrics.Je, params.ω, params.AD,
                          params.q_el, params.q_el_pro,
                          params.cache_ghost_p, params.q_ghost_p,
                          params.cache_ghost_c, params.q_ghost_c,
                          params.interp; neqs = neqs)
    end
    
    _rhs_bc_micro_host!(u, params, time)
    end

     
    if lncm && lsurf_el && rhs_gpu_on(params) && rhs_gpu_inv_on(params)
        # on the device; its element arrays are added to the host's ones at the device assembly
        @timeit_debug JEXPRESSO_TIMER "inviscid_rhs_el" _gpu_rhs_inviscid_checked!(u, params, lsource)
    else
    @timeit_debug JEXPRESSO_TIMER "inviscid_rhs_el" inviscid_rhs_el!(u, params, params.mesh.connijk, params.qp.qe, params.mesh.coords, lsource, 
                     params.mp.S_micro, params.mp.qn, params.mp.flux_lw, params.mp.flux_sw, SD)
    end

    # Boundary fluxes (MOST) as face integrals on the ELEMENT nodes, so that the non-conforming
    # gather below hands the share of the fine floor faces' hanging nodes to their parents;
    # added to the assembled RHS after the gather (JEXPRESSO_SURF_FLUX_EL=0, the old order),
    # that share was overwritten by the scatter and lost at every level transition on the floor.
    if lncm && lsurf_el && rhs_gpu_on(params) && rhs_gpu_most_on(params)
        @timeit_debug JEXPRESSO_TIMER "BC_neumann" _gpu_rhs_most_checked!(u, params, time)
    elseif lsurf_el
        @timeit_debug JEXPRESSO_TIMER "BC_neumann" _rhs_neumann_el_host!(u, params, time)
    end

    # rhs! on the device: the element arrays (inviscid + viscous, summed) are gathered, assembled,
    # divided by the mass and scattered there in one go, after the viscous block
    lrgpu = lncm && lsurf_el && rhs_gpu_on(params)
    if lrgpu
    elseif lncm
        @timeit_debug JEXPRESSO_TIMER "DSS_rhs" _ncm_accum_el!(params.RHS, params.rhs_el, neqs, _schur_ncmats(params), params)
    else
    if inputs[:ladapt] == true
        DSS_nc_gather_rhs!(params.RHS, SD, QT, params.rhs_el,
                           params.mesh.non_conforming_facets,
                           params.mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                           params.q_el, params.q_el_pro, params.q_ghost_p,
                           params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                           params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost,
                           params.mesh.pgip_local, ngl-1, neqs, params.interp)

    end
    @timeit_debug JEXPRESSO_TIMER "DSS_rhs" DSS_rhs!(params.RHS, params.rhs_el, params.mesh.connijk, nelem, ngl, neqs, SD, AD)
    end

    #-----------------------------------------------------------------------------------
    # DynSGS: the step-cadenced BDF2 history.
    #
    # params.qp.qnm1/qnm2 are advanced on every RK *stage*, so a BDF2 stencil
    # built on them is not an approximation of ∂q/∂t at all. DynSGS keeps its
    # own pair and advances it exactly once per time step. `time` sweeps
    # t + cᵢΔt within a step, so the >= 0.999Δt test fires on the FIRST stage
    # of each step regardless of the tableau.
    #
    # THE ROLL ITSELF IS AT THE END OF THE VISCOUS BLOCK, NOT HERE, AND THAT
    # ORDER IS THE WHOLE POINT. It used to be here, i.e. BEFORE
    # compute_dsgs_viscosity! read the buffers, and it writes `uaux` into
    # dsgs_qnm2 -- so the call site, which passes (q, q1, q2) =
    # (uaux, dsgs_qnm2, dsgs_qnm1), was handed q1 IDENTICAL TO q. The BDF2
    # stencil then collapsed:
    #
    #     3q - 4q1 + q2  ->  3qⁿ - 4qⁿ + qⁿ⁻¹  =  -(qⁿ - qⁿ⁻¹)
    #
    # i.e. minus HALF the first-order backward difference, so
    #
    #     R = |-½ ∂q/∂t - ∂q/∂t| = 1.5 |∂q/∂t|
    #
    # and the "residual" was the physical TENDENCY, not the residual. That is
    # not a small error: the entire premise of the model is that R vanishes for
    # a solution that satisfies the PDE, and this version cannot vanish for any
    # solution that is moving. It is what made the coefficient O(10³-10⁴) m²/s
    # on a rising bubble whose physical eddy viscosity is O(10²) -- the
    # "cold-start spike" recorded in DSGS.md -- and, once the 3D path started
    # normalising on the perturbation rather than the hydrostatic background
    # (50x smaller denominators on this problem), it pinned μ at the
    # C₂Δ(|v|+c) cap and killed CompEuler/rtb3d_dsgs in its first step.
    #
    # Rolling AFTER the read leaves dsgs_qnm2 = qⁿ⁻¹ and dsgs_qnm1 = qⁿ⁻² while
    # uaux = qⁿ, which is the stencil the model asks for.
    #
    # ldsgs_step also gates the COMPUTATION of the coefficient (viscous_rhs_el!
    # reads params.dsgs_fresh), for the same consistency reason: `uaux` equals
    # qⁿ only on the first stage. On stages 2..N it is the stage state, and
    #
    #     3q_stage - 4qⁿ⁻¹ + qⁿ⁻²  =  2Δt·∂q/∂t + 3(q_stage - qⁿ)
    #
    # whose second term is again O(|∂q/∂t|) and swamps the truncation error the
    # sensor exists to measure. So the coefficient is built once per step, on
    # the stage where the three levels are consistent, and held for the rest of
    # the step -- which is also 4-5x less reduction work per step.
    #
    # The :lvisc test is not redundant. params_setup only allocates the
    # dsgs_qnm* buffers when lvisc is on, so a case that keeps
    # visc_model = DSGS() but sets :lvisc => false -- the natural way to
    # switch the model off for a comparison run -- would otherwise
    # broadcast npoin×neqs into the 1×1 dummies and die with
    # DimensionMismatch on the first RHS call. Keep this condition in step
    # with the allocation condition in params_setup.jl.
    # WARM-UP, the second thing the flags carry. The BDF2 stencil needs THREE
    # step-cadenced levels and a run starts with one: both buffers are seeded
    # with the initial state, so step 1 gives 3q⁰-4q⁰+q⁰ = 0 and step 2 gives
    # 3(q¹-q⁰)/2Δt, a 1.5x overestimate of ∂q/∂t. In neither case is the
    # difference against M⁻¹·RHS a truncation error; it is again the physical
    # tendency. On a rising bubble that is large enough to pin μ at the
    # C₂Δ(|v|+c) cap -- which in a low-Mach atmosphere (c ≈ 340 m/s against
    # |v| ≈ 10) is ~4e4 m²/s, two to three orders above any real eddy
    # viscosity, and two steps of it drives ρθ negative.
    #
    # So the model returns zero until the history is real, which for a fixed-Δt
    # run is exactly t >= tinit + 2Δt. Written in `time` rather than as a roll
    # counter because `time` is already snapshotted and restored by the
    # integrator warm-up, the precompile pass and the restart path, and a
    # counter would need adding to all three.
    ldsgs_step = params.inputs[:lvisc] == true &&
                 (params.VT == DSGS_MHD() || params.VT == DSGS()) &&
                 (time - params.dsgs_thist[] >= 0.999*params.Δt)
    params.dsgs_fresh[] = ldsgs_step || !DSGS_STRICT[]
    if ldsgs_step && !DSGS_STRICT[]
        params.dsgs_qnm1 .= params.dsgs_qnm2
        params.dsgs_qnm2 .= params.uaux
        params.dsgs_thist[] = time
    end
    params.dsgs_hist[]  = time >= params.tspan[1] + 1.999*params.Δt
    # Spin-up ramp, off unless the deck asks (:dsgs_ramp_steps). See
    # DSGS_RAMP_STEPS in SGS.jl for why an ABL wants it and a shock does not.
    DSGS_RAMP[] = dsgs_ramp_factor(time, params.tspan[1], params.Δt,
                                   DSGS_RAMP_STEPS[])

    #-----------------------------------------------------------------------------------
    # Viscous rhs:
    #-----------------------------------------------------------------------------------
    if (params.inputs[:lvisc] == true)

        lvgpu = lrgpu && rhs_gpu_visc_on(params)
        if lvgpu
            # on the device, added to its element arrays (rhs_device.jl)
            @timeit_debug JEXPRESSO_TIMER "viscous_rhs_el" _gpu_rhs_viscous_checked!(u, params)
        else
        @timeit_debug JEXPRESSO_TIMER "resetRHS_visc" resetRHSToZero_viscous!(params, SD)
        
        @timeit_debug JEXPRESSO_TIMER "viscous_rhs_el" viscous_rhs_el!(u, params, params.mesh.connijk, params.qp.qe, SD)
        end
        
        if lvgpu
        elseif lrgpu
            params.rhs_el .+= params.rhs_diff_el      # the assembly is linear: one device assembly for both
        elseif lncm
            @timeit_debug JEXPRESSO_TIMER "DSS_rhs_visc" _ncm_accum_el!(params.RHS_visc, params.rhs_diff_el, neqs,
                                                                       _schur_ncmats(params), params)
        else
        if inputs[:ladapt] == true
            DSS_nc_gather_rhs!(params.RHS_visc, SD, QT, params.rhs_diff_el,
                               params.mesh.non_conforming_facets,
                               params.mesh.non_conforming_facets_parents_ghost, params.cache_ghost_p,
                               params.q_el, params.q_el_pro, params.q_ghost_p,
                               params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPc_list_pg,
                               params.mesh.ip2gip, params.mesh.gip2ip, params.mesh.pgip_ghost,
                               params.mesh.pgip_local, ngl-1, neqs, params.interp)
        end
        
        @timeit_debug JEXPRESSO_TIMER "DSS_rhs_visc" DSS_rhs!(params.RHS_visc, params.rhs_diff_el, params.mesh.connijk, nelem, ngl, neqs, SD, AD)
        end
        lrgpu || (params.RHS[:,:] .= @view(params.RHS[:,:]) .+ @view(params.RHS_visc[:,:]))

        # JEXPRESSO_DSGS_MONITOR=1 -- one line per step with what the model
        # actually produced. The deck headers tell people to check whether μ is
        # pinned at the C₂Δ(‖v‖+c) cap, and without this the only way to see
        # that is to open the VTU and eyeball a piecewise-constant field.
        ldsgs_step && dsgs_monitor(params, Float64(time))

        # The roll, AFTER compute_dsgs_viscosity! has read the buffers. See the
        # block above `ldsgs_step` for why the order is the whole point.
        if ldsgs_step && DSGS_STRICT[]
            params.dsgs_qnm1 .= params.dsgs_qnm2
            params.dsgs_qnm2 .= params.uaux
            params.dsgs_thist[] = time
        end
    end
    # with the face integrals on the element nodes (lsurf_el) they were added before the gather and the DSS
    lsurf_el || @timeit_debug JEXPRESSO_TIMER "BC_neumann" apply_boundary_conditions_neumann!(u, params.uaux, time, params.qp.qe,
                                       params.mesh.coords,
                                       params.metrics.nx, params.metrics.ny, params.metrics.nz,
                                       params.mesh.npoin, params.mesh.npoin_linear,
                                       params.mesh.poin_in_bdy_edge, params.mesh.poin_in_bdy_face,
                                       params.mesh.nedges_bdy, params.mesh.nfaces_bdy, params.mesh.ngl,
                                       params.mesh.ngr, params.mesh.nelem_semi_inf, params.basis.ψ, params.basis.dψ,
                                       xmax, ymax, zmax, xmin, ymin, zmin, params.RHS, params.rhs_el, params.ubdy,
                                       params.mesh.connijk_lag, params.mesh.bdy_edge_in_elem, 
                                       params.mesh.bdy_edge_type, params.mesh.bdy_face_in_elem, params.mesh.bdy_face_type,
                                       params.mesh.connijk, params.metrics.Jef, params.S_face, 
                                       params.S_flux, params.F_surf, params.M_surf_inv, params.M_edge_inv, params.Minv,
                                       params.WM.τ_f, params.WM.wθ, params.WM.wqv,
                                       params.mp.Tabs, params.mp.qn,
                                       params.ω, neqs, params.inputs, AD, SD) 

    if lrgpu
        if _is_cuda_array(RHS)
            @timeit_debug JEXPRESSO_TIMER "DSS_global_RHS" _gpu_rhs_assemble_checked!(RHS, params.rhs_el, neqs, params)
        else
            @timeit_debug JEXPRESSO_TIMER "DSS_global_RHS" _gpu_rhs_assemble_checked!(params.RHS, params.rhs_el, neqs, params)
        end
    else
        @timeit_debug JEXPRESSO_TIMER "DSS_global_RHS" DSS_global_RHS!(@view(params.RHS[:,:]), params.g_dss_cache, params.neqs)
    end
    
    #if (rem(time, Δt) == 0 && time > 0.0)
    if (time > 0.0)
        params.qp.qnm1 .= params.qp.qnm2
        params.qp.qnm2 .= params.uaux
    end
    
    lrgpu && return nothing                       # divided by the mass and scattered on the device
    for ieq=1:neqs
        divide_by_mass_matrix!(@view(params.RHS[:,ieq]), params.vaux, params.Minv, neqs, npoin, AD)
        if lncm
            _ncm_scatter!(@view(params.RHS[:,ieq]), _schur_ncmats(params), params)
        elseif inputs[:ladapt] == true && SD != NSD_3D()
            DSS_nc_scatter_rhs!(@view(params.RHS[:,ieq]), SD, QT,
                                params.mesh.non_conforming_facets,
                                params.mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                params.q_el, params.q_el_pro, params.q_ghost_c,
                                params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPp_list_cg,
                                params.mesh.gip2ip, params.mesh.cgip_local, ngl-1, params.interp)
        end
    end
    if !lncm && inputs[:ladapt] == true && SD == NSD_3D()
        # all equations in one ghost exchange
        DSS_nc_scatter_rhs_cols!(@view(params.RHS[:,1:neqs]), SD, QT,
                                 params.mesh.non_conforming_facets,
                                 params.mesh.non_conforming_facets_children_ghost, params.cache_ghost_c,
                                 params.q_el_pro,
                                 params.mesh.IPc_list, params.mesh.IPp_list, params.mesh.IPp_list_cg,
                                 params.mesh.gip2ip, params.mesh.cgip_local, ngl-1, params.interp)
    end
end
# end

function inviscid_rhs_el!(u, params,
                          connijk::Array{Int64,4},
                          qe::Matrix{Float64},
                          coords, lsource, S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec, SD::NSD_1D)
    
    @timeit_debug JEXPRESSO_TIMER "u2uaux" u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)

    ngl::Int   = params.mesh.ngl
    npoin::Int = params.mesh.npoin
    nelem::Int = params.mesh.nelem
    neqs::Int  = params.neqs

    xmin = params.xmin; xmax = params.xmax; ymax = params.ymax
    
    for iel=1:nelem   
        for i=1:ngl
            ip = connijk[iel,i,1]
            
            user_primitives!(@view(params.uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(params.uprimitive[i,:]),
                             params.SOL_VARS_TYPE)

            user_flux!(@view(params.F[i,:]),
                       @view(params.G[i,:]), SD,
                       @view(params.uaux[ip,:]),
                       @view(qe[ip,:]),
                       params.mesh,
                       params.CL, params.SOL_VARS_TYPE;
                       neqs=params.neqs, ip=ip)
            
            if lsource
                user_source!(@view(params.S[i,:]),
                             @view(params.uaux[ip,:]),
                             @view(qe[ip,:]),
                             params.mesh.npoin, params.CL, params.SOL_VARS_TYPE;
                             neqs=params.neqs, x=coords[1, ip], y=0.0, xmax=xmax,xmin=xmin)
            end
        end

        _expansion_inviscid!(u, params.neqs, ngl,
                             params.basis.dψ, params.ω,
                             params.F, params.S,
                             params.rhs_el,
                             iel, params.CL, params.QT, SD, params.AD)
        
    end
end

function inviscid_rhs_el!(u, params,
                          connijk::Array{Int64,4},
                          qe::Matrix{Float64},
                          coords,
                          lsource, S_micro_vec, qn_vec, flux_lw_vec,
                          flux_sw_vec, SD::NSD_2D)
    # NOTE: typed function barrier (_inviscid_rhs_el_2d!) reverted -
    # the wider arg list was tripping LLVM codegen / inference setup on
    # theta builds (compile-time crash, no Julia traceback). The 2D
    # path runs fine with FullSpecialize alone; the barrier's
    # incremental ~10-20% wasn't worth losing theta.
    ngl   = params.mesh.ngl
    nelem = params.mesh.nelem

    xmin = params.xmin; xmax = params.xmax; ymax = params.ymax

    # Kinetic-energy/entropy preserving flux differencing (M. Artiano,
    # ported from ma/ab_dev): instead of the pointwise flux F,G we
    # precompute per-node auxiliary states (primitive variables plus the
    # log/power terms needed by the non-linear means) in params.fluxaux
    # and assemble the RHS from symmetric two-point volume fluxes in
    # _expansion_inviscid_KEP!.
    lkep = params.inputs[:lkep]::Bool

    for iel = 1:nelem
        for j = 1:ngl, i=1:ngl

            ip = connijk[iel,i,j]

            if lkep
                user_fluxaux!(@view(params.fluxaux[ip,:]), SD,
                              @view(params.uaux[ip,:]),
                              params.SOL_VARS_TYPE,
                              params.volume_flux)
            else
                user_flux!(@view(params.F[i,j,:]), @view(params.G[i,j,:]), SD,
                           @view(params.uaux[ip,:]),
                           @view(qe[ip,:]),
                           params.mesh,
                           params.CL, params.SOL_VARS_TYPE;
                           neqs=params.neqs, ip=ip)
            end

            if lsource
                user_source!(@view(params.S[i,j,:]),
                             @view(params.uaux[ip,:]),
                             @view(qe[ip,:]),
                             params.mesh.npoin, params.CL, params.SOL_VARS_TYPE;
                             neqs=params.neqs,
                             x=coords[1, ip], y=coords[2, ip], ymax=ymax)

                if (params.inputs[:lmoist])
                    S_micro::Float64 = @inbounds S_micro_vec[ip]
                    flux_lw::Float64 = @inbounds flux_lw_vec[ip]
                    flux_sw::Float64 = @inbounds flux_sw_vec[ip]
                    qn::Float64 = @inbounds qn_vec[ip]
                    add_micro_precip_sources!(@view(params.S[i,j,:]),
                                              @view(params.uaux[ip,:]),
                                              @view(qe[ip,:]),
                                              S_micro, qn, flux_lw, flux_sw, PHYS_CONST,
                                              SD, params.SOL_VARS_TYPE)
                end
            end
        end

        if lkep
            _expansion_inviscid_KEP!(u,
                                     params.neqs, params.mesh.ngl,
                                     params.basis.dψ, params.ω,
                                     params.S,
                                     params.metrics.Je,
                                     params.metrics.dξdx, params.metrics.dξdy,
                                     params.metrics.dηdx, params.metrics.dηdy,
                                     params.rhs_el, iel,
                                     params.fluxaux, connijk,
                                     params.volume_flux,
                                     params.CL, params.QT, SD, params.AD)
        else
            _expansion_inviscid!(u,
                                 params.neqs, params.mesh.ngl,
                                 params.basis.dψ, params.ω,
                                 params.F, params.G, params.S,
                                 params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.rhs_el, iel, params.CL, params.QT, SD, params.AD)
        end

    end
end

function inviscid_rhs_el!(u, params,
                          connijk::Array{Int64,4},
                          qe::Matrix{Float64},
                          coords, lsource, S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec,
                          SD::NSD_3D)

    @timeit_debug JEXPRESSO_TIMER "u2uaux" u2uaux!(@view(params.uaux[:,:]), u, params.neqs, params.mesh.npoin)

    # Typed function barrier (paired with FullSpecialize at the
    # ODEProblem construction site in TimeIntegrators.jl): pull every
    # params.* field out into concretely-typed positional arguments so
    # the hot per-element loop in _inviscid_rhs_el_3d! compiles
    # specialized and non-allocating. Without this barrier the inner
    # loop dereferences `params.F`, `params.G`, etc. directly, which
    # boxes when FullSpecialize ISN'T active and forces extra dispatch
    # work even when it is.
    _inviscid_rhs_el_3d!(u, params.uaux, qe,
                         params.F, params.G, params.H, params.S,
                         params.basis.dψ, params.ω, params.metrics.Je,
                         params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                         params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                         params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                         params.rhs_el, connijk, coords,
                         Int64(params.mesh.ngl), Int64(params.mesh.nelem),
                         Int64(params.neqs), Int64(params.mesh.npoin),
                         params.CL, params.QT, SD, params.AD, params.SOL_VARS_TYPE,
                         params.mesh, params.LST,
                         lsource, params.inputs[:lmoist]::Bool, params.inputs[:LST]::Bool,
                         S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec,
                         params.mesh.connijk, params.mesh.poin_in_bdy_face,
                         params.mesh.elem_to_face, params.mesh.bdy_face_type,
                         Float64(params.xmin), Float64(params.xmax), Float64(params.zmax))
end

function _inviscid_rhs_el_3d!(u, uaux, qe,
                              F, G, H, S,
                              dψ, ω, Je,
                              dξdx, dξdy, dξdz,
                              dηdx, dηdy, dηdz,
                              dζdx, dζdy, dζdz,
                              rhs_el, connijk, coords,
                              ngl, nelem, neqs, npoin,
                              CL, QT, SD, AD, SOL_VARS_TYPE,
                              mesh, LST,
                              lsource, lmoist, lLST,
                              S_micro_vec, qn_vec, flux_lw_vec, flux_sw_vec,
                              connijk_mesh, poin_in_bdy_face,
                              elem_to_face, bdy_face_type,
                              xmin, xmax, zmax)
    for iel = 1:nelem
        for k = 1:ngl, j = 1:ngl, i=1:ngl

            ip = connijk[iel,i,j,k]

            user_flux!(@view(F[i,j,k,:]),
                       @view(G[i,j,k,:]),
                       @view(H[i,j,k,:]),
                       @view(uaux[ip,:]),
                       @view(qe[ip,:]),
                       mesh,
                       CL, SOL_VARS_TYPE;
                       neqs=neqs, ip=ip)

            if lsource
                user_source!(@view(S[i,j,k,:]),
                             @view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             npoin,
                             CL, SOL_VARS_TYPE;
                             neqs=neqs,
                             x=coords[1, ip], y=coords[2, ip], z=coords[3, ip],
                             xmax=xmax, xmin=xmin, zmax=zmax)

                if (lmoist)
                    S_micro::Float64 = @inbounds S_micro_vec[ip]
                    flux_lw::Float64 = @inbounds flux_lw_vec[ip]
                    flux_sw::Float64 = @inbounds flux_sw_vec[ip]
                    qn::Float64 = @inbounds qn_vec[ip]
                    add_micro_precip_sources!(@view(S[i,j,k,:]),
                                              @view(uaux[ip,:]),
                                              @view(qe[ip,:]),
                                              S_micro, qn, flux_lw, flux_sw, PHYS_CONST,
                                              SD, SOL_VARS_TYPE)
                    if (lLST)
                        large_scale_source!(@view(uaux[ip,:]),
                                            @view(qe[ip,:]),
                                            @view(S[i,j,k,:]),
                                            LST.Rad_cool[ip],
                                            LST.T_adv[ip],
                                            LST.q_adv[ip],
                                            SOL_VARS_TYPE)
                    end
                end
            end
        end

        _expansion_inviscid!(u,
                             neqs, ngl,
                             dψ, ω,
                             F, G, H, S,
                             Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             rhs_el, iel,
                             connijk_mesh,
                             coords,
                             poin_in_bdy_face,
                             elem_to_face,
                             bdy_face_type,
                             CL, QT, SD, AD)
    end
end




#
# TYPED FUNCTION BARRIER for the 1D viscous element loop.
#
# `params` is a very large NamedTuple and is inferred ::Any inside
# viscous_rhs_el!, so every params.<field> read in this loop was a dynamic
# lookup and the call to _expansion_visc! could not be resolved at compile
# time. A dynamically dispatched call has to BOX EVERY ARGUMENT, including the
# scalar viscosity -- which is why Float64 was the most-allocated type in the
# sod1d profile, and why declaring the scalar ::Float64 at the call site changed
# nothing: the box is created by the call, not by the read.
#
# Passing the values positionally into this single-method function lets Julia
# specialise on their concrete runtime types, so the dispatch inside becomes
# static and the boxing disappears. Same trick as the shell kernels in
# sphere_rhs.jl.
#
function _visc_el_loop_1d!(rhs_diffxi_el, uprimitive, mu_dsgs, visc_coeff,
                           omega, ngl::Int, dpsi, Je, dxidx, inputs, rhs_el,
                           nelem::Int, neqs::Int, connijk, uaux, qe, SVT,
                           QT, VT, AD, SD, ldsgs::Bool)

    for iel = 1:nelem

        for i = 1:ngl
            ip = connijk[iel,i]
            user_primitives!(@view(uaux[ip,:]), @view(qe[ip,:]),
                             @view(uprimitive[i,:]), SVT)
        end

        if ldsgs
            for ieq = 1:neqs
                _expansion_visc!(rhs_diffxi_el, uprimitive, mu_dsgs[iel, ieq],
                                 omega, ngl, dpsi, Je, dxidx, inputs, rhs_el,
                                 iel, ieq, QT, DSGS(), SD, AD)
            end
        else
            for ieq = 1:neqs
                _expansion_visc!(rhs_diffxi_el, uprimitive, visc_coeff,
                                 omega, ngl, dpsi, Je, dxidx, inputs, rhs_el,
                                 iel, ieq, QT, VT, SD, AD)
            end
        end
    end
    return nothing
end

function viscous_rhs_el!(u, params, connijk::Array{Int64,4}, qe::Matrix{Float64}, SD::NSD_1D)

    nelem::Int = params.mesh.nelem
    ngl::Int   = params.mesh.ngl
    neqs::Int  = params.neqs

    # Marras-style Dynamic SGS: fill the pre-allocated per-element
    # μ_dsgs[1:nelem, 1:neqs] buffer (sized in params_setup.jl) before
    # the visc-expansion loop. Current solution is uaux; BDF2 history
    # is qnm2 (qⁿ⁻¹) and qnm1 (qⁿ⁻²); qe is the equilibrium / reference
    # state — subtracted inside compute_dsgs_viscosity! so the L∞
    # denominators measure perturbations, not the hydrostatic
    # background.
    if params.VT == DSGS()
        TT = eltype(params.μ_dsgs)
        # REBUILD ONLY WHEN THE THREE BDF2 LEVELS ARE CONSISTENT.
        # dsgs_fresh: this is the first RK stage of a step, so uaux is qⁿ.
        # dsgs_hist:  the buffers hold two genuinely distinct past steps.
        # Otherwise hold the previous coefficient (or zero, during the two-step
        # warm-up). See `ldsgs_step` in _build_rhs! for what each protects.
        if params.dsgs_fresh[]
          if !params.dsgs_hist[]
            fill!(params.μ_dsgs, zero(eltype(params.μ_dsgs)))
          else
            compute_dsgs_viscosity!(params.μ_dsgs, DSGS(), SD,
                                    params.uaux, params.dsgs_qnm2, params.dsgs_qnm1,
                                    params.qp.qe,
                                    params.RHS, params.Minv, params.dsgs_wres, params.visc_coeff,
                                    TT(params.Δt),
                                    params.mesh.connijk, params.mesh.Δx,
                                    Int(nelem), Int(ngl);
                                    lglobal_norms = get(params.inputs, :ldsgs_global_norms, false))
          end
        end
        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(nelem), Int(ngl), SD)
    end

    _visc_el_loop_1d!(params.rhs_diffξ_el, params.uprimitive,
                      params.μ_dsgs, params.visc_coeff,
                      params.ω, ngl, params.basis.dψ,
                      params.metrics.Je, params.metrics.dξdx,
                      params.inputs, params.rhs_el,
                      nelem, neqs, connijk, params.uaux, qe,
                      params.SOL_VARS_TYPE, params.QT, params.VT, params.AD, SD,
                      params.VT == DSGS())

    params.rhs_diff_el .= @views (params.rhs_diffξ_el)

end

function viscous_rhs_el!(u, params, connijk::Array{Int64,4}, qe::Matrix{Float64}, SD::NSD_2D)
    # Entropy-stable Navier-Stokes parabolic path (M. Artiano, ported
    # from ma/ab_dev): instead of the per-equation Laplacian of
    # _expansion_visc!, assemble the full viscous flux (deviatoric
    # stress tensor + heat flux, via the problem-side flux_parabolic)
    # for all equations at once from the gradients of the primitive
    # variables (rho, u, v, T). Only valid for the 4-equation
    # total-energy formulation (SOL_VARS_TYPE = TOTAL()); potential
    # temperature is not supported by flux_parabolic yet.
    if params.inputs[:entropy_variables]::Bool
        _viscous_rhs_el_2d_navierstokes!(params.uaux, qe, params.uprimitive,
                            params.rhs_diffξ_el, params.rhs_diffη_el,
                            params.rhs_diff_el, params.visc_coeff, params.ω,
                            Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                            params.metrics.dξdx, params.metrics.dξdy,
                            params.metrics.dηdx, params.metrics.dηdy,
                            params.inputs, params.rhs_el,
                            Int64(params.mesh.nelem), Int64(params.neqs),
                            connijk, Float64(params.mesh.Δeffective_l),
                            params.QT, params.VT, SD, params.AD, params.SOL_VARS_TYPE)
        return
    end

    # Marras-style Dynamic SGS (DSGS) takes a separate path: the per-
    # element coefficient is precomputed by compute_dsgs_viscosity! and
    # then packed into visc_coeff_dsgs (one entry per equation) before
    # _expansion_visc! is called for each element. The 2D _expansion_visc!
    # dispatches SGS_diffusion(::DSGS, ::NSD_2D) which simply returns
    # visc_coeffieq[ieq], so the per-element value flows straight through.
    # Marras-Nazarov DynSGS for the 2D ideal GLM-MHD system. Same three-step
    # shape as the Euler-θ DSGS path below — fill μ_dsgs, broadcast it to
    # nodes for output, then assemble through the shared typed barrier —
    # but the coefficient itself comes from compute_dsgs_viscosity!(::DSGS_MHD)
    # which uses the MHD equation of state, the fast magnetosonic speed and
    # its own step-cadenced BDF2 history. See the header of that function.
    if params.VT == DSGS_MHD()
        TT = eltype(params.μ_dsgs)

        # REBUILD ONLY WHEN THE THREE BDF2 LEVELS ARE CONSISTENT.
        # dsgs_fresh: this is the first RK stage of a step, so uaux is qⁿ.
        # dsgs_hist:  the buffers hold two genuinely distinct past steps.
        # Otherwise hold the previous coefficient (or zero, during the two-step
        # warm-up). See `ldsgs_step` in _build_rhs! for what each protects.
        if params.dsgs_fresh[]
          if !params.dsgs_hist[]
            fill!(params.μ_dsgs, zero(eltype(params.μ_dsgs)))
          else
            compute_dsgs_viscosity!(params.μ_dsgs, DSGS_MHD(), SD,
                                    params.uaux, params.dsgs_qnm2, params.dsgs_qnm1,
                                    params.RHS, params.Minv, params.dsgs_wres, params.visc_coeff,
                                    params.dsgs_avg, params.dsgs_denom,
                                    TT(params.Δt),
                                    params.mesh.connijk, params.mesh.Δelem,
                                    TT(get(params.inputs, :dsgs_gamma, 5.0/3.0)),
                                    TT(get(params.inputs, :dsgs_Prt,   0.7)),
                                    TT(get(params.inputs, :dsgs_C1,    1.0)),
                                    TT(get(params.inputs, :dsgs_C2,    0.5)),
                                    get_mpi_comm(),
                                    Int(params.mesh.nelem), Int(params.mesh.ngl);
                                    lglobal_norms = get(params.inputs, :ldsgs_global_norms, false))
          end
        end

        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(params.mesh.nelem),
                                 Int(params.mesh.ngl), SD)

        _viscous_rhs_el_2d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs,
                                 params.ω,
                                 params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.mesh.connijk, params.inputs, params.rhs_el,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, Float64(params.mesh.Δeffective_l),
                                 params.QT, params.AD, params.SOL_VARS_TYPE,
                                 DSGS_MHD())
        return
    end

    if params.VT == DSGS()
        TT = eltype(params.μ_dsgs)

        # Step 1 — fill the per-equation per-element μ_dsgs buffer. All
        # arguments are concretely typed so compute_dsgs_viscosity!
        # specialises and stays allocation-free.  Subtracting qe inside
        # keeps the L∞ denominators measuring perturbations, not the
        # hydrostatic background.
        Pr_TT = TT(params.inputs[:Pr])
        # REBUILD ONLY WHEN THE THREE BDF2 LEVELS ARE CONSISTENT.
        # dsgs_fresh: this is the first RK stage of a step, so uaux is qⁿ.
        # dsgs_hist:  the buffers hold two genuinely distinct past steps.
        # Otherwise hold the previous coefficient (or zero, during the two-step
        # warm-up). See `ldsgs_step` in _build_rhs! for what each protects.
        if params.dsgs_fresh[]
          if !params.dsgs_hist[]
            fill!(params.μ_dsgs, zero(eltype(params.μ_dsgs)))
          else
            compute_dsgs_viscosity!(params.μ_dsgs, DSGS(), SD,
                                    params.uaux, params.dsgs_qnm2, params.dsgs_qnm1,
                                    params.qp.qe,
                                    params.RHS, params.Minv, params.dsgs_wres, params.visc_coeff,
                                    TT(params.Δt),
                                    params.mesh.connijk, params.mesh.Δelem,
                                    PHYS_CONST, Pr_TT,
                                    Int(params.mesh.nelem), Int(params.mesh.ngl);
                                    ltheta = (params.inputs[:energy_equation] == "theta"),
                                    lglobal_norms = get(params.inputs, :ldsgs_global_norms, false))
          end
        end

        # Step 2 — broadcast μ_dsgs[iel,ieq] onto every node for VTU.
        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(params.mesh.nelem),
                                 Int(params.mesh.ngl), SD)

        # Step 3 — assemble the viscous RHS through the typed barrier.
        _viscous_rhs_el_2d_dsgs!(params.uaux, qe, params.uprimitive,
                                 params.rhs_diffξ_el, params.rhs_diffη_el,
                                 params.rhs_diff_el,
                                 params.visc_coeff_dsgs, params.μ_dsgs,
                                 params.ω,
                                 params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                                 Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                                 params.metrics.dξdx, params.metrics.dξdy,
                                 params.metrics.dηdx, params.metrics.dηdy,
                                 params.mesh.connijk, params.inputs, params.rhs_el,
                                 Int64(params.mesh.nelem), Int64(params.neqs),
                                 connijk, Float64(params.mesh.Δeffective_l),
                                 params.QT, params.AD, params.SOL_VARS_TYPE)
        return
    end

    # 2D typed function barrier (mirrors the 3D pattern at
    # viscous_rhs_el!(NSD_3D) and inviscid_rhs_el!(NSD_3D)). Hoists
    # every params.* field used in the hot loop out into concretely-
    # typed positional arguments so the inner _viscous_rhs_el_2d!
    # compiles fully specialized.
    _viscous_rhs_el_2d!(params.uaux, qe, params.uprimitive,
                        params.rhs_diffξ_el, params.rhs_diffη_el,
                        params.rhs_diff_el, params.visc_coeff, params.ω,
                        params.mp.Tabs, params.mp.qn, params.mp.qsatt,
                        Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                        params.metrics.dξdx, params.metrics.dξdy,
                        params.metrics.dηdx, params.metrics.dηdy,
                        params.mesh.connijk, params.inputs, params.rhs_el,
                        Int64(params.mesh.nelem), Int64(params.neqs),
                        connijk, Float64(params.mesh.Δeffective_l),
                        params.mesh.Δelem_filter, Int64(params.mesh.nop),
                        params.QT, params.VT, SD, params.AD, params.SOL_VARS_TYPE,
                        params.sgs, params.mp)
end

# Function barrier for the 2D DSGS viscous assembly. Mirrors
# _viscous_rhs_el_2d!  — every argument is a concretely typed array
# or scalar so the per-element loop compiles fully specialised and
# allocates nothing.
#
# μ_dsgs[iel, ieq] already carries the per-equation coefficient set
# by compute_dsgs_viscosity!:
#   ieq = 1 : β on ρ — zero on the Euler-θ path (Marras eq. 10 drops
#             mass diffusion), the β = μ/‖ρ‖∞,K of Nazarov & Hoffman
#             eq. (3.7) on the total-energy path
#   ieq = 2 : μ on the x-momentum
#   ieq = 3 : μ on the y-momentum
#   ieq = 4 : κ on the energy/θ equation (already scaled by Pr/(γ-1))
# All this loop needs to do is unpack μ_dsgs[iel, :] into the per-
# element visc_coeff_dsgs scratch and pass it to the generic 2D
# _expansion_visc!.
function _viscous_rhs_el_2d_dsgs!(uaux, qe, uprimitive,
                                  rhs_diffξ_el, rhs_diffη_el,
                                  rhs_diff_el,
                                  visc_coeff_dsgs, μ_dsgs,
                                  ω,
                                  Tabs, qn_mp, qsatt,
                                  ngl, dψ, Je,
                                  dξdx, dξdy,
                                  dηdx, dηdy,
                                  connijk_mesh, inputs, rhs_el,
                                  nelem, neqs,
                                  connijk, Δ,
                                  QT, AD, SOL_VARS_TYPE,
                                  VT = DSGS())

    for iel = 1:nelem
        # Slot 1 is whatever compute_dsgs_viscosity! decided: identically
        # zero for Marras eq. (10), β for Nazarov & Hoffman eq. (3.7).
        for ieq = 1:neqs
            visc_coeff_dsgs[ieq] = μ_dsgs[iel, ieq]
        end

        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel,i,j]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,:]),
                             SOL_VARS_TYPE)
        end

        for ieq = 1:neqs
            _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                             uprimitive,
                             visc_coeff_dsgs,
                             ω,
                             Tabs, qn_mp, qsatt,
                             uaux,
                             ngl,
                             dψ, Je,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             connijk_mesh,
                             inputs, rhs_el,
                             iel, ieq,
                             QT, VT, NSD_2D(), AD; Δ=Δ)
        end
    end

    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el)
end

function _viscous_rhs_el_2d!(uaux, qe, uprimitive,
                             rhs_diffξ_el, rhs_diffη_el,
                             rhs_diff_el, visc_coeff, ω,
                             Tabs, qn_mp, qsatt,
                             ngl, dψ, Je,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             connijk_mesh, inputs, rhs_el,
                             nelem, neqs,
                             connijk, Δ,
                             Δelem_filter, nop,
                             QT, VT, SD, AD, SOL_VARS_TYPE,
                             sgs, mp)
    micro = size(Tabs, 1)
    # See _viscous_rhs_el_3d!: prefer the per-element, isotropy-aware filter
    # width over the single global Δeffective_l.
    luse_local_Δ = length(Δelem_filter) == nelem && nop > 0
    Δ_effective  = Δ
    for iel = 1:nelem
        Δ_effective = luse_local_Δ ? Δelem_filter[iel]/nop : Δ
        for j = 1:ngl, i=1:ngl
            ip = connijk[iel,i,j]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,:]),
                             SOL_VARS_TYPE)
        end

        if sgs isa AbstractSGSModel
            compute_sgs_cache!(sgs, uprimitive, mp, uaux,
                               ngl, dψ,
                               dξdx, dξdy,
                               dηdx, dηdy,
                               connijk_mesh, iel, Δ_effective^2,
                               micro, SD)
        end

        for ieq = 1:neqs
            if sgs isa AbstractSGSModel
                _expansion_visc!(rhs_diffξ_el,
                                 rhs_diffη_el,
                                 uprimitive,
                                 visc_coeff,
                                 ω,
                                 Tabs,
                                 qn_mp,
                                 qsatt,
                                 uaux,
                                 ngl,
                                 dψ,
                                 Je,
                                 dξdx, dξdy,
                                 dηdx, dηdy,
                                 connijk_mesh,
                                 inputs, rhs_el,
                                 iel, ieq, sgs,
                                 QT, VT, SD, AD; Δ=Δ_effective)
            else
                _expansion_visc!(rhs_diffξ_el,
                                 rhs_diffη_el,
                                 uprimitive,
                                 visc_coeff,
                                 ω,
                                 Tabs,
                                 qn_mp,
                                 qsatt,
                                 uaux,
                                 ngl,
                                 dψ,
                                 Je,
                                 dξdx, dξdy,
                                 dηdx, dηdy,
                                 connijk_mesh,
                                 inputs, rhs_el,
                                 iel, ieq,
                                 QT, VT, SD, AD; Δ=Δ_effective)
            end
        end
    end

    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el)
end

# Typed function barrier for the entropy-stable Navier-Stokes parabolic
# assembly (mirrors _viscous_rhs_el_2d!): fills uprimitive with
# (rho, u, v, T) per node and calls the all-equations-at-once
# _expansion_visc_navierstokes! per element.
function _viscous_rhs_el_2d_navierstokes!(uaux, qe, uprimitive,
                             rhs_diffξ_el, rhs_diffη_el,
                             rhs_diff_el, visc_coeff, ω,
                             ngl, dψ, Je,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             inputs, rhs_el,
                             nelem, neqs,
                             connijk, Δ,
                             QT, VT, SD, AD, SOL_VARS_TYPE)
    for iel = 1:nelem
        for j = 1:ngl, i=1:ngl
            ip = connijk[iel,i,j]
            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,:]),
                             SOL_VARS_TYPE)
        end

        _expansion_visc_navierstokes!(rhs_diffξ_el,
                                      rhs_diffη_el,
                                      uprimitive,
                                      visc_coeff,
                                      ω,
                                      ngl,
                                      dψ,
                                      Je,
                                      dξdx, dξdy,
                                      dηdx, dηdy,
                                      inputs, rhs_el,
                                      iel, neqs,
                                      QT, VT, SD, AD; Δ=Δ)
    end

    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el)
end


function viscous_rhs_el!(u, params, connijk::Array{Int64,4}, qe::Matrix{Float64}, SD::NSD_3D)

    # DynSGS-3D: the eddy viscosity is per ELEMENT and needs DOMAIN norms, so
    # it cannot be built inside the per-element loop the way Smagorinsky's is.
    # Fill it here, once per RHS call, straight into the closure struct; from
    # there compute_sgs_cache!(::SGS_DSGS) broadcasts it onto the element's
    # nodes and the rest of _viscous_rhs_el_3d! -- the full stress tensor, the
    # Pr_t split on θ, everything -- runs completely unchanged. See the header
    # of compute_dsgs_viscosity!(::SGS_DSGS, ::NSD_3D) in SGS.jl.
    #
    # params.RHS is the DSS-assembled WEAK-form inviscid RHS at this point in
    # _build_rhs! (mass-matrix division comes at the end, the Neumann surface
    # flux later still), which is the state the residual is defined against.
    if params.sgs isa SGS_DSGS
        TT = eltype(params.μ_dsgs)
        # REBUILD ONLY WHEN THE THREE BDF2 LEVELS ARE CONSISTENT.
        # dsgs_fresh: this is the first RK stage of a step, so uaux is qⁿ.
        # dsgs_hist:  the buffers hold two genuinely distinct past steps.
        # Otherwise hold the previous coefficient (or zero, during the two-step
        # warm-up). See `ldsgs_step` in _build_rhs! for what each protects.
        #
        # μ_el is what the RHS actually applies (SGS_diffusion reads it through
        # compute_sgs_cache!); μ_dsgs is only the VTK diagnostic. The warm-up
        # branch has to zero BOTH, or the run would spend its first two steps
        # applying whatever the buffer happened to be initialised with.
        if params.dsgs_fresh[]
          if !params.dsgs_hist[]
            fill!(params.μ_dsgs,  zero(eltype(params.μ_dsgs)))
            fill!(params.sgs.μ_el, zero(eltype(params.sgs.μ_el)))
            fill!(params.sgs.ν_el, zero(eltype(params.sgs.ν_el)))
          else
            compute_dsgs_viscosity!(params.sgs, SD,
                                    params.μ_dsgs,
                                    params.uaux, params.dsgs_qnm2, params.dsgs_qnm1,
                                    params.qp.qe,
                                    params.RHS, params.Minv, params.dsgs_wres, params.visc_coeff,
                                    TT(params.Δt),
                                    params.mesh.connijk,
                                    params.mesh.Δelem_filter,
                                    TT(params.mesh.Δeffective_l),
                                    Int(params.mesh.nop),
                                    PHYS_CONST,
                                    params.mesh.parts.comm,
                                    Int(params.mesh.nelem), Int(params.mesh.ngl),
                                    Int(params.neqs);
                                    lpert = params.SOL_VARS_TYPE == PERT(),
                                    lglobal_norms = get(params.inputs, :ldsgs_global_norms, false))
            # THE RAMP IS APPLIED TO THE OUTPUT, not to C1: C1 = 1.0 is fixed by
            # the model's derivation and is not a knob. Scaling mu_res after the
            # fact leaves min(mu_max, mu_res) meaning what it meant -- the cap is
            # not ramped, because a cap that grows is not a cap.
            #
            # nu_el is scaled with the others so the monitor keeps reporting what
            # is actually applied rather than what was computed.
            _ramp = TT(DSGS_RAMP[])
            if _ramp < one(TT)
                @. params.μ_dsgs   *= _ramp
                @. params.sgs.μ_el *= _ramp
                @. params.sgs.ν_el *= _ramp
            end
          end
        end

        # Diagnostic only: this is what write_output.jl turns into the
        # mu_dsgs_<var> VTK fields. What the RHS applies comes from
        # sgs.μ_el via SGS_diffusion.
        broadcast_dsgs_to_nodes!(params.μ_dsgs_pnode, params.μ_dsgs,
                                 params.mesh.connijk,
                                 Int(params.mesh.nelem),
                                 Int(params.mesh.ngl), SD)
    end

    # Typed function barrier (paired with FullSpecialize at the
    # ODEProblem construction site in TimeIntegrators.jl): pull every
    # params.* field used in the hot loop out into concretely-typed
    # positional arguments so the inner _viscous_rhs_el_3d! compiles
    # fully specialized and non-allocating. The VREM/Smagorinsky hot
    # loop accesses ~20 params.* fields per element and dominated the
    # per-step cost without this barrier.
    _viscous_rhs_el_3d!(params.uaux, qe, params.uprimitive,
                        params.rhs_diffξ_el, params.rhs_diffη_el, params.rhs_diffζ_el,
                        params.rhs_diff_el, params.visc_coeff, params.ω,
                        Int64(params.mesh.ngl), params.basis.dψ, params.metrics.Je,
                        params.metrics.dξdx, params.metrics.dξdy, params.metrics.dξdz,
                        params.metrics.dηdx, params.metrics.dηdy, params.metrics.dηdz,
                        params.metrics.dζdx, params.metrics.dζdy, params.metrics.dζdz,
                        params.rhs_el, params.mesh.connijk,
                        params.mesh.coords, params.mesh.poin_in_bdy_face,
                        params.mesh.elem_to_face, params.mesh.bdy_face_type,
                        Int64(params.mesh.nelem), Int64(params.neqs),
                        params.mesh.ad_lvl, connijk, Float64(params.mesh.Δeffective_l),
                        params.mesh.Δelem_filter, Int64(params.mesh.nop),
                        params.QT, params.VT, SD, params.AD, params.SOL_VARS_TYPE,
                        params.sgs, params.mp)
end

function _viscous_rhs_el_3d!(uaux, qe, uprimitive,
                             rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                             rhs_diff_el, visc_coeff, ω,
                             ngl, dψ, Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             rhs_el, connijk_mesh,
                             coords, poin_in_bdy_face,
                             elem_to_face, bdy_face_type,
                             nelem, neqs,
                             ad_lvl, connijk, Δ,
                             Δelem_filter, nop,
                             QT, VT, SD, AD, SOL_VARS_TYPE,
                             sgs, mp)
    Δ_effective = Δ
    micro = size(mp.Tabs, 1)
    # Δ_effective is the LES FILTER WIDTH, and nu_t = (C_s*Δ)^2 |S| makes it a
    # direct multiplier on how dissipative the run is.
    #
    # Δelem_filter is per element and is chosen ONCE, by
    # compute_element_size_driver from :les_filter_width (default :max =
    # max(dx,dy,dz)); see the comment there for why the coarsest direction is
    # the right one and not the cell volume.
    #
    # Δ (= mesh.Δeffective_l) is only the fallback for a mesh built before
    # Δelem_filter existed: ONE number for the whole domain, the largest
    # element's shortest edge over nop -- neither local nor consistent with the
    # choice above, which is why it is a fallback and not a mode.
    luse_local_Δ = length(Δelem_filter) == nelem && nop > 0

    for iel = 1:nelem
        Δ_effective = luse_local_Δ ? Δelem_filter[iel]/nop : calculate_effective_delta(Δ, ad_lvl[iel])
        for k = 1:ngl, j = 1:ngl, i=1:ngl
            ip = connijk[iel,i,j,k]

            user_primitives!(@view(uaux[ip,:]),
                             @view(qe[ip,:]),
                             @view(uprimitive[i,j,k,:]),
                             SOL_VARS_TYPE)
        end

        if sgs isa AbstractSGSModel
            compute_sgs_cache!(sgs, uprimitive, mp, uaux,
                               ngl, dψ,
                               dξdx, dξdy, dξdz,
                               dηdx, dηdy, dηdz,
                               dζdx, dζdy, dζdz,
                               connijk_mesh, iel, Δ_effective^2,
                               micro, SD)
        end

        for ieq = 1:neqs
            _expansion_visc!(rhs_diffξ_el,
                             rhs_diffη_el,
                             rhs_diffζ_el,
                             uprimitive,
                             visc_coeff,
                             ω,
                             ngl,
                             dψ,
                             Je,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             rhs_el, iel, ieq,
                             connijk_mesh,
                             coords,
                             poin_in_bdy_face, elem_to_face,
                             bdy_face_type,
                             sgs,
                             QT, VT, SD, AD
                             )

        end
    end
    rhs_diff_el .= @views (rhs_diffξ_el .+ rhs_diffη_el .+ rhs_diffζ_el)
end


function _expansion_inviscid!(u, params, iel, ::CL, QT::Inexact, SD::NSD_1D, AD::FD)

    ngl   = params.mesh.ngl
    neqs  = params.neqs
    npoin = params.mesh.npoin

    for ieq = 1:neqs
        for i = 1:ngl
            ip = params.mesh.connijk[iel,i,1]
            if (ip < npoin)
                params.RHS[ip,ieq] = 0.5*(u[ip+1] - u[ip])/(params.mesh.Δx[ip])
            end
        end
    end
    nothing
end


function _expansion_inviscid!(u, neqs, ngl,
                              dψ, ω,
                              F, S,
                              rhs_el,
                              iel, ::CL, QT::Inexact, SD::NSD_1D, AD::ContGal)
    for ieq = 1:neqs
        for i=1:ngl
            dFdξ = 0.0
            for k = 1:ngl
                dFdξ += dψ[k,i]*F[k,ieq]
            end
            rhs_el[iel,i,ieq] -= ω[i]*dFdξ - ω[i]*S[i,ieq]
        end
    end
end


function _expansion_inviscid!(u, params, iel, ::CL, QT::Inexact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, neqs, ngl, dψ, ω,
                              F, G, S,
                              Je,
                              dξdx, dξdy,
                              dηdx, dηdy,
                              rhs_el, iel,
                              ::CL, QT::Inexact, SD::NSD_2D, AD::ContGal)

    for ieq=1:neqs
        for j=1:ngl
            ωj = ω[j]
            for i=1:ngl

                @inbounds begin
                    Jeij = Je[iel,i,j]
                    ωJac = ω[i]*ωj*Jeij

                    dFdξ = 0.0
                    dFdη = 0.0
                    dGdξ = 0.0
                    dGdη = 0.0
                    @turbo for k = 1:ngl
                        dFdξ += dψ[k,i]*F[k,j,ieq]
                        dFdη += dψ[k,j]*F[i,k,ieq]
                        
                        dGdξ += dψ[k,i]*G[k,j,ieq]
                        dGdη += dψ[k,j]*G[i,k,ieq]
                    end
                    dξdx_ij = dξdx[iel,i,j]
                    dξdy_ij = dξdy[iel,i,j]
                    dηdx_ij = dηdx[iel,i,j]
                    dηdy_ij = dηdy[iel,i,j]
                    
                    dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij
                    dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij

                    rhs_el[iel,i,j,ieq] -=  ωJac*((dFdx + dGdy) - S[i,j,ieq])
                end
            end
        end
    end
end

#
# Kinetic-energy/entropy preserving (KEP) flux-differencing expansion
# (M. Artiano, ported from ma/ab_dev).
#
# fluxaux[ip,:] holds the per-node auxiliary state written by
# user_fluxaux! (primitive variables plus e.g. log(ρ), log(p), ρθ^(γ-1)
# whenever the two-point flux needs logarithmic/Stolarsky means), and
# flux_turbo(aux_l, aux_r, volume_flux_type) evaluates the symmetric
# two-point volume flux (kennedy_gruber, ranocha, artiano_*, central_*).
#
# The accumulators are local SVectors (flux_turbo returns SVectors), so
# the hot loop is fully type-stable and allocation-free — the scratch
# arrays (dFdξ/dFdη/...) of the original ma/ab_dev implementation are
# not needed here.
#
function _expansion_inviscid_KEP!(u, neqs, ngl, dψ, ω,
                                  S,
                                  Je,
                                  dξdx, dξdy,
                                  dηdx, dηdy,
                                  rhs_el, iel,
                                  fluxaux, connijk,
                                  volume_flux_type,
                                  ::CL, QT::Inexact, SD::NSD_2D, AD::ContGal)

    for j=1:ngl
        ωj = ω[j]
        for i=1:ngl

            @inbounds begin
                ip   = connijk[iel,i,j]
                ωJac = ω[i]*ωj*Je[iel,i,j]

                aux_ij = @view(fluxaux[ip,:])

                # k = 1 seeds the SVector accumulators, k = 2:ngl accumulates:
                kjp = connijk[iel,1,j]
                ikp = connijk[iel,i,1]
                F_kj, G_kj = flux_turbo(aux_ij, @view(fluxaux[kjp,:]), volume_flux_type)
                F_ik, G_ik = flux_turbo(aux_ij, @view(fluxaux[ikp,:]), volume_flux_type)
                dFdξ = (2.0*dψ[1,i])*F_kj
                dGdξ = (2.0*dψ[1,i])*G_kj
                dFdη = (2.0*dψ[1,j])*F_ik
                dGdη = (2.0*dψ[1,j])*G_ik
                for k = 2:ngl
                    kjp = connijk[iel,k,j]
                    ikp = connijk[iel,i,k]
                    F_kj, G_kj = flux_turbo(aux_ij, @view(fluxaux[kjp,:]), volume_flux_type)
                    F_ik, G_ik = flux_turbo(aux_ij, @view(fluxaux[ikp,:]), volume_flux_type)
                    dFdξ += (2.0*dψ[k,i])*F_kj
                    dGdξ += (2.0*dψ[k,i])*G_kj
                    dFdη += (2.0*dψ[k,j])*F_ik
                    dGdη += (2.0*dψ[k,j])*G_ik
                end

                dξdx_ij = dξdx[iel,i,j]
                dξdy_ij = dξdy[iel,i,j]
                dηdx_ij = dηdx[iel,i,j]
                dηdy_ij = dηdy[iel,i,j]

                dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij
                dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij

                for ieq=1:neqs
                    rhs_el[iel,i,j,ieq] -= 1.5*ωJac*((dFdx[ieq] + dGdy[ieq]) - S[i,j,ieq])
                end
            end
        end
    end
end

function _expansion_inviscid!(u, neqs, ngl, dψ, ω,
                              F, G, H, S,
                              Je,
                              dξdx, dξdy, dξdz,
                              dηdx, dηdy, dηdz,
                              dζdx, dζdy, dζdz,
                              rhs_el, iel,
                              connijk,
                              coords,
                              poin_in_bdy_face,
                              elem_to_face,
                              bdy_face_type,
                              ::CL, QT::Inexact, SD::NSD_3D, AD::ContGal)
    
    for ieq=1:neqs
        for k=1:ngl
            for j=1:ngl

                ωj = ω[j]
                ωk = ω[k]
                ωjk = ωj * ωk
                
                for i=1:ngl

                    @inbounds begin
                        Je_ijk = Je[iel,i,j,k]
                        ωJac = ω[i] * ωjk * Je_ijk
                        
                        dFdξ = 0.0
                        dFdη = 0.0
                        dFdζ = 0.0
                        
                        dGdξ = 0.0
                        dGdη = 0.0
                        dGdζ = 0.0

                        dHdξ = 0.0
                        dHdη = 0.0
                        dHdζ = 0.0
                        @turbo for m = 1:ngl
                            dFdξ += dψ[m,i]*F[m,j,k,ieq]
                            dFdη += dψ[m,j]*F[i,m,k,ieq]
                            dFdζ += dψ[m,k]*F[i,j,m,ieq]
                            
                            dGdξ += dψ[m,i]*G[m,j,k,ieq]
                            dGdη += dψ[m,j]*G[i,m,k,ieq]
                            dGdζ += dψ[m,k]*G[i,j,m,ieq]
                            
                            dHdξ += dψ[m,i]*H[m,j,k,ieq]
                            dHdη += dψ[m,j]*H[i,m,k,ieq]
                            dHdζ += dψ[m,k]*H[i,j,m,ieq]
                        end
                        dξdx_ij = dξdx[iel,i,j,k]
                        dξdy_ij = dξdy[iel,i,j,k]
                        dξdz_ij = dξdz[iel,i,j,k]
                        
                        dηdx_ij = dηdx[iel,i,j,k]
                        dηdy_ij = dηdy[iel,i,j,k]
                        dηdz_ij = dηdz[iel,i,j,k]

                        dζdx_ij = dζdx[iel,i,j,k]
                        dζdy_ij = dζdy[iel,i,j,k]
                        dζdz_ij = dζdz[iel,i,j,k]
                        
                        dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij + dFdζ*dζdx_ij
                        dGdx = dGdξ*dξdx_ij + dGdη*dηdx_ij + dGdζ*dζdx_ij
                        dHdx = dHdξ*dξdx_ij + dHdη*dηdx_ij + dHdζ*dζdx_ij

                        dFdy = dFdξ*dξdy_ij + dFdη*dηdy_ij + dFdζ*dζdy_ij
                        dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij + dGdζ*dζdy_ij
                        dHdy = dHdξ*dξdy_ij + dHdη*dηdy_ij + dHdζ*dζdy_ij
                        
                        dFdz = dFdξ*dξdz_ij + dFdη*dηdz_ij + dFdζ*dζdz_ij
                        dGdz = dGdξ*dξdz_ij + dGdη*dηdz_ij + dGdζ*dζdz_ij
                        dHdz = dHdξ*dξdz_ij + dHdη*dηdz_ij + dHdζ*dζdz_ij
                        
                        auxi = ωJac*((dFdx + dGdy + dHdz) - S[i,j,k,ieq])
                        rhs_el[iel,i,j,k,ieq] -= auxi
                    end
                end
            end
        end
    end
end

function _expansion_inviscid!(u, params, iel, ::CL, QT::Exact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, params, iel, ::CL, QT::Exact, SD::NSD_2D, AD::ContGal)
    
    N    = params.mesh.ngl
    Q    = N + 1
    neqs = params.neqs
    
    for ieq=1:neqs
        for l=1:Q
            ωl = ω[l]
            for k=1:Q
                @inbounds begin
                    Je_kl = Je[iel,k,l]
                    ωJac = ω[k] * ωl * Je_kl
                    
                    dFdξ = 0.0
                    dFdη = 0.0
                    dGdξ = 0.0
                    dGdη = 0.0
                    for n = 1:N
                        for m = 1:N
                            dFdξ += params.basis.dψ[m,k]* params.basis.ψ[n,l]*params.F[m,n,ieq]
                            dFdη +=  params.basis.ψ[m,k]*params.basis.dψ[n,l]*params.F[m,n,ieq]
                            
                            dGdξ += params.basis.dψ[m,k]* params.basis.ψ[n,l]*params.G[m,n,ieq]
                            dGdη +=  params.basis.ψ[m,k]*params.basis.dψ[n,l]*params.G[m,n,ieq]
                        end
                    end
                    
                    dξdx_kl = params.metrics.dξdx[iel,k,l]
                    dξdy_kl = params.metrics.dξdy[iel,k,l]
                    dηdx_kl = params.metrics.dηdx[iel,k,l]
                    dηdy_kl = params.metrics.dηdy[iel,k,l]
                    for j = 1:N
                        for i = 1:N
                            dFdx = dFdξ*dξdx_kl + dFdη*dηdx_kl
                            dGdx = dGdξ*dξdx_kl + dGdη*dηdx_kl

                            dFdy = dFdξ*dξdy_kl + dFdη*dηdy_kl
                            dGdy = dGdξ*dξdy_kl + dGdη*dηdy_kl
                            
                            auxi = ωJac*params.basis.ψ[i,k]*params.basis.ψ[j,l]*((dFdx + dGdy) - params.S[i,j,ieq])
                            params.rhs_el[iel,i,j,ieq] -= auxi
                        end
                    end
                end
            end
        end
    end
end

function _expansion_inviscid!(u, params, iel, ::NCL, QT::Inexact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, params, iel, ::NCL, QT::Inexact, SD::NSD_2D, AD::ContGal)

    neqs = params.neqs
    ngl  = params.mesh.ngl
    
    for ieq=1:neqs
        for j=1:ngl
            ωj = ω[j]
            for i=1:ngl

                @inbounds begin
                    Je_ij = Je[iel,i,j]                
                    ωJac  = ω[i]*ωj*Je_ij
                    
                    dFdξ = 0.0; dFdη = 0.0
                    dGdξ = 0.0; dGdη = 0.0
                    dpdξ = 0.0; dpdη = 0.0               
                    for k = 1:ngl
                        dFdξ += params.basis.dψ[k,i]*params.F[k,j,ieq]
                        dFdη += params.basis.dψ[k,j]*params.F[i,k,ieq]
                        
                        dGdξ += params.basis.dψ[k,i]*params.G[k,j,ieq]
                        dGdη += params.basis.dψ[k,j]*params.G[i,k,ieq]
                        
                        dpdξ += params.basis.dψ[k,i]*params.uprimitive[k,j,params.neqs+1]
                        dpdη += params.basis.dψ[k,j]*params.uprimitive[i,k,params.neqs+1]
                    end
                    dξdx_ij = params.metrics.dξdx[iel,i,j]
                    dξdy_ij = params.metrics.dξdy[iel,i,j]
                    dηdx_ij = params.metrics.dηdx[iel,i,j]
                    dηdy_ij = params.metrics.dηdy[iel,i,j]
                    
                    dFdx = dFdξ*dξdx_ij + dFdη*dηdx_ij            
                    dFdy = dFdξ*dξdy_ij + dFdη*dηdy_ij

                    dGdx = dGdξ*dξdx_ij + dGdη*dηdx_ij            
                    dGdy = dGdξ*dξdy_ij + dGdη*dηdy_ij
                    
                    dpdx = dpdξ*dξdx_ij + dpdη*dηdx_ij            
                    dpdy = dpdξ*dξdy_ij + dpdη*dηdy_ij

                    ρij = params.uprimitive[i,j,1]
                    uij = params.uprimitive[i,j,2]
                    vij = params.uprimitive[i,j,3]
                    
                    if (ieq == 1)
                        auxi = ωJac*(dFdx + dGdy)
                    elseif(ieq == 2)
                        auxi = ωJac*(uij*dFdx + vij*dGdy + dpdx/ρij)
                    elseif(ieq == 3)
                        auxi = ωJac*(uij*dFdx + vij*dGdy + dpdy/ρij - params.S[i,j,ieq])
                    elseif(ieq == 4)
                        auxi = ωJac*(uij*dFdx + vij*dGdy)
                    end
                    
                    params.rhs_el[iel,i,j,ieq] -= auxi
                end
            end
        end
    end        
end


function _expansion_inviscid!(u, params, iel, ::NCL, QT::Exact, SD::NSD_2D, AD::FD) nothing end

function _expansion_inviscid!(u, params, iel, ::NCL, QT::Exact, SD::NSD_2D, AD::ContGal)

    N = params.mesh.ngl
    Q = N + 1
    
    for l=1:Q
        ωl = ω[l]
        for k=1:Q

            @inbounds begin
                ωJac = ω[k]*ωl*Je[ie,k,l]
                
                dρudξ = 0.0; dρudη = 0.0
                dρvdξ = 0.0; dρvdη = 0.0
                dudξ  = 0.0; dudη  = 0.0
                dvdξ  = 0.0; dvdη  = 0.0
                dθdξ  = 0.0; dθdη  = 0.0
                dpdξ  = 0.0; dpdη  = 0.0         
                
                ρkl = 0.0; ukl = 0.0; vkl = 0.0; Skl = 0.0
                for n=1:N
                    for m=1:N
                        ψmk = params.basis.ψ[m,k]
                        ψnl = params.basis.ψ[n,l]
                        
                        dψmk_ψnl = params.basis.dψ[m,k]* params.basis.ψ[n,l]
                        ψmk_dψnl = params.basis.ψ[m,k]*params.basis.dψ[n,l]
                        
                        dρudξ += dψmk_ψnl*params.F[m,n,1]
                        dρudη +=  ψmk_dψnl*params.F[m,n,1]
                        
                        dρvdξ += dψmk_ψnl*params.G[m,n,1]
                        dρvdη +=  ψmk_dψnl*params.G[m,n,1]
                        
                        dudξ += dψmk_ψnl*params.uprimitive[m,n,2]
                        dudη +=  ψmk_dψnl*params.uprimitive[m,n,2]

                        dvdξ += dψmk_ψnl*params.uprimitive[m,n,3]
                        dvdη +=  ψmk_dψnl*params.uprimitive[m,n,3]
                        
                        dθdξ += dψmk_ψnl*params.uprimitive[m,n,4]
                        dθdη +=  ψmk_dψnl*params.uprimitive[m,n,4]

                        dpdξ += dψmk_ψnl*params.uprimitive[m,n,params.neqs+1]
                        dpdη +=  ψmk_dψnl*params.uprimitive[m,n,params.neqs+1]

                        ρkl += ψmk*ψnl*params.uprimitive[m,n,1]
                        ukl += ψmk*ψnl*params.uprimitive[m,n,2]
                        vkl += ψmk*ψnl*params.uprimitive[m,n,3]
                        Skl += ψmk*ψnl*params.S[m,n,3]
                    end
                end

                dξdx_kl = params.metrics.dξdx[iel,k,l]
                dξdy_kl = params.metrics.dξdy[iel,k,l]
                dηdx_kl = params.metrics.dηdx[iel,k,l]
                dηdy_kl = params.metrics.dηdy[iel,k,l]
                
                dρudx = dρudξ*dξdx_kl + dρudη*dηdx_kl            
                dρudy = dρudξ*dξdy_kl + dρudη*dηdy_kl
                dρvdx = dρvdξ*dξdx_kl + dρvdη*dηdx_kl            
                dρvdy = dρvdξ*dξdy_kl + dρvdη*dηdy_kl
                
                dudx = dudξ*dξdx_kl + dudη*dηdx_kl            
                dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                
                dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl            
                dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl
                
                dθdx = dθdξ*dξdx_kl + dθdη*dηdx_kl            
                dθdy = dθdξ*dξdy_kl + dθdη*dηdy_kl

                dpdx = dpdξ*dξdx_kl + dpdη*dηdx_kl            
                dpdy = dpdξ*dξdy_kl + dpdη*dηdy_kl


                for j=1:N
                    for i=1:N

                        ψikψjl = params.basis.ψ[i,k]*params.basis.ψ[j,l]
                        
                        params.rhs_el[iel,i,j,1] -= ψikψjl*ωJac*(dρudx + dρvdy)
                        
                        params.rhs_el[iel,i,j,2] -= ψikψjl*ωJac*(ukl*dudx + vkl*dudy + dpdx/ρkl)
                        params.rhs_el[iel,i,j,3] -= ψikψjl*ωJac*(ukl*dvdx + vkl*dvdy + dpdy/ρkl - Skl)
                        params.rhs_el[iel,i,j,4] -= ψikψjl*ωJac*(ukl*dθdx + vkl*dθdy)
                    end
                end
            end
        end
    end
end


function _expansion_visc!(rhs_diffξ_el, uprimitiveieq, visc_coeffieq, ω,
                          ngl, dψ, Je, dξdx, inputs, rhs_el, iel, ieq,
                          QT::Inexact, VT::AV, SD::NSD_1D, ::ContGal; Δ=1.0, lrichardson=false)

    # Weak form  -∫(dψ_i/dx) μ (dq/dx) dx
    #   = -Σ_k ωJac_k · (dξ/dx)_k · μ · (dq/dx)_k · (dψ_i/dξ)_k
    # ωJac = ω · Je, Je = dx/dξ, (dξ/dx) is the metric coefficient.
    for k = 1:ngl
        ωJac    = ω[k]*Je[iel,k]
        dξdx_k  = dξdx[iel,k]

        dqdξ = 0.0
        @turbo for ii = 1:ngl
            dqdξ += dψ[ii,k]*uprimitiveieq[ii,ieq]
        end

        dqdx   = dqdξ*dξdx_k
        flux_x = visc_coeffieq[ieq]*dqdx

        integrand = ωJac*dξdx_k*flux_x

        @turbo for i = 1:ngl
            rhs_diffξ_el[iel,i,ieq] -= dψ[i,k]*integrand
        end
    end
end

# Marras-style Dynamic SGS (DSGS) for 1D: viscosity coefficient is a per-element
# scalar μ_el (precomputed by compute_dsgs_viscosity! before the visc loop).
function _expansion_visc!(rhs_diffξ_el, uprimitiveieq, μ_el, ω,
                          ngl, dψ, Je, dξdx, inputs, rhs_el, iel, ieq,
                          QT::Inexact, VT::DSGS, SD::NSD_1D, ::ContGal; Δ=1.0, lrichardson=false)

    for k = 1:ngl
        ωJac    = ω[k]*Je[iel,k]
        dξdx_k  = dξdx[iel,k]

        dqdξ = 0.0
        @turbo for ii = 1:ngl
            dqdξ += dψ[ii,k]*uprimitiveieq[ii,ieq]
        end

        dqdx   = dqdξ*dξdx_k
        flux_x = μ_el*dqdx

        integrand = ωJac*dξdx_k*flux_x

        @turbo for i = 1:ngl
            rhs_diffξ_el[iel,i,ieq] -= dψ[i,k]*integrand
        end
    end
end


function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, uprimitiveieq, visc_coeffieq, ω,
                          mesh, basis, metrics, inputs, rhs_el, iel, ieq,
                          QT::Inexact, VT, SD::NSD_2D, ::FD)
    nothing
end

function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy,
                          dηdx, dηdy,
                          connijk,
                          inputs, rhs_el,
                          iel, ieq,
                          QT::Inexact, VT::AV, SD::NSD_2D, ::ContGal; Δ=1.0)

    # Total-energy form: the energy slot also needs the viscous-work term
    # ∂(τ_ij u_j)/∂x_i so momentum dissipation is returned to the energy
    # budget. ρθ has no such term, so the augmentation is gated off for it.
    add_tau_u = (ieq == 4) && (inputs[:energy_equation] != "theta")

    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Jekl = Je[iel,k,l]
                ωJac = ω[k]*ωl*Jekl

                dqdξ = 0.0
                dqdη = 0.0
                @turbo for ii = 1:ngl
                    dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                    dqdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                end
                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                auxi = dqdξ*dξdx_kl + dqdη*dηdx_kl
                dqdx = visc_coeffieq[ieq]*auxi

                auxi = dqdξ*dξdy_kl + dqdη*dηdy_kl
                dqdy = visc_coeffieq[ieq]*auxi

                flux_x = dqdx
                flux_y = dqdy

                if add_tau_u
                    dudξ = 0.0; dudη = 0.0
                    dvdξ = 0.0; dvdη = 0.0
                    @turbo for ii = 1:ngl
                        dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                        dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                        dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                        dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                    end
                    dudx = dudξ*dξdx_kl + dudη*dηdx_kl
                    dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                    dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
                    dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl
                    div_u = dudx + dvdy

                    μ     = visc_coeffieq[2]
                    τ_xx  = 2.0*μ*dudx - (2.0/3.0)*μ*div_u
                    τ_yy  = 2.0*μ*dvdy - (2.0/3.0)*μ*div_u
                    τ_xy  = μ*(dudy + dvdx)
                    u_loc = uprimitiveieq[k,l,2]
                    v_loc = uprimitiveieq[k,l,3]
                    flux_x += τ_xx*u_loc + τ_xy*v_loc
                    flux_y += τ_xy*u_loc + τ_yy*v_loc
                end

                ∇ξ∇u_kl = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                ∇η∇u_kl = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac

                @turbo for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]
                    
                    rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * ∇ξ∇u_kl
                    rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * ∇η∇u_kl
                end
            end
        end  
    end
end

#
# viscous RHS 2D
#
function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy,
                          dηdx, dηdy,
                          connijk,
                          inputs, rhs_el,
                          iel, ieq,
                          QT::Inexact, VT, SD::NSD_2D, ::ContGal; Δ=1.0, lrichardson=false, vargs...)

    Δ2    = Δ^2
    micro = size(Tabs, 1)

    # Determine if this is a momentum equation
    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_temperature = (ieq == 4)
    
    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Je_kl = Je[iel,k,l]
                ωJac  = ω[k]*ωl*Je_kl
                
                # Quantities for Smagorinsky 
                dudξ = 0.0; dudη = 0.0
                dvdξ = 0.0; dvdη = 0.0
                @turbo for ii = 1:ngl
                    dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                    dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                    dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                    dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                end
                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                #u
                dudx = dudξ*dξdx_kl + dudη*dηdx_kl
                dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                
                #v
                dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
                dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl

                #∇⋅u
                div_u = dudx + dvdy

                if is_u_momentum
                    # USE EFFECTIVE VISCOSITY
                    effective_viscosity =  SGS_diffusion(visc_coeffieq, ieq,
                                                         uprimitiveieq[k,l,1],
                                                         dudx, dvdy, dudy, dvdx,
                                                         PHYS_CONST, Δ2,
                                                         VT, SD)

                    τ_xx = 2.0 * effective_viscosity * dudx - (2.0/3.0) * effective_viscosity * div_u
                    τ_xy = effective_viscosity * (dudy + dvdx)
                    flux_x = τ_xx
                    flux_y = τ_xy


                elseif is_v_momentum
                    # USE EFFECTIVE VISCOSITY
                    effective_viscosity =  SGS_diffusion(visc_coeffieq, ieq,
                                                         uprimitiveieq[k,l,1],
                                                         dudx, dvdy, dudy, dvdx,
                                                         PHYS_CONST, Δ2,
                                                         VT, SD)
                    
                    τ_xy = effective_viscosity * (dudy + dvdx)
                    τ_yy = 2.0 * effective_viscosity * dvdy - (2.0/3.0) * effective_viscosity * div_u
                    flux_x = τ_xy
                    flux_y = τ_yy

                    
                elseif is_temperature

                    if (micro == 1)
                        # Dry: gradient of potential temperature θ
                        dθdξ = 0.0; dθdη = 0.0
                        @turbo for ii = 1:ngl
                            dθdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                            dθdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                        end
                        dθdx = dθdξ*dξdx_kl + dθdη*dηdx_kl
                        dθdy = dθdξ*dξdy_kl + dθdη*dηdy_kl

                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq,
                                                              uprimitiveieq[k,l,1],
                                                              dudx, dvdy, dudy, dvdx,
                                                              PHYS_CONST, Δ2,
                                                              VT, SD)
                        flux_x = effective_diffusivity * dθdx
                        flux_y = effective_diffusivity * dθdy

                        # Total-energy equation: also add the viscous-work term τ·u so that
                        # the SGS-momentum dissipation is consistently returned to the energy
                        # budget. Skip for the θ form where the ρθ equation has no τ·u term.
                        if inputs[:energy_equation] != "theta"
                            effective_viscosity = SGS_diffusion(visc_coeffieq, 2,
                                                                uprimitiveieq[k,l,1],
                                                                dudx, dvdy, dudy, dvdx,
                                                                PHYS_CONST, Δ2,
                                                                inputs,
                                                                VT, SD)
                            τ_xx = 2.0 * effective_viscosity * dudx - (2.0/3.0) * effective_viscosity * div_u
                            τ_yy = 2.0 * effective_viscosity * dvdy - (2.0/3.0) * effective_viscosity * div_u
                            τ_xy = effective_viscosity * (dudy + dvdx)
                            u_loc = uprimitiveieq[k,l,2]
                            v_loc = uprimitiveieq[k,l,3]
                            flux_x += τ_xx * u_loc + τ_xy * v_loc
                            flux_y += τ_xy * u_loc + τ_yy * v_loc
                        end

                    elseif (micro > 1)
                        # Moist: gradient of liquid-water static energy hl
                        cp   = PHYS_CONST.cp
                        Lc   = PHYS_CONST.Lc
                        Rvap = PHYS_CONST.Rvap
                        g    = PHYS_CONST.g
                        ip   = connijk[iel, k, l]

                        dhldξ = 0.0; dhldη = 0.0
                        @turbo for ii = 1:ngl
                            dhldξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                            dhldη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                        end
                        dhldx = dhldξ*dξdx_kl + dhldη*dηdx_kl
                        dhldy = dhldξ*dξdy_kl + dhldη*dηdy_kl

                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq,
                                                              uprimitiveieq[k,l,1],
                                                              dudx, dvdy, dudy, dvdx,
                                                              PHYS_CONST, Δ2,
                                                              VT, SD)

                        if lrichardson
                            T_ref = Tabs[ip]
                            γ     = (Lc^2 * qs[ip]) / (Rvap * cp * T_ref^2)

                            dqndξ = 0.0; dqndη = 0.0
                            @turbo for ii = 1:ngl
                                dqndξ += dψ[ii,k]*qn[connijk[iel,ii,l]]
                                dqndη += dψ[ii,l]*qn[connijk[iel,k,ii]]
                            end
                            dqndy      = dqndξ*dξdy_kl + dqndη*dηdy_kl
                            dhl_eff_dy = (1.0/(cp*(1+γ)))*dhldy - T_ref*dqndy

                            S12_2D  = 0.5*(dudy + dvdx)
                            Sij2    = 2.0*(dudx^2 + dvdy^2 + 2.0*S12_2D^2)
                            N2      = abs(T_ref) > 1.0f-12 ? (g/T_ref)*dhl_eff_dy : 0.0
                            Ri      = Sij2 > 1.0f-12 ? N2/Sij2 : 0.0
                            Ri_crit = PHYS_CONST.Ri_crit
                            f_Ri    = Ri >= Ri_crit ? 0.0 :
                                      Ri >= 0.0     ? (1.0 - Ri/Ri_crit)^2 :
                                                       min(sqrt(1.0 - 16.0*Ri), 3.0)
                            effective_diffusivity *= f_Ri
                        end

                        flux_x = effective_diffusivity * dhldx
                        flux_y = effective_diffusivity * dhldy
                    end
                    
                else
                    # Other scalars (use appropriate Schmidt number)
                    # USE EFFECTIVE DIFFUSIVITY
                    effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq,
                                                          uprimitiveieq[k,l,1],
                                                          dudx, dvdy, dudy, dvdx,
                                                          PHYS_CONST, Δ2,
                                                          VT, SD)

                    # Compute temperature gradient
                    dqdξ = 0.0; dqdη = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                    end
                    
                    dqdx = dqdξ*dξdx_kl + dqdη*dηdx_kl
                    dqdy = dqdξ*dξdy_kl + dqdη*dηdy_kl
                    
                    flux_x = effective_diffusivity * dqdx
                    flux_y = effective_diffusivity * dqdy
                end

                # ===== Weak form assembly (same for all) =====
                ∇ξ_flux_kl = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                ∇η_flux_kl = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac
                
                @turbo for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]
                    
                    rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * ∇ξ_flux_kl
                    rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * ∇η_flux_kl
                end
            end
        end
    end
end

# Cache-reading 2D SGS path (mirrors the 3D cache-based _expansion_visc!
# at NSD_3D below): Sij/μ_turb/f_Ri are precomputed once per element by
# compute_sgs_cache! so this is a per-equation read + flux assembly only.
# Dispatches on sgs::AbstractSGSModel so it applies to SMAG and VREM
# alike; the Richardson correction baked into sgs.μ_turb therefore
# affects momentum and temperature identically, matching NSD_3D.
function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy,
                          dηdx, dηdy,
                          connijk,
                          inputs, rhs_el,
                          iel, ieq,
                          sgs::AbstractSGSModel,
                          QT::Inexact, VT, SD::NSD_2D, ::ContGal; Δ=1.0)

    micro      = size(Tabs, 1)
    ltheta_eqn = sgs.ltheta_eqn

    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_temperature = (ieq == 4)

    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Je_kl = Je[iel,k,l]
                ωJac  = ω[k]*ωl*Je_kl
                ip    = connijk[iel,k,l]
                ρ     = uprimitiveieq[k,l,1]

                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                dudξ = 0.0; dudη = 0.0
                dvdξ = 0.0; dvdη = 0.0
                @turbo for ii = 1:ngl
                    dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                    dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                    dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                    dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                end

                dudx = dudξ*dξdx_kl + dudη*dηdx_kl
                dudy = dudξ*dξdy_kl + dudη*dηdy_kl
                dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
                dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl

                div_u = dudx + dvdy

                if is_u_momentum
                    effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)

                    τ_xx = 2.0*effective_viscosity*dudx - (2.0/3.0)*effective_viscosity*div_u
                    τ_xy = effective_viscosity*(dudy + dvdx)
                    flux_x = τ_xx
                    flux_y = τ_xy

                elseif is_v_momentum
                    effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)

                    τ_xy = effective_viscosity*(dudy + dvdx)
                    τ_yy = 2.0*effective_viscosity*dvdy - (2.0/3.0)*effective_viscosity*div_u
                    flux_x = τ_xy
                    flux_y = τ_yy

                elseif is_temperature
                    # Gradient of scalar variable (θ dry, hl moist) — same
                    # computation regardless of micro, matching NSD_3D.
                    dsdξ = 0.0; dsdη = 0.0
                    @turbo for ii = 1:ngl
                        dsdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                        dsdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                    end
                    dsdx = dsdξ*dξdx_kl + dsdη*dηdx_kl
                    dsdy = dsdξ*dξdy_kl + dsdη*dηdy_kl

                    effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                    flux_x = effective_diffusivity * dsdx
                    flux_y = effective_diffusivity * dsdy

                    # Total-energy equation: also add the viscous-work term τ·u so
                    # that the SGS-momentum dissipation is consistently returned to
                    # the energy budget. Skip for the θ form where the ρθ equation
                    # has no τ·u term (matches the dry branch of the legacy path).
                    if micro == 1 && !ltheta_eqn
                        effective_viscosity = SGS_diffusion(visc_coeffieq, 2, ρ, ip, sgs, ltheta_eqn, SD)
                        τ_xx = 2.0*effective_viscosity*dudx - (2.0/3.0)*effective_viscosity*div_u
                        τ_yy = 2.0*effective_viscosity*dvdy - (2.0/3.0)*effective_viscosity*div_u
                        τ_xy = effective_viscosity*(dudy + dvdx)
                        u_loc = uprimitiveieq[k,l,2]
                        v_loc = uprimitiveieq[k,l,3]
                        flux_x += τ_xx*u_loc + τ_xy*v_loc
                        flux_y += τ_xy*u_loc + τ_yy*v_loc
                    end

                else
                    # Other scalars (use appropriate Schmidt number)
                    dqdξ = 0.0; dqdη = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,ieq]
                    end
                    dqdx = dqdξ*dξdx_kl + dqdη*dηdx_kl
                    dqdy = dqdξ*dξdy_kl + dqdη*dηdy_kl

                    effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                    flux_x = effective_diffusivity * dqdx
                    flux_y = effective_diffusivity * dqdy
                end

                ∇ξ_flux_kl = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                ∇η_flux_kl = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac

                @turbo for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]

                    rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * ∇ξ_flux_kl
                    rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * ∇η_flux_kl
                end
            end
        end
    end
end

#
# Entropy-stable Navier-Stokes parabolic expansion (2D), ported from
# M. Artiano's ma/ab_dev _expansion_visc_navierstokes!.
#
# Computes the gradients of the primitive variables (rho, u, v, T) held
# in uprimitive and assembles the full viscous flux for all equations
# at once through the problem-side flux_parabolic (deviatoric stress
# tensor + heat flux), instead of the per-equation Laplacian of
# _expansion_visc!. Only defined for the 4-equation total-energy
# formulation. The gradients/fluxes are local SVectors so the loop is
# allocation-free (no gradient_dxi/dx_flux scratch arrays needed).
#
function _expansion_visc_navierstokes!(rhs_diffξ_el, rhs_diffη_el,
                                       uprimitiveieq, visc_coeffieq, ω,
                                       ngl, dψ, Je,
                                       dξdx, dξdy,
                                       dηdx, dηdy,
                                       inputs, rhs_el,
                                       iel, neqs,
                                       QT::Inexact, VT, SD::NSD_2D, ::ContGal; Δ=1.0)

    Δ2 = Δ^2

    for l = 1:ngl
        ωl = ω[l]
        for k = 1:ngl

            @inbounds begin
                Je_kl = Je[iel,k,l]
                ωJac  = ω[k]*ωl*Je_kl

                # Gradients of (rho, u, v, T) in reference space:
                dρdξ = 0.0; dudξ = 0.0; dvdξ = 0.0; dTdξ = 0.0
                dρdη = 0.0; dudη = 0.0; dvdη = 0.0; dTdη = 0.0
                @turbo for ii = 1:ngl
                    dρdξ += dψ[ii,k]*uprimitiveieq[ii,l,1]
                    dudξ += dψ[ii,k]*uprimitiveieq[ii,l,2]
                    dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,3]
                    dTdξ += dψ[ii,k]*uprimitiveieq[ii,l,4]

                    dρdη += dψ[ii,l]*uprimitiveieq[k,ii,1]
                    dudη += dψ[ii,l]*uprimitiveieq[k,ii,2]
                    dvdη += dψ[ii,l]*uprimitiveieq[k,ii,3]
                    dTdη += dψ[ii,l]*uprimitiveieq[k,ii,4]
                end
                dξdx_kl = dξdx[iel,k,l]
                dξdy_kl = dξdy[iel,k,l]
                dηdx_kl = dηdx[iel,k,l]
                dηdy_kl = dηdy[iel,k,l]

                gradient_dx = SVector(dρdξ*dξdx_kl + dρdη*dηdx_kl,
                                      dudξ*dξdx_kl + dudη*dηdx_kl,
                                      dvdξ*dξdx_kl + dvdη*dηdx_kl,
                                      dTdξ*dξdx_kl + dTdη*dηdx_kl)
                gradient_dy = SVector(dρdξ*dξdy_kl + dρdη*dηdy_kl,
                                      dudξ*dξdy_kl + dudη*dηdy_kl,
                                      dvdξ*dξdy_kl + dvdη*dηdy_kl,
                                      dTdξ*dξdy_kl + dTdη*dηdy_kl)

                u_kl = SVector(uprimitiveieq[k,l,1],
                               uprimitiveieq[k,l,2],
                               uprimitiveieq[k,l,3],
                               uprimitiveieq[k,l,4])

                flux_x = flux_parabolic(u_kl, (gradient_dx, gradient_dy), 1, visc_coeffieq, inputs, Δ2)
                flux_y = flux_parabolic(u_kl, (gradient_dx, gradient_dy), 2, visc_coeffieq, inputs, Δ2)

                dx_flux = (dξdx_kl*flux_x + dξdy_kl*flux_y)*ωJac
                dy_flux = (dηdx_kl*flux_x + dηdy_kl*flux_y)*ωJac

                for i = 1:ngl
                    dhdξ_ik = dψ[i,k]
                    dhdη_il = dψ[i,l]
                    for ieq = 1:4
                        rhs_diffξ_el[iel,i,l,ieq] -= dhdξ_ik * dx_flux[ieq]
                        rhs_diffη_el[iel,k,i,ieq] -= dhdη_il * dy_flux[ieq]
                    end
                end
            end
        end
    end
end


function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          Tabs, qn, qs,
                          uaux,
                          ngl, dψ, Je,
                          dξdx, dξdy, dξdz,
                          dηdx, dηdy, dηdz,
                          dζdx, dζdy, dζdz,
                          inputs,
                          rhs_el,
                          iel, ieq,
                          connijk,
                          coords, 
                          poin_in_bdy_face, elem_to_face, bdy_face_type,
                        #   μsgs,
                          QT::Inexact, VT::AV, SD::NSD_3D, ::ContGal,
                          Δ,
                          lrichardson
                          )
    # conn_el = @view connijk[iel,:,:,:]
    # lsponge = inputs[:lsponge]
    # zs      = inputs[:zsponge]

    for m = 1:ngl
        for l = 1:ngl
            
            ωl = ω[l]
            ωm = ω[m]
            ωlm = ωl * ωm
            
            for k = 1:ngl

                @inbounds begin
                    Je_klm = Je[iel,k,l,m]
                    ωJac   = ω[k] * ωlm * Je_klm
                    # ip     = conn_el[k,l,m]
                    # z      = coords[3, ip]
                    
                    σμ     = 1.0
                    # if (z > zs) && (ieq > 4)
                    #     Z = (z - zs) / (25000. - zs)
                    #     # Formula: 1 - (10*X^3 - 15*X^4 + 6*X^5)
                    #     σμ = 1 - (Z^3 * (10.0 + Z * (-15.0 + Z * 6.0)))
                    # end
                    
                    dqdξ = 0.0
                    dqdη = 0.0
                    dqdζ = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                        dqdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                    end
                    dξdx_klm = dξdx[iel,k,l,m]
                    dξdy_klm = dξdy[iel,k,l,m]
                    dξdz_klm = dξdz[iel,k,l,m]
                    
                    dηdx_klm = dηdx[iel,k,l,m]
                    dηdy_klm = dηdy[iel,k,l,m]
                    dηdz_klm = dηdz[iel,k,l,m]
                    
                    dζdx_klm = dζdx[iel,k,l,m]
                    dζdy_klm = dζdy[iel,k,l,m]
                    dζdz_klm = dζdz[iel,k,l,m]
                    
                    auxi = dqdξ*dξdx_klm + dqdη*dηdx_klm + dqdζ*dζdx_klm
                    dqdx = visc_coeffieq[ieq]*auxi
                    
                    auxi = dqdξ*dξdy_klm + dqdη*dηdy_klm + dqdζ*dζdy_klm
                    dqdy = visc_coeffieq[ieq]*auxi
                    
                    auxi = dqdξ*dξdz_klm + dqdη*dηdz_klm + dqdζ*dζdz_klm
                    dqdz = visc_coeffieq[ieq]*auxi
                    
                    ∇ξ∇u_klm = (dξdx_klm*dqdx + dξdy_klm*dqdy + dξdz_klm*dqdz)*ωJac * σμ
                    ∇η∇u_klm = (dηdx_klm*dqdx + dηdy_klm*dqdy + dηdz_klm*dqdz)*ωJac * σμ
                    ∇ζ∇u_klm = (dζdx_klm*dqdx + dζdy_klm*dqdy + dζdz_klm*dqdz)*ωJac * σμ
                    
                    @turbo for i = 1:ngl
                        dhdξ_ik = dψ[i,k]
                        dhdη_il = dψ[i,l]
                        dhdζ_im = dψ[i,m]
                        
                        rhs_diffξ_el[iel,i,l,m,ieq] -= dhdξ_ik * ∇ξ∇u_klm
                        rhs_diffη_el[iel,k,i,m,ieq] -= dhdη_il * ∇η∇u_klm
                        rhs_diffζ_el[iel,k,l,i,ieq] -= dhdζ_im * ∇ζ∇u_klm
                    end
                end
            end
        end
    end
    return
end



function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          ngl, dψ, Je,
                          dξdx, dξdy, dξdz,
                          dηdx, dηdy, dηdz,
                          dζdx, dζdy, dζdz,
                          rhs_el,
                          iel, ieq, connijk,
                          coords,
                          poin_in_bdy_face, elem_to_face, bdy_face_type,
                          sgs::AbstractSGSModel,
                          QT::Inexact, VT, SD::NSD_3D, ::ContGal)

    ltheta_eqn = sgs.ltheta_eqn

    # Determine equation type (indices shifted for 3D)
    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_w_momentum  = (ieq == 4)
    is_temperature = (ieq == 5)

    for m = 1:ngl
        for l = 1:ngl

            ωl = ω[l]
            ωm = ω[m]
            ωlm = ωl * ωm

            for k = 1:ngl

                ip     = connijk[iel,k,l,m]
                z      = coords[3, ip]
                
                σμ     = 1.0
                # if (z > zs) && (ieq > 4)
                #     Z = (z - zs) / (25000. - zs)
                #     # Formula: 1 - (10*X^3 - 15*X^4 + 6*X^5)
                #     σμ = 1 - (Z^3 * (10.0 + Z * (-15.0 + Z * 6.0)))
                # end
                @inbounds begin
                    Je_klm = Je[iel,k,l,m]
                    ωJac = ω[k] * ωlm * Je_klm
                    
                    # ===== Compute all velocity gradients =====
                    # u-velocity gradients
                    dudξ = 0.0; dudη = 0.0; dudζ = 0.0
                    @turbo for ii = 1:ngl
                        dudξ += dψ[ii,k]*uprimitiveieq[ii,l,m,2]
                        dudη += dψ[ii,l]*uprimitiveieq[k,ii,m,2]
                        dudζ += dψ[ii,m]*uprimitiveieq[k,l,ii,2]
                    end
                    
                    # v-velocity gradients
                    dvdξ = 0.0; dvdη = 0.0; dvdζ = 0.0
                    @turbo for ii = 1:ngl
                        dvdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,3]
                        dvdη += dψ[ii,l]*uprimitiveieq[k,ii,m,3]
                        dvdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,3]
                    end
                    
                    # w-velocity gradients (NEW)
                    dwdξ = 0.0; dwdη = 0.0; dwdζ = 0.0
                    @turbo for ii = 1:ngl
                        dwdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,4]
                        dwdη += dψ[ii,l]*uprimitiveieq[k,ii,m,4]
                        dwdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,4]
                    end
                    
                    # Metric terms
                    dξdx_klm = dξdx[iel,k,l,m]
                    dξdy_klm = dξdy[iel,k,l,m]
                    dξdz_klm = dξdz[iel,k,l,m]
                    
                    dηdx_klm = dηdx[iel,k,l,m]
                    dηdy_klm = dηdy[iel,k,l,m]
                    dηdz_klm = dηdz[iel,k,l,m]
                    
                    dζdx_klm = dζdx[iel,k,l,m]
                    dζdy_klm = dζdy[iel,k,l,m]
                    dζdz_klm = dζdz[iel,k,l,m]

                    # Transform to physical coordinates
                    # u-velocity
                    dudx = dudξ*dξdx_klm + dudη*dηdx_klm + dudζ*dζdx_klm 
                    dudy = dudξ*dξdy_klm + dudη*dηdy_klm + dudζ*dζdy_klm
                    dudz = dudξ*dξdz_klm + dudη*dηdz_klm + dudζ*dζdz_klm
                    
                    # v-velocity
                    dvdx = dvdξ*dξdx_klm + dvdη*dηdx_klm + dvdζ*dζdx_klm
                    dvdy = dvdξ*dξdy_klm + dvdη*dηdy_klm + dvdζ*dζdy_klm
                    dvdz = dvdξ*dξdz_klm + dvdη*dηdz_klm + dvdζ*dζdz_klm
                    
                    # w-velocity (NEW)
                    dwdx = dwdξ*dξdx_klm + dwdη*dηdx_klm + dwdζ*dζdx_klm
                    dwdy = dwdξ*dξdy_klm + dwdη*dηdy_klm + dwdζ*dζdy_klm
                    dwdz = dwdξ*dξdz_klm + dwdη*dηdz_klm + dwdζ*dζdz_klm

                    # Velocity divergence
                    div_u = dudx + dvdy + dwdz

                    ρ = uprimitiveieq[k,l,m,1]

                    if is_u_momentum
                        effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Stress tensor for u-momentum
                        τ_xx = 2.0 * effective_viscosity * dudx - (2.0/3.0) * effective_viscosity * div_u
                        τ_xy = effective_viscosity * (dudy + dvdx)
                        τ_xz = effective_viscosity * (dudz + dwdx)
                        
                        flux_x = τ_xx
                        flux_y = τ_xy
                        flux_z = τ_xz
                        μ_local = effective_viscosity

                    elseif is_v_momentum
                        effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Stress tensor for v-momentum
                        τ_xy = effective_viscosity * (dudy + dvdx)
                        τ_yy = 2.0 * effective_viscosity * dvdy - (2.0/3.0) * effective_viscosity * div_u
                        τ_yz = effective_viscosity * (dvdz + dwdy)
                        
                        flux_x = τ_xy
                        flux_y = τ_yy
                        flux_z = τ_yz
                        μ_local = effective_viscosity

                    elseif is_w_momentum
                        effective_viscosity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Stress tensor for w-momentum
                        τ_xz = effective_viscosity * (dudz + dwdx)
                        τ_yz = effective_viscosity * (dvdz + dwdy)
                        τ_zz = 2.0 * effective_viscosity * dwdz - (2.0/3.0) * effective_viscosity * div_u
                        
                        flux_x = τ_xz
                        flux_y = τ_yz
                        flux_z = τ_zz
                        μ_local = effective_viscosity

                    elseif is_temperature
                        # Gradient of scalar variable (θ dry, hl moist) — same computation
                        dsdξ = 0.0; dsdη = 0.0; dsdζ = 0.0
                        @turbo for ii = 1:ngl
                            dsdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                            dsdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                            dsdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                        end
                        dsdx = dsdξ*dξdx_klm + dsdη*dηdx_klm + dsdζ*dζdx_klm
                        dsdy = dsdξ*dξdy_klm + dsdη*dηdy_klm + dsdζ*dζdy_klm
                        dsdz = dsdξ*dξdz_klm + dsdη*dηdz_klm + dsdζ*dζdz_klm

                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        flux_x = effective_diffusivity * dsdx
                        flux_y = effective_diffusivity * dsdy
                        flux_z = effective_diffusivity * dsdz
                        μ_local = effective_diffusivity
                        
                        
                    else
                        # Other scalars (use appropriate Schmidt number)
                        effective_diffusivity = SGS_diffusion(visc_coeffieq, ieq, ρ, ip, sgs, ltheta_eqn, SD)
                        
                        # Compute scalar gradient
                        dqdξ = 0.0; dqdη = 0.0; dqdζ = 0.0
                        @turbo for ii = 1:ngl
                            dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                            dqdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                            dqdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                        end
                        
                        # Transform to physical coordinates
                        dqdx = dqdξ*dξdx_klm + dqdη*dηdx_klm + dqdζ*dζdx_klm
                        dqdy = dqdξ*dξdy_klm + dqdη*dηdy_klm + dqdζ*dζdy_klm
                        dqdz = dqdξ*dξdz_klm + dqdη*dηdz_klm + dqdζ*dζdz_klm
                        
                        flux_x = effective_diffusivity * dqdx
                        flux_y = effective_diffusivity * dqdy
                        flux_z = effective_diffusivity * dqdz
                        μ_local = effective_diffusivity
                    end

                    # ===== Weak form assembly (3D) =====
                    ∇ξ_flux_klm = (dξdx_klm*flux_x + dξdy_klm*flux_y + dξdz_klm*flux_z)*ωJac * σμ
                    ∇η_flux_klm = (dηdx_klm*flux_x + dηdy_klm*flux_y + dηdz_klm*flux_z)*ωJac * σμ
                    ∇ζ_flux_klm = (dζdx_klm*flux_x + dζdy_klm*flux_y + dζdz_klm*flux_z)*ωJac * σμ
                    
                    @turbo for i = 1:ngl
                        dhdξ_ik = dψ[i,k]
                        dhdη_il = dψ[i,l]
                        dhdζ_im = dψ[i,m]
                        
                        rhs_diffξ_el[iel,i,l,m,ieq] -= dhdξ_ik * ∇ξ_flux_klm
                        rhs_diffη_el[iel,k,i,m,ieq] -= dhdη_il * ∇η_flux_klm
                        rhs_diffζ_el[iel,k,l,i,ieq] -= dhdζ_im * ∇ζ_flux_klm
                    end
                    # μ_max_ieq = max(μ_local * σμ, μ_max_ieq)
                end
            end
        end
    end
    # μ_max[ieq] = μ_max_ieq
end

# _viscous_rhs_el_3d! calls _expansion_visc! with `sgs` passed positionally
# regardless of whether an SGS model is active (unlike its 2D counterpart,
# which branches and calls a distinct sgs-less overload). When sgs === nothing
# that call has the same argument shape as the AbstractSGSModel method above
# but no matching method existed, so this mirrors the scalar visc_coeffieq-based
# diffusion in the plain (Tabs/qn/qs/uaux/inputs/Δ/lrichardson-less) 3D method
# above, adapted to this call site's shorter argument list.
function _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, rhs_diffζ_el,
                          uprimitiveieq, visc_coeffieq, ω,
                          ngl, dψ, Je,
                          dξdx, dξdy, dξdz,
                          dηdx, dηdy, dηdz,
                          dζdx, dζdy, dζdz,
                          rhs_el,
                          iel, ieq, connijk,
                          coords,
                          poin_in_bdy_face, elem_to_face, bdy_face_type,
                          ::Nothing,
                          QT::Inexact, VT, SD::NSD_3D, ::ContGal)

    for m = 1:ngl
        for l = 1:ngl

            ωl = ω[l]
            ωm = ω[m]
            ωlm = ωl * ωm

            for k = 1:ngl

                @inbounds begin
                    Je_klm = Je[iel,k,l,m]
                    ωJac   = ω[k] * ωlm * Je_klm

                    dqdξ = 0.0
                    dqdη = 0.0
                    dqdζ = 0.0
                    @turbo for ii = 1:ngl
                        dqdξ += dψ[ii,k]*uprimitiveieq[ii,l,m,ieq]
                        dqdη += dψ[ii,l]*uprimitiveieq[k,ii,m,ieq]
                        dqdζ += dψ[ii,m]*uprimitiveieq[k,l,ii,ieq]
                    end
                    dξdx_klm = dξdx[iel,k,l,m]
                    dξdy_klm = dξdy[iel,k,l,m]
                    dξdz_klm = dξdz[iel,k,l,m]

                    dηdx_klm = dηdx[iel,k,l,m]
                    dηdy_klm = dηdy[iel,k,l,m]
                    dηdz_klm = dηdz[iel,k,l,m]

                    dζdx_klm = dζdx[iel,k,l,m]
                    dζdy_klm = dζdy[iel,k,l,m]
                    dζdz_klm = dζdz[iel,k,l,m]

                    auxi = dqdξ*dξdx_klm + dqdη*dηdx_klm + dqdζ*dζdx_klm
                    dqdx = visc_coeffieq[ieq]*auxi

                    auxi = dqdξ*dξdy_klm + dqdη*dηdy_klm + dqdζ*dζdy_klm
                    dqdy = visc_coeffieq[ieq]*auxi

                    auxi = dqdξ*dξdz_klm + dqdη*dηdz_klm + dqdζ*dζdz_klm
                    dqdz = visc_coeffieq[ieq]*auxi

                    ∇ξ∇u_klm = (dξdx_klm*dqdx + dξdy_klm*dqdy + dξdz_klm*dqdz)*ωJac
                    ∇η∇u_klm = (dηdx_klm*dqdx + dηdy_klm*dqdy + dηdz_klm*dqdz)*ωJac
                    ∇ζ∇u_klm = (dζdx_klm*dqdx + dζdy_klm*dqdy + dζdz_klm*dqdz)*ωJac

                    @turbo for i = 1:ngl
                        dhdξ_ik = dψ[i,k]
                        dhdη_il = dψ[i,l]
                        dhdζ_im = dψ[i,m]

                        rhs_diffξ_el[iel,i,l,m,ieq] -= dhdξ_ik * ∇ξ∇u_klm
                        rhs_diffη_el[iel,k,i,m,ieq] -= dhdη_il * ∇η∇u_klm
                        rhs_diffζ_el[iel,k,l,i,ieq] -= dhdζ_im * ∇ζ∇u_klm
                    end
                end
            end
        end
    end
    return
end

function  _expansion_visc!(rhs_diffξ_el, rhs_diffη_el, uprimitiveieq, visc_coeff, ω, mesh, basis, metrics, inputs, rhs_el, iel, ieq, QT::Exact, VT, SD::NSD_2D, ::FD)
    nothing
end

function compute_vertical_derivative_q!(dqdz::Array{Float64,4}, q::Array{Float64,4}, iel::Int64, ngl::Int64, Je::Array{Float64,4}, 
                                        dξdz::Array{Float64,4}, dηdz::Array{Float64,4}, dζdz::Array{Float64,4}, ω::Vector{Float64}, dψ::Matrix{Float64}, ::NSD_3D)
    
    local ωJac::Float64
    local dHdξ::Float64
    local dHdη::Float64
    local dHdζ::Float64
    local dξdz_ij::Float64
    local dηdz_ij::Float64
    local dζdz_ij::Float64
    local dHdz::Float64
    local auxi::Float64

    for k=1:ngl
        for j=1:ngl
            for i=1:ngl
                @inbounds ωJac = ω[i]*ω[j]*ω[k]*Je[iel,i,j,k]
                
                dHdξ = 0.0
                dHdη = 0.0
                dHdζ = 0.0
                @turbo for m = 1:ngl
                    dHdξ += dψ[m,i]*q[m,j,k,1]
                    dHdη += dψ[m,j]*q[i,m,k,1]
                    dHdζ += dψ[m,k]*q[i,j,m,1]
                end
                dξdz_ij = dξdz[iel,i,j,k]
                dηdz_ij = dηdz[iel,i,j,k]
                dζdz_ij = dζdz[iel,i,j,k]
                
                dHdz = dHdξ*dξdz_ij + dHdη*dηdz_ij + dHdζ*dζdz_ij

                auxi = ωJac*dHdz
                dqdz[iel,i,j,k] += auxi
            end
        end
    end
end

function compute_vertical_derivative_q!(dqdz, q, iel::Int64, ngl::Int64, Je, dξdy, dηdy, ω, dψ, ::NSD_2D)
    for j=1:ngl
        for i=1:ngl
            ωJac = ω[i]*ω[j]*Je[iel,i,j]
            
            dHdξ = 0.0    
            dHdη = 0.0
            @turbo for m = 1:ngl
                dHdξ += dψ[m,i]*q[m,j,1]
                dHdη += dψ[m,j]*q[i,m,1]
            end
            dξdy_ij = dξdy[iel,i,j]      
            dηdy_ij = dηdy[iel,i,j]      
            
            dHdz = dHdξ*dξdy_ij + dHdη*dηdy_ij
            
            auxi = ωJac*dHdz
            dqdz[iel,i,j] += auxi
        end 
    end     
end  

function saturation_adjustment(uaux, qe, z, connijk, nelem, ngl, neqs, thermo_params)
    for iel=1:nelem
        for k=1:ngl
            for j=1:ngl
                for i=1:ngl
                    ip = connijk[iel,k,j,i]
                    @inbounds uaux[ip, 1:neqs] .= user_saturation_adjustment(@view(uaux[ip,:]), @view(qe[ip,:]), z[ip], thermo_params)
                end
            end
        end
    end
end

@inline function flux_ranocha(u_ll, u_rr, orientation::Integer,
                              equations)
    # Unpack left and right state
    rho_ll, v1_ll, p_ll = cons2prim(u_ll, equations)
    rho_rr, v1_rr, p_rr = cons2prim(u_rr, equations)
    params.uprimitive[i,:]

    # Compute the necessary mean values
    rho_mean = ln_mean(rho_ll, rho_rr)
    # Algebraically equivalent to `inv_ln_mean(rho_ll / p_ll, rho_rr / p_rr)`
    # in exact arithmetic since
    #     log((ϱₗ/pₗ) / (ϱᵣ/pᵣ)) / (ϱₗ/pₗ - ϱᵣ/pᵣ)
    #   = pₗ pᵣ log((ϱₗ pᵣ) / (ϱᵣ pₗ)) / (ϱₗ pᵣ - ϱᵣ pₗ)
    inv_rho_p_mean = p_ll * p_rr * inv_ln_mean(rho_ll * p_rr, rho_rr * p_ll)
    v1_avg = 0.5 * (v1_ll + v1_rr)
    p_avg = 0.5 * (p_ll + p_rr)
    velocity_square_avg = 0.5 * (v1_ll * v1_rr)
    
    # Calculate fluxes
    # Ignore orientation since it is always "1" in 1D
    f1 = rho_mean * v1_avg
    f2 = f1 * v1_avg + p_avg
    f3 = f1 * (velocity_square_avg + inv_rho_p_mean * equations.inv_gamma_minus_one) +
        0.5 * (p_ll * v1_rr + p_rr * v1_ll)

    return SVector(f1, f2, f3)
end
