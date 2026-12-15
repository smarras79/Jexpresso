#-------------------------------------------------------------------------------------------
# Solution variables
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_uODE{T <: AbstractFloat, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}

    u::Arr1       = KernelAbstractions.zeros(backend, T, dims1)
    uaux::Arr2    = KernelAbstractions.zeros(backend, T, dims2)
    vaux::Arr3    = KernelAbstractions.zeros(backend, T, dims3) #generic auxiliary array for general use
    utmp::Arr2    = KernelAbstractions.zeros(backend, T, dims2) #for conformity use
    fluxaux::Arr4 = KernelAbstractions.zeros(backend, T, dims4) #generic auxiliary array for general use

end
function allocate_uODE(SD, npoin, T, backend; neqs=1)

    dims1 = (Int64(npoin)*Int64(neqs))
    dims2 = (Int64(npoin), Int64(neqs+1))
    dims3 = (Int64(npoin))
    dims4 = (Int64(npoin), Int64(neqs+4))

    Arr1 = typeof(KernelAbstractions.zeros(backend, T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend, T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend, T, dims3))
    Arr4 = typeof(KernelAbstractions.zeros(backend, T, dims4))
    uODE = St_uODE{T, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}()

    return uODE
end

#-------------------------------------------------------------------------------------------
# Auxiliary fields: nodal fields a case supplies that are not unknowns
# (e.g. a bathymetry), with their gradient. Zero-sized when naux = 0.
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_auxFields{T <: AbstractFloat, dims1, dims2, backend, Arr1, Arr2}

    aux::Arr1      = KernelAbstractions.zeros(backend, T, dims1) # (npoin, naux)
    aux_grad::Arr2 = KernelAbstractions.zeros(backend, T, dims2) # (npoin, naux, 2): d/dx, d/dy

end
function allocate_auxFields(SD, npoin, T, backend; naux=0)

    dims1 = (Int64(npoin), Int64(naux))
    dims2 = (Int64(npoin), Int64(naux), Int64(2))

    Arr1 = typeof(KernelAbstractions.zeros(backend, T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend, T, dims2))
    auxFields = St_auxFields{T, dims1, dims2, backend, Arr1, Arr2}()

    return auxFields
end

Base.@kwdef mutable struct St_SolutionVars{T <: AbstractFloat, dims1, nvars, backend, Arr1}

    qnp1::Arr1  = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ⁺¹
    qn::Arr1    = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ
    qout::Arr1  = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ
    qnm1::Arr1  = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ⁻¹
    qnm2::Arr1  = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ⁻²
    qnm3::Arr1  = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ⁻³
    qe::Arr1    = KernelAbstractions.zeros(backend,  T, dims1) # qexact
    press::Arr1 = KernelAbstractions.zeros(backend,  T, dims1) # qⁿ⁺¹
    zb::Arr1    = KernelAbstractions.zeros(backend,  T, dims1) # zb #shallow water moving bathymetry

    qvars    = Array{Union{Nothing, String}}(nothing, nvars)
    qoutvars = Array{Union{Nothing, String}}(nothing, nvars)
    neqs  = nvars

end
function define_q(SD, nelem, npoin, ngl, qvars, T, backend; neqs=1, qoutvars=qvars)

    dims1 = (Int64(npoin), Int64(neqs+1))

    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    q          = St_SolutionVars{T, dims1, neqs, backend, Arr1}()
    q.qvars    = qvars
    q.qoutvars = qoutvars

    return q
end


#-------------------------------------------------------------------------------------------
# rhs
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_rhs{T <: AbstractFloat, dims1, dims2, backend, Arr1, Arr2}

    RHS::Arr1          = KernelAbstractions.zeros(backend,  T, dims1)
    RHS_visc::Arr1     = KernelAbstractions.zeros(backend,  T, dims1)
    rhs_el::Arr2       = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diff_el::Arr2  = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diffξ_el::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diffη_el::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diffζ_el::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_el_tmp::Arr2   = KernelAbstractions.zeros(backend,  T, dims2)

end
function allocate_rhs(SD, nelem, npoin, ngl, T, backend; neqs=1)

    if SD == NSD_1D()
        dims1 = (Int64(npoin), Int64(neqs))
        dims2 = (Int64(nelem), Int64(ngl), Int64(neqs))
    elseif SD == NSD_2D()
        dims1 = (Int64(npoin), Int64(neqs))
        dims2 = (Int64(nelem), Int64(ngl), Int64(ngl), Int64(neqs))
    elseif SD == NSD_3D()
        dims1 = (Int64(npoin), Int64(neqs))
        dims2 = (Int64(nelem), Int64(ngl), Int64(ngl), Int64(ngl), Int64(neqs))
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    rhs = St_rhs{T, dims1, dims2, backend, Arr1, Arr2}()

    return rhs
end


#-------------------------------------------------------------------------------------------
# Fluxes
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_fluxes{T <: AbstractFloat, dims1, dims2, backend, Arr1, Arr2}
    F::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
    G::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
    H::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
    S::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
    uprimitive::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
end
function allocate_fluxes(SD, npoin, ngl, T, backend; neqs=1)

    if SD == NSD_1D()
        dims1 = (Int64(ngl), Int64(neqs))
        dims2 = (Int64(ngl), Int64(neqs+1)) 
    elseif SD == NSD_2D()
        dims1 = (Int64(ngl), Int64(ngl), Int64(neqs))
        # neqs+1: pressure / the DynSGS-MHD reference weight; neqs+2: the
        # thermal part of the energy primitive of a split-energy DynSGS-MHD
        # case (kernel/physics/SGS.jl, dsgs_split_energy)
        dims2 = (Int64(ngl), Int64(ngl), Int64(neqs+2)) 
    elseif SD == NSD_3D()
        dims1 = (Int64(ngl), Int64(ngl), Int64(ngl), Int64(neqs))
        dims2 = (Int64(ngl), Int64(ngl), Int64(ngl), Int64(neqs+1)) 
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    fluxes = St_fluxes{T, dims1, dims2, backend, Arr1, Arr2}()

    return fluxes
end
#-------------------------------------------------------------------------------------------
# Boundary Fluxes
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_bdy_fluxes{T <: AbstractFloat, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}

    F_surf::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
    S_face::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    S_flux::Arr3 = KernelAbstractions.zeros(backend,  T, dims3)

end

function allocate_bdy_fluxes(SD, nfaces, nedges, npoin, ngl, T, backend; neqs=1)

    if SD == NSD_1D()
        dims1 = (Int64(1), Int64(1))
        dims2 = (Int64(1), Int64(1))
        dims3 = (Int64(1), Int64(1))
    elseif SD == NSD_2D()
        dims1 = (Int64(ngl), Int64(neqs))
        dims2 = (Int64(nedges), Int64(ngl), Int64(neqs))
        dims3 = (Int64(npoin), Int64(neqs))
    elseif SD == NSD_3D()
        dims1 = (Int64(ngl), Int64(ngl), Int64(neqs))
        dims2 = (Int64(nfaces), Int64(ngl), Int64(ngl), Int64(neqs))
        dims3 = (Int64(npoin), Int64(neqs))
    end

    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend,  T, dims3))
    bdy_fluxes = St_bdy_fluxes{T, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}()

    return bdy_fluxes

end
#-------------------------------------------------------------------------------------------
# Arbitrary ijk-defined quantity f:
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_fijk{T <: AbstractFloat, dims1, backend, Arr1}
    fijk::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
end
function allocate_fijk(SD, ngl, T, backend; neqs=1)

    if SD == NSD_1D()
        dims1 = (Int64(ngl), Int64(neqs))
    elseif SD == NSD_2D()
        dims1 = (Int64(ngl), Int64(ngl), Int64(neqs))
    elseif SD == NSD_3D()
        dims1 = (Int64(ngl), Int64(ngl), Int64(ngl), Int64(neqs))
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    fijk = St_fijk{T, dims1, backend, Arr1}()

    return fijk
end

#-------------------------------------------------------------------------------------------
# Derivative operators: e.g. gradient(f): ∇f = [∂f∂x, ∂f/∂y, ∂f/∂z]
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_∇f{T <: AbstractFloat, dims1, backend, Arr1}
    ∇f_el::Arr1 = KernelAbstractions.zeros(backend,  T, dims1)
end
function allocate_∇f(SD, nelem, ngl, T, backend; neqs=1)
    
    if SD == NSD_1D()
        dims1 = (Int64(nelem), Int64(ngl), 1) 
    elseif SD == NSD_2D()
        dims1 = (Int64(nelem), Int64(ngl), Int64(ngl), 2) 
    elseif SD == NSD_3D()
        dims1 = (Int64(nelem), Int64(ngl), Int64(ngl), Int64(ngl), 3) 
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    ∇f = St_∇f{T, dims1, backend, Arr1}()

    return ∇f
end

#-------------------------------------------------------------------------------------------
# rhs Laguerre
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_rhs_lag{T <: AbstractFloat, dims1, dims2, backend, Arr1, Arr2}

    RHS_lag::Arr1          = KernelAbstractions.zeros(backend,  T, dims1)
    RHS_visc_lag::Arr1     = KernelAbstractions.zeros(backend,  T, dims1)
    rhs_el_lag::Arr2       = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diff_el_lag::Arr2  = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diffξ_el_lag::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diffη_el_lag::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    rhs_diffζ_el_lag::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)

end
function allocate_rhs_lag(SD, nelem_semi_inf, npoin, ngl, ngr, T, backend; neqs=1)

    if SD == NSD_1D()
        dims1 = (Int64(npoin), Int64(neqs))
        dims2 = (Int64(nelem_semi_inf), Int64(ngr), Int64(neqs)) 
    elseif SD == NSD_2D()
        dims1 = (Int64(npoin), Int64(neqs))
        dims2 = (Int64(nelem_semi_inf), Int64(ngl), Int64(ngr), Int64(neqs)) 
    elseif SD == NSD_3D()
        error(" src/kernel/infrastructore/params_setup.jl: 3D Laguerre arrays not coded yet!")
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    rhs_lag = St_rhs_lag{T, dims1, dims2, backend, Arr1, Arr2}()

    return rhs_lag
end

#-------------------------------------------------------------------------------------------
# Fluxes Laguerre
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_fluxes_lag{T <: AbstractFloat, dims1, dims2, backend, Arr1, Arr2}

    F_lag::Arr1= KernelAbstractions.zeros(backend,  T, dims1)
    G_lag::Arr1= KernelAbstractions.zeros(backend,  T, dims1)
    H_lag::Arr1= KernelAbstractions.zeros(backend,  T, dims1)
    S_lag::Arr1= KernelAbstractions.zeros(backend,  T, dims1)
    uprimitive_lag::Arr2= KernelAbstractions.zeros(backend,  T, dims2)

end
function allocate_fluxes_lag(SD, ngl, ngr, T, backend; neqs=1)
    if SD == NSD_1D()
        dims1 = (Int64(ngr), Int64(neqs))
        dims2 = (Int64(ngr), Int64(neqs+1))
    elseif SD == NSD_2D()
        dims1 = (Int64(ngl), Int64(ngr), Int64(neqs))
        dims2 = (Int64(ngl), Int64(ngr), Int64(neqs+1))
    elseif SD == NSD_3D()
        error(" src/kernel/infrastructore/params_setup.jl: 3D Laguerre arrays not coded yet!")
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    fluxes_lag = St_fluxes_lag{T, dims1, dims2, backend, Arr1, Arr2}()

    return fluxes_lag
end

#-------------------------------------------------------------------------------------------
# Filter:
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_filter{T <: AbstractFloat, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}
    q_t::Arr1   = KernelAbstractions.zeros(backend,  T, dims1)
    fqf::Arr1   = KernelAbstractions.zeros(backend,  T, dims1)
    q_ti::Arr2  = KernelAbstractions.zeros(backend,  T, dims2)
    q_tij::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    b::Arr3     = KernelAbstractions.zeros(backend,  T, dims3)
    B::Arr4     = KernelAbstractions.zeros(backend,  T, dims4)
end
function allocate_filter(SD, nelem, npoin, ngl, T, backend; neqs=1, lfilter=false, ladapt=false)

    # `b` (dims3) is the element-local filter scratch, (nelem, ngl^d, neqs).
    # It is only consumed by DSS_nc_gather_rhs!/DSS_rhs! on the AMR path; with
    # ladapt == false filter! assembles straight into `B` (exactly like the GPU
    # kernels do) and never touches `b`. Sizing it to 1 in that case saves
    # nelem*ngl^d*neqs*sizeof(T) bytes -- easily hundreds of MB for a 3D LES run.
    lb = lfilter && ladapt

    if lfilter
        if SD == NSD_1D()
            dims1 = (Int64(neqs), Int64(ngl))
            dims2 = (Int64(ngl))
            dims3 = lb ? (Int64(nelem), Int64(ngl), Int64(neqs)) : (1, 1, 1)
            dims4 = (Int64(npoin), Int64(neqs))
        elseif SD == NSD_2D()
            dims1 = (Int64(neqs), Int64(ngl), Int64(ngl))
            dims2 = (Int64(ngl), Int64(ngl))
            dims3 = lb ? (Int64(nelem), Int64(ngl), Int64(ngl), Int64(neqs)) : (1, 1, 1, 1)
            dims4 = (Int64(npoin), Int64(neqs))
        elseif SD == NSD_3D()
            dims1 = (Int64(neqs), Int64(ngl), Int64(ngl), Int64(ngl))
            dims2 = (Int64(ngl), Int64(ngl), Int64(ngl))
            dims3 = lb ? (Int64(nelem), Int64(ngl), Int64(ngl), Int64(ngl), Int64(neqs)) : (1, 1, 1, 1, 1)
            dims4 = (Int64(npoin), Int64(neqs))
        end
    else
        if SD == NSD_1D()
            dims1 = (1, 1)
            dims2 = (1)
            dims3 = (1, 1, 1)
            dims4 = (1, 1)
        elseif SD == NSD_2D()
            dims1 = (1, 1, 1)
            dims2 = (1, 1)
            dims3 = (1, 1, 1, 1)
            dims4 = (1, 1)
        elseif SD == NSD_3D()
            dims1 = (1, 1, 1, 1)
            dims2 = (1, 1, 1)
            dims3 = (1, 1, 1, 1, 1)
            dims4 = (1, 1)
        end
    end

    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend,  T, dims3))
    Arr4 = typeof(KernelAbstractions.zeros(backend,  T, dims4))
    filter = St_filter{T, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}()

    return filter
end



#-------------------------------------------------------------------------------------------
# Laguerre filter
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_filter_lag{T <: AbstractFloat, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}

    q_t_lag::Arr1  = KernelAbstractions.zeros(backend,  T, dims1)
    fqf_lag::Arr1  = KernelAbstractions.zeros(backend,  T, dims1)
    q_ti_lag::Arr2 = KernelAbstractions.zeros(backend,  T, dims2)
    b_lag::Arr3    = KernelAbstractions.zeros(backend,  T, dims3)
    B_lag::Arr4    = KernelAbstractions.zeros(backend,  T, dims4)
end
function allocate_filter_lag(SD, nelem_semi_inf, npoin, ngl, ngr, T, backend; neqs=1, lfilter=false)

    if lfilter
        # NOTE: b_lag (dims3) is no longer written by filter! -- the Laguerre
        # block is summed straight into B_lag inside the element loop (2D
        # Laguerre + AMR is unsupported, so the element-local copy had no
        # consumer). It is kept at size 1 so the field still exists.
        if SD == NSD_1D()
            dims1 = (Int64(neqs), Int64(ngr))
            dims2 = (Int64(ngr))
            dims3 = (1, 1, 1)
            dims4 = (Int64(npoin), Int64(neqs))
        elseif SD == NSD_2D()
            dims1 = (Int64(neqs), Int64(ngl), Int64(ngr))
            dims2 = (Int64(ngl), Int64(ngr))
            dims3 = (1, 1, 1, 1)
            dims4 = (Int64(npoin), Int64(neqs))
        elseif SD == NSD_3D()
            # WARNING Allocate only 1 because there is no 3D Laguerre filter yet.
            # These used to be left undefined, which made allocate_filter_lag throw
            # an UndefVarError for a 3D Laguerre run with lfilter == true.
            dims1 = (1, 1, 1, 1)
            dims2 = (1, 1, 1)
            dims3 = (1, 1, 1, 1, 1)
            dims4 = (1, 1)
        end
        
    else
        if SD == NSD_1D()
            dims1 = (1, 1)
            dims2 = (1)
            dims3 = (1, 1, 1)
            dims4 = (1, 1)
        elseif SD == NSD_2D()
            dims1 = (1, 1, 1)
            dims2 = (1, 1)
            dims3 = (1, 1, 1, 1)
            dims4 = (1, 1)
        elseif SD == NSD_3D()             
            dims1 = (1, 1, 1, 1)
            dims2 = (1, 1, 1)
            dims3 = (1, 1, 1, 1, 1)
            dims4 = (1, 1)            
        end
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend,  T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend,  T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend,  T, dims3))
    Arr4 = typeof(KernelAbstractions.zeros(backend,  T, dims4))
    filter_lag = St_filter_lag{T, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}()

    return filter_lag
end


#-------------------------------------------------------------------------------------------
# GPU auxiliary arrays
#-------------------------------------------------------------------------------------------
Base.@kwdef mutable struct St_gpuAux{T <: AbstractFloat, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}

    flux_gpu::Arr1   = KernelAbstractions.zeros(backend, T, dims1)
    source_gpu::Arr2 = KernelAbstractions.zeros(backend, T, dims2)
    qbdy_gpu::Arr3   = KernelAbstractions.zeros(backend, T, dims3)

end
function allocate_gpuAux(SD, nelem, nedges_bdy, nfaces_bdy, ngl, T, backend; neqs=1)

    if backend == CPU()
        dims1 = (1, 1, 1, 1)
        dims2 = dims1
        dims3 = (1, 1, 1)
    else
        if SD == NSD_1D()
            dims1 = (Int64(nelem),      Int64(ngl), 2*neqs)
            dims2 = (Int64(nelem),      Int64(ngl),   neqs)
            dims3 = (Int64(0))
        elseif SD == NSD_2D()
            dims1 = (Int64(nelem),      Int64(ngl), Int64(ngl), 2*neqs)
            dims2 = (Int64(nelem),      Int64(ngl), Int64(ngl),   neqs)
            dims3 = (Int64(nedges_bdy), Int64(ngl),               neqs)
        elseif SD == NSD_3D()
            dims1 = (Int64(nelem),      Int64(ngl), Int64(ngl), Int64(ngl), 3*neqs)
            dims2 = (Int64(nelem),      Int64(ngl), Int64(ngl), Int64(ngl),   neqs)
            dims3 = (Int64(nfaces_bdy), Int64(ngl), Int64(ngl),               neqs)
        end
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend, T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend, T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend, T, dims3))
    gpuAux = St_gpuAux{T, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}()

    return gpuAux
end
#
# GPU Laguerre
#
Base.@kwdef mutable struct St_gpuAux_lag{T <: AbstractFloat, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}

    flux_lag_gpu::Arr1   = KernelAbstractions.zeros(backend, T, dims1)
    source_lag_gpu::Arr2 = KernelAbstractions.zeros(backend, T, dims2)
    qbdy_lag_gpu::Arr3   = KernelAbstractions.zeros(backend, T, dims3)

end
function allocate_gpuAux_lag(SD, nelem_semi_inf, nedges_bdy, nfaces_bdy, ngl, ngr, T, backend; neqs=1)

     if backend == CPU()
        dims1 = (1, 1, 1, 1)
        dims2 = dims1
        dims3 = (1, 1, 1)
    else
        if SD == NSD_1D()
            dims1 = (Int64(nelem_semi_inf), Int64(ngr), 2*neqs)
            dims2 = (Int64(nelem_semi_inf), Int64(ngr),   neqs)
            dims3 = (Int64(0))
        elseif SD == NSD_2D()
            dims1 = (Int64(nelem_semi_inf), Int64(ngl), Int64(ngr), 2*neqs)
            dims2 = (Int64(nelem_semi_inf), Int64(ngl), Int64(ngr),   neqs)
            dims3 = (Int64(nelem_semi_inf), Int64(ngl), Int64(ngr),   neqs)   # indexed [e, i, j, ieq]
        elseif SD == NSD_3D()
            error(" globalStructs.jl: --> 3D Laguerre not implemented yet!")
        end
    end
    
    Arr1 = typeof(KernelAbstractions.zeros(backend, T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend, T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend, T, dims3))
    gpuAux_lag = St_gpuAux_lag{T, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}()

    return gpuAux_lag
end

#
# Normals of the boundary sides of the 2D semi-infinite layer, for the GPU
# Dirichlet kernel (which cannot use the string tags): computed once on the host
# from laguerre_side_columns_2D (bc_constraints.jl) and copied to the backend.
#   side_n[e, s, :] : outward normal of column side s (s = 1 -> i = 1, s = 2 -> i = ngl)
#                     of element e when that side continues a boundary of the
#                     finite domain, (0, 0) otherwise (interior or periodic);
#   far_n[e, i, :]  : column direction of column i of element e (far-end normal).
#
function laguerre_bc_normals_gpu(mesh, T, backend)
    ne = Int64(mesh.nelem_semi_inf); ngl = Int64(mesh.ngl); ngr = Int64(mesh.ngr)
    side_n = zeros(T, ne, 2, 2)
    far_n  = zeros(T, ne, ngl, 2)
    if mesh.SD == NSD_2D() && ne > 0
        C = Array(mesh.connijk_lag); X = Array(mesh.coords)
        for (e, i, _, nx, ny) in laguerre_side_columns_2D(C, X, Array(mesh.poin_in_bdy_edge), mesh.bdy_edge_type,
                                                          mesh.nedges_bdy, ne, ngl, ngr)
            s = i == 1 ? 1 : 2
            side_n[e, s, 1] = nx; side_n[e, s, 2] = ny
        end
        for e = 1:ne, i = 1:ngl
            far_n[e, i, 1], far_n[e, i, 2] = laguerre_far_normal(C, X, e, i, ngr)
        end
    end
    side_n_b = KernelAbstractions.allocate(backend, T, size(side_n)); KernelAbstractions.copyto!(backend, side_n_b, side_n)
    far_n_b  = KernelAbstractions.allocate(backend, T, size(far_n));  KernelAbstractions.copyto!(backend, far_n_b,  far_n)
    return side_n_b, far_n_b
end

Base.@kwdef mutable struct St_gpuMoist{T <: AbstractFloat, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}

    flux_micro::Arr1   = KernelAbstractions.zeros(backend, T, dims1)
    source_micro::Arr2 = KernelAbstractions.zeros(backend, T, dims2)
    adjusted::Arr3     = KernelAbstractions.zeros(backend, T, dims3)
    Pm::Arr4           = KernelAbstractions.zeros(backend, T, dims4)
end

function allocate_gpuMoist(SD, npoin, nelem, ngl, T, backend, lmoist; neqs=1)

    if backend == CPU() || lmoist == false
        dims1 = (1, 1, 1, 1)
        dims2 = dims1
        dims3 = (1,1)
        dims4 = dims3
    else
        dims1 = (Int64(nelem),      Int64(ngl), Int64(ngl), Int64(ngl), 4)
        dims2 = (Int64(nelem),      Int64(ngl), Int64(ngl), Int64(ngl), 4)
        dims3 = (Int64(npoin), 9)
        dims4 = (Int64(npoin), 3)
    end

    Arr1 = typeof(KernelAbstractions.zeros(backend, T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend, T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend, T, dims3))
    Arr4 = typeof(KernelAbstractions.zeros(backend, T, dims4))
    gpuMoist = St_gpuMoist{T, dims1, dims2, dims3, dims4, backend, Arr1, Arr2, Arr3, Arr4}()

    return gpuMoist
end


Base.@kwdef mutable struct St_ncfArrays{T <: AbstractFloat, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}

    q_el::Arr1      = KernelAbstractions.zeros(backend, T, dims1)
    q_el_pro::Arr1  = KernelAbstractions.zeros(backend, T, dims1)
    q_ghost_p::Arr2 = KernelAbstractions.zeros(backend, T, dims2)
    q_ghost_c::Arr3 = KernelAbstractions.zeros(backend, T, dims3)
end

function allocate_ncfArrays(SD, num_ncf_pg, num_ncf_cg, ngl, T, backend; neqs=1)

    if SD == NSD_1D() || SD == NSD_2D()
        dims1 = (Int64(ngl))
        dims2 = (Int64(num_ncf_pg * (ngl)), Int64(neqs))
        dims3 = (Int64(num_ncf_cg * (ngl)))
    elseif SD == NSD_3D()
        ngl2 = ngl * ngl
        dims1 = (Int64(ngl * ngl))
        dims2 = (Int64(num_ncf_pg * (ngl2)), Int64(neqs))
        dims3 = (Int64(num_ncf_cg * (ngl2)))
    end
    Arr1 = typeof(KernelAbstractions.zeros(backend, T, dims1))
    Arr2 = typeof(KernelAbstractions.zeros(backend, T, dims2))
    Arr3 = typeof(KernelAbstractions.zeros(backend, T, dims3))
    ncf_arrays = St_ncfArrays{T, dims1, dims2, dims3, backend, Arr1, Arr2, Arr3}()

    return ncf_arrays
end
