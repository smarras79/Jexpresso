Base.@kwdef mutable struct St_LargeScaleTendencies{T <: AbstractFloat, backend, VT}
    dims1::Any   # array size: a field, not a type parameter, so the type does not change with the mesh

    # WIP

    Rad_cool::VT  = KernelAbstractions.zeros(backend,  T, dims1)
    T_adv::VT     = KernelAbstractions.zeros(backend,  T, dims1)
    q_adv::VT     = KernelAbstractions.zeros(backend,  T, dims1)

end

function allocate_LargeScaleTendencies(npoin, mesh, inputs, T, backend; lLST=false)

    if lLST
        dims1 = (Int64(npoin),1)
    else
        dims1 = (Int64(1))
    end

    VT  = typeof(KernelAbstractions.zeros(backend, T, dims1))
    LST = St_LargeScaleTendencies{T, backend, VT}(dims1 = dims1)
    if (lLST)
        read_large_scale!(backend, inputs[:LST_files], LST, mesh)
    end

    return LST
end
