Base.@kwdef mutable struct St_Wall_model{T <: AbstractFloat, backend, VT}
    dims1::Any   # array size: a field, not a type parameter, so the type does not change with the mesh
    dims2::Any   # array size: a field, not a type parameter, so the type does not change with the mesh
    dims3::Any   # array size: a field, not a type parameter, so the type does not change with the mesh

    τ_f::VT = KernelAbstractions.zeros(backend,  T, dims1)
    wθ::VT  = KernelAbstractions.zeros(backend,  T, dims2)
    wqv::VT = KernelAbstractions.zeros(backend,  T, dims3)

end

function allocate_Wall_model(nface, ngl, T, backend; lwall_model=false, lmoist=false)
    # Fixed: Only allocate arrays if wall model is enabled to save memory
    if (lwall_model == true) && (lmoist == true)
        dims1 = (nface, ngl, ngl, 3)
        dims2 = (nface, ngl, ngl, 1)
        dims3 = (nface, ngl, ngl, 1)
    elseif (lwall_model == true) && (lmoist == false)
        dims1 = (nface, ngl, ngl, 3)
        dims2 = (nface, ngl, ngl, 1)
        dims3 = (0, 0, 0, 0)
    else
        # Allocate minimal empty arrays when wall model is disabled
        dims1 = (0, 0, 0, 0)
        dims2 = (0, 0, 0, 0)
        dims3 = (0, 0, 0, 0)
    end

    VT = typeof(KernelAbstractions.zeros(backend, T, dims1))
    wm = St_Wall_model{T, backend, VT}(dims1 = dims1, dims2 = dims2, dims3 = dims3)
    return wm
end
