# Flat bottom, no Coriolis, wind stress, or bottom drag.
# Viscosity is represented by the standard viscous operator and is set to
# zero in this wave-speed baseline case.
function user_source!(S, q, qe, npoin::TInt,
                      ::CL, ::TOTAL; neqs=3, kwargs...)
    @inbounds for i in 1:neqs
        S[i] = 0.0
    end
    return nothing
end

function user_source!(S, q, qe, npoin::Int64,
                      ::CL, ::PERT; neqs=3, kwargs...)
    user_source!(S, q, qe, npoin, CL(), TOTAL(); neqs=neqs)
end

function user_source_gpu(q, qe, x, y, PhysConst, xmax, xmin, ymax, ymin, lpert)
    T = eltype(q)
    return T(0), T(0), T(0)
end
