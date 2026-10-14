# Closed, free-slip walls on all four sides of the square basin.
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String,
                            qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    @inbounds for k in 1:_BCW_NLAYERS
        ix, iy = _bcw_xidx(k), _bcw_yidx(k)
        normal_momentum = nx*q[ix] + ny*q[iy]
        qbdy[ix] = q[ix] - normal_momentum*nx
        qbdy[iy] = q[iy] - normal_momentum*ny
    end
    return nothing
end

function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String,
                            qbdy::AbstractArray, nx::AbstractFloat,
                            ny::AbstractFloat, qe, ::PERT)
    user_bc_dirichlet!(q, coords, t, tag, qbdy, nx, ny, qe, TOTAL())
end

function user_bc_neumann(q::AbstractArray, gradq::AbstractArray, coords,
                         t::AbstractFloat, tag::String, inputs)
    return zeros(size(q, 2), 1)
end

function user_bc_neumann(q::AbstractArray, gradq::AbstractArray, coords,
                         t::AbstractFloat, inputs)
    return zeros(size(q, 2), 1)
end

function user_bc_dirichlet_gpu(q, qe, coords, t, nx, ny, qbdy, lpert)
    error("TwoLayerBaroclinicWave currently supports the CPU backend only")
end
