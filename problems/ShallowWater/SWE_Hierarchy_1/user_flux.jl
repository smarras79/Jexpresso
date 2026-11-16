# Full nonlinear shallow-water fluxes on a flat bottom.
# State: q = [h, hu, hv]. The pressure gh^2/2 remains in the flux;
# qe is intentionally unused (there is no well-balanced/reference split).
const _SWE_H1_G = 9.81

function user_flux!(F, G, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::TOTAL; neqs=3, ip=1)
    h  = q[1]
    hu = q[2]
    hv = q[3]
    u  = hu / h
    v  = hv / h
    p  = 0.5 * _SWE_H1_G * h * h

    F[1] = hu
    F[2] = hu * u + p
    F[3] = hu * v

    G[1] = hv
    G[2] = hv * u
    G[3] = hv * v + p
    return nothing
end

function user_flux!(F, G, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::PERT; neqs=3, ip=1)
    user_flux!(F, G, SD, q, qe, mesh, CL(), TOTAL(); neqs=neqs, ip=ip)
end

function user_flux_gpu(q, qe, PhysConst, lpert)
    T  = eltype(q)
    h  = q[1]
    hu = q[2]
    hv = q[3]
    u  = hu / h
    v  = hv / h
    p  = T(0.5) * T(_SWE_H1_G) * h * h

    return T(hu), T(hu*u + p), T(hu*v),
           T(hv), T(hv*u),     T(hv*v + p)
end

function user_max_wave_speed(q, qe, SD::NSD_2D, ::TOTAL;
                             nx::Float64=1.0, ny::Float64=0.0, neqs=3)
    h = q[1]
    u = q[2] / h
    v = q[3] / h
    return abs(u * nx + v * ny) + sqrt(_SWE_H1_G * h)
end

function user_max_wave_speed(q, qe, SD::NSD_2D, ::PERT;
                             nx::Float64=1.0, ny::Float64=0.0, neqs=3)
    user_max_wave_speed(q, qe, SD, TOTAL(); nx=nx, ny=ny, neqs=neqs)
end
