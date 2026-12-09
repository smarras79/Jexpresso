#
# volume_fluxes.jl — Two-point volume fluxes for the flux-differencing
# expansion (:lkep => true), 3D compressible Euler in total energy (ρ, ρu, ρv, ρw, ρE).
#
# user_fluxaux! fills fluxaux[ip,:] = [ρ, u, v, w, p, ρE] once per node, and
# flux_turbo(aux_l, aux_r, volume_flux, ::NSD_3D) returns the symmetric
# two-point fluxes (F, G, H) along x, y, z (Trixi.jl's compressible_euler_3d.jl).
# The 2D fluxes stay in the problem's user_flux.jl; the NSD_3D argument keeps
# the 3D methods distinct from those three-argument flux_turbo methods.
#
# ln_mean and inv_ln_mean are copied from Trixi.jl (src/auxiliary/math.jl, MIT license,
# Copyright (c) 2020-present The Trixi.jl Authors). The logarithmic mean follows
# F. Ismail, P. L. Roe, Affordable, entropy-consistent Euler flux functions II: Entropy
# production at shocks, J. Comput. Phys. 228 (2009) 5410-5436, doi:10.1016/j.jcp.2009.04.021
#

@inline ln_mean(x::Real, y::Real) = ln_mean(promote(x, y)...)

@inline function ln_mean(x::RealT, y::RealT) where {RealT <: Real}
    epsilon_f2 = convert(RealT, 1.0e-4)
    f2 = (x * (x - 2 * y) + y * y) / (x * (x + 2 * y) + y * y) # f2 = f^2
    if f2 < epsilon_f2
        return (x + y) / @evalpoly(f2,
                         2,
                         convert(RealT, 2 / 3),
                         convert(RealT, 2 / 5),
                         convert(RealT, 2 / 7))
    else
        return (y - x) / log(y / x)
    end
end

@inline inv_ln_mean(x::Real, y::Real) = inv_ln_mean(promote(x, y)...)

@inline function inv_ln_mean(x::RealT, y::RealT) where {RealT <: Real}
    epsilon_f2 = convert(RealT, 1.0e-4)
    f2 = (x * (x - 2 * y) + y * y) / (x * (x + 2 * y) + y * y) # f2 = f^2
    if f2 < epsilon_f2
        return @evalpoly(f2,
                         2,
                         convert(RealT, 2 / 3),
                         convert(RealT, 2 / 5),
                         convert(RealT, 2 / 7)) / (x + y)
    else
        return log(y / x) / (y - x)
    end
end

@inline function user_fluxaux!(aux, SD::NSD_3D, q, ::TOTAL,
                               ::Union{ranocha,kennedy_gruber,shima_et_al,chandrashekar})
    PhysConst = PhysicalConst{Float64}()
    rho = q[1]
    rho_u = q[2]
    rho_v = q[3]
    rho_w = q[4]
    rho_e = q[5]

    u = rho_u/rho
    v = rho_v/rho
    w = rho_w/rho
    p = PhysConst.γm1*(rho_e - 0.5*(rho_u*u + rho_v*v + rho_w*w))

    aux[1] = rho
    aux[2] = u
    aux[3] = v
    aux[4] = w
    aux[5] = p
    aux[6] = rho_e
end

@inline function flux_turbo(u_ll, u_rr, ::ranocha, ::NSD_3D)
    γ = PhysicalConst{Float64}().γ
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = u_ll[1], u_ll[2], u_ll[3], u_ll[4], u_ll[5]
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = u_rr[1], u_rr[2], u_rr[3], u_rr[4], u_rr[5]

    rho_mean = ln_mean(rho_ll, rho_rr)
    inv_rho_p_mean = p_ll*p_rr*inv_ln_mean(rho_ll*p_rr, rho_rr*p_ll)
    v1_avg = 0.5*(v1_ll + v1_rr)
    v2_avg = 0.5*(v2_ll + v2_rr)
    v3_avg = 0.5*(v3_ll + v3_rr)
    p_avg = 0.5*(p_ll + p_rr)
    vsq = 0.5*(v1_ll*v1_rr + v2_ll*v2_rr + v3_ll*v3_rr)
    eint = vsq + inv_rho_p_mean/(γ - 1.0)

    f1 = rho_mean*v1_avg
    f2 = f1*v1_avg + p_avg
    f3 = f1*v2_avg
    f4 = f1*v3_avg
    f5 = f1*eint + 0.5*(p_ll*v1_rr + p_rr*v1_ll)

    g1 = rho_mean*v2_avg
    g2 = g1*v1_avg
    g3 = g1*v2_avg + p_avg
    g4 = g1*v3_avg
    g5 = g1*eint + 0.5*(p_ll*v2_rr + p_rr*v2_ll)

    h1 = rho_mean*v3_avg
    h2 = h1*v1_avg
    h3 = h1*v2_avg
    h4 = h1*v3_avg + p_avg
    h5 = h1*eint + 0.5*(p_ll*v3_rr + p_rr*v3_ll)
    return SVector(f1, f2, f3, f4, f5), SVector(g1, g2, g3, g4, g5), SVector(h1, h2, h3, h4, h5)
end

@inline function flux_turbo(u_ll, u_rr, ::kennedy_gruber, ::NSD_3D)
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll, rho_e_ll = u_ll[1], u_ll[2], u_ll[3], u_ll[4], u_ll[5], u_ll[6]
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr, rho_e_rr = u_rr[1], u_rr[2], u_rr[3], u_rr[4], u_rr[5], u_rr[6]

    rho_avg = 0.5*(rho_ll + rho_rr)
    v1_avg = 0.5*(v1_ll + v1_rr)
    v2_avg = 0.5*(v2_ll + v2_rr)
    v3_avg = 0.5*(v3_ll + v3_rr)
    p_avg = 0.5*(p_ll + p_rr)
    e_avg = 0.5*(rho_e_ll/rho_ll + rho_e_rr/rho_rr)
    h_avg = rho_avg*e_avg + p_avg

    f1 = rho_avg*v1_avg
    f2 = f1*v1_avg + p_avg
    f3 = f1*v2_avg
    f4 = f1*v3_avg
    f5 = h_avg*v1_avg

    g1 = rho_avg*v2_avg
    g2 = g1*v1_avg
    g3 = g1*v2_avg + p_avg
    g4 = g1*v3_avg
    g5 = h_avg*v2_avg

    h1 = rho_avg*v3_avg
    h2 = h1*v1_avg
    h3 = h1*v2_avg
    h4 = h1*v3_avg + p_avg
    h5 = h_avg*v3_avg
    return SVector(f1, f2, f3, f4, f5), SVector(g1, g2, g3, g4, g5), SVector(h1, h2, h3, h4, h5)
end

@inline function flux_turbo(u_ll, u_rr, ::shima_et_al, ::NSD_3D)
    γ = PhysicalConst{Float64}().γ
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = u_ll[1], u_ll[2], u_ll[3], u_ll[4], u_ll[5]
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = u_rr[1], u_rr[2], u_rr[3], u_rr[4], u_rr[5]

    rho_avg = 0.5*(rho_ll + rho_rr)
    v1_avg = 0.5*(v1_ll + v1_rr)
    v2_avg = 0.5*(v2_ll + v2_rr)
    v3_avg = 0.5*(v3_ll + v3_rr)
    p_avg = 0.5*(p_ll + p_rr)
    kin = 0.5*(v1_ll*v1_rr + v2_ll*v2_rr + v3_ll*v3_rr)
    inv_gamma_minus_one = 1.0/(γ - 1.0)

    f1 = rho_avg*v1_avg
    f2 = f1*v1_avg + p_avg
    f3 = f1*v2_avg
    f4 = f1*v3_avg
    f5 = p_avg*v1_avg*inv_gamma_minus_one + f1*kin + 0.5*(p_ll*v1_rr + p_rr*v1_ll)

    g1 = rho_avg*v2_avg
    g2 = g1*v1_avg
    g3 = g1*v2_avg + p_avg
    g4 = g1*v3_avg
    g5 = p_avg*v2_avg*inv_gamma_minus_one + g1*kin + 0.5*(p_ll*v2_rr + p_rr*v2_ll)

    h1 = rho_avg*v3_avg
    h2 = h1*v1_avg
    h3 = h1*v2_avg
    h4 = h1*v3_avg + p_avg
    h5 = p_avg*v3_avg*inv_gamma_minus_one + h1*kin + 0.5*(p_ll*v3_rr + p_rr*v3_ll)
    return SVector(f1, f2, f3, f4, f5), SVector(g1, g2, g3, g4, g5), SVector(h1, h2, h3, h4, h5)
end

@inline function flux_turbo(u_ll, u_rr, ::chandrashekar, ::NSD_3D)
    γ = PhysicalConst{Float64}().γ
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = u_ll[1], u_ll[2], u_ll[3], u_ll[4], u_ll[5]
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = u_rr[1], u_rr[2], u_rr[3], u_rr[4], u_rr[5]

    beta_ll = 0.5*rho_ll/p_ll
    beta_rr = 0.5*rho_rr/p_rr
    vsq = 0.5*(v1_ll^2 + v2_ll^2 + v3_ll^2) + 0.5*(v1_rr^2 + v2_rr^2 + v3_rr^2)
    rho_avg = 0.5*(rho_ll + rho_rr)
    rho_mean = ln_mean(rho_ll, rho_rr)
    beta_mean = ln_mean(beta_ll, beta_rr)
    beta_avg = 0.5*(beta_ll + beta_rr)
    v1_avg = 0.5*(v1_ll + v1_rr)
    v2_avg = 0.5*(v2_ll + v2_rr)
    v3_avg = 0.5*(v3_ll + v3_rr)
    p_mean = 0.5*rho_avg/beta_avg
    ef = 0.5*(1.0/((γ - 1.0)*beta_mean) - vsq)

    f1 = rho_mean*v1_avg
    f2 = f1*v1_avg + p_mean
    f3 = f1*v2_avg
    f4 = f1*v3_avg
    f5 = f1*ef + f2*v1_avg + f3*v2_avg + f4*v3_avg

    g1 = rho_mean*v2_avg
    g2 = g1*v1_avg
    g3 = g1*v2_avg + p_mean
    g4 = g1*v3_avg
    g5 = g1*ef + g2*v1_avg + g3*v2_avg + g4*v3_avg

    h1 = rho_mean*v3_avg
    h2 = h1*v1_avg
    h3 = h1*v2_avg
    h4 = h1*v3_avg + p_mean
    h5 = h1*ef + h2*v1_avg + h3*v2_avg + h4*v3_avg
    return SVector(f1, f2, f3, f4, f5), SVector(g1, g2, g3, g4, g5), SVector(h1, h2, h3, h4, h5)
end
