#
# Bathymetry source term for the non-linear shallow water equations,
# in the well-balanced perturbation split documented in user_flux.jl:
#
#   S = (0, -g (H - He) ∂Hb/∂x, -g (H - He) ∂Hb/∂y)
#
# where H = q[1] is the water depth above the bathymetry and He = qe[1]
# is the lake-at-rest depth. At rest H = He, so S vanishes node-by-node
# exactly as the perturbation pressure flux g(H² - He²)/2 does: the
# discrete equilibrium leaves nothing for the wet/dry 1/H division to
# amplify.
#
# Here Hb is flat, but we keep it for the future multi-layer model
#
# ReducedGravity_entrain: identical to ReducedGravity/user_source.jl except for
# ENTRAINMENT from the deep, motionless layer into the active layer wherever it
# is thinner than _H_ENTRAIN_SWE (McCreary & Kundu 1988):
#
#   S[1] = w_e = (H_e - H)^2 / (t_e H_e)   for H < H_e,   0 otherwise.
#
# For these parameters (H0 = 150 m, g' = 0.015, tau0 = 0.03) the Sverdrup
# interior of the subpolar gyre outcrops in the north-west: the Ekman suction
# (~1e-6 m/s) empties the layer there. Without entrainment the layer thins to
# the 1 mm film, its momentum is set by its thick neighbours (filter, fluxes)
# and u = Hu/H blows up; the clip then keeps H >= 1 mm by ADDING the missing
# water every stage. Entrainment adds it physically and smoothly instead -- the
# upwelled deep water -- and holds the layer near H_e, so the thin-film
# machinery (clip, cap, desingularization) never engages. The entrained volume
# is not compensated (the upper layer gains the upwelled water).
#
const _H_ENTRAIN_SWE = 10.0      # entrainment thickness H_e [m]
const _T_ENTRAIN_SWE = 86400.0   # entrainment time scale t_e [s]

@inline function _swe_entrainment(H)
    return zero(H)
    #T  = typeof(H)
    #He = T(_H_ENTRAIN_SWE)
    #d  = max(He - H, zero(T))
    #return d * d / (T(_T_ENTRAIN_SWE) * He)
end

# Dry-layer momentum relaxation rate [1/s]. Relaxation is strongest at
# the artificial depth floor and fades out over the wind-forcing transition.
# At Δt = 1200 s the maximum relaxation rate gives σΔt = 0.25.

const _SIGMA_DRY_SWE = 0.25 / 1200   # NOTE - need to choose it appropriately with dt
const _F0_SWE        = 8.37e-5 # Coriolis parameter [1/s]  (Choi et al. 2004, Sec. 3.1)
const _BETA_SWE      = 1.8e-11 # Coriolis beta parameter [1/(m s)] (Choi et al. 2004, Sec. 3.1)
const _TAU0_SWE      = 0.03    # maximum wind stress [N/m²]
const _RHO_SWE       = 1000.0  # reference water density [kg/m³]
const _KAPPA_SWE     = 1.0e-8  # linear bottom drag [1/s]

# Distribute the surface wind stress linearly over this upper-layer depth.
const _H_WIND_DEPTH_SWE = 50.0
# Temporary diagnostic switch: keep the 50 m linear wind-stress distribution on.
const _SWE_WIND_DEPTH_TAPER_ENABLED = true
# Preserve the existing thin-layer momentum-relaxation transition separately.
const _H_DRY_RELAXATION_FULL_SWE = 0.1
# Disable that legacy 1 mm–0.1 m momentum-relaxation taper for this experiment.
const _SWE_DRY_LAYER_MOMENTUM_RELAXATION_ENABLED = false

@inline function _swe_wind_depth_fraction(H)
    T = typeof(H)
    Hwind = T(_H_WIND_DEPTH_SWE)
    return clamp(H / Hwind, zero(T), one(T))
end

@inline function _swe_wind_fraction(H)
    _SWE_WIND_DEPTH_TAPER_ENABLED || return one(H)
    return _swe_wind_depth_fraction(H)
end

@inline function _swe_dry_fraction(H)
    T = typeof(H)
    Hdry = T(_H_WET_SWE)
    Hfull = T(_H_DRY_RELAXATION_FULL_SWE)
    s = clamp((H - Hdry) / (Hfull - Hdry), zero(T), one(T))
    return s*s*(T(3) - T(2)*s)
end

#No bathymetry gradient in the reduced gravity case, so we can just return 0.0, 0.0
#Keeping it here for later when we have multiple layers
@inline function _swe_bathy_grad(x, y) 
    return 0.0, 0.0
end

#Calculate coriolis parameter with beta-plane approximation f(y) = f0 + β (y - yc) [1/s]
@inline function _swe_coriolis(y, ymin, ymax)
    y_center = 0.5 * (ymin + ymax)
    return _F0_SWE + _BETA_SWE * (y - y_center)
end

#Calculate wind stress with a zonal cosine profile in y-direction
@inline function _swe_wind_stress(y, ymin, ymax)
    Ly = ymax - ymin
    Ly > 0 || throw(ArgumentError(
        "Invalid y bounds: ymin=$ymin, ymax=$ymax"
    ))
    yn = (y - ymin) / Ly

    τx = - _TAU0_SWE * cospi(2.0 * yn)
    τy = 0.0

    return τx, τy
end

function user_source!(S,
                      q,
                      qe,
                      npoin::TInt,
                      ::CL, ::TOTAL;
                      neqs=3, x=0.0, y=0.0, ymin=0.0, ymax=0.0, xmin=0.0, xmax=0.0)

    H  = q[1]
    Hu = q[2]
    Hv = q[3]

    dH = max(H, 0.0) - qe[1]   # clamped depth perturbation w.r.t. lake at rest
    dHbdx, dHbdy = _swe_bathy_grad(x, y)

    τx, τy = _swe_wind_stress(y, ymin, ymax) #NOTE - make sure ymin and ymax are passed correctly to this function

    f = _swe_coriolis(y, ymin, ymax)

    #Entrainment from the deep layer (mass source of the continuity equation)
    S[1] = _swe_entrainment(H)

    #Bathymetry (pressure) source term
    S[2] = -_G_SWE * dH * dHbdx 
    S[3] = -_G_SWE * dH * dHbdy 

    #Coriolis term
    S[2] += f * Hv
    S[3] -= f * Hu

    #Wind shear stress term
    wet = _swe_wind_fraction(H)
    S[2] += wet * τx / _RHO_SWE
    S[3] += wet * τy / _RHO_SWE

    #bottom drag term
    S[2] -= _KAPPA_SWE * Hu
    S[3] -= _KAPPA_SWE * Hv
    #S[2] -= _C_D_SWE * Hu * sqrt(Hu^2 + Hv^2) / H
    #S[3] -= _C_D_SWE * Hv * sqrt(Hu^2 + Hv^2) / H


    # Optional legacy dry-layer momentum relaxation, separate from the 50 m
    # wind-stress distribution. Disabled for this experiment.
    if _SWE_DRY_LAYER_MOMENTUM_RELAXATION_ENABLED
        σ = (one(wet) - _swe_dry_fraction(H)) * _SIGMA_DRY_SWE
        S[2] -= σ * Hu
        S[3] -= σ * Hv
    end
end

function user_source!(S,
                      q,
                      qe,
                      npoin::Int64,
                      ::CL, ::PERT;
                      neqs=3, x=0.0, y=0.0, ymin=0.0, ymax=0.0, xmin=0.0, xmax=0.0)
    user_source!(S, q, qe, npoin, CL(), TOTAL();
                 neqs=neqs, x=x, y=y, ymin=ymin, ymax=ymax, xmin=xmin, xmax=xmax)
end

function user_source_gpu(q, qe, x, y, PhysConst, xmax, xmin, ymax, ymin, lpert)
    T  = eltype(q)
    H  = q[1]
    Hu = q[2]
    Hv = q[3]
    
    #Wind stress
    Ly = ymax - ymin
    yn = (y - ymin) / Ly    
    τx = -T(_TAU0_SWE) * cospi(T(2.0) * yn)
    τy = T(0.0)

    # Apply the same linear depth share of wind stress as the CPU source.
    wet = _swe_wind_fraction(H)

    #Coriolis
    yc = T(0.5) * (ymin + ymax)
    f = T(_F0_SWE) + T(_BETA_SWE) * (y - yc)

    #Bottom drag
    ρ = T(_RHO_SWE)
    κ = T(_KAPPA_SWE)

    σ = _SWE_DRY_LAYER_MOMENTUM_RELAXATION_ENABLED ?
        (one(T) - _swe_dry_fraction(H)) * T(_SIGMA_DRY_SWE) : zero(T)
    #return T(0.0), T(-g * dH * dHbdx + f*q[3] + τx/ρ - κ*q[2] - σ * q[2]  ), T(-g * dH * dHbdy - f*q[2] + τy/ρ - κ*q[3] - σ * q[3])
    return _swe_entrainment(H),
           f*Hv + wet*τx/ρ - (σ + κ) * Hu , 
          -f*Hu + wet*τy/ρ - (σ + κ) * Hv #pressure term removed - flat bathymetry assumed
end
