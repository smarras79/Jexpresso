#----------------------------------------------------------------------
# SHARED SGS HELPERS
#----------------------------------------------------------------------
#
# Buoyancy stability function for the eddy viscosity (Lilly 1962;
# Deardorff 1980; Moeng 1984):
#
#     f(Ri) = sqrt(max(0, 1 - Ri/Pr_t)),   Ri = N²/S²
#
# so that
#
#     ν_t = (C_s Δ)² |S| f(Ri) = (C_s Δ)² sqrt(S² - N²/Pr_t).
#
# Stable (Ri > 0) reduces mixing and shuts it off at Ri = Pr_t; unstable
# (Ri < 0) enhances it. The right-hand form shows the unstable branch is
# well behaved without a cap: as |S| → 0 it tends to (C_s Δ)² sqrt(-N²/Pr_t),
# it does not blow up.
#
# This replaces the earlier branch that used the Monin-Obukhov SURFACE-LAYER
# function min(sqrt(1 - 16 Ri), 3) on the unstable side. The 16 there belongs
# to the φ_m profile relationship, not to an SGS closure; against Lilly's
# coefficient of 1/Pr_t ≈ 1.43 it over-predicts the eddy viscosity by up to
# the 3x cap throughout a convective mixed layer, i.e. exactly where a CBL
# LES is most sensitive to spurious dissipation.
#
# Include water-vapour buoyancy in clear-air N² so moisture gradients can drive mixing.
const SGS_N2_VIRTUAL = Ref(true)
# Use the total water gradient for saturated N². Disabling this uses condensate alone.
const SGS_N2_DQW = Ref(true)

# Cap the stability factor at 4 to limit amplification when strain is nearly zero.
const SGS_FRI_MAX2 = 16.0
@inline function sgs_stability_function(Ri, Pr_t)
    return sqrt(clamp(1.0 - Ri/Pr_t, zero(Ri), oftype(Ri, SGS_FRI_MAX2)))
end

#
# A potential temperature can never legitimately be this small, so this is the
# floor under the N2 denominator. It used to be 1e-12, which guards against
# nothing physical: it passes theta = 1e-6 K straight through and hands back
# g/theta = 1e7. 1 K is unreachable for a real theta and catches the one way
# this actually goes wrong -- a PERT run whose base state never got filled,
# leaving theta' in the denominator. N2 = 0 there is the safe answer: f_Ri = 1,
# i.e. no buoyancy correction rather than an arbitrary one.
const SGS_THETA_FLOOR = 1.0

# Mason & Thomson (1992) mixing length squared, with an optional wall limit.
# Setup supplies the wall distance, including any requested near-wall floor.
# A zero distance gives zero mixing length when damping is enabled.
@inline function sgs_mixing_length2(C_s2, Δ2, z, karman, lwall_damping)
    CsΔ2 = C_s2 * Δ2
    lwall_damping || return CsΔ2
    κz2 = (karman * max(z, zero(z)))^2
    den = CsΔ2 + κz2
    # den == 0 only if C_sΔ and κz both vanish (C_s = 0, or a degenerate
    # element ON the wall); ℓ² is 0 there either way, and this keeps it out of
    # 0/0 rather than seeding the viscosity field with a NaN.
    return den > 0.0 ? CsΔ2 * κz2 / den : zero(CsΔ2)
end

#----------------------------------------------------------------------
# SMAGORINSKY
#----------------------------------------------------------------------
#
# LEGACY per-node path. When :visc_model is SMAG()/VREM(), params.sgs is a
# concrete AbstractSGSModel and the RHS goes through compute_sgs_cache! plus
# the cache-reading SGS_diffusion further down instead of these methods. They
# are kept for the sgs === nothing dispatches only, and they read C_s from
# PhysConst directly, so they do NOT honour an inputs[:C_s] override — put new
# closure work in compute_sgs_cache!, not here.
#
@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               ::SMAG, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)

    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_temperature = (ieq == 4)
    
    #
    # Neutral/unstable: Pr_t ≈ 0.7 - 0.85
    # Stable:           Pr_t ≈ 1.0 - 2.0 (usually handled with Richardson corrections)
    # Very unstable:    Pr_t ≈ 1/3
    #
    Pr_t  = PhysConst.Pr_t   # Turbulent Prandtl number
    Sc_t  = PhysConst.Sc_t   # Turbulent Schmidt number for other scalars
    μ_mol = PhysConst.μ_mol  # Molecular viscosity [Pa·s]
    κ_mol = PhysConst.κ_mol  # Molecular thermal diffusivity [m²/s]
    C_s   = PhysConst.C_s    # Smagorinsky constant
    cp    = PhysConst.cp
    C_s2  = C_s*C_s
    # EOS-consistent cp = γ·R/(γ-1). Using PhysConst.cp directly is unsafe
    # for non-dimensional setups where Rair is rescaled but cp is left at its
    # SI value, which would over-estimate k_eff by orders of magnitude.
    cp    = PhysConst.γ * PhysConst.Rair / PhysConst.γm1


    # Smagorinsky
    # Strain rate tensor (symmetric part of velocity gradient)
    S11 = u11
    S22 = u22
    S12 = 0.5 * (u12 + u21)
    S21 = S12

    # Strain rate magnitude
    # |S| = sqrt(2 * S_ij * S_ij)
    S_ij_S_ij = S11*S11 + S22*S22 + 2.0*S12*S12
    Sij       = sqrt(2.0 * S_ij_S_ij)

    # Turbulent viscosity (same for all equations)
    μ_turb = ρ * C_s2 * Δ2 * Sij
    if is_u_momentum || is_v_momentum

        return (μ_mol + μ_turb) * visc_coeffieq[ieq] # effective viscosity

    elseif is_temperature
        # DYNAMIC, not kinematic: the prognostic variable is ρθ (ρhl, ρqx),
        # so the diffusive flux assembled by _expansion_visc! as κ_eff·∇θ must
        # carry the ρ of ρ·ν_t/Pr_t·∇θ. Dividing μ_turb by ρ here cancelled it
        # and left every scalar flux short by a factor ρ (≈14% at the surface,
        # and inconsistent with the momentum branch above, which is dynamic).
        κ_turb = μ_turb / Pr_t

        if ltheta_eqn
            return κ_turb * visc_coeffieq[ieq]
        else
            return (ρ*κ_mol + κ_turb) * visc_coeffieq[ieq]
        end

    else
        κ_turb_scalar = μ_turb / Sc_t   # dynamic, see the θ branch above
        return (ρ*κ_mol + κ_turb_scalar) * visc_coeffieq[ieq]
    end

end


#=============================================================================
 NOT CALLED. NOTHING IN THE TREE REACHES THIS METHOD.

 The 3D viscous path goes through the CACHE form instead. _expansion_visc!
 (rhs.jl, NSD_3D, ContGal) calls compute_sgs_cache! ONCE per element and then,
 inside the equation loop, the seven-argument reader

     SGS_diffusion(visc_coeffieq, ieq, rho, ip, sgs, ltheta_eqn, SD)

 which is defined far below in this file and just looks up sgs.mu_turb[ip].
 The strain rate, the buoyancy correction and the FILTER WIDTH Delta^2 all
 live in compute_sgs_cache! now -- so an @info added here never prints, and a
 change made here has no effect on any 3D run.

 The 2D long form directly above IS live: the NSD_2D _expansion_visc! still
 passes the velocity gradients and Delta2 explicitly.

 AND IT HAS DRIFTED, which is the reason for a banner rather than a deletion.
 This copy has no near-wall length limit -- no lwall_damping, no karman, no
 l = min(C_s*Delta, kappa*z) -- while compute_sgs_cache! does. Routing 3D back
 through here would silently drop the wall damping and inflate nu_t in the
 first element above the surface, which is exactly where an LES with a wall
 model can least afford it.

 To instrument the filter width, put the @info in compute_sgs_cache! (the
 SGS_SMAG method), whose Delta2 argument is the square of
 mesh.Delta_elem_filter[iel]/nop. Or read it off the mesh driver's
 "LES filter width" line, which prints the global range at startup and needs
 no code change at all.
=============================================================================#
@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u33,
                               u12, u21,
                               u13, u31,
                               u23, u32,
                               θ_ref,
                               dθdz,
                               PhysConst, Δ2,
                               ::SMAG, ::NSD_3D;
                               ltheta_eqn=true,
                               lrichardson=false)
    
    PhysConst = PhysicalConst{Float64}()
    C_s   = PhysConst.C_s       # Smagorinsky constant
    Pr_t  = PhysConst.Pr_t      # Turbulent Prandtl number
    Sc_t  = PhysConst.Sc_t      # Turbulent Schmidt number
    μ_mol = PhysConst.μ_mol     # Molecular viscosity [Pa·s]
    κ_mol = PhysConst.κ_mol     # Molecular thermal diffusivity [m²/s]
    g     = PhysConst.g
    cp    = PhysConst.cp
    C_s2  = C_s*C_s
    
    # Equation type identification
    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_w_momentum  = (ieq == 4)
    is_temperature = (ieq == 5)
    
    # ===== 3D Strain Rate Tensor =====
    # Diagonal components
    S11 = u11  # ∂u/∂x
    S22 = u22  # ∂v/∂y
    S33 = u33  # ∂w/∂z
    
    # Off-diagonal components (symmetrized)
    S12 = 0.5 * (u12 + u21)  # 0.5*(∂u/∂y + ∂v/∂x)
    S13 = 0.5 * (u13 + u31)  # 0.5*(∂u/∂z + ∂w/∂x)
    S23 = 0.5 * (u23 + u32)  # 0.5*(∂v/∂z + ∂w/∂y)
    
    # Strain rate magnitude squared (for Richardson number)
    # S² = 2*S_ij*S_ij
    S_ij_S_ij = S11*S11 + S22*S22 + S33*S33 + 2.0*(S12*S12 + S13*S13 + S23*S23)
    Sij2      = 2.0 * S_ij_S_ij  # S² = 2*S_ij*S_ij
    Sij       = sqrt(Sij2)         # |S|
    
    # ===== Richardson Number Correction =====
    # Applied to all equations (momentum, temperature, tracers) via shared f_Ri
    f_Ri = 1.0  # Default: no correction
    
    if ltheta_eqn && lrichardson
        
        # Buoyancy frequency squared: N² = (g/θ) * dθ/dz
        # Positive N² indicates stable stratification
        # Note: dθdz should be the actual vertical derivative (not just computational)
        N2 = abs(θ_ref) > 1.0f-12 ? (g / θ_ref) * dθdz : 0.0
        
        # Richardson number: Ri = N²/S²
        # Ri > 0: stable stratification (suppresses turbulence)
        # Ri < 0: unstable stratification (enhances turbulence)
        # Ri >= Pr_t: turbulence completely suppressed
        Ri = (Sij2 > 1.0f-12) ? N2 / Sij2 : 0.0
        
        # Stability function for Richardson correction
        # Various formulations exist in literature
        f_Ri = sgs_stability_function(Ri, Pr_t)
    elseif lrichardson && !ltheta_eqn
        # ===== Moist Richardson Number Logic =====
        # Note: In this mode, the caller has pre-calculated:
        # θ_ref  => T_abs (Absolute Temperature in Kelvin)
        # dθdz   => dhl_eff_dz = [1/(cp*(1+γ)) * dhl/dz] - [T_abs * dqn/dz]
        # 
        # This effective gradient accounts for:
        # 1. Latent heat release via the (1+γ) moist adjustment factor.
        # 2. Hydrometeor loading (weight of liquid/ice) via the dqndz term.

        # Buoyancy frequency squared using the moist-effective gradient: 
        # N²m = (g / T_abs) * dhl_eff_dz
        # Units: [m/s²] / [K] * [K/m] = [s⁻²]
        N2 = abs(θ_ref) > 1.0f-12 ? (g / θ_ref) * dθdz : 0.0
        
        # Richardson number: Ratio of buoyancy resistance to shear production
        # Ri = N²m / S²
        Ri = (Sij2 > 1.0f-12) ? N2 / Sij2 : 0.0
        
        # Stability function for Richardson correction (Smagorinsky scaling)
        f_Ri = sgs_stability_function(Ri, Pr_t)
    end
    
    # Turbulent viscosity with Richardson correction
    # μ_turb = ρ * (C_s * Δ)² * |S| * f(Ri)
    μ_turb = ρ * C_s2 * Δ2 * Sij * f_Ri
    
    # ===== Return appropriate coefficient based on equation type =====
    if is_u_momentum || is_v_momentum || is_w_momentum
        # Momentum equations use effective viscosity
        return (μ_mol + μ_turb) * visc_coeffieq[ieq]
        
    elseif is_temperature
        # Temperature equation uses effective thermal diffusivity
        # DYNAMIC, not kinematic: the prognostic variable is ρθ (ρhl, ρqx),
        # so the diffusive flux assembled by _expansion_visc! as κ_eff·∇θ must
        # carry the ρ of ρ·ν_t/Pr_t·∇θ. Dividing μ_turb by ρ here cancelled it
        # and left every scalar flux short by a factor ρ (≈14% at the surface,
        # and inconsistent with the momentum branch above, which is dynamic).
        κ_turb = μ_turb / Pr_t
        if ltheta_eqn
            # Potential temperature equation
            return κ_turb * visc_coeffieq[ieq]
        else
            # Internal energy or enthalpy equation
            return (ρ*κ_mol + κ_turb) * visc_coeffieq[ieq]
        end
        
    else
        # Other scalar equations (species, TKE, etc.)
        κ_turb_scalar = μ_turb / Sc_t   # dynamic, see the θ branch above
        return (ρ*κ_mol + κ_turb_scalar) * visc_coeffieq[ieq]
    end
end

#----------------------------------------------------------------------
# VREMAN
#----------------------------------------------------------------------
@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               ::VREM, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)

    
    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_temperature = (ieq == 4)
    
    #
    # Neutral/unstable: Pr_t ≈ 0.7 - 0.85
    # Stable:           Pr_t ≈ 1.0 - 2.0 (usually handled with Richardson corrections)
    # Very unstable:    Pr_t ≈ 1/3
    #
    Pr_t       = PhysConst.Pr_t   # Turbulent Prandtl number
    Sc_t       = PhysConst.Sc_t   # Turbulent Schmidt number for other scalars
    μ_mol      = PhysConst.μ_mol  # Molecular viscosity [Pa·s]
    κ_mol      = PhysConst.κ_mol  # Molecular thermal diffusivity [m²/s]
    C_s        = PhysConst.C_s    # Smagorinsky constant
    C_s2       = C_s*C_s
    # EOS-consistent cp = γ·R/(γ-1); see 2D-SMAG comment for rationale.
    cp         = PhysConst.γ * PhysConst.Rair / PhysConst.γm1
    C_vrem     = 2.5 * C_s2  # Vreman coefficient
    eps_vreman = eps(1.0)    # Safety epsilon

    # Vreman β tensor
    β11 = Δ2 * (u11*u11 + u12*u12)
    β12 = Δ2 * (u11*u21 + u12*u22)
    β22 = Δ2 * (u21*u21 + u22*u22)

    B_β = β11*β22 - β12*β12
    
    # Frobenius norm squared of velocity gradient
    u_ij_u_ij = u11*u11 + u12*u12 + u21*u21 + u22*u22

    
    # Vreman eddy viscosity with safety checks
    if u_ij_u_ij > eps_vreman && B_β > 0.0
        μ_turb = ρ * C_vrem * sqrt(B_β / u_ij_u_ij)
    else
        μ_turb = 0.0
    end
    
    if is_u_momentum || is_v_momentum
        return (μ_mol + μ_turb) * visc_coeffieq[ieq] # effective viscosity

    elseif  is_temperature # Assuming potential temperature equation is at index 4

        # DYNAMIC, not kinematic: the prognostic variable is ρθ (ρhl, ρqx),
        # so the diffusive flux assembled by _expansion_visc! as κ_eff·∇θ must
        # carry the ρ of ρ·ν_t/Pr_t·∇θ. Dividing μ_turb by ρ here cancelled it
        # and left every scalar flux short by a factor ρ (≈14% at the surface,
        # and inconsistent with the momentum branch above, which is dynamic).
        κ_turb = μ_turb / Pr_t

        if ltheta_eqn
            return κ_turb * visc_coeffieq[ieq]
        else
            # Total-energy / enthalpy form: thermal conductivity k_eff = cp * μ_eff / Pr_t
            return cp * (μ_mol + μ_turb) / Pr_t * visc_coeffieq[ieq]
        end

    else
        κ_turb_scalar = μ_turb / Sc_t   # dynamic, see the θ branch above
        return (ρ*κ_mol + κ_turb_scalar) * visc_coeffieq[ieq]
    end

end



#=============================================================================
 NOT CALLED. NOTHING IN THE TREE REACHES THIS METHOD.

 The 3D viscous path goes through the CACHE form instead. _expansion_visc!
 (rhs.jl, NSD_3D, ContGal) calls compute_sgs_cache! ONCE per element and then,
 inside the equation loop, the seven-argument reader

     SGS_diffusion(visc_coeffieq, ieq, rho, ip, sgs, ltheta_eqn, SD)

 which is defined far below in this file and just looks up sgs.mu_turb[ip].
 The strain rate, the buoyancy correction and the FILTER WIDTH Delta^2 all
 live in compute_sgs_cache! now -- so an @info added here never prints, and a
 change made here has no effect on any 3D run.

 The 2D long form directly above IS live: the NSD_2D _expansion_visc! still
 passes the velocity gradients and Delta2 explicitly.

 AND IT HAS DRIFTED, which is the reason for a banner rather than a deletion.
 This copy has no near-wall length limit -- no lwall_damping, no karman, no
 l = min(C_s*Delta, kappa*z) -- while compute_sgs_cache! does. Routing 3D back
 through here would silently drop the wall damping and inflate nu_t in the
 first element above the surface, which is exactly where an LES with a wall
 model can least afford it.

 To instrument the filter width, put the @info in compute_sgs_cache! (the
 SGS_VREM method), whose Delta2 argument is the square of
 mesh.Delta_elem_filter[iel]/nop. Or read it off the mesh driver's
 "LES filter width" line, which prints the global range at startup and needs
 no code change at all.
=============================================================================#
@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u12, u13,
                               u21, u22, u23,
                               u31, u32, u33,
                               θ_ref, dθdz,
                               PhysConst, Δ2,
                               ::VREM, ::NSD_3D;
                               ltheta_eqn=true,
                               lrichardson=false)

    # NOTE: this row-wise parameter list (u11, u12, u13, u21, …) does
    # NOT match the diagonals-then-off-diagonals order that the call
    # sites in src/kernel/operators/rhs.jl pass — which is what the
    # SMAG 3D signature above expects. So `u12` here actually receives
    # `dvdy`, `u13` receives `dwdz`, etc.
    #
    # Because the user's `e95cb259` reference (last commit where
    # CompEuler/3d worked) had exactly this mismatch and was treated
    # as the correct numerical baseline, we keep the parameter order
    # as-is. The Vreman β below is consequently *not* the textbook
    # formula but the de-facto formula this code has been calibrated
    # against. If the textbook β is what you want, reorder the
    # parameter list to `u11, u22, u33, u12, u21, u13, u31, u23, u32`
    # (matching SMAG) — the body uses u_ij as ∂u_i/∂x_j and will then
    # compute the standard β_ij = Σ_m Δ² u_im u_jm.

    is_u_momentum  = (ieq == 2)
    is_v_momentum  = (ieq == 3)
    is_w_momentum  = (ieq == 4)
    is_temperature = (ieq == 5)

    Pr_t       = PhysConst.Pr_t   # Turbulent Prandtl number
    Sc_t       = PhysConst.Sc_t   # Turbulent Schmidt number for other scalars
    μ_mol      = PhysConst.μ_mol  # Molecular viscosity [Pa·s]
    κ_mol      = PhysConst.κ_mol  # Molecular thermal diffusivity [m²/s]
    g          = PhysConst.g         # Gravitational acceleration (m/s²)
    C_s        = PhysConst.C_s    # Smagorinsky constant
    C_s2       = C_s*C_s
    cp         = PhysConst.cp
    C_vrem     = 2.5 * C_s2  # Vreman coefficient
    eps_vreman = eps(1.0)    # Safety epsilon
    
    # Vreman β tensor (3D)
    # β_ij = Δ_m^2 * u_im * u_jm (sum over m=1,2,3)
    β11 = Δ2 * (u11*u11 + u12*u12 + u13*u13)
    β12 = Δ2 * (u11*u21 + u12*u22 + u13*u23)
    β13 = Δ2 * (u11*u31 + u12*u32 + u13*u33)
    β22 = Δ2 * (u21*u21 + u22*u22 + u23*u23)
    β23 = Δ2 * (u21*u31 + u22*u32 + u23*u33)
    β33 = Δ2 * (u31*u31 + u32*u32 + u33*u33)
    
    # B_β for 3D
    B_β = β11*β22 + β11*β33 + β22*β33 - (β12*β12 + β13*β13 + β23*β23)
    
    # Frobenius norm squared of 3x3 velocity gradient tensor
    u_ij_u_ij =
        u11*u11 + u12*u12 + u13*u13 +
        u21*u21 + u22*u22 + u23*u23 +
        u31*u31 + u32*u32 + u33*u33

    
    f_Ri = 1.0
    if ltheta_eqn && lrichardson
        
        # Strain rate tensor (symmetric part of velocity gradient)
        S11 = u11
        S22 = u22
        S33 = u33
        S12 = 0.5 * (u12 + u21)
        S13 = 0.5 * (u13 + u31)
        S23 = 0.5 * (u23 + u32)
        
        # Strain rate magnitude
	# |S| = sqrt(2 * S_ij * S_ij)
        S_ij_S_ij  = S11^2 + S22^2 + S33^2 + 2.0*(S12^2 + S13^2 + S23^2)
        Sij2        = 2.0 * S_ij_S_ij

        # Buoyancy frequency squared: N² = (g/θ) * dθ/dz
        # Note: assuming z is vertical (modify if different coordinate system)
        N2 = abs(θ_ref) > 1e-12 ? (g / θ_ref) * dθdz : 0.0
        
        # Richardson number: Ri = N²/S²
        Ri = (Sij2 > 1e-12) ? N2 / Sij2 : 0.0
        
        # Stability function for Richardson correction
        # Various formulations exist; using a smooth transition
        f_Ri = sgs_stability_function(Ri, Pr_t)
    end
    
    # Vreman eddy viscosity with safety checks
    if u_ij_u_ij > eps_vreman && B_β > 0.0
        μ_turb = ρ * C_vrem * sqrt(B_β / u_ij_u_ij) * f_Ri
    else
        μ_turb = 0.0
    end
    
    if is_u_momentum || is_v_momentum
        return (μ_mol + μ_turb) * visc_coeffieq[ieq] # effective viscosity
    elseif  is_temperature # Assuming potential temperature equation is at index 4

        # DYNAMIC, not kinematic: the prognostic variable is ρθ (ρhl, ρqx),
        # so the diffusive flux assembled by _expansion_visc! as κ_eff·∇θ must
        # carry the ρ of ρ·ν_t/Pr_t·∇θ. Dividing μ_turb by ρ here cancelled it
        # and left every scalar flux short by a factor ρ (≈14% at the surface,
        # and inconsistent with the momentum branch above, which is dynamic).
        κ_turb = μ_turb / Pr_t

        if ltheta_eqn
            return κ_turb * visc_coeffieq[ieq]
        else
            return cp * (ρ*κ_mol + κ_turb) * visc_coeffieq[ieq]
        end

    else
        κ_turb_scalar = μ_turb / Sc_t   # dynamic, see the θ branch above
        return (ρ*κ_mol + κ_turb_scalar) * visc_coeffieq[ieq]
    end

end

#----------------------------------------------------------------------
# DYNAMIC SGS (Marras et al., 2015, JCP 301:77-101) — residual-based
# artificial viscosity, parameter free.
#
# Per-element coefficient:
#     μ_res = C1 · Δ² · max_i ‖R_i‖∞,Ω / ‖q_i − ⟨q_i⟩‖∞,Ω
#     μ_max = Cmax · Δ · max(|u| + c)
#     μ_dsgs[iel] = max(0, min(μ_res, μ_max))
# where R_i is the element-wise strong residual of conservation law i,
# ∂ₜq_i − rhs_el[K,i]/m_i^K (the stage-consistent time derivative minus the
# element's own weak RHS divided by its lumped mass entry; see
# _dsgs_nodal_residual_1d! for why the assembled RHS cannot be used), which
# makes μ_dsgs dimensionally a kinematic viscosity (m²/s) regardless of SD.
#
# Both numerators and denominators are L∞ norms over a region larger than
# one element — the whole domain by default, the rank's subdomain under
# :dsgs_norms => "domain" (see _dsgs_norm_scope below) — so the coefficient
# cannot be inlined into the (k,l) loop the way
# SMAG/VREM are — it is precomputed once per RHS call into the
# pre-allocated μ_dsgs[1:nelem] buffer. SGS_diffusion(::DSGS, ::SD)
# is the standard per-quadrature-point accessor — the caller updates
# visc_coeffieq with the current element's μ_dsgs[iel] before
# entering the (k,l) loop, so this just returns it.
#----------------------------------------------------------------------

@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               inputs,
                               ::DSGS, ::NSD_1D;
                               ltheta_eqn=true,
                               lrichardson=false)

    return visc_coeffieq[ieq]

end

@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               inputs,
                               ::DSGS, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)

    return visc_coeffieq[ieq]

end

# The no-`inputs` counterpart. The generic 2D _expansion_visc! calls
# SGS_diffusion with two different argument lists — the momentum and
# scalar branches pass (…, PhysConst, Δ2, VT, SD), only the τ·u
# viscous-work term passes `inputs` before VT — and until this method
# existed the 2D DSGS() path raised MethodError on its first call
# (ieq = 1, the "other scalars" branch at rhs.jl:2207), i.e.
# problems/CompEuler/theta_dsgs could not start at all.
#
# NOTE this makes that case *run*; it does not make it correct. Two
# other defects on the same path are untouched and deliberate to leave
# alone (see DSGS.md §6): the residual there omits M⁻¹, and the two
# momentum slots are still zeroed by a leftover diagnostic block, so
# only the ρθ equation is actually stabilized.
@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               ::DSGS, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)

    return visc_coeffieq[ieq]

end

# Same accessor for the MHD variant: compute_dsgs_viscosity!(::DSGS_MHD)
# has already packed the per-element, per-equation coefficient into
# visc_coeffieq, so the assembly loop just reads it back.
#
# TWO methods are needed because the 2D _expansion_visc! calls
# SGS_diffusion with two different argument lists: the momentum/scalar
# branches pass (…, PhysConst, Δ2, VT, SD) while the τ·u viscous-work
# term in the total-energy branch passes (…, PhysConst, Δ2, inputs, VT, SD).
# (The ::DSGS, ::NSD_2D pair above only defines the `inputs` form, so the
# Euler-θ 2D DSGS path MethodErrors on the first call — it has evidently
# never been exercised. Not touched here.)
#
# :dsgs_nodal_rho (see compute_dsgs_viscosity!(::DSGS_MHD)): when set, the
# momentum and energy slots of μ_dsgs hold the KINEMATIC coefficient and the
# dynamic one is formed here with the density of the quadrature point, i.e.
# the viscous flux is ∇·(ρ μ ∇u) with the local ρ instead of ∇·(ρ̄ μ ∇u)
# with the element mean. rhs.jl sets the Ref from the inputs before each
# DynSGS assembly.
#
const dsgs_nodal_rho = Ref{Bool}(false)

# :dsgs_ref_weight (fluxEmergenceSon2025DSGS): the coefficient of slots 1-5
# is multiplied, at the quadrature point, by the weight the case's
# user_primitives! stores in the spare slot neqs+1 of uprimitive (there:
# the reference density ρ_e), and the primitives of those slots are the
# conserved perturbations divided by that weight. The operator is then
# ∇·(μ ρ_e ∇((q − q_e)/ρ_e)): zero at rest like the q − q_e form, but a
# weighted diffusion of the RELATIVE departure, which obeys a maximum
# principle across a reference jump — the q − q_e form does not (a −10%
# departure of the 25× denser chromosphere side of the solar transition
# region, diffused into the coronal side, exceeds the whole coronal
# density). Read by _expansion_visc!(…, ::ContGal, NSD_2D); rhs.jl sets it
# from the inputs before each DynSGS assembly.
const dsgs_ref_weight = Ref{Bool}(false)

# Split energy flux of a conserved-form DynSGS-MHD case with
# :dsgs_nazarov_energy (set by rhs.jl from the inputs). The case's
# user_primitives! then hands the E slot the NON-THERMAL departure
# δ(½ρ|v|² + ½|B|² + ½ψ²) (relative to ρ_e where :dsgs_ref_weight) in slot 4
# and the THERMAL one δ(p/(γ−1)) in the spare slot neqs+2, and
# _expansion_visc! diffuses the first with the ρv-slot coefficient ν — so
# that the magnetic and kinetic energy fluxes of the E equation stay those
# of the B and ρv Laplacians (measured: scaling the whole slot let ν∇B
# spread the flux sheet while its magnetic energy stayed put, the sheet
# core overheated and the emergence stalled) — and the second with the
# E-slot coefficient max(γ(γ−1)/Pr_t·ν_res, ν_floor): Dao & Nazarov's
# κ = ρν/Pr on the residual part, the full Cmin floor kept (measured: with
# the floor cut 19× too, a node-to-node temperature mode grew across the
# corona within 10 τ₀).
const dsgs_split_energy = Ref{Bool}(false)

# Energy-consistent conserved-form DynSGS-MHD (:dsgs_thermal_energy, 2D element form;
# set by rhs.jl from the inputs). The case's user_primitives! then hands the E slot the
# THERMAL departure δ(p/(γ−1)) (relative to ρ_e where :dsgs_ref_weight), diffused with
# the E-slot coefficient, and rhs.jl adds to the E slot the energy that the DynSGS terms
# of the other slots move into or out of the kinetic, magnetic and ψ energies, with the
# heat they dissipate (_dsgs_energy_consistent_2d!): the DynSGS changes p only by
# diffusing the internal energy and by heating. With E diffused as a whole the pressure
# change has the term ∇B_e : ∇δB, first order in the departure from a strong reference
# field and larger than p where β ≲ 10⁻² (problems/MHD/fluxEmergenceLeake2010, README,
# "Positivity"; the split energy flux above keeps it).
const dsgs_thermal_energy = Ref{Bool}(false)
# :dsgs_heating — what _dsgs_energy_consistent_2d! does with the heat Q that the DynSGS terms
# dissipate. A number is the fraction of Q put into the internal energy: 1 (the default)
# conserves the total energy, 0 loses what the DynSGS dissipates. "shock" (dsgs_heat_shock):
# the explicit viscosity and resistivity of the case (:mhd_dissipation, :mhd_anomalous_eta)
# heat in full, the DynSGS viscosity only where the flow is compressed, ρ μ (∇·v)₋² (no more
# than it dissipates there), and the DynSGS resistivity and ψ diffusion not at all: a scalar
# (Wilkins q_mono) shock viscosity. "viscous" (dsgs_heat_viscous): everything the DynSGS
# viscosity and the explicit ν dissipate heats, in compression and in shear, and so does the
# explicit η; the DynSGS resistivity and ψ diffusion do not. That is the heat of Lare's default
# build (LareXd 2.6–2.9, Arber et al. 2001; Makefile with Q_MONO off): its tensor shock
# viscosity σ = (ν₁ρc_f L + ν₂ρL²|s|)(ε − ⅓δ∇·v) acts in every cell, expanding ones too, and
# heats by σ:ε ≥ 0, while its remap loses the kinetic and magnetic energy it diffuses
# (`rke = .FALSE.`). problems/MHD/fluxEmergenceLeake2010 (README, "The heat of the DynSGS").
const dsgs_heat_factor  = Ref{Float64}(1.0)
const dsgs_heat_shock   = Ref{Bool}(false)
const dsgs_heat_viscous = Ref{Bool}(false)

@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               ::DSGS_MHD, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)

    return (dsgs_nodal_rho[] && 2 <= ieq <= 5) ? ρ*visc_coeffieq[ieq] : visc_coeffieq[ieq]

end

@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               inputs,
                               ::DSGS_MHD, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)

    return (dsgs_nodal_rho[] && 2 <= ieq <= 5) ? ρ*visc_coeffieq[ieq] : visc_coeffieq[ieq]

end

# Shallow water (DSGS_SW): the element's (or, in the nodal form, the node's)
# kinematic coefficient of the slot, nothing else.
@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               ::DSGS_SW, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)
    return visc_coeffieq[ieq]
end

@inline function SGS_diffusion(visc_coeffieq, ieq,
                               ρ,
                               u11, u22, u12, u21,
                               PhysConst, Δ2,
                               inputs,
                               ::DSGS_SW, ::NSD_2D;
                               ltheta_eqn=true,
                               lrichardson=false)
    return visc_coeffieq[ieq]
end

# ================================================================================
# _dsgs_norm_scope — how far the DynSGS normalising scales reach
#
# Every implementation below normalises the element residual by a mean ⟨q_i⟩
# and an L∞ spread ‖q_i − ⟨q_i⟩‖. Marras eq. (9) and Nazarov & Hoffman
# eq. (3.5) write both over the whole domain Ω. Under MPI that is a
# collective, and it is on the critical path of every rank on EVERY RHS call
# — five times per step under CarpenterKennedy2N54, times two or three
# reductions each.
#
# Default: THE WHOLE DOMAIN (`lglobal_norms = true`, :dsgs_norms => "domain"
# in mod_inputs.jl; every kernel below and every call site in rhs.jl takes
# the same flag), which is what the papers write. Costs 2-3 Allreduce of a
# few doubles per RHS call — nothing next to the RHS itself.
#
# RANK-LOCAL (:dsgs_norms => "rank") was the default until September 2026, on
# the argument that these quantities only set the SCALE the residual is
# measured against and that a partition of a connected domain resolves that
# scale as well as the whole domain does, so the solution would differ only
# at round-off. THAT ARGUMENT IS WRONG, and the case it fails on is the
# common one: a rank that holds none of the interesting flow sees only its
# own quiet background, normalizes by that, and applies a different viscosity
# to the same solution than its neighbour does. Measured on
# problems/MHD/smoothVortex (nop 6, 32² elements, ck54, Δt = 3.3333e-4,
# t = 1, absolute velocity L¹):
#
#     1-2 ranks     3.935e-07
#     4, 8 ranks    7.155e-06     identical to each other, 18x worse
#
# — an error floor that no mesh refinement goes below, and on a 2D field the
# partition drawn into the coefficient as banding at the rank boundaries
# (orszagTangBormanis2024, 120² elements over 128 ranks). It saturates
# because the outcome is bimodal: ranks holding the structure normalize by
# the structure, ranks holding nothing normalize by their floor, and more
# ranks only changes how many of each there are.
#
# So "rank" is now opt-in, for cases whose subdomains are known to be
# statistically alike and where the reductions have been measured to matter.
# "element" (DSGS_MHD only) normalizes per element instead:
# params.dsgs_local_norms, for strongly stratified atmospheres.
#
# The communicator is Jexpresso's own get_mpi_comm(), NOT MPI.COMM_WORLD:
# under MPMD coupling COMM_WORLD also carries Alya's ranks, which never call
# into DynSGS, so a collective on it deadlocks every Jexpresso rank.
# ================================================================================

# ---------------- 1D --------------------------------------------------
#
# Conservation form q = (ρ, ρu, ρE) on a 1D LGL mesh. The signature is
# a hand-typed function barrier (concrete arrays, no params.* lookups)
# so Julia can specialize and the inner loop is allocation-free.
#
# Normalizing scale of one equation's residual (Dao & Nazarov 2022, eq. 4.8:
# the residual is divided by the spread ‖q_i − ⟨q_i⟩‖∞ of that variable).
#
# THE FLOOR IS THE VARIABLE'S OWN PHYSICAL SCALE, not a thousandth of it.
# Some variable is always nearly uniform — ρ in an isentropic vortex (ρ ≡ 1),
# Bx in a 1D shock tube (constant by construction), a tracer nobody has
# released — and its spread is then tiny while its residual is ordinary
# numerical error. Dividing by 1e-3·scale AMPLIFIED that error by up to 1000
# and the max over the equations was taken over the one variable with nothing
# to say. Measured on the smooth vortex, on the clean (viscosity-free)
# solution: the ρ ratio came out 40-60x every other equation's at every
# resolution, on its own enough to hold ν at the cap C_max·Δ·λ — an O(h)
# viscosity, identical for every polynomial order, which is what flattened
# that case to first order and what made the Brio-Wu orders indistinguishable.
#
# Flooring at the scale itself leaves the equation in the max (its residual
# still counts, now measured against something physical) and costs nothing
# where the variable genuinely varies, since the spread then wins: no shock
# case measurably changed. Dropping such an equation from the max altogether
# was tried first and is WRONG — the deviation of a should-be-constant
# variable is a real oscillation detector, and without it Brio-Wu at nop 7
# lost the dissipation that keeps it stable (measured: it aborts). The
# thousandth is still available as :dsgs_rel => 1.0e-3.
# How far below its own physical scale a variable's spread may fall before
# the scale, and not the spread, normalizes that equation's residual.
# `rel` inside the kernels is the OLD value, 1e-3; this multiplies it, so
# 1000 (the default, :dsgs_rel => 1.0) makes the floor the physical scale
# itself and 1 restores the pre-fix behaviour. Set from :dsgs_rel once per
# RHS call in _dsgs_residual_rhs! (rhs.jl).
const _DSGS_RELMUL = Ref(1000.0)

@inline _dsgs_denom(spread::TT, fl::TT) where {TT<:AbstractFloat} =
    max(spread, TT(_DSGS_RELMUL[])*fl)

# :dsgs_cutoff — a smoothness cutoff on the NORMALIZED residual.
#
# On a smooth, resolved solution the sensor does not read zero: the residual
# is formed element-locally, and where the flow is flat the element's own weak
# RHS is dominated by the inter-element jump of a grid-scale residue that the
# assembly cancels (measured on the smooth vortex: far from the vortex the
# element term is 18x the assembled rate, and both halve when dt halves — so
# nu inherits a floor proportional to dt). That floor is what caps a
# high-order accuracy study at 2nd order once the spatial error drops under
# it, while the plain Galerkin solution keeps design order.
#
# The cutoff removes it by SUBTRACTION rather than by a switch:
#
#     ratio -> max(0, ratio - cutoff)
#
# so nu is exactly zero below the cutoff, continuous across it (a hard on/off
# on nu would flip element by element from step to step), and asymptotically
# unchanged above it — at a shock the normalized ratio is O(10^2) and a cutoff
# of 10^-3 changes it in the sixth digit. Measured ratios on the smooth vortex
# at P6/32^2: 1.6e-6 in the far field, 1.9e-5 in the vortex core.
#
# 0 (the default) leaves the coefficient exactly as it was.
@inline _dsgs_cut(ratio::TT, cut::TT) where {TT<:AbstractFloat} =
    cut > zero(TT) ? max(ratio - cut, zero(TT)) : ratio

# RUNNING MAXIMA OVER A RUN, for reporting what the model did: the normalized
# residual r BEFORE the cutoff (the ratio above) and the kinematic coefficient
# μ that the element (or node) then gets, the μ_e of the paper's Eqs. (14)-(17).
# The DSGS_MHD kernels update them where they set μ, so with :dsgs_freeze_stage
# they see the one coefficient of each step. time_loop! zeroes them before the
# solve (not the warm-up step), and dsgs_run_stats(comm) returns them reduced
# over the ranks: [max r, max μ]. Collective.
const _DSGS_RUN_STATS = zeros(Float64, 2)
@inline function _dsgs_record!(ratio, μ)
    @inbounds _DSGS_RUN_STATS[1] = max(_DSGS_RUN_STATS[1], Float64(ratio))
    @inbounds _DSGS_RUN_STATS[2] = max(_DSGS_RUN_STATS[2], Float64(μ))
    return nothing
end
dsgs_run_stats_reset!() = (fill!(_DSGS_RUN_STATS, 0.0); nothing)

# :dsgs_stab_cap — the first time a rank holds a coefficient at the stability cap it says so
# (the cap changes nothing until then), and again each time the excess passes a new power of two.
const _DSGS_STAB_SEEN = Ref{Float64}(0.0)
function _dsgs_stab_report(μ, μ_stab, μ_max)
    x = Float64(μ)/Float64(μ_stab)
    if x > 2.0*max(_DSGS_STAB_SEEN[], 0.5)
        _DSGS_STAB_SEEN[] = x
        println(" # DynSGS coefficient held at the stability cap on rank ", MPI.Comm_rank(MPI.COMM_WORLD),
                ": ", round(Float64(μ_stab), sigdigits = 4), " instead of ", round(Float64(μ), sigdigits = 4),
                " (first-order cap there ", round(Float64(μ_max), sigdigits = 4), "; :dsgs_stab_cap)")
        flush(stdout)
    end
    return nothing
end
dsgs_run_stats(comm) = MPI.Allreduce(copy(_DSGS_RUN_STATS), MPI.MAX, comm)

# :dsgs_freeze_stage — the coefficient is computed ONCE PER TIME STEP, at the
# stage that sits on tⁿ, and held for the rest of the step.
#
# Why it matters for accuracy. ν = C_1 h² R̃, and R̃ is measured with a
# three-point time difference across the RK stages (rhs.jl, _dsgs_stencil).
# Those weights are second-order in the values they are GIVEN, but at an
# intermediate stage one of those values is an RK internal stage, whose own
# error is O(Δt) — explicit RK schemes have low stage order. So R̃ never
# falls below O(Δt), no matter how smooth and how well resolved the solution
# is, and ν stalls at C_1 h²·O(Δt): on a smooth problem the RV solution then
# departs from the Galerkin one by O(h²), which caps the measured order at 2
# as soon as the spatial error drops under it (measured: P6 and P7 of the
# smooth vortex bend to p = 2.4 and 2.1 exactly there).
#
# Computed at tⁿ instead, from step-level states only, R̃ is the BDF2
# truncation error O(Δt²) and the floor drops by a factor Δt.
#
# Set from rhs.jl once per RHS call; when it is true the kernels below return
# at once and leave μ_dsgs as the step's stage-zero value.
const _DSGS_FROZEN = Ref(false)
# :dsgs_stages (rhs.jl, _visc_lag): true at a listed stage after the first of the step, where the
# operators are applied again with the coefficient of the step. _DSGS_FROZEN is then true as well;
# this one tells the 2D DSGS_MHD assembly not to evaluate the sensor it would not use.
const _DSGS_HELD   = Ref(false)

function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS, ::NSD_1D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 qe::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δx::AbstractVector{TT},
                                 nelem::Int, ngl::Int;
                                 C1::TT=TT(1.0), Cmax::TT=TT(0.5), Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT),
                                 lglobal_norms::Bool=false) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    # 1D CompEuler in total-energy form q = (ρ, ρu, ρE). Marras's
    # unified formula gives ONE residual-based coefficient per element;
    # for visualisation parity with the 2D version we replicate it into
    # every column of μ_dsgs[iel, :] so the caller / VTU sees per-
    # equation slots even when they are identical. The user-supplied
    # inputs[:μ] vector enters as a per-equation multiplicative
    # factor so the user can scale the DSGS contribution down (or off)
    # equation by equation.

    invnp = one(TT)/(nelem*ngl)
    γ     = TT(1.4)
    eps   = Base.eps(TT)
    neqs  = size(μ_dsgs, 2)

    # qe is accepted for forward compatibility with the 2D signature
    # but the 1D test cases (case1, sod1d) have qe ≈ 0 so subtracting
    # it would not change the denominators meaningfully.

    # --- Pass 1: averages of q (see _dsgs_norm_scope) -------------------
    ρ_avg  = zero(TT); ρu_avg = zero(TT); ρE_avg = zero(TT)
    @inbounds for ie = 1:nelem
        for i = 1:ngl
            ip = connijk[ie,i,1,1]
            ρ_avg  += q[ip,1]
            ρu_avg += q[ip,2]
            ρE_avg += q[ip,3]
        end
    end
    if lglobal_norms
        sums = TT[ρ_avg, ρu_avg, ρE_avg, TT(nelem*ngl)]
        MPI.Allreduce!(sums, MPI.SUM, get_mpi_comm())
        invnp_g = one(TT)/max(sums[4], one(TT))
        ρ_avg = sums[1]*invnp_g; ρu_avg = sums[2]*invnp_g; ρE_avg = sums[3]*invnp_g
    else
        ρ_avg  *= invnp
        ρu_avg *= invnp
        ρE_avg *= invnp
    end

    # --- Pass 2: L∞ norms of |q - ⟨q⟩| ---------------------------------
    denom1 = zero(TT); denom2 = zero(TT); denom3 = zero(TT)
    @inbounds for ie = 1:nelem
        for i = 1:ngl
            ip = connijk[ie,i,1,1]
            denom1 = max(denom1, abs(q[ip,1] - ρ_avg))
            denom2 = max(denom2, abs(q[ip,2] - ρu_avg))
            denom3 = max(denom3, abs(q[ip,3] - ρE_avg))
        end
    end
    if lglobal_norms
        norms = TT[denom1, denom2, denom3]
        MPI.Allreduce!(norms, MPI.MAX, get_mpi_comm())
        denom1 = norms[1]; denom2 = norms[2]; denom3 = norms[3]
    end
    denom1 += eps; denom2 += eps; denom3 += eps

    # --- Pass 3: per-element loop --------------------------------------
    @inbounds for ie = 1:nelem
        Δ = Δx[ie]/ngl

        n1   = zero(TT); n2 = zero(TT); n3 = zero(TT)
        uTmx = zero(TT)
        @simd for i = 1:ngl
            ip = connijk[ie,i,1,1]
            imK = one(TT)/(ω[i]*Je[ie,i])   # element lumped mass at the node

            R1 = abs((wt[1]*q[ip,1] + wt[2]*q1[ip,1] + wt[3]*q2[ip,1]) - imK*rhs_el[ie,i,1])
            R2 = abs((wt[1]*q[ip,2] + wt[2]*q1[ip,2] + wt[3]*q2[ip,2]) - imK*rhs_el[ie,i,2])
            R3 = abs((wt[1]*q[ip,3] + wt[2]*q1[ip,3] + wt[3]*q2[ip,3]) - imK*rhs_el[ie,i,3])
            n1 = max(n1, R1); n2 = max(n2, R2); n3 = max(n3, R3)

            ρl = q[ip,1]
            ul = q[ip,2]/ρl
            el = q[ip,3]/ρl
            # Specific internal energy, then the sound speed. For a perfect
            # gas p = (γ-1)ρ·e_int, so a² = γp/ρ = γ(γ-1)·e_int. The (γ-1)
            # was previously missing, which inflated the wave-speed cap by
            # 1/sqrt(γ-1) ≈ 1.58 at γ = 1.4 and let μ_res govern more often
            # than the Marras bound intends.
            eint = max(el - TT(0.5)*ul*ul, zero(TT))
            uTmx = max(uTmx, abs(ul) + sqrt(γ*(γ - one(TT))*eint))
        end

        μ_res = C1*Δ*Δ*_dsgs_cut(max(n1/denom1, n2/denom2, n3/denom3), cutoff)
        μ_max = Cmax*Δ*uTmx
        μ_fl  = Cmin > zero(TT) ? Cmin*Δ*uTmx : zero(TT)   # background floor, as ::DSGS_MHD
        μ     = max(μ_fl, min(μ_max, μ_res))

        # Same coefficient on every equation (1D E-form, Marras eq. 10),
        # scaled per equation by the user-supplied inputs[:μ] vector.
        for ieq = 1:neqs
            μ_dsgs[ie, ieq] = visc_coeff[ieq] * μ
        end
    end

    return nothing
end

# ---------------- 2D --------------------------------------------------
#
# Conservation form q = (ρ, ρu, ρv, ρθ) for the Euler-θ system. Δ is
# min(Δx, Δy)/(N+1) (Marras et al. eq. 8), and c is built from the
# perfect-gas-law for θ:  p = C0·(ρθ)^γ ⇒ c² = γp/ρ. Same
# function-barrier discipline as the 1D variant — no params accesses,
# no struct constructions, no allocations.
#
# `ltheta` selects which system slot 4 belongs to, and is passed down
# from inputs[:energy_equation] by the rhs.jl call site:
#
#   ltheta = true  (default, :energy_equation => "theta")
#       q = (ρ, ρu, ρv, ρθ), the Marras et al. (2015) Euler-θ form
#       implemented in the body below.
#
#   ltheta = false (:energy_equation => "energy")
#       q = (ρ, ρu, ρv, ρE), the total-energy form of Nazarov &
#       Hoffman, Int. J. Numer. Meth. Fluids 71 (2013) 339-357,
#       eq. (3.4)-(3.7) — see _dsgs_2d_energy! below. This is the
#       variant to use for shock capturing: across a shock ρθ is not
#       conserved, so the θ system cannot carry the right shock speed
#       in the first place.
#
function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS, ::NSD_2D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 qe::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δelem::AbstractVector{TT},
                                 PhysConst::PhysicalConst{TT},
                                 Pr::TT,
                                 nelem::Int, ngl::Int;
                                 C1::TT=TT(1.0), Cmax::TT=TT(0.5), Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT),
                                 ltheta::Bool=true,
                                 lglobal_norms::Bool=false) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    if !ltheta
        _dsgs_2d_energy!(μ_dsgs, q, q1, q2, rhs_el, ω, Je, visc_coeff,
                         wt, connijk, Δelem, PhysConst, Pr, nelem, ngl,
                         lglobal_norms; C1 = C1, Cmax = Cmax, Cmin = Cmin, cutoff = cutoff)
        return nothing
    end

    # Marras et al. (JCP 2015) eq. (8-10). The residual is the
    # ELEMENT-WISE strong residual, ∂ₜq_i − rhs_el[K,i]/m_i^K (see
    # _dsgs_nodal_residual_1d!): the earlier lineage found that the
    # assembled M⁻¹·RHS "shrinks the residual by ~10³ and turns DSGS off"
    # — because with a lumped mass matrix it is the time-integration
    # error, not a residual — and used the un-divided weak RHS instead;
    # the element residual has the units and the meaning both lacked.
    #
    #     μ_res|e = C1 · Δ² · max_i ‖R_i‖∞,e / ‖q_i − ⟨q_i⟩‖∞,Ω
    #     μ_max|e = Cmax · Δ · (|u| + c)_∞,e
    #     μ|e     = max(0, min(μ_max, μ_res))
    #
    # Per-equation split (Marras eq. 10), with the user-supplied
    # inputs[:μ] multiplier on each slot:
    #     μ_dsgs[iel, 1] = 0                              (no mass diffusion)
    #     μ_dsgs[iel, 2] = visc_coeff[2] · μ              (ρu)
    #     μ_dsgs[iel, 3] = visc_coeff[3] · μ              (ρv)
    #     μ_dsgs[iel, 4] = visc_coeff[4] · Pr/(γ-1) · μ   (ρθ)
    #
    # qe stays in the function-barrier signature so the rhs.jl
    # call site doesn't have to change, but they are unused here.

    neqs  = size(μ_dsgs, 2)
    invnp = one(TT)/(nelem*ngl*ngl)
    γ     = PhysConst.γ
    C0    = PhysConst.C0
    γm1   = γ - one(TT)
    eps   = TT(1.0e-16)

    # --- Pass 1: averages of (ρ, ρu, ρv, ρθ) — see _dsgs_norm_scope -----
    ρ_avg  = zero(TT); ρu_avg = zero(TT)
    ρv_avg = zero(TT); ρθ_avg = zero(TT)
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                ρ_avg  += q[ip,1]
                ρu_avg += q[ip,2]
                ρv_avg += q[ip,3]
                ρθ_avg += q[ip,4]
            end
        end
    end
    if lglobal_norms
        sums = TT[ρ_avg, ρu_avg, ρv_avg, ρθ_avg, TT(nelem*ngl*ngl)]
        MPI.Allreduce!(sums, MPI.SUM, get_mpi_comm())
        invnp_g = one(TT)/max(sums[5], one(TT))
        ρ_avg  = sums[1]*invnp_g; ρu_avg = sums[2]*invnp_g
        ρv_avg = sums[3]*invnp_g; ρθ_avg = sums[4]*invnp_g
    else
        ρ_avg  *= invnp; ρu_avg *= invnp
        ρv_avg *= invnp; ρθ_avg *= invnp
    end

    # --- Pass 2: L∞ norms of |q - ⟨q⟩| ---------------------------------
    denom1 = zero(TT); denom2 = zero(TT)
    denom3 = zero(TT); denom4 = zero(TT)
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                denom1 = max(denom1, abs(q[ip,1] - ρ_avg))
                denom2 = max(denom2, abs(q[ip,2] - ρu_avg))
                denom3 = max(denom3, abs(q[ip,3] - ρv_avg))
                denom4 = max(denom4, abs(q[ip,4] - ρθ_avg))
            end
        end
    end
    if lglobal_norms
        norms = TT[denom1, denom2, denom3, denom4]
        MPI.Allreduce!(norms, MPI.MAX, get_mpi_comm())
        denom1 = norms[1]; denom2 = norms[2]
        denom3 = norms[3]; denom4 = norms[4]
    end
    # Machine-zero floor on every denominator (Marras eq. 9 prescribes
    # ‖q − ⟨q⟩‖∞,Ω in the denominator; we add eps to guarantee a finite
    # ratio even before any spatial variation has developed).
    denom1 += eps; denom2 += eps
    denom3 += eps; denom4 += eps

    # The momentum slots need a slightly larger physical-scale floor:
    # at t = 0 the fluid is at rest globally, so ‖ρu − ⟨ρu⟩‖∞,Ω and
    # ‖ρv − ⟨ρv⟩‖∞,Ω literally start at zero. With only machine eps to
    # absorb that, the R/denom ratio runs away and caps μ at the
    # wave-speed bound Cmax·Δ·(|u|+c) before any flow has developed,
    # which on this case is enough to push ρθ past zero in the very
    # first RK substage. The floor is a tiny fraction (1e-3) of the
    # natural momentum scale ρ_avg·c_avg — large enough to keep the
    # cold-start ratio bounded, small enough to vanish once actual
    # momentum perturbations have grown above it.
    θ_avg  = ρθ_avg/max(abs(ρ_avg), eps)
    p_avg  = C0*(max(ρ_avg*θ_avg, zero(TT)))^γ
    c_avg  = sqrt(max(γ*p_avg/max(abs(ρ_avg), eps), zero(TT)))
    mom_floor = TT(1.0e-3) * abs(ρ_avg) * c_avg
    denom2 = max(denom2, mom_floor)
    denom3 = max(denom3, mom_floor)

    # --- Pass 3: per-element residual L∞, μ_max bound, μ_dsgs[ie] ------
    DSGS_MONITOR[] && fill!(DSGS_DBG, 0.0)
    @inbounds for ie = 1:nelem
        # Marras's element size: min(Δx, Δy)/(N+1). Δelem[ie] is the
        # min corner-to-corner distance in the element; ngl = N+1.
        Δ = Δelem[ie]/ngl

        n1   = zero(TT); n2 = zero(TT)
        n3   = zero(TT); n4 = zero(TT)
        uTmx = zero(TT)
        ρ_el = zero(TT)

        for j = 1:ngl
            @simd for i = 1:ngl
                ip = connijk[ie,i,j,1]
                imK = one(TT)/(ω[i]*ω[j]*Je[ie,i,j])   # element lumped mass at the node

                # Strong-form residual. rhs[] here is the DSS-assembled
                # WEAK-form RHS (rhs! divides by the mass matrix later), so
                # it must be multiplied by M⁻¹ for the difference to be
                # dimensionally meaningful: ∂q/∂t has units q/time, the raw
                # weak RHS has units (mass matrix)·q/time. The 1D path has
                # always done this; the 2D path did not.
                R1 = abs((wt[1]*q[ip,1] + wt[2]*q1[ip,1] + wt[3]*q2[ip,1]) - imK*rhs_el[ie,i,j,1])
                R2 = abs((wt[1]*q[ip,2] + wt[2]*q1[ip,2] + wt[3]*q2[ip,2]) - imK*rhs_el[ie,i,j,2])
                R3 = abs((wt[1]*q[ip,3] + wt[2]*q1[ip,3] + wt[3]*q2[ip,3]) - imK*rhs_el[ie,i,j,3])
                R4 = abs((wt[1]*q[ip,4] + wt[2]*q1[ip,4] + wt[3]*q2[ip,4]) - imK*rhs_el[ie,i,j,4])
                n1 = max(n1, R1); n2 = max(n2, R2)
                n3 = max(n3, R3); n4 = max(n4, R4)
                if DSGS_MONITOR[]
                    _dsgs_dbg!(R1/denom1, ip, 1, R1); _dsgs_dbg!(R2/denom2, ip, 2, R2)
                    _dsgs_dbg!(R3/denom3, ip, 3, R3); _dsgs_dbg!(R4/denom4, ip, 4, R4)
                end

                ρl = q[ip,1]
                ul = q[ip,2]/ρl
                vl = q[ip,3]/ρl
                θl = q[ip,4]/ρl
                # Equation of state p = C0·(ρθ)^γ  ⇒  c² = γp/ρ
                pl  = C0 * (ρl*θl)^γ
                c_l = sqrt(max(γ*pl/ρl, zero(TT)))
                uTmx = max(uTmx, sqrt(ul*ul + vl*vl) + c_l)
                ρ_el += ρl
            end
        end
        ρ_el /= TT(ngl*ngl)

        μ_res = C1*Δ*Δ*_dsgs_cut(max(n1/denom1, n2/denom2, n3/denom3, n4/denom4), cutoff)
        μ_max = Cmax*Δ*uTmx
        μ_fl  = Cmin > zero(TT) ? Cmin*Δ*uTmx : zero(TT)   # background floor, as ::DSGS_MHD
        μ     = max(μ_fl, min(μ_max, μ_res))   # kinematic, m²/s

        # μ above is KINEMATIC. _expansion_visc! applies visc_coeff·∇²(prim)
        # and user_primitives! hands this system (ρ, u, v, θ), so momentum
        # and θ both need the DYNAMIC coefficient ρ̄·μ.
        μ_dyn = ρ_el*μ

        # Per-equation split (Marras eq. 10), scaled by the user-supplied
        # inputs[:μ] multiplier so the case can be run with DSGS off
        # (visc_coeff = [0,…]).
        μ_dsgs[ie,1] = zero(TT)                             # ρ : no mass diffusion
        μ_dsgs[ie,2] = visc_coeff[2] * μ_dyn                # ρu (eq. 10a)
        μ_dsgs[ie,3] = visc_coeff[3] * μ_dyn                # ρv (eq. 10a)
        μ_dsgs[ie,4] = visc_coeff[4] * (Pr/γm1) * μ_dyn     # ρθ (eq. 10b)
        # Passive tracers (slots 5..neqs, e.g. CompEuler/thetaTracers): the
        # case transports them as un-weighted scalars (∂ₜq + ∇·(q u) = 0)
        # and hands the scalar itself to _expansion_visc!, so the
        # diffusivity is the KINEMATIC ν (m²/s), as the scalar branch of
        # the Smagorinsky model (μ_turb/(ρ Sc_t)). Left unfilled before
        # this, the tracers ran without any stabilization.
        for ieq = 5:neqs
            μ_dsgs[ie,ieq] = visc_coeff[ieq] * μ
        end
    end

    return nothing
end

# ---------------- 3D --------------------------------------------------
#
# Conservation form q = (ρ, ρu, ρv, ρw, ρθ) for the Euler-θ system in
# three dimensions — the same model as the 2D kernel above, node loop and
# element scale extended to the third direction. Written because
# `:visc_model => DSGS()` on a 3D case (problems/CompEuler/3d, the LES
# cases) had no kernel to dispatch to at all: params.sgs is `nothing` for
# every model but Smagorinsky and Vreman, so the 3D viscous assembly fell
# through to its constant-coefficient branch and ran the deck's :μ as a
# plain Laplacian coefficient in m²/s — a DynSGS run that was silently not
# DynSGS, and, with :μ[1] ≠ 0, a mass diffusion the model never asks for.
#
# Same structure as the 2D θ kernel:
#
#     ν_K = max(0, min(C_max Δ λ_K, C_1 Δ² R_K)),  Δ = Δ_K/(k+1)
#
# with the element residual of DSGS.md §1.2 and the slot split of Marras
# et al. eq. (10). The primitives handed to the viscous operator are
# (ρ, u, v, w, θ), so the momentum and θ slots carry the DYNAMIC ρ̄ν.
#
# The energy form (:energy_equation => "energy", q with ρE in the last
# slot) has no 3D kernel: `ltheta = false` raises rather than silently
# building a θ-form coefficient from a total-energy state.
#
function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS, ::NSD_3D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 qe::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δelem::AbstractVector{TT},
                                 PhysConst::PhysicalConst{TT},
                                 Pr::TT,
                                 nelem::Int, ngl::Int;
                                 C1::TT=TT(1.0), Cmax::TT=TT(0.5), Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT),
                                 ltheta::Bool=true,
                                 lglobal_norms::Bool=false,
                                 lpert::Bool=false,
                                 lmoist::Bool=false,
                                 coords::Union{Nothing,AbstractMatrix}=nothing,
                                 Pr_t::TT=TT(0.7), Sc_t::TT=TT(0.7),
                                 avg::Union{Nothing,AbstractVector{TT}}=nothing,
                                 den::Union{Nothing,AbstractVector{TT}}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    # PERT θ, and the moist hl form (TOTAL or PERT): _dsgs_3d_general! below.
    # The TOTAL θ form keeps the original kernel that follows, unchanged.
    if lpert || !ltheta
        ltheta || lmoist ||
            error(" compute_dsgs_viscosity!(::DSGS, ::NSD_3D): :energy_equation => \"energy\" is implemented\n" *
                  "   for the moist hl system only (:lmoist => true). Dry total energy has no 3D DSGS kernel.")
        (ltheta || coords !== nothing) ||
            error(" compute_dsgs_viscosity!(::DSGS, ::NSD_3D): the moist form needs the node coordinates (sound speed).")
        (avg !== nothing && den !== nothing && length(avg) >= size(μ_dsgs, 2) && length(den) >= size(μ_dsgs, 2)) ||
            error(" compute_dsgs_viscosity!(::DSGS, ::NSD_3D): avg/den scratch of length neqs required.")
        _dsgs_3d_general!(μ_dsgs, q, q1, q2, qe, rhs_el, ω, Je, visc_coeff, wt, connijk, Δelem,
                          PhysConst, Pr, Pr_t, Sc_t, coords, avg, den, nelem, ngl,
                          lglobal_norms, lpert, ltheta; C1 = C1, Cmax = Cmax, Cmin = Cmin, cutoff = cutoff)
        return nothing
    end

    neqs  = size(μ_dsgs, 2)
    invnp = one(TT)/(nelem*ngl*ngl*ngl)
    γ     = PhysConst.γ
    C0    = PhysConst.C0
    γm1   = γ - one(TT)
    eps   = TT(1.0e-16)

    # --- Pass 1: averages of (ρ, ρu, ρv, ρw, ρθ) — see _dsgs_norm_scope --
    ρ_avg  = zero(TT); ρu_avg = zero(TT); ρv_avg = zero(TT)
    ρw_avg = zero(TT); ρθ_avg = zero(TT)
    @inbounds for ie = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            ρ_avg  += q[ip,1]
            ρu_avg += q[ip,2]
            ρv_avg += q[ip,3]
            ρw_avg += q[ip,4]
            ρθ_avg += q[ip,5]
        end
    end
    if lglobal_norms
        sums = TT[ρ_avg, ρu_avg, ρv_avg, ρw_avg, ρθ_avg, TT(nelem*ngl*ngl*ngl)]
        MPI.Allreduce!(sums, MPI.SUM, get_mpi_comm())
        invnp_g = one(TT)/max(sums[6], one(TT))
        ρ_avg  = sums[1]*invnp_g; ρu_avg = sums[2]*invnp_g; ρv_avg = sums[3]*invnp_g
        ρw_avg = sums[4]*invnp_g; ρθ_avg = sums[5]*invnp_g
    else
        ρ_avg  *= invnp; ρu_avg *= invnp; ρv_avg *= invnp
        ρw_avg *= invnp; ρθ_avg *= invnp
    end

    # --- Pass 2: L∞ norms of |q - ⟨q⟩| ---------------------------------
    denom1 = zero(TT); denom2 = zero(TT); denom3 = zero(TT)
    denom4 = zero(TT); denom5 = zero(TT)
    @inbounds for ie = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            denom1 = max(denom1, abs(q[ip,1] - ρ_avg))
            denom2 = max(denom2, abs(q[ip,2] - ρu_avg))
            denom3 = max(denom3, abs(q[ip,3] - ρv_avg))
            denom4 = max(denom4, abs(q[ip,4] - ρw_avg))
            denom5 = max(denom5, abs(q[ip,5] - ρθ_avg))
        end
    end
    if lglobal_norms
        norms = TT[denom1, denom2, denom3, denom4, denom5]
        MPI.Allreduce!(norms, MPI.MAX, get_mpi_comm())
        denom1 = norms[1]; denom2 = norms[2]; denom3 = norms[3]
        denom4 = norms[4]; denom5 = norms[5]
    end
    denom1 += eps; denom2 += eps; denom3 += eps
    denom4 += eps; denom5 += eps

    # Momentum floor, exactly as in 2D: the atmosphere starts globally at
    # rest, so the three momentum spreads start at zero and only `eps`
    # would separate the ratio from infinity — which pins ν at the
    # wave-speed cap on the very first stage.
    θ_avg  = ρθ_avg/max(abs(ρ_avg), eps)
    p_avg  = C0*(max(ρ_avg*θ_avg, zero(TT)))^γ
    c_avg  = sqrt(max(γ*p_avg/max(abs(ρ_avg), eps), zero(TT)))
    mom_floor = TT(1.0e-3) * abs(ρ_avg) * c_avg
    denom2 = max(denom2, mom_floor)
    denom3 = max(denom3, mom_floor)
    denom4 = max(denom4, mom_floor)

    # --- Pass 3: per-element residual L∞, μ_max bound, μ_dsgs[ie] ------
    @inbounds for ie = 1:nelem
        Δ = Δelem[ie]/ngl

        n1 = zero(TT); n2 = zero(TT); n3 = zero(TT)
        n4 = zero(TT); n5 = zero(TT)
        uTmx = zero(TT)
        ρ_el = zero(TT)

        for k = 1:ngl, j = 1:ngl
            @simd for i = 1:ngl
                ip  = connijk[ie,i,j,k]
                imK = one(TT)/(ω[i]*ω[j]*ω[k]*Je[ie,i,j,k])  # element lumped mass at the node

                R1 = abs((wt[1]*q[ip,1] + wt[2]*q1[ip,1] + wt[3]*q2[ip,1]) - imK*rhs_el[ie,i,j,k,1])
                R2 = abs((wt[1]*q[ip,2] + wt[2]*q1[ip,2] + wt[3]*q2[ip,2]) - imK*rhs_el[ie,i,j,k,2])
                R3 = abs((wt[1]*q[ip,3] + wt[2]*q1[ip,3] + wt[3]*q2[ip,3]) - imK*rhs_el[ie,i,j,k,3])
                R4 = abs((wt[1]*q[ip,4] + wt[2]*q1[ip,4] + wt[3]*q2[ip,4]) - imK*rhs_el[ie,i,j,k,4])
                R5 = abs((wt[1]*q[ip,5] + wt[2]*q1[ip,5] + wt[3]*q2[ip,5]) - imK*rhs_el[ie,i,j,k,5])
                n1 = max(n1, R1); n2 = max(n2, R2); n3 = max(n3, R3)
                n4 = max(n4, R4); n5 = max(n5, R5)

                ρl = q[ip,1]
                ul = q[ip,2]/ρl
                vl = q[ip,3]/ρl
                wl = q[ip,4]/ρl
                θl = q[ip,5]/ρl
                # p = C0·(ρθ)^γ  ⇒  c² = γp/ρ. ρθ is clamped at 0 so that a
                # solution already going negative is reported by the flux,
                # which says which equation broke, and not by a DomainError
                # raised inside the viscosity kernel.
                pl  = C0 * max(ρl*θl, zero(TT))^γ
                c_l = sqrt(max(γ*pl/ρl, zero(TT)))
                uTmx = max(uTmx, sqrt(ul*ul + vl*vl + wl*wl) + c_l)
                ρ_el += ρl
            end
        end
        ρ_el /= TT(ngl*ngl*ngl)

        μ_res = C1*Δ*Δ*_dsgs_cut(max(n1/denom1, n2/denom2, n3/denom3, n4/denom4, n5/denom5), cutoff)
        μ_max = Cmax*Δ*uTmx
        μ_fl  = Cmin > zero(TT) ? Cmin*Δ*uTmx : zero(TT)   # background floor, as ::DSGS_MHD
        μ     = max(μ_fl, min(μ_max, μ_res))   # kinematic, m²/s
        μ_dyn = ρ_el*μ

        μ_dsgs[ie,1] = zero(TT)                             # ρ : no mass diffusion
        μ_dsgs[ie,2] = visc_coeff[2] * μ_dyn                # ρu (eq. 10a)
        μ_dsgs[ie,3] = visc_coeff[3] * μ_dyn                # ρv (eq. 10a)
        μ_dsgs[ie,4] = visc_coeff[4] * μ_dyn                # ρw (eq. 10a)
        μ_dsgs[ie,5] = visc_coeff[5] * (Pr/γm1) * μ_dyn     # ρθ (eq. 10b)
        for ieq = 6:neqs                                    # passive tracers: kinematic ν
            μ_dsgs[ie,ieq] = visc_coeff[ieq] * μ
        end
    end

    return nothing
end

# ---------------- 3D: PERT θ and the moist hl system -------------------
#
# The same coefficient as the TOTAL θ kernel above,
#
#     ν_K = max(C_min Δ λ_K, min(C_max Δ λ_K, C_R Δ² max_i ‖R_i‖∞,K / D_i)),   Δ = Δ_K/(k+1),
#
# for three more forms of the 3D system:
#
#   PERT θ      q = (ρ', (ρu)', (ρv)', (ρw)', (ρθ)', tracers...)
#   TOTAL moist q = (ρ, ρu, ρv, ρw, ρhl, ρqt, ρqp, ...),  hl = cp T + g z − L qn
#   PERT moist  the perturbations of the TOTAL moist state
#
# One rule makes PERT and TOTAL the same model: every SCALE is taken from the
# full state q + qe (q alone for TOTAL) — the domain mean and spread D_i of each
# conserved variable, the velocities and sound speed of λ_K = ‖|u| + c‖∞,K, and
# the element density ρ̄_K. The residual R_i is formed from q itself: qe is
# steady, so it adds nothing to ∂ₜq, and the PERT element RHS is that of the
# perturbation equations, which carries no discrete hydrostatic imbalance of the
# reference. Normalising a PERT residual by the spread of the perturbation
# instead would divide by ~0 in an atmosphere at rest.
#
# Floors on D_i (all with the machine eps of the θ kernel):
#   momenta     1e-3·|⟨ρ⟩|·⟨c⟩, as in the θ kernel (the flow starts at rest);
#   moist only  slots ≥ 7 (ρqp, further species) at least the ρqt spread: rain
#               starts at zero everywhere and is part of the total water.
#
# Sensor: equations 1-5 in the θ forms (as the TOTAL θ kernel; tracers are
# passive there) and ALL equations in the moist form, where qt and qp are not
# passive (latent heating, loading).
#
# Sound speed: θ forms c² = γ p/ρ with p = C0 (ρθ)^γ, as above; moist form
# c² = γ R T with T = (hl − g z)/cp. The condensate term L qn is left out of T:
# a few K at most, under 1% of c, and c only enters the cap and the momentum
# floor.
#
# Per-equation coefficients (μ_dsgs[ie, ieq], scaled by the deck's :μ[ieq]):
#   θ forms     as the TOTAL θ kernel: 0 on ρ, ρ̄ν on the momenta,
#               ρ̄ν·Pr/(γ−1) on ρθ (Marras eq. 10b, :Pr artificial), ν on tracers;
#   moist form  0 on ρ, ρ̄ν on the momenta, ν/Pr_t on hl and ν/Sc_t on qt, qp and
#               further species: the turbulent Prandtl/Schmidt numbers (:Pr_t,
#               :Sc_t) and the kinematic diffusivities of the Smagorinsky/Vreman
#               3D path (SGS_diffusion(::AbstractSGSModel)), so that switching
#               :visc_model between SMAG() and DSGS() changes the coefficient
#               and nothing else.
#
# avg and den are the neqs-long dsgs_avg / dsgs_denom scratch of params.
#
@inline _dsgs_full(q, qe, ip, i, lpert) = lpert ? q[ip,i] + qe[ip,i] : q[ip,i]

function _dsgs_3d_general!(μ_dsgs::AbstractMatrix{TT},
                           q::AbstractMatrix{TT},
                           q1::AbstractMatrix{TT},
                           q2::AbstractMatrix{TT},
                           qe::AbstractMatrix{TT},
                           rhs_el::AbstractArray{TT},
                           ω::AbstractVector{TT},
                           Je::AbstractArray{TT},
                           visc_coeff::AbstractVector{TT},
                           wt::NTuple{3,TT},
                           connijk::AbstractArray{TI,4},
                           Δelem::AbstractVector{TT},
                           PhysConst::PhysicalConst{TT},
                           Pr::TT, Pr_t::TT, Sc_t::TT,
                           coords,
                           avg::AbstractVector{TT},
                           den::AbstractVector{TT},
                           nelem::Int, ngl::Int,
                           lglobal_norms::Bool, lpert::Bool, ltheta::Bool;
                           C1::TT=TT(1.0), Cmax::TT=TT(0.5), Cmin::TT=zero(TT),
                           cutoff::TT=zero(TT)) where {TT<:AbstractFloat, TI<:Integer}

    neqs  = size(μ_dsgs, 2)
    nsens = ltheta ? min(5, neqs) : neqs      # equations in the sensor
    γ     = PhysConst.γ
    C0    = PhysConst.C0
    Rgas  = PhysConst.Rair
    cp    = PhysConst.cp
    grav  = PhysConst.g
    γm1   = γ - one(TT)
    eps   = TT(1.0e-16)

    # node sound speed from the full state (see the header)
    @inline function c_node(ip, ρf)
        if ltheta
            pl = C0 * max(_dsgs_full(q, qe, ip, 5, lpert), zero(TT))^γ
            return sqrt(max(γ*pl/ρf, zero(TT)))
        else
            T = (_dsgs_full(q, qe, ip, 5, lpert)/ρf - grav*TT(coords[3,ip]))/cp
            return sqrt(max(γ*Rgas*T, zero(TT)))
        end
    end

    # --- Pass 1: domain means of the full conserved state, and of c --------
    for ieq = 1:neqs
        avg[ieq] = zero(TT)
    end
    csum = zero(TT)
    @inbounds for ie = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            for ieq = 1:neqs
                avg[ieq] += _dsgs_full(q, qe, ip, ieq, lpert)
            end
            csum += c_node(ip, _dsgs_full(q, qe, ip, 1, lpert))
        end
    end
    npt = TT(nelem*ngl*ngl*ngl)
    if lglobal_norms
        sums = Vector{TT}(undef, neqs + 2)
        for ieq = 1:neqs
            sums[ieq] = avg[ieq]
        end
        sums[neqs+1] = csum; sums[neqs+2] = npt
        MPI.Allreduce!(sums, MPI.SUM, get_mpi_comm())
        for ieq = 1:neqs
            avg[ieq] = sums[ieq]
        end
        csum = sums[neqs+1]; npt = sums[neqs+2]
    end
    invnp = one(TT)/max(npt, one(TT))
    for ieq = 1:neqs
        avg[ieq] *= invnp
    end
    c_avg = csum*invnp

    # --- Pass 2: L∞ spread of each full conserved variable ----------------
    for ieq = 1:neqs
        den[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            for ieq = 1:neqs
                den[ieq] = max(den[ieq], abs(_dsgs_full(q, qe, ip, ieq, lpert) - avg[ieq]))
            end
        end
    end
    if lglobal_norms
        MPI.Allreduce!(den, MPI.MAX, get_mpi_comm())
    end
    for ieq = 1:neqs
        den[ieq] += eps
    end
    mom_floor = TT(1.0e-3) * abs(avg[1]) * c_avg
    for ieq = 2:min(4, neqs)
        den[ieq] = max(den[ieq], mom_floor)
    end
    if !ltheta
        for ieq = 7:neqs
            den[ieq] = max(den[ieq], den[6])
        end
    end

    # --- Pass 3: element residual, wave-speed cap, μ_dsgs[ie,:] -----------
    @inbounds for ie = 1:nelem
        Δ = Δelem[ie]/ngl

        ratio = zero(TT)
        uTmx  = zero(TT)
        ρ_el  = zero(TT)
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip  = connijk[ie,i,j,k]
            imK = one(TT)/(ω[i]*ω[j]*ω[k]*Je[ie,i,j,k])  # element lumped mass at the node

            for ieq = 1:nsens
                R = abs((wt[1]*q[ip,ieq] + wt[2]*q1[ip,ieq] + wt[3]*q2[ip,ieq]) - imK*rhs_el[ie,i,j,k,ieq])
                ratio = max(ratio, R/den[ieq])
            end

            ρf = _dsgs_full(q, qe, ip, 1, lpert)
            ul = _dsgs_full(q, qe, ip, 2, lpert)/ρf
            vl = _dsgs_full(q, qe, ip, 3, lpert)/ρf
            wl = _dsgs_full(q, qe, ip, 4, lpert)/ρf
            uTmx = max(uTmx, sqrt(ul*ul + vl*vl + wl*wl) + c_node(ip, ρf))
            ρ_el += ρf
        end
        ρ_el /= TT(ngl*ngl*ngl)

        μ_res = C1*Δ*Δ*_dsgs_cut(ratio, cutoff)
        μ_max = Cmax*Δ*uTmx
        μ_fl  = Cmin > zero(TT) ? Cmin*Δ*uTmx : zero(TT)
        μ     = max(μ_fl, min(μ_max, μ_res))   # kinematic, m²/s
        μ_dyn = ρ_el*μ

        μ_dsgs[ie,1] = zero(TT)                                    # no mass diffusion
        for ieq = 2:min(4, neqs)
            μ_dsgs[ie,ieq] = visc_coeff[ieq] * μ_dyn               # momenta
        end
        if ltheta
            neqs >= 5 && (μ_dsgs[ie,5] = visc_coeff[5] * (Pr/γm1) * μ_dyn)   # ρθ (Marras 10b)
            for ieq = 6:neqs
                μ_dsgs[ie,ieq] = visc_coeff[ieq] * μ                # passive tracers
            end
        else
            neqs >= 5 && (μ_dsgs[ie,5] = visc_coeff[5] * μ / Pr_t)  # hl
            for ieq = 6:neqs
                μ_dsgs[ie,ieq] = visc_coeff[ieq] * μ / Sc_t         # qt, qp, species
            end
        end
    end

    return nothing
end

# ================================================================================
# Residual-based artificial viscosity (DynSGS) — 2D, compressible Euler in
# TOTAL-ENERGY form q = (ρ, ρu, ρv, ρE).
#
#   M. Nazarov, J. Hoffman, "Residual-based artificial viscosity for
#   simulation of turbulent compressible flow using adaptive finite element
#   methods", Int. J. Numer. Meth. Fluids 71 (2013) 339-357.
#
# This is the shock-capturing variant. The Euler-θ version above transports
# ρθ, which is an entropy variable: it is constant across a contact but NOT
# conserved across a shock, so no amount of stabilization makes that system
# produce the right shock speed. Slot 4 here is ρE, the conserved total
# energy, and the viscosity is built from the residual of that system.
#
# Per element K, with a constant Δt and the BDF2 stencil over the three
# stored states (qⁿ, qⁿ⁻¹, qⁿ⁻²)  —  paper eq. (3.4):
#
#     R_ρ = (3ρⁿ − 4ρⁿ⁻¹ + ρⁿ⁻²)/(2Δt) + ∇·(ρu)
#     R_m = (3mⁿ − 4mⁿ⁻¹ + mⁿ⁻²)/(2Δt) + ∇·(m⊗u + pI)
#     R_E = (3Eⁿ − 4Eⁿ⁻¹ + Eⁿ⁻²)/(2Δt) + ∇·((E + p)u)
#
# The divergence terms are read off the assembled inviscid RHS: `rhs` is
# the DSS-assembled WEAK-form residual (rhs! divides by the mass matrix
# later), so it is multiplied by M⁻¹ here to get ∂q/∂t units — same
# convention as the 1D and MHD implementations in this file.
#
# Then eq. (3.5)-(3.7):
#
#     μ₁|K   = C1·h_K²·‖ρ−ρ̄‖_{∞,Ω}·max( ‖R_ρ‖_{∞,K}/‖ρ−ρ̄‖_{∞,Ω},
#                                        ‖R_m‖_{∞,K}/‖m−m̄‖_{∞,Ω},
#                                        ‖R_E‖_{∞,K}/‖E−Ē‖_{∞,Ω} )
#     μ_max|K = Cmax·h_K·‖ρ‖_{∞,K}·‖ |u| + √(γT) ‖_{∞,K}
#     μ|K     = min(μ_max|K, μ₁|K)
#     κ|K     = P/(γ−1)·μ|K            (heat conduction, on ∇T)
#     β|K     = μ|K/‖ρ‖_{∞,K}          (density diffusion, on ∇ρ)
#
# with C1 = 1, Cmax = 0.5 and P ≈ 0.1 the artificial Prandtl number
# (inputs[:Pr]). NOTE that the leading ‖ρ−ρ̄‖_{∞,Ω} factor in μ₁ and the
# ‖ρ‖_{∞,K} factor in μ_max make μ a DYNAMIC viscosity, which is what
# _expansion_visc! wants for the momentum slots — so, unlike the θ path
# above, there is no separate ρ̄_el multiplication at the end.
#
# T is the paper's temperature, T = E/ρ − |u|²/2, i.e. the specific
# internal energy in the paper's cv = 1 scaling (p = (γ−1)ρT, eq. 2.3).
# It stays dimensionally consistent in SI: T = p/((γ−1)ρ) = cv·T_physical.
# The case's user_primitives! must therefore put THAT quantity in slot 4
# for the κ·∇T flux to match eq. (3.3) — see
# problems/CompEuler/ffs_step/user_primitives.jl.
#
# Unlike the θ path, ρ is NOT left undiffused: eq. (3.3) carries β∇ρ in
# the mass flux, and for shock capturing it is what keeps the density
# jump from ringing. The user's inputs[:μ][1] multiplier scales it and
# can switch it off with 0.0.
#
# ⟨q⟩ and ‖q−⟨q⟩‖ are over the whole domain unless :dsgs_norms => "rank" —
# see _dsgs_norm_scope above. In the rank-local mode everything in this
# routine is allocation-free, same discipline as the other implementations
# here; the domain mode (the default) allocates the two small reduction
# buffers, once per RHS call and not per node.
# ================================================================================
function _dsgs_2d_energy!(μ_dsgs::AbstractMatrix{TT},
                          q::AbstractMatrix{TT},
                          q1::AbstractMatrix{TT},
                          q2::AbstractMatrix{TT},
                          rhs_el::AbstractArray{TT},
                          ω::AbstractVector{TT},
                          Je::AbstractArray{TT},
                          visc_coeff::AbstractVector{TT},
                          wt::NTuple{3,TT},
                          connijk::AbstractArray{TI,4},
                          Δelem::AbstractVector{TT},
                          PhysConst::PhysicalConst{TT},
                          Pr::TT,
                          nelem::Int, ngl::Int,
                          lglobal_norms::Bool;
                          C1::TT=TT(1.0), Cmax::TT=TT(0.5), Cmin::TT=zero(TT),
                          cutoff::TT=zero(TT)) where {TT<:AbstractFloat, TI<:Integer}

    γ    = PhysConst.γ
    γm1  = γ - one(TT)
    neqs = size(μ_dsgs, 2)
    eps  = TT(1.0e-16)

    # --- Pass 1: rank-local means ⟨ρ⟩, ⟨ρu⟩, ⟨ρv⟩, ⟨ρE⟩ ----------------
    ρ_avg = zero(TT); ρu_avg = zero(TT)
    ρv_avg = zero(TT); ρE_avg = zero(TT)
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                ρ_avg  += q[ip,1]
                ρu_avg += q[ip,2]
                ρv_avg += q[ip,3]
                ρE_avg += q[ip,4]
            end
        end
    end
    if lglobal_norms
        sums = TT[ρ_avg, ρu_avg, ρv_avg, ρE_avg, TT(nelem*ngl*ngl)]
        MPI.Allreduce!(sums, MPI.SUM, get_mpi_comm())
        inv_npts = one(TT)/max(sums[5], one(TT))
        ρ_avg  = sums[1]*inv_npts; ρu_avg = sums[2]*inv_npts
        ρv_avg = sums[3]*inv_npts; ρE_avg = sums[4]*inv_npts
    else
        inv_npts = one(TT)/max(TT(nelem*ngl*ngl), one(TT))
        ρ_avg  *= inv_npts; ρu_avg *= inv_npts
        ρv_avg *= inv_npts; ρE_avg *= inv_npts
    end

    # --- Pass 2: L∞ of |q − ⟨q⟩| ---------------------------------------
    #
    # The momentum norm is the one the paper writes, ‖m − m̄‖_{∞,Ω} on the
    # momentum VECTOR, not two independent per-component norms.
    dρ = zero(TT); dm = zero(TT); dE = zero(TT)
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip  = connijk[ie,i,j,1]
                du  = q[ip,2] - ρu_avg
                dv  = q[ip,3] - ρv_avg
                dρ  = max(dρ, abs(q[ip,1] - ρ_avg))
                dm  = max(dm, sqrt(du*du + dv*dv))
                dE  = max(dE, abs(q[ip,4] - ρE_avg))
            end
        end
    end
    if lglobal_norms
        norms = TT[dρ, dm, dE]
        MPI.Allreduce!(norms, MPI.MAX, get_mpi_comm())
        dρ = norms[1]; dm = norms[2]; dE = norms[3]
    end

    # Physical-scale floors. A uniform free stream — which is exactly the
    # t = 0 state of a shock-tube or a supersonic-inflow problem — has
    # ‖q−⟨q⟩‖_{∞,Ω} = 0 identically, and R/eps would then blow the ratio
    # up and pin μ at the μ_max cap over the whole domain before any
    # flow structure exists. Each denominator is floored at a small
    # fraction (1e-3) of that field's natural scale, built from the mean
    # state; the floor vanishes from the picture as soon as real
    # perturbations grow past it.
    ρ_ref = max(abs(ρ_avg), eps)
    p_avg = γm1*max(ρE_avg - TT(0.5)*(ρu_avg*ρu_avg + ρv_avg*ρv_avg)/ρ_ref, zero(TT))
    c_avg = sqrt(max(γ*p_avg/ρ_ref, eps))
    rel   = TT(1.0e-3)
    dρ = _dsgs_denom(dρ, rel*ρ_ref)              + eps
    dm = _dsgs_denom(dm, rel*ρ_ref*c_avg)        + eps
    dE = _dsgs_denom(dE, rel*ρ_ref*c_avg*c_avg)  + eps

    # --- Pass 3: per-element residual L∞, wave-speed cap, split --------
    @inbounds for ie = 1:nelem

        # Marras's element length scale: min edge / (N+1). Δelem[ie] is
        # the min corner-to-corner distance in the element, ngl = N+1.
        h = Δelem[ie]/ngl

        ratio = zero(TT)   # max_i ‖R_i‖_{∞,K}/‖q_i − ⟨q_i⟩‖_{∞,Ω}
        wmax  = zero(TT)   # ‖ |u| + √(γT) ‖_{∞,K}
        ρmax  = zero(TT)   # ‖ρ‖_{∞,K}

        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                imK = one(TT)/(ω[i]*ω[j]*Je[ie,i,j])   # element lumped mass at the node

                # each residual as its two halves: the three-level time
                # difference, and this element's own weak RHS per unit mass
                Tρ  = wt[1]*q[ip,1] + wt[2]*q1[ip,1] + wt[3]*q2[ip,1]
                Sρ  = imK*rhs_el[ie,i,j,1]
                Tmu = wt[1]*q[ip,2] + wt[2]*q1[ip,2] + wt[3]*q2[ip,2]
                Smu = imK*rhs_el[ie,i,j,2]
                Tmv = wt[1]*q[ip,3] + wt[2]*q1[ip,3] + wt[3]*q2[ip,3]
                Smv = imK*rhs_el[ie,i,j,3]
                TE  = wt[1]*q[ip,4] + wt[2]*q1[ip,4] + wt[3]*q2[ip,4]
                SE  = imK*rhs_el[ie,i,j,4]

                Rρ  = abs(Tρ - Sρ)
                Rmu = Tmu - Smu
                Rmv = Tmv - Smv
                Rm  = sqrt(Rmu*Rmu + Rmv*Rmv)
                RE  = abs(TE - SE)

                r1 = Rρ/dρ; r2 = Rm/dm; r3 = RE/dE
                ratio = max(ratio, r1, r2, r3)

                ρl = max(q[ip,1], eps)
                ul = q[ip,2]/ρl
                vl = q[ip,3]/ρl
                # T = E/ρ − |u|²/2 (paper eq. 3.2, cv = 1 scaling), clamped
                # at zero so a transient negative internal energy in an
                # under-resolved cell cannot produce a NaN wave speed.
                Tl = max(q[ip,4]/ρl - TT(0.5)*(ul*ul + vl*vl), zero(TT))
                wmax = max(wmax, sqrt(ul*ul + vl*vl) + sqrt(γ*Tl))
                ρmax = max(ρmax, ρl)
            end
        end

        # eq. (3.5)-(3.7). Both branches carry a density, so μ is DYNAMIC.
        μ_res = C1*h*h*dρ*_dsgs_cut(ratio, cutoff)
        μ_cap = Cmax*h*ρmax*wmax
        μ_fl  = Cmin > zero(TT) ? Cmin*h*ρmax*wmax : zero(TT)   # background floor
        μ     = max(μ_fl, min(μ_cap, μ_res))

        μ_dsgs[ie,1] = visc_coeff[1] * μ/max(ρmax, eps)   # β on ∇ρ
        μ_dsgs[ie,2] = visc_coeff[2] * μ                  # μ on ∇u
        μ_dsgs[ie,3] = visc_coeff[3] * μ                  # μ on ∇v
        μ_dsgs[ie,4] = visc_coeff[4] * (Pr/γm1) * μ       # κ on ∇T
        for ieq = 5:neqs                                  # passive tracers: kinematic ν
            μ_dsgs[ie,ieq] = visc_coeff[ieq] * μ/max(ρmax, eps)
        end
    end

    return nothing
end

# :dsgs_rho_sensor — the node-to-node part of the density of an element (compute_dsgs_viscosity!,
# DSGS_MHD 2D). On the LGL nodes of degree N the coefficient of P_N of a nodal line f is
# (N/2) Σ_j ω_j P_N(ξ_j) f_j with P_N(ξ_j) = (−1)^(N−j) √(2/(N(N+1)ω_j)) (the LGL weights are
# 2/(N(N+1)P_N(ξ_j)²) and the nodes the extrema of P_N), so the quadrature weights are all it needs.
# _dsgs_pn_weights returns those weights over ln 10 (the mode of log₁₀ f from Σ w_j ln f_j);
# _dsgs_logrho_mode the largest |mode| of log₁₀(ρ/ρ_ref) over the 2·ngl lines of element ie [dex].
const _DSGS_NO_PNW = Float64[]
const _DSGS_PNW    = Ref{Any}(nothing)
function _dsgs_pn_weights(ω::AbstractVector{TT}, ngl::Int) where {TT<:AbstractFloat}
    c = _DSGS_PNW[]
    (c !== nothing && length(c) == ngl && eltype(c) == TT) && return c::Vector{TT}
    N = ngl - 1
    w = Vector{TT}(undef, ngl)
    for j = 1:ngl
        sgn = iseven(N - (j - 1)) ? one(TT) : -one(TT)
        w[j] = TT(N)/2*ω[j]*sgn*sqrt(TT(2)/(TT(N*(N + 1))*ω[j]))/log(TT(10))
    end
    _DSGS_PNW[] = w
    return w
end
@inline function _dsgs_logrho_mode(q::AbstractMatrix{TT}, qref::Union{Nothing,AbstractMatrix},
                                   connijk::AbstractArray{TI,4}, pnw::AbstractVector,
                                   ie::Int, ngl::Int) where {TT<:AbstractFloat, TI<:Integer}
    a = zero(TT)
    tiny = floatmin(TT)
    @inbounds for l = 1:ngl
        cξ = zero(TT); cη = zero(TT)
        for m = 1:ngl
            iξ = connijk[ie,m,l,1]; iη = connijk[ie,l,m,1]
            rξ = max(q[iξ,1], tiny); rη = max(q[iη,1], tiny)
            if qref !== nothing
                rξ /= TT(qref[iξ,1]); rη /= TT(qref[iη,1])
            end
            cξ += TT(pnw[m])*log(rξ); cη += TT(pnw[m])*log(rη)
        end
        a = max(a, abs(cξ), abs(cη))
    end
    return a
end

# ================================================================================
# Residual-based artificial viscosity (DynSGS) — 2D, compressible Euler in
# TOTAL-ENERGY form q = (ρ, ρu, ρv, ρE).
#
#   M. Nazarov, J. Hoffman, "Residual-based artificial viscosity for
#   simulation of turbulent compressible flow using adaptive finite element
#   methods", Int. J. Numer. Meth. Fluids 71 (2013) 339-357.
#
# This is the shock-capturing variant. The Euler-θ version above transports
# ρθ, which is an entropy variable: it is constant across a contact but NOT
# conserved across a shock, so no amount of stabilization makes that system
# produce the right shock speed. Slot 4 here is ρE, the conserved total
# energy, and the viscosity is built from the residual of that system.
#
# Per element K, with a constant Δt and the BDF2 stencil over the three
# stored states (qⁿ, qⁿ⁻¹, qⁿ⁻²)  —  paper eq. (3.4):
#
#     R_ρ = (3ρⁿ − 4ρⁿ⁻¹ + ρⁿ⁻²)/(2Δt) + ∇·(ρu)
#     R_m = (3mⁿ − 4mⁿ⁻¹ + mⁿ⁻²)/(2Δt) + ∇·(m⊗u + pI)
#     R_E = (3Eⁿ − 4Eⁿ⁻¹ + Eⁿ⁻²)/(2Δt) + ∇·((E + p)u)
#
# The divergence terms are read off the assembled inviscid RHS: `rhs` is
# the DSS-assembled WEAK-form residual (rhs! divides by the mass matrix
# later), so it is multiplied by M⁻¹ here to get ∂q/∂t units — same
# convention as the 1D and MHD implementations in this file.
#
# Then eq. (3.5)-(3.7):
#
#     μ₁|K   = C1·h_K²·‖ρ−ρ̄‖_{∞,Ω}·max( ‖R_ρ‖_{∞,K}/‖ρ−ρ̄‖_{∞,Ω},
#                                        ‖R_m‖_{∞,K}/‖m−m̄‖_{∞,Ω},
#                                        ‖R_E‖_{∞,K}/‖E−Ē‖_{∞,Ω} )
#     μ_max|K = C2·h_K·‖ρ‖_{∞,K}·‖ |u| + √(γT) ‖_{∞,K}
#     μ|K     = min(μ_max|K, μ₁|K)
#     κ|K     = P/(γ−1)·μ|K            (heat conduction, on ∇T)
#     β|K     = μ|K/‖ρ‖_{∞,K}          (density diffusion, on ∇ρ)
#
# with C1 = 1, C2 = 0.5 and P ≈ 0.1 the artificial Prandtl number
# (inputs[:Pr]). NOTE that the leading ‖ρ−ρ̄‖_{∞,Ω} factor in μ₁ and the
# ‖ρ‖_{∞,K} factor in μ_max make μ a DYNAMIC viscosity, which is what
# _expansion_visc! wants for the momentum slots — so, unlike the θ path
# above, there is no separate ρ̄_el multiplication at the end.
#
# T is the paper's temperature, T = E/ρ − |u|²/2, i.e. the specific
# internal energy in the paper's cv = 1 scaling (p = (γ−1)ρT, eq. 2.3).
# It stays dimensionally consistent in SI: T = p/((γ−1)ρ) = cv·T_physical.
# The case's user_primitives! must therefore put THAT quantity in slot 4
# for the κ·∇T flux to match eq. (3.3) — see
# problems/CompEuler/ffs_step/user_primitives.jl.
#
# Unlike the θ path, ρ is NOT left undiffused: eq. (3.3) carries β∇ρ in
# the mass flux, and for shock capturing it is what keeps the density
# jump from ringing. The user's inputs[:μ][1] multiplier scales it and
# can switch it off with 0.0.
#
# ⟨q⟩ and ‖q−⟨q⟩‖ are rank-local unless :ldsgs_global_norms is set — see
# _dsgs_norm_scope above. In the default (rank-local) mode everything in this
# routine is allocation-free, same discipline as the other implementations
# here; the global mode allocates the two small reduction buffers, once per
# RHS call and not per node.
# ================================================================================
function _dsgs_2d_energy!(μ_dsgs::AbstractMatrix{TT},
                          q::AbstractMatrix{TT},
                          q1::AbstractMatrix{TT},
                          q2::AbstractMatrix{TT},
                          rhs::AbstractMatrix{TT},
                          Minv::AbstractVector{TT},
                          wres::AbstractVector{TT},
                          visc_coeff::AbstractVector{TT},
                          Δt::TT,
                          connijk::AbstractArray{TI,4},
                          Δelem::AbstractVector{TT},
                          PhysConst::PhysicalConst{TT},
                          Pr::TT,
                          nelem::Int, ngl::Int,
                          lglobal_norms::Bool) where {TT<:AbstractFloat, TI<:Integer}

    γ    = PhysConst.γ
    γm1  = γ - one(TT)
    C1   = TT(1.0)
    C2   = TT(0.5)
    eps  = TT(1.0e-16)

    # --- Pass 1: rank-local means ⟨ρ⟩, ⟨ρu⟩, ⟨ρv⟩, ⟨ρE⟩ ----------------
    ρ_avg = zero(TT); ρu_avg = zero(TT)
    ρv_avg = zero(TT); ρE_avg = zero(TT)
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                ρ_avg  += q[ip,1]
                ρu_avg += q[ip,2]
                ρv_avg += q[ip,3]
                ρE_avg += q[ip,4]
            end
        end
    end
    if lglobal_norms
        sums = TT[ρ_avg, ρu_avg, ρv_avg, ρE_avg, TT(nelem*ngl*ngl)]
        MPI.Allreduce!(sums, MPI.SUM, get_mpi_comm())
        inv_npts = one(TT)/max(sums[5], one(TT))
        ρ_avg  = sums[1]*inv_npts; ρu_avg = sums[2]*inv_npts
        ρv_avg = sums[3]*inv_npts; ρE_avg = sums[4]*inv_npts
    else
        inv_npts = one(TT)/max(TT(nelem*ngl*ngl), one(TT))
        ρ_avg  *= inv_npts; ρu_avg *= inv_npts
        ρv_avg *= inv_npts; ρE_avg *= inv_npts
    end

    # --- Pass 2: L∞ of |q − ⟨q⟩| ---------------------------------------
    #
    # The momentum norm is the one the paper writes, ‖m − m̄‖_{∞,Ω} on the
    # momentum VECTOR, not two independent per-component norms.
    dρ = zero(TT); dm = zero(TT); dE = zero(TT)
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip  = connijk[ie,i,j,1]
                du  = q[ip,2] - ρu_avg
                dv  = q[ip,3] - ρv_avg
                dρ  = max(dρ, abs(q[ip,1] - ρ_avg))
                dm  = max(dm, sqrt(du*du + dv*dv))
                dE  = max(dE, abs(q[ip,4] - ρE_avg))
            end
        end
    end
    if lglobal_norms
        norms = TT[dρ, dm, dE]
        MPI.Allreduce!(norms, MPI.MAX, get_mpi_comm())
        dρ = norms[1]; dm = norms[2]; dE = norms[3]
    end

    # Physical-scale floors. A uniform free stream — which is exactly the
    # t = 0 state of a shock-tube or a supersonic-inflow problem — has
    # ‖q−⟨q⟩‖_{∞,Ω} = 0 identically, and R/eps would then blow the ratio
    # up and pin μ at the μ_max cap over the whole domain before any
    # flow structure exists. Each denominator is floored at a small
    # fraction (1e-3) of that field's natural scale, built from the mean
    # state; the floor vanishes from the picture as soon as real
    # perturbations grow past it.
    ρ_ref = max(abs(ρ_avg), eps)
    p_avg = γm1*max(ρE_avg - TT(0.5)*(ρu_avg*ρu_avg + ρv_avg*ρv_avg)/ρ_ref, zero(TT))
    c_avg = sqrt(max(γ*p_avg/ρ_ref, eps))
    rel   = TT(1.0e-3)
    dρ = max(dρ, rel*ρ_ref)              + eps
    dm = max(dm, rel*ρ_ref*c_avg)        + eps
    dE = max(dE, rel*ρ_ref*c_avg*c_avg)  + eps

    # --- Pass 3: per-element residual L∞, wave-speed cap, split --------
    inv2Δt = one(TT)/(2*Δt)
    @inbounds for ie = 1:nelem

        # Marras's element length scale: min edge / (N+1). Δelem[ie] is
        # the min corner-to-corner distance in the element, ngl = N+1.
        h = Δelem[ie]/ngl

        ratio = zero(TT)   # max_i ‖R_i‖_{∞,K}/‖q_i − ⟨q_i⟩‖_{∞,Ω}
        wmax  = zero(TT)   # ‖ |u| + √(γT) ‖_{∞,K}
        ρmax  = zero(TT)   # ‖ρ‖_{∞,K}

        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                Mi = Minv[ip]

                # w = 0 on a domain boundary; see dsgs_wres in params_setup.jl.
                w   = wres[ip]
                Rρ  = w*abs((3*q[ip,1] - 4*q1[ip,1] + q2[ip,1])*inv2Δt - Mi*rhs[ip,1])
                Rmu = (3*q[ip,2] - 4*q1[ip,2] + q2[ip,2])*inv2Δt - Mi*rhs[ip,2]
                Rmv = (3*q[ip,3] - 4*q1[ip,3] + q2[ip,3])*inv2Δt - Mi*rhs[ip,3]
                Rm  = w*sqrt(Rmu*Rmu + Rmv*Rmv)
                RE  = w*abs((3*q[ip,4] - 4*q1[ip,4] + q2[ip,4])*inv2Δt - Mi*rhs[ip,4])

                ratio = max(ratio, Rρ/dρ, Rm/dm, RE/dE)

                ρl = max(q[ip,1], eps)
                ul = q[ip,2]/ρl
                vl = q[ip,3]/ρl
                # T = E/ρ − |u|²/2 (paper eq. 3.2, cv = 1 scaling), clamped
                # at zero so a transient negative internal energy in an
                # under-resolved cell cannot produce a NaN wave speed.
                Tl = max(q[ip,4]/ρl - TT(0.5)*(ul*ul + vl*vl), zero(TT))
                wmax = max(wmax, sqrt(ul*ul + vl*vl) + sqrt(γ*Tl))
                ρmax = max(ρmax, ρl)
            end
        end

        # eq. (3.5)-(3.7). Both branches carry a density, so μ is DYNAMIC.
        μ_res = C1*h*h*dρ*ratio
        μ_cap = C2*h*ρmax*wmax
        μ     = max(zero(TT), min(μ_cap, μ_res))

        μ_dsgs[ie,1] = visc_coeff[1] * μ/max(ρmax, eps)   # β on ∇ρ
        μ_dsgs[ie,2] = visc_coeff[2] * μ                  # μ on ∇u
        μ_dsgs[ie,3] = visc_coeff[3] * μ                  # μ on ∇v
        μ_dsgs[ie,4] = visc_coeff[4] * (Pr/γm1) * μ       # κ on ∇T
    end

    return nothing
end

# ================================================================================
# Marras-Nazarov Dynamic SGS (DynSGS) — 2D, ideal GLM-MHD (nine fields)
#
#   S. Marras, M. Nazarov, F. X. Giraldo, "Stabilized high-order Galerkin
#   methods based on a parameter-free dynamic SGS model for LES",
#   J. Comput. Phys. 301 (2015) 77-101.
#   M. Nazarov, J. Hoffman, "Residual-based artificial viscosity for
#   simulation of turbulent compressible flow using adaptive FE methods",
#   Int. J. Numer. Meth. Fluids 71 (2013) 339-357.
#
# The model is parameter-free in the sense that the eddy viscosity is set
# by the local residual of the governing equations rather than by a tuned
# constant: where the discrete solution satisfies the PDE the residual is
# small and so is the viscosity; at shocks and under-resolved features the
# residual spikes and viscosity appears exactly there. That is the whole
# point of using it here instead of Smagorinsky, whose  ρ Cs² Δ² |S|  is
# blind to whether the flow is resolved and therefore has to be scaled up
# globally (8x on this grid) to survive the shocks — which then over-damps
# the smooth 90% of the domain.
#
#     μ_res|e = C1 · Δ² · max_i ( ‖R_i‖_{∞,e} / ‖q_i − ⟨q_i⟩‖_{∞,Ω} )
#     μ_max|e = Cmax · Δ  · (‖v‖ + c_f)_{∞,e}
#     μ|e     = max(0, min(μ_max, μ_res))
#
# with the BDF2 residual of equation i
#
#     R_i = ∂ₜq_i − M⁻¹·RHS_i,   ∂ₜq_i = wt₁ q_i + wt₂ q1_i + wt₃ q2_i
#
#     with (q1, q2, wt) the stage-consistent stencil chosen by rhs.jl
#     (_dsgs_stencil): at the first stage of a step the BDF2 of
#     (qⁿ, qⁿ⁻¹, qⁿ⁻²), at a later stage t = tⁿ + τ the second-order
#     three-point derivative at τ through (q(τ), qⁿ, qⁿ⁻¹).
#
# Notes specific to this implementation:
#
#  *  Element-wise residual.  R must have units of q/time for the ratio
#     R/‖q−⟨q⟩‖ to be a frequency and μ_res to come out as m²/s, and it
#     must be the ELEMENT's residual: rhs_el[K,i]/m_i^K, the element's weak
#     inviscid RHS over its lumped mass entry, against the assembled rate
#     ∂ₜq_i (see _dsgs_nodal_residual_1d! for why the assembled RHS is not
#     a residual at all with a lumped mass matrix).
#
#  *  Step-cadenced history.  params.qp.qnm1/qnm2 are advanced on every RK
#     *stage*, so they are stage snapshots, not states one Δt apart, and a
#     BDF2 stencil built on them does not approximate ∂q/∂t. DynSGS
#     therefore carries its own triple (params.dsgs_qn/qnm1/qnm2 = qⁿ, qⁿ⁻¹,
#     qⁿ⁻²), rolled once per time step by rhs!, and the stencil weights are
#     rebuilt at every stage from the stage time (rhs.jl, _dsgs_stencil):
#     a fixed BDF2 on (q_stage, qⁿ, qⁿ⁻¹) is right only at τ = Δt and reads
#     −∂ₜq/2 at the first stage, which fired the sensor on every smooth
#     moving structure (measured on the solitary wave of
#     ShallowWater/SoliWaveIslandDSGS: ν at the cap over the whole wave).
#
#  *  Residual set.  The max runs over the eight genuine conservation laws
#     (ρ, ρu, ρv, E, ρw, Bx, By, Bz) and EXCLUDES ψ: the GLM field is a
#     numerical constraint carrier, not a conserved quantity, and its
#     residual is dominated by the Dedner damping source rather than by any
#     under-resolution of the flow.
#
#  *  Denominator floors.  ‖q_i − ⟨q_i⟩‖_{∞,Ω} is zero for any field that
#     is uniform (all of them at t=0) or identically zero (ρw and Bz for
#     Orszag-Tang, for all time). Each denominator is floored at a small
#     fraction of that field's natural physical scale, built from the
#     domain-mean state, so a degenerate field contributes 0/floor = 0
#     instead of 0/eps = garbage.
#
#  *  Units.  μ as defined above is KINEMATIC (m²/s). _expansion_visc!
#     applies visc_coeff·∇²(primitive) to each equation, so the momentum
#     and energy slots — whose primitives are u, v, w and T — need the
#     DYNAMIC coefficient ρ̄·μ, while the magnetic slots take μ directly
#     as a turbulent resistivity (∇²B already carries the right units).
#     ρ̄ is the element-mean density.
#
# Per-equation split (Marras eq. 10, adapted to the GLM-MHD field set):
#     [1] ρ  : :μ[1]·μ                 — 0 (Marras) unless the case asks
#     [2,3,5] ρu, ρv, ρw : ρ̄·μ
#     [4] E  : ρ̄·μ·γ/((γ−1)·Pr_t)      — see below
#     [6,7,8] B          : μ           — turbulent resistivity
#     [9] ψ              : μ
# each scaled by the user's inputs[:μ][ieq] multiplier.
#
# The energy factor: user_primitives! hands slot 4 the temperature
# T = p/ρ (= R·T_phys), and the physical flux is ∇·(k∇T_phys) with
# k = μ_dyn·cp/Pr_t. Rewriting in terms of T gives the coefficient
# k/R = μ_dyn·γ/((γ−1)·Pr_t), since cp = γR/(γ−1).
#
# ⟨q⟩ and ‖q−⟨q⟩‖ are over the whole domain unless :dsgs_norms => "rank" —
# see _dsgs_norm_scope above. `comm` is what the domain mode reduces over.
#
# Stratified atmospheres (problems/MHD/fluxEmergenceSon2025, eight decades
# of density between the photosphere and the corona) need two variants of
# the above, both off by default:
#
#  *  llocal_norms (:dsgs_norms => "element"). The residual of equation i is
#     normalized by the spread of q_i over the ELEMENT, ‖q_i − ⟨q_i⟩_e‖∞,e,
#     floored at local_rel (:dsgs_local_rel, default 1) times the
#     element-mean scales ρ_e, ρ_e c_e, ρ_e c_e², √ρ_e c_e, instead of the
#     domain spread. With the domain norm the dense bottom of the
#     atmosphere sets the scale of ρ, ρv and E, and a residual in the
#     corona — where those fields are 10⁻⁸ of it — is invisible: a
#     grid-scale sawtooth in the transition region grew unchecked with μ
#     at 10⁻¹¹ there. The element spread of a smooth stratified field is
#     O(q_i) (ρ changes by e⁻¹ across a 1 H₀ element), so the ratio stays
#     the relative under-resolution rate the model intends.
#
#  *  lfast_floors (:dsgs_fast_floors). c in the floors (domain and element) is the fast-speed
#     bound √((γp + |B|²)/ρ) of the mean state, so the floors stay O(1) for a fast wave at any β.
#
#  *  Cmin (:dsgs_Cmin). Background floor Cmin·Δ·(‖v‖+c_f) on μ, a fraction of the
#     Cmax cap, for the node-to-node modes the residual cannot sense (see the
#     kernel). 0 by default.
#
#  *  linduction (:dsgs_induction_sensor). The coefficient of the B slots (the
#     resistivity) comes from the residuals of the induction equation alone,
#     η = max(0, min(C_max Δ λ, C_1 Δ² max_{i∈B} ‖R_i‖/den_i)), with the same cap and
#     floor; ρ, ρv, E and ψ keep the max over all equations. With ONE coefficient
#     (Dao & Nazarov) an acoustic or slow-mode front in a low-β plasma, whose ρ and
#     thermal residuals are O(c_s/Δ) while B hardly changes, makes the field as
#     resistive as the gas is viscous. In the corona of
#     problems/MHD/fluxEmergenceLeake2010 (REF 2) the coefficient was 0.5-3 L₀v₀
#     from before the emergence on, and the coronal flux rope of the paper's figure
#     formed small and was gone within 230 s (README; whether this option restores
#     it is to be shown). An Alfvénic or fast-mode structure has δB/B = δv/c_f, so
#     its η is its ν as before; a current sheet at the grid scale still gets the cap.
#
#  *  lconserved (:dsgs_conserved). Every slot receives the kinematic μ and
#     the case's user_primitives! hands the assembly the conserved variables
#     themselves, so the operator is a Laplacian on (ρ, ρv, E, B, ψ) — the
#     form in which a contact discontinuity (p continuous, ρ and T jumping)
#     diffuses consistently. rhs.jl drops the τ·u viscous-work term in this
#     mode (E already carries the dissipated kinetic energy) and the nodal-ρ
#     scaling below is not applied.
#
#  *  lnazarov_energy (:dsgs_nazarov_energy). The energy slot conducts heat
#     with Dao & Nazarov's κ = ρν/Pr (JSC 2022, §4.4) instead of the
#     Fourier-law κ = ρν γ/((γ−1)Pr) = c_p ρν/Pr of the default: in the
#     physical form the coefficient on ∇T (T = p/ρ) becomes ρν/Pr_t. In
#     the conserved form the energy flux is split (dsgs_split_energy):
#     the non-thermal part of E keeps ν, the thermal part p/(γ−1) gets
#     max(γ(γ−1)/Pr_t·ν_res, ν_floor), i.e. κ = ρν/Pr on the residual
#     viscosity with the Cmin floor intact. With :μ[1] = 1 (ν on ∇ρ)
#     the coefficients are then exactly their §4.4 set by equation: ν on
#     ρ, ρν on u, ρν/Pr on T, ν on B. (:dsgs_conserved_prandtl is accepted
#     as an alias.)
#
#  *  lnodal_rho (:dsgs_nodal_rho). Slots 2-5 receive the KINEMATIC μ (and
#     μγ/((γ−1)Pr_t) for E) and SGS_diffusion(::DSGS_MHD) multiplies by the
#     density OF THE QUADRATURE POINT. With the element mean ρ̄, the
#     effective diffusivity of u at the light side of an element is
#     (ρ̄/ρ)μ — up to 25μ across the chromosphere-corona transition — and
#     exceeds the explicit viscous stability limit as soon as the model
#     switches on there. The μ_dsgs output fields of slots 2-5 are then
#     kinematic too.
# ================================================================================

# Signed residual of slot k at node (i,j) of element ie: three-level time difference minus RHS per unit mass.
@inline _dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k) =
    (wt[1]*q[ip,k] + wt[2]*q1[ip,k] + wt[3]*q2[ip,k]) - imK*rhs_el[ie,i,j,k]

function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS_MHD, ::NSD_2D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 avg::AbstractVector{TT},
                                 denom::AbstractVector{TT},
                                 avg_e::AbstractVector{TT},
                                 den_e::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δelem::AbstractVector{TT},
                                 γ::TT, Pr_t::TT, C1::TT, Cmax::TT,
                                 comm,
                                 nelem::Int, ngl::Int;
                                 lglobal_norms::Bool=false,
                                 llocal_norms::Bool=false,
                                 local_rel::TT=one(TT),
                                 lnodal_rho::Bool=false,
                                 lconserved::Bool=false,
                                 Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT),
                                 lnazarov_energy::Bool=false,
                                 lfast_floors::Bool=false,
                                 lthermal::Bool=false,
                                 linduction::Bool=false,
                                 lflowcap::Bool=false,
                                 stab::TT=zero(TT),
                                 Δgap::Union{Nothing,AbstractVector{TT}}=nothing,
                                 Δt::TT=zero(TT),
                                 νphys::Union{Nothing,AbstractVector{TT}}=nothing,
                                 ηphys::Union{Nothing,AbstractVector{TT}}=nothing,
                                 rhosens::Union{Nothing,NTuple{3,TT}}=nothing,
                                 qref::Union{Nothing,AbstractMatrix}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value
    # :dsgs_rho_sensor: the weights that give the highest Legendre mode of log10 of a nodal line
    pnw = rhosens === nothing ? _DSGS_NO_PNW : _dsgs_pn_weights(ω, ngl)

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 8)          # residual max excludes the ψ slot
    lth  = lthermal && neqs >= 9
    rel  = TT(1.0e-3)            # floor fraction of the physical scales
    # avg_e / den_e: preallocated element mean / spread scratch (llocal_norms)
    γm1  = γ - one(TT)
    eps  = TT(1.0e-16)

    # --- Pass 1: rank-local means ⟨q_i⟩ --------------------------------
    @inbounds for ieq = 1:neqs
        avg[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                for ieq = 1:neqs
                    avg[ieq] += q[ip,ieq]
                end
            end
        end
    end
    inv_npts = one(TT)/max(TT(nelem*ngl*ngl), one(TT))
    if lglobal_norms
        npts_glob = MPI.Allreduce(TT(nelem*ngl*ngl), MPI.SUM, comm)
        MPI.Allreduce!(avg, MPI.SUM, comm)
        inv_npts  = one(TT)/max(npts_glob, one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq] *= inv_npts
    end

    # --- Pass 2: L∞ of |q_i − ⟨q_i⟩| -----------------------------------
    @inbounds for ieq = 1:neqs
        denom[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem
        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                for ieq = 1:neqs
                    denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
                end
            end
        end
    end
    if lglobal_norms
        MPI.Allreduce!(denom, MPI.MAX, comm)
    end

    # Physical-scale floors (see header). Built from the mean state:
    #   ρ̄, the mean sound-ish speed c̄, and the mean field strength.
    ρ_avg = max(abs(avg[1]), eps)
    p_avg = γm1*max(avg[4] - TT(0.5)*(avg[2]*avg[2] + avg[3]*avg[3] + avg[5]*avg[5])/ρ_avg
                    - TT(0.5)*(avg[6]*avg[6] + avg[7]*avg[7] + avg[8]*avg[8]), zero(TT))
    # :dsgs_fast_floors: the fast-speed bound √((γp + |B|²)/ρ) in place of c, so a resolved
    # magnetosonic wave is not read as under-resolved at low β (ρc, ρc², √ρ c → ρc_f, γp+|B|², √(γp+|B|²)).
    B2_avg = avg[6]*avg[6] + avg[7]*avg[7] + avg[8]*avg[8]
    c_avg  = sqrt(max(lfast_floors ? (γ*p_avg + B2_avg)/ρ_avg : γ*p_avg/ρ_avg, eps))
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*ρ_avg)                 # ρ
        mom_fl   = rel*ρ_avg*c_avg
        denom[2] = _dsgs_denom(denom[2], mom_fl)                    # ρu
        denom[3] = _dsgs_denom(denom[3], mom_fl)                    # ρv
        denom[4] = _dsgs_denom(denom[4], rel*ρ_avg*c_avg*c_avg)     # E
        if neqs >= 5; denom[5] = _dsgs_denom(denom[5], mom_fl); end # ρw
        b_fl = rel*sqrt(ρ_avg)*c_avg
        for ieq = 6:min(neqs,8)
            denom[ieq] = _dsgs_denom(denom[ieq], b_fl)              # B
        end
        for ieq = 1:neqs
            denom[ieq] += eps
        end
    end

    # --- Pass 3: per-element residual L∞, wave-speed cap, split --------
    @inbounds for ie = 1:nelem

        # Marras's element length scale: min edge / (N+1).
        Δ = Δelem[ie]/ngl

        ratio = zero(TT)      # max_i ‖R_i‖∞,e / denom_i
        ratioB = zero(TT)     # the same over the B slots only (linduction)
        wmax  = zero(TT)      # (‖v‖ + c_f)∞,e
        umax  = zero(TT)      # ‖v‖∞,e (lflowcap)
        umax2 = zero(TT)      # the in-plane speed's ‖(u, v)‖∞,e (:dsgs_rho_sensor)
        ρ_el  = zero(TT)      # element-mean density
        den_th = one(TT)      # thermal-energy normalization (lth)

        # Element-local normalization: ⟨q_i⟩_e and ‖q_i − ⟨q_i⟩_e‖∞,e, floored
        # at `rel` of the element-mean scales exactly as the domain norms are.
        if llocal_norms
            for ieq = 1:neqs
                avg_e[ieq] = zero(TT)
                den_e[ieq] = zero(TT)
            end
            for j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,1]
                for ieq = 1:neqs
                    avg_e[ieq] += q[ip,ieq]
                end
            end
            inv_ne = one(TT)/TT(ngl*ngl)
            for ieq = 1:neqs
                avg_e[ieq] *= inv_ne
            end
            for j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,1]
                for ieq = 1:neqs
                    den_e[ieq] = max(den_e[ieq], abs(q[ip,ieq] - avg_e[ieq]))
                end
            end
            # Floors at local_rel × the element's natural scales (ρ_e, ρ_e c_e,
            # ρ_e c_e², √ρ_e c_e). Unlike the domain norms, whose 10⁻³ floors
            # only guard against a degenerate spread, these floors ARE the
            # normalization of a quiescent element: the spread of ρv in an
            # atmosphere at rest is zero, and with a 10⁻³ floor a residual
            # of 2.5·10⁻³ ρc per unit time already drove μ to the wave-speed
            # cap over the whole quiet chromosphere of the flux-emergence
            # case (measured), whose sheet then eroded by resistive diffusion
            # (12% of its peak field in 2 τ₀) and sank. With local_rel = 1 the
            # ratio is the residual relative to the local physical rate ρc/τ,
            # which leaves a smooth settling flow at μ ~ 10⁻³ and still fires
            # on a grid-scale sawtooth (ratio ~ v_saw/Δ) or a shock (~ c/Δ).
            ρ_e = max(abs(avg_e[1]), eps)
            p_e = γm1*max(avg_e[4] - TT(0.5)*(avg_e[2]*avg_e[2] + avg_e[3]*avg_e[3] + avg_e[5]*avg_e[5])/ρ_e
                          - TT(0.5)*(avg_e[6]*avg_e[6] + avg_e[7]*avg_e[7] + avg_e[8]*avg_e[8]), zero(TT))
            B2_e = avg_e[6]*avg_e[6] + avg_e[7]*avg_e[7] + avg_e[8]*avg_e[8]
            c_e  = sqrt(max(lfast_floors ? (γ*p_e + B2_e)/ρ_e : γ*p_e/ρ_e, eps))
            den_e[1] = max(den_e[1], local_rel*ρ_e)
            mom_e    = local_rel*ρ_e*c_e
            den_e[2] = max(den_e[2], mom_e)
            den_e[3] = max(den_e[3], mom_e)
            den_e[4] = max(den_e[4], local_rel*ρ_e*c_e*c_e)
            if neqs >= 5; den_e[5] = max(den_e[5], mom_e); end
            b_e = local_rel*sqrt(ρ_e)*c_e
            for ieq = 6:min(neqs,8)
                den_e[ieq] = max(den_e[ieq], b_e)
            end
            for ieq = 1:neqs
                den_e[ieq] += eps
            end
        end
        den = llocal_norms ? den_e : denom
        if lth   # ρe = p/(γ−1), normalized per element for either norm scope: spread, floored at local_rel·γ p(q̄_K)
            if !llocal_norms
                for ieq = 1:9; avg_e[ieq] = zero(TT); end
                for j = 1:ngl, i = 1:ngl, ieq = 1:9; avg_e[ieq] += q[connijk[ie,i,j,1],ieq]; end
                for ieq = 1:9; avg_e[ieq] /= TT(ngl*ngl); end
            end
            ρm = max(abs(avg_e[1]), eps)
            pm = γm1*max(avg_e[4] - TT(0.5)*(avg_e[2]*avg_e[2] + avg_e[3]*avg_e[3] + avg_e[5]*avg_e[5])/ρm -
                         TT(0.5)*(avg_e[6]*avg_e[6] + avg_e[7]*avg_e[7] + avg_e[8]*avg_e[8]), zero(TT))
            eavg = zero(TT); emin = typemax(TT); emax = typemin(TT)
            for j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,1]; ρn = max(q[ip,1], eps)
                en = q[ip,4] - TT(0.5)*(q[ip,2]*q[ip,2] + q[ip,3]*q[ip,3] + q[ip,5]*q[ip,5])/ρn -
                     TT(0.5)*(q[ip,6]*q[ip,6] + q[ip,7]*q[ip,7] + q[ip,8]*q[ip,8] + q[ip,9]*q[ip,9])
                eavg += en; emin = min(emin, en); emax = max(emax, en)
            end
            eavg *= one(TT)/TT(ngl*ngl)
            den_th = max(emax - eavg, eavg - emin, local_rel*γ*pm) + eps
        end

        for j = 1:ngl
            for i = 1:ngl
                ip = connijk[ie,i,j,1]
                imK = one(TT)/(ω[i]*ω[j]*Je[ie,i,j])   # element lumped mass at the node

                for ieq = 1:NRES
                    R = abs((wt[1]*q[ip,ieq] + wt[2]*q1[ip,ieq] + wt[3]*q2[ip,ieq]) - imK*rhs_el[ie,i,j,ieq])
                    r = R/den[ieq]
                    ratio = max(ratio, r)
                    ieq >= 6 && (ratioB = max(ratioB, r))
                end

                ρl = max(q[ip,1], eps)
                ul = q[ip,2]/ρl
                vl = q[ip,3]/ρl
                wl = (neqs >= 5) ? q[ip,5]/ρl : zero(TT)
                B2 = q[ip,6]*q[ip,6] + q[ip,7]*q[ip,7] + q[ip,8]*q[ip,8]
                ψl = (neqs >= 9) ? q[ip,9] : zero(TT)
                pl = γm1*(q[ip,4] - TT(0.5)*ρl*(ul*ul + vl*vl + wl*wl)
                          - TT(0.5)*B2 - TT(0.5)*ψl*ψl)
                # c_f ≤ sqrt(a² + b²): the fast magnetosonic speed bounded
                # over all propagation directions (a² = γp/ρ, b² = |B|²/ρ).
                cf = sqrt(max(γ*pl/ρl + B2/ρl, zero(TT)))
                wmax  = max(wmax, sqrt(ul*ul + vl*vl + wl*wl) + cf)
                umax  = max(umax, sqrt(ul*ul + vl*vl + wl*wl))
                umax2 = max(umax2, sqrt(ul*ul + vl*vl))
                ρ_el += ρl
                if lth   # R_ρe = R_E − v·R_m + ½|v|² R_ρ − B·R_B − ψ R_ψ
                    Rth = _dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 4) +
                          TT(0.5)*(ul*ul + vl*vl + wl*wl)*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 1) -
                          ul*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 2) -
                          vl*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 3) -
                          wl*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 5) -
                          q[ip,6]*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 6) -
                          q[ip,7]*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 7) -
                          q[ip,8]*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 8) -
                          ψl*_dsgs_rsig(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, 9)
                    ratio = max(ratio, abs(Rth)/den_th)
                end
            end
        end
        ρ_el /= TT(ngl*ngl)

        μ_res = C1*Δ*Δ*_dsgs_cut(ratio, cutoff)
        μ_max = Cmax*Δ*wmax
        μ_c   = max(zero(TT), min(μ_max, μ_res))    # kinematic, m²/s (residual, capped)
        μ     = μ_c

        # Background floor Cmin·Δ·(‖v‖+c_f), a fraction of the wave-speed cap
        # (Cmin = 0 by default: pure Marras). The residual sensor is blind to a
        # node-to-node (checkerboard) mode — the discrete operator returns
        # nearly nothing on it, which is exactly why the CG discretization
        # leaves it undamped — and in the low-density corona of the
        # flux-emergence case such a mode grew from 0.02 to 0.5 C_s in three
        # τ₀ with μ_res ≈ 10⁻³ there. A floor of a few percent of the cap damps
        # it at rate Cmin Δ c (π/Δ)² ≈ 7/τ₀ for Cmin = 0.03 while diffusing a
        # resolved structure by only √(Cmin Δ c t) ≈ 1 H₀ over the whole run.
        μ_floor = Cmin > zero(TT) ? Cmin*Δ*wmax : zero(TT)
        μ = max(μ, μ_floor)
        # Stability cap (:dsgs_stab_cap = stab): never more than the explicit time step integrates,
        # μ ≤ stab·Δx²/Δt with Δx the smallest LGL gap of the element. The first-order cap above grows
        # with the fast speed, and where that has grown since the time step was chosen it passes the
        # limit of the explicit scheme: with CarpenterKennedy2N54 on degree-4 elements, μ = C_max Δ c_f
        # with C_max = 0.5 is unstable from a fast CFL number of ~0.6 (viscous number 0.36), far below
        # the 1.6 of the advection alone (problems/MHD/fluxEmergenceLeake2010, README, "Time step").
        μ_stab = (stab > zero(TT) && Δgap !== nothing && Δt > zero(TT)) ? stab*Δgap[ie]*Δgap[ie]/Δt : TT(Inf)
        if μ > μ_stab
            _dsgs_stab_report(μ, μ_stab, μ_max)
            μ = μ_stab
        end
        _dsgs_record!(ratio, μ)          # running maxima over the run (_DSGS_RUN_STATS)
        # resistivity: the same μ, or (linduction) the one of the induction residuals alone
        μ_B = linduction ? max(max(zero(TT), min(μ_max, C1*Δ*Δ*_dsgs_cut(ratioB, cutoff))), μ_floor) : μ
        μ_B = min(μ_B, μ_stab)
        # (lflowcap, :dsgs_eta_flow_cap) capped at the first-order diffusivity of the frozen-in field,
        # C_max Δ ‖v‖∞,e, the flow speed alone: B is carried by v, and the fast speed of the cap above
        # is the momentum's (problems/MHD/fluxEmergenceLeake2010: at a coronal current sheet
        # C_max Δ c_f is ~10 L₀v₀, a Lundquist number of a few hundred)
        lflowcap && (μ_B = max(min(μ_B, Cmax*Δ*umax), μ_floor))

        # dynamic coefficient for u/v/w/T: ρ̄·μ with the element mean, or the
        # kinematic μ that SGS_diffusion(::DSGS_MHD) scales by the nodal ρ
        μ_dyn = lnodal_rho ? μ : ρ_el*μ

        # ρ: the user's :μ[1] times the kinematic μ (its primitive is ρ
        # itself, so ∇·(μ∇ρ) is a conservative mass diffusion). The MHD
        # cases at rest keep :μ[1] = 0; a stratified atmosphere whose
        # density drops 25× across an under-resolved transition region
        # needs it — the LGL undershoot of that contact goes below the 1e-8
        # of its light side as soon as it is displaced (fluxEmergenceSon2025).
        μ_dsgs[ie,1] = visc_coeff[1]*μ                             # ρ
        if rhosens !== nothing
            # :dsgs_rho_sensor = (a₀, a₁, C): where the density of the element has a node-to-node part —
            # the highest Legendre mode of log₁₀(ρ/ρ_e) along any of its lines, a: a contact it cannot
            # resolve, or the wiggle one leaves behind — the mass slot gets the first-order diffusivity
            # of a field carried by the flow, C Δ ‖(u, v)‖∞, ramped from a = a₀ to a₁ and held to the
            # stability limit. The residual sensor hardly sees a contact (it moves with the flow, at a
            # pressure that does not change), and with :μ[1] < 1 the density has a fraction of what it
            # sets: a row of nodes at an element face in a steep, sheared edge then loses its mass to its
            # neighbours within a minute (problems/MHD/fluxEmergenceLeake2010, README, "The density
            # sensor"). Nothing where the density is smooth or the plasma at rest.
            aw = _dsgs_logrho_mode(q, qref, connijk, pnw, ie, ngl)
            Sw = (aw - rhosens[1])/(rhosens[2] - rhosens[1])
            if Sw > zero(TT)
                μ_dsgs[ie,1] = max(μ_dsgs[ie,1], min(rhosens[3]*Δ*umax2*min(Sw, one(TT)), μ_stab))
            end
        end
        if lconserved
            # Laplacian on the CONSERVED variables (the case's user_primitives!
            # returns ρ, ρu, ρv, E, ρw, B, ψ themselves, rhs.jl drops the τ·u
            # term): one kinematic coefficient for every slot, so that an
            # isobaric contact diffuses consistently — ρ spreads, E (constant
            # across it) does not, and p stays what it was. Diffusing ρ alone
            # under a T-based energy closure had driven p negative within a
            # few τ₀ at the 25× density drop of the solar transition region.
            #
            # Coefficients by equation (Dao & Nazarov 2022, JSC 92:77, §4.4):
            # ONE kinematic ν from the max of the normalized residuals (their
            # eq. 4.8, this μ), and per equation ν on ∇ρ, μ = ρν in the
            # stress, κ = μ/Pr on ∇T, η = ν on B. In conserved variables
            # ν∇(ρu) ≈ ρν∇u and ν∇B are those already; the energy slot is
            # not: ν∇E carries the internal energy ρT/(γ(γ−1)) at ν, i.e. a
            # heat conduction κ = ρν/(γ(γ−1)), 19× Nazarov's ρν/Pr at
            # γ = 1.05, Pr = 1.
            # Energy slot. With lnazarov_energy the case splits the E
            # primitive (dsgs_split_energy above): this coefficient then
            # acts on the THERMAL part only — Dao & Nazarov's κ = ρν/Pr on
            # the residual viscosity, with the full background floor — and
            # the non-thermal part is diffused with the ρv slot's ν by
            # _expansion_visc!. Without it, ν on the whole of E.
            fE = lnazarov_energy ? γ*γm1/Pr_t : one(TT)
            μ_dsgs[ie,2] = visc_coeff[2]*μ                         # ρu
            μ_dsgs[ie,3] = visc_coeff[3]*μ                         # ρv
            μ_dsgs[ie,4] = lnazarov_energy ? visc_coeff[4]*max(fE*μ_c, μ_floor) :
                                             visc_coeff[4]*μ                       # E (thermal part if split)
            if neqs >= 5
                μ_dsgs[ie,5] = visc_coeff[5]*μ                     # ρw
            end
        else
            μ_dsgs[ie,2] = visc_coeff[2]*μ_dyn                     # ρu
            μ_dsgs[ie,3] = visc_coeff[3]*μ_dyn                     # ρv
            # κ∇T on the energy: the Fourier law κ = c_p ρν/Pr with
            # c_p = γ/(γ−1) (T = p/ρ), or Dao & Nazarov's κ = ρν/Pr
            μ_dsgs[ie,4] = lnazarov_energy ? visc_coeff[4]*μ_dyn/Pr_t :
                                             visc_coeff[4]*μ_dyn*γ/(γm1*Pr_t)   # E
            if neqs >= 5
                μ_dsgs[ie,5] = visc_coeff[5]*μ_dyn                 # ρw
            end
        end
        for ieq = 6:min(neqs,8)
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μ_B                   # B (resistivity)
        end
        if neqs >= 9
            μ_dsgs[ie,9] = visc_coeff[9]*μ                         # ψ
        end
        # A :μ multiplier above 1 (a resistivity factor, say) must not carry a slot past the stability
        # cap that μ and μ_B were held to: the cap is the explicit step's, whatever the slot. With
        # multipliers up to 1 this changes nothing. Conserved form only: every slot is kinematic there.
        if lconserved && isfinite(μ_stab)
            for ieq = 1:neqs
                μ_dsgs[ie,ieq] = min(μ_dsgs[ie,ieq], μ_stab)
            end
        end

        # Explicit physical dissipation of a visco-resistive case (:mhd_dissipation, as the 3D
        # kernel below): kinematic ν on the momentum slots (ρu, ρv, ρw; the dynamic ρ̄ν in the
        # non-conserved form without the nodal-ρ scaling) and η on the B slots, on top of the
        # DynSGS coefficient. Not on ρ, E or ψ.
        if νphys !== nothing
            νp = (lconserved || lnodal_rho) ? νphys[ie] : ρ_el*νphys[ie]
            μ_dsgs[ie,2] += νp
            μ_dsgs[ie,3] += νp
            neqs >= 5 && (μ_dsgs[ie,5] += νp)
        end
        if ηphys !== nothing
            for ieq = 6:min(neqs,8)
                μ_dsgs[ie,ieq] += ηphys[ie]
            end
        end
    end

    return nothing
end

# ================================================================================
# _dsgs_curl_resistive_2d!: divergence-preserving DynSGS resistivity in 2D
# (:dsgs_curl_resistivity).
#
# The component Laplacian ∇·(η∇B) of the conserved-form kernel does not keep the
# discrete divergence of the field: with η constant per element its strong-form,
# lumped-mass DSS divergence is as large as the tendency itself (measured on
# stretched quadrilaterals), so wherever the sensor fires on B it makes ∇·B,
# which GLM then carries away (in a low-β corona as a Lorentz force B δB/ρ).
# The ideal induction term does keep it: ∂ₜB_x = −∂_y E_z, ∂ₜB_y = ∂_x E_z is the
# DSS-averaged strong-form curl of a single-valued nodal E_z, whose discrete
# divergence vanishes identically. This routine writes the resistive part of
# the in-plane induction the same way,
#
#     ∂ₜ(B_x, B_y) = −∇ₕ×(E ẑ),      E = η j_z,   j_z = ∂_x δB_y − ∂_y δB_x,
#
# with δB = B − B_e the departure from the reference field (zero at rest), η the
# element coefficient of the B slots (DynSGS + :mhd_dissipation), and E the
# lumped-mass average of the element values η_e j_z,e at each node, summed over
# the ranks (DSS_global_RHS! on the scratch array `scr`, an npoin × neqs array
# that is zero on entry and is left zero). The element contributions ω J (−∂_y E,
# ∂_x E) are added to slots 6 and 7 of rhs_diff_el, whose own Laplacian the
# caller has switched off. For a solenoidal field and constant η this is η∇²B,
# the operator it replaces. B_z (no part in ∇·B in 2D) and the energy keep their
# Laplacians: the conserved-form Laplacian of E already carries the magnetic
# energy flux and the Ohmic heating of the resistive term to leading order.
# ================================================================================
function _dsgs_curl_resistive_2d!(rhs_diff_el::AbstractArray{TT}, scr::AbstractMatrix{TT},
                                  ηe::AbstractVector{TT}, q::AbstractMatrix{TT}, qe::AbstractMatrix,
                                  connijk::AbstractArray{TI,4}, ω::AbstractVector, dψ::AbstractMatrix,
                                  Je::AbstractArray, dξdx::AbstractArray, dξdy::AbstractArray,
                                  dηdx::AbstractArray, dηdy::AbstractArray,
                                  g_dss_cache, neqs::Int, nelem::Int, ngl::Int, npoin::Int,
                                  wall::AbstractVector{Bool}=Bool[]) where {TT<:AbstractFloat, TI<:Integer}
    fill!(scr, zero(TT))
    @inbounds for ie = 1:nelem
        η = ηe[ie]
        for l = 1:ngl, k = 1:ngl
            dBxdξ = zero(TT); dBxdη = zero(TT); dBydξ = zero(TT); dBydη = zero(TT)
            for m = 1:ngl
                ipξ = connijk[ie,m,l,1]; ipη = connijk[ie,k,m,1]
                dBxdξ += dψ[m,k]*(q[ipξ,6] - qe[ipξ,6]); dBxdη += dψ[m,l]*(q[ipη,6] - qe[ipη,6])
                dBydξ += dψ[m,k]*(q[ipξ,7] - qe[ipξ,7]); dBydη += dψ[m,l]*(q[ipη,7] - qe[ipη,7])
            end
            jz = (dBydξ*dξdx[ie,k,l] + dBydη*dηdx[ie,k,l]) - (dBxdξ*dξdy[ie,k,l] + dBxdη*dηdy[ie,k,l])
            w  = ω[k]*ω[l]*Je[ie,k,l]
            ip = connijk[ie,k,l,1]
            scr[ip,1] += w*η*jz
            scr[ip,2] += w
        end
    end
    DSS_global_RHS!(scr, g_dss_cache, neqs)
    # E = 0 on the walls (wall[ip], the nodes of the non-periodic boundary edges): a
    # conducting wall for the resistive field, as the ideal E = −u×B is at a no-slip wall.
    # With the wall values of the one-sided E kept, the operator has growing modes, the
    # fastest at the corners of the domain (its Poynting flux through the wall feeds
    # them); with E = 0 there it has none (problems/MHD/fluxEmergenceLeake2010, README,
    # "Divergence of B"). The update is still the curl of a nodal scalar: ∇·B is kept.
    lwall = length(wall) == npoin
    @inbounds for ip = 1:npoin
        scr[ip,1] = (scr[ip,2] > zero(TT) && !(lwall && wall[ip])) ? scr[ip,1]/scr[ip,2] : zero(TT)
    end
    @inbounds for ie = 1:nelem
        for l = 1:ngl, k = 1:ngl
            dEdξ = zero(TT); dEdη = zero(TT)
            for m = 1:ngl
                dEdξ += dψ[m,k]*scr[connijk[ie,m,l,1],1]
                dEdη += dψ[m,l]*scr[connijk[ie,k,m,1],1]
            end
            dEdx = dEdξ*dξdx[ie,k,l] + dEdη*dηdx[ie,k,l]
            dEdy = dEdξ*dξdy[ie,k,l] + dEdη*dηdy[ie,k,l]
            w = ω[k]*ω[l]*Je[ie,k,l]
            rhs_diff_el[ie,k,l,6] -= w*dEdy
            rhs_diff_el[ie,k,l,7] += w*dEdx
        end
    end
    fill!(scr, zero(TT))
    return nothing
end

# ================================================================================
# _dsgs_energy_consistent_2d!: the energy slot of the energy-consistent DynSGS-MHD
# (:dsgs_thermal_energy, dsgs_thermal_energy above), 2D conserved element form.
#
# rhs_diff_el holds the element contributions (×ω J) of every slot's DynSGS term, the E
# slot's being the diffusion of the thermal energy departure. At each element node this
# adds to the E slot the energy those terms move into or out of the kinetic, magnetic
# and ψ energies,
#
#     W = u·R_ρu − ½|u|² R_ρ + B·R_B + ψ R_ψ,
#
# which the pressure p = (γ−1)(E − ½ρ|u|² − ½|B|² − ½ψ²) then does not see (u, B, ψ are
# nodal, so the DSS sum of the element products is the product of the assembled rates),
# and the heat they dissipate, ω J Q with
#
#     Q = max(0, ρ_e Σ_i μ_i ∇m̃_i·∇u_i) + η_⊥ j_z(δB)² + η_z |∇δBz|² + μ_ψ |∇ψ|²,
#
# m̃ = ρu/ρ_e (the reference-weighted momentum primitive), δB = B − B_e, j_z = ∂δBy/∂x −
# ∂δBx/∂y (the curl form, :dsgs_curl_resistivity; η|∇δBx|² + η|∇δBy|² for the component
# Laplacian). Every term of Q is ≥ 0, so the DynSGS changes p only by diffusing the
# internal energy and by heating. Total energy is conserved to the discretization: the
# momentum part exactly where the viscous term is not clipped, the field part up to
# ∫η ∇B_e:∇δB, a boundary term for a potential reference field. Explicit ν, η
# (:mhd_dissipation, :mhd_anomalous_eta) ride in μ_dsgs, so their heating is included.
# :dsgs_heating (dsgs_heat_factor, dsgs_heat_shock, dsgs_heat_viscous above) scales Q or keeps
# only its shock-viscosity and explicit parts, or its viscous and explicit parts; νphys, ηphys
# are those explicit coefficients.
# ================================================================================
function _dsgs_energy_consistent_2d!(rhs_diff_el::AbstractArray{TT}, μ_dsgs::AbstractMatrix{TT},
                                     q::AbstractMatrix{TT}, qe::AbstractMatrix,
                                     connijk::AbstractArray{TI,4}, ω::AbstractVector, dψ::AbstractMatrix,
                                     Je::AbstractArray, dξdx::AbstractArray, dξdy::AbstractArray,
                                     dηdx::AbstractArray, dηdy::AbstractArray,
                                     nelem::Int, ngl::Int, lcurlB::Bool;
                                     νphys::Union{Nothing,AbstractVector}=nothing,
                                     ηphys::Union{Nothing,AbstractVector}=nothing,
                                     lvel::Bool=false,
                                     μstab::Union{Nothing,AbstractVector}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    fheat  = TT(dsgs_heat_factor[])
    lshock = dsgs_heat_shock[]
    lvisc  = dsgs_heat_viscous[]
    lnode  = lvel && μstab !== nothing
    @inbounds for ie = 1:nelem
        μu = μ_dsgs[ie,2]; μv = μ_dsgs[ie,3]; μw = μ_dsgs[ie,5]
        ηx = μ_dsgs[ie,6]; ηy = μ_dsgs[ie,7]; ηz = μ_dsgs[ie,8]; μψ = μ_dsgs[ie,9]
        # (lvel, :dsgs_velocity_viscosity: the momentum is diffused with the mass slot's coefficient μ_ρ and
        # the rest of the viscosity is the stress ρ_e s_min (μ − μ_ρ)₊ ∇v, _dsgs_velocity_viscosity_2d! below)
        smin = lvel ? _dsgs_smin_2d(q, qe, connijk, ie, ngl) : one(TT)
        μρ   = lvel ? μ_dsgs[ie,1] : zero(TT)
        # (:dsgs_velocity_weight => "node": the stress weighs node q with ρ_e min(s_q, h s_min), as the kernel below)
        scap = lnode ? _dsgs_scap(smin, max(μu - μρ, μv - μρ, μw - μρ, zero(TT)), μρ, TT(μstab[ie])) : smin
        # the explicit ν, η riding in μ_dsgs (dsgs_heat_shock: they heat, the DynSGS part by compression only)
        νp = (lshock && νphys !== nothing) ? TT(νphys[ie]) : zero(TT)
        ηp = ((lshock || lvisc) && ηphys !== nothing) ? TT(ηphys[ie]) : zero(TT)
        for l = 1:ngl, k = 1:ngl
            # element-local ξ and η derivatives of u, m̃ = ρu/ρ_e, δB and ψ at node (k, l)
            duξ = zero(TT); duη = zero(TT); dvξ = zero(TT); dvη = zero(TT); dwξ = zero(TT); dwη = zero(TT)
            dmuξ = zero(TT); dmuη = zero(TT); dmvξ = zero(TT); dmvη = zero(TT); dmwξ = zero(TT); dmwη = zero(TT)
            dbxξ = zero(TT); dbxη = zero(TT); dbyξ = zero(TT); dbyη = zero(TT); dbzξ = zero(TT); dbzη = zero(TT)
            dpξ = zero(TT); dpη = zero(TT)
            for m = 1:ngl
                aξ = dψ[m,k]; aη = dψ[m,l]
                iξ = connijk[ie,m,l,1]; iη = connijk[ie,k,m,1]
                rξ = one(TT)/q[iξ,1]; rη = one(TT)/q[iη,1]
                eξ = one(TT)/qe[iξ,1]; eη = one(TT)/qe[iη,1]
                duξ += aξ*q[iξ,2]*rξ; duη += aη*q[iη,2]*rη
                dvξ += aξ*q[iξ,3]*rξ; dvη += aη*q[iη,3]*rη
                dwξ += aξ*q[iξ,5]*rξ; dwη += aη*q[iη,5]*rη
                dmuξ += aξ*q[iξ,2]*eξ; dmuη += aη*q[iη,2]*eη
                dmvξ += aξ*q[iξ,3]*eξ; dmvη += aη*q[iη,3]*eη
                dmwξ += aξ*q[iξ,5]*eξ; dmwη += aη*q[iη,5]*eη
                dbxξ += aξ*(q[iξ,6] - qe[iξ,6]); dbxη += aη*(q[iη,6] - qe[iη,6])
                dbyξ += aξ*(q[iξ,7] - qe[iξ,7]); dbyη += aη*(q[iη,7] - qe[iη,7])
                dbzξ += aξ*(q[iξ,8] - qe[iξ,8]); dbzη += aη*(q[iη,8] - qe[iη,8])
                dpξ  += aξ*(q[iξ,9] - qe[iξ,9]); dpη  += aη*(q[iη,9] - qe[iη,9])
            end
            ξx = dξdx[ie,k,l]; ξy = dξdy[ie,k,l]; ηxk = dηdx[ie,k,l]; ηyk = dηdy[ie,k,l]
            dudx = duξ*ξx + duη*ηxk;    dudy = duξ*ξy + duη*ηyk
            dvdx = dvξ*ξx + dvη*ηxk;    dvdy = dvξ*ξy + dvη*ηyk
            dwdx = dwξ*ξx + dwη*ηxk;    dwdy = dwξ*ξy + dwη*ηyk
            dmudx = dmuξ*ξx + dmuη*ηxk; dmudy = dmuξ*ξy + dmuη*ηyk
            dmvdx = dmvξ*ξx + dmvη*ηxk; dmvdy = dmvξ*ξy + dmvη*ηyk
            dmwdx = dmwξ*ξx + dmwη*ηxk; dmwdy = dmwξ*ξy + dmwη*ηyk
            dbxdx = dbxξ*ξx + dbxη*ηxk; dbxdy = dbxξ*ξy + dbxη*ηyk
            dbydx = dbyξ*ξx + dbyη*ηxk; dbydy = dbyξ*ξy + dbyη*ηyk
            dbzdx = dbzξ*ξx + dbzη*ηxk; dbzdy = dbzξ*ξy + dbzη*ηyk
            dpdx  = dpξ*ξx + dpη*ηxk;   dpdy  = dpξ*ξy + dpη*ηyk
            ip  = connijk[ie,k,l,1]
            ρe  = TT(qe[ip,1])
            if lvel
                # what the two terms dissipate: (ρ μ_ρ + ρ_e s_min (μ − μ_ρ)₊) |∇v|², never negative
                # (lnode: ρ_e min(s, h s_min) for ρ_e s_min)
                ρe = lnode ? ρe*min(q[ip,1]/ρe, scap) : ρe*smin
                dmudx = dudx; dmudy = dudy; dmvdx = dvdx; dmvdy = dvdy; dmwdx = dwdx; dmwdy = dwdy
                gu = dudx*dudx + dudy*dudy; gv = dvdx*dvdx + dvdy*dvdy; gw = dwdx*dwdx + dwdy*dwdy
                Dm = q[ip,1]*μρ*(gu + gv + gw) +
                     ρe*(max(μu - μρ, zero(TT))*gu + max(μv - μρ, zero(TT))*gv + max(μw - μρ, zero(TT))*gw)
            else
                Dm = ρe*(μu*(dudx*dmudx + dudy*dmudy) + μv*(dvdx*dmvdx + dvdy*dmvdy) +
                         μw*(dwdx*dmwdx + dwdy*dmwdy))
            end
            jz  = dbydx - dbxdy
            QB  = lcurlB ? ηx*jz*jz : ηx*(dbxdx*dbxdx + dbxdy*dbxdy) + ηy*(dbydx*dbydx + dbydy*dbydy)
            ρ   = q[ip,1]; u = q[ip,2]/ρ; v = q[ip,3]/ρ; w = q[ip,5]/ρ
            if lshock
                # (lvel: the explicit ν is part of the stress on the velocity gradient, as far as μ − μ_ρ holds it)
                νe  = lvel ? min(νp, max(μu - μρ, zero(TT))) : νp
                Dp  = max(ρe*νe*((dudx*dmudx + dudy*dmudy) + (dvdx*dmvdx + dvdy*dmvdy) + (dwdx*dmwdx + dwdy*dmwdy)), zero(TT))
                QBp = (lcurlB ? ηp*jz*jz : ηp*(dbxdx*dbxdx + dbxdy*dbxdy + dbydx*dbydx + dbydy*dbydy)) +
                      ηp*(dbzdx*dbzdx + dbzdy*dbzdy)
                dv  = min(dudx + dvdy, zero(TT))
                wsh = lvel ? ρ*μρ + ρe*max(μu - μρ - νe, zero(TT)) : ρ*max(μu - νp, zero(TT))
                Q   = Dp + QBp + min(wsh*dv*dv, max(max(Dm, zero(TT)) - Dp, zero(TT)))
            elseif lvisc
                # all the viscous dissipation (DynSGS and explicit ν), and the explicit η's Ohmic heat
                QBp = (lcurlB ? ηp*jz*jz : ηp*(dbxdx*dbxdx + dbxdy*dbxdy + dbydx*dbydx + dbydy*dbydy)) +
                      ηp*(dbzdx*dbzdx + dbzdy*dbzdy)
                Q   = max(Dm, zero(TT)) + QBp
            else
                Q   = fheat*(max(Dm, zero(TT)) + QB + ηz*(dbzdx*dbzdx + dbzdy*dbzdy) + μψ*(dpdx*dpdx + dpdy*dpdy))
            end
            W   = u*rhs_diff_el[ie,k,l,2] + v*rhs_diff_el[ie,k,l,3] + w*rhs_diff_el[ie,k,l,5] -
                  TT(0.5)*(u*u + v*v + w*w)*rhs_diff_el[ie,k,l,1] +
                  q[ip,6]*rhs_diff_el[ie,k,l,6] + q[ip,7]*rhs_diff_el[ie,k,l,7] +
                  q[ip,8]*rhs_diff_el[ie,k,l,8] + q[ip,9]*rhs_diff_el[ie,k,l,9]
            rhs_diff_el[ie,k,l,4] += W + ω[k]*ω[l]*Je[ie,k,l]*Q
        end
    end
    return nothing
end

# ================================================================================
# _dsgs_energy_consistent_3d!: the same energy slot in 3D (:dsgs_thermal_energy with the 3D
# conserved element form and the reference weight, :dsgs_ref_weight), for the 3D Leake cases.
# rhs_diff_el[ie,i,j,k,s] holds the element contributions of every slot's DynSGS term (and of
# the explicit ν, η riding in μ_dsgs), the E slot's being the diffusion of the thermal energy
# departure; this adds, node by node,
#
#     W = u·R_ρu − ½|u|² R_ρ + B·R_B + ψ R_ψ      and      ω J Q,
#
#     Q = max(0, ρ_e Σ_i μ_i ∇m̃_i·∇u_i) + Σ_c η_c |∇δB_c|² + μ_ψ |∇δψ|²
#
# (m̃ = ρu/ρ_e; the B slots are component Laplacians in 3D, so their heat is the gradient
# form). With :dsgs_heating => "shock" the explicit ν and η heat in full, the DynSGS viscosity
# only where the flow is compressed and the DynSGS resistivity not at all; with "viscous" all the
# viscous dissipation and the explicit η heat, the DynSGS resistivity not at all (2D, above).
# ================================================================================
# x, y, z derivatives of field f at element node (ie, i, j, k) from its ξ, η, ζ derivatives
@inline function _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, f, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
    @inbounds a = Fξ[ie,i,j,k,f]; @inbounds b = Fη[ie,i,j,k,f]; @inbounds c = Fζ[ie,i,j,k,f]
    return (a*ξx + b*hx + c*zx, a*ξy + b*hy + c*zy, a*ξz + b*hz + c*zz)
end

# Buffers of _dsgs_energy_consistent_3d!, kept between calls (one set per element count and type).
const _DSGS_E3D_BUF = Ref{Any}(nothing)

function _dsgs_energy_consistent_3d!(rhs_diff_el::AbstractArray{TT}, μ_dsgs::AbstractMatrix{TT},
                                     q::AbstractMatrix{TT}, qe::AbstractMatrix,
                                     connijk::AbstractArray{TI,4}, ω::AbstractVector, dψ::AbstractMatrix,
                                     Je::AbstractArray,
                                     dξdx::AbstractArray, dξdy::AbstractArray, dξdz::AbstractArray,
                                     dηdx::AbstractArray, dηdy::AbstractArray, dηdz::AbstractArray,
                                     dζdx::AbstractArray, dζdy::AbstractArray, dζdz::AbstractArray,
                                     nelem::Int, ngl::Int;
                                     νphys::Union{Nothing,AbstractVector}=nothing,
                                     ηphys::Union{Nothing,AbstractVector}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    fheat  = TT(dsgs_heat_factor[])
    lshock = dsgs_heat_shock[]
    lvisc  = dsgs_heat_viscous[]
    NF = 10   # u, v, w, m̃u, m̃v, m̃w (ρu/ρ_e …), δBx, δBy, δBz, δψ at every element node
    # The element arrays of this code have the element index fastest ([ie, i, j, k]): every loop below runs
    # over the elements innermost, so that those arrays are read in order (the kernel is bound by memory).
    b = _DSGS_E3D_BUF[]
    if b === nothing || size(b[1]) != (nelem, ngl, ngl, ngl, NF) || eltype(b[1]) != TT
        b = (zeros(TT, nelem, ngl, ngl, ngl, NF), zeros(TT, nelem, ngl, ngl, ngl, NF),
             zeros(TT, nelem, ngl, ngl, ngl, NF), zeros(TT, nelem, ngl, ngl, ngl, NF))
        _DSGS_E3D_BUF[] = b
    end
    F  = b[1]::Array{TT,5}; Fξ = b[2]::Array{TT,5}; Fη = b[3]::Array{TT,5}; Fζ = b[4]::Array{TT,5}
    @inbounds for k = 1:ngl, j = 1:ngl, i = 1:ngl
        for ie = 1:nelem
            ip = connijk[ie,i,j,k]
            r = one(TT)/q[ip,1]; e = one(TT)/TT(qe[ip,1])
            F[ie,i,j,k,1] = q[ip,2]*r; F[ie,i,j,k,2] = q[ip,3]*r; F[ie,i,j,k,3] = q[ip,5]*r
            F[ie,i,j,k,4] = q[ip,2]*e; F[ie,i,j,k,5] = q[ip,3]*e; F[ie,i,j,k,6] = q[ip,5]*e
            F[ie,i,j,k,7] = q[ip,6] - TT(qe[ip,6]); F[ie,i,j,k,8] = q[ip,7] - TT(qe[ip,7])
            F[ie,i,j,k,9] = q[ip,8] - TT(qe[ip,8]); F[ie,i,j,k,10] = q[ip,9] - TT(qe[ip,9])
        end
    end
    # ξ, η, ζ derivatives (the derivative at node i is Σ_m dψ[m,i] f[m], as in the 2D kernel)
    fill!(Fξ, zero(TT)); fill!(Fη, zero(TT)); fill!(Fζ, zero(TT))
    @inbounds for f = 1:NF, k = 1:ngl, j = 1:ngl, i = 1:ngl, m = 1:ngl
        a = dψ[m,i]; bη = dψ[m,j]; c = dψ[m,k]
        @simd for ie = 1:nelem
            Fξ[ie,i,j,k,f] += a*F[ie,m,j,k,f]
            Fη[ie,i,j,k,f] += bη*F[ie,i,m,k,f]
            Fζ[ie,i,j,k,f] += c*F[ie,i,j,m,f]
        end
    end
    @inbounds for k = 1:ngl, j = 1:ngl, i = 1:ngl
        wq = ω[i]*ω[j]*ω[k]
        for ie = 1:nelem
            ξx = dξdx[ie,i,j,k]; ξy = dξdy[ie,i,j,k]; ξz = dξdz[ie,i,j,k]
            hx = dηdx[ie,i,j,k]; hy = dηdy[ie,i,j,k]; hz = dηdz[ie,i,j,k]
            zx = dζdx[ie,i,j,k]; zy = dζdy[ie,i,j,k]; zz = dζdz[ie,i,j,k]
            # x, y, z derivatives of the fields (_dsgs_g3: no closures here, they box)
            g1 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 1, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            g2 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 2, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            g3 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 3, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            g4 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 4, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            g5 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 5, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            g6 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 6, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            b1 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 7, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            b2 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 8, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            b3 = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 9, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
            g1x = g1[1]; g2y = g2[2]; g3z = g3[3]
            d14 = g1[1]*g4[1] + g1[2]*g4[2] + g1[3]*g4[3]          # ∇u·∇m̃u
            d25 = g2[1]*g5[1] + g2[2]*g5[2] + g2[3]*g5[3]
            d36 = g3[1]*g6[1] + g3[2]*g6[2] + g3[3]*g6[3]
            gb1 = b1[1]*b1[1] + b1[2]*b1[2] + b1[3]*b1[3]
            gb2 = b2[1]*b2[1] + b2[2]*b2[2] + b2[3]*b2[3]
            gb3 = b3[1]*b3[1] + b3[2]*b3[2] + b3[3]*b3[3]
            μu = μ_dsgs[ie,2]; μv = μ_dsgs[ie,3]; μw = μ_dsgs[ie,5]
            ip = connijk[ie,i,j,k]
            ρe = TT(qe[ip,1])
            Dm = ρe*(μu*d14 + μv*d25 + μw*d36)
            ρ  = q[ip,1]; u = q[ip,2]/ρ; v = q[ip,3]/ρ; w = q[ip,5]/ρ
            if lshock
                νp  = νphys !== nothing ? TT(νphys[ie]) : zero(TT)
                ηp  = ηphys !== nothing ? TT(ηphys[ie]) : zero(TT)
                Dp  = max(ρe*νp*(d14 + d25 + d36), zero(TT))
                QBp = ηp*(gb1 + gb2 + gb3)
                dv  = min(g1x + g2y + g3z, zero(TT))          # ∇·v where compressed
                wsh = ρ*max(μu - νp, zero(TT))
                Q   = Dp + QBp + min(wsh*dv*dv, max(max(Dm, zero(TT)) - Dp, zero(TT)))
            elseif lvisc
                # all the viscous dissipation (DynSGS and explicit ν), and the explicit η's Ohmic heat
                ηp  = ηphys !== nothing ? TT(ηphys[ie]) : zero(TT)
                Q   = max(Dm, zero(TT)) + ηp*(gb1 + gb2 + gb3)
            else
                gp  = _dsgs_g3(Fξ, Fη, Fζ, ie, i, j, k, 10, ξx, ξy, ξz, hx, hy, hz, zx, zy, zz)
                Q   = fheat*(max(Dm, zero(TT)) + μ_dsgs[ie,6]*gb1 + μ_dsgs[ie,7]*gb2 + μ_dsgs[ie,8]*gb3 +
                             μ_dsgs[ie,9]*(gp[1]*gp[1] + gp[2]*gp[2] + gp[3]*gp[3]))
            end
            W = u*rhs_diff_el[ie,i,j,k,2] + v*rhs_diff_el[ie,i,j,k,3] + w*rhs_diff_el[ie,i,j,k,5] -
                TT(0.5)*(u*u + v*v + w*w)*rhs_diff_el[ie,i,j,k,1] +
                q[ip,6]*rhs_diff_el[ie,i,j,k,6] + q[ip,7]*rhs_diff_el[ie,i,j,k,7] +
                q[ip,8]*rhs_diff_el[ie,i,j,k,8] + q[ip,9]*rhs_diff_el[ie,i,j,k,9]
            rhs_diff_el[ie,i,j,k,4] += W + wq*Je[ie,i,j,k]*Q
        end
    end
    return nothing
end

# ================================================================================
# _dsgs_velocity_viscosity_2d!: the DynSGS viscosity on the VELOCITY (:dsgs_velocity_viscosity),
# 2D conserved element form with the reference weight (:dsgs_conserved, :dsgs_ref_weight).
#
# The conserved form diffuses the momentum as every other slot, ∇·(ρ_e μ ∇(ρv/ρ_e)). With
# s = ρ/ρ_e that is
#
#     ∇·(ρ_e μ ∇(s v)) = ∇·(ρ μ ∇v) + ∇·(v ρ_e μ ∇s) ,
#
# a viscous stress on the velocity gradient and the momentum of a mass flux ρ_e μ ∇s: a
# viscosity only where the mass slot diffuses with the same coefficient (Guermond & Popov,
# SIAM J. Appl. Math. 74:284, 2014: the mass flux f of the regularization carries f ⊗ v, and
# only then is the velocity of a uniform flow left alone). Where the mass coefficient μ_ρ is
# smaller (:μ[1] < 1, and the explicit ν of :mhd_dissipation, which has none), the difference
# is momentum taken out of dense plasma that moves through thin plasma, with no mass to go
# with it: the operator relaxes ρv/ρ_e, not v, and a sheet of thickness δ, 10³ times denser
# than what it falls through, is braked at ~ μ|v|/δ². In problems/MHD/fluxEmergenceLeake2010
# (REF 4, :μ[1] = 0.1) that is the force on the cold plasma that the emerging field lifts
# into the corona: on its steep field lines, at 1160 s, the diffusion terms carry 1.24 times
# its weight along the field, the stress on the velocity gradient -1.42 of it, the pressure
# none, and it slides down at 6.5 km/s where free fall gives 50 (tools/plot_leake2010.py
# drain). It is compressed and heated there until its own pressure holds it, and the dome it
# loads stops at 9 Mm (the erratum's: 13 Mm); whether removing this force lets it drain is
# what the option is for (the case's README, "The viscosity on the velocity").
#
# This kernel REPLACES the element contributions of ρu, ρv, ρw by those of
#
#     R_ρv = ∇·(ρ_e μ_ρ ∇(ρv/ρ_e)) + ∇·(ρ_e s_min (μ − μ_ρ)₊ ∇v) ,
#
# the diffusion of the momentum with the MASS slot's coefficient (μ_dsgs[:,1]) — the momentum
# of the mass that slot diffuses, with the stress ρ μ_ρ ∇v that belongs to it — and the rest
# of the viscosity as a stress on the velocity gradient. A velocity uniform across any
# density contrast is then left alone to round-off (the first term is v R_ρ node by node, the
# second zero), whatever the two coefficients are. Both terms are diffusions with a
# non-negative coefficient, which the two obvious alternatives are not:
#   - the stress with the density of each quadrature node, ρ (μ − μ_ρ) ∇v, relaxes a light
#     node beside a dense one at μ ρ_dense/ρ_light, past the explicit limit that the
#     coefficient was capped for (:dsgs_stab_cap) wherever the contrast across an element
#     exceeds ~2; hence ρ_e s_min, s_min the smallest ρ/ρ_e of the element, with which no node
#     is diffused faster than by the operator this replaces (in an atmosphere that is the
#     reference's, s = 1, it is ρ μ ∇v exactly);
#   - the mass flux written by itself, ∇·(v F_ρ) + ∇·(ρ_e s_min μ ∇v), is the above with the
#     stress coefficient ρ_e s_min μ − ρ μ_ρ, negative at the dense nodes of an element whose
#     contrast exceeds μ/μ_ρ: a blob 10³ times the coronal density went non-finite at its
#     edge in 33 s (REF 1) that way.
# The price is a weaker stress where the density jumps inside an element. What the two
# terms dissipate is (ρ μ_ρ + ρ_e s_min (μ − μ_ρ)₊) |∇v|² ≥ 0, which
# _dsgs_energy_consistent_2d!(lvel = true) returns as heat. Called after the generic
# assembly and before the energy slot, which reads the rates this leaves.
#
# `μstab` (:dsgs_velocity_weight => "node"; the element's stability limit stab·Δx²/Δt of
# :dsgs_stab_cap): the stress weight of quadrature node q is ρ_e min(s_q, h s_min) instead of
# ρ_e s_min, with h = max(1, (μ_stab − μ_ρ)/(μ − μ_ρ)₊): each node's own density, held to what
# the element's lightest node can take at the stability limit. s_min spends none of the
# margin between the coefficient and that limit (a factor 20–600 where the DynSGS is not on
# its cap): one node drained to the floor inside plasma 300 times denser takes the stress of
# the elements that share it down 300-fold, for the dense nodes too, and the heat of what is
# left, uniform per volume, goes per unit mass to the light node. With the node's weight the
# stress is ρ(μ − μ_ρ)∇v wherever the contrast across the element is below h, the heat per unit
# mass is the same at every node there, and the light node is relaxed towards its neighbours at
# no more than μ_stab; no node is diffused faster than the limit the coefficient is capped
# for. In problems/MHD/fluxEmergenceLeake2010 (README, "The viscosity on the velocity") the
# elements of the drained dome that hold a node below the reference density had a stress
# coefficient 65 times smaller than the others and held the rows of its density maps.
#
# `check`: the mass slot's contributions are rebuilt from μ_ρ ρ_e ∇((ρ − ρ_e)/ρ_e) and
# compared with what the generic assembly left in rhs_diff_el[:,:,:,1], and in the elements
# where ρ/ρ_e is uniform to 10⁻¹² (there the two forms are one operator) the new momentum
# contributions with the ones they replace; returns the largest difference and the largest
# contribution of each (rhs.jl checks them once per run, _DSGS_VELVISC_CHECKED: a case whose
# user_primitives! or weights are not the reference-weighted ones this kernel assumes stops
# there).
# ================================================================================
const _DSGS_VELVISC_CHECKED = Ref{Bool}(false)
const _DSGS_VELVISC_TRIES   = Ref{Int}(0)      # calls made in check mode (a rank with no mass flux gives up after 200)
@inline function _dsgs_smin_2d(q::AbstractMatrix{TT}, qe::AbstractMatrix, connijk::AbstractArray{TI,4},
                               ie::Int, ngl::Int) where {TT<:AbstractFloat, TI<:Integer}
    smin = typemax(TT)
    @inbounds for l = 1:ngl, k = 1:ngl
        ip = connijk[ie,k,l,1]
        smin = min(smin, q[ip,1]/TT(qe[ip,1]))
    end
    return smin
end
# :dsgs_velocity_weight => "node": the largest ρ/ρ_e a node is weighed with in the stress of an
# element whose smallest is s_min, h s_min with h = max(1, (μ_stab − μ_ρ)/μ′), μ′ = (μ − μ_ρ)₊ the
# largest stress coefficient of the element: the lightest node is then relaxed at μ_ρ + h μ′ ≤ μ_stab
@inline function _dsgs_scap(smin::TT, μs::TT, μρ::TT, μst::TT) where {TT<:AbstractFloat}
    μs > zero(TT) || return typemax(TT)
    return smin*max(one(TT), (μst - μρ)/μs)
end

function _dsgs_velocity_viscosity_2d!(rhs_diff_el::AbstractArray{TT}, μ_dsgs::AbstractMatrix{TT},
                                      q::AbstractMatrix{TT}, qe::AbstractMatrix,
                                      connijk::AbstractArray{TI,4}, ω::AbstractVector, dψ::AbstractMatrix,
                                      Je::AbstractArray, dξdx::AbstractArray, dξdy::AbstractArray,
                                      dηdx::AbstractArray, dηdy::AbstractArray,
                                      nelem::Int, ngl::Int; check::Bool=false,
                                      μstab::Union{Nothing,AbstractVector}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    errmax = zero(TT); refmax = zero(TT); errs = zero(TT); refs = zero(TT)
    chk = check ? zeros(TT, ngl, ngl) : zeros(TT, 0, 0)
    old = check ? zeros(TT, ngl, ngl, 3) : zeros(TT, 0, 0, 0)
    lnode = μstab !== nothing
    @inbounds for ie = 1:nelem
        μρ = μ_dsgs[ie,1]
        μu = max(μ_dsgs[ie,2] - μρ, zero(TT)); μv = max(μ_dsgs[ie,3] - μρ, zero(TT)); μw = max(μ_dsgs[ie,5] - μρ, zero(TT))
        smin = _dsgs_smin_2d(q, qe, connijk, ie, ngl)
        # (lnode) the largest ρ/ρ_e the stress may weigh a node with: h s_min
        scap = lnode ? _dsgs_scap(smin, max(μu, μv, μw), μρ, TT(μstab[ie])) : smin
        if check
            for l = 1:ngl, k = 1:ngl
                old[k,l,1] = rhs_diff_el[ie,k,l,2]; old[k,l,2] = rhs_diff_el[ie,k,l,3]; old[k,l,3] = rhs_diff_el[ie,k,l,5]
            end
            fill!(chk, zero(TT))
        end
        for l = 1:ngl, k = 1:ngl
            rhs_diff_el[ie,k,l,2] = zero(TT); rhs_diff_el[ie,k,l,3] = zero(TT); rhs_diff_el[ie,k,l,5] = zero(TT)
        end
        for l = 1:ngl, k = 1:ngl
            # element-local ξ and η derivatives at node (k, l) of the velocity (u, v, w), of the momentum
            # m̃ = ρv/ρ_e and (check) of (ρ − ρ_e)/ρ_e
            duξ = zero(TT); duη = zero(TT); dvξ = zero(TT); dvη = zero(TT); dwξ = zero(TT); dwη = zero(TT)
            dmuξ = zero(TT); dmuη = zero(TT); dmvξ = zero(TT); dmvη = zero(TT); dmwξ = zero(TT); dmwη = zero(TT)
            dsξ = zero(TT); dsη = zero(TT)
            for m = 1:ngl
                aξ = dψ[m,k]; aη = dψ[m,l]
                iξ = connijk[ie,m,l,1]; iη = connijk[ie,k,m,1]
                rξ = one(TT)/q[iξ,1]; rη = one(TT)/q[iη,1]
                eξ = one(TT)/TT(qe[iξ,1]); eη = one(TT)/TT(qe[iη,1])
                duξ += aξ*q[iξ,2]*rξ; duη += aη*q[iη,2]*rη
                dvξ += aξ*q[iξ,3]*rξ; dvη += aη*q[iη,3]*rη
                dwξ += aξ*q[iξ,5]*rξ; dwη += aη*q[iη,5]*rη
                dmuξ += aξ*q[iξ,2]*eξ; dmuη += aη*q[iη,2]*eη
                dmvξ += aξ*q[iξ,3]*eξ; dmvη += aη*q[iη,3]*eη
                dmwξ += aξ*q[iξ,5]*eξ; dmwη += aη*q[iη,5]*eη
                if check
                    dsξ += aξ*(q[iξ,1] - TT(qe[iξ,1]))*eξ; dsη += aη*(q[iη,1] - TT(qe[iη,1]))*eη
                end
            end
            ξx = dξdx[ie,k,l]; ξy = dξdy[ie,k,l]; ηxk = dηdx[ie,k,l]; ηyk = dηdy[ie,k,l]
            ip  = connijk[ie,k,l,1]
            ρe  = TT(qe[ip,1])
            cm  = μρ*ρe                    # the momentum with the mass slot's coefficient
            cs  = lnode ? ρe*min(q[ip,1]/ρe, scap) : ρe*smin      # the stress on the velocity gradient
            ωJ  = ω[k]*ω[l]*Je[ie,k,l]
            fx = cm*(dmuξ*ξx + dmuη*ηxk) + cs*μu*(duξ*ξx + duη*ηxk); fy = cm*(dmuξ*ξy + dmuη*ηyk) + cs*μu*(duξ*ξy + duη*ηyk)
            aξu = (ξx*fx + ξy*fy)*ωJ; aηu = (ηxk*fx + ηyk*fy)*ωJ
            fx = cm*(dmvξ*ξx + dmvη*ηxk) + cs*μv*(dvξ*ξx + dvη*ηxk); fy = cm*(dmvξ*ξy + dmvη*ηyk) + cs*μv*(dvξ*ξy + dvη*ηyk)
            aξv = (ξx*fx + ξy*fy)*ωJ; aηv = (ηxk*fx + ηyk*fy)*ωJ
            fx = cm*(dmwξ*ξx + dmwη*ηxk) + cs*μw*(dwξ*ξx + dwη*ηxk); fy = cm*(dmwξ*ξy + dmwη*ηyk) + cs*μw*(dwξ*ξy + dwη*ηyk)
            aξw = (ξx*fx + ξy*fy)*ωJ; aηw = (ηxk*fx + ηyk*fy)*ωJ
            for i = 1:ngl
                hξ = dψ[i,k]; hη = dψ[i,l]
                rhs_diff_el[ie,i,l,2] -= hξ*aξu; rhs_diff_el[ie,k,i,2] -= hη*aηu
                rhs_diff_el[ie,i,l,3] -= hξ*aξv; rhs_diff_el[ie,k,i,3] -= hη*aηv
                rhs_diff_el[ie,i,l,5] -= hξ*aξw; rhs_diff_el[ie,k,i,5] -= hη*aηw
            end
            if check
                Fx = cm*(dsξ*ξx + dsη*ηxk); Fy = cm*(dsξ*ξy + dsη*ηyk)          # the mass slot's flux
                aξ1 = (ξx*Fx + ξy*Fy)*ωJ; aη1 = (ηxk*Fx + ηyk*Fy)*ωJ
                for i = 1:ngl
                    chk[i,l] -= dψ[i,k]*aξ1; chk[k,i] -= dψ[i,l]*aη1
                end
            end
        end
        if check
            smax = zero(TT)
            for l = 1:ngl, k = 1:ngl
                errmax = max(errmax, abs(chk[k,l] - rhs_diff_el[ie,k,l,1]))
                refmax = max(refmax, abs(rhs_diff_el[ie,k,l,1]))
                ip = connijk[ie,k,l,1]
                smax = max(smax, q[ip,1]/TT(qe[ip,1]))
            end
            # ρ/ρ_e uniform in the element and μ ≥ μ_ρ: the two forms are one operator
            if smax - smin <= TT(1.0e-12)*smin && min(μ_dsgs[ie,2], μ_dsgs[ie,3], μ_dsgs[ie,5]) >= μρ
                for l = 1:ngl, k = 1:ngl
                    errs = max(errs, abs(rhs_diff_el[ie,k,l,2] - old[k,l,1]), abs(rhs_diff_el[ie,k,l,3] - old[k,l,2]),
                               abs(rhs_diff_el[ie,k,l,5] - old[k,l,3]))
                    refs = max(refs, abs(old[k,l,1]), abs(old[k,l,2]), abs(old[k,l,3]))
                end
            end
        end
    end
    return errmax, refmax, errs, refs
end

# ================================================================================
# _mhd_anomalous_eta_2d!: current-dependent (anomalous) magnetic diffusivity
#
#     η = η₀ max(0, |j|/j_crit − 1),     j = ∇×B,
#
# per element, with |j| the largest nodal value of the element (2D: ∂/∂z = 0,
# j = (∂B_z/∂y, −∂B_z/∂x, ∂B_y/∂x − ∂B_x/∂y)), ADDED to ηe. The ion-acoustic
# anomalous resistivity of Leake, Linton & Antiochos (ApJ 722:550, 2010, Eqs.
# 7-8; problems/MHD/fluxEmergenceLeake2010), written as a diffusivity: η₀ and
# j_crit in the case's code units (B in the units of the state, lengths in
# mesh units). Returns the number of elements where it is active.
# ================================================================================
function _mhd_anomalous_eta_2d!(ηe::AbstractVector{TT}, q::AbstractMatrix{TT},
                                connijk::AbstractArray{TI,4}, dψ::AbstractMatrix,
                                dξdx::AbstractArray, dξdy::AbstractArray,
                                dηdx::AbstractArray, dηdy::AbstractArray,
                                nelem::Int, ngl::Int, η0::TT, jcrit::TT) where {TT<:AbstractFloat, TI<:Integer}
    nact = 0
    @inbounds for ie = 1:nelem
        j2max = zero(TT)
        for l = 1:ngl, k = 1:ngl
            dBxdξ = zero(TT); dBxdη = zero(TT)
            dBydξ = zero(TT); dBydη = zero(TT)
            dBzdξ = zero(TT); dBzdη = zero(TT)
            for m = 1:ngl
                ipξ = connijk[ie,m,l,1]; ipη = connijk[ie,k,m,1]
                dBxdξ += dψ[m,k]*q[ipξ,6]; dBxdη += dψ[m,l]*q[ipη,6]
                dBydξ += dψ[m,k]*q[ipξ,7]; dBydη += dψ[m,l]*q[ipη,7]
                dBzdξ += dψ[m,k]*q[ipξ,8]; dBzdη += dψ[m,l]*q[ipη,8]
            end
            ξx = dξdx[ie,k,l]; ξy = dξdy[ie,k,l]; ηx = dηdx[ie,k,l]; ηy = dηdy[ie,k,l]
            jx =  dBzdξ*ξy + dBzdη*ηy                       #  ∂B_z/∂y
            jy = -(dBzdξ*ξx + dBzdη*ηx)                     # −∂B_z/∂x
            jz = (dBydξ*ξx + dBydη*ηx) - (dBxdξ*ξy + dBxdη*ηy)
            j2max = max(j2max, jx*jx + jy*jy + jz*jz)
        end
        r = sqrt(j2max)/jcrit
        if r > one(TT)
            ηe[ie] += η0*(r - one(TT))
            nact += 1
        end
    end
    return nact
end

# ================================================================================
# compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D)
#
# The element form of the 2D kernel above for the nine-field 3D GLM-MHD system
# (ρ, ρu, ρv, E, ρw, Bx, By, Bz, ψ): the same residual (three-level history
# minus the element's weak RHS per unit lumped mass), the same max over the
# normalized residuals of slots 1-8, the same floors (sound or, with
# lfast_floors, fast-speed), the same element (llocal_norms) or domain
# normalization, the thermal-energy residual (lthermal), the cap Cmax·Δ·(|v|+c_f),
# the Cmin floor and the cutoff; only the node loops run over (i,j,k).
#
# Conserved form only (lconserved = true): the 3D assembly
# (_viscous_rhs_el_3d_dsgs!, rhs.jl) applies one Laplacian per slot to what the
# case's user_primitives! returns, so the conserved variables are diffused with
# one kinematic ν each, and the energy slot keeps the kinetic and magnetic
# energy that the momentum and field diffusion remove: that is the viscous and
# Ohmic heating, with total energy conserved.
#
# Explicit physical dissipation (νphys, ηphys): per-element KINEMATIC viscosity
# and magnetic diffusivity added to the momentum slots (2, 3, 5) and to the B
# slots (6-8) respectively, on top of the DynSGS coefficient. They are not
# added to ρ, E or ψ (no mass diffusion, no heat conduction). Pass `nothing`
# for none. They are the explicit ν and η of a visco-resistive model
# (problems/MHD/fluxEmergenceLeake2014), filled once by rhs.jl from the case's
# :mhd_dissipation function at the element centroids.
# ================================================================================
@inline _dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, s) =
    (wt[1]*q[ip,s] + wt[2]*q1[ip,s] + wt[3]*q2[ip,s]) - imK*rhs_el[ie,i,j,k,s]

function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS_MHD, ::NSD_3D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 avg::AbstractVector{TT},
                                 denom::AbstractVector{TT},
                                 avg_e::AbstractVector{TT},
                                 den_e::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δelem::AbstractVector{TT},
                                 γ::TT, Cmax::TT,
                                 comm,
                                 nelem::Int, ngl::Int;
                                 C1::TT=one(TT),
                                 lglobal_norms::Bool=false,
                                 llocal_norms::Bool=false,
                                 local_rel::TT=one(TT),
                                 lconserved::Bool=true,
                                 Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT),
                                 lfast_floors::Bool=false,
                                 lthermal::Bool=false,
                                 linduction::Bool=false,
                                 stab::TT=zero(TT),
                                 Δgap::Union{Nothing,AbstractVector}=nothing,
                                 Δt::TT=zero(TT),
                                 lnazarov_energy::Bool=false,
                                 Pr_t::TT=TT(0.7),
                                 νphys::Union{Nothing,AbstractVector{TT}}=nothing,
                                 ηphys::Union{Nothing,AbstractVector{TT}}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    lconserved || error(" compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D): only the conserved form is implemented in 3D (:dsgs_conserved => true).")
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    neqs >= 9 || error(" compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_3D): needs the nine-field state (ρ, ρu, ρv, E, ρw, Bx, By, Bz, ψ).")
    NRES = 8                     # residual max excludes the ψ slot
    rel  = TT(1.0e-3)
    γm1  = γ - one(TT)
    eps  = TT(1.0e-16)
    n3   = ngl*ngl*ngl
    inv_n3 = one(TT)/TT(n3)

    # --- Domain means and spreads (only used without llocal_norms) ---------
    if !llocal_norms
        @inbounds for ieq = 1:neqs
            avg[ieq] = zero(TT); denom[ieq] = zero(TT)
        end
        @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            for ieq = 1:neqs
                avg[ieq] += q[ip,ieq]
            end
        end
        inv_npts = one(TT)/max(TT(nelem*n3), one(TT))
        if lglobal_norms
            npts_glob = MPI.Allreduce(TT(nelem*n3), MPI.SUM, comm)
            MPI.Allreduce!(avg, MPI.SUM, comm)
            inv_npts  = one(TT)/max(npts_glob, one(TT))
        end
        @inbounds for ieq = 1:neqs
            avg[ieq] *= inv_npts
        end
        @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            for ieq = 1:neqs
                denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
            end
        end
        if lglobal_norms
            MPI.Allreduce!(denom, MPI.MAX, comm)
        end
        ρ_avg  = max(abs(avg[1]), eps)
        p_avg  = γm1*max(avg[4] - TT(0.5)*(avg[2]*avg[2] + avg[3]*avg[3] + avg[5]*avg[5])/ρ_avg
                         - TT(0.5)*(avg[6]*avg[6] + avg[7]*avg[7] + avg[8]*avg[8]), zero(TT))
        B2_avg = avg[6]*avg[6] + avg[7]*avg[7] + avg[8]*avg[8]
        c_avg  = sqrt(max(lfast_floors ? (γ*p_avg + B2_avg)/ρ_avg : γ*p_avg/ρ_avg, eps))
        @inbounds begin
            denom[1] = _dsgs_denom(denom[1], rel*ρ_avg)
            mom_fl   = rel*ρ_avg*c_avg
            denom[2] = _dsgs_denom(denom[2], mom_fl)
            denom[3] = _dsgs_denom(denom[3], mom_fl)
            denom[4] = _dsgs_denom(denom[4], rel*ρ_avg*c_avg*c_avg)
            denom[5] = _dsgs_denom(denom[5], mom_fl)
            b_fl = rel*sqrt(ρ_avg)*c_avg
            for ieq = 6:8
                denom[ieq] = _dsgs_denom(denom[ieq], b_fl)
            end
            for ieq = 1:neqs
                denom[ieq] += eps
            end
        end
    end

    # --- Per element: residual L∞, wave-speed cap, coefficients -------------
    @inbounds for ie = 1:nelem
        Δ = Δelem[ie]/ngl                 # Marras's element length scale: min edge/(N+1)

        # element means (needed by the local norms and the thermal residual)
        for ieq = 1:neqs
            avg_e[ieq] = zero(TT); den_e[ieq] = zero(TT)
        end
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            for ieq = 1:neqs
                avg_e[ieq] += q[ip,ieq]
            end
        end
        for ieq = 1:neqs
            avg_e[ieq] *= inv_n3
        end
        ρ_e  = max(abs(avg_e[1]), eps)
        p_e  = γm1*max(avg_e[4] - TT(0.5)*(avg_e[2]*avg_e[2] + avg_e[3]*avg_e[3] + avg_e[5]*avg_e[5])/ρ_e
                       - TT(0.5)*(avg_e[6]*avg_e[6] + avg_e[7]*avg_e[7] + avg_e[8]*avg_e[8]), zero(TT))
        if llocal_norms
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,k]
                for ieq = 1:neqs
                    den_e[ieq] = max(den_e[ieq], abs(q[ip,ieq] - avg_e[ieq]))
                end
            end
            B2_e = avg_e[6]*avg_e[6] + avg_e[7]*avg_e[7] + avg_e[8]*avg_e[8]
            c_e  = sqrt(max(lfast_floors ? (γ*p_e + B2_e)/ρ_e : γ*p_e/ρ_e, eps))
            den_e[1] = max(den_e[1], local_rel*ρ_e)
            mom_e    = local_rel*ρ_e*c_e
            den_e[2] = max(den_e[2], mom_e)
            den_e[3] = max(den_e[3], mom_e)
            den_e[4] = max(den_e[4], local_rel*ρ_e*c_e*c_e)
            den_e[5] = max(den_e[5], mom_e)
            b_e = local_rel*sqrt(ρ_e)*c_e
            for ieq = 6:8
                den_e[ieq] = max(den_e[ieq], b_e)
            end
            for ieq = 1:neqs
                den_e[ieq] += eps
            end
        end
        den = llocal_norms ? den_e : denom

        den_th = one(TT)
        if lthermal   # ρe = p/(γ−1): spread over the element, floored at local_rel·γ p(q̄_K)
            eavg = zero(TT); emin = typemax(TT); emax = typemin(TT)
            for k = 1:ngl, j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,k]; ρn = max(q[ip,1], eps)
                en = q[ip,4] - TT(0.5)*(q[ip,2]*q[ip,2] + q[ip,3]*q[ip,3] + q[ip,5]*q[ip,5])/ρn -
                     TT(0.5)*(q[ip,6]*q[ip,6] + q[ip,7]*q[ip,7] + q[ip,8]*q[ip,8] + q[ip,9]*q[ip,9])
                eavg += en; emin = min(emin, en); emax = max(emax, en)
            end
            eavg *= inv_n3
            den_th = max(emax - eavg, eavg - emin, local_rel*γ*p_e) + eps
        end

        ratio  = zero(TT)
        ratioB = zero(TT)     # the same over the B slots only (linduction, as 2D)
        wmax   = zero(TT)
        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip  = connijk[ie,i,j,k]
            imK = one(TT)/(ω[i]*ω[j]*ω[k]*Je[ie,i,j,k])   # element lumped mass at the node
            for ieq = 1:NRES
                r = abs(_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, ieq))/den[ieq]
                ratio = max(ratio, r)
                (linduction && ieq >= 6) && (ratioB = max(ratioB, r))
            end
            ρl = max(q[ip,1], eps)
            ul = q[ip,2]/ρl; vl = q[ip,3]/ρl; wl = q[ip,5]/ρl
            B2 = q[ip,6]*q[ip,6] + q[ip,7]*q[ip,7] + q[ip,8]*q[ip,8]
            ψl = q[ip,9]
            pl = γm1*(q[ip,4] - TT(0.5)*ρl*(ul*ul + vl*vl + wl*wl) - TT(0.5)*B2 - TT(0.5)*ψl*ψl)
            cf = sqrt(max(γ*pl/ρl + B2/ρl, zero(TT)))      # fast speed bounded over all directions
            wmax = max(wmax, sqrt(ul*ul + vl*vl + wl*wl) + cf)
            if lthermal   # R_ρe = R_E − v·R_m + ½|v|² R_ρ − B·R_B − ψ R_ψ
                Rth = _dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 4) +
                      TT(0.5)*(ul*ul + vl*vl + wl*wl)*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 1) -
                      ul*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 2) -
                      vl*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 3) -
                      wl*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 5) -
                      q[ip,6]*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 6) -
                      q[ip,7]*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 7) -
                      q[ip,8]*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 8) -
                      ψl*_dsgs_rsig3(q, q1, q2, rhs_el, wt, imK, ip, ie, i, j, k, 9)
                ratio = max(ratio, abs(Rth)/den_th)
            end
        end

        μ_max   = Cmax*Δ*wmax
        μ_res   = C1*Δ*Δ*_dsgs_cut(ratio, cutoff)
        μ_c     = max(zero(TT), min(μ_max, μ_res))           # kinematic, residual-based, capped
        μ_floor = Cmin > zero(TT) ? Cmin*Δ*wmax : zero(TT)
        μ       = max(μ_c, μ_floor)
        # Stability cap (:dsgs_stab_cap = stab, as 2D): never more than the explicit step integrates,
        # μ ≤ stab·Δx²/Δt with Δx the smallest LGL gap of the element (Inf without it: nothing changes)
        μ_stab = (stab > zero(TT) && Δgap !== nothing && Δt > zero(TT)) ? stab*TT(Δgap[ie])*TT(Δgap[ie])/Δt : TT(Inf)
        if μ > μ_stab
            _dsgs_stab_report(μ, μ_stab, μ_max)
            μ = μ_stab
        end
        _dsgs_record!(ratio, μ)
        # resistivity: the same μ, or (linduction, :dsgs_induction_sensor) the one of the induction residuals
        μ_B = linduction ? max(max(zero(TT), min(μ_max, C1*Δ*Δ*_dsgs_cut(ratioB, cutoff))), μ_floor) : μ
        μ_B = min(μ_B, μ_stab)
        νp = νphys === nothing ? zero(TT) : νphys[ie]
        ηp = ηphys === nothing ? zero(TT) : ηphys[ie]

        μ_dsgs[ie,1] = visc_coeff[1]*μ                       # ρ
        μ_dsgs[ie,2] = visc_coeff[2]*μ                       # ρu
        μ_dsgs[ie,3] = visc_coeff[3]*μ                       # ρv
        # E: with the split energy flux (lnazarov_energy, as 2D) this coefficient acts on
        # the THERMAL part p/(γ−1) only, Dao & Nazarov's κ = ρν/Pr on the residual viscosity
        # with the full background floor; the non-thermal part is diffused with the ρu
        # slot's coefficient by the 3D _expansion_visc!.
        μ_dsgs[ie,4] = lnazarov_energy ? visc_coeff[4]*max(γ*γm1/Pr_t*μ_c, μ_floor) :
                                         visc_coeff[4]*μ     # E
        μ_dsgs[ie,5] = visc_coeff[5]*μ                       # ρw
        for ieq = 6:8
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μ_B             # B
        end
        μ_dsgs[ie,9] = visc_coeff[9]*μ                       # ψ
        # a :μ multiplier above 1 must not carry a slot past the stability cap (as 2D)
        if isfinite(μ_stab)
            for ieq = 1:neqs
                μ_dsgs[ie,ieq] = min(μ_dsgs[ie,ieq], μ_stab)
            end
        end
        # the case's explicit kinematic ν and η (:mhd_dissipation) on top
        μ_dsgs[ie,2] += νp
        μ_dsgs[ie,3] += νp
        μ_dsgs[ie,5] += νp
        for ieq = 6:8
            μ_dsgs[ie,ieq] += ηp
        end
    end

    return nothing
end

# ================================================================================
# compute_dsgs_viscosity!(::DSGS_MHD, ::NSD_1D)
#
# The 1D version of the MHD kernel above, for the 8-variable system
# (ρ, ρu, ρv, ρE, ρw, Bx, By, Bz) of a 1D ideal-MHD shock tube (Bx constant;
# a 9th ψ slot, if present, is carried but excluded from the residual max).
# Same residual (BDF2 history, max over the equations of the normalized
# residual — Dao & Nazarov 2022, eq. 4.8), same domain/element normalization,
# same cap Cmax·Δ·(|u| + c_f) with the fast magnetosonic speed and the same
# Cmin floor; see the 2D header for the meaning of every option. The
# coefficients by slot follow the 2D assignment: conserved form — one ν on
# every slot (the case's user_primitives! returns the conserved variables);
# physical form — ν on ρ, ρ̄ν on the momenta (u, v, w primitives),
# ρ̄ν γ/((γ−1)Pr_t) or, with lnazarov_energy, ρ̄ν/Pr_t on T = p/ρ, ν on B.
# The 1D viscous loop applies a scalar Laplacian per slot (no deviatoric
# stress, no τ·u), so the conserved form is the exactly conservative one and
# the default of problems/MHD/brioWu1d.
# ================================================================================
function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS_MHD, ::NSD_1D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 avg::AbstractVector{TT},
                                 denom::AbstractVector{TT},
                                 avg_e::AbstractVector{TT},
                                 den_e::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δx::AbstractVector{TT},
                                 γ::TT, Pr_t::TT, C1::TT, Cmax::TT,
                                 comm,
                                 nelem::Int, ngl::Int;
                                 lglobal_norms::Bool=false,
                                 llocal_norms::Bool=false,
                                 local_rel::TT=one(TT),
                                 lnodal_rho::Bool=false,
                                 lconserved::Bool=false,
                                 Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT),
                                 lnazarov_energy::Bool=false,
                                 lfast_floors::Bool=false,
                                 lthermal::Bool=false) where {TT<:AbstractFloat, TI<:Integer}   # :dsgs_thermal_residual is 2D-only: accepted (rhs.jl passes it) and ignored
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 8)
    rel  = TT(1.0e-3)
    γm1  = γ - one(TT)
    eps  = TT(1.0e-16)

    @inline function pres(ρ, mu, mv, E, mw, bx, by, bz)
        ρp = max(ρ, eps)
        return γm1*max(E - TT(0.5)*(mu*mu + mv*mv + mw*mw)/ρp - TT(0.5)*(bx*bx + by*by + bz*bz), zero(TT))
    end

    # --- Pass 1: means and spreads over the (rank-local or global) domain
    @inbounds for ieq = 1:neqs
        avg[ieq] = zero(TT); denom[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem, i = 1:ngl
        ip = connijk[ie,i,1,1]
        for ieq = 1:neqs
            avg[ieq] += q[ip,ieq]
        end
    end
    inv_npts = one(TT)/max(TT(nelem*ngl), one(TT))
    if lglobal_norms
        npts_glob = MPI.Allreduce(TT(nelem*ngl), MPI.SUM, comm)
        MPI.Allreduce!(avg, MPI.SUM, comm)
        inv_npts  = one(TT)/max(npts_glob, one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq] *= inv_npts
    end
    @inbounds for ie = 1:nelem, i = 1:ngl
        ip = connijk[ie,i,1,1]
        for ieq = 1:neqs
            denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
        end
    end
    if lglobal_norms
        MPI.Allreduce!(denom, MPI.MAX, comm)
    end
    ρ_avg = max(abs(avg[1]), eps)
    p_avg = pres(avg[1], avg[2], avg[3], avg[4], (neqs >= 5 ? avg[5] : zero(TT)),
                 (neqs >= 6 ? avg[6] : zero(TT)), (neqs >= 7 ? avg[7] : zero(TT)), (neqs >= 8 ? avg[8] : zero(TT)))
    B2_avg = neqs >= 8 ? avg[6]*avg[6] + avg[7]*avg[7] + avg[8]*avg[8] : zero(TT)
    c_avg  = sqrt(max(lfast_floors ? (γ*p_avg + B2_avg)/ρ_avg : γ*p_avg/ρ_avg, eps))   # :dsgs_fast_floors
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*ρ_avg)
        mom_fl   = rel*ρ_avg*c_avg
        denom[2] = _dsgs_denom(denom[2], mom_fl)
        denom[3] = _dsgs_denom(denom[3], mom_fl)
        denom[4] = _dsgs_denom(denom[4], rel*ρ_avg*c_avg*c_avg)
        if neqs >= 5; denom[5] = _dsgs_denom(denom[5], mom_fl); end
        b_fl = rel*sqrt(ρ_avg)*c_avg
        for ieq = 6:min(neqs,8)
            denom[ieq] = _dsgs_denom(denom[ieq], b_fl)
        end
        for ieq = 1:neqs
            denom[ieq] += eps
        end
    end

    # --- Pass 2: per element ------------------------------------------
    @inbounds for ie = 1:nelem
        Δ = Δx[ie]/ngl
        ratio = zero(TT)
        wmax  = zero(TT)
        ρ_el  = zero(TT)
        if llocal_norms
            for ieq = 1:neqs
                avg_e[ieq] = zero(TT); den_e[ieq] = zero(TT)
            end
            for i = 1:ngl
                ip = connijk[ie,i,1,1]
                for ieq = 1:neqs
                    avg_e[ieq] += q[ip,ieq]
                end
            end
            inv_ne = one(TT)/TT(ngl)
            for ieq = 1:neqs
                avg_e[ieq] *= inv_ne
            end
            for i = 1:ngl
                ip = connijk[ie,i,1,1]
                for ieq = 1:neqs
                    den_e[ieq] = max(den_e[ieq], abs(q[ip,ieq] - avg_e[ieq]))
                end
            end
            ρ_e = max(abs(avg_e[1]), eps)
            p_e = pres(avg_e[1], avg_e[2], avg_e[3], avg_e[4], (neqs >= 5 ? avg_e[5] : zero(TT)),
                       (neqs >= 6 ? avg_e[6] : zero(TT)), (neqs >= 7 ? avg_e[7] : zero(TT)), (neqs >= 8 ? avg_e[8] : zero(TT)))
            B2_e = neqs >= 8 ? avg_e[6]*avg_e[6] + avg_e[7]*avg_e[7] + avg_e[8]*avg_e[8] : zero(TT)
            c_e  = sqrt(max(lfast_floors ? (γ*p_e + B2_e)/ρ_e : γ*p_e/ρ_e, eps))
            den_e[1] = max(den_e[1], local_rel*ρ_e)
            mom_e    = local_rel*ρ_e*c_e
            den_e[2] = max(den_e[2], mom_e)
            den_e[3] = max(den_e[3], mom_e)
            den_e[4] = max(den_e[4], local_rel*ρ_e*c_e*c_e)
            if neqs >= 5; den_e[5] = max(den_e[5], mom_e); end
            b_e = local_rel*sqrt(ρ_e)*c_e
            for ieq = 6:min(neqs,8)
                den_e[ieq] = max(den_e[ieq], b_e)
            end
            for ieq = 1:neqs
                den_e[ieq] += eps
            end
        end
        den = llocal_norms ? den_e : denom

        for i = 1:ngl
            ip = connijk[ie,i,1,1]
            imK = one(TT)/(ω[i]*Je[ie,i])   # element lumped mass at the node
            for ieq = 1:NRES
                R = abs((wt[1]*q[ip,ieq] + wt[2]*q1[ip,ieq] + wt[3]*q2[ip,ieq]) - imK*rhs_el[ie,i,ieq])
                ratio = max(ratio, R/den[ieq])
            end
            ρl = max(q[ip,1], eps)
            ul = q[ip,2]/ρl
            vl = q[ip,3]/ρl
            wl = (neqs >= 5) ? q[ip,5]/ρl : zero(TT)
            bx = (neqs >= 6) ? q[ip,6] : zero(TT)
            by = (neqs >= 7) ? q[ip,7] : zero(TT)
            bz = (neqs >= 8) ? q[ip,8] : zero(TT)
            B2 = bx*bx + by*by + bz*bz
            pl = pres(q[ip,1], q[ip,2], q[ip,3], q[ip,4], (neqs >= 5 ? q[ip,5] : zero(TT)), bx, by, bz)
            # fast magnetosonic speed along x (the only propagation direction)
            a2  = γ*pl/ρl
            b2  = B2/ρl
            bx2 = bx*bx/ρl
            cf  = sqrt(max(TT(0.5)*(a2 + b2 + sqrt(max((a2 + b2)*(a2 + b2) - 4*a2*bx2, zero(TT)))), zero(TT)))
            wmax  = max(wmax, sqrt(ul*ul + vl*vl + wl*wl) + cf)
            ρ_el += ρl
        end
        ρ_el /= TT(ngl)

        μ_res = C1*Δ*Δ*_dsgs_cut(ratio, cutoff)
        μ_max = Cmax*Δ*wmax
        μ_c   = max(zero(TT), min(μ_max, μ_res))
        μ_fl  = Cmin > zero(TT) ? Cmin*Δ*wmax : zero(TT)
        μ     = max(μ_c, μ_fl)
        _dsgs_record!(ratio, μ)
        μ_dyn = lnodal_rho ? μ : ρ_el*μ

        μ_dsgs[ie,1] = visc_coeff[1]*μ
        if lconserved
            μ_dsgs[ie,2] = visc_coeff[2]*μ
            μ_dsgs[ie,3] = visc_coeff[3]*μ
            μ_dsgs[ie,4] = visc_coeff[4]*μ
            if neqs >= 5; μ_dsgs[ie,5] = visc_coeff[5]*μ; end
        else
            μ_dsgs[ie,2] = visc_coeff[2]*μ_dyn
            μ_dsgs[ie,3] = visc_coeff[3]*μ_dyn
            μ_dsgs[ie,4] = lnazarov_energy ? visc_coeff[4]*μ_dyn/Pr_t : visc_coeff[4]*μ_dyn*γ/(γm1*Pr_t)
            if neqs >= 5; μ_dsgs[ie,5] = visc_coeff[5]*μ_dyn; end
        end
        for ieq = 6:min(neqs,8)
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μ
        end
        if neqs >= 9
            μ_dsgs[ie,9] = visc_coeff[9]*μ
        end
    end
    return nothing
end

# ================================================================================
# compute_dsgs_viscosity_nodal!(::DSGS_MHD, ::NSD_1D)
#
# The NODAL form of the 1D MHD kernel, i.e. the residual viscosity of Dao &
# Nazarov (2022, JSC 92:77, §4.2–4.3) as they define it: the residual is the
# assembled (lumped-mass) nodal residual R_i = |BDF2(q)_i − M⁻¹_i rhs_i|, the
# normalization n(w)_i = S̄(w)·(1 − C_l·(local range of w over the support
# of node i)/(global range of w)) (their eq. 4.7, S̄ the global spread; C_l = 0
# is the classical S̄), the residual ratio R_i = max over the equations of
# R_i/n_i (eq. 4.8, with the n²/(n²+ε) guard), and
#
#     ν_i = min(C_max h_i λ_max,i,  C_1 h_i² R_i)      (eq. 4.10),   h_i = Δ_K/(k+1)
#
# at every node, floored at Cmin h_i λ_i as in the element kernel. ν is then a
# continuous (C⁰, "DSS'd") field: the element loop interpolates the nodal
# values, so the diffusive flux ∂x(ν ∂x q) has no jump at element interfaces.
# The element form above takes the maximum over each element and applies one
# ν per element; the resulting staircase in ν kinks the flux at every element
# boundary, which on the Brio–Wu tube appeared as one wiggle per element in
# the smooth plateau behind the compound wave (measured). The slot assignment
# is the element kernel's, with nodal ρ in the physical form. μ_dsgs[ie,:]
# receives the element mean of the nodal values for the output staircase.
# ================================================================================
function compute_dsgs_viscosity_nodal!(μ_dsgs::AbstractMatrix{TT},
                                       μ_pnode::AbstractMatrix{TT},
                                       ::DSGS_MHD, ::NSD_1D,
                                       q::AbstractMatrix{TT},
                                       q1::AbstractMatrix{TT},
                                       q2::AbstractMatrix{TT},
                                       rhs_el::AbstractArray{TT},
                                       ω::AbstractVector{TT},
                                       Je::AbstractArray{TT},
                                       visc_coeff::AbstractVector{TT},
                                       avg::AbstractVector{TT},
                                       denom::AbstractVector{TT},
                                       qmin::AbstractVector{TT},
                                       qmax::AbstractVector{TT},
                                       nmin::AbstractMatrix{TT},
                                       nmax::AbstractMatrix{TT},
                                       hnod::AbstractVector{TT},
                                       Rnod::AbstractMatrix{TT},
                                       mnod::AbstractVector{TT},
                                       wt::NTuple{3,TT},
                                       connijk::AbstractArray{TI,4},
                                       Δx::AbstractVector{TT},
                                       γ::TT, Pr_t::TT, C1::TT, Cmax::TT, Cl::TT,
                                       comm,
                                       nelem::Int, ngl::Int, npoin::Int;
                                       lglobal_norms::Bool=false,
                                       lconserved::Bool=false,
                                       Cmin::TT=zero(TT),
                                       cutoff::TT=zero(TT),
                                       lnazarov_energy::Bool=false) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 8)
    rel  = TT(1.0e-3)
    γm1  = γ - one(TT)
    eps  = TT(1.0e-16)
    k    = max(ngl - 1, 1)          # polynomial degree

    @inline function pres(ρ, mu, mv, E, mw, bx, by, bz)
        ρp = max(ρ, eps)
        return γm1*max(E - TT(0.5)*(mu*mu + mv*mv + mw*mw)/ρp - TT(0.5)*(bx*bx + by*by + bz*bz), zero(TT))
    end

    # --- global mean, spread S̄ and range per equation --------------------
    @inbounds for ieq = 1:neqs
        avg[ieq] = zero(TT); denom[ieq] = zero(TT)
        qmin[ieq] = typemax(TT); qmax[ieq] = typemin(TT)
    end
    @inbounds for ip = 1:npoin, ieq = 1:neqs
        avg[ieq] += q[ip,ieq]
        qmin[ieq] = min(qmin[ieq], q[ip,ieq]); qmax[ieq] = max(qmax[ieq], q[ip,ieq])
    end
    inv_npts = one(TT)/max(TT(npoin), one(TT))
    if lglobal_norms
        npts_glob = MPI.Allreduce(TT(npoin), MPI.SUM, comm)
        MPI.Allreduce!(avg, MPI.SUM, comm)
        MPI.Allreduce!(qmin, MPI.MIN, comm); MPI.Allreduce!(qmax, MPI.MAX, comm)
        inv_npts  = one(TT)/max(npts_glob, one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq] *= inv_npts
    end
    @inbounds for ip = 1:npoin, ieq = 1:neqs
        denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
    end
    if lglobal_norms
        MPI.Allreduce!(denom, MPI.MAX, comm)
    end
    ρ_avg = max(abs(avg[1]), eps)
    p_avg = pres(avg[1], avg[2], avg[3], avg[4], (neqs >= 5 ? avg[5] : zero(TT)),
                 (neqs >= 6 ? avg[6] : zero(TT)), (neqs >= 7 ? avg[7] : zero(TT)), (neqs >= 8 ? avg[8] : zero(TT)))
    c_avg = sqrt(max(γ*p_avg/ρ_avg, eps))
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*ρ_avg)
        mom_fl   = rel*ρ_avg*c_avg
        denom[2] = _dsgs_denom(denom[2], mom_fl)
        denom[3] = _dsgs_denom(denom[3], mom_fl)
        denom[4] = _dsgs_denom(denom[4], rel*ρ_avg*c_avg*c_avg)
        if neqs >= 5; denom[5] = _dsgs_denom(denom[5], mom_fl); end
        b_fl = rel*sqrt(ρ_avg)*c_avg
        for ieq = 6:min(neqs,8)
            denom[ieq] = _dsgs_denom(denom[ieq], b_fl)
        end
    end

    # --- local range over the support of each node (eq. 4.7) and h_i -------
    @inbounds for ip = 1:npoin
        hnod[ip] = zero(TT)
        for ieq = 1:neqs
            nmin[ip,ieq] = typemax(TT); nmax[ip,ieq] = typemin(TT)
        end
    end
    @inbounds for ie = 1:nelem
        # Mesh function of the node: the element form's Δ = Δ_K/(k+1)
        # (Marras), the same length the element kernel uses, so the two
        # forms differ only in where the coefficient lives. Dao & Nazarov's
        # h_K/k with h_K the circumradius is Δ_K/(√2 k) on a square, within
        # 12% of Δ_K/(k+1) at k = 4; Δ_K/k (25% larger) drove the nodal
        # coefficient of the rising-bubble case 1.56× above the element
        # form's at start-up and past the explicit viscous limit.
        h_e = Δx[ie]/TT(ngl)
        for ieq = 1:neqs
            emin = typemax(TT); emax = typemin(TT)
            for i = 1:ngl
                ip = connijk[ie,i,1,1]
                emin = min(emin, q[ip,ieq]); emax = max(emax, q[ip,ieq])
            end
            for i = 1:ngl
                ip = connijk[ie,i,1,1]
                nmin[ip,ieq] = min(nmin[ip,ieq], emin); nmax[ip,ieq] = max(nmax[ip,ieq], emax)
            end
        end
        for i = 1:ngl
            ip = connijk[ie,i,1,1]
            hnod[ip] = max(hnod[ip], h_e)
        end
    end

    # --- nodal viscosity ---------------------------------------------------
    _dsgs_nodal_residual_1d!(Rnod, mnod, q, q1, q2, wt, rhs_el, ω, Je, connijk, nelem, ngl, npoin, NRES)
    @inbounds for ip = 1:npoin
        r0    = _dsgs_nodal_ratio(Rnod, ip, NRES, denom, qmin, qmax, nmin, nmax, Cl, eps)
        ratio = _dsgs_cut(r0, cutoff)
        ρl = max(q[ip,1], eps)
        ul = q[ip,2]/ρl
        vl = q[ip,3]/ρl
        wl = (neqs >= 5) ? q[ip,5]/ρl : zero(TT)
        bx = (neqs >= 6) ? q[ip,6] : zero(TT)
        by = (neqs >= 7) ? q[ip,7] : zero(TT)
        bz = (neqs >= 8) ? q[ip,8] : zero(TT)
        B2 = bx*bx + by*by + bz*bz
        pl = pres(q[ip,1], q[ip,2], q[ip,3], q[ip,4], (neqs >= 5 ? q[ip,5] : zero(TT)), bx, by, bz)
        a2  = γ*pl/ρl
        b2  = B2/ρl
        bx2 = bx*bx/ρl
        cf  = sqrt(max(TT(0.5)*(a2 + b2 + sqrt(max((a2 + b2)*(a2 + b2) - 4*a2*bx2, zero(TT)))), zero(TT)))
        λ   = sqrt(ul*ul + vl*vl + wl*wl) + cf
        h   = hnod[ip]

        ν_c = max(zero(TT), min(Cmax*h*λ, C1*h*h*ratio))
        ν   = Cmin > zero(TT) ? max(ν_c, Cmin*h*λ) : ν_c
        _dsgs_record!(r0, ν)
        ν_d = ρl*ν

        μ_pnode[ip,1] = visc_coeff[1]*ν
        if lconserved
            μ_pnode[ip,2] = visc_coeff[2]*ν
            μ_pnode[ip,3] = visc_coeff[3]*ν
            μ_pnode[ip,4] = visc_coeff[4]*ν
            if neqs >= 5; μ_pnode[ip,5] = visc_coeff[5]*ν; end
        else
            μ_pnode[ip,2] = visc_coeff[2]*ν_d
            μ_pnode[ip,3] = visc_coeff[3]*ν_d
            μ_pnode[ip,4] = lnazarov_energy ? visc_coeff[4]*ν_d/Pr_t : visc_coeff[4]*ν_d*γ/(γm1*Pr_t)
            if neqs >= 5; μ_pnode[ip,5] = visc_coeff[5]*ν_d; end
        end
        for ieq = 6:min(neqs,8)
            μ_pnode[ip,ieq] = visc_coeff[ieq]*ν
        end
        if neqs >= 9
            μ_pnode[ip,9] = visc_coeff[9]*ν
        end
    end

    # --- element means for the staircase output ----------------------------
    inv_ngl = one(TT)/TT(ngl)
    @inbounds for ie = 1:nelem, ieq = 1:neqs
        m = zero(TT)
        for i = 1:ngl
            m += μ_pnode[connijk[ie,i,1,1], ieq]
        end
        μ_dsgs[ie,ieq] = m*inv_ngl
    end
    return nothing
end

# ================================================================================
# Nodal (Dao & Nazarov 2022) form in 2D — shared statistics
#
# Global mean, spread S̄ and range of every equation over the local nodes,
# the local range of every equation over the support of each node (the
# elements containing it, their eq. 4.7) and the nodal mesh function
# h_i = max Δ_K/(k+1) over those elements. All buffers are preallocated
# (params.dsgs_*), nothing is allocated here.
# ================================================================================
function _dsgs_nodal_stats_2d!(q::AbstractMatrix{TT},
                               connijk::AbstractArray{TI,4},
                               Δelem::AbstractVector{TT},
                               nelem::Int, ngl::Int, npoin::Int, neqs::Int, k::Int,
                               avg::AbstractVector{TT}, denom::AbstractVector{TT},
                               qmin::AbstractVector{TT}, qmax::AbstractVector{TT},
                               nmin::AbstractMatrix{TT}, nmax::AbstractMatrix{TT},
                               hnod::AbstractVector{TT},
                               lglobal_norms::Bool, comm;
                               qe::Union{Nothing,AbstractMatrix{TT}}=nothing) where {TT<:AbstractFloat, TI<:Integer}
    # qe given: every statistic is taken on the departure q − qe from the
    # reference state (the shallow-water kernel: the lake at rest)
    @inline dq(ip, ieq) = qe === nothing ? q[ip,ieq] : q[ip,ieq] - qe[ip,ieq]
    @inbounds for ieq = 1:neqs
        avg[ieq] = zero(TT); denom[ieq] = zero(TT)
        qmin[ieq] = typemax(TT); qmax[ieq] = typemin(TT)
    end
    @inbounds for ip = 1:npoin, ieq = 1:neqs
        v = dq(ip, ieq)
        avg[ieq] += v
        qmin[ieq] = min(qmin[ieq], v); qmax[ieq] = max(qmax[ieq], v)
    end
    inv_npts = one(TT)/max(TT(npoin), one(TT))
    if lglobal_norms
        npts_glob = MPI.Allreduce(TT(npoin), MPI.SUM, comm)
        MPI.Allreduce!(avg, MPI.SUM, comm)
        MPI.Allreduce!(qmin, MPI.MIN, comm); MPI.Allreduce!(qmax, MPI.MAX, comm)
        inv_npts  = one(TT)/max(npts_glob, one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq] *= inv_npts
    end
    @inbounds for ip = 1:npoin, ieq = 1:neqs
        denom[ieq] = max(denom[ieq], abs(dq(ip, ieq) - avg[ieq]))
    end
    if lglobal_norms
        MPI.Allreduce!(denom, MPI.MAX, comm)
    end
    @inbounds for ip = 1:npoin
        hnod[ip] = zero(TT)
        for ieq = 1:neqs
            nmin[ip,ieq] = typemax(TT); nmax[ip,ieq] = typemin(TT)
        end
    end
    @inbounds for ie = 1:nelem
        h_e = Δelem[ie]/TT(ngl)      # Δ_K/(k+1), the element form's Δ (see the 1D kernel)
        for ieq = 1:neqs
            emin = typemax(TT); emax = typemin(TT)
            for j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,1]
                v  = dq(ip, ieq)
                emin = min(emin, v); emax = max(emax, v)
            end
            for j = 1:ngl, i = 1:ngl
                ip = connijk[ie,i,j,1]
                nmin[ip,ieq] = min(nmin[ip,ieq], emin); nmax[ip,ieq] = max(nmax[ip,ieq], emax)
            end
        end
        for j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,1]
            hnod[ip] = max(hnod[ip], h_e)
        end
    end
    return nothing
end

# Nodal residual ratio max_i R_i/n_i (eq. 4.8) with the local-jump
# normalization (eq. 4.7) and the n²/(n²+ε) guard.
# ================================================================================
# The element-wise residual.
#
# With a lumped (LGL-collocated) mass matrix the assembled rate of change
# ∂ₜq_i = M⁻¹RHS_i IS what the integrator advances, so a residual built from
# the assembled RHS is the time-integration error and nothing else: it
# vanishes on a resolved AND on an under-resolved solution alike (measured on
# sod1d: ν at the shock 0.5 % of the cap). The residual of the method is the
# one-sided one of each element,
#
#     R_i^K = | ∂ₜq_i − rhs_el[K,i]/m_i^K |,    m_i^K = ω_i (ω_j) J_K,i(,j),
#
# rhs_el the element's own weak inviscid RHS (fluxes and sources) before the
# direct stiffness summation and m_i^K its lumped mass entry: at the interior
# nodes of K it equals the assembled one (the SBP property of the LGL
# operator makes rhs_el/m the strong nodal divergence), at the interface
# nodes it differs from the assembled rate by the mass-weighted JUMP of the
# flux divergence across the interface — O(h^k) where the solution is
# smooth, O(1/h) at a discontinuity, which is what the sensor is for. This
# is Dao & Nazarov's (1/m_i)∫|BDF(q) + ∇·f(q)|φ_i with the absolute value
# inside the integral, evaluated with the LGL rule; the element kernels take
# max_i R_i^K over the element, the nodal kernels the mass-weighted average
# Σ_K m_i^K R_i^K / Σ_K m_i^K over the elements that contain the node.
# ================================================================================
function _dsgs_nodal_residual_1d!(Rnod::AbstractMatrix{TT}, mnod::AbstractVector{TT},
                                  q::AbstractMatrix{TT}, q1::AbstractMatrix{TT}, q2::AbstractMatrix{TT},
                                  wt::NTuple{3,TT}, rhs_el::AbstractArray{TT},
                                  ω::AbstractVector{TT}, Je::AbstractArray{TT},
                                  connijk::AbstractArray{TI,4}, nelem::Int, ngl::Int, npoin::Int,
                                  NRES::Int) where {TT<:AbstractFloat, TI<:Integer}
    @inbounds for ip = 1:npoin
        mnod[ip] = zero(TT)
        for ieq = 1:NRES
            Rnod[ip,ieq] = zero(TT)
        end
    end
    @inbounds for ie = 1:nelem, i = 1:ngl
        ip = connijk[ie,i,1,1]
        m  = ω[i]*Je[ie,i]
        mnod[ip] += m
        for ieq = 1:NRES
            Rnod[ip,ieq] += abs((wt[1]*q[ip,ieq] + wt[2]*q1[ip,ieq] + wt[3]*q2[ip,ieq])*m - rhs_el[ie,i,ieq])
        end
    end
    @inbounds for ip = 1:npoin
        im = one(TT)/max(mnod[ip], TT(1.0e-300))
        for ieq = 1:NRES
            Rnod[ip,ieq] *= im
        end
    end
    return nothing
end

function _dsgs_nodal_residual_2d!(Rnod::AbstractMatrix{TT}, mnod::AbstractVector{TT},
                                  q::AbstractMatrix{TT}, q1::AbstractMatrix{TT}, q2::AbstractMatrix{TT},
                                  wt::NTuple{3,TT}, rhs_el::AbstractArray{TT},
                                  ω::AbstractVector{TT}, Je::AbstractArray{TT},
                                  connijk::AbstractArray{TI,4}, nelem::Int, ngl::Int, npoin::Int,
                                  NRES::Int) where {TT<:AbstractFloat, TI<:Integer}
    @inbounds for ip = 1:npoin
        mnod[ip] = zero(TT)
        for ieq = 1:NRES
            Rnod[ip,ieq] = zero(TT)
        end
    end
    @inbounds for ie = 1:nelem, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,1]
        m  = ω[i]*ω[j]*Je[ie,i,j]
        mnod[ip] += m
        for ieq = 1:NRES
            Rnod[ip,ieq] += abs((wt[1]*q[ip,ieq] + wt[2]*q1[ip,ieq] + wt[3]*q2[ip,ieq])*m - rhs_el[ie,i,j,ieq])
        end
    end
    @inbounds for ip = 1:npoin
        im = one(TT)/max(mnod[ip], TT(1.0e-300))
        for ieq = 1:NRES
            Rnod[ip,ieq] *= im
        end
    end
    return nothing
end

@inline function _dsgs_nodal_ratio(Rnod, ip, NRES, denom, qmin, qmax, nmin, nmax, Cl, eps)
    TT = eltype(denom)
    ratio = zero(TT)
    @inbounds for ieq = 1:NRES
        R = Rnod[ip,ieq]
        grange = qmax[ieq] - qmin[ieq]
        lfac   = grange > eps ? Cl*(nmax[ip,ieq] - nmin[ip,ieq])/grange : zero(TT)
        n      = denom[ieq]*(one(TT) - lfac)
        ratio  = max(ratio, R*n/(n*n + eps))
    end
    return ratio
end

# Element means of a nodal coefficient, for the output staircase.
function _dsgs_nodal_to_elements_2d!(μ_dsgs::AbstractMatrix{TT}, μ_pnode::AbstractMatrix{TT},
                                     connijk::AbstractArray{TI,4}, nelem::Int, ngl::Int) where {TT<:AbstractFloat, TI<:Integer}
    neqs = size(μ_dsgs, 2)
    inv_n = one(TT)/TT(ngl*ngl)
    @inbounds for ie = 1:nelem, ieq = 1:neqs
        m = zero(TT)
        for j = 1:ngl, i = 1:ngl
            m += μ_pnode[connijk[ie,i,j,1], ieq]
        end
        μ_dsgs[ie,ieq] = m*inv_n
    end
    return nothing
end

# ================================================================================
# compute_dsgs_viscosity_nodal!(::DSGS_MHD, ::NSD_2D)
#
# The nodal form of the 2D MHD kernel (see the 1D header above): ν_i at every
# node from the assembled residual, the 2D fast speed √(γp/ρ + |B|²/ρ) in the
# cap, the Cmin floor, and the element kernel's slot assignment with the
# NODAL density in the physical form. μ_pnode receives the coefficients
# (no broadcast afterwards), μ_dsgs the element means.
# ================================================================================
function compute_dsgs_viscosity_nodal!(μ_dsgs::AbstractMatrix{TT},
                                       μ_pnode::AbstractMatrix{TT},
                                       ::DSGS_MHD, ::NSD_2D,
                                       q::AbstractMatrix{TT},
                                       q1::AbstractMatrix{TT},
                                       q2::AbstractMatrix{TT},
                                       rhs_el::AbstractArray{TT},
                                       ω::AbstractVector{TT},
                                       Je::AbstractArray{TT},
                                       visc_coeff::AbstractVector{TT},
                                       avg::AbstractVector{TT},
                                       denom::AbstractVector{TT},
                                       qmin::AbstractVector{TT},
                                       qmax::AbstractVector{TT},
                                       nmin::AbstractMatrix{TT},
                                       nmax::AbstractMatrix{TT},
                                       hnod::AbstractVector{TT},
                                       Rnod::AbstractMatrix{TT},
                                       mnod::AbstractVector{TT},
                                       wt::NTuple{3,TT},
                                       connijk::AbstractArray{TI,4},
                                       Δelem::AbstractVector{TT},
                                       γ::TT, Pr_t::TT, C1::TT, Cmax::TT, Cl::TT,
                                       comm,
                                       nelem::Int, ngl::Int, npoin::Int;
                                       lglobal_norms::Bool=false,
                                       lconserved::Bool=false,
                                       Cmin::TT=zero(TT),
                                       cutoff::TT=zero(TT),
                                       lnazarov_energy::Bool=false) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 8)
    rel  = TT(1.0e-3)
    γm1  = γ - one(TT)
    eps  = TT(1.0e-16)
    k    = max(ngl - 1, 1)

    _dsgs_nodal_stats_2d!(q, connijk, Δelem, nelem, ngl, npoin, neqs, k,
                          avg, denom, qmin, qmax, nmin, nmax, hnod, lglobal_norms, comm)

    ρ_avg = max(abs(avg[1]), eps)
    p_avg = γm1*max(avg[4] - TT(0.5)*(avg[2]*avg[2] + avg[3]*avg[3] + avg[5]*avg[5])/ρ_avg
                    - TT(0.5)*(avg[6]*avg[6] + avg[7]*avg[7] + avg[8]*avg[8]), zero(TT))
    c_avg = sqrt(max(γ*p_avg/ρ_avg, eps))
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*ρ_avg)
        mom_fl   = rel*ρ_avg*c_avg
        denom[2] = _dsgs_denom(denom[2], mom_fl)
        denom[3] = _dsgs_denom(denom[3], mom_fl)
        denom[4] = _dsgs_denom(denom[4], rel*ρ_avg*c_avg*c_avg)
        if neqs >= 5; denom[5] = _dsgs_denom(denom[5], mom_fl); end
        b_fl = rel*sqrt(ρ_avg)*c_avg
        for ieq = 6:min(neqs,8)
            denom[ieq] = _dsgs_denom(denom[ieq], b_fl)
        end
    end

    fE = lnazarov_energy ? γ*γm1/Pr_t : one(TT)
    _dsgs_nodal_residual_2d!(Rnod, mnod, q, q1, q2, wt, rhs_el, ω, Je, connijk, nelem, ngl, npoin, NRES)
    @inbounds for ip = 1:npoin
        r0    = _dsgs_nodal_ratio(Rnod, ip, NRES, denom, qmin, qmax, nmin, nmax, Cl, eps)
        ratio = _dsgs_cut(r0, cutoff)
        ρl = max(q[ip,1], eps)
        ul = q[ip,2]/ρl
        vl = q[ip,3]/ρl
        wl = (neqs >= 5) ? q[ip,5]/ρl : zero(TT)
        B2 = q[ip,6]*q[ip,6] + q[ip,7]*q[ip,7] + q[ip,8]*q[ip,8]
        pl = γm1*max(q[ip,4] - TT(0.5)*ρl*(ul*ul + vl*vl + wl*wl) - TT(0.5)*B2, zero(TT))
        cf = sqrt(max(γ*pl/ρl + B2/ρl, zero(TT)))
        λ  = sqrt(ul*ul + vl*vl + wl*wl) + cf
        h  = hnod[ip]

        ν_c = max(zero(TT), min(Cmax*h*λ, C1*h*h*ratio))
        ν_f = Cmin > zero(TT) ? Cmin*h*λ : zero(TT)
        ν   = max(ν_c, ν_f)
        _dsgs_record!(r0, ν)
        ν_d = ρl*ν

        μ_pnode[ip,1] = visc_coeff[1]*ν
        if lconserved
            μ_pnode[ip,2] = visc_coeff[2]*ν
            μ_pnode[ip,3] = visc_coeff[3]*ν
            μ_pnode[ip,4] = lnazarov_energy ? visc_coeff[4]*max(fE*ν_c, ν_f) : visc_coeff[4]*ν
            if neqs >= 5; μ_pnode[ip,5] = visc_coeff[5]*ν; end
        else
            μ_pnode[ip,2] = visc_coeff[2]*ν_d
            μ_pnode[ip,3] = visc_coeff[3]*ν_d
            μ_pnode[ip,4] = lnazarov_energy ? visc_coeff[4]*ν_d/Pr_t : visc_coeff[4]*ν_d*γ/(γm1*Pr_t)
            if neqs >= 5; μ_pnode[ip,5] = visc_coeff[5]*ν_d; end
        end
        for ieq = 6:min(neqs,8)
            μ_pnode[ip,ieq] = visc_coeff[ieq]*ν
        end
        if neqs >= 9
            μ_pnode[ip,9] = visc_coeff[9]*ν
        end
    end
    _dsgs_nodal_to_elements_2d!(μ_dsgs, μ_pnode, connijk, nelem, ngl)
    return nothing
end

# ================================================================================
# compute_dsgs_viscosity_nodal!(::DSGS, ::NSD_2D)
#
# The nodal form of the 2D Euler kernel, θ form (ρ, ρu, ρv, ρθ) or total
# energy form (ρ, ρu, ρv, ρE): per-equation denominators with the element
# kernels' floors, ν_i as above with |u| + c at the node, and the element
# kernels' slot assignment with the NODAL density — θ form: 0 on ρ, ρν on
# the momenta, (Pr/(γ−1))ρν on ρθ; energy form: (ν on ∇ρ), ρν on u, v,
# (Pr/(γ−1))ρν on T. (The element energy kernel normalizes the momentum
# residual as a vector; here every component is normalized on its own.)
# ================================================================================
function compute_dsgs_viscosity_nodal!(μ_dsgs::AbstractMatrix{TT},
                                       μ_pnode::AbstractMatrix{TT},
                                       ::DSGS, ::NSD_2D,
                                       q::AbstractMatrix{TT},
                                       q1::AbstractMatrix{TT},
                                       q2::AbstractMatrix{TT},
                                       rhs_el::AbstractArray{TT},
                                       ω::AbstractVector{TT},
                                       Je::AbstractArray{TT},
                                       visc_coeff::AbstractVector{TT},
                                       avg::AbstractVector{TT},
                                       denom::AbstractVector{TT},
                                       qmin::AbstractVector{TT},
                                       qmax::AbstractVector{TT},
                                       nmin::AbstractMatrix{TT},
                                       nmax::AbstractMatrix{TT},
                                       hnod::AbstractVector{TT},
                                       Rnod::AbstractMatrix{TT},
                                       mnod::AbstractVector{TT},
                                       wt::NTuple{3,TT},
                                       connijk::AbstractArray{TI,4},
                                       Δelem::AbstractVector{TT},
                                       PhysConst::PhysicalConst{TT},
                                       Pr::TT, C1::TT, Cmax::TT, Cl::TT,
                                       comm,
                                       nelem::Int, ngl::Int, npoin::Int;
                                       ltheta::Bool=true,
                                       lglobal_norms::Bool=false,
                                       Cmin::TT=zero(TT),
                                       cutoff::TT=zero(TT)) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 4)
    rel  = TT(1.0e-3)
    γ    = PhysConst.γ
    γm1  = PhysConst.γm1
    Cθ   = PhysConst.C0
    eps  = TT(1.0e-16)
    k    = max(ngl - 1, 1)

    _dsgs_nodal_stats_2d!(q, connijk, Δelem, nelem, ngl, npoin, neqs, k,
                          avg, denom, qmin, qmax, nmin, nmax, hnod, lglobal_norms, comm)

    ρ_avg = max(abs(avg[1]), eps)
    if ltheta
        θ_avg = avg[4]/ρ_avg
        p_avg = Cθ*(max(ρ_avg*θ_avg, zero(TT)))^γ
    else
        p_avg = γm1*max(avg[4] - TT(0.5)*(avg[2]*avg[2] + avg[3]*avg[3])/ρ_avg, zero(TT))
    end
    c_avg = sqrt(max(γ*p_avg/ρ_avg, eps))
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*ρ_avg)
        denom[2] = _dsgs_denom(denom[2], rel*ρ_avg*c_avg)
        denom[3] = _dsgs_denom(denom[3], rel*ρ_avg*c_avg)
        denom[4] = _dsgs_denom(denom[4], ltheta ? rel*abs(avg[4]) : rel*ρ_avg*c_avg*c_avg)
    end

    _dsgs_nodal_residual_2d!(Rnod, mnod, q, q1, q2, wt, rhs_el, ω, Je, connijk, nelem, ngl, npoin, NRES)
    @inbounds for ip = 1:npoin
        ratio = _dsgs_cut(_dsgs_nodal_ratio(Rnod, ip, NRES, denom, qmin, qmax, nmin, nmax, Cl, eps), cutoff)
        ρl = max(q[ip,1], eps)
        ul = q[ip,2]/ρl
        vl = q[ip,3]/ρl
        if ltheta
            θl = q[ip,4]/ρl
            pl = Cθ*(max(ρl*θl, zero(TT)))^γ
            c  = sqrt(max(γ*pl/ρl, zero(TT)))
        else
            Tl = max(q[ip,4]/ρl - TT(0.5)*(ul*ul + vl*vl), zero(TT))
            c  = sqrt(γ*Tl)
        end
        λ  = sqrt(ul*ul + vl*vl) + c
        h  = hnod[ip]
        ν_c = max(zero(TT), min(Cmax*h*λ, C1*h*h*ratio))
        ν   = Cmin > zero(TT) ? max(ν_c, Cmin*h*λ) : ν_c
        μd  = ρl*ν
        if ltheta
            μ_pnode[ip,1] = zero(TT)
            μ_pnode[ip,2] = visc_coeff[2]*μd
            μ_pnode[ip,3] = visc_coeff[3]*μd
            μ_pnode[ip,4] = visc_coeff[4]*(Pr/γm1)*μd
        else
            μ_pnode[ip,1] = visc_coeff[1]*ν
            μ_pnode[ip,2] = visc_coeff[2]*μd
            μ_pnode[ip,3] = visc_coeff[3]*μd
            μ_pnode[ip,4] = visc_coeff[4]*(Pr/γm1)*μd
        end
        for ieq = 5:neqs                       # passive tracers: kinematic ν (as the element form)
            μ_pnode[ip,ieq] = visc_coeff[ieq]*ν
        end
    end
    _dsgs_nodal_to_elements_2d!(μ_dsgs, μ_pnode, connijk, nelem, ngl)
    return nothing
end

# ================================================================================
# compute_dsgs_viscosity!(::DSGS_SW, ::NSD_2D)
#
# Marras-Nazarov DynSGS for the 2D non-linear shallow-water system
#
#     q = (H, Hu, Hv),     H the water depth above the bathymetry,
#
# after Marras, Kopera, Constantinescu, Suckale, Giraldo, Adv. Water
# Resour. 114 (2018) 45-63 (residual-based shock capturing for the SWE with
# CG/DG spectral elements), in the form of the Euler and MHD kernels of
# this file:
#
#     ν_res|e = C_1 · Δ² · max_i ‖R_i‖∞,e / ‖δq_i − ⟨δq_i⟩‖∞,Ω
#     ν_max|e = C_max · Δ · (‖v‖ + √(gH))∞,e
#     ν|e     = max(ν_floor, max(0, min(ν_max, ν_res))),  ν_floor = C_min Δ (‖v‖ + √(gH))∞,e
#
# with the BDF2 lumped-mass residual R_i of every equation (see the MHD
# header) and the statistics taken on the DEPARTURE δq = q − qe from the
# reference state qe = (He, 0, 0), the lake at rest of the case: the depth
# itself is cone-shaped over an island (‖H − ⟨H⟩‖ is the island, not the
# wave), while the solitary wave is a small perturbation of it. The
# denominators are floored at 10⁻³ of the still-water scales H̄, H̄√(gH̄)
# (H̄ the mean depth) so that a field that is uniform, or at rest,
# contributes 0/floor = 0.
#
# The velocity of the wave speed is Hu/max(H, h_min) with h_min the
# case's wet/dry threshold (:dsgs_swe_hmin), so a thin film does not
# produce |v| = |Hu|/ε; g is :dsgs_swe_g. The three slots receive the SAME
# kinematic ν (times the deck's :μ multipliers): the case's
# user_primitives! hands (H − He, Hu, Hv), so the operator is
# ∇·(ν∇(H − He)) on the continuity equation, which vanishes at the lake at
# rest, and the divergence of ν(∇(Hv) + ∇(Hv)ᵀ − ⅔∇·(Hv) I) on the momenta
# (the stress form of _expansion_visc! on the conserved momenta).
# ================================================================================
function compute_dsgs_viscosity!(μ_dsgs::AbstractMatrix{TT},
                                 ::DSGS_SW, ::NSD_2D,
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 qe::AbstractMatrix{TT},
                                 rhs_el::AbstractArray{TT},
                                 ω::AbstractVector{TT},
                                 Je::AbstractArray{TT},
                                 visc_coeff::AbstractVector{TT},
                                 avg::AbstractVector{TT},
                                 denom::AbstractVector{TT},
                                 wt::NTuple{3,TT},
                                 connijk::AbstractArray{TI,4},
                                 Δelem::AbstractVector{TT},
                                 g::TT, hmin::TT, C1::TT, Cmax::TT,
                                 comm,
                                 nelem::Int, ngl::Int;
                                 lglobal_norms::Bool=false,
                                 Cmin::TT=zero(TT),
                                 cutoff::TT=zero(TT)) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 3)
    rel  = TT(1.0e-3)
    eps  = TT(1.0e-16)

    # --- Pass 1: means of δq = q − qe and of the depth --------------------
    @inbounds for ieq = 1:neqs
        avg[ieq] = zero(TT)
    end
    Hsum = zero(TT)
    @inbounds for ie = 1:nelem, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,1]
        for ieq = 1:neqs
            avg[ieq] += q[ip,ieq] - qe[ip,ieq]
        end
        Hsum += q[ip,1]
    end
    inv_npts = one(TT)/max(TT(nelem*ngl*ngl), one(TT))
    if lglobal_norms
        npts_glob = MPI.Allreduce(TT(nelem*ngl*ngl), MPI.SUM, comm)
        MPI.Allreduce!(avg, MPI.SUM, comm)
        Hsum      = MPI.Allreduce(Hsum, MPI.SUM, comm)
        inv_npts  = one(TT)/max(npts_glob, one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq] *= inv_npts
    end
    H_avg = max(Hsum*inv_npts, hmin)

    # --- Pass 2: L∞ spreads of δq, floored at the still-water scales -------
    @inbounds for ieq = 1:neqs
        denom[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,1]
        for ieq = 1:neqs
            denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - qe[ip,ieq] - avg[ieq]))
        end
    end
    if lglobal_norms
        MPI.Allreduce!(denom, MPI.MAX, comm)
    end
    c_avg = sqrt(g*H_avg)
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*H_avg) + eps
        for ieq = 2:NRES
            denom[ieq] = _dsgs_denom(denom[ieq], rel*H_avg*c_avg) + eps
        end
    end

    # --- Pass 3: per element ------------------------------------------------
    @inbounds for ie = 1:nelem
        Δ     = Δelem[ie]/ngl
        ratio = zero(TT)
        wmax  = zero(TT)
        for j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,1]
            imK = one(TT)/(ω[i]*ω[j]*Je[ie,i,j])   # element lumped mass at the node
            for ieq = 1:NRES
                R = abs((wt[1]*q[ip,ieq] + wt[2]*q1[ip,ieq] + wt[3]*q2[ip,ieq]) - imK*rhs_el[ie,i,j,ieq])
                ratio = max(ratio, R/denom[ieq])
            end
            Hc = max(q[ip,1], zero(TT))
            Hd = max(q[ip,1], hmin)
            ul = q[ip,2]/Hd
            vl = q[ip,3]/Hd
            wmax = max(wmax, sqrt(ul*ul + vl*vl) + sqrt(g*Hc))
        end
        ν_res = C1*Δ*Δ*_dsgs_cut(ratio, cutoff)
        ν_max = Cmax*Δ*wmax
        ν     = max(zero(TT), min(ν_max, ν_res))
        ν     = Cmin > zero(TT) ? max(ν, Cmin*Δ*wmax) : ν
        for ieq = 1:neqs
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*ν
        end
    end
    return nothing
end

# ================================================================================
# compute_dsgs_viscosity_nodal!(::DSGS_SW, ::NSD_2D)
#
# The nodal (Dao & Nazarov) form of the shallow-water kernel: ν_i at every
# node from the assembled residual, the eq. 4.7 normalization with C_l on
# the departure δq = q − qe, h_i = Δ_K/(k+1), the wave speed |v_i| + √(gH_i),
# the C_min floor; one kinematic ν_i on the three slots. μ_dsgs receives the
# element means for the output staircase.
# ================================================================================
function compute_dsgs_viscosity_nodal!(μ_dsgs::AbstractMatrix{TT},
                                       μ_pnode::AbstractMatrix{TT},
                                       ::DSGS_SW, ::NSD_2D,
                                       q::AbstractMatrix{TT},
                                       q1::AbstractMatrix{TT},
                                       q2::AbstractMatrix{TT},
                                       qe::AbstractMatrix{TT},
                                       rhs_el::AbstractArray{TT},
                                       ω::AbstractVector{TT},
                                       Je::AbstractArray{TT},
                                       visc_coeff::AbstractVector{TT},
                                       avg::AbstractVector{TT},
                                       denom::AbstractVector{TT},
                                       qmin::AbstractVector{TT},
                                       qmax::AbstractVector{TT},
                                       nmin::AbstractMatrix{TT},
                                       nmax::AbstractMatrix{TT},
                                       hnod::AbstractVector{TT},
                                       Rnod::AbstractMatrix{TT},
                                       mnod::AbstractVector{TT},
                                       wt::NTuple{3,TT},
                                       connijk::AbstractArray{TI,4},
                                       Δelem::AbstractVector{TT},
                                       g::TT, hmin::TT, C1::TT, Cmax::TT, Cl::TT,
                                       comm,
                                       nelem::Int, ngl::Int, npoin::Int;
                                       lglobal_norms::Bool=false,
                                       Cmin::TT=zero(TT),
                                       cutoff::TT=zero(TT)) where {TT<:AbstractFloat, TI<:Integer}
    _DSGS_FROZEN[] && return nothing   # :dsgs_freeze_stage: keep this step's value

    neqs = size(μ_dsgs, 2)
    NRES = min(neqs, 3)
    rel  = TT(1.0e-3)
    eps  = TT(1.0e-16)
    k    = max(ngl - 1, 1)

    _dsgs_nodal_stats_2d!(q, connijk, Δelem, nelem, ngl, npoin, neqs, k,
                          avg, denom, qmin, qmax, nmin, nmax, hnod, lglobal_norms, comm; qe=qe)

    # mean depth for the floors of the spreads
    Hsum = zero(TT)
    @inbounds for ip = 1:npoin
        Hsum += q[ip,1]
    end
    inv_npts = one(TT)/max(TT(npoin), one(TT))
    if lglobal_norms
        npts_glob = MPI.Allreduce(TT(npoin), MPI.SUM, comm)
        Hsum      = MPI.Allreduce(Hsum, MPI.SUM, comm)
        inv_npts  = one(TT)/max(npts_glob, one(TT))
    end
    H_avg = max(Hsum*inv_npts, hmin)
    c_avg = sqrt(g*H_avg)
    @inbounds begin
        denom[1] = _dsgs_denom(denom[1], rel*H_avg)
        for ieq = 2:NRES
            denom[ieq] = _dsgs_denom(denom[ieq], rel*H_avg*c_avg)
        end
    end

    _dsgs_nodal_residual_2d!(Rnod, mnod, q, q1, q2, wt, rhs_el, ω, Je, connijk, nelem, ngl, npoin, NRES)
    @inbounds for ip = 1:npoin
        ratio = _dsgs_cut(_dsgs_nodal_ratio(Rnod, ip, NRES, denom, qmin, qmax, nmin, nmax, Cl, eps), cutoff)
        Hc = max(q[ip,1], zero(TT))
        Hd = max(q[ip,1], hmin)
        ul = q[ip,2]/Hd
        vl = q[ip,3]/Hd
        λ  = sqrt(ul*ul + vl*vl) + sqrt(g*Hc)
        h  = hnod[ip]
        ν_c = max(zero(TT), min(Cmax*h*λ, C1*h*h*ratio))
        ν   = Cmin > zero(TT) ? max(ν_c, Cmin*h*λ) : ν_c
        for ieq = 1:neqs
            μ_pnode[ip,ieq] = visc_coeff[ieq]*ν
        end
    end
    _dsgs_nodal_to_elements_2d!(μ_dsgs, μ_pnode, connijk, nelem, ngl)
    return nothing
end

# The BDF2 numerator, shared by both 3D branches.
#
# 3qⁿ - 4qⁿ⁻¹ + qⁿ⁻² is algebraically identical to 3(qⁿ - qⁿ⁻¹) - (qⁿ⁻¹ - qⁿ⁻²)
# and is not the same rounding: the direct form builds 3q and 4q¹ and cancels
# them, so its error is eps*|q| taken on the TOTAL state, which on an
# atmospheric column is ρθ ~ 360 rather than the perturbation ~ 1. Divided by
# 2Δt and by a floored denominator and multiplied by Δ², that noise is a
# spurious eddy viscosity on a fluid at rest. Differencing consecutive states
# gives an exact zero on a steady state instead.
@inline dsgs_bdf2(q, q1, q2, ip, ieq) =
    3*(q[ip,ieq] - q1[ip,ieq]) - (q1[ip,ieq] - q2[ip,ieq])

# ================================================================================
# DynSGS — 3D. TWO EQUATION SETS, TWO DIFFERENT MODELS.
#
# `:energy_equation` decides which, exactly as it does in 2D, and the two are
# not variants of each other -- they differ in the equation of state, in the
# wave speed, in what the normalising norms are taken on, in whether the
# coefficient comes out kinematic or dynamic, and in whether the mass equation
# is diffused at all. Getting the branch wrong is not a small error: the
# theta-form closure p = C0(ρθ)^γ evaluated on ρE ~ 2.5e5 J/m³ returns a
# "pressure" of order 1e14 Pa and a cap to match.
#
#   :energy_equation => "theta"    q = (ρ, ρu, ρv, ρw, ρθ [, ρqₓ …])
#                                  _dsgs_3d_theta!  — Marras, Nazarov &
#                                  Giraldo, JCP 301 (2015), eqs. (8)-(10).
#
#   :energy_equation => "energy"   q = (ρ, ρu, ρv, ρw, ρE [, ρqₓ …])
#                                  _dsgs_3d_energy! — Nazarov & Hoffman,
#                                  IJNMF 71 (2013), eqs. (3.4)-(3.7). The 3D
#                                  sibling of _dsgs_2d_energy! above, which is
#                                  what CompEuler/ffs_step runs.
#
# WHAT THE TWO SHARE. The residual itself (BDF2 on the step-cadenced history
# against M⁻¹·RHS), the per-element L∞, the min(cap, residual) structure, the
# filter width Δelem_filter/nop, and the decision to take the normalising
# norms on q − qe rather than on the total field (see the header of
# _dsgs_3d_theta! for why that matters on a stratified column, and note it
# degrades to the total field automatically when qe is uniform or zero, which
# is the shock-capturing case).
#
# WHAT THEY DO NOT SHARE
#
#                        theta form                energy form
#   EOS                  p = C₀(ρθ)^γ             p = (γ-1)(E - ½ρ|v|²)
#   wave speed           √(γp/ρ)                  √(γT), T = E/ρ - ½|v|²
#   momentum norm        per component            on the VECTOR ‖m - m̄‖
#   μ_res                C₁Δ²·max(Rᵢ/dᵢ)          C₁Δ²·‖ρ-ρ̄‖·max(Rᵢ/dᵢ)
#   μ_cap                C₂Δ(‖v‖+c)               C₂Δ‖ρ‖(‖v‖+c)
#   coefficient is       KINEMATIC → ×ρ̄_el        already DYNAMIC
#   mass equation        undiffused (Marras 10)   carries β∇ρ (N&H 3.3)
#   energy scale floor   1e-3·ρ̄·θ̄                 1e-3·ρ̄·c̄²
#
# The mass-diffusion difference is not a detail on the shock-capturing side:
# ffs_step's own deck records `:μ[1] = 0` as the single most destabilising
# change measured on that case.
#
# WHERE THE 3D SPLIT DIFFERS FROM THE 2D ONE, AND WHY IT HAS TO
# -------------------------------------------------------------
# In 2D the per-equation coefficients go straight into visc_coeff_dsgs, so
# each slot can carry its own formula. In 3D the coefficient reaches the RHS
# as ONE per-node scalar, sgs.μ_turb, and the split is whatever
# SGS_diffusion(::AbstractSGSModel, ::NSD_3D) makes of it — which is the
# standard LES one, Pr_t on the energy slot and Sc_t on the others. That is
# the price of going through the closure struct, and the closure struct is
# what buys the full stress tensor, :implicit_vdiff and the LES statistics
# (see SGS_DSGS in sgsStructs.jl).
#
# For the theta form the two agree: Pr_t IS the right split for a potential
# temperature. For the energy form they do not:
#
#   Nazarov & Hoffman eq. (3.7)      SGS_diffusion, 3D
#   κ = P/(γ-1)·μ,  P ≈ 0.1          κ = μ/Pr_t
#   β = μ/‖ρ‖_{∞,K}                  μ/Sc_t
#
# so a 3D shock-capturing run that wants the paper's coefficients sets them
# through the per-equation mask:
#
#   :μ[5] = Pr_t·P/(γ-1) = 0.7·0.1/0.4 = 0.175      to get κ = P/(γ-1)·μ
#   :μ[1] = Sc_t/ρ_typical                          to approximate β
#
# The second is only exact for a uniform ρ, which is why it is written here
# rather than applied silently: on a strongly compressed field β and μ/Sc_t
# differ by the local density ratio. If that matters for a case, the honest
# fix is a second per-node coefficient array, not a mask.
# ================================================================================
function compute_dsgs_viscosity!(sgs::SGS_DSGS{TT},
                                 ::NSD_3D,
                                 μ_dsgs::AbstractMatrix{TT},
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 qe::AbstractMatrix{TT},
                                 rhs::AbstractMatrix{TT},
                                 Minv::AbstractVector{TT},
                                 wres::AbstractVector{TT},
                                 visc_coeff::AbstractVector{TT},
                                 Δt::TT,
                                 connijk::AbstractArray{TI,4},
                                 Δelem_filter::AbstractVector{TT},
                                 Δfallback::TT,
                                 nop::Int,
                                 PhysConst::PhysicalConst{TT},
                                 comm,
                                 nelem::Int, ngl::Int, neqs::Int;
                                 lpert::Bool=false,
                                 lglobal_norms::Bool=false) where {TT<:AbstractFloat, TI<:Integer}

    if sgs.ltheta_eqn
        _dsgs_3d_theta!(sgs, μ_dsgs, q, q1, q2, qe, rhs, Minv, wres, visc_coeff,
                        Δt, connijk, Δelem_filter, Δfallback, nop, PhysConst,
                        comm, nelem, ngl, neqs; lpert = lpert,
                        lglobal_norms = lglobal_norms)
    else
        _dsgs_3d_energy!(sgs, μ_dsgs, q, q1, q2, qe, rhs, Minv, wres, visc_coeff,
                         Δt, connijk, Δelem_filter, Δfallback, nop, PhysConst,
                         comm, nelem, ngl, neqs; lpert = lpert,
                         lglobal_norms = lglobal_norms)
    end
    return nothing
end

# ================================================================================
# DynSGS — 3D, compressible Euler in POTENTIAL-TEMPERATURE form
#          q = (ρ, ρu, ρv, ρw, ρθ [, ρq_x ...])
#
#   S. Marras, M. Nazarov, F. X. Giraldo, "Stabilized high-order Galerkin
#   methods based on a parameter-free dynamic SGS model for LES",
#   J. Comput. Phys. 301 (2015) 77-101, eqs. (8)-(10).
#
# This is the 3D sibling of compute_dsgs_viscosity!(::DSGS, ::NSD_2D) above.
# Three things are genuinely different, and each of them is a correctness
# requirement rather than a preference.
#
# 1. IT WRITES INTO A CLOSURE STRUCT, NOT INTO visc_coeff_dsgs.
#
#    The 2D path packs one number per element into visc_coeff_dsgs[ieq] and
#    lets the scalar `visc_coeff[ieq]*grad(primitive)` kernel apply it. The 3D
#    viscous kernel is not that: it is the full stress tensor
#    tau_ij = mu(du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij, and it is
#    reached only through the `sgs::AbstractSGSModel` method of
#    _expansion_visc!, which reads SGS_diffusion(..., sgs, ...). Filling
#    sgs.mu_turb therefore gives DynSGS the correct 3D stress tensor for free,
#    and with it a truthful viscous row in the CFL table, a working
#    :implicit_vdiff, and correct subfilter stresses in the LES statistics --
#    all three read the same struct. See the note on SGS_DSGS in sgsStructs.jl.
#
# 2. THE NORMALISING SCALES ARE TAKEN ON THE PERTURBATION, NOT THE TOTAL FIELD.
#
#    Eq. (9) divides each residual by ‖q_i - <q_i>‖_inf over the domain. On the
#    2D rising bubble the background is nearly uniform and it makes little
#    difference which state that norm is taken on. On a 5 km stratified column
#    it decides whether the model does anything at all:
#
#        field    ‖q - <q>‖_inf on the TOTAL state   turbulent scale
#        rho      ~3.5e-1 kg/m^3  (hydrostatic)      ~1e-3
#        rho*th   ~6.5e+1 K kg/m^3 (the sounding)    ~5e-1
#
#    i.e. the hydrostatic background is 100-300x the turbulence the sensor is
#    supposed to see, so a denominator built on the total state divides the
#    residual by the wrong number by two orders of magnitude and switches
#    DynSGS off exactly where an LES needs it. The norms here are therefore
#    taken on q - qe, the departure from the reference sounding, which is the
#    quantity whose spread is the flow's own scale. The BDF2 numerator is
#    unaffected: 3qe - 4qe + qe = 0, so subtracting a time-independent
#    reference state changes nothing there.
#
# 3. The 3D residual model uses the supplied lengths divided by nop.
#    The 2D residual model divides by ngl.
#
# DENOMINATOR FLOORS. Every field of this problem starts horizontally uniform,
# so ‖q'_i - <q'_i>‖_inf is exactly zero at t = 0 for every slot and the ratio
# R_i/denom_i would be garbage rather than large. Each denominator is floored at
# 1e-3 of that field's natural scale, built from the domain-mean TOTAL state:
#
#     rho                1e-3 * rhobar
#     rho u, rho v, rho w 1e-3 * rhobar * cbar
#     rho theta          1e-3 * rhobar * thetabar
#     other scalars      1e-3 * <|q_i|>
#
# A degenerate field then contributes 0/floor = 0 rather than 0/eps.
#
# THE CAP IS LOOSE IN A LOW-MACH FLOW, AND THAT IS NOT A BUG BUT IT IS WORTH
# KNOWING. mu_max = C2*Delta*(‖v‖+c) is the first-order-upwind viscosity, and in
# an atmosphere c ~ 340 m/s against ‖v‖ ~ 10, so at Delta = 40 m it is
# 0.5*40*350 = 7000 m^2/s -- two to three orders above anything a PBL closure
# produces. min(mu_max, mu_res) therefore never binds here and mu_res governs
# alone, which is the regime the model is designed for; the cap is doing its
# job as a safety net for the shock case it was written for, not as a limiter
# on this one. Lower :dsgs_C2 if you want it to bite.
#
# MPI. <q_i> and ‖q_i - <q_i>‖ are DOMAIN norms by definition, so with
# :ldsgs_global_norms they are Allreduced -- two small collectives per RHS
# call. Rank-local (the default) costs no communication but makes the eddy
# viscosity depend on the partitioning, which is fine for a production run and
# not fine for a rank-count study.
# ================================================================================
function _dsgs_3d_theta!(sgs::SGS_DSGS{TT},
                                 μ_dsgs::AbstractMatrix{TT},
                                 q::AbstractMatrix{TT},
                                 q1::AbstractMatrix{TT},
                                 q2::AbstractMatrix{TT},
                                 qe::AbstractMatrix{TT},
                                 rhs::AbstractMatrix{TT},
                                 Minv::AbstractVector{TT},
                                 wres::AbstractVector{TT},
                                 visc_coeff::AbstractVector{TT},
                                 Δt::TT,
                                 connijk::AbstractArray{TI,4},
                                 Δelem_filter::AbstractVector{TT},
                                 Δfallback::TT,
                                 nop::Int,
                                 PhysConst::PhysicalConst{TT},
                                 comm,
                                 nelem::Int, ngl::Int, neqs::Int;
                                 lpert::Bool=false,
                                 lglobal_norms::Bool=false) where {TT<:AbstractFloat, TI<:Integer}

    avg   = sgs.avg
    denom = sgs.denom
    scale = sgs.scale
    ν_el  = sgs.ν_el
    μ_el  = sgs.μ_el

    C1  = sgs.C1
    C2  = sgs.C2
    γ   = PhysConst.γ
    C0  = PhysConst.C0
    eps = TT(1.0e-16)

    inv2Δt = one(TT)/(TT(2)*Δt)
    npts   = nelem*ngl*ngl*ngl

    # `Δelem_filter` is per element; `Δfallback` (mesh.Δeffective_l) is the one
    # number for the whole domain kept for meshes built before that array
    # existed. Same test as _viscous_rhs_el_3d!, so the two cannot drift.
    luse_local_Δ = length(Δelem_filter) == nelem && nop > 0

    #--- Pass 1: means of the perturbation, and of |total| for the floors ----
    @inbounds for ieq = 1:neqs
        avg[ieq]   = zero(TT)
        scale[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,k]
        for ieq = 1:neqs
            # ⟨q⟩ and ‖q-⟨q⟩‖ are taken on the STORED PROGNOSTIC VARIABLE, with
            # no qe arithmetic -- eq. (9) to the letter, and the same as every
            # other path in this file. `scale` carries the mean TOTAL state
            # instead, because the FLOORS below are physical scales (ρ̄, c̄) and
            # those are not defined on a perturbation.
            avg[ieq]   += q[ip,ieq]
            scale[ieq] += lpert ? q[ip,ieq] + qe[ip,ieq] : q[ip,ieq]
        end
    end
    if lglobal_norms
        MPI.Allreduce!(avg,   MPI.SUM, comm)
        MPI.Allreduce!(scale, MPI.SUM, comm)
        npts_g = MPI.Allreduce(npts, MPI.SUM, comm)
        invn   = one(TT)/max(TT(npts_g), one(TT))
    else
        invn = one(TT)/max(TT(npts), one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq]   *= invn
        scale[ieq] *= invn
    end

    #--- Pass 2: L∞ of |q' - <q'>| ------------------------------------------
    @inbounds for ieq = 1:neqs
        denom[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,k]
        for ieq = 1:neqs
            denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
        end
    end
    lglobal_norms && MPI.Allreduce!(denom, MPI.MAX, comm)

    #--- Denominator floors, built from the mean TOTAL state ----------------
    # `raw` keeps the measured norm and `floors` the floor, so the gate below
    # can tell "this field has structure" from "this field is still flat".
    raw    = sgs.raw
    floors = sgs.floors
    @inbounds for ieq = 1:neqs
        raw[ieq] = denom[ieq]
    end
    ρ̄  = max(abs(scale[1]), eps)
    θ̄  = neqs >= 5 ? max(abs(scale[5]), eps)/ρ̄ : TT(300)
    p̄  = C0*(max(ρ̄*θ̄, zero(TT)))^γ
    c̄  = sqrt(max(γ*p̄/ρ̄, zero(TT)))
    FLOOR = TT(1.0e-3)
    @inbounds begin
        floors[1] = FLOOR*ρ̄
        for ieq = 2:min(neqs,4); floors[ieq] = FLOOR*ρ̄*c̄; end
        neqs >= 5 && (floors[5] = FLOOR*ρ̄*θ̄)
        for ieq = 6:neqs; floors[ieq] = FLOOR*max(abs(scale[ieq]), eps); end
        denom[1] = max(denom[1] + eps, FLOOR*ρ̄)
        for ieq = 2:min(neqs,4)
            denom[ieq] = max(denom[ieq] + eps, FLOOR*ρ̄*c̄)
        end
        if neqs >= 5
            denom[5] = max(denom[5] + eps, FLOOR*ρ̄*θ̄)
        end
        for ieq = 6:neqs
            denom[ieq] = max(denom[ieq] + eps, FLOOR*max(abs(scale[ieq]), eps))
        end
    end

    #--- A DENOMINATOR THAT IS STILL ITS FLOOR MEANS THAT FIELD HAS NO SCALE
    #    YET, AND ITS RESIDUAL MUST NOT DRIVE THE COEFFICIENT.
    #
    # The floors exist so that a field with ‖q-⟨q⟩‖ = 0 gives 0/floor = 0
    # instead of 0/eps. They are physical scales, and for the momenta that
    # scale is ACOUSTIC: 1e-3·ρ̄·c̄ = 0.25 kg/(m²s) here, i.e. |u| = 0.33 m/s in
    # an atmosphere whose flow speeds are 10 m/s. A bubble starting from rest
    # therefore spends its first seconds dividing a real vertical-momentum
    # tendency (buoyancy, ρgΔθ/θ ≈ 0.065) by a floor 40x below the scale the
    # flow will actually reach, and the ratio comes out O(1) 1/s -- which at
    # Δ² = 62500 m² is μ ≈ 4e4, i.e. straight into the C₂Δ(‖v‖+c) cap, before
    # any flow exists at all. Measured: that is what killed rtb3d_dsgs at
    # t = 1.5 s, on eq. 4, at interior nodes, with denom[4] sitting exactly on
    # its floor of 0.246.
    #
    # The fix is not a bigger floor -- that is tuning. It is to use the floor
    # as a GATE rather than as a value: while a denominator is still the floor,
    # that equation has no resolved scale for the residual to be measured
    # against, so it is excluded from the max. Setting it to Inf does that
    # branch-free, and makes it visible in the monitor. Each equation rejoins
    # by itself the moment its own field develops structure above the floor
    # (for the momenta here, within a few seconds).
    #
    # If every denominator is at its floor -- the t = 0 state of any case that
    # starts uniform -- the ratio is 0 and the model is off, which is correct:
    # there is nothing yet to stabilise.
    #
    # NOT applied to the 1D or 2D paths. 1D carries no floors at all, and the
    # 2D ones are what CompEuler/sod1d, theta_dsgs and ffs_step were tuned
    # against; the same change is very likely right for them too, but that is a
    # measurement to make on those cases, not one to make blind.
    @inbounds for ieq = 1:neqs
        raw[ieq] <= floors[ieq] && (denom[ieq] = TT(Inf))
    end

    #--- Pass 3: per-element residual L∞, wave-speed cap, coefficient -------
    DSGS_MONITOR[] && fill!(DSGS_DBG, 0.0)
    @inbounds for ie = 1:nelem
        Δ  = luse_local_Δ ? Δelem_filter[ie]/nop : Δfallback
        Δ2 = Δ*Δ

        ratio = zero(TT)     # max_i ‖R_i‖_{∞,e} / denom_i
        uTmx  = zero(TT)     # (‖v‖ + c)_{∞,e}
        ρ_el  = zero(TT)

        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            Mi = Minv[ip]

            # Strong-form residual. params.RHS holds the DSS-assembled WEAK
            # form at this point in _build_rhs! (the mass-matrix division
            # happens at the end), so it MUST be premultiplied by M^-1 for the
            # subtraction against dq/dt to be dimensionally a residual at all.
            #
            # THE BDF2 STENCIL IS EVALUATED AS 3(q - q1) - (q1 - q2), WHICH IS
            # THE SAME NUMBER AND NOT THE SAME ROUNDING.
            #
            #     3q - 4q1 + q2  =  3(q - q1) - (q1 - q2)
            #
            # exactly, but the left form forms 3q and 4q1 first and then
            # cancels them, so its rounding error is eps*|q| -- taken on the
            # TOTAL state, which on this problem is rho*theta ~ 360 and not the
            # perturbation ~ 1. Divided by 2*dt and by a FLOORED denominator
            # (1e-3*rho*theta) and multiplied by Delta^2 = 1600 m^2, that noise
            # comes out as a spurious eddy viscosity on a state that is exactly
            # steady:
            #
            #     3*1.2 - 4*1.2 + 1.2 = -4.4e-16    (not 0)
            #     -> nu ~ 6e-10 m^2/s on a fluid at rest
            #
            # Harmless in magnitude, and still wrong in kind: this model's
            # entire claim is that an exact solution gets ZERO viscosity, and a
            # sensor with a floor under it should not be reporting the floating
            # point representation of the background state. The right form
            # differences CONSECUTIVE states, whose difference is O(dq), so a
            # steady state gives an exact zero and the noise on a moving one
            # scales with the change rather than with the state. Measured on
            # the same case: 6e-10 -> 0.
            for ieq = 1:neqs
                dq = TT(3)*(q[ip,ieq] - q1[ip,ieq]) - (q1[ip,ieq] - q2[ip,ieq])
                R  = wres[ip]*abs(dq*inv2Δt - Mi*rhs[ip,ieq])
                r  = R/denom[ieq]
                ratio = max(ratio, r)
                # Debug record, opt-in. The branch is on a Ref{Bool} that does
                # not change during a run, so it predicts perfectly.
                DSGS_MONITOR[] && _dsgs_dbg!(r, ip, ieq, R)
            end

            ρl = lpert ? q[ip,1] + qe[ip,1] : q[ip,1]
            ρl = ρl > zero(TT) ? ρl : eps
            ul = q[ip,2]/ρl
            vl = q[ip,3]/ρl
            wl = q[ip,4]/ρl
            θl = lpert ? (q[ip,5] + qe[ip,5])/ρl : q[ip,5]/ρl
            pl = C0*(max(ρl*θl, zero(TT)))^γ
            cl = sqrt(max(γ*pl/ρl, zero(TT)))
            uTmx = max(uTmx, sqrt(ul*ul + vl*vl + wl*wl) + cl)
            ρ_el += ρl
        end
        ρ_el /= TT(ngl*ngl*ngl)

        μ_res = C1*Δ2*ratio          # kinematic, m²/s
        μ_max = C2*Δ*uTmx            # kinematic, m²/s
        ν     = max(zero(TT), min(μ_max, μ_res))

        ν_el[ie] = ν
        # DYNAMIC from here on: SGS_diffusion(::AbstractSGSModel, ::NSD_3D)
        # returns μ_turb straight into the stress tensor, whose primitives are
        # u, v, w and θ — so the coefficient it wants is ρ·ν, exactly as for
        # Smagorinsky (which builds μ_turb = ρ ℓ² |S|).
        μ_el[ie] = ρ_el*ν

        # The per-equation μ_dsgs matrix is DIAGNOSTIC ONLY here: it is what
        # broadcast_dsgs_to_nodes! writes to VTK as mu_dsgs_<var>. What the RHS
        # actually applies comes from μ_el via SGS_diffusion, so these entries
        # mirror that split rather than defining it —
        #     mass     visc_coeff[1]·μ/Sc_t   (0 with the usual :μ[1] = 0)
        #     momentum visc_coeff[ieq]·μ
        #     θ        visc_coeff[5]·μ/Pr_t
        # exactly the three branches of SGS_diffusion.
        μd = μ_el[ie]
        μ_dsgs[ie,1] = visc_coeff[1]*μd/sgs.Sc_t
        for ieq = 2:min(neqs,4)
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μd
        end
        if neqs >= 5
            μ_dsgs[ie,5] = visc_coeff[5]*μd/sgs.Pr_t
        end
        for ieq = 6:neqs
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μd/sgs.Sc_t
        end
    end

    return nothing
end

# ================================================================================
# DynSGS — 3D, compressible Euler/Navier-Stokes in TOTAL-ENERGY form
#          q = (ρ, ρu, ρv, ρw, ρE [, ρq_x ...])
#
#   M. Nazarov, J. Hoffman, "Residual-based artificial viscosity for
#   simulation of turbulent compressible flow using adaptive finite element
#   methods", Int. J. Numer. Meth. Fluids 71 (2013) 339-357, eqs. (3.4)-(3.7).
#
# The 3D sibling of _dsgs_2d_energy! above -- the path CompEuler/ffs_step
# runs -- and it is transcribed from it term for term rather than adapted from
# the theta-form 3D path, because the two models differ in more than a
# dimension. What changes going from 2D to 3D is only that the momentum vector
# has three components; every formula is the 2D one.
#
#     R_ρ = (3ρⁿ - 4ρⁿ⁻¹ + ρⁿ⁻²)/(2Δt) - M⁻¹RHS_ρ
#     R_m = the same on (ρu, ρv, ρw), taken as a VECTOR norm
#     R_E = the same on ρE
#
#     μ|K   = min( C₂·h·‖ρ‖_{∞,K}·‖ ‖v‖+√(γT) ‖_{∞,K} ,
#                  C₁·h²·‖ρ-ρ̄‖_{∞,Ω}·max_i ‖R_i‖_{∞,K}/‖q_i-⟨q_i⟩‖_{∞,Ω} )
#
# with T = E/ρ - ½‖v‖² the paper's temperature in its cv = 1 scaling
# (p = (γ-1)ρT, eq. 2.3), so c = √(γT) is the sound speed and stays
# dimensionally consistent in SI.
#
# NOTE μ IS ALREADY DYNAMIC HERE. Both branches of the min carry a density --
# the leading ‖ρ-ρ̄‖ in μ_res and the ‖ρ‖_{∞,K} in μ_cap -- so unlike the
# theta path there is NO ρ̄_el multiplication at the end. Applying one would
# be a factor of ρ, which at 1.2 kg/m³ is quiet and at the 5x compression
# behind a Mach-3 bow shock is not.
#
# THE MOMENTUM NORM IS ON THE VECTOR, not per component: ‖m - m̄‖_{∞,Ω} and
# ‖R_m‖_{∞,K}, exactly as the paper writes them and as _dsgs_2d_energy! does.
# Per-component norms would make the sensor depend on the orientation of the
# mesh relative to the flow, which for a shock at an angle to the grid is
# precisely the case that matters.
#
# NORMALISATION ON q - qe. Shared with the theta path, and it costs nothing
# here: a shock-capturing case has a uniform or zero reference state, so
# q - qe IS q and this reduces to the paper's expression. It is kept because a
# 3D total-energy ATMOSPHERE (:energy_equation => "energy" with a sounding,
# which is what CompEuler/giga_les_MOST is) has the same 100-300x hydrostatic
# background the theta path has to divide out.
#
# The per-equation split is SGS_diffusion's, not eq. (3.7)'s -- see the
# dispatcher above for the two mask values that recover the paper's.
# ================================================================================
function _dsgs_3d_energy!(sgs::SGS_DSGS{TT},
                          μ_dsgs::AbstractMatrix{TT},
                          q::AbstractMatrix{TT},
                          q1::AbstractMatrix{TT},
                          q2::AbstractMatrix{TT},
                          qe::AbstractMatrix{TT},
                          rhs::AbstractMatrix{TT},
                          Minv::AbstractVector{TT},
                          wres::AbstractVector{TT},
                          visc_coeff::AbstractVector{TT},
                          Δt::TT,
                          connijk::AbstractArray{TI,4},
                          Δelem_filter::AbstractVector{TT},
                          Δfallback::TT,
                          nop::Int,
                          PhysConst::PhysicalConst{TT},
                          comm,
                          nelem::Int, ngl::Int, neqs::Int;
                          lpert::Bool=false,
                          lglobal_norms::Bool=false) where {TT<:AbstractFloat, TI<:Integer}

    avg   = sgs.avg
    denom = sgs.denom
    scale = sgs.scale
    ν_el  = sgs.ν_el
    μ_el  = sgs.μ_el

    C1  = sgs.C1
    C2  = sgs.C2
    γ   = PhysConst.γ
    γm1 = γ - one(TT)
    eps = TT(1.0e-16)

    inv2Δt = one(TT)/(TT(2)*Δt)
    npts   = nelem*ngl*ngl*ngl

    luse_local_Δ = length(Δelem_filter) == nelem && nop > 0

    #--- Pass 1: means of the perturbation, and signed means of the total ----
    @inbounds for ieq = 1:neqs
        avg[ieq]   = zero(TT)
        scale[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,k]
        for ieq = 1:neqs
            # See _dsgs_3d_theta!: the norms are on the stored prognostic
            # variable, `scale` on the total, because the floors are physical.
            avg[ieq]   += q[ip,ieq]
            scale[ieq] += lpert ? q[ip,ieq] + qe[ip,ieq] : q[ip,ieq]
        end
    end
    if lglobal_norms
        MPI.Allreduce!(avg,   MPI.SUM, comm)
        MPI.Allreduce!(scale, MPI.SUM, comm)
        npts_g = MPI.Allreduce(npts, MPI.SUM, comm)
        invn   = one(TT)/max(TT(npts_g), one(TT))
    else
        invn = one(TT)/max(TT(npts), one(TT))
    end
    @inbounds for ieq = 1:neqs
        avg[ieq]   *= invn
        scale[ieq] *= invn
    end

    #--- Pass 2: L∞ norms. Slot 2 carries the MOMENTUM VECTOR norm for all
    #    three components; slots 3 and 4 are left at zero and never read, so
    #    the ratio below cannot pick up a per-component norm by accident.
    @inbounds for ieq = 1:neqs
        denom[ieq] = zero(TT)
    end
    @inbounds for ie = 1:nelem, k = 1:ngl, j = 1:ngl, i = 1:ngl
        ip = connijk[ie,i,j,k]
        du = q[ip,2] - avg[2]
        dv = q[ip,3] - avg[3]
        dw = q[ip,4] - avg[4]
        denom[2] = max(denom[2], sqrt(du*du + dv*dv + dw*dw))
        for ieq in (1, 5)
            ieq <= neqs || continue
            denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
        end
        for ieq = 6:neqs
            denom[ieq] = max(denom[ieq], abs(q[ip,ieq] - avg[ieq]))
        end
    end
    lglobal_norms && MPI.Allreduce!(denom, MPI.MAX, comm)

    #--- Floors, from the mean TOTAL state -----------------------------------
    #
    # A uniform free stream -- the t = 0 state of a shock tube or a supersonic
    # inflow -- has ‖q - ⟨q⟩‖ = 0 identically, and R/eps would pin μ at the cap
    # over the whole domain before any structure exists. Same 1e-3 fractions
    # as _dsgs_2d_energy!.
    ρ̄  = max(abs(scale[1]), eps)
    Ē  = neqs >= 5 ? scale[5]/ρ̄ : zero(TT)
    KĒ = TT(0.5)*(scale[2]*scale[2] + scale[3]*scale[3] + scale[4]*scale[4])/(ρ̄*ρ̄)
    T̄  = max(Ē - KĒ, eps)
    c̄  = sqrt(max(γ*T̄, eps))
    FLOOR = TT(1.0e-3)
    raw    = sgs.raw
    floors = sgs.floors
    @inbounds for ieq = 1:neqs
        raw[ieq] = denom[ieq]
    end
    @inbounds begin
        floors[1] = FLOOR*ρ̄
        floors[2] = FLOOR*ρ̄*c̄
        floors[3] = floors[2]; floors[4] = floors[2]
        neqs >= 5 && (floors[5] = FLOOR*ρ̄*c̄*c̄)
        for ieq = 6:neqs; floors[ieq] = FLOOR*max(abs(scale[ieq]), eps); end
        denom[1] = max(denom[1], FLOOR*ρ̄)        + eps
        denom[2] = max(denom[2], FLOOR*ρ̄*c̄)      + eps
        if neqs >= 5
            denom[5] = max(denom[5], FLOOR*ρ̄*c̄*c̄) + eps
        end
        for ieq = 6:neqs
            denom[ieq] = max(denom[ieq] + eps, FLOOR*max(abs(scale[ieq]), eps))
        end
    end
    # Floor-as-gate; see the identical block in _dsgs_3d_theta! for why.
    @inbounds for ieq = 1:neqs
        ieq in (3, 4) && continue          # the momentum norm lives in slot 2
        raw[ieq] <= floors[ieq] && (denom[ieq] = TT(Inf))
    end
    dρ = denom[1] === TT(Inf) ? max(raw[1], floors[1]) : denom[1]

    #--- Pass 3: per element -------------------------------------------------
    DSGS_MONITOR[] && fill!(DSGS_DBG, 0.0)
    @inbounds for ie = 1:nelem
        Δ  = luse_local_Δ ? Δelem_filter[ie]/nop : Δfallback
        Δ2 = Δ*Δ

        ratio = zero(TT)     # max_i ‖R_i‖_{∞,e} / denom_i
        wmax  = zero(TT)     # ‖ ‖v‖ + √(γT) ‖_{∞,e}
        ρmax  = zero(TT)     # ‖ρ‖_{∞,e}
        ρ_el  = zero(TT)

        for k = 1:ngl, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]
            Mi = Minv[ip]

            # dsgs_bdf2 is 3q - 4q1 + q2 written as 3(q-q1) - (q1-q2): same
            # number, eps*|dq| of cancellation instead of eps*|q|. A named
            # helper rather than a closure over `ip` -- a closure capturing a
            # loop variable boxes it, and this is the innermost loop of the
            # model.
            # w = 0 on a domain boundary; see dsgs_wres in params_setup.jl.
            w   = wres[ip]
            Rρ  = w*abs(dsgs_bdf2(q, q1, q2, ip, 1)*inv2Δt - Mi*rhs[ip,1])
            Rmu = dsgs_bdf2(q, q1, q2, ip, 2)*inv2Δt - Mi*rhs[ip,2]
            Rmv = dsgs_bdf2(q, q1, q2, ip, 3)*inv2Δt - Mi*rhs[ip,3]
            Rmw = dsgs_bdf2(q, q1, q2, ip, 4)*inv2Δt - Mi*rhs[ip,4]
            Rm  = w*sqrt(Rmu*Rmu + Rmv*Rmv + Rmw*Rmw)
            ratio = max(ratio, Rρ/denom[1], Rm/denom[2])
            DSGS_MONITOR[] && (_dsgs_dbg!(Rρ/denom[1], ip, 1, Rρ);
                               _dsgs_dbg!(Rm/denom[2], ip, 2, Rm))
            if neqs >= 5
                RE = w*abs(dsgs_bdf2(q, q1, q2, ip, 5)*inv2Δt - Mi*rhs[ip,5])
                ratio = max(ratio, RE/denom[5])
                DSGS_MONITOR[] && _dsgs_dbg!(RE/denom[5], ip, 5, RE)
            end
            for ieq = 6:neqs
                Rq = w*abs(dsgs_bdf2(q, q1, q2, ip, ieq)*inv2Δt - Mi*rhs[ip,ieq])
                ratio = max(ratio, Rq/denom[ieq])
                DSGS_MONITOR[] && _dsgs_dbg!(Rq/denom[ieq], ip, ieq, Rq)
            end

            ρl = lpert ? q[ip,1] + qe[ip,1] : q[ip,1]
            ρl = ρl > zero(TT) ? ρl : eps
            ul = q[ip,2]/ρl
            vl = q[ip,3]/ρl
            wl = q[ip,4]/ρl
            El = neqs >= 5 ? (lpert ? (q[ip,5] + qe[ip,5])/ρl : q[ip,5]/ρl) : zero(TT)
            # T = E/ρ - ½‖v‖², clamped at zero so a transient negative internal
            # energy in an under-resolved cell cannot produce a NaN wave speed.
            Tl = max(El - TT(0.5)*(ul*ul + vl*vl + wl*wl), zero(TT))
            wmax = max(wmax, sqrt(ul*ul + vl*vl + wl*wl) + sqrt(γ*Tl))
            ρmax = max(ρmax, ρl)
            ρ_el += ρl
        end
        ρ_el /= TT(ngl*ngl*ngl)

        # eq. (3.5)-(3.6). BOTH branches carry a density, so this is DYNAMIC
        # already and must NOT be multiplied by ρ̄_el.
        μ_res = C1*Δ2*dρ*ratio
        μ_cap = C2*Δ*ρmax*wmax
        μ     = max(zero(TT), min(μ_cap, μ_res))

        μ_el[ie] = μ
        ν_el[ie] = μ/max(ρ_el, eps)      # kinematic, for reporting only

        # Diagnostic slots for VTK, mirroring the split SGS_diffusion applies.
        # Slot 1 is NOT zero here: eq. (3.3) carries beta*grad(rho) in the mass
        # flux and ffs_step's deck records :μ[1] = 0 as the single most
        # destabilising change measured on that case.
        μ_dsgs[ie,1] = visc_coeff[1]*μ/sgs.Sc_t
        for ieq = 2:min(neqs,4)
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μ
        end
        if neqs >= 5
            μ_dsgs[ie,5] = visc_coeff[5]*μ/sgs.Pr_t
        end
        for ieq = 6:neqs
            μ_dsgs[ie,ieq] = visc_coeff[ieq]*μ/sgs.Sc_t
        end
    end

    return nothing
end


# ================================================================================
# compute_sgs_cache!(::SGS_DSGS, ..., ::NSD_3D)
#
# The per-element half of DynSGS-3D. compute_dsgs_viscosity! has already run
# for the whole mesh and left this element's coefficient in sgs.μ_el[iel]; all
# that is left per element is
#
#   * broadcast μ_el[iel] onto the element's nodes in μ_turb, which is what
#     SGS_diffusion reads inside the ieq loop that follows this call;
#   * fill Sij, which DynSGS itself does not need but les_statistics.jl does
#     (_fill_sgs_cached!, the branch taken whenever params.sgs is a closure);
#   * optionally ADD the Smagorinsky viscosity — see :dsgs_add_smagorinsky on
#     the struct for why that switch exists.
#
# N² and f_Ri are filled when :lrichardson is on so the diagnostic fields mean
# the same thing they do under SMAG. They multiply the SMAGORINSKY part only:
# a residual is not a strain rate and a buoyancy stability function has no
# business rescaling it — the residual already knows whether the flow is doing
# anything.
# ================================================================================
function compute_sgs_cache!(sgs::SGS_DSGS,
                            uprimitive,
                            mp, uaux,
                            ngl, dψ,
                            dξdx, dξdy, dξdz,
                            dηdx, dηdy, dηdz,
                            dζdx, dζdy, dζdz,
                            connijk, iel, Δ2,
                            micro, ::NSD_3D)

    lrichardson = sgs.lrichardson
    ladd_smag   = sgs.ladd_smagorinsky
    g       = sgs.g
    Pr_t    = sgs.Pr_t
    C_s2    = sgs.C_s2
    karman  = sgs.karman
    lwall_damping = sgs.lwall_damping
    zwall   = sgs.zwall
    lpert      = sgs.lpert
    theta_base = sgs.theta_base
    μ_e     = sgs.μ_el[iel]

    for m = 1:ngl, l = 1:ngl, k = 1:ngl
        ip = connijk[iel, k, l, m]

        dudξ = 0.0; dudη = 0.0; dudζ = 0.0
        dvdξ = 0.0; dvdη = 0.0; dvdζ = 0.0
        dwdξ = 0.0; dwdη = 0.0; dwdζ = 0.0
        dθdξ = 0.0; dθdη = 0.0; dθdζ = 0.0

        for ii = 1:ngl
            dudξ += dψ[ii,k] * uprimitive[ii,l,m,2]
            dudη += dψ[ii,l] * uprimitive[k,ii,m,2]
            dudζ += dψ[ii,m] * uprimitive[k,l,ii,2]
            dvdξ += dψ[ii,k] * uprimitive[ii,l,m,3]
            dvdη += dψ[ii,l] * uprimitive[k,ii,m,3]
            dvdζ += dψ[ii,m] * uprimitive[k,l,ii,3]
            dwdξ += dψ[ii,k] * uprimitive[ii,l,m,4]
            dwdη += dψ[ii,l] * uprimitive[k,ii,m,4]
            dwdζ += dψ[ii,m] * uprimitive[k,l,ii,4]
            dθdξ += dψ[ii,k] * uprimitive[ii,l,m,5]
            dθdη += dψ[ii,l] * uprimitive[k,ii,m,5]
            dθdζ += dψ[ii,m] * uprimitive[k,l,ii,5]
            if lpert
                # PERT: uprimitive[5] is theta', so this sum is dtheta'/dz and
                # misses the base-state stratification -- the whole of N2 above
                # the boundary layer. Same operator, same nodes, so the two
                # sums add to the derivative of the TOTAL theta exactly.
                dθdξ += dψ[ii,k] * theta_base[connijk[iel,ii,l,m]]
                dθdη += dψ[ii,l] * theta_base[connijk[iel,k,ii,m]]
                dθdζ += dψ[ii,m] * theta_base[connijk[iel,k,l,ii]]
            end
        end

        dξdx_klm = dξdx[iel,k,l,m];  dξdy_klm = dξdy[iel,k,l,m];  dξdz_klm = dξdz[iel,k,l,m]
        dηdx_klm = dηdx[iel,k,l,m];  dηdy_klm = dηdy[iel,k,l,m];  dηdz_klm = dηdz[iel,k,l,m]
        dζdx_klm = dζdx[iel,k,l,m];  dζdy_klm = dζdy[iel,k,l,m];  dζdz_klm = dζdz[iel,k,l,m]

        dudx = dudξ*dξdx_klm + dudη*dηdx_klm + dudζ*dζdx_klm
        dudy = dudξ*dξdy_klm + dudη*dηdy_klm + dudζ*dζdy_klm
        dudz = dudξ*dξdz_klm + dudη*dηdz_klm + dudζ*dζdz_klm
        dvdx = dvdξ*dξdx_klm + dvdη*dηdx_klm + dvdζ*dζdx_klm
        dvdy = dvdξ*dξdy_klm + dvdη*dηdy_klm + dvdζ*dζdy_klm
        dvdz = dvdξ*dξdz_klm + dvdη*dηdz_klm + dvdζ*dζdz_klm
        dwdx = dwdξ*dξdx_klm + dwdη*dηdx_klm + dwdζ*dζdx_klm
        dwdy = dwdξ*dξdy_klm + dwdη*dηdy_klm + dwdζ*dζdy_klm
        dwdz = dwdξ*dξdz_klm + dwdη*dηdz_klm + dwdζ*dζdz_klm

        S11 = dudx
        S22 = dvdy
        S33 = dwdz
        S12 = 0.5*(dudy + dvdx)
        S13 = 0.5*(dudz + dwdx)
        S23 = 0.5*(dvdz + dwdy)

        sgs.S11[ip] = S11;  sgs.S22[ip] = S22;  sgs.S33[ip] = S33
        sgs.S12[ip] = S12;  sgs.S13[ip] = S13;  sgs.S23[ip] = S23

        S_ij_S_ij = S11*S11 + S22*S22 + S33*S33 + 2.0*(S12*S12 + S13*S13 + S23*S23)
        Sij2_val  = 2.0 * S_ij_S_ij

        N2_val = 0.0
        f_Ri_val = 1.0
        if lrichardson
            θ_ref  = uprimitive[k,l,m,5] + theta_base[ip]
            dθdz   = dθdξ*dξdz_klm + dθdη*dηdz_klm + dθdζ*dζdz_klm
            N2_val = abs(θ_ref) > SGS_THETA_FLOOR ? (g / θ_ref) * dθdz : 0.0
            Ri     = Sij2_val > 1e-12 ? N2_val / Sij2_val : 0.0
            f_Ri_val = sgs_stability_function(Ri, Pr_t)
        end
        sgs.N2[ip]   = N2_val
        sgs.f_Ri[ip] = f_Ri_val

        # The DynSGS coefficient is constant over the element by construction.
        # Shared (DSS) nodes are overwritten by whichever element writes last,
        # which is harmless: this call happens immediately before the ieq loop
        # for THIS element, so every value the viscous kernel reads inside it
        # is this element's own. Downstream readers (the CFL table, the LES
        # statistics, :implicit_vdiff) see the same last-writer-wins field the
        # VTK mu_dsgs_* outputs already use.
        μ = μ_e
        if ladd_smag
            ρ  = uprimitive[k,l,m,1]
            ℓ2 = sgs_mixing_length2(C_s2, Δ2, zwall[ip], karman, lwall_damping)
            μ += ρ * ℓ2 * sqrt(Sij2_val) * f_Ri_val
        end
        sgs.μ_turb[ip] = μ
    end
    return
end

# Helper: expand the per-element, per-equation μ_dsgs[1:nelem,1:neqs]
# onto every node so the per-equation coefficients can be written to
# PNG / VTU like any other field. Output only — the solution never reads this
# array unless the NODAL form is on, and then the nodal kernel fills it
# instead of this.
#
# A shared (DSS) node gets the LARGEST of the values of the elements it
# belongs to. It used to get the value of the last element written, and that
# is not a harmless choice: the element loop runs in element order, which on a
# structured mesh means the neighbour to the RIGHT wins at every vertical
# interface while the neighbour a whole row later wins at every horizontal
# one. The asymmetry draws a line of the right-hand element's value along
# every vertical element boundary — a regular vertical striping of the
# plotted coefficient, at the element spacing, that is in the picture and not
# in the run (reported on Orszag-Tang at 120² elements, nop 4). The maximum
# is symmetric, costs no storage, and does not under-report the dissipation a
# node sits next to.
function broadcast_dsgs_to_nodes!(μ_dsgs_pnode::AbstractMatrix{TT},
                                  μ_dsgs::AbstractMatrix{TT},
                                  connijk::AbstractArray{TI,4},
                                  nelem::Int, ngl::Int,
                                  SD::AbstractSpaceDimensions) where {TT,TI}
    neqs = size(μ_dsgs, 2)
    fill!(μ_dsgs_pnode, zero(TT))
    if SD === NSD_1D()
        @inbounds for ie = 1:nelem
            for i = 1:ngl
                ip = connijk[ie,i,1,1]
                for ieq = 1:neqs
                    μ_dsgs_pnode[ip, ieq] = max(μ_dsgs_pnode[ip, ieq], μ_dsgs[ie, ieq])
                end
            end
        end
    elseif SD === NSD_2D()
        @inbounds for ie = 1:nelem
            for j = 1:ngl
                for i = 1:ngl
                    ip = connijk[ie,i,j,1]
                    for ieq = 1:neqs
                        μ_dsgs_pnode[ip, ieq] = max(μ_dsgs_pnode[ip, ieq], μ_dsgs[ie, ieq])
                    end
                end
            end
        end
    elseif SD === NSD_3D()
        @inbounds for ie = 1:nelem
            for k = 1:ngl
                for j = 1:ngl
                    for i = 1:ngl
                        ip = connijk[ie,i,j,k]
                        for ieq = 1:neqs
                            μ_dsgs_pnode[ip, ieq] = max(μ_dsgs_pnode[ip, ieq], μ_dsgs[ie, ieq])
                        end
                    end
                end
            end
        end
    end
    return nothing
end
# ================================================================================
# Cache-reading SGS_diffusion — NSD_3D
# Called inside the ieq loop after compute_sgs_cache! has run for the element.
# Reads pre-computed μ_turb[ip] from the sgs struct; no Sij recomputation.
# Dispatches on AbstractSGSModel so one method covers SMAG and VREM.
# ================================================================================
@inline function SGS_diffusion(visc_coeffieq, ieq, ρ, ip,
                                sgs::AbstractSGSModel,
                                ltheta_eqn, ::NSD_3D)
    μ_turb = sgs.μ_turb[ip]
    Pr_t   = sgs.Pr_t
    Sc_t   = sgs.Sc_t
    μ_mol  = sgs.μ_mol
    κ_mol  = sgs.κ_mol

    if ieq == 2 || ieq == 3 || ieq == 4  # momentum
        return (μ_mol + μ_turb) * visc_coeffieq[ieq]
    elseif ieq == 5                        # temperature / energy
        # DYNAMIC, not kinematic: the prognostic variable is ρθ (ρhl, ρqx),
        # so the diffusive flux assembled by _expansion_visc! as κ_eff·∇θ must
        # carry the ρ of ρ·ν_t/Pr_t·∇θ. Dividing μ_turb by ρ here cancelled it
        # and left every scalar flux short by a factor ρ (≈14% at the surface,
        # and inconsistent with the momentum branch above, which is dynamic).
        κ_turb = μ_turb / Pr_t
        if ltheta_eqn
            return κ_turb * visc_coeffieq[ieq]
        else
            return (ρ*κ_mol + κ_turb) * visc_coeffieq[ieq]
        end
    else                                   # other scalars (moisture, species)
        κ_turb_scalar = μ_turb / Sc_t   # dynamic, see the θ branch above
        return (ρ*κ_mol + κ_turb_scalar) * visc_coeffieq[ieq]
    end
end

# ================================================================================
# compute_sgs_cache!
# One pass over all GLL points of element iel — fills sgs cache arrays.
# Called once per element before the ieq loop in viscous_rhs_el!, replacing
# the redundant per-equation Sij recomputation.
# ================================================================================

function compute_sgs_cache!(sgs::SGS_SMAG,
                             uprimitive,
                             mp, uaux,
                             ngl, dψ,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             connijk, iel, Δ2,
                             micro, ::NSD_3D)

    lrichardson = sgs.lrichardson
    g       = sgs.g
    cp      = sgs.cp
    Lc      = sgs.Lc
    Ls      = sgs.Ls
    Rvap    = sgs.Rvap
    Rair    = sgs.Rair
    ε_ratio = sgs.ε_ratio
    # Pr_t, not Ri_crit, is the cutoff: sgs_stability_function follows Lilly,
    # where mixing shuts off at Ri = Pr_t. sgs.Ri_crit is retained on the
    # struct for other consumers but no longer drives the eddy viscosity.
    Pr_t    = sgs.Pr_t
    C_s2    = sgs.C_s2
    karman  = sgs.karman
    lwall_damping = sgs.lwall_damping
    zwall   = sgs.zwall
    lpert      = sgs.lpert
    theta_base = sgs.theta_base

    for m = 1:ngl, l = 1:ngl, k = 1:ngl
        ip = connijk[iel, k, l, m]

        dudξ = 0.0; dudη = 0.0; dudζ = 0.0
        dvdξ = 0.0; dvdη = 0.0; dvdζ = 0.0
        dwdξ = 0.0; dwdη = 0.0; dwdζ = 0.0
        dθdξ = 0.0; dθdη = 0.0; dθdζ = 0.0
        dTdξ = 0.0; dTdη = 0.0; dTdζ = 0.0
        dqndξ = 0.0; dqndη = 0.0; dqndζ = 0.0
        dqtdξ = 0.0; dqtdη = 0.0; dqtdζ = 0.0

        for ii = 1:ngl
            dudξ  += dψ[ii,k] * uprimitive[ii,l,m,2]
            dudη  += dψ[ii,l] * uprimitive[k,ii,m,2]
            dudζ  += dψ[ii,m] * uprimitive[k,l,ii,2]
            dvdξ  += dψ[ii,k] * uprimitive[ii,l,m,3]
            dvdη  += dψ[ii,l] * uprimitive[k,ii,m,3]
            dvdζ  += dψ[ii,m] * uprimitive[k,l,ii,3]
            dwdξ  += dψ[ii,k] * uprimitive[ii,l,m,4]
            dwdη  += dψ[ii,l] * uprimitive[k,ii,m,4]
            dwdζ  += dψ[ii,m] * uprimitive[k,l,ii,4]
            dθdξ  += dψ[ii,k] * uprimitive[ii,l,m,5]
            dθdη  += dψ[ii,l] * uprimitive[k,ii,m,5]
            dθdζ  += dψ[ii,m] * uprimitive[k,l,ii,5]
            if lpert
                # PERT: uprimitive[5] is theta', so this sum is dtheta'/dz and
                # misses the base-state stratification -- the whole of N2 above
                # the boundary layer. Same operator, same nodes, so the two
                # sums add to the derivative of the TOTAL theta exactly.
                dθdξ += dψ[ii,k] * theta_base[connijk[iel,ii,l,m]]
                dθdη += dψ[ii,l] * theta_base[connijk[iel,k,ii,m]]
                dθdζ += dψ[ii,m] * theta_base[connijk[iel,k,l,ii]]
            end
            if micro > 1
                ip_ii = connijk[iel,ii,l,m]
                ip_il = connijk[iel,k,ii,m]
                ip_im = connijk[iel,k,l,ii]
                dTdξ  += dψ[ii,k] * mp.Tabs[ip_ii]
                dTdη  += dψ[ii,l] * mp.Tabs[ip_il]
                dTdζ  += dψ[ii,m] * mp.Tabs[ip_im]
                dqndξ += dψ[ii,k] * mp.qn[ip_ii]
                dqndη += dψ[ii,l] * mp.qn[ip_il]
                dqndζ += dψ[ii,m] * mp.qn[ip_im]
                dqtdξ += dψ[ii,k] * uprimitive[ii,l,m,6]
                dqtdη += dψ[ii,l] * uprimitive[k,ii,m,6]
                dqtdζ += dψ[ii,m] * uprimitive[k,l,ii,6]
            end
        end

        dξdx_klm = dξdx[iel,k,l,m];  dξdy_klm = dξdy[iel,k,l,m];  dξdz_klm = dξdz[iel,k,l,m]
        dηdx_klm = dηdx[iel,k,l,m];  dηdy_klm = dηdy[iel,k,l,m];  dηdz_klm = dηdz[iel,k,l,m]
        dζdx_klm = dζdx[iel,k,l,m];  dζdy_klm = dζdy[iel,k,l,m];  dζdz_klm = dζdz[iel,k,l,m]

        dudx = dudξ*dξdx_klm + dudη*dηdx_klm + dudζ*dζdx_klm
        dudy = dudξ*dξdy_klm + dudη*dηdy_klm + dudζ*dζdy_klm
        dudz = dudξ*dξdz_klm + dudη*dηdz_klm + dudζ*dζdz_klm
        dvdx = dvdξ*dξdx_klm + dvdη*dηdx_klm + dvdζ*dζdx_klm
        dvdy = dvdξ*dξdy_klm + dvdη*dηdy_klm + dvdζ*dζdy_klm
        dvdz = dvdξ*dξdz_klm + dvdη*dηdz_klm + dvdζ*dζdz_klm
        dwdx = dwdξ*dξdx_klm + dwdη*dηdx_klm + dwdζ*dζdx_klm
        dwdy = dwdξ*dξdy_klm + dwdη*dηdy_klm + dwdζ*dζdy_klm
        dwdz = dwdξ*dξdz_klm + dwdη*dηdz_klm + dwdζ*dζdz_klm

        S11 = dudx
        S22 = dvdy
        S33 = dwdz
        S12 = 0.5*(dudy + dvdx)
        S13 = 0.5*(dudz + dwdx)
        S23 = 0.5*(dvdz + dwdy)

        S_ij_S_ij = S11*S11 + S22*S22 + S33*S33 + 2.0*(S12*S12 + S13*S13 + S23*S23)
        Sij2_val  = 2.0 * S_ij_S_ij
        Sij_val   = sqrt(Sij2_val)

        sgs.S11[ip] = S11;  sgs.S22[ip] = S22;  sgs.S33[ip] = S33
        sgs.S12[ip] = S12;  sgs.S13[ip] = S13;  sgs.S23[ip] = S23

        # N² — dry or moist (Shi et al. 2019 eqs. 17–22)
        N2_val = 0.0
        if lrichardson
            if micro == 1
                θ_ref  = uprimitive[k,l,m,5] + theta_base[ip]
                dθdz   = dθdξ*dξdz_klm + dθdη*dηdz_klm + dθdζ*dζdz_klm
                N2_val = abs(θ_ref) > SGS_THETA_FLOOR ? (g / θ_ref) * dθdz : 0.0
            else
                T_ref = mp.Tabs[ip]
                p_ref = uaux[ip, end] / 100.0   # saturation.jl takes hPa (Pa made qs, dqs/dT 100x too small)
                dTdz  = dTdξ*dξdz_klm + dTdη*dηdz_klm + dTdζ*dζdz_klm
                dqndz = dqndξ*dξdz_klm + dqndη*dηdz_klm + dqndζ*dζdz_klm

                # eq. (21): phase fraction β
                β     = T_ref >= 273.15 ? 1.0 :
                        T_ref >  233.15 ? (T_ref - 233.15)/40.0 : 0.0

                qs_w  = qsatw(T_ref, p_ref)
                qs_i  = qsati(T_ref, p_ref)
                qs_bl = β * qs_w + (1.0 - β) * qs_i  # eq. (20)

                if mp.qn[ip] > 0.0  # saturated = condensate present (was qn > qs, eq. 22 misread)
                    dqsdT = β * dtqsatw(T_ref, p_ref) + (1.0 - β) * dtqsati(T_ref, p_ref)
                    Γ_m_w = (g/cp) * (1.0 + Lc*qs_w/(Rair*T_ref)) /
                                     (1.0 + Lc^2*qs_w/(cp*Rvap*T_ref^2))
                    Γ_m_i = (g/cp) * (1.0 + Ls*qs_i/(Rair*T_ref)) /
                                     (1.0 + Ls^2*qs_i/(cp*Rvap*T_ref^2))
                    Γ_m   = β * Γ_m_w + (1.0 - β) * Γ_m_i
                    if SGS_N2_DQW[]
                        # Durran & Klemp (1982): -g/(1+qw) dqw/dz, qw = qs + qn = qt at a saturated point
                        dqwdz  = dqtdξ*dξdz_klm + dqtdη*dηdz_klm + dqtdζ*dζdz_klm
                        N2_val = (g/T_ref) * (dTdz + Γ_m) *
                                 (1.0 + T_ref/(ε_ratio + qs_bl) * dqsdT) -
                                 g/(1.0 + uprimitive[k,l,m,6]) * dqwdz
                    else
                        N2_val = (g/T_ref) * (dTdz + Γ_m) *
                                 (1.0 + T_ref/(ε_ratio + qs_bl) * dqsdT) -
                                 g/(1.0 + mp.qn[ip]) * dqndz
                    end
                else  # subsaturated: dry N² using T
                    N2_val = (g/T_ref) * (dTdz + g/cp)
                    if SGS_N2_VIRTUAL[]
                        # + water-vapour buoyancy: N² = (g/θv) dθv/dz (SAM buoy_sgs, epsv T dqv/dz)
                        dqvdz  = (dqtdξ*dξdz_klm + dqtdη*dηdz_klm + dqtdζ*dζdz_klm) - dqndz
                        N2_val += g * 0.608 * dqvdz / (1.0 + 0.608 * (uprimitive[k,l,m,6] - mp.qn[ip]))
                    end
                end
            end
        end
        sgs.N2[ip] = N2_val

        # Richardson stability function
        f_Ri_val = 1.0
        if lrichardson
            Ri = Sij2_val > 1e-12 ? N2_val / Sij2_val : 0.0
            f_Ri_val = sgs_stability_function(Ri, Pr_t)
        end
        sgs.f_Ri[ip] = f_Ri_val

        ρ = uprimitive[k,l,m,1]
        # ℓ² = (C_sΔ)² away from the wall, → (κz)² approaching it.
        ℓ2 = sgs_mixing_length2(C_s2, Δ2, zwall[ip], karman, lwall_damping)
        sgs.μ_turb[ip] = ρ * ℓ2 * Sij_val * f_Ri_val
    end
    return
end

function compute_sgs_cache!(sgs::SGS_VREM,
                             uprimitive,
                             mp, uaux,
                             ngl, dψ,
                             dξdx, dξdy, dξdz,
                             dηdx, dηdy, dηdz,
                             dζdx, dζdy, dζdz,
                             connijk, iel, Δ2,
                             micro, ::NSD_3D)

    lrichardson = sgs.lrichardson
    g       = sgs.g
    cp      = sgs.cp
    Lc      = sgs.Lc
    Ls      = sgs.Ls
    Rvap    = sgs.Rvap
    Rair    = sgs.Rair
    ε_ratio = sgs.ε_ratio
    # Pr_t, not Ri_crit, is the cutoff: sgs_stability_function follows Lilly,
    # where mixing shuts off at Ri = Pr_t. sgs.Ri_crit is retained on the
    # struct for other consumers but no longer drives the eddy viscosity.
    Pr_t    = sgs.Pr_t
    C_vrem  = sgs.C_vrem
    eps_v   = eps(1.0)
    karman        = sgs.karman
    lwall_damping = sgs.lwall_damping
    zwall         = sgs.zwall
    lpert      = sgs.lpert
    theta_base = sgs.theta_base

    for m = 1:ngl, l = 1:ngl, k = 1:ngl
        ip = connijk[iel, k, l, m]

        dudξ = 0.0; dudη = 0.0; dudζ = 0.0
        dvdξ = 0.0; dvdη = 0.0; dvdζ = 0.0
        dwdξ = 0.0; dwdη = 0.0; dwdζ = 0.0
        dθdξ = 0.0; dθdη = 0.0; dθdζ = 0.0
        dTdξ = 0.0; dTdη = 0.0; dTdζ = 0.0
        dqndξ = 0.0; dqndη = 0.0; dqndζ = 0.0

        for ii = 1:ngl
            dudξ  += dψ[ii,k] * uprimitive[ii,l,m,2]
            dudη  += dψ[ii,l] * uprimitive[k,ii,m,2]
            dudζ  += dψ[ii,m] * uprimitive[k,l,ii,2]
            dvdξ  += dψ[ii,k] * uprimitive[ii,l,m,3]
            dvdη  += dψ[ii,l] * uprimitive[k,ii,m,3]
            dvdζ  += dψ[ii,m] * uprimitive[k,l,ii,3]
            dwdξ  += dψ[ii,k] * uprimitive[ii,l,m,4]
            dwdη  += dψ[ii,l] * uprimitive[k,ii,m,4]
            dwdζ  += dψ[ii,m] * uprimitive[k,l,ii,4]
            dθdξ  += dψ[ii,k] * uprimitive[ii,l,m,5]
            dθdη  += dψ[ii,l] * uprimitive[k,ii,m,5]
            dθdζ  += dψ[ii,m] * uprimitive[k,l,ii,5]
            if lpert
                # PERT: uprimitive[5] is theta', so this sum is dtheta'/dz and
                # misses the base-state stratification -- the whole of N2 above
                # the boundary layer. Same operator, same nodes, so the two
                # sums add to the derivative of the TOTAL theta exactly.
                dθdξ += dψ[ii,k] * theta_base[connijk[iel,ii,l,m]]
                dθdη += dψ[ii,l] * theta_base[connijk[iel,k,ii,m]]
                dθdζ += dψ[ii,m] * theta_base[connijk[iel,k,l,ii]]
            end
            if micro > 1
                ip_ii = connijk[iel,ii,l,m]
                ip_il = connijk[iel,k,ii,m]
                ip_im = connijk[iel,k,l,ii]
                dTdξ  += dψ[ii,k] * mp.Tabs[ip_ii]
                dTdη  += dψ[ii,l] * mp.Tabs[ip_il]
                dTdζ  += dψ[ii,m] * mp.Tabs[ip_im]
                dqndξ += dψ[ii,k] * mp.qn[ip_ii]
                dqndη += dψ[ii,l] * mp.qn[ip_il]
                dqndζ += dψ[ii,m] * mp.qn[ip_im]
            end
        end

        dξdx_klm = dξdx[iel,k,l,m];  dξdy_klm = dξdy[iel,k,l,m];  dξdz_klm = dξdz[iel,k,l,m]
        dηdx_klm = dηdx[iel,k,l,m];  dηdy_klm = dηdy[iel,k,l,m];  dηdz_klm = dηdz[iel,k,l,m]
        dζdx_klm = dζdx[iel,k,l,m];  dζdy_klm = dζdy[iel,k,l,m];  dζdz_klm = dζdz[iel,k,l,m]

        dudx = dudξ*dξdx_klm + dudη*dηdx_klm + dudζ*dζdx_klm
        dudy = dudξ*dξdy_klm + dudη*dηdy_klm + dudζ*dζdy_klm
        dudz = dudξ*dξdz_klm + dudη*dηdz_klm + dudζ*dζdz_klm
        dvdx = dvdξ*dξdx_klm + dvdη*dηdx_klm + dvdζ*dζdx_klm
        dvdy = dvdξ*dξdy_klm + dvdη*dηdy_klm + dvdζ*dζdy_klm
        dvdz = dvdξ*dξdz_klm + dvdη*dηdz_klm + dvdζ*dζdz_klm
        dwdx = dwdξ*dξdx_klm + dwdη*dηdx_klm + dwdζ*dζdx_klm
        dwdy = dwdξ*dξdy_klm + dwdη*dηdy_klm + dwdζ*dζdy_klm
        dwdz = dwdξ*dξdz_klm + dwdη*dηdz_klm + dwdζ*dζdz_klm

        # Vreman β tensor (uses full velocity gradient, not symmetrized)
        β11 = Δ2*(dudx*dudx + dudy*dudy + dudz*dudz)
        β12 = Δ2*(dudx*dvdx + dudy*dvdy + dudz*dvdz)
        β13 = Δ2*(dudx*dwdx + dudy*dwdy + dudz*dwdz)
        β22 = Δ2*(dvdx*dvdx + dvdy*dvdy + dvdz*dvdz)
        β23 = Δ2*(dvdx*dwdx + dvdy*dwdy + dvdz*dwdz)
        β33 = Δ2*(dwdx*dwdx + dwdy*dwdy + dwdz*dwdz)
        B_β = β11*β22 + β11*β33 + β22*β33 - (β12*β12 + β13*β13 + β23*β23)
        u_ij_u_ij = dudx*dudx + dudy*dudy + dudz*dudz +
                    dvdx*dvdx + dvdy*dvdy + dvdz*dvdz +
                    dwdx*dwdx + dwdy*dwdy + dwdz*dwdz

        # N² (same logic as SGS_SMAG)
        N2_val = 0.0
        if lrichardson
            if micro == 1
                θ_ref  = uprimitive[k,l,m,5] + theta_base[ip]
                dθdz   = dθdξ*dξdz_klm + dθdη*dηdz_klm + dθdζ*dζdz_klm
                N2_val = abs(θ_ref) > SGS_THETA_FLOOR ? (g / θ_ref) * dθdz : 0.0
            else
                T_ref = mp.Tabs[ip]
                p_ref = uaux[ip, end] / 100.0   # saturation.jl takes hPa (Pa made qs, dqs/dT 100x too small)
                dTdz  = dTdξ*dξdz_klm + dTdη*dηdz_klm + dTdζ*dζdz_klm
                dqndz = dqndξ*dξdz_klm + dqndη*dηdz_klm + dqndζ*dζdz_klm

                β     = T_ref >= 273.15 ? 1.0 :
                        T_ref >  233.15 ? (T_ref - 233.15)/40.0 : 0.0
                qs_w  = qsatw(T_ref, p_ref)
                qs_i  = qsati(T_ref, p_ref)
                qs_bl = β * qs_w + (1.0 - β) * qs_i

                if mp.qn[ip] > 0.0  # saturated = condensate present (was qn > qs)
                    dqsdT = β * dtqsatw(T_ref, p_ref) + (1.0 - β) * dtqsati(T_ref, p_ref)
                    Γ_m_w = (g/cp) * (1.0 + Lc*qs_w/(Rair*T_ref)) /
                                     (1.0 + Lc^2*qs_w/(cp*Rvap*T_ref^2))
                    Γ_m_i = (g/cp) * (1.0 + Ls*qs_i/(Rair*T_ref)) /
                                     (1.0 + Ls^2*qs_i/(cp*Rvap*T_ref^2))
                    Γ_m   = β * Γ_m_w + (1.0 - β) * Γ_m_i
                    N2_val = (g/T_ref) * (dTdz + Γ_m) *
                             (1.0 + T_ref/(ε_ratio + qs_bl) * dqsdT) -
                             g/(1.0 + mp.qn[ip]) * dqndz
                else
                    N2_val = (g/T_ref) * (dTdz + g/cp)
                end
            end
        end
        sgs.N2[ip] = N2_val

        # Strain rate, computed and stored UNCONDITIONALLY (SGS_SMAG does the
        # same). Vreman's own eddy viscosity does not use it -- that comes from
        # B_β/‖∇u‖² above -- but les_statistics reads these six out of the
        # cache, and that is what lets it report the stress built from the SAME
        # μ_turb the model applied, near-wall limiter and Richardson factor and
        # filter width included, rather than a recomputed one that sees none of
        # them.
        S11 = dudx;  S22 = dvdy;  S33 = dwdz
        S12 = 0.5*(dudy + dvdx)
        S13 = 0.5*(dudz + dwdx)
        S23 = 0.5*(dvdz + dwdy)
        sgs.S11[ip] = S11;  sgs.S22[ip] = S22;  sgs.S33[ip] = S33
        sgs.S12[ip] = S12;  sgs.S13[ip] = S13;  sgs.S23[ip] = S23

        f_Ri_val = 1.0
        if lrichardson
            S_ij_S_ij = S11*S11 + S22*S22 + S33*S33 + 2.0*(S12*S12 + S13*S13 + S23*S23)
            Sij2_val  = 2.0 * S_ij_S_ij
            Ri = Sij2_val > 1e-12 ? N2_val / Sij2_val : 0.0
            f_Ri_val = sgs_stability_function(Ri, Pr_t)
        end
        sgs.f_Ri[ip] = f_Ri_val

        ρ = uprimitive[k,l,m,1]
        # NEAR-WALL LIMIT, applied exactly where Smagorinsky applies it.
        #
        # Vreman's β_ij carries Δ² (see the β11.. lines above), so B_β goes as
        # Δ⁴ and sqrt(B_β/‖∇u‖²) as Δ²: the constant multiplying Δ² here is
        # C_vrem, filling precisely the role C_s² fills in Smagorinsky. So the
        # limiter is the same function on the same footing --
        # ℓ² = C_vrem Δ² (κz)² / (C_vrem Δ² + (κz)²) -- and dividing it by Δ²
        # puts it back in the place C_vrem occupied.
        #
        # With lwall_damping false, sgs_mixing_length2 returns C_vrem*Δ² and
        # ℓ2/Δ2 is C_vrem to the last bit: this is a no-op unless asked for.
        ℓ2 = sgs_mixing_length2(C_vrem, Δ2, zwall[ip], karman, lwall_damping)
        C_eff = Δ2 > 0.0 ? ℓ2 / Δ2 : C_vrem
        μ_base = (u_ij_u_ij > eps_v && B_β > 0.0) ?
                 ρ * C_eff * sqrt(B_β / u_ij_u_ij) : 0.0
        sgs.μ_turb[ip] = μ_base * f_Ri_val
    end
    return
end

# ================================================================================
# Cache-filling compute_sgs_cache! — NSD_2D
# Mirrors the 3D versions above but drops the ζ/w terms. y is the
# vertical coordinate in 2D (see compute_vertical_derivative_q!), so
# the buoyancy gradient uses dξdy/dηdy in place of dξdz/dηdz.
# ================================================================================
function compute_sgs_cache!(sgs::SGS_SMAG,
                             uprimitive,
                             mp, uaux,
                             ngl, dψ,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             connijk, iel, Δ2,
                             micro, ::NSD_2D)

    lrichardson = sgs.lrichardson
    g       = sgs.g
    cp      = sgs.cp
    Lc      = sgs.Lc
    Ls      = sgs.Ls
    Rvap    = sgs.Rvap
    Rair    = sgs.Rair
    ε_ratio = sgs.ε_ratio
    # Pr_t, not Ri_crit, is the cutoff: sgs_stability_function follows Lilly,
    # where mixing shuts off at Ri = Pr_t. sgs.Ri_crit is retained on the
    # struct for other consumers but no longer drives the eddy viscosity.
    Pr_t    = sgs.Pr_t
    C_s2    = sgs.C_s2
    karman  = sgs.karman
    lwall_damping = sgs.lwall_damping
    zwall   = sgs.zwall
    lpert      = sgs.lpert
    theta_base = sgs.theta_base

    for l = 1:ngl, k = 1:ngl
        ip = connijk[iel, k, l]

        dudξ = 0.0; dudη = 0.0
        dvdξ = 0.0; dvdη = 0.0
        dθdξ = 0.0; dθdη = 0.0
        dTdξ = 0.0; dTdη = 0.0
        dqndξ = 0.0; dqndη = 0.0

        for ii = 1:ngl
            dudξ  += dψ[ii,k] * uprimitive[ii,l,2]
            dudη  += dψ[ii,l] * uprimitive[k,ii,2]
            dvdξ  += dψ[ii,k] * uprimitive[ii,l,3]
            dvdη  += dψ[ii,l] * uprimitive[k,ii,3]
            dθdξ  += dψ[ii,k] * uprimitive[ii,l,4]
            dθdη  += dψ[ii,l] * uprimitive[k,ii,4]
            if lpert
                # See the 3D note: under PERT this sum is dtheta'/dy and the
                # base-state stratification has to be added back before N2.
                dθdξ += dψ[ii,k] * theta_base[connijk[iel,ii,l]]
                dθdη += dψ[ii,l] * theta_base[connijk[iel,k,ii]]
            end
            if micro > 1
                ip_ii = connijk[iel,ii,l]
                ip_il = connijk[iel,k,ii]
                dTdξ  += dψ[ii,k] * mp.Tabs[ip_ii]
                dTdη  += dψ[ii,l] * mp.Tabs[ip_il]
                dqndξ += dψ[ii,k] * mp.qn[ip_ii]
                dqndη += dψ[ii,l] * mp.qn[ip_il]
            end
        end

        dξdx_kl = dξdx[iel,k,l];  dξdy_kl = dξdy[iel,k,l]
        dηdx_kl = dηdx[iel,k,l];  dηdy_kl = dηdy[iel,k,l]

        dudx = dudξ*dξdx_kl + dudη*dηdx_kl
        dudy = dudξ*dξdy_kl + dudη*dηdy_kl
        dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
        dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl

        S11 = dudx
        S22 = dvdy
        S12 = 0.5*(dudy + dvdx)

        S_ij_S_ij = S11*S11 + S22*S22 + 2.0*S12*S12
        Sij2_val  = 2.0 * S_ij_S_ij
        Sij_val   = sqrt(Sij2_val)

        sgs.S11[ip] = S11;  sgs.S22[ip] = S22;  sgs.S12[ip] = S12

        # N² — dry or moist (Shi et al. 2019 eqs. 17–22); y is vertical in 2D.
        N2_val = 0.0
        if lrichardson
            if micro == 1
                θ_ref  = uprimitive[k,l,4] + theta_base[ip]
                dθdy   = dθdξ*dξdy_kl + dθdη*dηdy_kl
                N2_val = abs(θ_ref) > SGS_THETA_FLOOR ? (g / θ_ref) * dθdy : 0.0
            else
                T_ref = mp.Tabs[ip]
                p_ref = uaux[ip, end] / 100.0   # saturation.jl takes hPa (Pa made qs, dqs/dT 100x too small)
                dTdy  = dTdξ*dξdy_kl + dTdη*dηdy_kl
                dqndy = dqndξ*dξdy_kl + dqndη*dηdy_kl

                β     = T_ref >= 273.15 ? 1.0 :
                        T_ref >  233.15 ? (T_ref - 233.15)/40.0 : 0.0

                qs_w  = qsatw(T_ref, p_ref)
                qs_i  = qsati(T_ref, p_ref)
                qs_bl = β * qs_w + (1.0 - β) * qs_i

                if mp.qn[ip] > 0.0  # saturated = condensate present (was qn > qs)
                    dqsdT = β * dtqsatw(T_ref, p_ref) + (1.0 - β) * dtqsati(T_ref, p_ref)
                    Γ_m_w = (g/cp) * (1.0 + Lc*qs_w/(Rair*T_ref)) /
                                     (1.0 + Lc^2*qs_w/(cp*Rvap*T_ref^2))
                    Γ_m_i = (g/cp) * (1.0 + Ls*qs_i/(Rair*T_ref)) /
                                     (1.0 + Ls^2*qs_i/(cp*Rvap*T_ref^2))
                    Γ_m   = β * Γ_m_w + (1.0 - β) * Γ_m_i
                    N2_val = (g/T_ref) * (dTdy + Γ_m) *
                             (1.0 + T_ref/(ε_ratio + qs_bl) * dqsdT) -
                             g/(1.0 + mp.qn[ip]) * dqndy
                else
                    N2_val = (g/T_ref) * (dTdy + g/cp)
                end
            end
        end
        sgs.N2[ip] = N2_val

        f_Ri_val = 1.0
        if lrichardson
            Ri = Sij2_val > 1e-12 ? N2_val / Sij2_val : 0.0
            f_Ri_val = sgs_stability_function(Ri, Pr_t)
        end
        sgs.f_Ri[ip] = f_Ri_val

        ρ = uprimitive[k,l,1]
        # ℓ² = (C_sΔ)² away from the wall, → (κz)² approaching it.
        ℓ2 = sgs_mixing_length2(C_s2, Δ2, zwall[ip], karman, lwall_damping)
        sgs.μ_turb[ip] = ρ * ℓ2 * Sij_val * f_Ri_val
    end
    return
end

function compute_sgs_cache!(sgs::SGS_VREM,
                             uprimitive,
                             mp, uaux,
                             ngl, dψ,
                             dξdx, dξdy,
                             dηdx, dηdy,
                             connijk, iel, Δ2,
                             micro, ::NSD_2D)

    lrichardson = sgs.lrichardson
    g       = sgs.g
    cp      = sgs.cp
    Lc      = sgs.Lc
    Ls      = sgs.Ls
    Rvap    = sgs.Rvap
    Rair    = sgs.Rair
    ε_ratio = sgs.ε_ratio
    # Pr_t, not Ri_crit, is the cutoff: sgs_stability_function follows Lilly,
    # where mixing shuts off at Ri = Pr_t. sgs.Ri_crit is retained on the
    # struct for other consumers but no longer drives the eddy viscosity.
    Pr_t    = sgs.Pr_t
    C_vrem  = sgs.C_vrem
    eps_v   = eps(1.0)
    karman        = sgs.karman
    lwall_damping = sgs.lwall_damping
    zwall         = sgs.zwall
    lpert      = sgs.lpert
    theta_base = sgs.theta_base

    for l = 1:ngl, k = 1:ngl
        ip = connijk[iel, k, l]

        dudξ = 0.0; dudη = 0.0
        dvdξ = 0.0; dvdη = 0.0
        dθdξ = 0.0; dθdη = 0.0
        dTdξ = 0.0; dTdη = 0.0
        dqndξ = 0.0; dqndη = 0.0

        for ii = 1:ngl
            dudξ  += dψ[ii,k] * uprimitive[ii,l,2]
            dudη  += dψ[ii,l] * uprimitive[k,ii,2]
            dvdξ  += dψ[ii,k] * uprimitive[ii,l,3]
            dvdη  += dψ[ii,l] * uprimitive[k,ii,3]
            dθdξ  += dψ[ii,k] * uprimitive[ii,l,4]
            dθdη  += dψ[ii,l] * uprimitive[k,ii,4]
            if lpert
                # See the 3D note: under PERT this sum is dtheta'/dy and the
                # base-state stratification has to be added back before N2.
                dθdξ += dψ[ii,k] * theta_base[connijk[iel,ii,l]]
                dθdη += dψ[ii,l] * theta_base[connijk[iel,k,ii]]
            end
            if micro > 1
                ip_ii = connijk[iel,ii,l]
                ip_il = connijk[iel,k,ii]
                dTdξ  += dψ[ii,k] * mp.Tabs[ip_ii]
                dTdη  += dψ[ii,l] * mp.Tabs[ip_il]
                dqndξ += dψ[ii,k] * mp.qn[ip_ii]
                dqndη += dψ[ii,l] * mp.qn[ip_il]
            end
        end

        dξdx_kl = dξdx[iel,k,l];  dξdy_kl = dξdy[iel,k,l]
        dηdx_kl = dηdx[iel,k,l];  dηdy_kl = dηdy[iel,k,l]

        dudx = dudξ*dξdx_kl + dudη*dηdx_kl
        dudy = dudξ*dξdy_kl + dudη*dηdy_kl
        dvdx = dvdξ*dξdx_kl + dvdη*dηdx_kl
        dvdy = dvdξ*dξdy_kl + dvdη*dηdy_kl

        β11 = Δ2*(dudx*dudx + dudy*dudy)
        β12 = Δ2*(dudx*dvdx + dudy*dvdy)
        β22 = Δ2*(dvdx*dvdx + dvdy*dvdy)
        B_β = β11*β22 - β12*β12
        u_ij_u_ij = dudx*dudx + dudy*dudy + dvdx*dvdx + dvdy*dvdy

        # N² — dry or moist; y is vertical in 2D.
        N2_val = 0.0
        if lrichardson
            if micro == 1
                θ_ref  = uprimitive[k,l,4] + theta_base[ip]
                dθdy   = dθdξ*dξdy_kl + dθdη*dηdy_kl
                N2_val = abs(θ_ref) > SGS_THETA_FLOOR ? (g / θ_ref) * dθdy : 0.0
            else
                T_ref = mp.Tabs[ip]
                p_ref = uaux[ip, end] / 100.0   # saturation.jl takes hPa (Pa made qs, dqs/dT 100x too small)
                dTdy  = dTdξ*dξdy_kl + dTdη*dηdy_kl
                dqndy = dqndξ*dξdy_kl + dqndη*dηdy_kl

                β     = T_ref >= 273.15 ? 1.0 :
                        T_ref >  233.15 ? (T_ref - 233.15)/40.0 : 0.0

                qs_w  = qsatw(T_ref, p_ref)
                qs_i  = qsati(T_ref, p_ref)
                qs_bl = β * qs_w + (1.0 - β) * qs_i

                if mp.qn[ip] > 0.0  # saturated = condensate present (was qn > qs)
                    dqsdT = β * dtqsatw(T_ref, p_ref) + (1.0 - β) * dtqsati(T_ref, p_ref)
                    Γ_m_w = (g/cp) * (1.0 + Lc*qs_w/(Rair*T_ref)) /
                                     (1.0 + Lc^2*qs_w/(cp*Rvap*T_ref^2))
                    Γ_m_i = (g/cp) * (1.0 + Ls*qs_i/(Rair*T_ref)) /
                                     (1.0 + Ls^2*qs_i/(cp*Rvap*T_ref^2))
                    Γ_m   = β * Γ_m_w + (1.0 - β) * Γ_m_i
                    N2_val = (g/T_ref) * (dTdy + Γ_m) *
                             (1.0 + T_ref/(ε_ratio + qs_bl) * dqsdT) -
                             g/(1.0 + mp.qn[ip]) * dqndy
                else
                    N2_val = (g/T_ref) * (dTdy + g/cp)
                end
            end
        end
        sgs.N2[ip] = N2_val

        # Same as the 3D method above; 2D stores the three components its
        # SGS_SMAG counterpart stores, leaving S33/S13/S23 at zero.
        S11 = dudx;  S22 = dvdy;  S12 = 0.5*(dudy + dvdx)
        sgs.S11[ip] = S11;  sgs.S22[ip] = S22;  sgs.S12[ip] = S12

        f_Ri_val = 1.0
        if lrichardson
            Sij2_val = 2.0*(S11*S11 + S22*S22 + 2.0*S12*S12)
            Ri = Sij2_val > 1e-12 ? N2_val / Sij2_val : 0.0
            f_Ri_val = sgs_stability_function(Ri, Pr_t)
        end
        sgs.f_Ri[ip] = f_Ri_val

        ρ = uprimitive[k,l,1]
        # NEAR-WALL LIMIT, applied exactly where Smagorinsky applies it.
        #
        # Vreman's β_ij carries Δ² (see the β11.. lines above), so B_β goes as
        # Δ⁴ and sqrt(B_β/‖∇u‖²) as Δ²: the constant multiplying Δ² here is
        # C_vrem, filling precisely the role C_s² fills in Smagorinsky. So the
        # limiter is the same function on the same footing --
        # ℓ² = C_vrem Δ² (κz)² / (C_vrem Δ² + (κz)²) -- and dividing it by Δ²
        # puts it back in the place C_vrem occupied.
        #
        # With lwall_damping false, sgs_mixing_length2 returns C_vrem*Δ² and
        # ℓ2/Δ2 is C_vrem to the last bit: this is a no-op unless asked for.
        ℓ2 = sgs_mixing_length2(C_vrem, Δ2, zwall[ip], karman, lwall_damping)
        C_eff = Δ2 > 0.0 ? ℓ2 / Δ2 : C_vrem
        μ_base = (u_ij_u_ij > eps_v && B_β > 0.0) ?
                 ρ * C_eff * sqrt(B_β / u_ij_u_ij) : 0.0
        sgs.μ_turb[ip] = μ_base * f_Ri_val
    end
    return
end

# ================================================================================
# Cache-reading SGS_diffusion — NSD_2D
# Mirrors the NSD_3D cache reader above; ieq layout for 2D is
# (ρ, ρu, ρv, ρθ/energy, [scalars...]).
# ================================================================================
@inline function SGS_diffusion(visc_coeffieq, ieq, ρ, ip,
                                sgs::AbstractSGSModel,
                                ltheta_eqn, ::NSD_2D, unweighted_tracer::Bool=false)
    μ_turb = sgs.μ_turb[ip]
    Pr_t   = sgs.Pr_t
    Sc_t   = sgs.Sc_t
    μ_mol  = sgs.μ_mol
    κ_mol  = sgs.κ_mol

    if ieq == 2 || ieq == 3                # momentum (u, v)
        return (μ_mol + μ_turb) * visc_coeffieq[ieq]
    elseif ieq == 4                         # temperature / energy
        # The gradient of θ in the ρθ equation needs dynamic diffusivity.
        κ_turb = μ_turb / Pr_t
        if ltheta_eqn
            return κ_turb * visc_coeffieq[ieq]
        else
            return (ρ*κ_mol + κ_turb) * visc_coeffieq[ieq]
        end
    elseif unweighted_tracer
        return (κ_mol + μ_turb / (ρ * Sc_t)) * visc_coeffieq[ieq]
    else                                      # density-weighted scalars
        κ_turb_scalar = μ_turb / Sc_t
        return (ρ*κ_mol + κ_turb_scalar) * visc_coeffieq[ieq]
    end
end

# ================================================================================
# Helpers for LES statistics: compute S_ij and μ_turb at a single GLL point.
# Returns (μ_turb, S11, S22, S33, S12, S13, S23, S_ij_S_ij).
# Called only at statistics output time (not on the hot RHS path).
# ================================================================================
@inline function compute_sij_and_mu_turb(ρ,
                                          dudx, dudy, dudz,
                                          dvdx, dvdy, dvdz,
                                          dwdx, dwdy, dwdz,
                                          PhysConst, Δ2, ::SMAG; C_s = PhysConst.C_s)
    C_s2 = C_s * C_s
    S11  = dudx;  S22 = dvdy;  S33 = dwdz
    S12  = 0.5 * (dudy + dvdx)
    S13  = 0.5 * (dudz + dwdx)
    S23  = 0.5 * (dvdz + dwdy)
    S_ij_S_ij = S11*S11 + S22*S22 + S33*S33 + 2*(S12*S12 + S13*S13 + S23*S23)
    μ_turb = ρ * C_s2 * Δ2 * sqrt(2 * S_ij_S_ij)
    return μ_turb, S11, S22, S33, S12, S13, S23, S_ij_S_ij
end

@inline function compute_sij_and_mu_turb(ρ,
                                          dudx, dudy, dudz,
                                          dvdx, dvdy, dvdz,
                                          dwdx, dwdy, dwdz,
                                          PhysConst, Δ2, ::VREM; C_s = PhysConst.C_s)
    C_s2   = C_s * C_s
    C_vrem = 2.5 * C_s2
    eps_v  = eps(1.0)
    β11 = Δ2 * (dudx*dudx + dudy*dudy + dudz*dudz)
    β12 = Δ2 * (dudx*dvdx + dudy*dvdy + dudz*dvdz)
    β13 = Δ2 * (dudx*dwdx + dudy*dwdy + dudz*dwdz)
    β22 = Δ2 * (dvdx*dvdx + dvdy*dvdy + dvdz*dvdz)
    β23 = Δ2 * (dvdx*dwdx + dvdy*dwdy + dvdz*dwdz)
    β33 = Δ2 * (dwdx*dwdx + dwdy*dwdy + dwdz*dwdz)
    B_β = β11*β22 + β11*β33 + β22*β33 - (β12*β12 + β13*β13 + β23*β23)
    u_ij_u_ij = dudx*dudx + dudy*dudy + dudz*dudz +
                dvdx*dvdx + dvdy*dvdy + dvdz*dvdz +
                dwdx*dwdx + dwdy*dwdy + dwdz*dwdz
    μ_turb = (u_ij_u_ij > eps_v && B_β > 0.0) ?
             ρ * C_vrem * sqrt(B_β / u_ij_u_ij) : 0.0
    S11  = dudx;  S22 = dvdy;  S33 = dwdz
    S12  = 0.5 * (dudy + dvdx)
    S13  = 0.5 * (dudz + dwdx)
    S23  = 0.5 * (dvdz + dwdy)
    S_ij_S_ij = S11*S11 + S22*S22 + S33*S33 + 2*(S12*S12 + S13*S13 + S23*S23)
    return μ_turb, S11, S22, S33, S12, S13, S23, S_ij_S_ij
end

@inline function compute_sij_and_mu_turb(ρ,
                                          dudx, dudy, dudz,
                                          dvdx, dvdy, dvdz,
                                          dwdx, dwdy, dwdz,
                                          PhysConst, Δ2, ::Any; C_s = PhysConst.C_s)
    return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
end

# ================================================================================
# DynSGS monitor -- JEXPRESSO_DSGS_MONITOR=1
#
# One line per time step with what the model actually produced, plus WHERE the
# worst residual came from. "μ is too big" is not actionable; "μ is too big
# because equation 5's residual at (x, z) = (500, 7500) is 40x the tendency
# there" is, and it is the difference between tuning a constant and finding a
# defect.
#
# What to read:
#   nu       max/mean of the coefficient over the elements. Compare against
#            C₂Δ(‖v‖+c), which in a low-Mach atmosphere is O(1e4) m²/s -- if
#            nu is at that, DynSGS has degenerated to first-order upwind and
#            the run's fate is decided by whether Δt respects THAT scheme's
#            CFL rather than by anything the sensor did.
#   den      the normalising denominators of eq. (9). A coefficient two orders
#            too large usually comes from here, not from the residual.
#   worst    the ratio R_i/den_i that won, the equation it came from, and the
#            coordinates of the node. A worst node sitting ON A BOUNDARY is the
#            signature of the residual picking up a strongly-imposed boundary
#            condition rather than a discretisation error.
#
# Works for every path: the record is written by whichever
# compute_dsgs_viscosity! ran.
# ================================================================================
const DSGS_MONITOR = Ref(false)

# ================================================================================
# WHICH RESIDUAL, AND WHY THE DEFAULT IS THE ONE THAT IS NOT LITERALLY BDF2
#
# `:dsgs_residual => :tendency` (default) | `:strict`
#
# The history pair is advanced once per step. WHERE that advance sits relative
# to the read decides what the sensor measures, and the two choices are not a
# matter of taste -- they measure different things, and the difference was
# established by measurement on CompEuler/sod1d, not by argument.
#
#   :strict     roll AFTER the read, rebuild only on the stage where uaux is
#               qⁿ. The stencil is then literally
#                   (3qⁿ - 4qⁿ⁻¹ + qⁿ⁻²)/2Δt  ≈  ∂q/∂t
#               and R = |∂q/∂t - M⁻¹·RHS|. But `params.RHS` at that point in
#               _build_rhs! holds the INVISCID flux divergence only -- the
#               viscous term is added a few lines later -- while ∂q/∂t is the
#               derivative of the solution the viscous term helped produce. So
#                   R = |the artificial viscosity's own contribution|
#               and the model is reading itself. That is Nazarov & Hoffman
#               eq. (3.4) taken literally (R of the EXACT PDE, on a solution
#               that satisfies PDE + artificial viscosity = 0), and on a
#               weak-form Galerkin RHS it is a contraction: mu decays instead
#               of locking onto the feature.
#
#   :tendency   roll BEFORE the read, rebuild every stage -- what this code has
#               always done. `dsgs_qnm2` is then the CURRENT state, the stencil
#               collapses to -(qⁿ - qⁿ⁻¹)/2Δt, and
#                   R ≈ 1.5·|∂q/∂t|  at the first stage of each step.
#               It is a TENDENCY sensor, not the strict residual. It fires
#               wherever the solution is changing fast, which for a shock, a
#               contact or a steepening front is where the stabilisation is
#               needed, and it does not read its own output.
#
# MEASURED, sod1d at t = 0.2, 100 elements at nop = 4 (element 85 is the shock,
# element 1 is x = 0):
#
#     :tendency  mu max 1.28e-3  at element 85   <- the shock
#     :strict    mu max 1.19e-4  at element  1   <- 10x smaller, and at the
#                                                   boundary, with visible
#                                                   oscillations in rho and rhoE
#
# So the default is :tendency, and the name says what it is rather than
# implying a residual it is not. :strict is kept because the question of how to
# get a true residual out of a weak-form RHS is worth returning to -- the
# answer is probably to compare against RHS_inviscid + RHS_visc from the
# PREVIOUS step, which is the consistency error of the scheme rather than
# either of these -- and because having both makes the difference measurable
# on any case in one run.
# ================================================================================
const DSGS_STRICT = Ref(false)          # :dsgs_residual => :strict

# ================================================================================
# SPIN-UP RAMP -- `:dsgs_ramp_steps`, DEFAULT 0 (OFF)
#
# `dsgs_hist` switches the model from "return zero" to "full coefficient" at
# t = tinit + 2*dt, in the middle of one ARK step. On a shock problem that is
# fine and it is what sod1d, theta_dsgs and ffs_step were tuned against, so the
# DEFAULT IS OFF and those cases are bit-identical with this code present.
#
# On a spinning-up boundary layer it is not fine. The sensor's denominators are
# L-infinity norms of the SOLUTION, and at t ~ 2*dt a PBL has almost no resolved
# turbulence for them to measure -- so the ratio R/denom is set by whichever
# equation happens to have the smallest norm, and the first coefficient the run
# ever applies is the least well-conditioned one it will ever compute. Ramping
# in over `n` steps lets the denominators develop before the model has full
# authority; it does not change what the model computes, only how much of it is
# applied while the norms are still meaningless.
#
# THIS IS A STARTUP DEVICE, NOT A LIMITER. It is 1.0 for ever after `n` steps,
# so it cannot rescue a coefficient that is too large in the developed flow --
# see the ceiling arithmetic in the LESICP2-64x64x60-dynsgs deck for that.
# ================================================================================
const DSGS_RAMP_STEPS = Ref(0)      # :dsgs_ramp_steps; 0 disables the ramp
const DSGS_RAMP       = Ref(1.0)    # the factor in force at this rhs! call

"""
    dsgs_ramp_factor(time, tinit, dt, nsteps) -> Float64

Linear 0 -> 1 over `nsteps` steps, starting at the step where `dsgs_hist` first
turns true (t = tinit + 2*dt).

`nsteps <= 0` returns 1.0 -- no ramp, and no arithmetic. The first ramped step
gets `1/nsteps` rather than 0: a step multiplied by zero is the warm-up the
model already has, not a ramp.
"""
@inline function dsgs_ramp_factor(time, tinit, dt, nsteps::Int)
    nsteps <= 0 && return 1.0
    t_on = tinit + 1.999 * dt            # where dsgs_hist turns true
    return clamp((time - t_on + dt) / (nsteps * dt), 0.0, 1.0)
end
const DSGS_NOMASK = Ref(false)          # JEXPRESSO_DSGS_NOMASK=1, diagnostic

# (max ratio, node, equation, raw residual). A module-level buffer rather than
# a field on SGS_DSGS because the 1D and 2D paths have no closure struct and
# the monitor has to work for them too.
const DSGS_DBG = zeros(Float64, 4)

@inline function _dsgs_dbg!(r, ip, ieq, R)
    if r > DSGS_DBG[1]
        DSGS_DBG[1] = r;   DSGS_DBG[2] = Float64(ip)
        DSGS_DBG[3] = Float64(ieq); DSGS_DBG[4] = R
    end
    return nothing
end

function dsgs_monitor(params, time)
    DSGS_MONITOR[] || return nothing
    MPI.Comm_rank(get_mpi_comm()) == 0 || return nothing
    nelem = Int(params.mesh.nelem)
    nelem > 0 || return nothing

    sgs = params.sgs
    if sgs isa SGS_DSGS
        νmax = maximum(sgs.ν_el); νmean = sum(sgs.ν_el)/nelem; iemax = argmax(sgs.ν_el)
        den  = sgs.denom
    else
        # 1D/2D: the per-equation matrix is all there is. Slot 2 (a momentum
        # slot on every system that uses this) is the representative one.
        col  = size(params.μ_dsgs, 2) >= 2 ? 2 : 1
        v    = @view params.μ_dsgs[1:nelem, col]
        νmax = maximum(v); νmean = sum(v)/nelem; iemax = argmax(v)
        den  = Float64[]
    end

    nop  = Int(params.mesh.nop)
    Δmax = length(params.mesh.Δelem_filter) == nelem && nop > 0 ?
           maximum(params.mesh.Δelem_filter)/nop : Float64(params.mesh.Δeffective_l)

    @printf(" #  DSGS t=%.3f  nu max %.4g (el %d) mean %.4g  Δ %.4g%s\n",
            time, νmax, iemax, νmean, Δmax,
            isempty(den) ? "" : "  den " *
                string([round(d; sigdigits = 3) for d in den]))

    ip = Int(DSGS_DBG[2])
    if ip > 0
        c  = params.mesh.coords
        nsd = size(c, 1)
        pos = nsd >= 3 ? @sprintf("(%.0f, %.0f, %.0f)", c[1,ip], c[2,ip], c[3,ip]) :
                         @sprintf("(%.0f, %.0f)",       c[1,ip], c[2,ip])
        @printf(" #        worst ratio %.4g  eq %d  R %.4g  at ip %d %s%s\n",
                DSGS_DBG[1], Int(DSGS_DBG[3]), DSGS_DBG[4], ip, pos,
                _dsgs_on_boundary(params.mesh, ip) ? "  <-- ON A BOUNDARY" : "")
    end
    return nothing
end

# Is this node on a domain boundary? Answered from the mesh's own boundary
# node lists rather than from the coordinates, so it stays right on a warped
# or partially-periodic mesh.
function _dsgs_on_boundary(mesh, ip::Int)
    pf = mesh.poin_in_bdy_face
    if length(pf) > 0
        for k in eachindex(pf)
            pf[k] == ip && return true
        end
    end
    pe = mesh.poin_in_bdy_edge
    if length(pe) > 0
        for k in eachindex(pe)
            pe[k] == ip && return true
        end
    end
    return false
end
