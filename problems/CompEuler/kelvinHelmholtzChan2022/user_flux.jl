function user_flux!(F, G, SD::NSD_2D,
                    q,
                    qe,
                    mesh::St_mesh,
                    ::CL, ::TOTAL; neqs=4, ip=1)

    PhysConst = PhysicalConst{Float64}()
    ρ  = q[1]
    ρu = q[2]
    ρv = q[3]

    u  = ρu/ρ
    v  = ρv/ρ

    if ENERGY_EQUATION_THETA[]
        # Slot 4 carries ρθ; pressure from the perfect-gas law in (ρ, θ).
        ρθ = q[4]
        θ  = ρθ/ρ
        Pressure = perfectGasLaw_ρθtoP(PhysConst, ρ, θ)

        F[1] = ρu
        F[2] = ρu*u + Pressure
        F[3] = ρv*u
        F[4] = ρθ*u

        G[1] = ρv
        G[2] = ρu*v
        G[3] = ρv*v + Pressure
        G[4] = ρθ*v
    else
        # Slot 4 carries ρE; total-energy form.
        ρe        = q[4]
        γ         = PhysConst.γ
        γm1       = γ - 1.0
        velomagsq = (u*u + v*v)
        ke        = 0.5*ρ*velomagsq
        Pressure  = γm1*(ρe - ke)

        F[1] = ρu
        F[2] = ρu*u + Pressure
        F[3] = ρv*u
        F[4] = u*(ke + γ*Pressure/γm1)

        G[1] = ρv
        G[2] = ρu*v
        G[3] = ρv*v + Pressure
        G[4] = v*(ke + γ*Pressure/γm1)
    end
end


@inline stolarsky_mean(x::Real, y::Real, gamma::Real) = stolarsky_mean(promote(x, y)...,
                                                                       gamma)

@inline function stolarsky_mean(x::RealT, y::RealT, gamma::Real) where {RealT <: Real}
    epsilon_f2 = convert(RealT, 1.0e-4)
    f2 = (x * (x - 2 * y) + y * y) / (x * (x + 2 * y) + y * y) # f2 = f^2
    if f2 < epsilon_f2
        # convenience coefficients
        c1 = convert(RealT, 1 / 3) * (gamma - 2)
        c2 = convert(RealT, -1 / 15) * (gamma + 1) * (gamma - 3) * c1
        c3 = convert(RealT, -1 / 21) * (2 * gamma * (gamma - 2) - 9) * c2
        return 0.5f0 * (x + y) * @evalpoly(f2, 1, c1, c2, c3)
    else
        if gamma isa Integer
            yg = y^(gamma - 1)
            xg = x^(gamma - 1)
        else
            yg = exp((gamma - 1) * log(y)) # equivalent to y^gamma but faster for non-integers
            xg = exp((gamma - 1) * log(x)) # equivalent to x^gamma but faster for non-integers
        end
        return (gamma - 1) * (yg * y - xg * x) / (gamma * (yg - xg))
    end
end

@inline function convert_transformed_to_primitive(u_transformed) 
    return u_transformed
end

@inline function convert_derivative_to_primitive(u, gradient) 
    return gradient
end

function flux_parabolic(u, gradients, orientation::Integer, visc_coeffieq, inputs, delta2)
	# Here, `u` is assumed to be the "transformed" variables specified by `gradient_variable_transformation`.
    rho, v1, v2, _ = convert_transformed_to_primitive(u)
    # Here `gradients` is assumed to contain the gradients of the primitive variables (rho, v1, v2, T)
    # either computed directly or reverse engineered from the gradient of the entropy variables
    # by way of the `convert_gradient_variables` function.
    _, dv1dx, dv2dx, dTdx = convert_derivative_to_primitive(u, gradients[1])
    _, dv1dy, dv2dy, dTdy = convert_derivative_to_primitive(u, gradients[2])

    # Components of viscous stress tensor

    # (4 * (v1)_x / 3 - 2 * (v2)_y / 3)
    tau_11 = (4 * dv1dx - 2 * dv2dy) / 3
    # ((v1)_y + (v2)_x)
    # stress tensor is symmetric
    tau_12 = dv1dy + dv2dx # = tau_21
    # (4/3 * (v2)_y - 2/3 * (v1)_x)
    tau_22 = (4 * dv2dy - 2 * dv1dx) / 3

    PhysConst = PhysicalConst{Float64}()

    mu_eff_momentum = SGS_diffusion(visc_coeffieq, 2,  # ieq=2 for u-momentum
                                    rho, dv1dx, dv2dy, dv1dy, dv2dx,
                                    PhysConst, delta2, inputs, SMAG(), NSD_2D())
    
    kappa_eff_temp = SGS_diffusion(visc_coeffieq, 4,  # ieq=4 for temperature
                                    rho, dv1dx, dv2dy, dv1dy, dv2dx,
                                   PhysConst, delta2, inputs, SMAG(), NSD_2D())
    
    mu_total = mu_eff_momentum 
    mu_total = 1e-4
    
        cp = PhysConst.cp
        kappa = kappa_eff_temp / cp 
	Pr = 0.72
	gamma =  PhysConst.γ
	kappa = gamma /(gamma-1)/ Pr
        q1 = kappa * dTdx
        q2 = kappa * dTdy

    # In the simplest cases, the user passed in `mu` or `mu()`
    # (which returns just a constant) but
    # more complex functions like Sutherland's law are possible.
    # `dynamic_viscosity` is a helper function that handles both cases
    # by dispatching on the type of `equations.mu`.
    #mu = dynamic_viscosity(u, equations)
    #mu = 1e-4 
    mu = mu_total

    if orientation == 1
        # parabolic flux components in the x-direction
        f1 = 0
        f2 = tau_11 * mu
        f3 = tau_12 * mu
        f4 = (v1 * tau_11 + v2 * tau_12 + q1) * mu 

        return SVector(f1, f2, f3, f4)
    else # if orientation == 2
        # parabolic flux components in the y-direction
        # Note, symmetry is exploited for tau_12 = tau_21
        g1 = 0
        g2 = tau_12 * mu # tau_21 * mu
        g3 = tau_22 * mu
        g4 = (v1 * tau_12 + v2 * tau_22 + q2) * mu 

        return SVector(g1, g2, g3, g4)
    end
end
