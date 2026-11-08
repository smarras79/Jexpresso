# DBG_SPONGE_FORM=primitive relaxes u, v, w instead of ρu, ρv, ρw (default: conserved, as v2)
const GIGALES_SPONGE_PRIMITIVE = get(ENV, "DBG_SPONGE_FORM", "conserved") == "primitive"
# DBG_CORIOLIS=false: no Coriolis and no geostrophic forcing; DBG_SPONGE=false: no sponge
# DBG_NUDGE_TAU=7200 (user_inputs.jl :uv_nudge_tau): relax the mean u, v to the sounding (paper: 2 h)
const GIGALES_CORIOLIS = get(ENV, "DBG_CORIOLIS", "true") == "true"
const GIGALES_SPONGE   = get(ENV, "DBG_SPONGE", "true") == "true"

function user_source!(S,
                      q, 
                      qe,
                      npoin::Int64,
                      ::CL, ::TOTAL;
                      neqs=1,
                      x=0.0,
                      y=0.0,
                      z=0.0,
                      xmin=0.0, xmax=0.0,
                      ymin=0.0, ymax=0.0,
                      zmin=0.0, zmax=0.0)

    PhysConst = PhysicalConst{Float64}()
    
    #--------------
    # S(q(x)) = -ρg
    #--------------
    ρ  = q[1]
    # -qe[1]
    
    S[1] = 0.0
    S[2] = 0.0
    S[3] = 0.0
    S[4] = -ρ*PhysConst.g
    S[5] = 0.0
    S[6] = 0.0
    S[7] = 0.0

    #--------------
    # Coriolis
    #--------------
    lcoriolis = GIGALES_CORIOLIS
    lgeostrophic = true
    lsponge      = GIGALES_SPONGE
    
    #--------------
    # SPONGE
    #--------------
    if lsponge == true
        zs = 19000.0
    	xr = 0.0
    	xl = 0.0
    	α  = 1/120.0
        if (z >= zs)#nsponge_points * dsy) #&& dbl >= 0.0)
                betay_coe = α * sinpi(0.5*(z - zs)/(zmax - zs))^2#1.0 - tanh(dbl/5000.0)#(nsponge_points * dsy))
        else
            betay_coe = 0.0
        end
    	ctop= 1.0*betay_coe

	#if (x >= xr)#nsponge_points * dsy) #&& dbl >= 0.0)
	        #    betaxr_coe =  sinpi(0.5*(x-xr)/(xmax-xr))#1.0 - tanh(dbl/5000.0)#(nsponge_points * dsy))
    	#else
    	betaxr_coe = 0.0
    	#end
    
       #if (x <= xl)#nsponge_points * dsy) #&& dbl >= 0.0)
       #    betaxl_coe =  sinpi(0.5*(xl-x)/(xl-xmin))#1.0 - tanh(dbl/5000.0)#(nsponge_points * dsy))
        #else
         betaxl_coe = 0.0
        #end
    
        cxr = 0.0*betaxr_coe
        cxl = 0.0*betaxl_coe
        cyr = 0.0
        cyl = 0.0
        cs  = 1.0 - (1.0 - ctop)*(1.0 - cxr)*(1.0 - cxl)*(1.0 - cyr)*(1.0 - cyl)

        #@info "β x: " ctop,cxr,cxl,cs, zs, y, x, ymin, ymax, dsy, dbl
        # S[1] -= (cs)*(q[1]-qe[1])
        if GIGALES_SPONGE_PRIMITIVE
            # relax the WIND, not the momentum: with ρ free the conserved form
            # pulls u towards ρe*ue/ρ (mainline d7c0b6e2, LESICP6)
            ρe = qe[1]
            S[2] -= cs*ρ*(q[2]/ρ - qe[2]/ρe)
            S[3] -= cs*ρ*(q[3]/ρ - qe[3]/ρe)
            S[4] -= cs*ρ*(q[4]/ρ - qe[4]/ρe)
        else
            S[2] -= cs*(q[2]-qe[2])
            S[3] -= cs*(q[3]-qe[3])
            S[4] -= cs*(q[4]-qe[4])
        end
        # S[5] -= cs*(q[5]-qe[5])
    end	 #sponge

    
    #Coriolis & geostrophic wind    
    if lcoriolis == true
        f = 1.0e-4
        u_vel = q[2]
        v_vel = q[3]
        S[2] += f * v_vel
        S[3] -= f * u_vel

        if lgeostrophic == true
            U_geo = qe[2]/qe[1] #10.0
            V_geo = qe[3]/qe[1] #0.0

            S[2] -= q[1] * f * V_geo
            S[3] += q[1] * f * U_geo
        end
    end

    # uv nudging of the horizontal mean wind to the sounding (:uv_nudge_tau > 0, uv_nudging.jl)
    if UV_NUDGE.on
        du, dv = uv_nudge_tendency(z, qe[2]/qe[1], qe[3]/qe[1])
        S[2] += ρ * du
        S[3] += ρ * dv
    end
        
    return  S
end

function user_source!(S,
                      q, 
                      qe,
                      npoin::Int64,
                      ::CL, ::PERT;
                      neqs=1,
                      x=0.0,
                      y=0.0,
                      z=0.0,
                      xmin=0.0, xmax=0.0,
                      ymin=0.0, ymax=0.0,
                      zmin=0.0, zmax=0.0)

    PhysConst = PhysicalConst{Float64}()
    
    #--------------
    # S(q(x)) = -ρg
    #--------------
    ρ  = q[1]
    
    S[1] = 0.0
    S[2] = 0.0
    S[3] = 0.0
    S[4] = -ρ*PhysConst.g
    S[5] = 0.0
    S[6] = 0.0
    S[7] = 0.0

    #--------------
    # Coriolis
    #--------------
    lcoriolis = true
    lgeostrophic = true
    
    #--------------
    # SPONGE
    #--------------
    if inputs[:lsponge] == true
        zs = inputs[:zsponge]
    	xr = 0.0
    	xl = 0.0
    	α  = 1/60.0
        if (z >= zs)
                betay_coe = α * sinpi(0.5*(z - zs)/(zmax - zs))^2
        else
            betay_coe = 0.0
        end
    	ctop= 1.0*betay_coe

    	betaxr_coe = 0.0
         betaxl_coe = 0.0

        cxr = 0.0*betaxr_coe
        cxl = 0.0*betaxl_coe
        cyr = 0.0
        cyl = 0.0
        cs  = 1.0 - (1.0 - ctop)*(1.0 - cxr)*(1.0 - cxl)*(1.0 - cyr)*(1.0 - cyl)

        # S[1] -= cs*(q[1])
        S[2] -= cs*(q[2])
    	S[3] -= cs*(q[3])
        S[4] -= cs*(q[4])
        # S[5] -= cs*(q[5])
    end	 #sponge

    
    #Coriolis & geostrophic wind    
    if lcoriolis == true
        f = 1.0e-4
        u_vel = q[2]
        v_vel = q[3]
        S[2] += f * v_vel
        S[3] -= f * u_vel

        if lgeostrophic == true
            U_geo = qe[2]/qe[1] #10.0
            V_geo = qe[3]/qe[1] #0.0

            S[2] -= q[1] * f * V_geo
            S[3] += q[1] * f * U_geo
        end
    end
        
    return  S
end
