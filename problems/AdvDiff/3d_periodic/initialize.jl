function initialize(SD::NSD_3D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    println(" Initialize 3D periodic advection field ...")
    
    #---------------------------------------------------------------------------------
    # Solution variables:
    #
    # NOTICE: while these names can be arbitrary, the length of this tuple
    # defines neqs, which is the second dimension of q = define_q()
    # 
    #---------------------------------------------------------------------------------
    qvars = ["u"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))
    if get(inputs, :lrestart_amr, false)
        read_vtk_amr_restart!(q, mesh, inputs; output_dir=OUTPUT_DIR, varnames=qvars)
        return q
    end
    #---------------------------------------------------------------------------------
    
    if (inputs[:backend] == CPU())
        PhysConst = PhysicalConst{Float64}()
        if inputs[:lrestart] == true
            #
            # READ RESTART HDF5:
            #
            q.qn, q.qe = read_output(mesh.SD, inputs[:restart_input_file_path], inputs, mesh.npoin, HDF5(); nvar=length(qvars))
            PhysConst = PhysicalConst{Float64}()
        
            for ip=1:mesh.npoin
                ρ  = q.qn[ip,1]
                ρθ = q.qn[ip,5]
                θ  = ρθ/ρ
                P = perfectGasLaw_ρθtoP(PhysConst, ρ=ρ, θ=θ)
                q.qn[ip,end] = P
            
                ρe  = q.qe[ip,1]
                ρθe = q.qe[ip,5]
                θe  = ρθe/ρ
                Pe = perfectGasLaw_ρθtoP(PhysConst, ρ=ρe, θ=θe)
                q.qe[ip,end] = Pe
            end
        
        else
            #
            # INITIAL STATE from scratch:
            #
            xc = 0.0#(maximum(@view(mesh.coords[1,:])) + minimum(@view(mesh.coords[1,:])))/2
            yc = 0.0#(maximum(@view(mesh.coords[2,:])) + minimum(@view(mesh.coords[2,:])))/2
            zc = 0.0
            rc = 0.5 #m
        
            θc   =   1.0 #K
            for ip = 1:mesh.npoin
            
                x, y, z = mesh.coords[1,ip], mesh.coords[2,ip], mesh.coords[3,ip]
            
                r = sqrt( (x - xc)^2 + (y - yc)^2 + (z - zc)^2 )
            
                Δθ = 0.0 #K
                if r < rc
                    Δθ = θc*(1.0 - r/rc)
                end
                q.qn[ip,1] = Δθ
                q.qe[ip,1] = 0.0
                #end
            end
        end
    
    end
    return q
end

@kernel function initialize_gpu!(qn, qe, x, y, z, xc, rθ, zc, θref, θc, PhysConst, lpert)
    ip = @index(Global, Linear)

    T = eltype(x)
    x = x[ip]
    y = y[ip]
    z = z[ip]
    r = sqrt( (x - xc)^2 + (z - zc)^2 )
    Δθ = T(0.0) #K
    
    if r < rθ
        Δθ = T(θc*(T(1.0) - r/rθ))
    end
    
    θ = θref + Δθ
    p    = PhysConst.pref*(T(1.0) - PhysConst.g*z/(PhysConst.cp*θ))^(PhysConst.cpoverR) #Pa
    pref = PhysConst.pref*(T(1.0) - PhysConst.g*z/(PhysConst.cp*θref))^(PhysConst.cpoverR)
    ρ    = perfectGasLaw_θPtoρ(PhysConst; θ=θ,    Press=p)    #kg/m³
    ρref = perfectGasLaw_θPtoρ(PhysConst; θ=θref, Press=pref) #kg/m³

    u = T(0.0)
    v = T(0.0)
    w = T(0.0)

    if (lpert)
        qn[ip,1] = ρ - ρref
        qn[ip,2] = ρ*u - ρref*u
        qn[ip,3] = ρ*v - ρref*v
        qn[ip,4] = ρ*w - ρref*w
        qn[ip,5] = ρ*θ - ρref*θref
        qn[ip,end] = p
    else
        qn[ip,1] = ρ
        qn[ip,2] = ρ*u
        qn[ip,3] = ρ*v
        qn[ip,4] = ρ*w
        qn[ip,5] = ρ*θ
        qn[ip,end] = p
    end

                    #Store initial background state for plotting and analysis of pertuebations
    qe[ip,1] = ρref
    qe[ip,2] = ρref*u
    qe[ip,3] = ρref*v
    qe[ip,4] = ρref*w
    qe[ip,5] = ρref*θref
    qe[ip,end] = pref

end


function user_get_adapt_flags!(adapt_flags, inputs, old_ad_lvl, q, qe,
                                Tabs, qn, qc, qi, qr,
                                qs, qg, Pr, Ps, Pg,
                                S_micro, qsatt,
                                connijk, nelem, ngl,
                                coords,
                                max_level)
    ips         = KernelAbstractions.zeros(CPU(), TInt, ngl * ngl * ngl)
    tol         = 0.1
    
    for iel = 1:nelem
        m = 1
        for i = 1:ngl
            for j = 1:ngl
                for k = 1:ngl
                    ips[m] = connijk[iel, i, j, k]
                    m += 1
                end
            end
        end
        u      = q[ips, 1]
        u_ref  = qe[ips, 1]
        du     = u - u_ref
        # println(du)
        if any(du .> tol) && (old_ad_lvl[iel] < max_level)
            adapt_flags[iel] = refine_flag
        end
        if all(du .< tol)
            adapt_flags[iel] = coarsen_flag
        end
    end
end
