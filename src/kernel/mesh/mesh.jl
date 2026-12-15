# PERF: `using .JeGeometry` was dropped — the JeGeometry submodule
# wrapper in Geom.jl was flattened into the top-level Jexpresso module
# so the package as a whole can precompile (the wrapper had carried
# `__precompile__(false)`, which disabled the entire package's cache).
# All names that `using .JeGeometry` brought in are now defined
# directly in Jexpresso, so nothing further is needed here.

export St_mesh
export mod_mesh_mesh_driver
export mod_mesh_build_mesh!
export mod_mesh_read_gmsh!


include("warping.jl")
include("stretching.jl")
include("exact_geometry.jl")

function make_extra_mesh_1D(nelem, nop, θmin, θmax, backend, inputs, lper)
    npoin = nelem*nop+1
    dims1 = (npoin)
    dims2 = (nelem,nop+1)
    dims3 = (nelem)
    dims4 = (nelem, 0, nop+1)
    dims5 = (2,npoin)
    extra_mesh = St_extra_mesh{TInt, TFloat, NSD_1D(), dims1, dims2, dims3, dims4, dims5, nelem, npoin, backend}()
    Δθe = KernelAbstractions.zeros(backend, TFloat, nelem)
    Δθe .= (θmax-θmin)/nelem
    extra_mesh.extra_coords[1,1]      = θmin
    extra_mesh.extra_connijk[1,1]     = 1
    extra_mesh.extra_connijk[1,nop+1] = 2
    extra_mesh.extra_coords[2]      = Δθe[1]
    extra_mesh.extra_nop             .= nop
    ip = 2
    for e=2:nelem-1
        extra_mesh.extra_connijk[e,1] = ip
        extra_mesh.extra_connijk[e,nop+1] = ip+1
        extra_mesh.extra_coords[ip+1] = θmin + Δθe[e]*e
        ip +=1
    end

    extra_mesh.extra_connijk[nelem,1] = ip
    extra_mesh.extra_connijk[nelem,nop+1] = ip+1
    extra_mesh.extra_coords[ip+1] = θmax
    ip += 1
    ip_end = ip
    lgl = basis_structs_ξ_ω!(LGL(), nop, backend)
    extra_mesh.ωθ = lgl.ω
    ip +=1

    for e=1:nelem
        ip1 = extra_mesh.extra_connijk[e,1]
        ip2 = extra_mesh.extra_connijk[e,nop+1]
        for i=2:nop
            ξ = lgl.ξ[i]
            extra_mesh.extra_coords[ip] = extra_mesh.extra_coords[ip1]*(1.0-ξ)*0.5+extra_mesh.extra_coords[ip2]*(1.0 + ξ)*0.5
            extra_mesh.extra_connijk[e,i] = ip
            ip += 1
        end
    end
    metrics = allocate_metrics(NSD_1D(), nelem, 0, nop+1, TFloat, backend)

    for iel = 1:nelem
        for i = 1:nop+1
            for k = 1:nop+1
                metrics.dxdξ[iel, k, 1]  = Δθe[iel]/2
                metrics.Je[iel, k, 1]   = metrics.dxdξ[iel, k, 1]
                metrics.dξdx[iel, k, 1] = 1.0/metrics.Je[iel, k, 1]
            end
        end
    end

    extra_mesh.extra_metrics = metrics

    if (lper)
        ip_old = extra_mesh.extra_connijk[nelem,nop+1]
        extra_mesh.extra_connijk[nelem,nop+1] = 1
        for e=1:extra_mesh.extra_nelem
            for i=1:extra_mesh.extra_nop[e]+1
                ip = extra_mesh.extra_connijk[e,i]
                if (ip >= ip_old)
                    extra_mesh.extra_connijk[e,i] -= 1
                end
            end
        end
        for i = ip_old+1: extra_mesh.extra_npoin
            extra_mesh.extra_coords[i-1] = extra_mesh.extra_coords[i]
        end
        extra_mesh.extra_npoin -= 1
    end

    basis = build_Interpolation_basis!(LagrangeBasis(), lgl.ξ, lgl.ξ, TFloat, inputs[:backend])
    extra_mesh.ψ = basis.ψ
    extra_mesh.dψ = basis.dψ
    Me = KernelAbstractions.zeros(backend, TFloat, (nop+1)^2, Int64(nelem))
    build_mass_matrix!(Me, NSD_1D(), Inexact(), basis.ψ, lgl.ω, nelem, metrics.Je, Δθe, nop, nop, TFloat)
    M    = KernelAbstractions.zeros(backend, TFloat, Int64(npoin))
    Minv = KernelAbstractions.zeros(backend, TFloat, Int64(npoin))
    DSS_mass!(M, NSD_1D(), Inexact(), Me, extra_mesh.extra_connijk, nelem, npoin, nop, TFloat; llump=inputs[:llump])
    Minv .= TFloat(1.0)./M
    extra_mesh.Minv = Minv
    return extra_mesh
end

function make_extra_mesh_2D(nelemθ, nelemϕ, nop, θmin, θmax, ϕmin, ϕmax, basis, backend, inputs, lper)
    if (inputs[:lRT_problem] || inputs[:RT_atmos_coupling])
        θmin, θmax = pole_shifted_theta_range(nelemθ, nop+1; pole_fraction=0.01)
    end
    @info "adjusted poles", θmin, θmax

   if (inputs[:lcubed_sphere_angular_mesh])
        ####### PERIODICITY STILL MISSING FOR CUBED SPHERE MESH
        #build quadrant 1
        #first point
        npoin = 6*(nop+1)^2#(nelemθ*nop+1)*(nelemϕ*nop+1)
        dims1 = (2,npoin)
        dims2 = (6,nop+1,nop+1)
        dims3 = (6)
        dims4 = (6, 0, nop+1)
        dims5 = (3,npoin)
        extra_mesh = St_extra_mesh{TInt, TFloat, NSD_2D(), dims1, dims2, dims3, dims4, dims5, 6, npoin, backend}()
        Δθe = (θmax-θmin)/nelemθ
        Δϕe = (ϕmax-ϕmin)/nelemϕ
        extra_mesh.extra_nop             .= nop
        x = -1
        y = -1
        z = -1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = x/r
        y1 = -y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) - 3*π/4
        if (ϕ < 0)
            ϕ = ϕ + 2*π
        end
        extra_mesh.extra_connijk[1,1,1] = 1
        extra_mesh.extra_coords[1,1] = θ
        extra_mesh.extra_coords[2,1] = ϕ
        extra_mesh.extra_coords_cart[1,1] = x1
        extra_mesh.extra_coords_cart[2,1] = -y1
        extra_mesh.extra_coords_cart[3,1] = z1
        #second point
        x = -1
        y = 1
        z = -1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = x/r
        y1 = -y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) - 3*π/4 
        if (ϕ < 0)
            ϕ = ϕ + 2*π
        end 
        extra_mesh.extra_connijk[1,nop+1,1] = 2
        extra_mesh.extra_coords[1,2] = θ
        extra_mesh.extra_coords[2,2] = ϕ
        extra_mesh.extra_coords_cart[1,2] = x1
        extra_mesh.extra_coords_cart[2,2] = -y1
        extra_mesh.extra_coords_cart[3,2] = z1
        #third point
        x = -1
        y = -1
        z = 1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = x/r
        y1 = -y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) - 3*π/4
        if (ϕ < 0)
            ϕ = ϕ + 2*π
        end 
        extra_mesh.extra_connijk[1,1,nop+1] = 3
        extra_mesh.extra_coords[1,3] = θ
        extra_mesh.extra_coords[2,3] = ϕ
        extra_mesh.extra_coords_cart[1,3] = x1
        extra_mesh.extra_coords_cart[2,3] = -y1
        extra_mesh.extra_coords_cart[3,3] = z1
        #fourth point
        x = -1
        y = 1
        z = 1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = x/r
        y1 = -y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) - 3*π/4
        if (ϕ < 0)
            ϕ = ϕ + 2*π
        end 
        extra_mesh.extra_connijk[1,nop+1,nop+1] = 4
        extra_mesh.extra_coords[1,4] = θ
        extra_mesh.extra_coords[2,4] = ϕ
        extra_mesh.extra_coords_cart[1,4] = x1
        extra_mesh.extra_coords_cart[2,4] = -y1
        extra_mesh.extra_coords_cart[3,4] = z1
        #build quadrant 2
        #first point
        extra_mesh.extra_connijk[2,1,1] = 2
        #third point
        extra_mesh.extra_connijk[2,1,nop+1] = 4
        #second point
        x = 1
        y = 1
        z = -1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = -x/r
        y1 = y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) + π/4
        extra_mesh.extra_connijk[2,nop+1,1] = 5
        extra_mesh.extra_coords[1,5] = θ
        extra_mesh.extra_coords[2,5] = ϕ
        extra_mesh.extra_coords_cart[1,5] = -x1
        extra_mesh.extra_coords_cart[2,5] = y1
        extra_mesh.extra_coords_cart[3,5] = z1
        #fourth point
        x = 1
        y = 1
        z = 1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = -x/r
        y1 = y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) +π/4
        extra_mesh.extra_connijk[2,nop+1,nop+1] = 6
        extra_mesh.extra_coords[1,6] = θ
        extra_mesh.extra_coords[2,6] = ϕ
        extra_mesh.extra_coords_cart[1,6] = -x1
        extra_mesh.extra_coords_cart[2,6] = y1
        extra_mesh.extra_coords_cart[3,6] = z1
        #build quadrant 3
        #first point
        extra_mesh.extra_connijk[3,1,1] = 5
        #third point
        extra_mesh.extra_connijk[3,1,nop+1] = 6
        #second point
        x = 1
        y = -1
        z = -1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = x/r
        y1 = y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) + 3*π/2 + π/4 
        extra_mesh.extra_connijk[3,nop+1,1] = 7
        extra_mesh.extra_coords[1,7] = θ
        extra_mesh.extra_coords[2,7] = ϕ
        extra_mesh.extra_coords_cart[1,7] = x1
        extra_mesh.extra_coords_cart[2,7] = y1
        extra_mesh.extra_coords_cart[3,7] = z1
        #fourth point
        x = 1
        y = -1
        z = 1
        r = sqrt(x^2 + y^2 + z^2)
        x1 = x/r
        y1 = y/r
        z1 = z/r
        θ = asin(z1) + π/2
        ϕ = atan(y1,x1) + 3*π/2 + π/4
        extra_mesh.extra_connijk[3,nop+1,nop+1] = 8
        extra_mesh.extra_coords[1,8] = θ
        extra_mesh.extra_coords[2,8] = ϕ
        extra_mesh.extra_coords_cart[1,8] = x1
        extra_mesh.extra_coords_cart[2,8] = y1
        extra_mesh.extra_coords_cart[3,8] = z1

        #build quadrant 4
        #second point
        extra_mesh.extra_connijk[4,nop+1,1] = 1
        #fourth point
        extra_mesh.extra_connijk[4,nop+1,nop+1] = 3
        #first point
        extra_mesh.extra_connijk[4,1,1] = 7
        #third point
        extra_mesh.extra_connijk[4,1,nop+1] = 8
        #build quadrant 5
        #first point
        extra_mesh.extra_connijk[5,1,1] = 3
        #second point
        extra_mesh.extra_connijk[5,nop+1,1] = 4
        #third point
        extra_mesh.extra_connijk[5,1,nop+1] = 8
        #fourth point
        extra_mesh.extra_connijk[5,nop+1,nop+1] = 6
        #build quadrant 6
        #third point
        extra_mesh.extra_connijk[6,1,nop+1] = 1
        #fourth point
        extra_mesh.extra_connijk[6,nop+1,nop+1] = 2
        #first point
        extra_mesh.extra_connijk[6,1,1] = 7
        #second point
        extra_mesh.extra_connijk[6,nop+1,1] = 5
        lgl = basis_structs_ξ_ω!(LGL(), nop, backend)
        extra_mesh.ωθ = lgl.ω
        extra_mesh.ωϕ = lgl.ω
        #construct edge nodes
        #first quadrant
        ip = 9
        #first edge
        for i=2:nop
            
            y = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            z = -1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            x = -1
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = -y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) - 3*π/4
            if (ϕ < 0)
                ϕ = ϕ + 2*π
            end 
            extra_mesh.extra_connijk[1,i,1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = -y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #second edge
        for i=2:nop

            y = -1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = -1
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = -y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) - 3*π/4
            if (ϕ < 0)
                ϕ = ϕ + 2*π
            end 
            extra_mesh.extra_connijk[1,1,i] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = -y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #third edge
        for i=2:nop

            y = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            z = (1)#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            x = -1
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = -y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) - 3*π/4
            if (ϕ < 0)
                ϕ = ϕ + 2*π
            end 
            extra_mesh.extra_connijk[1,i,nop+1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = -y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #fourth edge
        for i=2:nop

            y = 1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = -1
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = -y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) - 3*π/4
            if (ϕ < 0)
                ϕ = ϕ + 2*π
            end 
            extra_mesh.extra_connijk[1,nop+1,i] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = -y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end

        #second quadrant
        #first edge
        for i=2:nop

            y = 1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = -1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = -x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) +π/4
            extra_mesh.extra_connijk[2,i,1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = -x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #second edge
        for i=2:nop
            extra_mesh.extra_connijk[2,1,i] = extra_mesh.extra_connijk[1,nop+1,i]
        end
        #third edge
        for i=2:nop

            y = 1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = -x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) +π/4
            extra_mesh.extra_connijk[2,i,nop+1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = -x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #fourth edge
        for i=2:nop

            y = 1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = -x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) +π/4
            extra_mesh.extra_connijk[2,nop+1,i] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = -x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #third quadrant
        #first edge
        for i=2:nop
            
            y = (-1)*(1.0-lgl.ξ[nop+2-i])*0.5+(1)*(1.0 + lgl.ξ[nop+2-i])*0.5
            z = -1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) + π + π/4
            extra_mesh.extra_connijk[3,i,1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        # second edge
        for i=2:nop

            extra_mesh.extra_connijk[3,1,i] = extra_mesh.extra_connijk[2,nop+1,i]
        end
        #third edge
        for i=2:nop

            y = (-1)*(1.0-lgl.ξ[nop+2-i])*0.5+(1)*(1.0 + lgl.ξ[nop+2-i])*0.5
            z = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) +π + π/4   
            extra_mesh.extra_connijk[3,i,nop+1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #fourth edge
        for i=2:nop

            y = -1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) +3*π/2 + π/4
            extra_mesh.extra_connijk[3,nop+1,i] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #fourth quadrant
        #first edge
        for i=2:nop

            y = -1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = -1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = (-1)*(1.0-lgl.ξ[nop+2-i])*0.5+(1)*(1.0 + lgl.ξ[nop+2-i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) + 2*π + π/4
            extra_mesh.extra_connijk[4,i,1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #second edge
        for i=2:nop
            extra_mesh.extra_connijk[4,1,i] = extra_mesh.extra_connijk[3,nop+1,i]
        end
        #third edge
        for i=2:nop

            y = -1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
            z = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
            x = (-1)*(1.0-lgl.ξ[nop+2-i])*0.5+(1)*(1.0 + lgl.ξ[nop+2-i])*0.5
            r = sqrt(x^2 + y^2 + z^2)
            x1 = x/r
            y1 = y/r
            z1 = z/r
            θ = asin(z1) + π/2
            ϕ = atan(y1,x1) + 2*π + π/4
            extra_mesh.extra_connijk[4,i,nop+1] = ip
            extra_mesh.extra_coords[1,ip] = θ
            extra_mesh.extra_coords[2,ip] = ϕ
            extra_mesh.extra_coords_cart[1,ip] = x1
            extra_mesh.extra_coords_cart[2,ip] = y1
            extra_mesh.extra_coords_cart[3,ip] = z1
            ip += 1
        end
        #fourth edge
        for i=2:nop
            extra_mesh.extra_connijk[4,nop+1,i] = extra_mesh.extra_connijk[1,1,i]
        end
        #fifth quadrant
        #first edge
        for i=2:nop
            extra_mesh.extra_connijk[5,i,1] = extra_mesh.extra_connijk[1,i,nop+1]
        end
        #second edge
        for i=2:nop
            extra_mesh.extra_connijk[5,1,nop+2-i] = extra_mesh.extra_connijk[4,i,nop+1]
        end
        #third edge
        for i=2:nop
            extra_mesh.extra_connijk[5,nop+2-i,nop+1] = extra_mesh.extra_connijk[3,i,nop+1]
        end
        #fourth edge
        for i=2:nop
            extra_mesh.extra_connijk[5,nop+1,i] = extra_mesh.extra_connijk[2,i,nop+1]
        end
        #sixth quadrant
        #first edge
        for i=2:nop
            extra_mesh.extra_connijk[6,nop+2-i,1] = extra_mesh.extra_connijk[3,i,1]
        end
        #second edge
        for i=2:nop
            extra_mesh.extra_connijk[6,1,i] = extra_mesh.extra_connijk[4,i,1]
        end
        #third edge
        for i=2:nop
            extra_mesh.extra_connijk[6,i,nop+1] = extra_mesh.extra_connijk[1,i,1]
        end
        #fourth edge
        for i=2:nop
            extra_mesh.extra_connijk[6,nop+1,nop+2-i] = extra_mesh.extra_connijk[2,i,1]
        end
        #finished with cubed sphere element edges, populate interior nodes next
        #first quadrant
        for i=2:nop
            for j=2:nop
                y = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                z = (-1)*(1.0-lgl.ξ[j])*0.5+(1)*(1.0 + lgl.ξ[j])*0.5
                x = -1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                r = sqrt(x^2 + y^2 + z^2)
                x1 = x/r
                y1 = -y/r
                z1 = z/r
                θ = asin(z1) + π/2
                ϕ = atan(y1,x1) - 3*π/4
                if (ϕ < 0)
                    ϕ = ϕ + 2*π
                end 
                extra_mesh.extra_connijk[1,i,j] = ip
                extra_mesh.extra_coords[1,ip] = θ
                extra_mesh.extra_coords[2,ip] = ϕ
                extra_mesh.extra_coords_cart[1,ip] = x1
                extra_mesh.extra_coords_cart[2,ip] = -y1
                extra_mesh.extra_coords_cart[3,ip] = z1
                ip += 1
            end
        end
        #second quadrant
        for i=2:nop
            for j=2:nop
                y = 1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
                z = (-1)*(1.0-lgl.ξ[j])*0.5+(1)*(1.0 + lgl.ξ[j])*0.5
                x = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                r = sqrt(x^2 + y^2 + z^2)
                x1 = -x/r
                y1 = y/r
                z1 = z/r
                θ = asin(z1) + π/2
                ϕ = atan(y1,x1) + π/4

                extra_mesh.extra_connijk[2,i,j] = ip
                extra_mesh.extra_coords[1,ip] = θ
                extra_mesh.extra_coords[2,ip] = ϕ
                extra_mesh.extra_coords_cart[1,ip] = -x1
                extra_mesh.extra_coords_cart[2,ip] = y1
                extra_mesh.extra_coords_cart[3,ip] = z1
                ip += 1
            end
        end
        #third quadrant
        for i=2:nop
            for j=2:nop
                y = (-1)*(1.0-lgl.ξ[nop+2-i])*0.5+(1)*(1.0 + lgl.ξ[nop+2-i])*0.5
                z = (-1)*(1.0-lgl.ξ[j])*0.5+(1)*(1.0 + lgl.ξ[j])*0.5
                x = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                r = sqrt(x^2 + y^2 + z^2)
                x1 = x/r
                y1 = y/r
                z1 = z/r
                θ = asin(z1) + π/2
                ϕ = atan(y1,x1) +π + π/4
                extra_mesh.extra_connijk[3,i,j] = ip
                extra_mesh.extra_coords[1,ip] = θ
                extra_mesh.extra_coords[2,ip] = ϕ
                extra_mesh.extra_coords_cart[1,ip] = x1
                extra_mesh.extra_coords_cart[2,ip] = y1
                extra_mesh.extra_coords_cart[3,ip] = z1
                ip += 1
            end
        end
        #fourth quadrant
        for i=2:nop
            for j=2:nop
                y = -1#(-π/4)*(1.0-lgl.ξ[i])*0.5+(π/4)*(1.0 + lgl.ξ[i])*0.5
                z = (-1)*(1.0-lgl.ξ[j])*0.5+(1)*(1.0 + lgl.ξ[j])*0.5
                x = (-1)*(1.0-lgl.ξ[nop+2-i])*0.5+(1)*(1.0 + lgl.ξ[nop+2-i])*0.5
                r = sqrt(x^2 + y^2 + z^2)
                x1 = x/r
                y1 = y/r
                z1 = z/r
                θ = asin(z1) + π/2
                ϕ = atan(y1,x1) + 2*π + π/4
                extra_mesh.extra_connijk[4,i,j] = ip
                extra_mesh.extra_coords[1,ip] = θ
                extra_mesh.extra_coords[2,ip] = ϕ
                extra_mesh.extra_coords_cart[1,ip] = x1
                extra_mesh.extra_coords_cart[2,ip] = y1
                extra_mesh.extra_coords_cart[3,ip] = z1
                ip += 1
            end
        end
        #fifth quadrant
        for i=2:nop
            for j=2:nop
                y = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                z = 1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                x = (-1)*(1.0-lgl.ξ[j])*0.5+(1)*(1.0 + lgl.ξ[j])*0.5
                r = sqrt(x^2 + y^2 + z^2)
                x1 = x/r
                y1 = y/r
                z1 = z/r
                θ = asin(z1) + π/2
                ϕ = atan(y1,x1) + π
                #=if (ϕ == 7*π/4)
                    ϕ = 3*π/4
                elseif (ϕ == 3*π/4)
                    ϕ = 7*π/4
                end=#
                extra_mesh.extra_connijk[5,i,j] = ip
                extra_mesh.extra_coords[1,ip] = θ
                extra_mesh.extra_coords[2,ip] = ϕ
                extra_mesh.extra_coords_cart[1,ip] = x1
                extra_mesh.extra_coords_cart[2,ip] = y1
                extra_mesh.extra_coords_cart[3,ip] = z1
                ip += 1
            end
        end
        #sixth quadrant
        for i=2:nop
            for j=2:nop
                y = (-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                z = -1#(-1)*(1.0-lgl.ξ[i])*0.5+(1)*(1.0 + lgl.ξ[i])*0.5
                x = (-1)*(1.0-lgl.ξ[nop+2-j])*0.5+(1)*(1.0 + lgl.ξ[nop+2-j])*0.5
                r = sqrt(x^2 + y^2 + z^2)
                x1 = -x/r
                y1 = y/r
                z1 = z/r
                θ = asin(z1) + π/2
                ϕ = atan(y1,x1) +π
                #=if (ϕ == 3*π/4)
                    ϕ = 7*π/4
                elseif (ϕ == 7*π/4)
                    ϕ = 3*π/4
                end=#
                extra_mesh.extra_connijk[6,i,j] = ip
                extra_mesh.extra_coords[1,ip] = θ
                extra_mesh.extra_coords[2,ip] = ϕ
                extra_mesh.extra_coords_cart[1,ip] = -x1
                extra_mesh.extra_coords_cart[2,ip] = y1
                extra_mesh.extra_coords_cart[3,ip] = z1
                ip += 1
            end
        end
        extra_mesh.extra_npoin = ip - 1
    else
        npoin = (nelemθ*nop+1)*(nelemϕ*nop+1)
        dims1 = (2,npoin)
        dims2 = (nelemθ*nelemϕ, nop+1, nop+1)
        dims3 = (nelemθ*nelemϕ)
        dims4 = (nelemθ*nelemϕ, 0, nop+1)
        dims5 = (3,npoin)
        ip = 5
        extra_mesh = St_extra_mesh{TInt, TFloat, NSD_2D(), dims1, dims2, dims3, dims4, dims5, nelemθ*nelemϕ, npoin, backend}()
        Δθe = (θmax-θmin)/nelemθ
        Δϕe = (ϕmax-ϕmin)/nelemϕ
        extra_mesh.extra_nop             .= nop
        extra_mesh.extra_connijk[1,1,1] = 1
        extra_mesh.extra_connijk[1,nop+1,1] = 2
        extra_mesh.extra_connijk[1,1,nop+1] = 3
        extra_mesh.extra_connijk[1,nop+1,nop+1] = 4 
        extra_mesh.extra_coords[1,1] = θmin
        extra_mesh.extra_coords[2,1] = ϕmin
        extra_mesh.extra_coords[1,2] = θmin + Δθe
        extra_mesh.extra_coords[2,2] = ϕmin
        extra_mesh.extra_coords[1,3] = θmin
        extra_mesh.extra_coords[2,3] = ϕmin + Δϕe
        extra_mesh.extra_coords[1,4] = θmin + Δθe
        extra_mesh.extra_coords[2,4] = ϕmin + Δϕe
        #construct linear mesh
        for eθ=1:nelemθ
            for eϕ=1:nelemϕ
                if (eϕ > 1 || eθ > 1)
                    e_left = eϕ + (eθ-1 - 1)*nelemϕ
                    e_down = eϕ-1 + (eθ - 1)*nelemϕ
                    e = eϕ + (eθ - 1)*nelemϕ
                    if (eθ > 1 && eϕ > 1)
                        extra_mesh.extra_connijk[e,1,1] = extra_mesh.extra_connijk[e_left,nop+1,1]
                        extra_mesh.extra_connijk[e,1,nop+1] = extra_mesh.extra_connijk[e_left,nop+1,nop+1]
                        extra_mesh.extra_connijk[e,nop+1,1] = extra_mesh.extra_connijk[e_down,nop+1,nop+1]
                        extra_mesh.extra_connijk[e,nop+1,nop+1] = ip
                        extra_mesh.extra_coords[1,ip] = θmin + eθ*Δθe 
                        extra_mesh.extra_coords[2,ip] = ϕmin + eϕ*Δϕe
                        ip += 1
                    elseif (eθ > 1)
                        extra_mesh.extra_connijk[e,1,1] = extra_mesh.extra_connijk[e_left,nop+1,1]
                        extra_mesh.extra_connijk[e,1,nop+1] = extra_mesh.extra_connijk[e_left,nop+1,nop+1]
                        extra_mesh.extra_connijk[e,nop+1,1] = ip
                        extra_mesh.extra_coords[1,ip] = θmin + eθ*Δθe
                        extra_mesh.extra_coords[2,ip] = ϕmin 
                        ip += 1
                        extra_mesh.extra_connijk[e,nop+1,nop+1] = ip
                        extra_mesh.extra_coords[1,ip] = θmin + eθ*Δθe
                        extra_mesh.extra_coords[2,ip] = ϕmin + Δϕe
                        ip += 1
                    elseif (eϕ > 1)
                        extra_mesh.extra_connijk[e,1,1] = extra_mesh.extra_connijk[e_down,1,nop+1]
                        extra_mesh.extra_connijk[e,nop+1,1] = extra_mesh.extra_connijk[e_down,nop+1,nop+1]
                        extra_mesh.extra_connijk[e,1,nop+1] = ip
                        extra_mesh.extra_coords[1,ip] = θmin 
                        extra_mesh.extra_coords[2,ip] = ϕmin + eϕ*Δϕe
                        ip += 1
                        extra_mesh.extra_connijk[e,nop+1,nop+1] = ip
                        extra_mesh.extra_coords[1,ip] = θmin + Δθe
                        extra_mesh.extra_coords[2,ip] = ϕmin + eϕ*Δϕe
                        ip += 1        
                    end
                end
            end
        end
        ip_end = ip
        ## construct high order nodes
        lgl = basis_structs_ξ_ω!(LGL(), nop, backend)
        extra_mesh.ωθ = lgl.ω
        extra_mesh.ωϕ = lgl.ω
        for e=1:nelemθ*nelemϕ
       
            ip1 = extra_mesh.extra_connijk[e,1,1]
            ip2 = extra_mesh.extra_connijk[e,nop+1,1]
            ip3 = extra_mesh.extra_connijk[e,1,nop+1]
        
            for i=1:nop+1
                for j=1:nop+1
                    c1 = ( (i == 1 || i == nop + 1)  && (j > 1 && j < nop+1))
                    c2 = ( (j == 1 || j == nop + 1) && i > 1 && j < nop + 1) 
                    c3 = ( i > 1 && j > 1 && i < nop + 1 && j < nop + 1)
                    if ( (i == 1 || i == nop + 1)  && (j > 1 && j < nop+1)) || ( (j == 1 || j == nop + 1) && (i > 1 && i < nop + 1)) || ( i > 1 && j > 1 && i < nop + 1 && j < nop + 1)
                        ξθ = lgl.ξ[i]
                        ξϕ = lgl.ξ[j]
                        θ = extra_mesh.extra_coords[1,ip1]*(1.0-ξθ)*0.5+extra_mesh.extra_coords[1,ip2]*(1.0 + ξθ)*0.5
                        ϕ = extra_mesh.extra_coords[2,ip1]*(1.0-ξϕ)*0.5+extra_mesh.extra_coords[2,ip3]*(1.0 + ξϕ)*0.5
                        iter = 1
                        test = false
                        while (test == false && iter < ip)
                            if (AlmostEqual(extra_mesh.extra_coords[1,iter],θ) && AlmostEqual(extra_mesh.extra_coords[2,iter],ϕ))
                                test = true
                            end
                            iter += 1
                        end
                        if (test == true)
                            extra_mesh.extra_connijk[e,i,j] = iter - 1
                        else
                            extra_mesh.extra_coords[1,ip] = extra_mesh.extra_coords[1,ip1]*(1.0-ξθ)*0.5+extra_mesh.extra_coords[1,ip2]*(1.0 + ξθ)*0.5
                            extra_mesh.extra_coords[2,ip] = extra_mesh.extra_coords[2,ip1]*(1.0-ξϕ)*0.5+extra_mesh.extra_coords[2,ip3]*(1.0 + ξϕ)*0.5
                            extra_mesh.extra_connijk[e,i,j] = ip
                            ip += 1
                        end
                    end
                end
            end
        end
        extra_mesh.extra_npoin = ip - 1
    end
   # build extra grid metrics
   metrics = allocate_metrics(NSD_2D(), nelemθ*nelemϕ, 0, nop+1, TFloat, backend)
   
   ψ  = @view(basis.ψ[:,:])
   dψ = @view(basis.dψ[:,:])
        
   xij = 0.0
   yij = 0.0
   if !(inputs[:lcubed_sphere_angular_mesh])
        @inbounds for iel = 1:nelemθ*nelemϕ
            for j = 1:nop+1
                for i = 1:nop+1

                    ip = extra_mesh.extra_connijk[iel, i, j]
                    θij = extra_mesh.extra_coords[1,ip]
                    ϕij = extra_mesh.extra_coords[2,ip]
                
                    @turbo for l=1:nop+1
                        for k=1:nop+1
        
                            a = dψ[i,k]*ψ[j,l]
                            b = ψ[i,k]*dψ[j,l]
                            metrics.dxdξ[iel, k, l] += a * θij
                            metrics.dxdη[iel, k, l] += b * θij

                            metrics.dydξ[iel, k, l] += a * ϕij
                            metrics.dydη[iel, k, l] += b * ϕij

                            #@printf(" i,j=%d, %d. x,y=%f,%f \n",i,j,xij, yij)
                        end
                    end
                end
            end
        
            @inbounds for l = 1:nop+1
                for k = 1:nop+1

                    # Extract values from memory once per iteration
                    dxdξ_val = metrics.dxdξ[iel, k, l]
                    dydη_val = metrics.dydη[iel, k, l]
                    dydξ_val = metrics.dydξ[iel, k, l]
                    dxdη_val = metrics.dxdη[iel, k, l]
                    ip = extra_mesh.extra_connijk[iel, k, l]
                    θ = extra_mesh.extra_coords[1,ip]
                    # Compute Je once and reuse its value
                    metrics.Je[iel, k, l] = (dxdξ_val * dydη_val - dydξ_val * dxdη_val)
                    if (inputs[:lRT_problem]) || (inputs[:RT_atmos_coupling])
                        metrics.Je[iel, k, l] = metrics.Je[iel, k, l] * sin(θ)
                    end
                    # Use the precomputed Je value for the other calculations
                    Jinv = 1.0/metrics.Je[iel, k, l]

                    metrics.dξdx[iel, k, l] =  dydη_val * Jinv
                    metrics.dξdy[iel, k, l] = -dxdη_val * Jinv
                    metrics.dηdx[iel, k, l] = -dydξ_val * Jinv
                    metrics.dηdy[iel, k, l] =  dxdξ_val * Jinv

                end
            end
        end
    else
        lon = [0.0 90.0 180.0 270.0]
        lat = [0.0 0.0 0.0 0.0 90.0 -90.0]
        @inbounds for iel = 1:nelemθ*nelemϕ
            xg = zeros(nop+1,nop+1)
            yg = zeros(nop+1,nop+1)
            xgs = zeros(nop+1,nop+1)
            ygs = zeros(nop+1,nop+1)
            dxgdξ = zeros(nop+1,nop+1)
            dxgdη = zeros(nop+1,nop+1)
            dygdξ = zeros(nop+1,nop+1)
            dygdη = zeros(nop+1,nop+1)
            dxgsdξ = zeros(nop+1,nop+1)
            dxgsdη = zeros(nop+1,nop+1)
            dygsdξ = zeros(nop+1,nop+1)
            dygsdη = zeros(nop+1,nop+1)
            dRdξ = zeros(nop+1,nop+1)
            dRdη = zeros(nop+1,nop+1)
            R = zeros(nop+1,nop+1)
            Θ = zeros(nop+1,nop+1)
            Φ = zeros(nop+1,nop+1)
            irot = zeros(3,3)
            for j = 1:nop+1
                for i = 1:nop+1

                    ip = extra_mesh.extra_connijk[iel, i, j]
                    xij = extra_mesh.extra_coords_cart[1,ip]
                    yij = extra_mesh.extra_coords_cart[2,ip]
                    zij = extra_mesh.extra_coords_cart[3,ip]
                    θij = extra_mesh.extra_coords[1,ip]
                    ϕij = extra_mesh.extra_coords[2,ip]
                    rot = zeros(3,3)
                    if (iel < 5)
                        θ = lon[iel]
                        rot[1,1] = cos(θ)
                        rot[1,2] = sin(θ)
                        rot[2,1] = -sin(θ)
                        rot[2,2] = cos(θ)
                        rot[3,3] = 1.0
                    else
                        l = lat[iel]
                        rot[1,1] = cos(θ)
                        rot[1,3] = sin(θ)
                        rot[2,2] = 1.0
                        rot[3,1] = -sin(θ)
                        rot[3,3] = cos(θ)
                    end
                    irot = inv(rot)       
                    X = dot(rot[1,:],[xij, yij, zij])
                    Y = dot(rot[2,:],[xij, yij, zij])
                    Z = dot(rot[3,:],[xij, yij, zij])
                    
                    R[i,j] = sqrt(X^2 + Y^2 + Z^2)
                    Θ[i,j] = asin(Z/R[i,j])
                    Φ[i,j] = atan(Y,X+eps(Float64))

                    xg[i,j] = tan(Φ[i,j])
                    yg[i,j] = tan(Θ[i,j])/cos(Φ[i,j])
               
                    xgs[i,j] = atan(xg[i,j])
                    ygs[i,j] = atan(yg[i,j])
                    for l=1:nop+1
                        for k = 1:nop+1
                            a = dψ[i,k]*ψ[j,l]
                            b = ψ[i,k]*dψ[j,l]
                            dRdξ[k, l] += a * R[i,j]
                            dxgdξ[k, l] += a * xg[i,j] 
                            dygdξ[k, l] += a * yg[i,j]
                            dxgsdξ[k, l] += a * xgs[i,j]
                            dygsdξ[k, l] += a * ygs[i,j]

                            dRdη[k, l] += b * R[i,j]
                            dxgdη[k, l] += b * xg[i,j]
                            dygdη[k, l] += b * yg[i,j]
                            dxgsdη[k, l] += b * xgs[i,j]
                            dygsdη[k, l] += b * ygs[i,j]
                        end
                    end

                end
            end

            for j = 1:nop+1
                for i = 1:nop+1

                    dxdR = cos(Θ[i,j])*cos(Φ[i,j])
                    dydR = cos(Θ[i,j])*sin(Φ[i,j])
                    dzdR = sin(Φ[i,j])

                    dxdΘ = -R[i,j]*sin(Θ[i,j])*cos(Φ[i,j])
                    dydΘ = -R[i,j]*sin(Θ[i,j])*sin(Φ[i,j])
                    dzdΘ = R[i,j]*cos(Φ[i,j])

                    dxdΦ = -R[i,j]*cos(Θ[i,j])*sin(Φ[i,j])
                    dydΦ = R[i,j]*cos(Θ[i,j])*cos(Φ[i,j])
                    dzdΦ = 0.0

                    dxdΦΘ = dot(irot[1,:],[dxdΦ dydΦ dzdΦ])
                    dydΦΘ = dot(irot[2,:],[dxdΦ dydΦ dzdΦ])
                    dzdΦΘ = dot(irot[3,:],[dxdΦ dydΦ dzdΦ])

                    dxdΘΘ = dot(irot[1,:],[dxdΘ dydΘ dzdΘ])
                    dydΘΘ = dot(irot[2,:],[dxdΘ dydΘ dzdΘ])
                    dzdΘΘ = dot(irot[3,:],[dxdΘ dydΘ dzdΘ])

                    dxdR = dot(irot[1,:],[dxdR dydR dzdR])
                    dydR = dot(irot[2,:],[dxdR dydR dzdR])
                    dzdR = dot(irot[3,:],[dxdR dydR dzdR])

                    dxgdxgs = 1.0/(cos(xgs[i,j])^2)
                    dxgdygs = 0.0
                    dygdxgs = 0.0
                    dygdygs = 1.0/(cos(ygs[i,j])^2)
                    
                    tmpx = dxgdxgs * dxgsdξ[i,j] + dxgdygs*dygsdξ[i,j]
                    tmpy = dygdxgs * dxgsdξ[i,j] + dygdygs*dygsdξ[i,j]
                    dxgdξ[i,j] = tmpx
                    dygdξ[i,j] = tmpy
                    
                    tmpx = dxgdxgs * dxgsdη[i,j] + dxgdygs*dygsdη[i,j]
                    tmpy = dygdxgs * dxgsdη[i,j] + dygdygs*dygsdη[i,j]
                    dxgdη[i,j] = tmpx
                    dygdη[i,j] = tmpy


                    dΦΘdxg = 1.0/(1.0 + xg[i,j]^2)
                    dΦΘdyg = 0.0
                    dΘΘdxg = -yg[i,j]*sin(Φ[i,j])*dΦΘdxg/(1.0+(yg[i,j]*cos(Φ[i,j]))^2) 
                    dΘΘdyg = cos(Φ[i,j])/(1.0+(yg[i,j]*cos(Φ[i,j]))^2)

                    dΦΘdξ = dΦΘdxg*dxgdξ[i,j] + dΦΘdyg*dygdξ[i,j]
                    dΦΘdη = dΦΘdxg*dxgdη[i,j] + dΦΘdyg*dygdη[i,j]

                    dΘΘdξ = dΘΘdxg*dxgdξ[i,j] + dΘΘdyg*dygdξ[i,j]
                    dΘΘdη = dΘΘdxg*dxgdη[i,j] + dΘΘdyg*dygdη[i,j]

                    metrics.dxdξ[iel, i,j] = dxdR*dRdξ[i,j] + dxdΘΘ*dΘΘdξ + dxdΦΘ*dΦΘdξ
                    metrics.dxdη[iel, i,j] = dxdR*dRdη[i,j] + dxdΘΘ*dΘΘdη + dxdΦΘ*dΦΘdη

                    metrics.dydξ[iel, i,j] = dydR*dRdξ[i,j] + dydΘΘ*dΘΘdξ + dydΦΘ*dΦΘdξ
                    metrics.dydη[iel, i,j] = dydR*dRdη[i,j] + dydΘΘ*dΘΘdη + dydΦΘ*dΦΘdη
                    
                    metrics.dzdξ[iel, i,j] = dzdR*dRdξ[i,j] + dzdΘΘ*dΘΘdξ + dzdΦΘ*dΦΘdξ
                    metrics.dzdη[iel, i,j] = dzdR*dRdη[i,j] + dzdΘΘ*dΘΘdη + dzdΦΘ*dΦΘdη
                end
            end
            @inbounds for l = 1:nop+1
                for k = 1:nop+1

                    # Extract values from memory once per iteration
                    dxdξ_val = metrics.dxdξ[iel, k, l]
                    dydη_val = metrics.dydη[iel, k, l]
                    dydξ_val = metrics.dydξ[iel, k, l]
                    dxdη_val = metrics.dxdη[iel, k, l]
                    dzdξ_val = metrics.dzdξ[iel, k, l]
                    dzdη_val = metrics.dzdη[iel, k, l]

                    ip = extra_mesh.extra_connijk[iel, k, l]
                    # Compute Je once and reuse its value
                    col1 = [dxdξ_val, dydξ_val, dzdξ_val]
                    col2 = [dxdη_val, dydη_val, dzdη_val]
                    metrics.Je[iel, k, l] = norm(cross(col1, col2)) #dxdξ_val * dydη_val - dydξ_val * dxdη_val
                    #metrics.Je[iel, k, l] 
                    # Use the precomputed Je value for the other calculations
                    Jinv = 1.0/metrics.Je[iel, k, l]

                    metrics.dξdx[iel, k, l] =  (dydη_val - dzdη_val) * Jinv
                    metrics.dξdy[iel, k, l] = (dzdη_val - dxdη_val) * Jinv
                    metrics.dξdz[iel, k, l] = (dxdη_val - dydη_val) * Jinv
                    metrics.dηdx[iel, k, l] = (dzdξ_val - dydξ_val) * Jinv
                    metrics.dηdy[iel, k, l] = (dxdξ_val - dzdξ_val) * Jinv
                    metrics.dηdz[iel, k ,l] = (dydξ_val - dxdξ_val) * Jinv
                end
            end      
            #=for j = 1:nop+1
                for i = 1:nop+1

                    ip = extra_mesh.extra_connijk[iel, i, j]
                    xij = extra_mesh.extra_coords_cart[1,ip]
                    yij = extra_mesh.extra_coords_cart[2,ip]
                    zij = extra_mesh.extra_coords_cart[3,ip]
                    for l=1:nop+1
                        for k=1:nop+1

                            a = dψ[i,k]*ψ[j,l]
                            b = ψ[i,k]*dψ[j,l]
                            metrics.dxdξ[iel, k, l] += a * xij
                            metrics.dxdη[iel, k, l] += b * xij
                            metrics.dydξ[iel, k, l] += a * yij
                            metrics.dydη[iel, k, l] += b * yij

                            metrics.dzdξ[iel, k, l] += a * zij
                            metrics.dzdη[iel, k, l] += b * zij
                            #@printf(" i,j=%d, %d. x,y=%f,%f \n",i,j,xij, yij)
                        end
                    end
                end
            end
            @inbounds for l = 1:nop+1
                for k = 1:nop+1

                    # Extract values from memory once per iteration
                    dxdξ_val = metrics.dxdξ[iel, k, l]
                    dydη_val = metrics.dydη[iel, k, l]
                    dydξ_val = metrics.dydξ[iel, k, l]
                    dxdη_val = metrics.dxdη[iel, k, l]
                    dzdξ_val = metrics.dzdξ[iel, k, l]
                    dzdη_val = metrics.dzdη[iel, k, l]

                    ip = extra_mesh.extra_connijk[iel, k, l]
                    # Compute Je once and reuse its value
                    col1 = [dxdξ_val, dydξ_val, dzdξ_val]
                    col2 = [dxdη_val, dydη_val, dzdη_val]
                    metrics.Je[iel, k, l] = norm(cross(col1, col2)) #dxdξ_val * dydη_val - dydξ_val * dxdη_val
                    #metrics.Je[iel, k, l] 
                    # Use the precomputed Je value for the other calculations
                    Jinv = 1.0/metrics.Je[iel, k, l]

                    metrics.dξdx[iel, k, l] =  (dydη_val - dzdη_val) * Jinv
                    metrics.dξdy[iel, k, l] = (dzdη_val - dxdη_val) * Jinv
                    metrics.dξdz[iel, k, l] = (dxdη_val - dydη_val) * Jinv
                    metrics.dηdx[iel, k, l] = (dzdξ_val - dydξ_val) * Jinv
                    metrics.dηdy[iel, k, l] = (dxdξ_val - dzdξ_val) * Jinv
                    metrics.dηdz[iel, k ,l] = (dydξ_val - dxdξ_val) * Jinv
                end
            end=#

        end
    end

   extra_mesh.extra_metrics = metrics
    
    if !(inputs[:lcubed_sphere_angular_mesh])
        for rep = 1:2
            for iper=1:extra_mesh.extra_npoin
                θ = extra_mesh.extra_coords[1,iper]
                ϕ = extra_mesh.extra_coords[2,iper]
                if (abs(ϕ/π - 2.0) <= eps(Float64))
                    #found a periodic point
                    iper1 = 1
                    found = false
                    while (iper1 <= extra_mesh.extra_npoin && found == false)
                        θ1 = extra_mesh.extra_coords[1,iper1]
                        ϕ1 = extra_mesh.extra_coords[2,iper1]
                        if (ϕ1 <= eps(Float64) && abs(θ-θ1) <= eps(Float64))
                            found = true
                        end
                        iper1 += 1
                    end
                    if (found)
                        ip_old = iper
                        ip_new = iper1-1
                        for e=1:extra_mesh.extra_nelem
                            for i=1:extra_mesh.extra_nop[e]+1
                                for j=1:extra_mesh.extra_nop[e]+1
                                    ip = extra_mesh.extra_connijk[e,i,j]
                                    if (ip == ip_old)
                                        extra_mesh.extra_connijk[e,i,j] = ip_new
                                        extra_mesh.extra_coords[1,ip] = extra_mesh.extra_coords[1,ip_new]
                                        extra_mesh.extra_coords[2,ip] = extra_mesh.extra_coords[2,ip_new]
                                    end
                                end
                            end
                        end
                        for e=1:extra_mesh.extra_nelem
                            for i=1:extra_mesh.extra_nop[e]+1
                                for j=1:extra_mesh.extra_nop[e]+1
                                    ip = extra_mesh.extra_connijk[e,i,j]
                                    if (ip >= ip_old)
                                        extra_mesh.extra_connijk[e,i,j] -= 1
                                    end
                                end
                            end
                        end
                        for i = ip_old+1: extra_mesh.extra_npoin
                            extra_mesh.extra_coords[1,i-1] = extra_mesh.extra_coords[1,i]
                            extra_mesh.extra_coords[2,i-1] = extra_mesh.extra_coords[2,i]
                        end
                        extra_mesh.extra_npoin -= 1
                    end
                end
            end
        end
    end
   
   basis = build_Interpolation_basis!(LagrangeBasis(), lgl.ξ, lgl.ξ, TFloat, inputs[:backend])
   extra_mesh.ψ = basis.ψ
   extra_mesh.dψ = basis.dψ
   #=Me = KernelAbstractions.zeros(backend, TFloat, (nop+1)^2, (nop+1)^2, Int64(nelemθ*nelemϕ))
   build_mass_matrix!(Me, NSD_2D(), Inexact(), basis.ψ, lgl.ω, nelemθ*nelemϕ, metrics.Je, Δϕe, nop, nop, TFloat)
   M    = KernelAbstractions.zeros(backend, TFloat, Int64(npoin))
   Minv = KernelAbstractions.zeros(backend, TFloat, Int64(npoin))
   DSS_mass!(M, NSD_2D(), Inexact(), Me, extra_mesh.extra_connijk, nelemθ*nelemϕ, npoin, nop, TFloat; llump=inputs[:llump])
   Minv = TFloat(1.0)./M
   extra_mesh.Minv = Minv=#
   return extra_mesh
end

# Cache the expensive result of mod_mesh_read_gmsh! (GmshDiscreteModel,
# add_high_order_nodes_*, connectivity loops, ip2gip).  Only pure-array /
# scalar fields are saved.  Skipped fields:
#   :parts                  — PartitionedArrays.MPIArray, rebuilt via distribute()
#   :cell_node_ids et al.   — Gridap.Arrays.Table, only used during mesh build
#   :non_conforming_facets* — Vector{Vector} initialised with undef elements
#   :SD                     — AbstractSpaceDimensions singleton, saved as int
# Not used for AMR runs (adapt_flags ≠ nothing) because the mesh changes.
# Path / fingerprint / staleness helpers live in coupling/couplingStructs.jl.
const _MESH_CACHE_SKIP_FIELDS = Set{Symbol}([
    :parts,
    :cell_node_ids, :cell_node_ids_ho,
    :cell_edge_ids, :cell_face_ids,
    :face_edge_ids, :facet_cell_ids,
    :non_conforming_facets,
    :non_conforming_facets_parents_ghost,
    :non_conforming_facets_children_ghost,
    :SD,
])

const _MESH_CACHE_OPTSTRING_FIELDS = Set{Symbol}([
    :edge_type, :face_type, :bdy_edge_type, :bdy_face_type,
])
const _MESH_CACHE_NOTHING_SENTINEL = "__nothing__"

_encode_optstrings(v) = String[isnothing(x) ? _MESH_CACHE_NOTHING_SENTINEL : x for x in v]
_decode_optstrings(v) = Array{Union{Nothing,String}}(
    [x == _MESH_CACHE_NOTHING_SENTINEL ? nothing : x for x in v])

function _try_load_mesh_cache!(mesh, path::String, @nospecialize(distribute), nparts::Int;
                                gmsh_path::String="", inputs=nothing)
    rank = MPI.Comm_rank(get_mpi_comm())
    # An adaptive run does not execute on the mesh this cache describes.
    _adaptive_mesh_run(inputs) && return false
    # Pre-load validity check: reads only the fingerprint Dict, so
    # it survives custom-struct shape changes that would crash
    # JLD2.load(). Deletes the file on mismatch so the next save
    # writes a clean replacement.
    if inputs !== nothing
        valid, _ = _check_cache_validity(path, inputs, nparts; gmsh_path=gmsh_path)
        valid || return false
    else
        isfile(path) || return false
        if !isempty(gmsh_path) && _cache_is_stale(path, gmsh_path)
            rank == 0 && println(" # Mesh cache $path is older than $gmsh_path — discarding stale cache")
            return false
        end
    end
    try
        # Use pre-fetched data when available (populated by je_prefetch_caches!
        # before with_mpi to keep JLD2 JIT + disk I/O off the Alya-blocking path).
        # Only when it was prefetched for THIS case: the Ref outlives a single
        # run_case, so a second case in the same session must not inherit it.
        raw = (JEXPRESSO_PREFETCHED_MESH_CACHE[] !== nothing && _prefetch_usable(inputs)) ?
              JEXPRESSO_PREFETCHED_MESH_CACHE[] : JLD2.load(path)
        haskey(raw, "mesh_fields") || begin
            rank == 0 && println(" # Mesh cache $path has old format — discarding and rebuilding")
            return false
        end
        # Fingerprint check.  Required so that switching cases that happen to
        # share a gmsh basename, or changing any preprocessing-relevant input
        # without changing the cache filename, invalidates the cache.
        if inputs !== nothing && haskey(raw, "fingerprint")
            saved_fp = raw["fingerprint"]
            if !(saved_fp isa Dict) || !_cache_fingerprint_matches(saved_fp, inputs, nparts)
                rank == 0 && println(" # Mesh cache $path fingerprint mismatch — discarding and rebuilding")
                return false
            end
        elseif inputs !== nothing
            rank == 0 && println(" # Mesh cache $path has no fingerprint — discarding and rebuilding")
            return false
        end
        flds = raw["mesh_fields"]
        # Completeness gate. The copy loop below skips fields the cache does
        # not carry, which silently leaves them at their St_mesh constructor
        # defaults — a 1×2 `coords` on a mesh with npoin nodes, say. That is
        # not a cache miss, it is a corrupt mesh, and it surfaces far away
        # from here (a DimensionMismatch deep inside params_setup). A cache
        # written before a field was added to St_mesh must be rebuilt, not
        # partially applied.
        missing_fields = [string(f) for f in fieldnames(typeof(mesh))
                          if !(f ∈ _MESH_CACHE_SKIP_FIELDS) && !haskey(flds, string(f))]
        if !isempty(missing_fields)
            rank == 0 && println(" # Mesh cache $path predates St_mesh fields ",
                                 join(missing_fields, ", "), " — discarding and rebuilding")
            try; isfile(path) && rm(path; force=true); catch _; end
            return false
        end
        for f in fieldnames(typeof(mesh))
            f ∈ _MESH_CACHE_SKIP_FIELDS && continue
            haskey(flds, string(f)) || continue
            v = flds[string(f)]
            if f ∈ _MESH_CACHE_OPTSTRING_FIELDS
                setfield!(mesh, f, _decode_optstrings(v))
            else
                setfield!(mesh, f, v)
            end
        end
        if haskey(flds, "__SD_nsd__")
            nsd_val = flds["__SD_nsd__"]
            mesh.SD = nsd_val == 3 ? NSD_3D() : nsd_val == 2 ? NSD_2D() : NSD_1D()
        end
        mesh.parts = distribute(LinearIndices((nparts,)))
        rank == 0 && println(" # Loaded mesh topology from cache: $path")
        return true
    catch e
        rank == 0 && @warn "Ignoring mesh cache $path" exception=(e, catch_backtrace())
        # Auto-delete the unreadable file so the next save writes a
        # clean replacement. Common after struct-shape changes that
        # JLD2 cannot reconstruct (e.g. AssemblerCache gaining MPI
        # fields). Per-rank file in parallel runs, so no race - each
        # rank owns and deletes its own slice.
        try
            isfile(path) && rm(path; force=true)
        catch _
            # best-effort: a stale file is only a noise problem, not a
            # correctness one
        end
        return false
    end
end

function _save_mesh_cache(path::String, mesh; inputs=nothing, nparts::Int=1)
    isempty(path) && return
    rank = MPI.Comm_rank(get_mpi_comm())
    try
        _ensure_cache_dir(path)
        flds = Dict{String,Any}()
        for f in fieldnames(typeof(mesh))
            f ∈ _MESH_CACHE_SKIP_FIELDS && continue
            v = getfield(mesh, f)
            flds[string(f)] = f ∈ _MESH_CACHE_OPTSTRING_FIELDS ? _encode_optstrings(v) : v
        end
        flds["__SD_nsd__"] = mesh.nsd
        fp = inputs === nothing ? Dict{String,Any}() : _cache_fingerprint(inputs, nparts)
        # IOStream, not the default MmapIO -- see the note in
        # sem_setup.jl's _save_sem_cache. A write into an mmap'd page that
        # the filesystem cannot back is SIGBUS, which no try/catch can see.
        JLD2.jldsave(path, IOStream; mesh_fields = flds, fingerprint = fp)
        rank == 0 && println(" # Saved mesh topology cache: $path")
    catch e
        rank == 0 && @warn "Failed to save mesh cache $path" exception=(e, catch_backtrace())
    end
end
# ──────────────────────────────────────────────────────────────────────────────


const get_d_to_face_to_parent_face = Gridap.Adaptivity.get_d_to_face_to_parent_face
# PERF: dropped `const Finalize = GridapP4est.Finalize` — never
# referenced anywhere in src/, and `const pXest_copy = ...` is now
# resolved at call time via `GridapP4est.pXest_copy(...)` so that the
# top-level `using GridapP4est` can be deferred to AMR runs (see
# Jexpresso._ensure_amr_loaded!()).
const get_glue_components = GridapDistributed.get_glue_components


# GridapP4est/p4est is not manifold-aware: the OctreeDistributedDiscreteModel
# constructor `@check`s that the coarse model's point/embedding dimension `Dp`
# equals its cell dimension `Dc` (OctreeDistributedDiscreteModels.jl:325).
# GridapGmsh, however, reports `Dp=3` for ANY .msh whose nodes carry a non-zero
# z-coordinate — see GmshDiscreteModel's `_setup_point_dim`, which returns 3 as
# soon as one node has `z !≈ 0`, with no keyword to override it. A logically-2D
# mesh with a stray non-zero z therefore loads fine for non-AMR cases (plain
# GridapDistributed assembles happily on a `Dc=2, Dp=3` embedded model) but
# aborts every AMR run with `AssertionError: A check failed`.
#
# Project the coarse model down to `Dp=Dc` by dropping the trailing coordinate
# component(s). Face/boundary numbering in Gridap is derived from cell
# connectivity, not coordinates, so the rebuilt topology reproduces the exact
# same face ordering and the original FaceLabeling (boundary tags) stays valid.
# No-op when `Dp == Dc`, so 3D meshes and already-flat 2D meshes pass through
# untouched.
# True when the node cloud is NOT coplanar, i.e. the grid is genuinely a curved
# surface rather than a flat patch with a constant (or stray) z. Uses the
# smallest eigenvalue of the node-coordinate covariance: for a plane it is zero
# up to round-off, for a shell it is O(extent²). Deciding this from the geometry
# keeps `_flatten_model_to_cell_dim` free to squash the logically-2D meshes it
# was written for, while a cubed sphere is recognised without a case input.
function _is_curved_surface(node_coords; rtol = 1.0e-6)
    n = length(node_coords)
    n < 4 && return false
    cx = sum(p[1] for p in node_coords)/n
    cy = sum(p[2] for p in node_coords)/n
    cz = sum(p[3] for p in node_coords)/n
    C  = zeros(Float64, 3, 3)
    for p in node_coords
        d = (p[1] - cx, p[2] - cy, p[3] - cz)
        for i = 1:3, j = 1:3
            C[i,j] += d[i]*d[j]
        end
    end
    C ./= n
    λ = eigvals(Symmetric(C))          # ascending, all ≥ 0
    return λ[1] > rtol*λ[3]
end

#---------------------------------------------------------------------------------
# Snap every node of a spherical shell radially onto the sphere and fill
# (lon, lat).
#
# The high-order LGL nodes are interpolated on the straight-sided element, so
# they land on the chord — inside the sphere by O(h²). Pushing them back out
# along the radius is all that is needed to make them conform to the shell: the
# gnomonic/great-circle structure of the panels is already carried by the linear
# vertices that gmsh placed on the sphere.
#
# The radius is taken from `:sphere_radius` when the case sets it (so a unit
# sphere .msh can be blown up to the Earth) and otherwise measured from the
# linear vertices, which is what the grid file itself says. A shell whose
# vertices are not all at one radius is not a sphere, and is left alone rather
# than silently deformed.
#---------------------------------------------------------------------------------
# NOTE this is the one place in the shell path that still writes mesh.x/y/z
# rather than mesh.coords. It is deliberate: it runs inside the x/y/z
# construction chain of mod_mesh_read_gmsh! (right after the high-order nodes
# are copied back into x/y/z) and mesh.coords is not allocated until the end of
# that function, where it is filled FROM x/y/z. The projection therefore
# propagates into coords automatically. Everything downstream of the grid —
# sphere_metrics.jl, sphere_rhs.jl, the VTK writer — reads mesh.coords.
function project_nodes_to_shell!(mesh::St_mesh, inputs::Dict{Symbol,Any})

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    rmin, rmax = Inf, 0.0
    for ip = 1:mesh.npoin_linear
        r = sqrt(mesh.x[ip]^2 + mesh.y[ip]^2 + mesh.z[ip]^2)
        rmin = min(rmin, r); rmax = max(rmax, r)
    end
    rmin = MPI.Allreduce(rmin, MPI.MIN, comm)
    rmax = MPI.Allreduce(rmax, MPI.MAX, comm)

    if rmin <= 0.0 || (rmax - rmin) > 1.0e-6*rmax
        # Not a sphere: an embedded surface of some other shape. Keep the
        # interpolated coordinates and skip both the snap and (lon, lat).
        println_rank(string(" #   embedded surface is not a sphere (r ∈ [", rmin, ", ", rmax,
                            "]) — high-order nodes left on the element chords");
                     msg_rank = rank, suppress = mesh.msg_suppress)
        return nothing
    end

    R = get(inputs, :sphere_radius, nothing)
    mesh.radius = (R === nothing) ? 0.5*(rmin + rmax) : TFloat(R)

    lproject = get(inputs, :lproject_to_sphere, true)

    mesh.lon = KernelAbstractions.zeros(CPU(), TFloat, Int64(mesh.npoin))
    mesh.lat = KernelAbstractions.zeros(CPU(), TFloat, Int64(mesh.npoin))

    dmax = 0.0
    for ip = 1:mesh.npoin
        r = sqrt(mesh.x[ip]^2 + mesh.y[ip]^2 + mesh.z[ip]^2)
        r > 0.0 || continue
        if lproject
            s = mesh.radius/r
            dmax = max(dmax, abs(r - mesh.radius))
            mesh.x[ip] *= s; mesh.y[ip] *= s; mesh.z[ip] *= s
        end
        mesh.lon[ip] = atan(mesh.y[ip], mesh.x[ip])
        mesh.lat[ip] = asin(clamp(mesh.z[ip]/mesh.radius, -1.0, 1.0))
    end

    if lproject
        println_rank(string(" #   spherical shell R = ", mesh.radius,
                            " ; largest radial correction applied to a node = ",
                            MPI.Allreduce(dmax, MPI.MAX, comm));
                     msg_rank = rank, suppress = mesh.msg_suppress)
    end

    return nothing
end


#---------------------------------------------------------------------------------
# remap_cubed_sphere_nodes!(mesh, inputs)
#
# The entry point, called from mod_mesh_read_gmsh! immediately after
# project_nodes_to_shell! has put every node on the sphere and filled
# (lon, lat). Rewrites mesh.x/y/z in place and refreshes (lon, lat).
#
# ONE case input drives it:
#
#   :cubed_sphere_map   the map to move the nodes ONTO. :none (default) leaves
#                       the grid exactly as read. The map they come FROM is
#                       always the gnomonic one — see remap_direction in
#                       cubed_sphere_maps.jl for why that is fixed and not a
#                       second input.
#
# NOTE :cubed_sphere_map is in _CACHE_FINGERPRINT_KEYS (couplingStructs.jl).
# It has to be: a cache hit returns from mod_mesh_read_gmsh! BEFORE this
# function is reached, so without it in the fingerprint, changing the map and
# re-running the same case would silently reuse the previous run's node
# positions.
#
# Like project_nodes_to_shell! this writes mesh.x/y/z rather than mesh.coords:
# it runs inside the x/y/z construction chain, before mesh.coords is filled from
# them at the end of mod_mesh_read_gmsh!.
#---------------------------------------------------------------------------------
function remap_cubed_sphere_nodes!(mesh::St_mesh, inputs::Dict{Symbol,Any})

    to = get(inputs, :cubed_sphere_map, :none)
    (to === :none || to === nothing) && return nothing

    to in CUBED_SPHERE_MAPS ||
        error(" # ERROR mesh.jl: :cubed_sphere_map => ", to,
              " is not one of ", CUBED_SPHERE_MAPS, ".")

    comm   = get_mpi_comm()
    rank   = MPI.Comm_rank(comm)
    nparts = MPI.Comm_size(comm)

    # radius is only set (and lon/lat only allocated) when
    # project_nodes_to_shell! decided the grid really is a sphere.
    if mesh.radius <= 0.0
        println_rank(string(" #   :cubed_sphere_map => ", to,
                            " ignored: the grid is not a sphere.");
                     msg_rank = rank, suppress = mesh.msg_suppress)
        return nothing
    end

    # The remap re-places every node BY DIRECTION, which necessarily puts it on
    # the exact sphere. That is the opposite of what :lproject_to_sphere =>
    # false asks for, so refuse rather than silently overriding it.
    if get(inputs, :lproject_to_sphere, true) != true
        error(" # ERROR mesh.jl: :cubed_sphere_map => " * string(to) *
              " needs the nodes ON the sphere, but :lproject_to_sphere => false " *
              "asks for them to be left on the element chords. Set one or the other.")
    end

    R = mesh.radius

    #
    # THE CONFORMAL MAP IS SINGULAR AT THE EIGHT CUBE CORNERS, and a grid with a
    # node sitting on one cannot use it. There is no regularisation of it that a
    # nodal scheme can use either — see "THE 120° CORNER" in cubed_sphere_maps.jl
    # for the argument and the measurements. In short:
    #
    #   * three panels meet at a cube corner, so each opens 360°/3 = 120°. Any
    #     map that is differentiable there with a non-singular differential A
    #     sends the two grid lines to the two cube-edge arcs, so ∠(Ae₁, Ae₂) =
    #     120°: a 90° corner is possible ONLY with det A = 0. RPM96 preserves the
    #     90°, and pays with a Jacobian that vanishes like d^(1/3) (measured
    #     |r_u|/|r_u|centre = 0.444, 0.206, 0.0957, 0.0444 at d = 1e-1 … 1e-4);
    #
    #   * cubed_sphere.geo puts a mesh vertex exactly on each of the eight
    #     corners. What that costs, measured on the shipped 10-per-panel grid
    #     remapped to the pure map: the surface Jacobian at a corner node comes
    #     out POSITIVE but collapsing — 1/27, 1/51, 1/93 of the grid median at
    #     nop = 3, 5, 8, falling as the nearest LGL node closes on the corner —
    #     so build_sphere_metrics does not necessarily reject the element, it
    #     just builds wrong metrics, and check_sphere_metrics fails: M6 = 0.10,
    #     0.14, 0.17 (:radial) and 1.5, 1.8, 1.7 (:cross_product) at those same
    #     orders, against a 5e-2 tolerance the equiangular grid meets with four
    #     orders to spare. Either way the run is worthless; catch it here, where
    #     the cause can be named;
    #
    #   * the corner-STRETCHED variant this file used to offer as :conformal did
    #     make that Jacobian finite, and it still failed check_sphere_metrics by
    #     O(1) (M6 = 0.41) at every nop from 3 to 7 and at every grid spacing
    #     from n = 5 to 40, because forcing 90° with a non-zero Jacobian turns
    #     the corner into a cone point and, being separable, blows |r_u| up along
    #     the whole cube edge as (1-u)^(-1/4). It has been removed.
    #
    # This is why conformal cubed spheres are used by cell-centred finite-volume
    # codes (Rančić's own model, CCAM) and not by nodal spectral elements: the
    # singular point is a cell corner nobody evaluates at, rather than a solution
    # node.
    #
    if to in CUBED_SPHERE_CORNER_SINGULAR_MAPS
        ncorner = 0
        for ip = 1:mesh.npoin
            ax = abs(mesh.x[ip]); ay = abs(mesh.y[ip]); az = abs(mesh.z[ip])
            hi = max(ax, ay, az); lo = min(ax, ay, az)
            (hi > 0.1*R && (hi - lo) < 1.0e-6*R) && (ncorner += 1)
        end
        ncorner = MPI.Allreduce(ncorner, MPI.SUM, comm)
        if ncorner > 0
            error(" # ERROR mesh.jl: :cubed_sphere_map => " * string(to) * " cannot be used with " *
                  "this grid.\n" *
                  " #   It has " * string(ncorner) * " node(s) sitting exactly on a cube corner, " *
                  "and the conformal\n" *
                  " #   map of Rančić, Purser & Mesinger (1996) is SINGULAR there: its local " *
                  "scale\n" *
                  " #   goes as d^(1/3), so the surface Jacobian collapses at such a node — 1/27 " *
                  "to\n" *
                  " #   1/93 of the grid median at nop = 3 to 8, and smaller the finer the grid.\n" *
                  " #   The metrics that come out fail check_sphere_metrics by O(1) (M6 = 0.1 to\n" *
                  " #   1.8 against a 5e-2 tolerance), and a node landing on the singular point\n" *
                  " #   exactly makes build_sphere_metrics reject the element outright.\n" *
                  " #   That is a property of the map, not a bug — three panels meet at a cube\n" *
                  " #   corner and each must open 120°, and a map that keeps the square's 90°\n" *
                  " #   there can only do it by collapsing its derivative. Equally, a map that\n" *
                  " #   keeps a non-zero Jacobian there MUST deviate 30° from orthogonal: there\n" *
                  " #   is no third option, and the corner-stretched :conformal that used to be\n" *
                  " #   offered here failed the shell metric checks by O(1) at every order and\n" *
                  " #   every grid spacing (see THE 120° CORNER in cubed_sphere_maps.jl).\n" *
                  " #   Use :equiangular, which attains that 30° minimum and is smooth, or run\n" *
                  " #   the conformal map in a cell-centred code that never evaluates at a\n" *
                  " #   corner.")
        end
    end


    #
    # MEASURE the map the grid already carries; do not assume it.
    #
    # This used to assume :gnomonic, "because that is what cubed_sphere.geo
    # emits". It is not: gmsh spaces `Transfinite Line` points at equal ANGLE
    # along a `Circle` arc, so the .geo produces the EQUIANGULAR grid — verified
    # against tools/generate_cubed_sphere.jl, which reproduces the shipped
    # cubed_sphere.msh to 2.2e-16 of R and differs from gnomonic by 535 km.
    # Assuming gnomonic made `:cubed_sphere_map => :equiangular` apply the warp
    # to an already-warped grid and cut the minimum element edge from 710 km to
    # 562 km — a 21% loss of time step, silently.
    #
    # Only the LINEAR vertices lie on the panel lattice, so the fit uses those.
    # It separates the candidates by ~14 orders of magnitude (2e-16 against
    # 1e-1), so this is a measurement, not a guess.
    #
    # In parallel each rank holds only its share of the linear vertices, and the
    # lattice size n comes from the GLOBAL count V = 6n²+2 — so count the
    # vertices this rank OWNS (a vertex mirrored on two ranks must be counted
    # once) and sum. The per-candidate residuals are local maxima over the
    # vertices at hand and are reduced below, so every rank picks the same map.
    nlin = Int(mesh.npoin_linear)
    nvert = nlin
    if nparts > 1
        nown = 0
        for ip = 1:nlin
            mesh.gip2owner[ip] == rank && (nown += 1)
        end
        nvert = MPI.Allreduce(nown, MPI.SUM, comm)
    end
    from, resid = detect_cubed_sphere_map(@view(mesh.x[1:nlin]),
                                          @view(mesh.y[1:nlin]),
                                          @view(mesh.z[1:nlin]); nvert = nvert)
    if nparts > 1
        for k in keys(resid)
            resid[k] = MPI.Allreduce(resid[k], MPI.MAX, comm)
        end
        from = argmin(resid)
    end
    if from === :unknown
        error(" # ERROR mesh.jl: :cubed_sphere_map => " * string(to) *
              " needs a structured cubed sphere, but this grid has " * string(nlin) *
              " linear vertices,\n #   which is not 6n²+2 for any n. Remove the switch, " *
              "or build the grid with tools/generate_cubed_sphere.jl.")
    end
    println_rank(string(" #   cubed-sphere grid detected as :", from,
                        " (lattice residual ", @sprintf("%.1e", resid[from]), ")");
                 msg_rank = rank, suppress = mesh.msg_suppress)

    if to === from || (to in (:gnomonic, :equidistant) && from in (:gnomonic, :equidistant))
        println_rank(string(" #   :cubed_sphere_map => ", to,
                            " is the map the grid already carries — left as read.");
                     msg_rank = rank, suppress = mesh.msg_suppress)
        return nothing
    end


    dmax = 0.0
    for ip = 1:mesh.npoin
        x, y, z = mesh.x[ip], mesh.y[ip], mesh.z[ip]
        nx, ny, nz = remap_direction(x, y, z, from, to)
        X, Y, Z = R*nx, R*ny, R*nz
        dmax = max(dmax, sqrt((X-x)^2 + (Y-y)^2 + (Z-z)^2))
        mesh.x[ip], mesh.y[ip], mesh.z[ip] = X, Y, Z
        mesh.lon[ip] = atan(Y, X)
        mesh.lat[ip] = asin(clamp(Z/R, -1.0, 1.0))
    end

    println_rank(string(" #   cubed-sphere remap: ", from, " → ", to,
                        " ; largest node displacement = ",
                        MPI.Allreduce(dmax, MPI.MAX, comm), " m");
                 msg_rank = rank, suppress = mesh.msg_suppress)

    return nothing
end


function _flatten_model_to_cell_dim(model::Gridap.Geometry.DiscreteModel{Dc,Dp}) where {Dc,Dp}
    Dc == Dp && return model
    # Squashing a curved surface would silently collapse it (a sphere onto its
    # equatorial disc). Say so instead: AMR on a manifold is not supported.
    if Dc == 2 && Dp == 3 && _is_curved_surface(get_node_coordinates(get_grid(model)))
        error(" # ERROR mesh.jl: this grid is a curved 2D surface embedded in 3D, and AMR " *
              "(:linitial_refine / :ladapt) would flatten it onto a plane. Run it without AMR.")
    end
    grid        = get_grid(model)
    coords_flat = [Gridap.Point(ntuple(i -> p[i], Dc)...) for p in get_node_coordinates(grid)]
    grid_flat   = Gridap.Geometry.UnstructuredGrid(coords_flat,
                                                   get_cell_node_ids(grid),
                                                   Gridap.Geometry.get_reffes(grid),
                                                   Gridap.Geometry.get_cell_type(grid),
                                                   Gridap.Geometry.OrientationStyle(grid))
    topo_flat   = Gridap.Geometry.UnstructuredGridTopology(grid_flat)
    return Gridap.Geometry.UnstructuredDiscreteModel(grid_flat, topo_flat, get_face_labeling(model))
end


# Partition cells into nparts by x-y centroid bins, ignoring z.
# Returns a 1-indexed cell_to_part vector of length num_cells(model).
function _compute_xy_partition(model, nparts)
    Ω  = Triangulation(model)
    coords = get_cell_coordinates(Ω)
    cx = [sum(p[1] for p in c) / length(c) for c in coords]
    cy = [sum(p[2] for p in c) / length(c) for c in coords]

    lx = maximum(cx) - minimum(cx) + 1e-10
    ly = maximum(cy) - minimum(cy) + 1e-10

    # Find (nx, ny) with nx*ny == nparts, aspect-ratio aware
    divisors   = [d for d in 1:nparts if nparts % d == 0]
    target_nx  = sqrt(nparts * lx / ly)
    nx = divisors[argmin(abs.(divisors .- target_nx))]
    ny = nparts ÷ nx

    x_min, y_min = minimum(cx), minimum(cy)
    xi = clamp.(floor.(Int, (cx .- x_min) ./ lx .* nx), 0, nx - 1)
    yi = clamp.(floor.(Int, (cy .- y_min) ./ ly .* ny), 0, ny - 1)

    cell_to_part = xi .* ny .+ yi .+ 1   # 1-indexed, range 1:nparts

    # ── Report what this partition actually is, and refuse to continue ─────
    # if it is unusable.
    #
    # A part that receives no cells is FATAL, but it used to fail far from the
    # cause: the rank with no elements eventually called maximum() on an empty
    # array and died with
    #
    #   ArgumentError: reducing over an empty collection is not allowed
    #
    # which says nothing about ranks, meshes or partitions. The only other
    # clue was a bare "Min elements: 0" in the load-balance block, with no
    # record of the rank grid chosen or the mesh's actual column counts --
    # not enough to tell "too many ranks for this mesh" apart from "this is
    # not the mesh I meant to run", which have completely different fixes.
    #
    # So measure it here, where both the rank grid and the mesh are in hand,
    # and stop. Every rank computes the same cell_to_part from the same
    # broadcast model, so every rank reaches the same verdict and throws
    # together -- no rank is left waiting in a collective for one that died.
    #
    # NOTE lx/ly below is the span of cell CENTROIDS, not the domain extent:
    # for an 8 x 2 mesh in a 6400 x 1600 box it is (7/8*6400)/(1/2*1600) = 7,
    # not 4. That ratio is what picks nx, so a mesh only a little anisotropic
    # in element count can get a very lopsided rank grid.
    # Count DISTINCT centroid positions without materialising an intermediate
    # array. `unique(round.(cx, digits=6))` allocated a full copy of cx -- on
    # the 128x128x120 mesh that is 1.97M Float64 (16 MB) per axis, per rank,
    # at the exact point where the run is already holding the broadcast serial
    # model and is closest to the memory ceiling. The generator form keeps only
    # the distinct values, which for a structured mesh is a few hundred.
    # Measured on a 1.97M-cell mesh: unique(round.(v,digits=6)) 15.0 MiB,
    # Set(generator) 36.0 MiB (untyped Set boxes every value), this loop
    # 3.3 KiB. The Set only ever holds the distinct positions -- a few hundred
    # for a structured mesh -- so nothing scales with cell count.
    function _ndistinct(v)
        s = Set{Float64}()
        for x in v
            push!(s, round(x, digits=6))
        end
        return length(s)
    end
    counts  = zeros(Int, nparts)
    for p in cell_to_part
        counts[p] += 1
    end
    nempty = count(iszero, counts)

    let comm = get_mpi_comm()
        if MPI.Comm_rank(comm) == 0
            println(" # xy-partition: ", nparts, " ranks over ",
                    _ndistinct(cx), " x ", _ndistinct(cy),
                    " element columns  ->  rank grid ", nx, " x ", ny)
            println(" #   centroid span lx/ly = ", round(lx / ly, digits=4),
                    "   cells/rank min/max = ", minimum(counts), "/", maximum(counts))
            flush(stdout)
        end
    end

    # Escape hatch. This guard was added without the means to test it against a
    # real MPI run, and it turns what used to be a late crash into an early
    # hard stop. If it ever fires on a configuration that genuinely works,
    # JEXPRESSO_ALLOW_EMPTY_RANKS=1 downgrades it to a warning rather than
    # leaving you unable to launch at all.
    _allow_empty = lowercase(strip(get(ENV, "JEXPRESSO_ALLOW_EMPTY_RANKS", ""))) in
                   ("1", "true", "yes", "on")
    if nempty > 0 && _allow_empty
        MPI.Comm_rank(get_mpi_comm()) == 0 && @warn string(
            "xy-partition left ", nempty, " of ", nparts, " ranks with no elements; ",
            "continuing because JEXPRESSO_ALLOW_EMPTY_RANKS is set. Expect a failure ",
            "later in the setup (\"reducing over an empty collection\").")
    elseif nempty > 0
        ncols_x = _ndistinct(cx)
        ncols_y = _ndistinct(cy)
        error("""

         # xy-partition cannot place $(nparts) ranks on this mesh.

           mesh            : $(ncols_x) x $(ncols_y) element columns (z is never partitioned)
           rank grid chosen: $(nx) x $(ny)   (centroid span lx/ly = $(round(lx/ly, digits=4)))
           result          : $(nempty) of $(nparts) ranks would own NO elements

         A rank with no elements crashes later in the setup with an unrelated
         message ("reducing over an empty collection"), so this stops here.

         Fix by lowering the rank count. The usable maximum is bounded by the
         column counts above, and the aspect-ratio-aware split means it is
         often well below their product. To list the rank counts that do work:

             julia tools/pick_nranks.jl $(ncols_x) $(ncols_y) <nelemz> <nop> <max_cores> <Lx> <Ly>

         If those column counts are not the mesh you meant to run, check
         :gmsh_filename in user_inputs.jl and the case directory you launched.

         To override this check: JEXPRESSO_ALLOW_EMPTY_RANKS=1
         """)
    end

    return cell_to_part
end


# ──────────────────────────────────────────────────────────────────────────
# Memory checkpoint for the mesh-setup path.
#
# A rank killed by the OOM killer dies on SIGKILL, which cannot be caught and
# does not flush buffered stdout. Everything printed since the last flush is
# lost, so the log stops at an arbitrary earlier point and says nothing about
# how far the run actually got or how close to the ceiling it was. Repeatedly
# in practice that left "BAD TERMINATION ... EXIT CODE: 9" as the entire
# diagnosis.
#
# Print a flushed, reduced RSS reading at each milestone instead, so the last
# surviving line names both the phase reached and the high-water mark. The
# Allreduce is over points every rank reaches, and Sys.maxrss() is the
# process high-water mark, so max/avg reveal a single fat rank (typically
# rank 0, which parses the serial mesh alone) as against uniform growth.
#
# Set JEXPRESSO_MEMLOG=1 to enable (off by default: one line per phase, per re-adaptation).
function je_memlog(label::AbstractString)
    lowercase(strip(get(ENV, "JEXPRESSO_MEMLOG", "0"))) in ("0", "false", "no", "off") && return nothing
    comm = get_mpi_comm()
    rss  = Float64(Sys.maxrss())
    mx   = MPI.Allreduce(rss, MPI.MAX, comm)
    sm   = MPI.Allreduce(rss, MPI.SUM, comm)
    n    = MPI.Comm_size(comm)
    if MPI.Comm_rank(comm) == 0
        @printf(" # [mem] %-38s peak RSS/rank  max %7.2f GB   avg %7.2f GB   (x%d ranks)\n",
                label, mx / 2^30, sm / n / 2^30, n)
        flush(stdout)
    end
    return nothing
end

function mod_mesh_read_gmsh!(mesh::St_mesh, inputs::Dict{Symbol,Any}, nparts::Int64, @nospecialize(distribute), args...)
    # determine backend
    backend = CPU()
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    mpi_size = MPI.Comm_size(comm)
    adapt_flags, partitioned_model_coarse, omesh = _handle_optional_args4amr(args...)
    
    je_memlog("mesh read: entry")
    
    #
    # Read GMSH grid from file
    #      
    parts           = distribute(LinearIndices((nparts,)))
    mesh.parts      = distribute(LinearIndices((nparts,)))
    mesh.nparts     = nparts
    mesh.rank       = rank
    ladaptive       = inputs[:ladapt]
    linitial_refine = inputs[:linitial_refine]
    lamr_mesh       = !isnothing(adapt_flags)

    # ─── Try the JLD2 mesh-topology cache ────────────────────────────────────
    # For plain non-adaptive runs the cache stores the entire mesh struct;
    # GmshDiscreteModel and all the connectivity / HO-node loops can be skipped.
    # partitioned_model is only used by time_loop! when inputs[:lamr]==true,
    # so returning nothing here is safe for standard (non-AMR) runs.
    # Per-rank cache files are produced by _mesh_cache_path when nparts > 1,
    # so each rank reads/writes its own slice without contention.
    # JEXPRESSO_PREFETCHED_MESH_CACHE (populated by je_prefetch_caches! before
    # the with_mpi block) is honoured by _try_load_mesh_cache! when Alya
    # coupling is active, so this path also works with coupled runs.
    #
    # Cross-rank consistency: each rank independently checks its own file
    # and fingerprint, then we MPI.Allreduce(MIN) to agree on whether ALL
    # ranks succeeded. If any rank failed (missing/stale/mismatched file,
    # which can happen after switching nparts, interrupting a previous
    # save, or rebuilding only some files), every rank rebuilds from
    # scratch. This prevents silent inconsistency where one rank loads a
    # stale partition and the others build a fresh one.
    if isnothing(adapt_flags) && !ladaptive && !linitial_refine && !_adaptive_mesh_run(inputs)
        _mesh_cache = _mesh_cache_path(inputs, nparts)
        gmsh_path   = get(inputs, :gmsh_filename, "")
        local_loaded = _try_load_mesh_cache!(mesh, _mesh_cache, distribute, nparts;
                                              gmsh_path=gmsh_path, inputs=inputs)
        all_loaded = nparts > 1 ?
            (MPI.Allreduce(local_loaded ? 1 : 0, MPI.MIN, comm) == 1) :
            local_loaded
        if all_loaded
            return nothing
        elseif local_loaded && !all_loaded
            rank == 0 && println(" # Mesh cache: some ranks failed to load — discarding all and rebuilding")
        end
    end
    # ─────────────────────────────────────────────────────────────────────────
    # Set only when a ghost-carrying local model is restricted to its owned
    # cells below; nothing otherwise, meaning no composition is needed because
    # `model` already maps straight to the global model.
    ghost_parent_faces = nothing
    if isnothing(adapt_flags)

        if ladaptive == false && linitial_refine == false
            # PERF: read the serial GmshDiscreteModel once on rank 0 and
            # broadcast it to the other ranks instead of having every rank
            # parse the .msh file. Two wins rolled into one:
            #
            #   (a) The pre-fix code wrapped GmshDiscreteModel(filename, ...)
            #       in @outputrootonly, which only silences stdout on non-root
            #       ranks (verified in src/macros/je_macros.jl). The constructor
            #       itself still ran on every rank → nparts × file I/O,
            #       nparts × gmsh parses, nparts × peak GMSH memory.
            #
            #   (b) The serial smodel was also being built when lxy_partition
            #       is false, only to be discarded — pure waste in that branch.
            #
            # MPI.bcast on a non-bitstype object goes through Julia's
            # Serialization machinery: root serializes, the byte buffer is
            # broadcast, receivers deserialize. UnstructuredDiscreteModel is
            # a plain Julia struct so this works; for city2d-sized meshes the
            # serialized payload is small enough that the bcast is far cheaper
            # than three extra GMSH parses.
            #
            # The lxy_partition=false branch is left alone: that path already
            # uses the distributed-Gridap constructor GmshDiscreteModel(parts,
            # ...), which is collective and reads through its own MPI-aware
            # path.
            partitioned_model = if inputs[:lxy_partition]
                # Visible marker for the Gridap mesh-read window (the
                # silent-wall first-call-JIT phase that previously looked
                # like a hang). YELLOW_FG is from Crayons.Box, already in
                # scope via mod_inputs.jl. rank 0 only — the other ranks
                # are waiting on MPI.bcast and don't need to narrate it.
                if rank == 0
                    print(YELLOW_FG(" #   ↳ Gridap GmshDiscreteModel (rank-0-only read + MPI.bcast) ......... "))
                    flush(stdout)
                end
                _t_gmsh = time_ns()

                smodel_root = rank == 0 ?
                    GmshDiscreteModel(inputs[:gmsh_filename], renumber=true) :
                    nothing
                je_memlog("lxy: after rank-0 gmsh read")
                smodel = MPI.bcast(smodel_root, 0, comm)
                je_memlog("lxy: after bcast to all ranks")

                if rank == 0
                    print(YELLOW_FG(@sprintf("DONE (%.2f s)\n", (time_ns() - _t_gmsh) / 1e9)))
                    flush(stdout)
                end

                cell_to_part = _compute_xy_partition(smodel, nparts)
                # Renamed from `DiscreteModel(parts, smodel,
                # cell_to_part)` to `je_DiscreteModel(...)` — see
                # Geom.jl for why we no longer pirate
                # `Gridap.Geometry.DiscreteModel`.
                je_DiscreteModel(parts, smodel, cell_to_part)
            else
                # CAVEAT: GmshDiscreteModel(parts, …) is the
                # distributed-Gridap constructor; whether it actually
                # reads on rank 0 only or on every rank depends on the
                # GridapGmsh release. To guarantee a single-rank read on
                # this branch too, swap it for the same rank-0 +
                # MPI.bcast pattern above, with a non-xy default cell
                # partition. Left as a follow-up because city2d on macOS
                # always takes the lxy_partition=true branch.
                if rank == 0
                    print(YELLOW_FG(" #   ↳ Gridap GmshDiscreteModel(parts, …) — distributed constructor ......... "))
                    flush(stdout)
                end
                _t_gmsh = time_ns()
                pm = @outputrootonly GmshDiscreteModel(parts, inputs[:gmsh_filename], renumber=true)
                if rank == 0
                    print(YELLOW_FG(@sprintf("DONE (%.2f s)\n", (time_ns() - _t_gmsh) / 1e9)))
                    flush(stdout)
                end
                pm
            end
            # Gridap's distributed constructors hand each rank its OWNED cells
            # plus a layer of GHOST copies of its neighbours' cells. Every
            # other model branch in this function already strips those with
            # DiscreteModelPortion; this one did not. That matters because
            # assemble_mpi! SUMS each shared node over every rank holding it
            # and scatters the sum back -- it is a completion of disjoint local
            # contributions, not a redundancy that cancels. Assembling a ghost
            # element locally therefore counts its contribution once on its
            # owner and once more on every rank carrying the copy.
            #
            # Measured on CompEuler/theta at 4 ranks: 144 local elements for
            # 100 owned, and a lumped mass of 1.44e8 against a domain volume of
            # 1.00e8 -- the same 1.44 ratio. The solution stayed finite but
            # drifted from the serial answer in the third significant digit by
            # t = 10 s and blew up near t = 150 s.
            #
            # je_DiscreteModel (the :lxy_partition branch above) builds a
            # ghost-free columnar partition, so the owned and local cell counts
            # agree there and the restriction below is a no-op -- which is why
            # that path was correct (bit-identical to serial) while this one
            # was not. Guarding on the counts keeps it a no-op rather than
            # relying on DiscreteModelPortion to be an exact identity.
            _lmodel     = local_views(partitioned_model).item_ref[]
            _lcell_gids = local_views(partition(get_cell_gids(partitioned_model))).item_ref[]
            _lown       = own_to_local(_lcell_gids)
            if length(_lown) == num_cells(_lmodel)
                model = _lmodel
            else
                # The local view is already a DiscreteModelPortion of the
                # global serial model, so its get_face_to_parent_face is the
                # local -> GLOBAL map this function goes on to use as
                # point2ppoint / elm2pelm. Restricting it again gives a portion
                # whose parent is that intermediate model, not the global one,
                # so keep the intermediate maps here and compose through them
                # where point2ppoint is built.
                ghost_parent_faces = [Geometry.get_face_to_parent_face(_lmodel, d)
                                      for d = 0:num_cell_dims(_lmodel)]
                model = DiscreteModelPortion(_lmodel, _lown)
            end
        elseif linitial_refine == true
            # PERF: GridapP4est is `using`-d lazily; load it before the
            # first call to UniformlyRefinedForestOfOctreesDiscreteModel.
            _ensure_amr_loaded!()

            # MEMORY: read the .msh on rank 0 only and broadcast the flattened
            # serial model, exactly as the lxy_partition branch above does.
            #
            # This branch used to wrap the read in @outputrootonly, which
            # silences stdout on non-root ranks but still RUNS the expression
            # there (see src/macros/je_macros.jl). So every rank parsed the
            # same file: nparts x gmsh parse, nparts x UnstructuredGridTopology
            # construction, nparts x the second copy that
            # _flatten_model_to_cell_dim makes -- all resident at the same
            # moment. On a fat node (128 ranks x a 245k-element coarse mesh)
            # that is an out-of-memory kill during "Read gmsh grid", which
            # produces no Julia backtrace: the job simply stops.
            #
            # NOTE this fixes the PEAK (one parse instead of nparts, and the
            # flatten copy only on root). It does NOT remove the replication:
            # UniformlyRefinedForestOfOctreesDiscreteModel is collective and
            # needs the coarse model on every rank, because that model IS the
            # p4est coarse forest/connectivity. A coarse mesh replicated
            # nparts-ways is inherent to this code path -- keep the COARSE
            # mesh coarse and let :init_refine_lvl do the refining.
            if rank == 0
                print(YELLOW_FG(" #   \u21b3 Gridap GmshDiscreteModel (rank-0-only read + MPI.bcast) ......... "))
                flush(stdout)
            end
            _t_gmsh = time_ns()
            gmodel_root = rank == 0 ?
                _flatten_model_to_cell_dim(GmshDiscreteModel(inputs[:gmsh_filename], renumber=true)) :
                nothing
            je_memlog("p4est: after rank-0 coarse read")
            gmodel = MPI.bcast(gmodel_root, 0, comm)
            je_memlog("p4est: after coarse bcast")
            if rank == 0
                print(YELLOW_FG(@sprintf("DONE (%.2f s)\n", (time_ns() - _t_gmsh) / 1e9)))
                flush(stdout)
            end
            # ── Coarse-mesh ORDERING check (p4est only) ─────────────────────
            # p4est hands each rank a CONTIGUOUS range of the space-filling
            # curve, and that curve follows coarse-tree order, which follows
            # the order elements appear in the .msh. gmsh writes a box mesh in
            # horizontal LAYERS, so a contiguous range is a horizontal SLAB:
            # the ranks holding the bottom layer own the entire ground surface
            # and every other rank owns none. On the 8x2x60 case that gave
            #
            #   # Bottom faces (min/avg/max) : 0 / 1.0 / 60  [imbalance: 60.0x]
            #
            # -- 62 of 64 ranks doing no wall-model work, one rank doing 94% of
            # it, every timestep. Correctness is unaffected (the wall model is
            # element-local), but the load balance is not recoverable later:
            # the partition is fixed the moment the forest is built.
            #
            # Detect it here, where the coarse model is in hand and still small,
            # by measuring how often consecutive cells share a z level. Rank 0
            # only, and only over the COARSE cells, so this stays cheap.
            if rank == 0
                _cc = get_cell_coordinates(Triangulation(gmodel))
                _nc = length(_cc)
                if _nc > 1
                    _cz = [sum(pt[3] for pt in c) / length(c) for c in _cc]
                    _same = 0
                    for i in 2:_nc
                        abs(_cz[i] - _cz[i-1]) < 1e-6 && (_same += 1)
                    end
                    _frac = _same / (_nc - 1)
                    println(" #   coarse-mesh ordering: ", round(100 * _frac, digits=1),
                            "% of consecutive cells share a z level")
                    if _frac > 0.5
                        @warn string(
                            "This coarse mesh is ordered in horizontal LAYERS (",
                            round(100 * _frac, digits=1), "% of consecutive cells share a z level). ",
                            "p4est partitions contiguous ranges of that order, so ranks will get ",
                            "horizontal slabs and only the ones holding the bottom layer will own ",
                            "any ground surface -- watch the 'Bottom faces' line below for min=0. ",
                            "Reorder the mesh column-major first:\n\n",
                            "    julia tools/reorder_msh_columns.jl ",
                            get(inputs, :gmsh_filename, "<mesh.msh>"),
                            " <out.msh> ", nparts, "\n\n",
                            "then point :gmsh_filename at <out.msh>. The tool reports the ground ",
                            "distribution you would get before and after.")
                    end
                    flush(stdout)
                end
            end

            partitioned_model = UniformlyRefinedForestOfOctreesDiscreteModel(parts, gmodel, inputs[:init_refine_lvl])
            je_memlog("p4est: after uniform refinement")
            cell_gids = local_views(partition(get_cell_gids(partitioned_model))).item_ref[]
            dmodel = local_views(partitioned_model).item_ref[]
            model  = DiscreteModelPortion(dmodel, own_to_local(cell_gids))
        elseif ladaptive == true && linitial_refine == false
            _ensure_amr_loaded!()
            @outputrootonly begin
                gmodel = _flatten_model_to_cell_dim(GmshDiscreteModel(inputs[:gmsh_filename], renumber=true))
                partitioned_model_coarse = OctreeDistributedDiscreteModel(parts,gmodel)
            end
            function set_id_refined(flags, indices, target_gid)
                l2g = local_to_global(indices)
                local_id = findfirst(==(target_gid), l2g)
                # # local_ids = (2:2:200)
                # # flags[local_ids] .= refine_flag
                if local_id !== nothing
                    flags[local_id] = refine_flag
                end
            end
            ref_coarse_flags = map(parts, partition(get_cell_gids(partitioned_model_coarse.dmodel))) do rank, indices
                flags = zeros(Cint, length(indices))
                flags .= nothing_flag
                # set_id_refined(flags, indices, 157)
                # set_id_refined(flags, indices, 158)
                # set_id_refined(flags, indices, 187)
                # set_id_refined(flags, indices, 193)
                # set_id_refined(flags, indices, 195)
                # set_id_refined(flags, indices, 197)
          
                flags
            end
            @outputrootonly begin
                partitioned_model, glue_adapt = Gridap.Adaptivity.adapt(partitioned_model_coarse,ref_coarse_flags)
            end
            # partitioned_model, glue_redistribute = redistribute(partitioned_model)
            # glue_adapt = get_adaptivity_glue(partitioned_model.dmodel)
            cell_gids = local_views(partition(get_cell_gids(partitioned_model))).item_ref[]
            dmodel = local_views(partitioned_model.dmodel.models).item_ref[]
            cmodel = local_views(partitioned_model_coarse.dmodel.models).item_ref[]
            cell_gids_c = local_views(partition(get_cell_gids(partitioned_model_coarse))).item_ref[]
            # @info rank, own_to_local(cell_gids), local_to_own(cell_gids), local_to_global(cell_gids)
            model  = DiscreteModelPortion(dmodel, own_to_local(cell_gids))
            model_coarse  = DiscreteModelPortion(cmodel, own_to_local(cell_gids_c))
            dtopology      = get_grid_topology(dmodel)
        end
    else
        # AMR re-adapt path: caller passed `adapt_flags`. All of the
        # GridapP4est constructors below need the package in scope.
        _ensure_amr_loaded!()
        if (omesh.lneed_redistribute)
            # :amr_column_partition -- keep coarse columns whole (IMEX vertical precond)
            wts = column_partition_weights(partitioned_model_coarse, inputs)
            @outputrootonly begin
                partitioned_model, glue_redistribute = wts === nothing ?
                    redistribute(partitioned_model_coarse) :
                    redistribute(partitioned_model_coarse; weights = wts)
            end
        else
            ref_coarse_flags = map(parts,partition(get_cell_gids(partitioned_model_coarse.dmodel))) do rank,indices
                flags  = zeros(Cint,length(indices))
                flags .= nothing_flag
                flags[1:length(adapt_flags)] = adapt_flags
                flags
            end
            discrete_model = map(local_views(partitioned_model_coarse.dmodel.models)) do adapt_model
                                    Gridap.Geometry.UnstructuredDiscreteModel(get_grid(adapt_model), get_grid_topology(adapt_model), get_face_labeling(adapt_model))
                                end
            gdmodel = GridapDistributed.GenericDistributedDiscreteModel(discrete_model,get_cell_gids(partitioned_model_coarse))
            discrete_partitioned_model_coarse = OctreeDistributedDiscreteModel(
                                            partitioned_model_coarse.parts,
                                            gdmodel,
                                            partitioned_model_coarse.non_conforming_glue,
                                            partitioned_model_coarse.coarse_model,
                                            partitioned_model_coarse.ptr_pXest_connectivity,
                                            GridapP4est.pXest_copy(partitioned_model_coarse.pXest_type, partitioned_model_coarse.ptr_pXest),
                                            partitioned_model_coarse.pXest_type,
                                            partitioned_model_coarse.pXest_refinement_rule_type,
                                            partitioned_model_coarse.owns_ptr_pXest_connectivity,
                                            partitioned_model_coarse.gc_ref)
            @outputrootonly begin
                partitioned_model, glue_adapt = Gridap.Adaptivity.adapt(discrete_partitioned_model_coarse,ref_coarse_flags)
            end
            cmodel = local_views(discrete_partitioned_model_coarse.dmodel.models).item_ref[]
            cell_gids_c = local_views(partition(get_cell_gids(discrete_partitioned_model_coarse))).item_ref[]
            model_coarse  = DiscreteModelPortion(cmodel, own_to_local(cell_gids_c))
        end
        cell_gids = local_views(partition(get_cell_gids(partitioned_model))).item_ref[]
        dmodel = local_views(partitioned_model.dmodel.models).item_ref[]
        # @info rank, own_to_local(cell_gids), local_to_own(cell_gids), local_to_global(cell_gids)
        model  = DiscreteModelPortion(dmodel, own_to_local(cell_gids))
        dtopology      = get_grid_topology(dmodel)

        mesh.msg_suppress = true
    end 
    _amrt!("  mesh read: forest adapt/partition, Gridap models")
    topology      = get_grid_topology(model)
    mesh.nsd      = num_cell_dims(model)

    # A 2D grid whose nodes carry a genuine third coordinate is a 2D MANIFOLD
    # embedded in 3D — a cubed sphere, a shell — and not a flat patch that
    # happens to sit off the z = 0 plane. The distinction matters because the
    # flat 2D path stores only (x,y) and interpolates only (x,y) when it adds
    # the high-order points, which would collapse a shell onto its equatorial
    # disc. It is decided here from the geometry alone (coplanar node cloud =
    # flat patch, non-coplanar = manifold), so a spherical grid is read by this
    # same ordinary gmsh path with no case input and no separate reader.
    mesh.lmanifold = (mesh.nsd == 2) && (num_point_dims(model) == 3) &&
                     _is_curved_surface(get_node_coordinates(get_grid(model)))
    #
    # ...and it is decided COLLECTIVELY. _is_curved_surface looks at the node
    # cloud this rank holds, and a small enough piece of a shell is flat to
    # within the coplanarity tolerance. One rank answering "flat" while the
    # others answer "manifold" would put that rank on the flat 2D path — it
    # would drop z, collapse its piece onto the equatorial disc, and the run
    # would go quietly wrong. If ANY rank sees curvature, the grid is a manifold.
    #
    if mpi_size > 1
        mesh.lmanifold = MPI.Allreduce(mesh.lmanifold ? 1 : 0, MPI.MAX, comm) == 1
    end
    if mesh.lmanifold
        println_rank(string(" #   2D manifold embedded in 3D: keeping z and placing the LGL nodes on the surface");
                     msg_rank = rank, suppress = mesh.msg_suppress)
    end

    #
    # A GMSH FILE WITH NO VOLUME ELEMENTS.
    #
    # `mesh.nsd` is read from the FILE (num_cell_dims above), not from the deck
    # -- the deck's :nsd defaults to 3 for every gmsh case and is then
    # overwritten here. So a .msh whose highest-dimension cells are the surface
    # quads of a box, which is what gmsh writes when the volume was never
    # meshed or no Physical Volume was defined, silently makes the whole run
    # two-dimensional.
    #
    # Nothing downstream says so. The element-size pass measures quads with 3D
    # logic and prints a smallest element of 0.0; the mesh is then CACHED in
    # that state, so the failure reproduces instantly and looks like a code
    # bug; and the run finally dies minutes later inside the case's
    # initialize() with `no method matching initialize(::NSD_2D, ...)` -- a
    # message that names the symptom and nothing about where the 2D came from.
    #
    # `lmanifold` IS NOT THE DISCRIMINATOR, which is the trap here. It is
    # inferred from non-coplanarity alone, and the surface of a box is not
    # coplanar -- so a volume-less box passes the "curved manifold" test and
    # would slip through a `!lmanifold` guard. (Verified on the file that
    # prompted this: 1340 quads and no hexahedra, which is exactly
    # 2(10x1) + 2(10x60) + 2(1x60), the box's six faces.)
    #
    # What separates the two is the DECK, not the geometry: a real curved
    # manifold is a spherical shell, and a shell case says so with
    # :lspherical_shell => true, which is also what selects its solver path in
    # drivers.jl. So the condition is: 2D cells, nodes carrying a real third
    # coordinate, a non-zero z span (a flat 2D patch written with three
    # coordinates has none, however far off z = 0 it sits), and no shell
    # requested. Only a 3D geometry stripped of its 3D cells matches.
    #
    if mesh.nsd == 2 && num_point_dims(model) == 3 &&
       get(inputs, :lspherical_shell, false) != true
        _zc = get_node_coordinates(get_grid(model))
        _zmin = minimum(p -> p[3], _zc; init =  Inf)
        _zmax = maximum(p -> p[3], _zc; init = -Inf)
        _zspan = isfinite(_zmin) && isfinite(_zmax) ? _zmax - _zmin : 0.0
        _xy = maximum(p -> max(abs(p[1]), abs(p[2])), _zc; init = 0.0)
        if mpi_size > 1
            _zspan = MPI.Allreduce(_zspan, MPI.MAX, comm)
            _xy    = MPI.Allreduce(_xy,    MPI.MAX, comm)
        end
        if _zspan > 1.0e-8 * max(_xy, 1.0) &&
           get(inputs, :lstop_on_bad_grid, true) == true
            error(" # ERROR mesh.jl: ", get(inputs, :gmsh_filename, "the gmsh file"),
                  " contains 2D cells only, but its nodes span ", _zspan,
                  " in z -- it is a three-dimensional geometry whose VOLUME elements ",
                  "are missing.\n",
                  " #   gmsh writes this when the volume was never meshed, or when no ",
                  "Physical Volume was defined (gmsh then saves only the entities that ",
                  "belong to a Physical group).\n",
                  " #   Re-export the mesh with its 3D elements. In the .geo, give the ",
                  "volume a Physical Volume and mesh with dimension 3.\n",
                  " #   Then DELETE the cached topology for this grid -- it was written ",
                  "from the broken read and would be loaded again:\n",
                  " #     rm -rf <case>/.jexpresso_cache/*",
                  splitext(basename(string(get(inputs, :gmsh_filename, ""))))[1], "*\n",
                  " #   If this really is a flat 2D case that happens to be meshed off ",
                  "the z = 0 plane, set :lstop_on_bad_grid => false.")
        end
    end

    POIN_flg = 0
    EDGE_flg = 1
    FACE_flg = 2
    ELEM_flg = 3
    
    if mesh.nsd == 3
        mesh.SD = NSD_3D()

        mesh.NNODES_EL  = 8
        mesh.NEDGES_EL  = 12
        mesh.NFACES_EL  = 6
        mesh.EDGE_NODES = 2
        mesh.FACE_NODES = 4
    elseif mesh.nsd == 2

        mesh.SD = NSD_2D()
        ELEM_flg = FACE_flg
        
        mesh.NNODES_EL  = 4
        mesh.NEDGES_EL  = 4
        mesh.NFACES_EL  = 1
        mesh.EDGE_NODES = 2
        mesh.FACE_NODES = 4
    elseif mesh.nsd == 1
        mesh.SD = NSD_1D()

        mesh.NNODES_EL  = 2
        mesh.NEDGES_EL  = 1
        mesh.NFACES_EL  = 0
        mesh.EDGE_NODES = 2
        mesh.FACE_NODES = 0
    else
        error( " WRONG NSD: This is not theoretical physics: we only handle 1, 2, or 3 dimensions!")
    end
    
    d_to_num_dfaces = [num_vertices(model), num_edges(model), num_cells(model)]

    # Write the partitioned model to a VTK file
    # vtk_directory = "./output_mesh/" 
    # writevtk(partitioned_model, vtk_directory)
    # # if omesh.lneed_redistribute == true
    #     vtk_directory = "./refine/"
    #     writevtk(partitioned_model.dmodel, vtk_directory)
    # # end

    #dump(topology)
    #
    # Mesh elements, nodes, faces, edges
    #
    if (ladaptive == true) || (linitial_refine == true) 
        p2pp   = Geometry.get_face_to_parent_face(model,POIN_flg)
        eg2peg = Geometry.get_face_to_parent_face(model,EDGE_flg)
        f2pf   = Geometry.get_face_to_parent_face(model,FACE_flg)
        e2pe   = Geometry.get_face_to_parent_face(model,ELEM_flg)
        # @info point2ppoint, edge2pedge, face2pface

        pgids  = local_views(partition(get_face_gids(partitioned_model,POIN_flg))).item_ref[]
        edgids = local_views(partition(get_face_gids(partitioned_model,EDGE_flg))).item_ref[]
        fgids  = local_views(partition(get_face_gids(partitioned_model,FACE_flg))).item_ref[]
        elgids = local_views(partition(get_face_gids(partitioned_model,ELEM_flg))).item_ref[]
        # @info rank, own_to_local(pgids), "a ", local_to_own(pgids),  "a ", local_to_global(pgids), "a ", p2pp
        point2ppoint = local_to_global(pgids)[p2pp]
        edge2pedge   = local_to_global(edgids)[eg2peg]
        face2pface   = local_to_global(fgids)[f2pf]
        elm2pelm     = local_to_global(elgids)[e2pe]
    else
        # `_to_global` is the identity composition unless the local model had
        # ghost cells stripped, in which case get_face_to_parent_face(model, d)
        # lands in the intermediate (ghost-carrying) model and has to be pushed
        # one more step to reach global numbering.
        _to_global = d -> begin
            f = Geometry.get_face_to_parent_face(model, d)
            ghost_parent_faces === nothing ? f : ghost_parent_faces[d+1][f]
        end
        point2ppoint = _to_global(POIN_flg)
        edge2pedge   = _to_global(EDGE_flg)
        face2pface   = _to_global(FACE_flg)
        elm2pelm     = _to_global(ELEM_flg)
    end
    # @info rank, p2pp, point2ppoint
    if ladaptive == true
        hanging_vert_glue  = local_views(partitioned_model.non_conforming_glue).item_ref[].hanging_faces_glue[1]
        hanging_facet_glue = local_views(partitioned_model.non_conforming_glue).item_ref[].hanging_faces_glue[mesh.nsd]
        num_regular_facets = local_views(partitioned_model.non_conforming_glue).item_ref[].num_regular_faces[mesh.nsd]
        num_hanging_facets = local_views(partitioned_model.non_conforming_glue).item_ref[].num_hanging_faces[mesh.nsd]
    else
        num_hanging_facets = 0
    end
    # @info rank, hanging_vert_glue, local_to_global(elgids), "a", hanging_facet_glue,num_hanging_facets

    mesh.gnpoin_linear = num_faces(partitioned_model,POIN_flg)    
    mesh.gnpoin        = mesh.gnpoin_linear         #This will be updated for the high order grid
    mesh.gnedges       = num_faces(partitioned_model,EDGE_flg)
    mesh.gnfaces       = num_faces(partitioned_model,FACE_flg)   
    mesh.gnelem        = num_faces(partitioned_model,ELEM_flg)



    mesh.npoin_linear = num_faces(model,POIN_flg)    
    mesh.npoin        = mesh.npoin_linear         #This will be updated for the high order grid
    mesh.nedges       = num_faces(model,EDGE_flg)
    mesh.nfaces       = num_faces(model,FACE_flg)   
    mesh.nelem        = num_faces(model,ELEM_flg)


    #
    # element refinement level
    #
    mesh.ad_lvl = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem))
    if ladaptive == true
        
        if isnothing(adapt_flags)
            glue = local_views(glue_adapt).item_ref[]
            nelem_c        = num_faces(model_coarse,ELEM_flg)
            r_c_flags = local_views(ref_coarse_flags).item_ref[]
            for i in 1:nelem_c
                elem_idx = glue.o2n_faces_map[i]
                for j in elem_idx
                    mesh.ad_lvl[j] = 0
                    if r_c_flags[i] == 1
                        mesh.ad_lvl[j] += 1
                    elseif r_c_flags[i] == 2
                        mesh.ad_lvl[j] -= 1
                    end
                end
            end
        elseif !omesh.lneed_redistribute
            glue = local_views(glue_adapt).item_ref[]
            r_c_flags = local_views(ref_coarse_flags).item_ref[]
            # An AMR restart builds the mesh by a no-op adapt of the LOADED forest, whose
            # local elements are not omesh's (another partition, e.g. another rank count):
            # nothing to inherit then -- sem_setup restores ad_lvl from the p4est forest.
            nmap = (get(inputs, :lrestart_amr, false) == true &&
                    length(glue.o2n_faces_map) != omesh.nelem) ? 0 : omesh.nelem
            for i = 1:nmap
                elem_idx = glue.o2n_faces_map[i]
                for j in elem_idx
                    mesh.ad_lvl[j] = omesh.ad_lvl[i]
                    if r_c_flags[i] == 1
                        mesh.ad_lvl[j] += 1
                    elseif r_c_flags[i] == 2
                        mesh.ad_lvl[j] = mesh.ad_lvl[j] > 0 ? mesh.ad_lvl[j] - 1 : 0
                    end
                end
            end
        elseif omesh.lneed_redistribute

            lids_rcv, lids_snd, parts_rcv, parts_snd, new2old = GridapDistributed.get_glue_components(glue_redistribute,Val(false))
            id2send      = local_views(lids_snd).item_ref[]
            num2send     = id2send.ptrs[end]-1
            ad_lvl2send  = KernelAbstractions.zeros(backend, TInt, Int64(num2send))
            ad_lvl2owner = KernelAbstractions.zeros(backend, TInt, Int64(num2send))
            cnt = 1
            for (i, part) in enumerate(local_views(parts_snd).item_ref[])
                for idx in getindex(id2send, i)
                    ad_lvl2send[cnt]  = omesh.ad_lvl[idx]
                    ad_lvl2owner[cnt] = part-1
                    cnt += 1
                end
            end
            
            ad_lvl2recv, ad_lvl2recver = send_and_receive(ad_lvl2send, ad_lvl2owner, comm)

            id2recv = local_views(lids_rcv).item_ref[]
            cnt = 1
            for (i, part) in enumerate(local_views(parts_rcv).item_ref[])
                for idx in getindex(id2recv, i)
                    mesh.ad_lvl[idx]  = ad_lvl2recv[cnt]
                    if part-1 != ad_lvl2recver[cnt]
                        @mystop("part-1 != ad_lvl2recver[cnt]")
                    end
                    cnt += 1
                end
            end
            for (id, n2o_id) in enumerate(local_views(new2old).item_ref[])
                if n2o_id == 0
                    continue
                end
                mesh.ad_lvl[id] = omesh.ad_lvl[n2o_id]
            end
        end
    end
    # @info rank, mesh.ad_lvl 
    #
    # end element refinement level
    #

        mesh.lneed_redistribute = measure_elements_per_rank(mesh.nelem)

    mesh.nelem_bdy    = length(get_boundary_cells(model,mesh.nsd))
    mesh.nfaces_bdy   = length(get_boundary_faces(model,mesh.nsd,FACE_flg))
    mesh.nedges_bdy   = length(get_boundary_faces(model,mesh.nsd,EDGE_flg))
    
    mesh.nelem_int    = mesh.nelem  - mesh.nelem_bdy
    mesh.nfaces_int   = mesh.nfaces - mesh.nfaces_bdy
    mesh.nedges_int   = mesh.nedges - mesh.nedges_bdy

    #get_isboundary_face(topology,mesh.nsd-1)
    if !lamr_mesh
        println_rank(" # GMSH LINEAR GRID PROPERTIES"; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. Global points         : ", mesh.gnpoin_linear; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. Global elements       : ", mesh.gnelem; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. Global edges          : ", mesh.gnedges; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. Global faces          : ", mesh.gnfaces; msg_rank = rank, suppress = mesh.msg_suppress)
        if rank == 0 
            rm("./mesh.log", force=true)
        end
        MPI.Barrier(comm)
        if mesh.msg_suppress == false
            
            for i = 0 : mpi_size
                MPI.Barrier(comm)
                    if i == rank
                        open("./mesh.log", "a+") do f
                            println(f, "   # Rank                       : ", rank)
                            println(f, "     # N. points                : ", mesh.npoin_linear)
                            println(f, "     # N. elements              : ", mesh.nelem)
                            println(f, "     # N. edges                 : ", mesh.nedges)
                            println(f, "     # N. faces                 : ", mesh.nfaces)    
                            println(f, "     # N. internal elem         : ", mesh.nelem_int)
                            println(f, "     # N. internal edges        : ", mesh.nedges_int) 
                            println(f, "     # N. internal faces        : ", mesh.nfaces_int)    
                            println(f, "     # N. boundary elem         : ", mesh.nelem_bdy)
                            println(f, "     # N. boundary edges        : ", mesh.nedges_bdy)
                            println(f, "     # N. boundary faces        : ", mesh.nfaces_bdy)
                        close(f)
                    end
                end              
            end
            MPI.Barrier(comm)
        end
            println_rank(" # GMSH LINEAR GRID PROPERTIES ...................... END"; msg_rank = rank, suppress = mesh.msg_suppress)
    end
    MPI.Barrier(comm)
    println_rank(" # GMSH LINEAR GRID PROPERTIES ...................... END"; msg_rank = rank)

    ngl                     = mesh.nop + 1
    tot_linear_poin         = mesh.npoin_linear
    
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    tot_faces_internal_nodes = mesh.nfaces*(ngl-2)*(ngl-2)
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)^(mesh.nsd)
    
    el_edges_internal_nodes = mesh.NEDGES_EL*(ngl-2)
    el_faces_internal_nodes = mesh.NFACES_EL*(ngl-2)*(ngl-2)
    el_vol_internal_nodes   = (ngl-2)^(mesh.nsd)
    
    #Update number of grid points from linear count to total high-order points
    mesh.npoin = tot_linear_poin + tot_edges_internal_nodes + tot_faces_internal_nodes + (mesh.nsd - 2)*tot_vol_internal_nodes
    # DG (DiscGal): duplicated interface DOFs — every element owns its
    # full ngl^2 point set, npoin = nelem*ngl^2. Set here, ahead of the
    # "Resize as needed" block, so every downstream allocation (x/y/z/coords,
    # ip2gip, ...) is sized for the DG point set. npoin_linear keeps its
    # Gridap vertex meaning. The CG builders below still run for
    # their side effects (poin_in_edge, conn, boundary lists) and connijk/
    # coordinates are overwritten by the DG numbering block after them.
    if inputs[:AD] == DiscGal() && mesh.nsd == 2
        mesh.npoin = mesh.nelem * ngl * ngl
    end
    
    if (mesh.nop > 1) && (!lamr_mesh)
        println_rank(" # GMSH HIGH-ORDER GRID PROPERTIES"; msg_rank = rank, suppress = mesh.msg_suppress)
        MPI.Barrier(comm)
        sum_edges_internal_nodes = MPI.Allreduce(tot_edges_internal_nodes, MPI.SUM, comm)
        sum_faces_internal_nodes = MPI.Allreduce(tot_faces_internal_nodes, MPI.SUM, comm)
        sum_vol_internal_nodes   = MPI.Allreduce(tot_vol_internal_nodes, MPI.SUM, comm)
        sum_npoin                = MPI.Allreduce(mesh.npoin, MPI.SUM, comm)

        max_npoin                = MPI.Allreduce(mesh.npoin, MPI.MAX, comm)
        local_npoin_has_max = (max_npoin == mesh.npoin) ? rank : 0
        max_npoin_rank           = MPI.Allreduce(local_npoin_has_max, MPI.MAX, comm)

        println_rank(" # N. edges internal points         : ", sum_edges_internal_nodes; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. faces internal points         : ", sum_faces_internal_nodes; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. volumes internal points       : ", sum_vol_internal_nodes; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. total high order points       : ", sum_npoin; msg_rank = rank, suppress = mesh.msg_suppress)
        println_rank(" # N. max high order points         : ", max_npoin, ", ", max_npoin_rank; msg_rank = rank, suppress = mesh.msg_suppress)
        if mesh.msg_suppress == false
            for i = 0 : mpi_size-1
                MPI.Barrier(comm)
                if i == rank
                    open("./mesh.log", "a+") do f
                        println(f, "   # Rank                         : ", rank)
                        println(f, "     # N. edges internal points   : ", tot_edges_internal_nodes)
                        println(f, "     # N. faces internal points   : ", tot_faces_internal_nodes)
                        println(f, "     # N. volumes internal points : ", tot_vol_internal_nodes)
                        println(f, "     # N. total high order points : ", mesh.npoin)
                    close(f)
                    end
                end
            end
            MPI.Barrier(comm)
        end
            println_rank(" # GMSH HIGH-ORDER GRID PROPERTIES ...................... END"; msg_rank = rank, suppress = mesh.msg_suppress)
    end

    #
    # Resize as needed
    #
    mesh.x      = KernelAbstractions.zeros(backend, TFloat, Int64(mesh.npoin))
    mesh.y      = KernelAbstractions.zeros(backend, TFloat, Int64(mesh.npoin))
    mesh.z      = KernelAbstractions.zeros(backend, TFloat, Int64(mesh.npoin))
    mesh.coords = KernelAbstractions.zeros(backend, TFloat, 3, Int64(mesh.npoin))   # 3 rows always — see the note at the gmsh fill
    
    mesh.ip2gip    = KernelAbstractions.zeros(backend, TInt, Int64(mesh.npoin))
    mesh.gip2owner = KernelAbstractions.ones(backend, TInt, Int64(mesh.npoin))*local_views(parts).item_ref[]
    
    mesh.elem_to_edge              = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nelem), Int64(mesh.ngl), Int64(mesh.ngl), 2)
    mesh.conn_edge_el              = KernelAbstractions.zeros(backend, TInt, 2, Int64(mesh.NEDGES_EL), Int64(mesh.nelem))    
    mesh.conn_face_el              = KernelAbstractions.zeros(backend, TInt,  4, Int64(mesh.NFACES_EL), Int64(mesh.nelem))  
    mesh.bdy_edge_in_elem          = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges_bdy))  
    mesh.edge_in_elem              = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges))
    mesh.poin_in_edge              = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges), Int64(mesh.ngl))
    mesh.poin_in_bdy_edge          = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges_bdy), Int64(mesh.ngl))
    mesh.internal_poin_in_edge     = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nedges),     Int64(mesh.ngl-2))
    mesh.internal_poin_in_bdy_edge = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nedges_bdy), Int64(mesh.ngl-2))
    mesh.internal_poin_in_elem     = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem*(mesh.ngl-2)^(mesh.nsd)))
    
    mesh.poin_in_face              = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nfaces), Int64(mesh.ngl), Int64(mesh.ngl))
    mesh.edge_type                 = Array{Union{Nothing, String}}(nothing, Int64(mesh.nedges))
    mesh.bdy_edge_type             = Array{Union{Nothing, String}}(nothing, Int64(mesh.nedges_bdy))
    mesh.bdy_edge_type_id          = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nedges_bdy))  
    
    if mesh.nsd > 2
        mesh.poin_in_bdy_face = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nfaces_bdy), Int64(mesh.ngl), Int64(mesh.ngl))
        mesh.face_type        = Array{Union{Nothing, String}}(nothing, Int64(mesh.nfaces))
        mesh.bdy_face_type    = Array{Union{Nothing, String}}(nothing, Int64(mesh.nfaces_bdy))
        mesh.bdy_face_in_elem = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nfaces_bdy))
        mesh.elem_to_face     = KernelAbstractions.zeros(backend, TInt,  Int64(mesh.nelem), Int64(mesh.ngl), Int64(mesh.ngl), Int64(mesh.ngl), 3)
    end
    mesh.npoin_el          = mesh.NNODES_EL + el_edges_internal_nodes + el_faces_internal_nodes + (mesh.nsd - 2)*el_vol_internal_nodes
    mesh.conn              = KernelAbstractions.zeros(backend,TInt, Int64(mesh.nelem), Int64(mesh.npoin_el))
    mesh.el_max            = KernelAbstractions.zeros(backend,TFloat, Int64(mesh.nelem), 3)
    mesh.el_min            = KernelAbstractions.zeros(backend,TFloat, Int64(mesh.nelem), 3)
    #
    # Connectivity matrices
    #
    mesh.cell_node_ids     = get_cell_node_ids(get_grid(model))
    mesh.conn_unique_faces = get_face_nodes(model, FACE_flg) #faces --> 4 nodes
    mesh.conn_unique_edges = get_face_nodes(model, EDGE_flg) #edges --> 2 nodes

    mesh.cell_edge_ids     = get_faces(topology, mesh.nsd, 1)          #edge map from local to global numbering i.e. iedge_g = cell_edge_ids[1:NELEM][1:NEDGES_EL]
    mesh.cell_face_ids     = get_faces(topology, mesh.nsd, mesh.nsd-1) #face map from local to global numbering i.e. iface_g = cell_face_ids[1:NELEM][1:NFACE_EL]
    mesh.face_edge_ids     = get_faces(topology, mesh.nsd-1, 1)
    mesh.facet_cell_ids    = get_faces(topology, mesh.nsd-1, mesh.nsd)
    
    mesh.edge_g_color::Array{Int64, 1} = zeros(Int64, mesh.nedges)
 
    if (mesh.nsd == 1)
        nothing
    elseif (mesh.nsd == 2)
    
        mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.ngl), Int64(mesh.ngl),1)
    
        # PERF: 8 bare `mesh.cell_node_ids[iel][k]` accesses per element ->
        # 8*nelem fresh SubArray allocations from the Gridap Table. Using
        # array_cache + getindex! reuses a single buffer (same pattern the
        # code already uses for cell_edge_ids).
        _cache_node_ids = array_cache(mesh.cell_node_ids)
        for iel = 1:mesh.nelem
            node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
            mesh.conn[iel, 1] = node_ids[1]
            mesh.conn[iel, 2] = node_ids[2]
            mesh.conn[iel, 3] = node_ids[4]
            mesh.conn[iel, 4] = node_ids[3]

            #
            # 1-----3
            # |     |
            # |     |
            # 2-----4
            #
            mesh.connijk[iel, 1,      1] = node_ids[2]
            mesh.connijk[iel, 1,    ngl] = node_ids[1]
            mesh.connijk[iel, ngl,  ngl] = node_ids[3]
            mesh.connijk[iel, ngl,    1] = node_ids[4]

            # @printf(" [1,1] [ngl, 1] [1, ngl] [ngl, ngl] %d %d %d %d\n", mesh.connijk[iel, 1, 1], mesh.connijk[iel, ngl, 1] , mesh.connijk[iel, 1,ngl], mesh.connijk[iel, ngl, ngl] )
        end
        #
        # Fill in elements dictionary needed by NodeOrdering.jl
        #
        elements = Dict(
            kk => mesh.conn[kk, 1:4]
            for kk = 1:mesh.nelem)
        element_types = Dict(
            kk => :Quad4
            for kk = 1:mesh.nelem)
        
        #
        # Rewrite coordinates in RCM order:
        #
        #filename = "./COORDS_LO.dat"
        #filename = "./COORDS_LO_" + rank + ".dat"
        #open("./COORDS_LO_$rank.dat", "w") do f
            # PERF: hoist Gridap accessor out of the per-node loop. Each call
            # to get_node_coordinates(get_grid(model)) walks the Gridap
            # accessor chain; doing it once per node turned this into an
            # O(npoin_linear) chain-walk for nothing.
            node_coords = get_node_coordinates(get_grid(model))
            for ip = 1:mesh.npoin_linear

                mesh.x[ip] = node_coords[ip][1]
                mesh.y[ip] = node_coords[ip][2]
                # On a 2D manifold embedded in 3D the third coordinate is part
                # of the geometry, not a stray offset — keep it.
                if mesh.lmanifold
                    mesh.z[ip] = node_coords[ip][3]
                end

                mesh.ip2gip[ip] = point2ppoint[ip]
                # mesh.gip2owner[ip] = 1
                #@printf(f, " %.6f %.6f 0.000000 %d %d\n", mesh.x[ip],  mesh.y[ip], ip, point2ppoint[ip])
            end
        #end #f
        
    elseif (mesh.nsd == 3)
        
        mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.ngl), Int64(mesh.ngl), Int64(mesh.ngl))
        mesh.conn_edgesijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.NEDGES_EL))

        # PERF: 16 bare cell_node_ids accesses per element; use array_cache
        # like the 2D branch above (saves 16*nelem SubArray allocations).
        _cache_node_ids = array_cache(mesh.cell_node_ids)
        for iel = 1:mesh.nelem
            node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
            #CGNS numbering: OK ref: HEXA...
            mesh.conn[iel, 1] = node_ids[1]#9
            mesh.conn[iel, 2] = node_ids[5]#11
            mesh.conn[iel, 3] = node_ids[6]#6
            mesh.conn[iel, 4] = node_ids[2]#1
            mesh.conn[iel, 5] = node_ids[3]#10
            mesh.conn[iel, 6] = node_ids[7]#12
            mesh.conn[iel, 7] = node_ids[8]#5
            mesh.conn[iel, 8] = node_ids[4]#4

            #OK
            mesh.connijk[iel, 1, 1, 1]       = node_ids[2]
            mesh.connijk[iel, ngl, 1, 1]     = node_ids[1]
            mesh.connijk[iel, ngl, ngl, 1]   = node_ids[5]
            mesh.connijk[iel, 1, ngl, 1]     = node_ids[6]
            mesh.connijk[iel, 1, 1, ngl]     = node_ids[4]
            mesh.connijk[iel, ngl, 1, ngl]   = node_ids[3]
            mesh.connijk[iel, ngl, ngl, ngl] = node_ids[7]
            mesh.connijk[iel, 1, ngl, ngl]   = node_ids[8]

        end
        
        #
        # Fill in elements dictionary needed by NodeOrdering.jl
        #
        elements = Dict(
            kk => mesh.conn[kk, 1:8]
            for kk = 1:mesh.nelem)
        element_types = Dict(
            kk => :Hexa8
            for kk = 1:mesh.nelem)
        
        #
        # Rewrite coordinates in RCM order:
        #
        #open("./COORDS_LO_$rank.dat", "w") do f
            #open("./COORDS_LO.dat", "w") do f
            # PERF: same hoist as the 2D branch — node_coords is fixed
            # across all per-node iterations, no point re-fetching it.
            node_coords = get_node_coordinates(get_grid(model))
            for ip = 1:mesh.npoin_linear
                mesh.x[ip] = node_coords[ip][1]
                mesh.y[ip] = node_coords[ip][2]
                mesh.z[ip] = node_coords[ip][3]
                mesh.ip2gip[ip] = point2ppoint[ip]
                # mesh.gip2owner[ip] = 1
                #@printf(f, " %.6f %.6f %.6f %d %d\n", mesh.x[ip],  mesh.y[ip], mesh.z[ip], ip, point2ppoint[ip])
            end
       #end #f
    end

    #
    # THE STRETCHUING MUST BE DONE BEFORE POPULATING WITH HIGH ORDER:
    #
    #=if (mesh.nsd > 2)
        if (inputs[:lstretch]) stretch_mesh_3D!(mesh, inputs, mesh.npoin_linear) end
    else
        if (inputs[:lstretch]) stretch_mesh!(mesh, inputs, mesh.npoin_linear) end
    end=#
    #
    # Add high-order points to edges, faces, and elements (volumes)
    #
    # initialize LGL struct and buyild Gauss-Lobatto-xxx points
    lgl = basis_structs_ξ_ω!(inputs[:interpolation_nodes], mesh.nop, backend)


    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ "; msg_rank = rank, suppress = mesh.msg_suppress)
    #
    # Edges
    #
    _amrt!("  mesh read: topology, cells, linear nodes")
    populate_conn_edge_el!(mesh, mesh.SD)
    add_high_order_nodes_edges!(mesh, lgl, mesh.SD, backend, edge2pedge)

    #
    # Faces
    #
    populate_conn_face_el!(mesh, mesh.SD)
    add_high_order_nodes_faces!(mesh, lgl, mesh.SD, face2pface)

    #
    # Volume
    #
    # NOTICE: in 2D we consider only edges. faces are the elements.
    #         
    add_high_order_nodes_volumes!(mesh, lgl, mesh.SD, elm2pelm)
    _amrt!("  mesh read: high-order nodes (edges, faces, volumes)")

    # DG writes mesh.x/mesh.y for all nelem*ngl^2 points directly in
    # add_high_order_nodes_2D_gmsh_dg! below; x_ho carries CG-numbered
    # points, so the copy is skipped under DiscGal.
    if !(inputs[:AD] == DiscGal() && mesh.nsd == 2)
        for ip = mesh.npoin_linear+1:mesh.npoin
            mesh.x[ip] = mesh.x_ho[ip]
            mesh.y[ip] = mesh.y_ho[ip]
            mesh.z[ip] = 0.0
            if (mesh.nsd > 2 || mesh.lmanifold)
                mesh.z[ip] = mesh.z_ho[ip]
            end
        end
    end

    # The high-order nodes above were interpolated on the straight-sided
    # element; on a shell that puts them on the chord, inside the sphere. Snap
    # them back out and fill (lon, lat). Nothing here runs for a flat grid.
    if mesh.lmanifold
        project_nodes_to_shell!(mesh, inputs)
        # Optionally slide the nodes along the shell onto a DIFFERENT
        # cube-face → sphere map (equiangular, conformal). Connectivity and the
        # panel decomposition are untouched; only where the nodes sit within
        # each panel changes. No-op unless :cubed_sphere_map is set.
        remap_cubed_sphere_nodes!(mesh, inputs)
    end

    # DG (DiscGal) numbering: must run after the CG builders (kept for side
    # effects) and BEFORE the extrema Allreduce below, the IPc/IPp mortar
    # lists, elem_to_edge, and the periodicity block — all consume connijk
    # or coordinates.
    if inputs[:AD] == DiscGal() && mesh.nsd == 2
        add_high_order_nodes_2D_gmsh_dg!(mesh, lgl, model)
    end

    mesh.xmax = MPI.Allreduce(maximum(mesh.x), MPI.MAX, comm)
    mesh.xmin = MPI.Allreduce(minimum(mesh.x), MPI.MIN, comm)
    mesh.ymax = MPI.Allreduce(maximum(mesh.y), MPI.MAX, comm)
    mesh.ymin = MPI.Allreduce(minimum(mesh.y), MPI.MIN, comm)
    if (mesh.nsd > 2)
        mesh.zmax = MPI.Allreduce(maximum(mesh.z), MPI.MAX, comm)
        mesh.zmin = MPI.Allreduce(minimum(mesh.z), MPI.MIN, comm)
    end

    _amrt!("  mesh read: coordinates, extents")
    gpelm_ghost    = KernelAbstractions.zeros(backend, TInt, 0)
    gpfacets_ghost = KernelAbstractions.zeros(backend, TInt, 0)
    gpfacets_owner = KernelAbstractions.zeros(backend, TInt, 0)
    gcelm_ghost    = KernelAbstractions.zeros(backend, TInt, 0)
    gcfacets_ghost = KernelAbstractions.zeros(backend, TInt, 0)
    gcfacets_owner = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.num_hanging_facets = num_hanging_facets
    pedge2edge = Dict(val => idx for (idx, val) in enumerate(edge2pedge))
    pface2face = Dict(val => idx for (idx, val) in enumerate(face2pface))
    pelm2elm = Dict(val => idx for (idx, val) in enumerate(elm2pelm))

    # non_conforming_facets arrays
    mesh.cip      = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.pip      = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.lfid     = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.half1    = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.half2    = KernelAbstractions.zeros(backend, TInt, 0)
    # non_conforming_facets arrays for own child facet, ghost parent facet 
    mesh.cip_pg   = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.lfid_pg  = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.half1_pg = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.half2_pg = KernelAbstractions.zeros(backend, TInt, 0)
    # non_conforming_facets arrays for ghost child facet, own parent facet
    mesh.pip_cg   = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.lfid_cg  = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.half1_cg = KernelAbstractions.zeros(backend, TInt, 0)
    mesh.half2_cg = KernelAbstractions.zeros(backend, TInt, 0)
    # mesh.non_conforming_facets = [KernelAbstractions.zeros(backend, TInt, 0, 0, 0, 0) for _ in 1:num_hanging_facets]
    if ladaptive == true
     
        cell_fecet_pids = get_faces(dtopology, mesh.nsd, mesh.nsd-1) #edge map from local to global numbering i.e. iedge_g = cell_edge_ids[1:NELEM][1:NEDGES_EL]
        facet_cell_pids = get_faces(dtopology, mesh.nsd-1, mesh.nsd) #edge map from local to global numbering i.e. iedge_g = cell_edge_ids[1:NELEM][1:NEDGES_EL]
        if mesh.nsd == 2
            offset = 4
            for idx in 1: num_hanging_facets
                cfacet = idx+num_regular_facets
                cid = facet_cell_pids[cfacet][1]
                pid, lfacetid, half = hanging_facet_glue[idx]

                if pid == -1
                    continue
                end

                pfacet = cell_fecet_pids[pid][lfacetid-offset]
                if (lfacetid == 7) || (lfacetid == 8)
                    half = 3-half
                end
                # own child facet, ghost parent facet 
                if (cfacet ∈ eg2peg) && (pfacet ∉ eg2peg)
                    # add ghost ip
                    gpid = local_to_global(elgids)[pid]
                    # push!(gpfacets_ghost, gfacet_p)
                    push!(gpelm_ghost, gpid)
                    push!(gpfacets_ghost, lfacetid - offset)
                    push!(gpfacets_owner, local_to_owner(edgids)[pfacet]-1)
                    pfacet = -pfacet
                    push!(mesh.non_conforming_facets_parents_ghost, [cid, lfacetid - offset, half])
                    continue
                end
                # ghost child facet, own parent facet
                if (cfacet ∉ eg2peg) && (pfacet ∈ eg2peg)
                    gcid = local_to_global(elgids)[cid]
                    push!(gcelm_ghost, gcid)
                    push!(gcfacets_ghost, lfacetid - offset)
                    # push!(gcfacets_ghost, gfacet_c)
                    push!(gcfacets_owner, local_to_owner(edgids)[cfacet]-1)
                    cfacet = -cfacet
                    push!(mesh.non_conforming_facets_children_ghost, [pid, lfacetid - offset, half])
                    continue
                end
                # ghost child facet, ghost parent facet
                if (cfacet ∉ eg2peg) && (pfacet ∉ eg2peg)
                    pfacet = -pfacet
                    cfacet = -cfacet
                    continue
                end
                # @info rank, cfacet, pfacet, [pid, lfacetid, half], gfacet_c, gfacet_p
                # mesh.non_conforming_facets[idx] = [cfacet, pfacet, lfacetid-offset, half]
                push!(mesh.non_conforming_facets, [cid, pid, lfacetid - offset, half])
            end
            # reorder mesh.non_conforming_facets_parents_ghost and mesh.non_conforming_facets_children_ghost in rank orders\
            sorted_idx = sortperm(gpfacets_owner)
            sort!(gpfacets_owner)
            gpelm_ghost    .= gpelm_ghost[sorted_idx]
            gpfacets_ghost .= gpfacets_ghost[sorted_idx]
            mesh.non_conforming_facets_parents_ghost .= mesh.non_conforming_facets_parents_ghost[sorted_idx]

            sorted_idx = sortperm(gcfacets_owner)
            sort!(gcfacets_owner)
            gcelm_ghost    .= gcelm_ghost[sorted_idx]
            gcfacets_ghost .= gcfacets_ghost[sorted_idx]
            mesh.non_conforming_facets_children_ghost .= mesh.non_conforming_facets_children_ghost[sorted_idx]
            ghost_p_or_c = 1
            mesh.pgip_ghost, mesh.pgip_owner = get_ghost_ips(gpelm_ghost, gpfacets_ghost, gpfacets_owner, mesh.connijk, pelm2elm, mesh.ip2gip, ngl, ghost_p_or_c, comm, mesh.SD)
            mesh.pgip_local = send_and_receive(mesh.pgip_ghost, mesh.pgip_owner, comm)[1]
            ghost_p_or_c = 2
            mesh.cgip_ghost, mesh.cgip_owner = get_ghost_ips(gcelm_ghost, gcfacets_ghost, gcfacets_owner, mesh.connijk, pelm2elm, mesh.ip2gip, ngl, ghost_p_or_c, comm, mesh.SD)
            mesh.cgip_local = send_and_receive(mesh.cgip_ghost, mesh.cgip_owner, comm)[1]
            mesh.q_local_c = KernelAbstractions.zeros(backend, TFloat, length(mesh.cgip_local))

            # create list of IP for ncf
            
            mesh.num_ncf    = length(mesh.non_conforming_facets)
            mesh.num_ncf_pg = length(mesh.non_conforming_facets_parents_ghost)
            mesh.num_ncf_cg = length(mesh.non_conforming_facets_children_ghost)

            mesh.IPc_list    = KernelAbstractions.zeros(backend, TInt, ngl, mesh.num_ncf)
            mesh.IPp_list    = KernelAbstractions.zeros(backend, TInt, ngl, mesh.num_ncf)
            mesh.IPc_list_pg = KernelAbstractions.zeros(backend, TInt, ngl, mesh.num_ncf_pg)
            mesh.IPp_list_cg = KernelAbstractions.zeros(backend, TInt, ngl, mesh.num_ncf_cg)

            for (idx,ncf) in enumerate(mesh.non_conforming_facets)
                cell_ip_child, cell_ip_parent, local_parent_facet_id, half = ncf
                if (local_parent_facet_id == 1)
                    m = ngl
                    n = 1:ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child, ngl, n], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, 1, n], :)
                elseif (local_parent_facet_id == 2)
                    m = 1
                    n = 1:ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child, 1, n], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, ngl, n], :)
                elseif (local_parent_facet_id == 3) 
                    m = 1:ngl
                    n = 1
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child, m, 1], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, m, ngl], :)
                elseif (local_parent_facet_id == 4)
                    m = 1:ngl
                    n = ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child, m, ngl], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, m, 1], :)
                end
            end

            for (idx,ncf) in enumerate(mesh.non_conforming_facets_parents_ghost)
                cell_ip_child, local_parent_facet_id, half = ncf
                if (local_parent_facet_id == 1)
                    m = ngl
                    n = 1:ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child, ngl, n], :)
                elseif (local_parent_facet_id == 2)
                    m = 1
                    n = 1:ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child, 1, n], :)
                elseif (local_parent_facet_id == 3) 
                    m = 1:ngl
                    n = 1
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child, m, 1], :)
                elseif (local_parent_facet_id == 4)
                    m = 1:ngl
                    n = ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child, m, ngl], :)
                end
            end

            for (idx,ncf) in enumerate(mesh.non_conforming_facets_children_ghost)
                cell_ip_parent, local_parent_facet_id, half = ncf
                if (local_parent_facet_id == 1)
                    m = ngl
                    n = 1:ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, 1, n], :)
                elseif (local_parent_facet_id == 2)
                    m = 1
                    n = 1:ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, ngl, n], :)
                elseif (local_parent_facet_id == 3) 
                    m = 1:ngl
                    n = 1
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, m, ngl], :)
                elseif (local_parent_facet_id == 4)
                    m = 1:ngl
                    n = ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, m, 1], :)
                end
            end

        elseif mesh.nsd == 3
            offset = 20
            n_hf_skipped = 0
            for idx in 1: num_hanging_facets
                half_1 = 0
                half_2 = 0
                cfacet     = idx+num_regular_facets
                cfacet = idx+num_regular_facets
                cid = facet_cell_pids[cfacet][1]
                pid, lfacetid, half = hanging_facet_glue[idx]
                if pid == -1
                    # gel_c = elm2pelm[cid]
                    # cx = sum(mesh.x[ip] for ip in mesh.connijk[cid,:,:,:]) / ngl^3
                    # cy = sum(mesh.y[ip] for ip in mesh.connijk[cid,:,:,:]) / ngl^3
                    # cz = sum(mesh.z[ip] for ip in mesh.connijk[cid,:,:,:]) / ngl^3
                    # println("[NCF-DBG] Rank $rank | hanging face idx=$idx skipped (pid=-1): cid=$cid gel=$gel_c  lfacetid=$lfacetid  half=$half  elem_centroid=($(round(cx;digits=3)), $(round(cy;digits=3)), $(round(cz;digits=3)))")
                    n_hf_skipped += 1
                    continue
                end
                
                pfacet     = cell_fecet_pids[pid][lfacetid-offset]
                gfacet_p   = local_to_global(fgids)[pfacet]
                gfacet_c   = local_to_global(fgids)[cfacet]
                if (lfacetid-offset == 1) || (lfacetid-offset == 2) 
                    if half == 1
                        half_1 = 1; half_2 = 2
                    elseif half == 2
                        half_1 = 2; half_2 = 2
                    elseif half == 3
                        half_1 = 1; half_2 = 1
                    elseif half == 4
                        half_1 = 2; half_2 = 1
                    end
                elseif (lfacetid-offset == 3) || (lfacetid-offset == 4) 
                    if half == 1
                        half_1 = 1; half_2 = 2
                    elseif half == 2
                        half_1 = 2; half_2 = 2
                    elseif half == 3
                        half_1 = 1; half_2 = 1
                    elseif half == 4
                        half_1 = 2; half_2 = 1
                    end
                elseif (lfacetid-offset == 5) || (lfacetid-offset == 6)
                    if half == 1
                        half_1 = 2; half_2 = 2
                    elseif half == 2
                        half_1 = 2; half_2 = 1
                    elseif half == 3
                        half_1 = 1; half_2 = 2
                    elseif half == 4
                        half_1 = 1; half_2 = 1
                    end
                end
                # own child facet, ghost parent facet 
                if (cfacet ∈ f2pf) && (pfacet ∉ f2pf)
                    # add ghost ip
                    gpid = local_to_global(elgids)[pid]
                    # push!(gpfacets_ghost, gfacet_p)
                    push!(gpelm_ghost, gpid)
                    push!(gpfacets_ghost, lfacetid - offset)
                    push!(gpfacets_owner, local_to_owner(fgids)[pfacet]-1)
                    pfacet = -pfacet
                    push!(mesh.non_conforming_facets_parents_ghost, [cid, lfacetid - offset, half_1, half_2])
                    push!(mesh.cip_pg, cid)
                    push!(mesh.lfid_pg, lfacetid - offset)
                    push!(mesh.half1_pg, half_1)
                    push!(mesh.half2_pg, half_2)
                    continue
                end
                # ghost child facet, own parent facet
                if (cfacet ∉ f2pf) && (pfacet ∈ f2pf)
                    gcid = local_to_global(elgids)[cid]
                    push!(gcelm_ghost, gcid)
                    push!(gcfacets_ghost, lfacetid - offset)
                    # push!(gcfacets_ghost, gfacet_c)
                    push!(gcfacets_owner, local_to_owner(fgids)[cfacet]-1)
                    cfacet = -cfacet
                    push!(mesh.non_conforming_facets_children_ghost, [pid, lfacetid - offset, half_1, half_2])
                    push!(mesh.pip_cg, pid)
                    push!(mesh.lfid_cg, lfacetid - offset)
                    push!(mesh.half1_cg, half_1)
                    push!(mesh.half2_cg, half_2)
                    continue
                end
                # ghost child facet, ghost parent facet
                if (cfacet ∉ f2pf) && (pfacet ∉ f2pf)
                    pfacet = -pfacet
                    cfacet = -cfacet
                    continue
                end
                push!(mesh.non_conforming_facets, [cid, pid, lfacetid - offset, half_1, half_2])
                push!(mesh.cip, cid)
                push!(mesh.pip, pid)
                push!(mesh.lfid, lfacetid - offset)
                push!(mesh.half1, half_1)
                push!(mesh.half2, half_2)
                
            end
            mesh.num_ncf    = length(mesh.cip)
            mesh.num_ncf_pg = length(mesh.cip_pg)
            mesh.num_ncf_cg = length(mesh.pip_cg)

            # reorder mesh.non_conforming_facets_parents_ghost and mesh.non_conforming_facets_children_ghost in rank orders\
            sorted_idx = sortperm(gpfacets_owner)
            sort!(gpfacets_owner)
            gpelm_ghost    .= gpelm_ghost[sorted_idx]
            gpfacets_ghost .= gpfacets_ghost[sorted_idx]
            mesh.non_conforming_facets_parents_ghost .= mesh.non_conforming_facets_parents_ghost[sorted_idx]

            sorted_idx = sortperm(gcfacets_owner)
            sort!(gcfacets_owner)
            gcelm_ghost    .= gcelm_ghost[sorted_idx]
            gcfacets_ghost .= gcfacets_ghost[sorted_idx]
            mesh.non_conforming_facets_children_ghost .= mesh.non_conforming_facets_children_ghost[sorted_idx]
            # @info "edge2pedge", rank, edge2pedge
            ghost_p_or_c = 1
            mesh.pgip_ghost, mesh.pgip_owner = get_ghost_ips(gpelm_ghost, gpfacets_ghost, gpfacets_owner, mesh.connijk, pelm2elm, mesh.ip2gip, ngl, ghost_p_or_c, comm, mesh.SD)
            mesh.pgip_local = send_and_receive(mesh.pgip_ghost, mesh.pgip_owner, comm)[1]
            ghost_p_or_c = 2
            mesh.cgip_ghost, mesh.cgip_owner = get_ghost_ips(gcelm_ghost, gcfacets_ghost, gcfacets_owner, mesh.connijk, pelm2elm, mesh.ip2gip, ngl, ghost_p_or_c, comm, mesh.SD)
            mesh.cgip_local = send_and_receive(mesh.cgip_ghost, mesh.cgip_owner, comm)[1]
            mesh.q_local_c = KernelAbstractions.zeros(backend, TFloat, length(mesh.cgip_local))
            
            # create list of IP for ncf
            
            ngl2 = ngl * ngl
            mesh.IPc_list    = KernelAbstractions.zeros(backend, TInt, ngl2, mesh.num_ncf)
            mesh.IPp_list    = KernelAbstractions.zeros(backend, TInt, ngl2, mesh.num_ncf)
            mesh.IPc_list_pg = KernelAbstractions.zeros(backend, TInt, ngl2, mesh.num_ncf_pg)
            mesh.IPp_list_cg = KernelAbstractions.zeros(backend, TInt, ngl2, mesh.num_ncf_cg)
            for (idx,ncf) in enumerate(mesh.non_conforming_facets)
                cell_ip_child, cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
                if (local_parent_facet_id == 1) # front
                    l = 1:ngl; m = ngl; n = 1:ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, ngl, n], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, 1,   n], :)
                elseif (local_parent_facet_id == 2) # back
                    l = 1:ngl; m = 1; n = 1:ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, 1,   n], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, ngl, n], :)
                elseif (local_parent_facet_id == 3) # bottom
                    l = 1:ngl; m = 1:ngl; n = ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, m, ngl], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, m, 1  ], :)
                elseif (local_parent_facet_id == 4) # top
                    l = 1:ngl; m = 1:ngl; n = 1
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, m, 1  ], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, m, ngl], :)
                elseif (local_parent_facet_id == 5) # right
                    l = 1; m = 1:ngl; n = 1:ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child,  1,   m, n], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, ngl, m, n], :)
                elseif (local_parent_facet_id == 6) # left
                    l = ngl; m = 1:ngl; n = 1:ngl
                    mesh.IPc_list[:,idx] .= reshape(mesh.connijk[cell_ip_child,  ngl, m, n], :)
                    mesh.IPp_list[:,idx] .= reshape(mesh.connijk[cell_ip_parent, 1,   m, n], :)
                end
            end

            for (idx,ncf) in enumerate(mesh.non_conforming_facets_parents_ghost)
                cell_ip_child, local_parent_facet_id, half_1, half_2 = ncf
                if (local_parent_facet_id == 1) # front
                    l = 1:ngl; m = ngl; n = 1:ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, ngl, n], :)
                elseif (local_parent_facet_id == 2) # back
                    l = 1:ngl; m = 1; n = 1:ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, 1,   n], :)
                elseif (local_parent_facet_id == 3) # bottom
                    l = 1:ngl; m = 1:ngl; n = ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, m, ngl], :)
                elseif (local_parent_facet_id == 4) # top
                    l = 1:ngl; m = 1:ngl; n = 1
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child,  l, m, 1  ], :)
                elseif (local_parent_facet_id == 5) # right
                    l = 1; m = 1:ngl; n = 1:ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child,  1,   m, n], :)
                elseif (local_parent_facet_id == 6) # left
                    l = ngl; m = 1:ngl; n = 1:ngl
                    mesh.IPc_list_pg[:,idx] .= reshape(mesh.connijk[cell_ip_child,  ngl, m, n], :)
                end
            end

            for (idx,ncf) in enumerate(mesh.non_conforming_facets_children_ghost)
                cell_ip_parent, local_parent_facet_id, half_1, half_2 = ncf
                if (local_parent_facet_id == 1) # front
                    l = 1:ngl; m = ngl; n = 1:ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, 1,   n], :)
                elseif (local_parent_facet_id == 2) # back
                    l = 1:ngl; m = 1; n = 1:ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, ngl, n], :)
                elseif (local_parent_facet_id == 3) # bottom
                    l = 1:ngl; m = 1:ngl; n = ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, m, 1  ], :)
                elseif (local_parent_facet_id == 4) # top
                    l = 1:ngl; m = 1:ngl; n = 1
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, l, m, ngl], :)
                elseif (local_parent_facet_id == 5) # right
                    l = 1; m = 1:ngl; n = 1:ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, ngl, m, n], :)
                elseif (local_parent_facet_id == 6) # left
                    l = ngl; m = 1:ngl; n = 1:ngl
                    mesh.IPp_list_cg[:,idx] .= reshape(mesh.connijk[cell_ip_parent, 1,   m, n], :)
                end
            end
        end
    end




    _amrt!("  mesh read: nc facets, ghost parents/children")
    mesh.gnpoin    = MPI.Allreduce(maximum(mesh.ip2gip), MPI.MAX, comm)
    mesh.gip2owner = find_gip_owner(mesh.ip2gip)
    _amrt!("  mesh read: point owners (find_gip_owner)")
    mesh.gip2ip    = KernelAbstractions.zeros(backend, TInt, mesh.gnpoin)


    for (ip, gip) in enumerate(mesh.ip2gip)
        mesh.gip2ip[gip] = ip
    end
    #
    # Natively periodic model? When the gmsh file carries Periodic constraints,
    # the topology glues each pair of matching boundary vertices while the grid
    # keeps both sides' nodes, so the grid has more nodes than the topology has
    # vertices -- the same test GridapP4est uses to build a periodic forest. A
    # mesh whose periodicity is carried by boundary tags alone has equal counts.
    #
    n_grid_nodes    = length(get_node_coordinates(get_grid(model)))
    n_topo_verts    = num_faces(model, 0)
    native_periodic = n_grid_nodes != n_topo_verts
    if inputs[:AD] == DiscGal()
        println_rank(" # Natively periodic model: $(native_periodic) ($(n_grid_nodes) grid nodes, $(n_topo_verts) topology vertices)"; msg_rank = rank, suppress = false)
    elseif native_periodic && mesh.nsd == 2
        # The continuous paths size their vertex-coordinate fill by the
        # topology vertex count while indexing grid node ids, and then merge
        # periodic partners by coordinate -- neither is right on a model whose
        # wrap is already glued. Only the DG path reads such a model correctly.
        error("mod_mesh_read_gmsh!: the mesh carries gmsh Periodic constraints ($(n_grid_nodes) grid nodes, $(n_topo_verts) topology vertices), which only :AD => DiscGal() supports in 2D; use a periodic mesh with boundary tags only for ContGal() or FD()")
    end

    #----------------------------------------------------------------------
    # Extract boundary edges and faces nodes:
    #----------------------------------------------------------------------
    #
    # Bdy edges
    #
    if mesh.nsd == 2
        # isboundary_edge = compute_isboundary_face(topology, EDGE_flg)
        _amrt!("  mesh read: nc facets, ghosts")
        isboundary_edge = fill(false, mesh.nedges)  
        
        #
        # Get labels contained in the current GMSH grid:
        #
        n_semi_inf = 0
        labels = get_face_labeling(model)
        # @info rank, labels.tag_to_name
        for ilabel in labels.tag_to_name
            edges_to_tag  = get_face_tag_index(labels,ilabel,EDGE_flg)
            idx_edges = findall( x -> x == 1, edges_to_tag)
            #    
            # Tag the boundary edge with its type as defined in the user-provided GMSH file:
            #
            for idx in idx_edges
                mesh.edge_type[idx] = ilabel
                isboundary_edge[idx] = true
            end
            # @info mesh.edge_type
        end
        iedge_bdy = 1
        for iedge = 1:mesh.nedges #total nedges
            
            #mesh.edge_in_elem[iedge] = mesh.facet_cell_ids[iedge]
            # @info "iedge ", iedge, " belongs to element ", mesh.facet_cell_ids[iedge] #mesh.edge_in_elem[iedge]
            #  for igl = 1:mesh.ngl
            #         @info "iedge " , iedge, " has points ", mesh.poin_in_edge[iedge, igl]
            #  end
            
            
            if isboundary_edge[iedge] == true
                # if rank == 1
                #     @info mesh.x[mesh.poin_in_edge[iedge, 1]], mesh.y[mesh.poin_in_edge[iedge, 1]]
                # end
                for igl = 1:mesh.ngl
                    mesh.poin_in_bdy_edge[iedge_bdy, igl] = mesh.poin_in_edge[iedge, igl]
                    mesh.bdy_edge_type[iedge_bdy]         = mesh.edge_type[iedge]
                    # 2D treats "periodicy" and "periodicz" as synonyms for the
                    # second periodic direction. The legacy code paths
                    # (restructure4periodicity_2D, BCs.jl, …) only recognise
                    # "periodicz" — gmsh meshes that label y-edges as
                    # "periodicy" were silently skipped, showing up as a
                    # broken top/bottom periodicity in 2D KH. Remap at the
                    # source so every downstream check still sees just
                    # "periodicz".
                    if mesh.nsd == 2 && mesh.bdy_edge_type[iedge_bdy] == "periodicy"
                        mesh.bdy_edge_type[iedge_bdy] = "periodicz"
                    end
                    mesh.bdy_edge_in_elem[iedge_bdy]      = mesh.facet_cell_ids[iedge][1]
                end
                if (mesh.bdy_edge_type[iedge_bdy] == "Laguerre")
                    n_semi_inf += 1
                end
                iedge_bdy += 1
            end
        end

        # DG (DiscGal): poin_in_bdy_edge was just copied from poin_in_edge,
        # which the CG edge builder filled with shared-node (CG) point ids.
        # Under the duplicated-DOF DG numbering, mesh.x/y are DG-sized, so
        # those ids index arbitrary DG nodes — every consumer of this list
        # (elem_to_edge, DSS_global_normals!, BCs.jl, the periodic-NCF
        # detector) would read wrong coordinates with no error. Rebuild the
        # list from the owning element's connijk slice: a boundary edge has
        # exactly one owner (bdy_edge_in_elem, topology-derived), and its
        # nodes are one of the four edge slices of that element. The slice is
        # chosen by matching its endpoints to the edge's two Gridap vertices,
        # and ordered as CG orders it (k=1 at conn_unique_edges[iedge][1]) so
        # no downstream convention changes.
        if inputs[:AD] == DiscGal()
            # On a natively periodic model the periodic-tagged edges are not
            # domain boundaries: each is a face across the wrap with a cell on
            # either side, or, on an adapted mesh, part of a non-conforming face
            # across it. Boundary edges are selected by physical tag, so those
            # edges are listed above. Remove them before anything reads the
            # list, so every consumer sees only real boundaries. Order is kept
            # and isboundary_edge cleared for each removed edge, so the rebuild
            # below walks the kept edges in the same order as the arrays.
            is_periodic_tag(t) = t !== nothing && startswith(String(t), "periodic")
            if native_periodic
                bdy_iedge = findall(isboundary_edge)
                length(bdy_iedge) == mesh.nedges_bdy ||
                    error("DG native periodicity: $(length(bdy_iedge)) tagged edges but nedges_bdy = $(mesh.nedges_bdy)")
                keep = [k for k = 1:mesh.nedges_bdy if !is_periodic_tag(mesh.bdy_edge_type[k])]
                for k = 1:mesh.nedges_bdy
                    is_periodic_tag(mesh.bdy_edge_type[k]) && (isboundary_edge[bdy_iedge[k]] = false)
                end
                n_bdy_before = mesh.nedges_bdy
                mesh.bdy_edge_in_elem          = mesh.bdy_edge_in_elem[keep]
                mesh.poin_in_bdy_edge          = mesh.poin_in_bdy_edge[keep, :]
                mesh.internal_poin_in_bdy_edge = mesh.internal_poin_in_bdy_edge[keep, :]
                mesh.bdy_edge_type             = mesh.bdy_edge_type[keep]
                mesh.bdy_edge_type_id          = mesh.bdy_edge_type_id[keep]
                mesh.nedges_bdy                = length(keep)
                mesh.nedges_int                = mesh.nedges - mesh.nedges_bdy
                println_rank(" # DG native periodicity: boundary-edge list $(n_bdy_before) -> $(mesh.nedges_bdy) (periodic-tagged edges are faces across the wrap)"; msg_rank = rank, suppress = false)
            elseif ladaptive && any(is_periodic_tag, mesh.bdy_edge_type)
                # A periodic edge carried by boundary tags alone is a domain
                # boundary to the forest: no 2:1 balance and no hanging-face
                # glue are built across it, so the first refinement next to the
                # wrap leaves a non-conforming periodic face nothing can couple.
                # DG adaptivity on a periodic domain needs the periodicity in
                # the mesh itself (gmsh Periodic constraints, points at z = 0).
                error("mod_mesh_read_gmsh!: DG adaptivity on a periodic mesh whose periodicity is carried by boundary tags only; regenerate the mesh with gmsh Periodic constraints (points at z = 0) so the forest treats the wrap as a neighbor, or run without :lamr/:lpreadapt")
            end
            node_coords = get_node_coordinates(get_grid(model))
            ngl_dg = mesh.ngl

            dg_slice_ip(e, lfid, k) = lfid == 1 ? mesh.connijk[e, 1,      k] :
                                      lfid == 2 ? mesh.connijk[e, ngl_dg, k] :
                                      lfid == 3 ? mesh.connijk[e, k,      1] :
                                                  mesh.connijk[e, k, ngl_dg]

            n_bdy_dg = 0
            iedge_bdy = 1
            for iedge = 1:mesh.nedges
                isboundary_edge[iedge] || continue

                e  = mesh.bdy_edge_in_elem[iedge_bdy]
                v1 = mesh.conn_unique_edges[iedge][1]
                v2 = mesh.conn_unique_edges[iedge][2]
                x1, y1 = node_coords[v1][1], node_coords[v1][2]
                x2, y2 = node_coords[v2][1], node_coords[v2][2]
                tol = 1.0e-8 * hypot(x2 - x1, y2 - y1)

                found = 0
                rev   = false
                for lf = 1:4
                    ipa = dg_slice_ip(e, lf, 1)
                    ipb = dg_slice_ip(e, lf, ngl_dg)
                    fwd = abs(mesh.x[ipa] - x1) <= tol && abs(mesh.y[ipa] - y1) <= tol &&
                          abs(mesh.x[ipb] - x2) <= tol && abs(mesh.y[ipb] - y2) <= tol
                    bwd = abs(mesh.x[ipa] - x2) <= tol && abs(mesh.y[ipa] - y2) <= tol &&
                          abs(mesh.x[ipb] - x1) <= tol && abs(mesh.y[ipb] - y1) <= tol
                    if fwd || bwd
                        found = lf
                        rev   = bwd
                        break
                    end
                end
                found == 0 && error("DG boundary-edge rebuild: no connijk slice of element $e matches boundary edge $iedge (bdy $iedge_bdy) with vertices ($x1,$y1)-($x2,$y2)")

                for igl = 1:ngl_dg
                    k = rev ? ngl_dg - igl + 1 : igl
                    mesh.poin_in_bdy_edge[iedge_bdy, igl] = dg_slice_ip(e, found, k)
                end
                n_bdy_dg  += 1
                iedge_bdy += 1
            end
            println_rank(" # DG boundary-edge lists rebuilt from connijk: $(n_bdy_dg) edges"; msg_rank = rank, suppress = mesh.msg_suppress)
        end

        # PERF: elem_to_edge by hash lookup, not by scanning.
        #
        # This used to be, for every one of the nelem*ngl^2 element nodes:
        # `ip in mesh.poin_in_bdy_edge` — a linear scan of the WHOLE
        # (nedges_bdy x ngl) matrix, paid in full even when the answer is false
        # — and then a second scan of the same matrix to find the match. Cost
        # nelem*ngl^2*nedges_bdy*ngl, i.e. quadratic in the grid size.
        #
        # Measured on the cubed sphere at nop=5: ~3e8 operations at 10 elements
        # per panel (seconds), ~2.5e10 at 30 per panel — which is the "hang"
        # after "spherical shell R = ..." with no further output. 
        #
        # Same answer, built by walking the boundary edges ONCE into a
        # (node, element) -> (edge, position) map. The tie-breaking of the old
        # code is preserved exactly: the `while` stopped at the FIRST iedge that
        # matched, while the inner `for i1` ran to completion and so kept the
        # LAST matching i1 within that edge.
        _e2e = Dict{Tuple{TInt,TInt},Tuple{TInt,TInt}}()
        for iedge = 1:mesh.nedges_bdy
            e1 = mesh.bdy_edge_in_elem[iedge]
            for i1 = 1:mesh.ngl
                k = (mesh.poin_in_bdy_edge[iedge, i1], e1)
                prev = get(_e2e, k, nothing)
                # unseen, or still on the same edge -> later i1 wins, as before
                (prev === nothing || prev[1] == iedge) && (_e2e[k] = (iedge, i1))
            end
        end
        for e = 1:mesh.nelem
            for j = 1:mesh.ngl
                for i = 1:mesh.ngl
                    hit = get(_e2e, (mesh.connijk[e, i, j], e), nothing)
                    if hit !== nothing
                        mesh.elem_to_edge[e,i,j,1] = hit[1]
                        mesh.elem_to_edge[e,i,j,2] = hit[2]
                    end
                end
            end
        end

        n_semi_infg = MPI.Allreduce(n_semi_inf, MPI.SUM, comm)
        if (n_semi_infg > 0) 
            mesh.lLaguerre = true
        end
        # build mesh data structs for Laguerre semi-infinite elements
        if (mesh.lLaguerre && n_semi_inf > 0)
            mesh.gip2ip = KernelAbstractions.zeros(backend, TInt, mesh.gnpoin + n_semi_infg*(mesh.ngl-1)*(mesh.ngr-1)+mesh.ngr-1)
            ip2gip_new = KernelAbstractions.zeros(backend, TInt, mesh.npoin + n_semi_inf*(mesh.ngl-1)*(mesh.ngr-1)+mesh.ngr-1)
            ip2gip_new[1:mesh.npoin] .= mesh.ip2gip[:]
            gr = basis_structs_ξ_ω!(LGR(), mesh.ngr-1,inputs[:laguerre_beta],backend) 
            factorx = inputs[:xfac_laguerre]#0.1
            factory = inputs[:yfac_laguerre]#0.025
            mesh.connijk_lag = KernelAbstractions.zeros(backend, TInt, Int64(n_semi_inf), Int64(mesh.ngl), Int64(mesh.ngr),1)
            bdy_normals = zeros(n_semi_inf, 2)
            bdy_tangents = zeros(n_semi_inf, 2)
            e_iter = 1
            iter = mesh.npoin + 1
            x_new = KernelAbstractions.zeros(backend, TFloat, mesh.npoin + n_semi_inf*(mesh.ngl-1)*(mesh.ngr-1)+mesh.ngr-1)
            y_new = KernelAbstractions.zeros(backend, TFloat, mesh.npoin + n_semi_inf*(mesh.ngl-1)*(mesh.ngr-1)+mesh.ngr-1)
            x_new[1:mesh.npoin] .= mesh.x[:]
            y_new[1:mesh.npoin] .= mesh.y[:]
            for iedge = 1:size(mesh.bdy_edge_type,1)
                if (mesh.bdy_edge_type[iedge] == "Laguerre") 
                    iel = mesh.bdy_edge_in_elem[iedge]
                    #find tangent and normal vectors to the boundary
                    ip = mesh.poin_in_bdy_edge[iedge,1]
                    ip1 = mesh.poin_in_bdy_edge[iedge,2]
                    ipend = mesh.poin_in_bdy_edge[iedge,mesh.ngl]
                    #tangent vector 
                    x = mesh.x[ip]
                    x1 = mesh.x[ip1]
                    y = mesh.y[ip]
                    y1 = mesh.y[ip1]
                    xend = mesh.x[ipend]
                    yend = mesh.y[ipend]
                    tan = [x-x1, y-y1]
                    # deduce normal vector components
                    if (tan[2] > 1e-7)
                        x2 = 1.0
                        y2 = -x2*tan[1]/tan[2]
                    else
                        y2 = 1.0
                        x2 = -y2*tan[2]/tan[1]
                    end
                    nor = [x2,y2]
                    # generate unit versions of tangent and normal vectors
                    modu = sqrt(tan[1]^2+tan[2]^2)
                    tan = tan * (1/modu)
                    modu = sqrt(nor[1]^2+nor[2]^2)
                    nor = nor * (1/modu)
                    #make sure normal is outward facing
                    l = 1
                    m = 1
                    l1 = 1
                    m1 = 1
                    for ii=1:mesh.ngl
                        for jj=1:mesh.ngl
                            if (mesh.connijk[iel,ii,jj] == ip)
                                l=ii
                                m=jj
                            end
                            if (mesh.connijk[iel,ii,jj] == ip1)
                                l1 = ii
                                m1 = jj
                            end
                        end
                    end
                    if (l == l1)
                        ip2 = mesh.connijk[iel,3,m]
                    else
                        ip2 = mesh.connijk[iel,l,3]
                    end
                    v = [mesh.x[ip2]-x, mesh.y[ip2]-y]
                    if (dot(v,nor) > 0.0)
                        nor .= -nor
                    end
                    
                    bdy_normals[e_iter,:] .= nor
                    bdy_tangents[e_iter,:] .= tan
                    # Global ids of the layer nodes: edge `ord` (counted from the low
                    # end of the face) owns the columns i' = 1..ngl, i' running in
                    # the INCREASING coordinate along the face, so that its column
                    # i' = ngl and column i' = 1 of edge ord+1 (the same nodes) get
                    # the same ids. With i in the edge's own node order, an edge
                    # running towards decreasing coordinate gave its non-shared
                    # columns the ids of another edge's columns: unrelated nodes were
                    # then summed by the global (MPI) assembly, even in serial.
                    if (dot(tan,[1,0]) == 0)
                        ord = Int64(round((max(y,yend)-mesh.ymin)/abs(y-yend)))
                        ascending = y < yend
                    else
                        ord = Int64(round((max(x,xend)-mesh.xmin)/abs(x-xend)))
                        ascending = x < xend
                    end
                    
                    for i=1:mesh.ngl
                        ip = mesh.poin_in_bdy_edge[iedge,i]
                        mesh.connijk_lag[e_iter,i,1] = ip
                        ia = ascending ? i : mesh.ngl + 1 - i
                        for j=2:mesh.ngr
                            gip = Int64(mesh.gnpoin + (ord-1)*(mesh.ngl-1)*(mesh.ngr-1) + (mesh.ngr-1)*(ia-1) + j-1)
			    #@info ord, gip, mesh.gnpoin, x, xend, mesh.xmax, mesh.xmin
                            if (inputs[:xscale]==1.0)
                                x_temp = mesh.x[ip] + nor[1]*gr.ξ[j]*factorx
                            else
                                x_temp = mesh.x[ip] + nor[1]*gr.ξ[j]*factorx/(inputs[:xscale] * 0.5)
			    end
                            if (inputs[:yscale] == 1.0)
			                    y_temp = mesh.y[ip] + nor[2]*gr.ξ[j]*factory
			                else 
                                y_temp = mesh.y[ip] + nor[2]*gr.ξ[j]*factory/(inputs[:yscale] * 0.5)
                            end
			                matched = 0
                            if (i == mesh.ngl || i == 1)
                                iter_end = 0
                                while (matched == 0 && iter_end == 0)
                                    for e_check = 1:n_semi_inf
                                        for i_check =1:mesh.ngl
                                            for j_check =1:mesh.ngr
                                                ip_check = mesh.connijk_lag[e_check,i_check,j_check]
                                                if (ip_check != 0.0 && e_check != e_iter)
                                                    if (AlmostEqual(x_temp,x_new[ip_check]) && AlmostEqual(y_temp,y_new[ip_check]))
                                                        mesh.connijk_lag[e_iter,i,j] = ip_check
                                                        matched = 1
                                                    end
                                                end
                                            end
                                        end 
                                    end
                                    iter_end = 1
                                end    
                            else
                                x_new[iter] = x_temp#mesh.x[ip] + nor[1]*gr.ξ[j]*factorx
                                y_new[iter] = y_temp#mesh.y[ip] + nor[2]*gr.ξ[j]*factory
                                ip2gip_new[iter] = gip
                                mesh.connijk_lag[e_iter,i,j] = iter
                                mesh.gip2ip[gip] = iter
                                iter += 1
                                matched = 1
                                
                            end
                            if (matched == 0)
                                x_new[iter] = x_temp#mesh.x[ip] + nor[1]*gr.ξ[j]*factorx
                                y_new[iter] = y_temp#mesh.y[ip] + nor[2]*gr.ξ[j]*factory
                                ip2gip_new[iter] = gip
                                mesh.connijk_lag[e_iter,i,j] = iter
                                mesh.gip2ip[gip] = iter
                                iter += 1 
                            end
                            
                            #@info nor[1],nor[2],x_new[iter],y_new[iter], mesh.x[ip],mesh.y[ip]
                        end
                    end
                    e_iter += 1
                end
            end
            #@info mesh.npoin, iter - 1, mesh.ngr, n_semi_inf, e_iter - 1
            mesh.npoin_original = mesh.npoin
            mesh.npoin = iter -1
            mesh.gnpoin += n_semi_infg*(mesh.ngl-1)*(mesh.ngr-1)
            mesh.x = x_new
            mesh.y = y_new
            mesh.ip2gip = ip2gip_new
            mesh.z = KernelAbstractions.zeros(backend, TFloat, mesh.npoin)
           # mesh.nelem_semi_inf = n_semi_inf
        end
        if (mesh.lLaguerre)
            mesh.nelem_semi_inf = n_semi_inf
            mesh.gip2owner = find_gip_owner(mesh.ip2gip)
            for (ip, gip) in enumerate(mesh.ip2gip)
                mesh.gip2ip[gip] = ip
            end
            mesh.gnpoin    = MPI.Allreduce(maximum(mesh.ip2gip), MPI.MAX, comm)
            
        end
    elseif mesh.nsd > 2
        # isboundary_face = compute_isboundary_face(topology, FACE_flg)
        _amrt!("  mesh read: global point map")
        isboundary_face = fill(false, mesh.nfaces)
        # boundary_faces  = findall(x -> size(x,1) == 1, mesh.facet_cell_ids)
        # isboundary_face[boundary_faces] .= true
        #
        # Get labels contained in the current GMSH grid:
        #
        labels = get_face_labeling(model)
        # @info labels.tag_to_name, labels.tag_to_entities, labels.d_to_dface_to_entity
        for ilabel in labels.tag_to_name
            if ilabel == "internal"
                continue
            end
            faces_to_tag  = get_face_tag_index(labels,ilabel,FACE_flg)
            # @info "faces_to_tag", faces_to_tag
            idx_faces = findall( x -> x == 1, faces_to_tag)
            #    
            # Tag the boundary face with its type as defined in the user-provided GMSH file:
            #
            for idx in idx_faces
                mesh.face_type[idx]  = ilabel
                isboundary_face[idx] = true
            end
        end
        get_bdy_poin_in_face_on_edges!(mesh, @view(isboundary_face[:]), mesh.SD)

        #debug code: comment after fix
        #= After loading the mesh
        for (name, surfaces) in mesh.face_sets
            println("Physical surface: $name")
            for surf_id in surfaces
                n_adjacent = size(mesh.facet_cell_ids[surf_id], 1)
                if n_adjacent != 1
                    println("  ERROR: Surface $surf_id has $n_adjacent adjacent cells!")
                    # Print coordinates to identify which surface this is
                    coords = mesh.node_coords[mesh.facet_nodes[surf_id], :]
                    println("  Coordinates: ", extrema(coords, dims=1))
                end
            end
        end=#
        
        # @info isboundary_face
        iface_bdy = 1
        for iface in findall(x -> x == true, isboundary_face) #total nedges
            # if isboundary_face[iface] == true
            mesh.bdy_face_type[iface_bdy] = mesh.face_type[iface]
            mesh.bdy_face_in_elem[iface_bdy] = mesh.facet_cell_ids[iface][1]
                for igl = 1:mesh.ngl
                    for jgl = 1:mesh.ngl
                        mesh.poin_in_bdy_face[iface_bdy, igl,jgl] = mesh.poin_in_face[iface, igl,jgl]
                        if (size(mesh.facet_cell_ids[iface],1) ≠ 1)
                            s = """
                            Check boundary elements! size(mesh.facet_cell_ids[iface],1) ≠ 1 
                                """
                            @info iface_bdy, mesh.face_type[iface], mesh.x[mesh.poin_in_face[iface, igl,jgl]], mesh.y[mesh.poin_in_face[iface, igl,jgl]], mesh.z[mesh.poin_in_face[iface, igl,jgl]]
                            @error s
                        end
                        # @info "face point number", mesh.poin_in_face[iface,igl,jgl],iface,igl,jgl
                    end
                end
                iface_bdy += 1
            # end
        end
        
        # PERF: elem_to_face by hash lookup, not by scanning. The 3D twin of the
        # elem_to_edge rewrite in the mesh.nsd == 2 branch above, and the worse
        # of the two: `ip in mesh.poin_in_bdy_face` scans the whole
        # (nfaces_bdy x ngl x ngl) array for every one of the nelem*ngl^3
        # element nodes — paid in full even when the answer is false — and the
        # `while` then scans it again. That is nelem*ngl^3*nfaces_bdy*ngl^2, so
        # ngl^5 sits inside the element loop.
        #
        # For CompEuler/3d at nop=4 (ngl=5) on hexa_TFI_10x10x10 that is
        # 1000*125*600*25 ~ 1.9e9 operations for a 1000-element grid; it is what
        # makes a large 3D read appear to hang after the spectral-node stage.
        #
        # Same answer, built by walking the boundary faces ONCE into a
        # (node, element) -> (face, i, j) map. The old tie-breaking is preserved
        # exactly: the `while` stopped at the FIRST iface that matched, while the
        # inner j1/i1 loops ran to completion, so the LAST matching (i1, j1) in
        # j1-outer/i1-inner order won.
        _elem_to_face_3d!(mesh.elem_to_face, mesh.connijk, mesh.poin_in_bdy_face, mesh.bdy_face_in_elem,
                          Int(mesh.nfaces_bdy), Int(mesh.nelem), Int(mesh.ngl))
        ## generate element to face point mapping
        #=for iface =1:mesh.nfaces_bdy
            for i=1:mesh.ngl
                for j=1:mesh.ngl
                    ip = mesh.poin_in_bdy_face[iface,i,j]
                    @info "bdy points coords", mesh.x[ip],mesh.y[ip],mesh.z[ip]
                end
            end
        end=#
    end

    #----------------------------------------------------------------------
    # END Extract boundary edges and faces nodes
    #----------------------------------------------------------------------

    _amrt!("  mesh read: boundary faces")
    #----------------------------------------------------------------------
    # periodicity_restructure for MPI
    #----------------------------------------------------------------------

    mesh.el2gel    = copy(elm2pelm)
    mesh.el2sib    = copy(elm2pelm)

    # Assign all children from the same parent the same el2sib (parent's global ID).
    # el2sib is kept separate from el2gel (periodicity) so that the two assemble_mpi!
    # passes can use different operators: refine must NOT propagate across siblings.
    if ladaptive == true
        if isnothing(adapt_flags)
            # Initial adaptive mesh from scratch: use coarse cell global IDs
            glue_local    = local_views(glue_adapt).item_ref[]
            nelem_c       = num_faces(model_coarse, ELEM_flg)
            coarse_global = local_to_global(cell_gids_c)
            for i in 1:nelem_c
                for j in glue_local.o2n_faces_map[i]
                    mesh.el2sib[j] = eltype(mesh.el2sib)(coarse_global[i])
                end
            end
        elseif !omesh.lneed_redistribute
            glue_local    = local_views(glue_adapt).item_ref[]
            coarse_global = local_to_global(cell_gids_c)
            # see the ad_lvl loop: an AMR restart onto another partition inherits nothing
            nmap = (get(inputs, :lrestart_amr, false) == true &&
                    length(glue_local.o2n_faces_map) != omesh.nelem) ? 0 : omesh.nelem
            for i = 1:nmap
                n_new = length(glue_local.o2n_faces_map[i])
                for j in glue_local.o2n_faces_map[i]
                    if n_new > 1  # refinement: children share parent's global ID
                        mesh.el2sib[j] = eltype(mesh.el2sib)(coarse_global[i])
                    else          # nothing or coarsen: preserve existing sibling group
                        mesh.el2sib[j] = eltype(mesh.el2sib)(omesh.el2sib[i])
                    end
                end
            end
        elseif omesh.lneed_redistribute
            # Redistribute: send/receive old el2sib across ranks (same pattern as ad_lvl)
            lids_rcv, lids_snd, parts_rcv, parts_snd, new2old = GridapDistributed.get_glue_components(glue_redistribute, Val(false))
            id2send      = local_views(lids_snd).item_ref[]
            num2send     = id2send.ptrs[end] - 1
            el2sib2send  = KernelAbstractions.zeros(backend, TInt, Int64(num2send))
            el2sib2owner = KernelAbstractions.zeros(backend, TInt, Int64(num2send))
            cnt = 1
            for (i, part) in enumerate(local_views(parts_snd).item_ref[])
                for idx in getindex(id2send, i)
                    el2sib2send[cnt]  = omesh.el2sib[idx]
                    el2sib2owner[cnt] = part - 1
                    cnt += 1
                end
            end
            el2sib2recv, _ = send_and_receive(el2sib2send, el2sib2owner, comm)
            id2recv = local_views(lids_rcv).item_ref[]
            cnt = 1
            for (i, _) in enumerate(local_views(parts_rcv).item_ref[])
                for idx in getindex(id2recv, i)
                    mesh.el2sib[idx] = el2sib2recv[cnt]
                    cnt += 1
                end
            end
            for (id, n2o_id) in enumerate(local_views(new2old).item_ref[])
                n2o_id == 0 && continue
                mesh.el2sib[id] = omesh.el2sib[n2o_id]
            end
        end
    end

    mesh.gel2owner = KernelAbstractions.ones(backend, TInt, Int64(mesh.nelem))*local_views(parts).item_ref[]

    if mesh.nsd == 2 
            
        norx = [1.0, 0.0]
        nory = [0.0, 1.0]
        if ("periodicx" in mesh.bdy_edge_type)
            finder = false
            iedge_bdy = 1
            while (finder == false)
                if (mesh.bdy_edge_type[iedge_bdy] == "periodicx")
                    ip = mesh.poin_in_bdy_edge[iedge_bdy,1]
                    ip1 = mesh.poin_in_bdy_edge[iedge_bdy,2]
                    t1 = [mesh.x[ip] - mesh.x[ip1],mesh.y[ip] - mesh.y[ip1]]
                    mag = sqrt(t1[1]^2 + t1[2]^2)
                    norx .= [-t1[2]/mag, t1[1]/mag]
                    finder = true
                else
                    iedge_bdy +=1
                end
            end
        end 
        # The canonical 2D tag for the second periodic direction is
        # "periodicz" (gmsh meshes carry either "periodicz" directly or
        # "periodicy", which mod_mesh_read_gmsh! remaps to "periodicz" at
        # read time; BCs.jl also skips "periodicz"). This block used to
        # search bdy_face_type for "periodicy", which can never match in
        # 2D after the remap — so restructure4periodicity_2D was called
        # with a tag that matched no edge and the y-periodicity was
        # silently never built (doubly-periodic cases like
        # kelvinHelmholtzChan2022 then blow up at the free top/bottom
        # boundaries).
        if ("periodicz" in mesh.bdy_edge_type)
            finder = false
            iedge_bdy = 1
            while (finder == false)
                if (mesh.bdy_edge_type[iedge_bdy] == "periodicz")
                    ip = mesh.poin_in_bdy_edge[iedge_bdy,1]
                    ip1 = mesh.poin_in_bdy_edge[iedge_bdy,2]
                    t1 = [mesh.x[ip] - mesh.x[ip1],mesh.y[ip] - mesh.y[ip1]]
                    mag = sqrt(t1[1]^2 + t1[2]^2)
                    nory .= [-t1[2]/mag, t1[1]/mag]
                    finder = true
                else
                    iedge_bdy +=1
                end
            end
        end
        if ladaptive
            empty!(mesh.periodic_ncf_parent_gels)
            detect_periodic_ncf_parent_gels_2D!(mesh, "periodicx", elm2pelm)
            detect_periodic_ncf_parent_gels_2D!(mesh, "periodicz", elm2pelm)
            total_peri_ncf = MPI.Allreduce(length(mesh.periodic_ncf_parent_gels), MPI.SUM, comm)
            println_rank(" # Periodic NCF parent elements detected: $(total_peri_ncf) (will be refined by amr_strategy!)"; msg_rank = rank, suppress = false)
        end
        MPI.Barrier(comm)
        # DG (DiscGal) keeps duplicated interface DOFs: periodic coupling is
        # carried by the numerical flux over a face-pair list, not by merging
        # the two boundaries into shared points. restructure4periodicity_2D is
        # a node merge with no :AD awareness (it also consumes ip2gip/gip2owner,
        # which are CG shared-entity constructs), so under DiscGal it would weld
        # both periodic boundaries -- the same defect the DiscGal guard in
        # restructure4periodicity_1D! fixes at 1D, at 2D scale. Guarded at the
        # call site rather than inside the function
        # because restructure4periodicity_2D does not receive `inputs`.
        if inputs[:AD] != DiscGal()
            restructure4periodicity_2D(mesh, norx, "periodicx")
            restructure4periodicity_2D(mesh, nory, "periodicz")
        else
            # DG: periodic coupling is a numerical flux over face pairs, not a
            # node merge. Build the interior + periodic face list here — same
            # inputs in scope, inside the cached region (its Gridap inputs are
            # cache-skip-listed; its flat-array products are cached).
            build_dg_faces_2D!(mesh; native_periodic = native_periodic)
        end
        # restructure_el2gel_for_periodicity_2D!(mesh, norx, "periodicx")
        # restructure_el2gel_for_periodicity_2D!(mesh, nory, "periodicy")
        mesh.gel2owner = find_gip_owner(mesh.el2gel)
        mesh.sib2owner = find_gip_owner(mesh.el2sib)

    elseif mesh.nsd > 2

        norx = [1.0, 0.0, 0.0]
        nory = [0.0, 1.0, 0.0]
        norz = [0.0, 0.0, 1.0]
        if ("periodicx" in mesh.bdy_face_type)
            finder = false
            iface_bdy = 1
            while (finder == false)
                if (mesh.bdy_face_type[iface_bdy] == "periodicx")
                    ip = mesh.poin_in_bdy_face[iface_bdy,1,1]
                    ip1 = mesh.poin_in_bdy_face[iface_bdy,1,2]
                    ip2 = mesh.poin_in_bdy_face[iface_bdy,2,1]
                    t1 = [mesh.x[ip] - mesh.x[ip1],mesh.y[ip] - mesh.y[ip1], mesh.z[ip] - mesh.z[ip1]]
                    t2 = [mesh.x[ip] - mesh.x[ip2],mesh.y[ip] - mesh.y[ip2], mesh.z[ip] - mesh.z[ip2]]
                    s1 = t1[2]*t2[3] - t1[3]*t2[2]
                    s2 = t1[3]*t2[1] - t1[1]*t2[3]
                    s3 = t1[1]*t2[2] - t1[2]*t2[1]
                    mag = sqrt(s1^2 + s2^2 + s3^2)
                    norx .= [s1/mag, s2/mag, s3/mag]
                    finder = true
                else
                    iface_bdy +=1
                end
            end
        end
        if ("periodicy" in mesh.bdy_face_type)
            finder = false
            iface_bdy = 1
            while (finder == false)
                if (mesh.bdy_face_type[iface_bdy] == "periodicy")
                    ip = mesh.poin_in_bdy_face[iface_bdy,1,1]
                    ip1 = mesh.poin_in_bdy_face[iface_bdy,1,2]
                    ip2 = mesh.poin_in_bdy_face[iface_bdy,2,1]
                    t1 = [mesh.x[ip] - mesh.x[ip1],mesh.y[ip] - mesh.y[ip1], mesh.z[ip] - mesh.z[ip1]]
                    t2 = [mesh.x[ip] - mesh.x[ip2],mesh.y[ip] - mesh.y[ip2], mesh.z[ip] - mesh.z[ip2]]
                    s1 = t1[2]*t2[3] - t1[3]*t2[2]
                    s2 = t1[3]*t2[1] - t1[1]*t2[3]
                    s3 = t1[1]*t2[2] - t1[2]*t2[1]
                    mag = sqrt(s1^2 + s2^2 + s3^2)
                    nory = [s1/mag, s2/mag, s3/mag] 
                    finder = true
                else
                    iface_bdy +=1
                end
            end
        end
        if ("periodicz" in mesh.bdy_face_type)
            finder = false
            iface_bdy = 1
            while (finder == false)
                if (mesh.bdy_face_type[iface_bdy] == "periodicz")
                    ip = mesh.poin_in_bdy_face[iface_bdy,1,1]
                    ip1 = mesh.poin_in_bdy_face[iface_bdy,1,2]
                    ip2 = mesh.poin_in_bdy_face[iface_bdy,2,1]
                    t1 = [mesh.x[ip] - mesh.x[ip1],mesh.y[ip] - mesh.y[ip1], mesh.z[ip] - mesh.z[ip1]]
                    t2 = [mesh.x[ip] - mesh.x[ip2],mesh.y[ip] - mesh.y[ip2], mesh.z[ip] - mesh.z[ip2]]
                    s1 = t1[2]*t2[3] - t1[3]*t2[2]
                    s2 = t1[3]*t2[1] - t1[1]*t2[3]
                    s3 = t1[1]*t2[2] - t1[2]*t2[1]
                    mag = sqrt(s1^2 + s2^2 + s3^2)
                    norz = [s1/mag, s2/mag, s3/mag]
                    finder = true
                else
                    iface_bdy +=1
                end
            end
        end

        println_rank(" # BUILDING INFRASTRUCTURE FOR PERIODICITY .................................................. "; msg_rank = rank, suppress = mesh.msg_suppress)
     
        # Detect periodic-NCF pairs (AMR across periodic boundaries).
        # Instead of building NCF interpolation infrastructure for periodic faces,
        # record the coarser-side (parent) element global IDs in
        # mesh.periodic_ncf_parent_gels.  amr_strategy! will iteratively refine
        # those elements until the periodic boundaries are conforming.
        if ladaptive
            empty!(mesh.periodic_ncf_parent_gels)
            detect_periodic_ncf_parent_gels!(mesh, "periodicx", elm2pelm)
            detect_periodic_ncf_parent_gels!(mesh, "periodicy", elm2pelm)
            detect_periodic_ncf_parent_gels!(mesh, "periodicz", elm2pelm)
            total_peri_ncf = MPI.Allreduce(length(mesh.periodic_ncf_parent_gels), MPI.SUM, comm)
            println_rank(" # Periodic NCF parent elements detected: $(total_peri_ncf) (will be refined by amr_strategy!)"; msg_rank = rank, suppress = false)
        end
        MPI.Barrier(comm)
        _amrt!("  mesh read: periodic NCF detection")
        restructure4periodicity_3D_sorted!(mesh, norx, "periodicx")
        restructure4periodicity_3D_sorted!(mesh, nory, "periodicy")
        restructure4periodicity_3D_sorted!(mesh, norz, "periodicz")
        _amrt!("  mesh read: periodicity restructure")
        # _CORNER_DIAG: 用 m.x/m.y/m.z 精确定位角点，检查它的 gip 合并情况
        if get(ENV, "JEXPRESSO_CORNER_DIAG", "0") == "1"
            let m = mesh, comm = get_mpi_comm()
                g = m.ip2gip
                xl = MPI.Allreduce(minimum(m.x), MPI.MIN, comm)
                yl = MPI.Allreduce(minimum(m.y), MPI.MIN, comm)
                zl = MPI.Allreduce(minimum(m.z), MPI.MIN, comm)
                d2 = (m.x .- xl).^2 .+ (m.y .- yl).^2 .+ (m.z .- zl).^2
                i0 = argmin(d2)
                g0 = g[i0]
                nloc = count(==(g0), g)
                nall = MPI.Allreduce(nloc, MPI.SUM, comm)
                if MPI.Comm_rank(comm) == 0
                    println(" [_CORNER] 角点搜索: xl=", xl, " yl=", yl, " zl=", zl)
                    println(" [_CORNER] 本 rank 最近节点 i=", i0, " (x,y,z)=(", m.x[i0], ",", m.y[i0], ",", m.z[i0], ")")
                    println(" [_CORNER] gip=", g0, " owner=", m.gip2owner[i0], " 本 rank 同 gip=", nloc, " 全局同 gip=", nall, " (角点期望 4)")
                end
                # 全场分布
                cnt = Dict{Int,Int}()
                for gi in g; cnt[gi] = get(cnt, gi, 0) + 1; end
                loc = Dict{Int,Int}()
                for v in values(cnt); loc[v] = get(loc, v, 0) + 1; end
                ks = collect(keys(loc)); vs = [loc[k] for k in ks]
                allk = MPI.Allgather(ks, comm); allv = MPI.Allgather(vs, comm)
                tot = Dict{Int,Int}()
                for (kk, vv) in zip(allk, allv)
                    for (aa, bb) in zip(kk, vv); tot[aa] = get(tot, aa, 0) + bb; end
                end
                if MPI.Comm_rank(comm) == 0
                    println(" [_CORNER] 映像数 -> gip 个数：", sort(collect(tot)))
                    flush(stdout)
                end
            end
        end
        # restructure_el2gel_for_periodicity_3D!(mesh, norx, "periodicx")
        # restructure_el2gel_for_periodicity_3D!(mesh, nory, "periodicy")
        # restructure_el2gel_for_periodicity_3D!(mesh, norz, "periodicz")
        mesh.gel2owner = find_gip_owner(mesh.el2gel)
        mesh.sib2owner = find_gip_owner(mesh.el2sib)

        println_rank(" # BUILDING INFRASTRUCTURE FOR PERIODICITY .................................................. DONE"; msg_rank = rank, suppress = mesh.msg_suppress)

        #check_memory(" AFTER restructure4periodicity before GC")
        
        # GC.gc()  # Force garbage since the grid being read may be large and we want to remove any memory usage not necessary for this.
        #check_memory(" AFTER restructure4periodicity")
    

    end

    # --- Load Balance Indicator ---
    owned_ip        = count(==(rank), mesh.gip2owner)
    ownership_ratio = owned_ip / mesh.npoin

    min_ratio = MPI.Allreduce(ownership_ratio, MPI.MIN, comm)
    max_ratio = MPI.Allreduce(ownership_ratio, MPI.MAX, comm)
    avg_ratio = MPI.Allreduce(ownership_ratio, MPI.SUM, comm) / mpi_size

    println_rank(" # Load balance (min/avg/max ratio)   : ",
                min_ratio, " / ", avg_ratio, " / ", max_ratio;
                msg_rank = rank)

    # --- Owned-point count balance (absolute DSS work per rank) ---
    owned_ip_f = Float64(owned_ip)
    min_owned = Int(MPI.Allreduce(owned_ip_f, MPI.MIN, comm))
    max_owned = Int(MPI.Allreduce(owned_ip_f, MPI.MAX, comm))
    avg_owned = MPI.Allreduce(owned_ip_f, MPI.SUM, comm) / mpi_size
    println_rank(" # Owned points (min/avg/max)          : ",
                min_owned, " / ", round(avg_owned, digits=1), " / ", max_owned;
                msg_rank = rank)

    # --- Wall-model BC load balance (bottom boundary faces per rank) ---
    n_bottom_faces = count(==("MOST"), mesh.bdy_face_type)
    n_bottom_f     = Float64(n_bottom_faces)
    min_bot = Int(MPI.Allreduce(n_bottom_f, MPI.MIN, comm))
    max_bot = Int(MPI.Allreduce(n_bottom_f, MPI.MAX, comm))
    avg_bot = MPI.Allreduce(n_bottom_f, MPI.SUM, comm) / mpi_size
    println_rank(" # Bottom faces (min/avg/max)          : ",
                min_bot, " / ", round(avg_bot, digits=1), " / ", max_bot,
                "  [imbalance: ", round(max_bot / max(avg_bot, 1.0), digits=2), "×]";
                msg_rank = rank)

    # for i = 0:MPI.Comm_size(comm)-1
    #     if i == rank
    #         print_ncf_ip_coords!(mesh)
    #     end
    #     MPI.Barrier(comm)
    # end
    #----------------------------------------------------------------------
    # END periodicity_restructure for MPI
    #----------------------------------------------------------------------

    #
    # Extract only internal edge points:
    #
    mesh.internal_poin_in_edge[:,1:end]     = mesh.poin_in_edge[:,2:end-1]
    mesh.internal_poin_in_bdy_edge[:,1:end] = mesh.poin_in_bdy_edge[:,2:end-1]
    mesh.internal_poin_in_elem              = KernelAbstractions.zeros(backend, TInt, mesh.nelem, (mesh.ngl-2)^mesh.nsd)
    if mesh.nsd == 1
        for iel=1:mesh.nelem
        ii = 1
        for i=2:mesh.ngl-1
            ip = mesh.connijk[iel, i]
            mesh.internal_poin_in_elem[iel, ii] = ip
            ii += 1
        end
        end
    elseif mesh.nsd == 2    
        for iel=1:mesh.nelem
        ii = 1
        for i=2:mesh.ngl-1, j=2:mesh.ngl-1
            ip = mesh.connijk[iel, i, j]
            mesh.internal_poin_in_elem[iel, ii] = ip
            ii += 1
        end
        end
    elseif mesh.nsd == 3
        for iel=1:mesh.nelem
        ii = 1
        for i=2:mesh.ngl-1, j=2:mesh.ngl-1, k=2:mesh.ngl-1
            ip = mesh.connijk[iel, i, j, k]
            mesh.internal_poin_in_elem[iel, ii] = ip
            ii += 1
        end
        end
    end
    #----------------------------------------------------------------------
    # END Extract boundary edges and faces nodes
    #----------------------------------------------------------------------

    # The high-order nodes were interpolated on the STRAIGHT-SIDED element, so
    # a boundary that the .geo defined as a curve (a gmsh `Circle`, say) is a
    # polygon as far as the solver is concerned, however large :nop is. Where
    # the case deck names the exact geometry, snap the boundary nodes onto it
    # and blend the correction into the element interiors. This is the 2D
    # counterpart of project_nodes_to_shell! above; it needs the boundary-edge
    # tables and connijk, which is why it runs here and not up with the
    # add_high_order_nodes_* calls. No-op unless :exact_geometry is set.
    snap_nodes_to_exact_geometry!(mesh, lgl, inputs, mesh.SD)

    if (inputs[:extra_dimensions] > 0)
        println(" # constructing extra grids for extra dimensions ...................... IN PROGRESS")
        if (inputs[:adaptive_extra_meshes])
            mesh.extra_mesh = Array{St_extra_mesh,1}(undef, Int64(mesh.nelem))

            for iel = 1:mesh.nelem
                if (inputs[:extra_dimensions] == 1)
                    mesh.extra_mesh[iel] = make_extra_mesh_1D(inputs[:extra_dimensions_nelemx], inputs[:extra_dimensions_order], inputs[:extra_dimensions_xmin],
                                                                           inputs[:extra_dimensions_xmax], backend, inputs, true)
                elseif (inputs[:extra_dimensions] == 2)
                    ξω  = basis_structs_ξ_ω!(inputs[:interpolation_nodes], inputs[:extra_dimensions_order], inputs[:backend])
                    basis = build_Interpolation_basis!(LagrangeBasis(), ξω.ξ, ξω.ξ, TFloat, inputs[:backend])
                    mesh.extra_mesh[iel] = make_extra_mesh_2D(inputs[:extra_dimensions_nelemx], inputs[:extra_dimensions_nelemy], inputs[:extra_dimensions_order],
                                                                          inputs[:extra_dimensions_xmin], inputs[:extra_dimensions_xmax], inputs[:extra_dimensions_ymin],
                                                                          inputs[:extra_dimensions_ymax], basis, backend, inputs, true)

                else
                    println("Extra meshes of dimensions 1 or 2 only are currently supported")
                end
            end

        else
            if (inputs[:extra_dimensions] == 1)
                mesh.extra_mesh = make_extra_mesh_1D(inputs[:extra_dimensions_nelemx], inputs[:extra_dimensions_order], inputs[:extra_dimensions_xmin],
                                                                           inputs[:extra_dimensions_xmax], backend, inputs, true)
            elseif (inputs[:extra_dimensions] == 2)
                ξω  = basis_structs_ξ_ω!(inputs[:interpolation_nodes], inputs[:extra_dimensions_order], inputs[:backend])
                basis = build_Interpolation_basis!(LagrangeBasis(), ξω.ξ, ξω.ξ, TFloat, inputs[:backend])
                mesh.extra_mesh = make_extra_mesh_2D(inputs[:extra_dimensions_nelemx], inputs[:extra_dimensions_nelemy], inputs[:extra_dimensions_order],
                                                                          inputs[:extra_dimensions_xmin], inputs[:extra_dimensions_xmax], inputs[:extra_dimensions_ymin],
                                                                          inputs[:extra_dimensions_ymax], basis, backend, inputs, true)

                verify_pole_exclusion(mesh.extra_mesh)
                θ_min = minimum(mesh.extra_mesh.extra_coords[1,:])
                θ_max = maximum(mesh.extra_mesh.extra_coords[1,:])
                check_solid_angle_with_pole_exclusion(mesh.extra_mesh, θ_min, θ_max)
            end
        end

        println(" # constructing extra grids for extra dimensions ...................... DONE")

    end

    #
    #
    # Free memory of obsolete arrays
    #
    mesh.x_ho = zeros(1)
    mesh.y_ho = zeros(1)
    mesh.z_ho = zeros(1)
    # @time GC.gc()
    #
    # END Free memory of obsolete arrays
    #
    #=if (mesh.nsd > 2)
        if (inputs[:lwarp]) warp_mesh_3D!(mesh,inputs) end
    else
        if (inputs[:lwarp]) warp_mesh!(mesh,inputs) end
    end=#

    #open("./COORDS_GLOBAL.dat", "w") do f
    #    for ip = 1:mesh.npoin
    #        #@printf(" %.6f %.6f %.6f %d\n", mesh.x[ip],  mesh.y[ip], mesh.z[ip], ip)
    #        @printf(f, " %.6f %.6f %.6f %d\n", mesh.x[ip],  mesh.y[ip], mesh.z[ip], ip)
    #    end
    #end #f
    
    # write_vtk_grid_only(mesh.SD, mesh, "VTK_grid", "./", parts, nparts)

    #show(stdout, "text/plain", mesh.conn')
    _amrt!("  mesh read: owners, rest")
    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ DONE"; msg_rank = rank, suppress = mesh.msg_suppress)
    if isnothing(adapt_flags)
        # Persist the mesh topology for fast restart on subsequent runs.
        # _save_mesh_cache is a no-op when _use_mesh_cache(inputs) is false
        # or when no cache directory can be resolved. Per-rank cache paths
        # avoid file-write races in parallel.
        _save_mesh_cache(_mesh_cache_path(inputs, nparts), mesh;
                         inputs=inputs, nparts=nparts)
        return partitioned_model
    else
        if (omesh.lneed_redistribute)
            return partitioned_model, glue_redistribute
        else
            return partitioned_model, glue.n2o_faces_map[mesh.nsd+1]
        end
    end

    #writevtk(model,"gmsh_grid")
    #    end
    #end 
end

# Column-preserving repartition (:amr_column_partition). IMEX on AMR preconditions
# the stage solve with a vertical LU along whole columns; a partition that cuts a
# column in z leaves each rank a truncated column and the solve stagnates (a forced
# level-2 refinement on 5 ranks: 3000 GMRES iterations, residual 8e-3, then rho < 0).
# p4est's weighted partition can only cut where the cumulative weight increases, so
# give the LAST quadrant (SFC order) of every coarse column the column's quadrant
# count and all others zero: cuts then fall between columns only. Needs trees that
# are column-ordered (tools/reorder_msh_columns.jl); returns nothing -- p4est's own
# partition -- when they are not, or when some rank would end up empty.
const COLUMN_PARTITION_WARNED = Ref(false)
# After a checkpoint load on a different rank count p4est partitions UNIFORMLY, which cuts
# the coarse columns the IMEX vertical preconditioner needs whole: repartition by column.
function restart_column_repartition(model, inputs)
    wts = column_partition_weights(model, inputs)
    wts === nothing && return model
    newmodel, _ = redistribute(model; weights = wts)
    return newmodel
end

# Last column of each of exactly P contiguous, non-empty segments of the weights w (columns in
# SFC order), with the smallest possible heaviest segment (chains-on-chains: bisection on the
# bottleneck, then a greedy fill that also leaves one column for every segment still to come).
function _colpart_chains(w::Vector{Int}, P::Int)
    n = length(w)
    feasible(B) = (cnt = 1; s = 0; for x in w; if s + x > B; cnt += 1; s = x; else s += x; end; end; cnt <= P)
    lo_ = maximum(w); hi_ = sum(w)
    while lo_ < hi_
        mid = (lo_ + hi_) ÷ 2
        feasible(mid) ? (hi_ = mid) : (lo_ = mid + 1)
    end
    ends = Int[]; s = 0
    for i = 1:n
        s += w[i]
        if i == n || n - i == P - length(ends) - 1 || s + w[i + 1] > lo_
            push!(ends, i); s = 0
        end
    end
    length(ends) == P || error("column partition (chains): $(length(ends)) segments for $P ranks")
    return ends
end

function column_partition_weights(model, inputs)
    get(inputs, :amr_column_partition, false) == true || return nothing
    comm   = model.parts.comm
    nranks = MPI.Comm_size(comm); rank = MPI.Comm_rank(comm)
    function _fallback(msg)
        rank == 0 && !COLUMN_PARTITION_WARNED[] && @warn "column partition: " * msg * " -- keeping p4est's own partition"
        COLUMN_PARTITION_WARNED[] = true
        return nothing
    end
    # column of every coarse cell (= p4est tree): cells sharing a horizontal centre
    cc    = Gridap.Geometry.get_cell_coordinates(model.coarse_model)
    ntree = length(cc)
    xs = zeros(ntree); ys = zeros(ntree)
    for t = 1:ntree
        v = cc[t]
        xs[t] = sum(p[1] for p in v) / length(v); ys[t] = sum(p[2] for p in v) / length(v)
    end
    tol  = 1.0e-6 * max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys), 1.0)
    ckey = Dict{Tuple{Int,Int},Int}(); tcol = zeros(Int, ntree)
    for t = 1:ntree
        tcol[t] = get!(ckey, (round(Int, xs[t] / tol), round(Int, ys[t] / tol)), length(ckey) + 1)
    end
    ncol = length(ckey)
    lo = fill(typemax(Int), ncol); hi = zeros(Int, ncol); nt = zeros(Int, ncol)
    for t = 1:ntree
        c = tcol[t]; lo[c] = min(lo[c], t); hi[c] = max(hi[c], t); nt[c] += 1
    end
    any(c -> hi[c] - lo[c] + 1 != nt[c], 1:ncol) &&
        return _fallback("the trees of a column are not consecutive (mesh not column-ordered)")
    ncol < nranks && return _fallback("$ncol columns for $nranks ranks")
    # local quadrants in p4est order -> column
    pX = model.ptr_pXest[]
    qcol = Int[]
    for t = pX.first_local_tree:pX.last_local_tree
        pX.local_num_quadrants == 0 && break
        tree = GridapP4est.pXest_tree_array_index(model.pXest_type, pX, t)[]
        for _ = 1:Int(tree.quadrants.elem_count)
            push!(qcol, tcol[Int(t) + 1])
        end
    end
    # JEXPRESSO_AMR_PART_NCW = kappa: a quadrant weighs 1 + kappa * (hanging faces it is
    # the child or the parent of), so the ranks that hold the refinement boundary (nc
    # gather/scatter, wider preconditioner rows) get fewer elements. 0 = element count.
    κnc = parse(Float64, get(ENV, "JEXPRESSO_AMR_PART_NCW", "0"))
    nh = zeros(Int, length(qcol))
    if κnc > 0 && hasproperty(model, :non_conforming_glue) && model.non_conforming_glue !== nothing
        map(model.non_conforming_glue) do g
            Dc = length(g.hanging_faces_to_cell)
            for c in g.hanging_faces_to_cell[Dc]
                1 <= c <= length(nh) && (nh[c] += 1)
            end
            for t in g.hanging_faces_glue[Dc]
                oc = Int(t[1]); 1 <= oc <= length(nh) && (nh[oc] += 1)
            end
        end
    end
    lcnt = zeros(Int, ncol); qlast = zeros(Int, ncol); lnel = zeros(Int, ncol)
    for (i, c) in enumerate(qcol)
        lcnt[c] += 100 + round(Int, 100 * κnc * nh[i]); lnel[c] += 1; qlast[c] = i
    end
    tot  = MPI.Allreduce(lcnt, MPI.SUM, comm)
    totn = MPI.Allreduce(lnel, MPI.SUM, comm)
    maxr = MPI.Allreduce([lcnt[c] > 0 ? rank : -1 for c = 1:ncol], MPI.MAX, comm)
    # JEXPRESSO_COLPART_SPLIT=1 (needs the column-owner Schur preconditioner,
    # JEXPRESSO_ALGSCHUR_CO=1): balance ELEMENTS, and cut inside a column only when no
    # column boundary lies within JEXPRESSO_COLPART_TOL (default 0.1) of a rank's share
    # from the ideal cut -- few cut columns, so little moves in the column-owner solves
    # and the halos stay those of whole columns. The cuts are imposed by weighting the
    # LAST quadrant of every segment 1 (total P): p4est's rule then gives rank p exactly
    # segment p.
    if get(ENV, "JEXPRESSO_COLPART_SPLIT", "0") == "1"
        get(ENV, "JEXPRESSO_ALGSCHUR_CO", "0") == "1" || (rank == 0 &&
            @warn "column partition (split): JEXPRESSO_ALGSCHUR_CO is off -- a cut column stalls the per-rank preconditioner")
        tolc = parse(Float64, get(ENV, "JEXPRESSO_COLPART_TOL", "0.1"))
        order = sortperm(lo)
        bnd = cumsum([totn[c] for c in order])         # global quadrant index ending each column (SFC order)
        Wn = bnd[end]; share = Wn / nranks
        cuts = zeros(Int, nranks + 1); cuts[nranks + 1] = Wn
        for p = 1:nranks - 1
            t = p * share
            k = searchsortedfirst(bnd, t)
            best = -1; bd = Inf
            for kk in (k - 1, k)
                1 <= kk <= length(bnd) || continue
                d = abs(bnd[kk] - t); d < bd && (bd = d; best = bnd[kk])
            end
            cu = bd <= tolc * share ? best : round(Int, t)
            cuts[p + 1] = clamp(cu, cuts[p] + 1, Wn - (nranks - p))
        end
        offs = MPI.Allgather(length(qcol), comm); off = sum(offs[1:rank]; init = 0)
        ends = Set(cuts[2:end])
        weights = map(local_views(model.dmodel.models)) do lmodel
            w = zeros(Int, num_cells(lmodel))
            @assert length(qcol) <= length(w)
            for i = 1:length(qcol)
                (off + i) in ends && (w[i] = 1)
            end
            w
        end
        segn = diff(cuts); bset = Set(bnd)
        nin = count(p -> !(cuts[p + 1] in bset), 1:nranks - 1)
        rank == 0 && println(" # column partition (split): $ncol columns, elements per rank min/avg/max ",
                             minimum(segn), " / ", round(Wn / nranks; digits = 1), " / ", maximum(segn),
                             ", $nin of $(nranks - 1) cuts inside a column (tol $tolc)")
        return weights
    end
    # p4est places a quadrant by the weight BEFORE it (exclusive prefix): weight the
    # LAST quadrant of a column and the whole column shares one prefix (weighting the
    # first left it on the previous rank). Predict: rank p takes prefixes in
    # [floor(W p / P), floor(W (p+1) / P)).
    W = sum(tot); load = zeros(Int, nranks); loadn = zeros(Int, nranks); pre = 0
    for c in sortperm(lo)
        p = 0
        while p + 1 < nranks && div(W * (p + 1), nranks) <= pre
            p += 1
        end
        load[p + 1] += tot[c]; loadn[p + 1] += totn[c]; pre += tot[c]
    end
    # JEXPRESSO_COLPART_CHAINS=1 (default): always the chains partition below -- the smallest
    # heaviest rank over all whole-column partitions (P60L3 15971 elements: the prefix rule gave
    # 179 / 399 / 622 elements per rank). 0: the prefix rule, and p4est's partition when it fails.
    lchains = get(ENV, "JEXPRESSO_COLPART_CHAINS", "1") == "1"
    if any(iszero, load) || lchains
        msg = any(iszero, load) ? "a column is heavier than one rank's share (max $(maximum(tot) ÷ 100) of $(W ÷ 100) weighted quadrants on $nranks ranks)" :
              "prefix rule max $(maximum(loadn)) elements"
        # The prefix rule above leaves a rank without a column. p4est's own partition (the old
        # fallback, JEXPRESSO_COLPART_CHAINS=0) cuts columns anywhere, and a column cut
        # horizontally gives the per-rank vertical Schur preconditioner one-sided d/dz rows with
        # large negative diagonals: H P^-1 indefinite, GMRES at 0.997 after 300 iterations
        # (P60L3, 10-23, every stall since 2750 s). Instead: exactly nranks segments of whole
        # columns with the smallest heaviest segment, imposed as the split mode does (weight 1 on
        # the last quadrant of every segment). The imbalance is bounded by the heaviest column.
        get(ENV, "JEXPRESSO_COLPART_CHAINS", "1") == "1" || return _fallback(msg)
        order = sortperm(lo)
        wc = [tot[c] for c in order]; nq = [totn[c] for c in order]
        segend = _colpart_chains(wc, nranks)
        bnd = cumsum(nq)
        cuts = vcat(0, bnd[segend])
        offs = MPI.Allgather(length(qcol), comm); off = sum(offs[1:rank]; init = 0)
        ends = Set(cuts[2:end])
        weights = map(local_views(model.dmodel.models)) do lmodel
            w = zeros(Int, num_cells(lmodel))
            @assert length(qcol) <= length(w)
            for i = 1:length(qcol)
                (off + i) in ends && (w[i] = 1)
            end
            w
        end
        segn = diff(cuts)
        rank == 0 && println(" # column partition (whole columns, chains; ", msg, "): $ncol columns, elements per rank min/avg/max ",
                             minimum(segn), " / ", round(sum(nq) / nranks; digits = 1), " / ", maximum(segn),
                             ", heaviest column ", maximum(nq))
        return weights
    end
    weights = map(local_views(model.dmodel.models)) do lmodel
        w = zeros(Int, num_cells(lmodel))
        @assert length(qcol) <= length(w)
        for c = 1:ncol
            maxr[c] == rank && lcnt[c] > 0 && (w[qlast[c]] = tot[c])
        end
        w
    end
    rank == 0 && println(" # column partition: $ncol columns, predicted elements per rank min/avg/max ",
                         minimum(loadn), " / ", round(sum(totn) / nranks; digits = 1), " / ", maximum(loadn),
                         κnc > 0 ? string(", weighted load (kappa_nc = $κnc) ", round.(load ./ 100; digits = 0)) : "")
    return weights
end

function measure_elements_per_rank(local_elements)
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    nprocs = MPI.Comm_size(comm)
    needs_redistribution = false
    
    # Gather element counts from all ranks
    all_counts = MPI.Allgather(local_elements, comm)
    if rank == 0
        # Calculate load balance metrics
        total_elements = sum(all_counts)
        avg_elements = total_elements / nprocs
        max_elements = maximum(all_counts)
        min_elements = minimum(all_counts)
        
        println("\nLoad Balance Analysis:")
        println("Total elements: $total_elements")
        println("Average per rank: $(round(avg_elements, digits=2))")
        println("Max elements: $max_elements")
        println("Min elements: $min_elements")
        println("Load imbalance ratio: $(round(max_elements/avg_elements, digits=3))")
        
        # Check if redistribution is needed
        imbalance_threshold = 1.2  # 20% imbalance threshold
        needs_redistribution = (max_elements / avg_elements) > imbalance_threshold
        
    end
    needs_redistribution = MPI.bcast(needs_redistribution, 0, comm)
    return needs_redistribution
    
end

function _handle_optional_args4amr(optional_args...)
    n_args = length(optional_args)
    
    # Default values
    adapt_flags              = nothing
    partitioned_model_coarse = nothing  
    omesh                    = nothing
    
    # Assign based on number of arguments provided
    if n_args >= 1
        adapt_flags = optional_args[1]
    end
    if n_args >= 2
        partitioned_model_coarse = optional_args[2]
    end
    if n_args >= 3
        omesh = optional_args[3]
    end
    
    return adapt_flags, partitioned_model_coarse, omesh
end

function find_gip_owner(a)
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)

    # Share local sizes with all ranks (avoids object serialization overhead)
    local_n = length(a)
    all_ns = MPI.Allgather(local_n, comm)  # Vector{Int64} of length nranks

    element_owners = Vector{Int64}(undef, local_n)

    if rank == 0
        total_n = sum(all_ns)
        flat_elements = Vector{Int64}(undef, total_n)
        MPI.Gatherv!(a, MPI.VBuffer(flat_elements, Cint.(all_ns)), 0, comm)

        # Determine ownership for each global point. The ids are 1..gnpoin (or 1..gnelem): a dense
        # table instead of a Dict (~6M keys on the production mesh, seconds on rank 0 per mesh build),
        # same greedy rule and order, so the same owners. The Dict below for anything else.
        ownership_counts  = zeros(Int64, nranks)
        kmin = total_n > 0 ? minimum(flat_elements) : 1
        kmax = total_n > 0 ? maximum(flat_elements) : 0
        if kmin >= 1 && kmax <= 4 * total_n + 1024
            owner_of = fill(Int64(-1), kmax)
            offset = 0
            @inbounds for r in 0:nranks-1
                sz = all_ns[r+1]
                for i in offset+1:offset+sz
                    el    = flat_elements[i]
                    owner = Int64(r)
                    if owner_of[el] == -1
                        owner_of[el] = owner
                    else
                        current_owner = owner_of[el]
                        if ownership_counts[owner+1] < ownership_counts[current_owner+1]
                            owner_of[el] = owner
                        end
                        ownership_counts[owner_of[el]+1] += 1
                    end
                end
                offset += sz
            end
            all_owners_result = Int64[owner_of[flat_elements[i]] for i in 1:total_n]
            MPI.Scatterv!(MPI.VBuffer(all_owners_result, Cint.(all_ns)), element_owners, 0, comm)
            return element_owners
        end
        element_owner_map = Dict{Int64, Int64}()
        offset = 0
        for r in 0:nranks-1
            sz = all_ns[r+1]
            for i in offset+1:offset+sz
                el    = flat_elements[i]
                owner = Int64(r)
                if !haskey(element_owner_map, el)
                    element_owner_map[el] = owner
                else
                    # Conflict: element shared across ranks — assign to rank with fewer owned elements
                    current_owner = element_owner_map[el]
                    if ownership_counts[owner+1] < ownership_counts[current_owner+1]
                        element_owner_map[el] = owner
                    end
                    ownership_counts[element_owner_map[el]+1] += 1
                end
            end
            offset += sz
        end

        # Build flat result array
        all_owners_result = Int64[element_owner_map[flat_elements[i]] for i in 1:total_n]

        # Scatter ownership results back to each rank using raw Int64 buffers
        MPI.Scatterv!(MPI.VBuffer(all_owners_result, Cint.(all_ns)), element_owners, 0, comm)
    else
        MPI.Gatherv!(a, nothing, 0, comm)
        MPI.Scatterv!(nothing, element_owners, 0, comm)
    end

    return element_owners
end

function determine_colinearity(vec1, vec2)
    if AlmostEqual(norm(vec1), 0.0)
        return false
    end
    # For 2D vectors
    if size(vec1, 1) < 3
        if AlmostEqual(vec1[1], 0.0) && AlmostEqual(vec2[1], 0.0)
            return abs(vec1[2]) > 1e-7 && abs(vec2[2]) > 1e-7
        elseif AlmostEqual(vec1[2], 0.0) && AlmostEqual(vec2[2], 0.0)
            return abs(vec1[1]) > 1e-7 && abs(vec2[1]) > 1e-7
        elseif abs(vec1[2]) > 1e-7 && abs(vec2[2]) > 1e-7 && abs(vec1[1]) > 1e-7 && abs(vec2[1]) > 1e-7
            return AlmostEqual((vec1[1] + 1e-16) / (vec2[1] + 1e-16), (vec1[2] + 1e-16) / (vec2[2] + 1e-16))
        else
            return false
        end

    # For 3D vectors
    else
        norm_v1 = sqrt(vec1[1] * vec1[1] + vec1[2] * vec1[2] + vec1[3] * vec1[3])
        norm_v2 = sqrt(vec2[1] * vec2[1] + vec2[2] * vec2[2] + vec2[3] * vec2[3])
        vec1    = vec1 ./ norm_v1
        vec2    = vec2 ./ norm_v2
        return abs(vec1[2] * vec2[3] - vec1[3] * vec2[2]) < 1e-7 &&
               abs(vec1[3] * vec2[1] - vec1[1] * vec2[3]) < 1e-7 &&
               abs(vec1[1] * vec2[2] - vec1[2] * vec2[1]) < 1e-7
    end
end

function populate_conn_edge_el!(mesh::St_mesh, SD::NSD_2D)

    # PERF: 4 cell_node_ids accesses per element -> cache the Table row
    # (saves 4*nelem SubArray allocations from the Gridap Table).
    _cache_node_ids = array_cache(mesh.cell_node_ids)
    for iel = 1:mesh.nelem
        node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
        #
        # CGNS numbering
        #
        ip1 = node_ids[4]
        ip2 = node_ids[3]
        ip3 = node_ids[1]
        ip4 = node_ids[2]

	    # Edges bottom face:
	    iedg_el = 1
        mesh.conn_edge_el[1, iedg_el, iel] = ip1
	    mesh.conn_edge_el[2, iedg_el, iel] = ip2
        iedg_el = 2
        mesh.conn_edge_el[1, iedg_el, iel] = ip2
        mesh.conn_edge_el[2, iedg_el, iel] = ip3
        iedg_el = 3
        mesh.conn_edge_el[1, iedg_el, iel] = ip3
        mesh.conn_edge_el[2, iedg_el, iel] = ip4
        iedg_el = 4
        mesh.conn_edge_el[1, iedg_el, iel] = ip4
        mesh.conn_edge_el[2, iedg_el, iel] = ip1
    end
    
end #populate_edge_el!

function populate_conn_edge_el!(mesh::St_mesh, SD::NSD_3D)

    mesh.conn_unique_edges1 = Array{Int64}(undef, mesh.nedges, 2)
    
    cache_edge_ids = array_cache(mesh.cell_edge_ids) # allocation here
    for iel = 1:mesh.nelem
        #
        # CGNS numbering
        #
        ip1 = mesh.connijk[iel, 1, 1, 1]
        ip2 = mesh.connijk[iel, mesh.ngl, 1, 1]
        ip3 = mesh.connijk[iel, mesh.ngl, mesh.ngl, 1]
        ip4 = mesh.connijk[iel, 1, mesh.ngl, 1]
        ip5 = mesh.connijk[iel, 1, 1, mesh.ngl]
        ip6 = mesh.connijk[iel, mesh.ngl, 1, mesh.ngl]
        ip7 = mesh.connijk[iel, mesh.ngl, mesh.ngl, mesh.ngl]
        ip8 = mesh.connijk[iel, 1, mesh.ngl, mesh.ngl]
        
        edge_ids = getindex!(cache_edge_ids, mesh.cell_edge_ids, iel)
        
    end

end #populate_edge_el!

function populate_conn_face_el!(mesh::St_mesh, SD::NSD_2D)

    # PERF: see populate_conn_edge_el! above — same array_cache pattern
    # to avoid 4*nelem fresh SubArray allocations from the Gridap Table.
    _cache_node_ids = array_cache(mesh.cell_node_ids)
    for iel = 1:mesh.nelem
        node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
        #
        # CGNS numbering
        #
        ip1 = node_ids[4]
        ip2 = node_ids[3]
        ip3 = node_ids[1]
        ip4 = node_ids[2]
        
        #
        # Local faces node connectivity:
        # i.e. what nodes belong to a given local face in iel:
        #
        face_el = 1
        mesh.conn_face_el[1, face_el, iel] = ip1
        mesh.conn_face_el[2, face_el, iel] = ip2
        mesh.conn_face_el[3, face_el, iel] = ip3
        mesh.conn_face_el[4, face_el, iel] = ip4
    end
    
end #populate_face_el

function populate_conn_face_el!(mesh::St_mesh, SD::NSD_3D)
    
    for iel = 1:mesh.nelem
        #
        # CGNS numbering
        #
        ip1 = mesh.connijk[iel, mesh.ngl, 1, 1]
        ip2 = mesh.connijk[iel, mesh.ngl, mesh.ngl, 1]
        ip3 = mesh.connijk[iel, 1, mesh.ngl, 1]
        ip4 = mesh.connijk[iel, 1, 1, 1]
        ip5 = mesh.connijk[iel, mesh.ngl, 1, mesh.ngl]
        ip6 = mesh.connijk[iel, mesh.ngl, mesh.ngl, mesh.ngl]
        ip7 = mesh.connijk[iel, 1, mesh.ngl, mesh.ngl]
        ip8 = mesh.connijk[iel, 1, 1, mesh.ngl]
        
        #
        # Local faces node connectivity:
        # i.e. what nodes belong to a given local face in iel:
        #
        face_el = 1
        mesh.conn_face_el[1, face_el, iel] = ip1
        mesh.conn_face_el[2, face_el, iel] = ip4
        mesh.conn_face_el[3, face_el, iel] = ip3
        mesh.conn_face_el[4, face_el, iel] = ip2

        face_el = 2
        mesh.conn_face_el[1, face_el, iel] = ip1
        mesh.conn_face_el[2, face_el, iel] = ip2
        mesh.conn_face_el[3, face_el, iel] = ip6
        mesh.conn_face_el[4, face_el, iel] = ip5
        
        face_el = 3
        mesh.conn_face_el[1, face_el, iel] = ip2
        mesh.conn_face_el[2, face_el, iel] = ip3
        mesh.conn_face_el[3, face_el, iel] = ip7
        mesh.conn_face_el[4, face_el, iel] = ip6
        
        face_el = 4
        mesh.conn_face_el[1, face_el, iel] = ip3
        mesh.conn_face_el[2, face_el, iel] = ip4
        mesh.conn_face_el[3, face_el, iel] = ip8
        mesh.conn_face_el[4, face_el, iel] = ip7
        
        face_el = 5
        mesh.conn_face_el[1, face_el, iel] = ip1
        mesh.conn_face_el[2, face_el, iel] = ip5
        mesh.conn_face_el[3, face_el, iel] = ip8
        mesh.conn_face_el[4, face_el, iel] = ip4
        
        face_el = 6
        mesh.conn_face_el[1, face_el, iel] = ip5
        mesh.conn_face_el[2, face_el, iel] = ip6
        mesh.conn_face_el[3, face_el, iel] = ip7
        mesh.conn_face_el[4, face_el, iel] = ip8
    end
    
end #populate_face_el


function  add_high_order_nodes!(mesh::St_mesh) end

function  add_high_order_nodes_1D_native_mesh!(mesh::St_mesh, interpolation_nodes, backend)
    
    if (mesh.nop < 2) return end
    
    println(" # POPULATE 1D GRID with SPECTRAL NODES ............................ ")
    
    lgl = basis_structs_ξ_ω!(interpolation_nodes, mesh.nop, backend)
    
    x1, x2 = TFloat(0.0), TFloat(0.0)    
    ξ::typeof(lgl.ξ[1]) = 0.0

    ngl                      = mesh.nop + 1
    tot_linear_poin          = mesh.npoin_linear
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)
    el_internal_nodes        = ngl - 2
    el_nodes                 = ngl
    
    #Increase number of grid points from linear count to total high-order points
    mesh.npoin = mesh.npoin_linear + tot_vol_internal_nodes
    resize!(mesh.x, (mesh.npoin))

    # (nsd, npoin). This used to be `copy(mesh.x)`, which made coords a bare
    # npoin-vector that only worked because the old [ip,1] indexing tolerated a
    # trailing singleton dimension. It is filled in full below.
    mesh.coords = KernelAbstractions.zeros(backend, TFloat, size(mesh.coords, 1), Int64(mesh.npoin))
    #mesh.coords = KernelAbstractions.zeros(backend, TFloat, Int64(mesh.npoin), Int64(mesh.nsd))
    # SM here is the issue. COORDS is not being populated correctly at 1D grid generationS
    
    mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.ngl), 1, 1)

    #
    # First pass: build coordinates and store IP into poin_in_edge[iedge_g, l]
    #
    ip = tot_linear_poin + 1
    for iel_g = 1:mesh.nelem

        ip1 = iel_g
        ip2 = iel_g + 1
        
        mesh.conn[iel_g, 1], mesh.conn[iel_g, ngl] = ip1, ip2
        mesh.connijk[iel_g, 1, 1, 1], mesh.connijk[iel_g, ngl, 1, 1] = ip1, ip2
        x1, x2 = mesh.x[ip1], mesh.x[ip2]
        
        iconn = 1
        for l=2:ngl-1
            ξ = lgl.ξ[l];
            
            mesh.x[ip] = x1*(1.0 - ξ)*0.5 + x2*(1.0 + ξ)*0.5;
            mesh.coords[1, ip] = mesh.x[ip]
            
            mesh.conn[iel_g, l] = ip #OK
            mesh.connijk[iel_g, l, 1, 1] = ip #OK
            iconn = iconn + 1
            
            ip = ip + 1
        end
    end
    mesh.coords[1, :] = copy(mesh.x[:])
    println(" # POPULATE 1D GRID with SPECTRAL NODES ............................ DONE")
    return 
end

function add_high_order_nodes_1D_native_mesh_dg!(mesh::St_mesh, interpolation_nodes, backend)
    # DG (DiscGal) 1D numbering: every element owns its own ngl nodes, so the
    # interface DOFs are DUPLICATED (npoin = nelem*ngl) and the solution may
    # jump across faces — coupling is supplied by the numerical flux, not by a
    # shared node. Contrast add_high_order_nodes_1D_native_mesh! (ContGal),
    # which shares the interface node (connijk[iel,ngl] == connijk[iel+1,1]).
    lgl   = basis_structs_ξ_ω!(interpolation_nodes, mesh.nop, backend)
    ngl   = mesh.nop + 1
    nelem = mesh.nelem

    mesh.npoin        = nelem * ngl
    mesh.npoin_linear = mesh.npoin          # no linear/high-order split under DG
    mesh.npoin_el     = ngl

    resize!(mesh.x, mesh.npoin)
        mesh.coords  = KernelAbstractions.zeros(backend, TFloat, size(mesh.coords, 1), Int64(mesh.npoin))
    mesh.conn    = KernelAbstractions.zeros(backend, TInt, Int64(nelem), Int64(ngl))
    mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(nelem), Int64(ngl), 1, 1)

    for iel = 1:nelem
        x1 = mesh.xmin + (iel-1)*mesh.Δx[iel]        # element left vertex
        for l = 1:ngl
            ip = (iel-1)*ngl + l
            ξ  = lgl.ξ[l]
            mesh.x[ip]              = x1 + 0.5*(ξ + 1.0)*mesh.Δx[iel]
            mesh.coords[1,ip]       = mesh.x[ip]
            mesh.conn[iel,l]        = ip
            mesh.connijk[iel,l,1,1] = ip
        end
    end
    return
end

function  add_high_order_nodes_edges!(mesh::St_mesh, lgl, SD::NSD_2D, backend, edge2pedge)
    
    if (mesh.nop < 2) return end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ EDGES"; msg_rank = rank, suppress = mesh.msg_suppress)
    
    x1, y1 = TFloat(0.0), TFloat(0.0)
    x2, y2 = TFloat(0.0), TFloat(0.0)
    
    ξ::typeof(lgl.ξ[1]) = 0.0

    ngl                      = mesh.nop + 1
    tot_linear_poin          = mesh.npoin_linear
    gtot_linear_poin         = mesh.gnpoin_linear
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)*(ngl-2)
    el_edges_internal_nodes  = mesh.NEDGES_EL*(ngl-2)
    
    #Increase number of grid points from linear count to total high-order points
    mesh.npoin = mesh.npoin_linear + tot_edges_internal_nodes + tot_vol_internal_nodes
    
    if length(mesh.x_ho) < mesh.npoin
        #resize!(mesh.x_ho, (mesh.npoin))
        mesh.x_ho = KernelAbstractions.allocate(backend, TFloat, mesh.npoin)
    end
    if length(mesh.y_ho) < mesh.npoin
        #resize!(mesh.y_ho, (mesh.npoin))
       mesh.y_ho = KernelAbstractions.allocate(backend, TFloat, mesh.npoin)
    end
    # z_ho is unused by a flat 2D grid; a manifold needs it like the 3D path does.
    if mesh.lmanifold && length(mesh.z_ho) < mesh.npoin
        mesh.z_ho = KernelAbstractions.allocate(backend, TFloat, mesh.npoin)
    end

    #poin_in_edge::Array{TInt, 2}  = zeros(mesh.nedges, mesh.ngl)
    #open("./COORDS_HO_edges_$rank.dat", "w") do f
        #
        # First pass: build coordinates and store IP into poin_in_edge[iedge_g, l]
        #
        ip = tot_linear_poin + 1
        gip::Int64 = 0
        for iedge_g = 1:mesh.nedges
            
            ip1 = mesh.conn_unique_edges[iedge_g][1]
            ip2 = mesh.conn_unique_edges[iedge_g][2]
            
            mesh.poin_in_edge[iedge_g,        1] = ip1
            mesh.poin_in_edge[iedge_g, mesh.ngl] = ip2
            
            x1, y1 = mesh.x[ip1], mesh.y[ip1]
            x2, y2 = mesh.x[ip2], mesh.y[ip2]
            z1, z2 = mesh.z[ip1], mesh.z[ip2]

            gip1, gip2 = mesh.ip2gip[ip1], mesh.ip2gip[ip2]
            if gip1 > gip2
                gip = gtot_linear_poin + 1 + (edge2pedge[iedge_g] - 1) * (ngl - 2)
                operator = +
            else
                gip = gtot_linear_poin + (edge2pedge[iedge_g]) * (ngl - 2)
                operator = -
            end

            #@printf(" %d: (ip1, ip2) = (%d %d) ", iedge_g, ip1, ip2)
            for l=2:ngl-1
                ξ = lgl.ξ[l];
                
                mesh.x_ho[ip] = x1*(1.0 - ξ)*0.5 + x2*(1.0 + ξ)*0.5;
	            mesh.y_ho[ip] = y1*(1.0 - ξ)*0.5 + y2*(1.0 + ξ)*0.5;
                # A manifold edge is a chord in 3D: carry z, then (for a shell)
                # push the new node back out onto the surface — see
                # project_nodes_to_shell! at the end of mod_mesh_read_gmsh!.
                if mesh.lmanifold
                    mesh.z_ho[ip] = z1*(1.0 - ξ)*0.5 + z2*(1.0 + ξ)*0.5;
                end

                mesh.poin_in_edge[iedge_g, l] = ip
                mesh.ip2gip[ip] = gip
                # mesh.gip2owner[ip] = 1
                
                #@printf(" lgl %d: %d %d ", l, iedge_g, mesh.poin_in_edge[iedge_g, l])
                #@printf(f, " %.6f %.6f 0.000000 %d %d %d\n", mesh.x_ho[ip],  mesh.y_ho[ip], ip, gip, edge2pedge[iedge_g])
                ip  = ip + 1
                gip = operator(gip , 1)
            end
        end
    #end #do f
    #show(stdout, "text/plain", poin_in_edge)
    #println(" # -----2D edges")
    
    #
    # Second pass: populate mesh.conn[∀ elem, 1:4+el_edges_internal_nodes]\n")
    #
    cache_edge_ids = array_cache(mesh.cell_edge_ids) # allocation here  
    for iel = 1:mesh.nelem
        edge_ids = getindex!(cache_edge_ids, mesh.cell_edge_ids, iel)
        #show(stdout, "text/plain",edge_ids)
        iconn = 1

        iedge_el = 1
        iedge_g = edge_ids[iedge_el]
        ip1 = mesh.conn_unique_edges[iedge_g][1]
        ip2 = mesh.conn_unique_edges[iedge_g][2]
        # @info ip1, ip2, iedge_el, iedge_g, iel
        if (mesh.conn[iel,1] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = mesh.poin_in_edge[iedge_g, l]
            mesh.conn[iel, 2^mesh.nsd + iconn] = ip #OK
            iconn = iconn + 1
        end

        iedge_el = 4
        iedge_g = edge_ids[iedge_el]
        ip1 = mesh.conn_unique_edges[iedge_g][1]
        ip2 = mesh.conn_unique_edges[iedge_g][2]
        # @info ip1, ip2, iedge_el, iedge_g, iel
        if (mesh.conn[iel,2] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end 
        for l = starter:stepper:ender
            ip = mesh.poin_in_edge[iedge_g, l]
            mesh.conn[iel,2^mesh.nsd + iconn] = ip #OK
            iconn = iconn + 1
        end

        iedge_el = 2
        iedge_g = edge_ids[iedge_el] 
        ip1 = mesh.conn_unique_edges[iedge_g][1]
        ip2 = mesh.conn_unique_edges[iedge_g][2]
        # @info ip1, ip2, iedge_el, iedge_g, iel
        if (mesh.conn[iel,3] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = mesh.poin_in_edge[iedge_g, l]
            mesh.conn[iel,2^mesh.nsd + iconn] = ip #OK
            iconn = iconn + 1
        end
        iedge_el = 3
        iedge_g = edge_ids[iedge_el]
        ip1 = mesh.conn_unique_edges[iedge_g][1]
        ip2 = mesh.conn_unique_edges[iedge_g][2]
        # @info ip1, ip2, iedge_el, iedge_g, iel
        if (mesh.conn[iel,4] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end 
        for l = starter:stepper:ender
            ip = mesh.poin_in_edge[iedge_g, l]
            mesh.conn[iel,2^mesh.nsd + iconn] = ip #OK
            iconn = iconn + 1
        end
    end
    #show(stdout, "text/plain", mesh.conn')
    
    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ EDGES DONE"; msg_rank = rank, suppress = mesh.msg_suppress)
    
    return 
end


function  add_high_order_nodes_edges!(mesh::St_mesh, lgl, SD::NSD_3D, backend, edge2pedge)
    
    if (mesh.nop < 2) return end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ EDGES"; msg_rank = rank, suppress = mesh.msg_suppress)
    
    x1, y1, z1 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x2, y2, z2 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    
    ξ::typeof(lgl.ξ[1]) = 0.0

    ngl                      = mesh.nop + 1
    tot_linear_poin          = mesh.npoin_linear
    gtot_linear_poin          = mesh.gnpoin_linear
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    tot_faces_internal_nodes = mesh.nfaces*(ngl-2)*(ngl-2)
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)*(ngl-2)*(ngl-2)
    el_edges_internal_nodes  = mesh.NEDGES_EL*(ngl-2)
    
    #Increase number of grid points from linear count to total high-order points
    mesh.npoin = mesh.npoin_linear + tot_edges_internal_nodes + tot_faces_internal_nodes + tot_vol_internal_nodes

    if length(mesh.x_ho) < mesh.npoin
        resize!(mesh.x_ho, (mesh.npoin))
    end
    if length(mesh.y_ho) < mesh.npoin        
        resize!(mesh.y_ho, (mesh.npoin))
    end
    if length(mesh.z_ho) < mesh.npoin        
        resize!(mesh.z_ho, (mesh.npoin))
    end
    #
    # CGNS numbering
    #
    edge_g_color::Array{Int64, 1} = zeros(Int64, mesh.nedges)
    #poin_in_edge::Array{Int64, 2}  = zeros(mesh.nedges, mesh.ngl)
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    #open("./COORDS_HO_edges_$rank.dat", "w") do f
    # open("./COORDS_HO_edges.dat", "w") do f
        #
        # First pass: build coordinates and store IP into poin_in_edge[iedge_g, l]
        #
        # typed barrier: mesh fields are untyped and `operator` was + or - by branch, so
        # this loop was dynamically dispatched per node (the top line of an AMR profile)
        _ho_edges_coords!(mesh.conn_unique_edges, mesh.poin_in_edge, mesh.ip2gip,
                          mesh.x, mesh.y, mesh.z, mesh.x_ho, mesh.y_ho, mesh.z_ho, lgl.ξ, edge2pedge,
                          Int(mesh.nedges), Int(ngl), Int(mesh.ngl), Int(tot_linear_poin), Int(gtot_linear_poin))
    #end #end f
    #show(stdout, "text/plain", mesh.poin_in_edge)
    #println(" # -----3D edges")
        
    #
    # Second pass: populate mesh.conn[1:8+el_edges_internal_nodes, ∀ elem]\n")
    #
    # typed barrier: mesh fields are untyped (this pass was dispatched per node)
    _ho_edges_conn!(mesh.conn, mesh.connijk, mesh.poin_in_edge, mesh.conn_unique_edges, mesh.cell_edge_ids,
                    Int(mesh.nelem), Int(ngl), Int(2^mesh.nsd))
    #show(stdout, "text/plain", mesh.conn')

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ EDGES DONE"; msg_rank = rank, suppress = mesh.msg_suppress)
    return 
end


function  add_high_order_nodes_faces!(mesh::St_mesh, lgl, SD::NSD_2D, face2pface)

    if (mesh.nop < 2) return end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ FACES"; msg_rank = rank, suppress = mesh.msg_suppress)
    
    x1, y1 = TFloat(0.0), TFloat(0.0)
    x2, y2 = TFloat(0.0), TFloat(0.0)
    x3, y3 = TFloat(0.0), TFloat(0.0)
    x4, y4 = TFloat(0.0), TFloat(0.0)
    
    ξ::typeof(lgl.ξ[1]) = 0.0
    ζ::typeof(lgl.ξ[1]) = 0.0
    
    ngl                      = mesh.nop + 1
    tot_linear_poin          = mesh.npoin_linear
    gtot_linear_poin          = mesh.gnpoin_linear
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    gtot_edges_internal_nodes = mesh.gnedges*(ngl-2)
    tot_faces_internal_nodes = mesh.nfaces*(ngl-2)*(ngl-2)
    
    el_edges_internal_nodes  = mesh.NEDGES_EL*(ngl-2)
    el_faces_internal_nodes  = mesh.NFACES_EL*(ngl-2)*(ngl-2)
    
    #Increase number of grid points from linear count to total high-order points
    mesh.npoin = mesh.npoin_linear + tot_edges_internal_nodes + tot_faces_internal_nodes
    
    if length(mesh.x_ho) < mesh.npoin
        setize!(mesh.x_ho, (mesh.npoin))
    end
    if length(mesh.y_ho) < mesh.npoin
        resize!(mesh.y_ho, (mesh.npoin))
    end
    if mesh.lmanifold && length(mesh.z_ho) < mesh.npoin
        resize!(mesh.z_ho, (mesh.npoin))
    end

    #open("./COORDS_HO_faces.dat", "w") do f
        #
        # First pass:
        #
        ip  = tot_linear_poin + tot_edges_internal_nodes + 1
        gip::Int64  = 0
        # PERF: cache the cell_node_ids Table row to avoid 4*nelem fresh
        # SubArray allocations from Gridap on each access.
        _cache_node_ids = array_cache(mesh.cell_node_ids)
        for iface_g = 1:mesh.nelem #NOTICE: in 2D the faces are the elements themselves
            iel = iface_g
            gip = gtot_linear_poin + gtot_edges_internal_nodes + 1 + (face2pface[iel] - 1) * (ngl-2) * (ngl - 2)
            #GGNS numbering
            node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
            ip1 = node_ids[1]
            ip2 = node_ids[2]
            ip3 = node_ids[4]
            ip4 = node_ids[3]

            mesh.poin_in_face[iface_g, 1, 1]     = ip1
            mesh.poin_in_face[iface_g, ngl, 1]   = ip2
            mesh.poin_in_face[iface_g, ngl, ngl] = ip4
            mesh.poin_in_face[iface_g, 1, ngl]   = ip3
            
            x1, y1 = mesh.x[ip1], mesh.y[ip1]
            x2, y2 = mesh.x[ip2], mesh.y[ip2]
            x3, y3 = mesh.x[ip3], mesh.y[ip3]
            x4, y4 = mesh.x[ip4], mesh.y[ip4]
            z1, z2 = mesh.z[ip1], mesh.z[ip2]
            z3, z4 = mesh.z[ip3], mesh.z[ip4]

            for l=2:ngl-1
                ξ = lgl.ξ[l];

                for m=2:ngl-1
                    ζ = lgl.ξ[m];

                    mesh.x_ho[ip] = (x1*(1 - ξ)*(1 - ζ)*0.25
                                        + x2*(1 + ξ)*(1 - ζ)*0.25
                                + x3*(1 + ξ)*(1 + ζ)*0.25
                                + x4*(1 - ξ)*(1 + ζ)*0.25)

                    mesh.y_ho[ip] =  (y1*(1 - ξ)*(1 - ζ)*0.25
		                      + y2*(1 + ξ)*(1 - ζ)*0.25
		                      + y3*(1 + ξ)*(1 + ζ)*0.25
		                      + y4*(1 - ξ)*(1 + ζ)*0.25)

                    # Bilinear in 3D for a manifold element; the radial snap
                    # onto the shell happens once, afterwards.
                    if mesh.lmanifold
                        mesh.z_ho[ip] = (z1*(1 - ξ)*(1 - ζ)*0.25
                                       + z2*(1 + ξ)*(1 - ζ)*0.25
                                       + z3*(1 + ξ)*(1 + ζ)*0.25
                                       + z4*(1 - ξ)*(1 + ζ)*0.25)
                    end

                    mesh.poin_in_face[iface_g, l, m] = ip
                    #NEW ORDERING
                    mesh.connijk[iel, m, ngl-l+1] = ip

                    mesh.ip2gip[ip] = gip
                    #OLD ORDERING
                    #mesh.connijk[iel, m, l] = ip
                    #@printf(f, " %.6f %.6f 0.000000 %d\n", mesh.x_ho[ip],  mesh.y_ho[ip], ip)
                    
	                ip = ip + 1
	                gip = gip + 1
                end
            end
        end
    #end #do f

    #
    # Second pass: populate mesh.conn[1:8+el_edges_internal_nodes+el_faces_internal_nodes, ∀ elem]\n")
    #
    cache_face_ids = array_cache(mesh.cell_face_ids) # allocation here    
    for iel = 1:mesh.nelem
        iface_g = iel
        iconn = 1
        iterate = 1
        starter = 2
        ender = ngl-1
        while (iconn <= (ngl-2)^2)
            m=starter
            for l=starter:ender
                ip = mesh.poin_in_face[iface_g, l, m]
                mesh.conn[iel, 2^mesh.nsd + el_edges_internal_nodes + iconn] = ip
                iconn = iconn + 1
            end
            if (iconn > (ngl-2)^2) break end 
            l=ender
            for m=starter+1:ender
                ip = mesh.poin_in_face[iface_g, l, m]
                mesh.conn[iel, 2^mesh.nsd + el_edges_internal_nodes + iconn] = ip
                iconn = iconn + 1
            end
            if (iconn > (ngl-2)^2) break end
            m=ender
            for l=ender-1:-1:starter
                ip = mesh.poin_in_face[iface_g, l, m]
                mesh.conn[iel, 2^mesh.nsd + el_edges_internal_nodes + iconn] = ip
                iconn = iconn + 1
            end
            if (iconn > (ngl-2)^2) break end
            l=starter
            for m=ender-1:-1:starter+1
                ip = mesh.poin_in_face[iface_g, l, m]
                mesh.conn[iel, 2^mesh.nsd + el_edges_internal_nodes + iconn] = ip
                iconn = iconn + 1
            end
            starter = starter+1
            ender = ender-1 
        end 
        
    end
    
    for iel = 1:mesh.nelem
        iter =1
        for m=ngl-1:-1:2
            mesh.connijk[iel,1,m] = mesh.conn[iel,4+iter]
            iter = iter+1
        end
        for m=2:ngl-1
            mesh.connijk[iel,m,1] = mesh.conn[iel,4+iter]
            iter = iter+1
        end
        for m=2:ngl-1
            mesh.connijk[iel,ngl,m] = mesh.conn[iel,4+iter]
            iter = iter+1
        end
        for m=ngl-1:-1:2
            mesh.connijk[iel,m,ngl] = mesh.conn[iel,4+iter]
            iter = iter+1
        end
    end
    for iel =1:mesh.nelem
        #      show(stdout, "text/plain", mesh.connijk[iel,:,:]')
    end

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ FACES DONE"; msg_rank = rank, suppress = mesh.msg_suppress)

end

function  add_high_order_nodes_faces!(mesh::St_mesh, lgl, SD::NSD_3D, face2pface)

    if (mesh.nop < 2) return end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ FACES"; msg_rank = rank, suppress = mesh.msg_suppress)
    
    x1, y1, z1 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x2, y2, z2 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x3, y3, z3 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x4, y4, z4 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    
    ξ::typeof(lgl.ξ[1]) = 0.0
    ζ::typeof(lgl.ξ[1]) = 0.0
    
    ngl                      = mesh.nop + 1
    tot_linear_poin          = mesh.npoin_linear
    gtot_linear_poin          = mesh.gnpoin_linear
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    gtot_edges_internal_nodes = mesh.gnedges*(ngl-2)
    tot_faces_internal_nodes = mesh.nfaces*(ngl-2)*(ngl-2)
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)*(ngl-2)*(ngl-2)

    el_edges_internal_nodes  = mesh.NEDGES_EL*(ngl-2)
    el_faces_internal_nodes  = mesh.NFACES_EL*(ngl-2)*(ngl-2)
    
    #Increase number of grid points from linear count to total high-order points
    mesh.npoin = mesh.npoin_linear + tot_edges_internal_nodes + tot_faces_internal_nodes + tot_vol_internal_nodes
    

    if length(mesh.x_ho) < mesh.npoin
        resize!(mesh.x_ho, (mesh.npoin))
    end
    if length(mesh.y_ho) < mesh.npoin
        resize!(mesh.y_ho, (mesh.npoin))
    end
    if length(mesh.z_ho) < mesh.npoin
        resize!(mesh.z_ho, (mesh.npoin))
    end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    #open("./COORDS_HO_faces_$rank.dat", "w") do f
    #open("./COORDS_HO_faces.dat", "w") do f
        #
        # First pass:
        #
        ip  = tot_linear_poin + tot_edges_internal_nodes + 1
        gip::Int64  = 0
        for iface_g = 1:mesh.nfaces
            gip = gtot_linear_poin + gtot_edges_internal_nodes + 1 + (face2pface[iface_g] - 1) * (ngl-2) * (ngl - 2)
            
            #GGNS numbering
            ip1 = mesh.conn_unique_faces[iface_g][1]
            ip2 = mesh.conn_unique_faces[iface_g][2]
            ip3 = mesh.conn_unique_faces[iface_g][4]
            ip4 = mesh.conn_unique_faces[iface_g][3]

            mesh.poin_in_face[iface_g, 1, 1]     = ip1
            mesh.poin_in_face[iface_g, ngl, 1]   = ip2
            mesh.poin_in_face[iface_g, ngl, ngl] = ip3#ip4
            mesh.poin_in_face[iface_g, 1, ngl]   = ip4#ip3
            
            x1, y1, z1 = mesh.x[ip1], mesh.y[ip1], mesh.z[ip1]
            x2, y2, z2 = mesh.x[ip2], mesh.y[ip2], mesh.z[ip2]
            x3, y3, z3 = mesh.x[ip3], mesh.y[ip3], mesh.z[ip3]
            x4, y4, z4 = mesh.x[ip4], mesh.y[ip4], mesh.z[ip4]
            

            for l=2:ngl-1
                ξ = lgl.ξ[l];
                
                for m=2:ngl-1
                    ζ = lgl.ξ[m];
                    
	            mesh.x_ho[ip] =  (x1*(1 - ξ)*(1 - ζ)*0.25
                                      + x2*(1 + ξ)*(1 - ζ)*0.25
		                      + x3*(1 + ξ)*(1 + ζ)*0.25			
		                      + x4*(1 - ξ)*(1 + ζ)*0.25)
                    
                    mesh.y_ho[ip] =  (y1*(1 - ξ)*(1 - ζ)*0.25
                                    + y2*(1 + ξ)*(1 - ζ)*0.25
                                    + y3*(1 + ξ)*(1 + ζ)*0.25
                                    + y4*(1 - ξ)*(1 + ζ)*0.25)
                    
                    mesh.z_ho[ip] =  (z1*(1 - ξ)*(1 - ζ)*0.25
                                    + z2*(1 + ξ)*(1 - ζ)*0.25
                                    + z3*(1 + ξ)*(1 + ζ)*0.25
                                    + z4*(1 - ξ)*(1 + ζ)*0.25)

                    mesh.poin_in_face[iface_g, l, m] = ip
                    mesh.ip2gip[ip] = gip
                    
                    #@printf(f, " %.6f %.6f %.6f %d %d\n", mesh.x_ho[ip],  mesh.y_ho[ip], mesh.z_ho[ip], ip, gip)

                    # mesh.connijk[iel, m, ngl-l+1] = ip #<==== need to build this 
                    
	                ip = ip + 1
                    gip = gip + 1
                end
            end
        end
    #end #do f

    #
    # Second pass: populate mesh.conn[1:8+el_edges_internal_nodes+el_faces_internal_nodes, ∀ elem]\n")
    #
    # typed barrier: mesh fields are untyped (this pass was dispatched per node)
    _ho_faces_conn!(mesh.conn, mesh.connijk, mesh.poin_in_face, mesh.cell_face_ids, Int(mesh.nelem), Int(ngl),
                    Int(2^mesh.nsd), Int(el_edges_internal_nodes))
    #show(stdout, "text/plain", mesh.conn')
    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ FACES DONE"; msg_rank = rank, suppress = mesh.msg_suppress)

end

function  add_high_order_nodes_volumes!(mesh::St_mesh, lgl, SD::NSD_2D, elm2pelm)
    nothing
end

function add_high_order_nodes_2D_gmsh_dg!(mesh::St_mesh, lgl, model)
    # DG numbering with duplicated interface DOFs, matching the 1D DG builder:
    #   ip = (iel-1)*ngl^2 + (j-1)*ngl + i;  connijk[iel,i,j] = ip
    # Tensor lattice matches the CG convention (i ascending in x, j in y),
    # so compute_element_size! returns the same Delem and dt is unchanged.
    # Corners via the same node_ids->slot map mod_mesh_read_gmsh! uses;
    # interiors by bilinear interpolation over (lgl.ksi[i], lgl.ksi[j]).
    # Coordinates written to mesh.x/mesh.y directly (npoin_linear keeps its
    # Gridap vertex meaning). coords is written in the upstream (ndims × npoin) orientation 
    # alongside x/y, so the planned x/y → coords migration reduces to deleting x/y writes. 
    # Corner coords are read from Gridap node_coords,
    # NOT mesh.x: DG ids overlap the vertex id range and mesh.x is being
    # overwritten in this very loop.
    # Re-assert the DG count: the CG builders recompute mesh.npoin from CG
    # arithmetic internally (add_high_order_nodes_edges!/faces!), clobbering
    # the pre-allocation override. This builder runs last, so this assignment
    # is what every downstream consumer sees.
    mesh.npoin = mesh.nelem * mesh.ngl * mesh.ngl
    node_coords = get_node_coordinates(get_grid(model))
    ngl = mesh.ngl
    _cache_node_ids = array_cache(mesh.cell_node_ids)
    for iel = 1:mesh.nelem
        node_ids = getindex!(_cache_node_ids, mesh.cell_node_ids, iel)
        x11, y11 = node_coords[node_ids[2]][1], node_coords[node_ids[2]][2]  # slot [1,1]
        x1n, y1n = node_coords[node_ids[1]][1], node_coords[node_ids[1]][2]  # slot [1,ngl]
        xnn, ynn = node_coords[node_ids[3]][1], node_coords[node_ids[3]][2]  # slot [ngl,ngl]
        xn1, yn1 = node_coords[node_ids[4]][1], node_coords[node_ids[4]][2]  # slot [ngl,1]
        for j = 1:ngl, i = 1:ngl
            ip = (iel-1)*ngl*ngl + (j-1)*ngl + i
            mesh.connijk[iel, i, j] = ip
            # Serial DG global indexing: every duplicated DOF is its own
            # global point, so ip2gip is the identity. This overwrites the
            # CG shared-entity gids the builders wrote and keeps the
            # gnpoin/gip2ip/gip2owner block downstream consistent without
            # gating it. Real DG global indexing for MPI is deferred
            # parallel work.
            mesh.ip2gip[ip] = ip
            ξ = lgl.ξ[i];  ζ = lgl.ξ[j]
            w11 = (1-ξ)*(1-ζ)*0.25;  wn1 = (1+ξ)*(1-ζ)*0.25
            w1n = (1-ξ)*(1+ζ)*0.25;  wnn = (1+ξ)*(1+ζ)*0.25
            mesh.x[ip] = w11*x11 + wn1*xn1 + w1n*x1n + wnn*xnn
            mesh.y[ip] = w11*y11 + wn1*yn1 + w1n*y1n + wnn*ynn
            mesh.coords[1, ip] = mesh.x[ip]
            mesh.coords[2, ip] = mesh.y[ip]
        end
    end
    return nothing
end

#
# DG (DiscGal) interior + periodic face list, 2D.
#
# Builds the flat face-pair arrays on St_mesh that surface_rhs_el!(::NSD_2D)
# loops over. One list; periodic pairs are ordinary rows found by centroid
# matching (the detect_periodic_ncf_parent_gels_2D! recipe with the filter
# inverted: keep the conforming pairs it discards). Local facet ids use the
# slice convention over the (i,j) lattice —
#     1 → connijk[e, 1, :]     2 → connijk[e, ngl, :]
#     3 → connijk[e, :, 1]     4 → connijk[e, :, ngl]
# — determined GEOMETRICALLY per face (slice-coincidence test), never from
# Gridap's cell_face_ids ordering: the Gridap reference-polytope edge order
# and the p4est glue order need not agree, and this list depends on neither.
# Must run inside the cached region of mod_mesh_read_gmsh! (its inputs
# facet_cell_ids / bdy_edge_* are cache-skip-listed and do not survive a
# cache hit; the flat-array products are cached). Serial semantics only for
# now (parallel DG indexing is deferred).
#
function build_dg_faces_2D!(mesh::St_mesh; native_periodic::Bool = false)
    ngl = mesh.ngl
    TF  = eltype(mesh.dg_face_nx)

    empty!(mesh.dg_face_eL);  empty!(mesh.dg_face_eR)
    empty!(mesh.dg_face_lfL); empty!(mesh.dg_face_lfR)
    empty!(mesh.dg_face_revR)
    empty!(mesh.dg_face_nx);  empty!(mesh.dg_face_ny); empty!(mesh.dg_face_Jf)

    empty!(mesh.dg_bfac_e);  empty!(mesh.dg_bfac_lf); empty!(mesh.dg_bfac_tag)
    empty!(mesh.dg_bfac_nx); empty!(mesh.dg_bfac_ny); empty!(mesh.dg_bfac_Jf)

    slice_ip(e, lfid, k) = lfid == 1 ? mesh.connijk[e, 1,   k] :
                           lfid == 2 ? mesh.connijk[e, ngl, k] :
                           lfid == 3 ? mesh.connijk[e, k,   1] :
                                       mesh.connijk[e, k, ngl]

    function cent(e)
        cx = zero(TF); cy = zero(TF)
        for (a, b) in ((1, 1), (1, ngl), (ngl, ngl), (ngl, 1))
            ip = mesh.connijk[e, a, b]
            cx += mesh.x[ip] / 4; cy += mesh.y[ip] / 4
        end
        return (cx, cy)
    end

    # Do slices (a,la) and (b,lb) hold the same physical nodes, forward or
    # reversed? usex/usey select which coordinates to compare (both for
    # interior faces; tangential-only for periodic pairs). sx/sy shift b's
    # coordinates: on a natively periodic mesh each side of the wrap keeps its
    # own coordinates, so the two slices of a face across the wrap differ by a
    # domain length in one direction.
    function slices_match(a, la, b, lb; usex::Bool=true, usey::Bool=true,
                          sx = zero(TF), sy = zero(TF))
        ip1 = slice_ip(a, la, 1); ipn = slice_ip(a, la, ngl)
        Lf  = hypot(mesh.x[ipn] - mesh.x[ip1], mesh.y[ipn] - mesh.y[ip1])
        tol = 1.0e-8 * Lf
        fwd = true; rev = true
        for k = 1:ngl
            ipa = slice_ip(a, la, k)
            ipf = slice_ip(b, lb, k)
            ipr = slice_ip(b, lb, ngl - k + 1)
            if usex
                fwd &= abs(mesh.x[ipa] - (mesh.x[ipf] + sx)) <= tol
                rev &= abs(mesh.x[ipa] - (mesh.x[ipr] + sx)) <= tol
            end
            if usey
                fwd &= abs(mesh.y[ipa] - (mesh.y[ipf] + sy)) <= tol
                rev &= abs(mesh.y[ipa] - (mesh.y[ipr] + sy)) <= tol
            end
            (fwd || rev) || return (false, false)
        end
        return (true, !fwd && rev)
    end

    # Unit normal of slice (e, lf), signed OUTWARD from element e, and the
    # face Jacobian (half the edge length on straight edges). Shared by the
    # interior/periodic pair list and by the physical boundary list: on an
    # interior face "outward from eL" is "toward eR", on a periodic face it
    # is "out of the domain, toward eR across the wrap", and on a boundary
    # face it is "out of the domain" — one convention, three uses.
    function face_normal(e, lf)
        ip1 = slice_ip(e, lf, 1); ipn = slice_ip(e, lf, ngl)
        tx = mesh.x[ipn] - mesh.x[ip1]; ty = mesh.y[ipn] - mesh.y[ip1]
        Lf = hypot(tx, ty)
        nx = ty / Lf; ny = -tx / Lf
        fcx = zero(TF); fcy = zero(TF)
        for k = 1:ngl
            ip = slice_ip(e, lf, k)
            fcx += mesh.x[ip] / ngl; fcy += mesh.y[ip] / ngl
        end
        ecx, ecy = cent(e)
        if nx * (fcx - ecx) + ny * (fcy - ecy) < 0
            nx = -nx; ny = -ny
        end
        return nx, ny, Lf / 2
    end

    function push_face!(eL, lfL, eR, lfR, rev)
        nx, ny, Jf = face_normal(eL, lfL)
        push!(mesh.dg_face_eL,  eL);  push!(mesh.dg_face_eR,  eR)
        push!(mesh.dg_face_lfL, lfL); push!(mesh.dg_face_lfR, lfR)
        push!(mesh.dg_face_revR, rev)
        push!(mesh.dg_face_nx, nx);   push!(mesh.dg_face_ny, ny)
        push!(mesh.dg_face_Jf, Jf)
    end

    function push_bfac!(e, lf, tag)
        nx, ny, Jf = face_normal(e, lf)
        push!(mesh.dg_bfac_e,  e);  push!(mesh.dg_bfac_lf, lf)
        push!(mesh.dg_bfac_nx, nx); push!(mesh.dg_bfac_ny, ny)
        push!(mesh.dg_bfac_Jf, Jf); push!(mesh.dg_bfac_tag, tag)
    end

    # --- interior faces: facet_cell_ids entries with two cells --------------
    # cell_face_ids position g → slice lfid. Discovered from the interior
    # faces, where both (e, lf) are known geometrically, and then USED to
    # place the physical boundary faces below — a boundary facet touches one
    # element, so there is no second slice to match it against. The census
    # at the end of this function checks every such placement against an
    # independent route: the boundary-edge table, whose point ids
    # (poin_in_bdy_edge) are rebuilt from connijk under DG, matched to a
    # slice by exact id. The map is well defined because every element's
    # (i,j) lattice is laid out from the same corner slot map; that is
    # asserted below rather than assumed, since the boundary list depends on it.
    conv_map = zeros(Int, 4)
    function note_conv!(e, f, lf)
        length(mesh.cell_face_ids) >= e && length(mesh.cell_face_ids[e]) == 4 || return
        g = findfirst(==(f), mesh.cell_face_ids[e])
        g === nothing && return
        if conv_map[g] == 0
            conv_map[g] = lf
        elseif conv_map[g] != lf
            error("build_dg_faces_2D!: cell_face_ids position $g maps to slice $(conv_map[g]) on one element and $lf on element $e — the local facet order is not uniform, so the physical boundary faces cannot be placed from it")
        end
    end
    # On a natively periodic mesh a face across the wrap joins two cells whose
    # slices differ by one domain length; those faces are matched with a shift.
    n_wrap = 0
    wrap_shifts = Tuple{TF,TF}[]
    if native_periodic
        Lx = maximum(mesh.x) - minimum(mesh.x)
        Ly = maximum(mesh.y) - minimum(mesh.y)
        wrap_shifts = [(Lx, zero(TF)), (-Lx, zero(TF)), (zero(TF), Ly), (zero(TF), -Ly)]
    end
    n_int = 0
    for f = 1:length(mesh.facet_cell_ids)
        cells = mesh.facet_cell_ids[f]
        length(cells) == 2 || continue
        a = cells[1]; b = cells[2]
        a != b || error("build_dg_faces_2D!: facet $f joins element $a to itself — mesh is one element wide in a periodic direction; DG face pairing needs at least two elements across each periodic direction")
        found = 0; mla = 0; mlb = 0; mrev = false
        for la = 1:4, lb = 1:4
            ok, rev = slices_match(a, la, b, lb)
            if ok
                found += 1; mla = la; mlb = lb; mrev = rev
            end
        end
        if found == 0 && native_periodic
            for (sx, sy) in wrap_shifts, la = 1:4, lb = 1:4
                ok, rev = slices_match(a, la, b, lb; sx = sx, sy = sy)
                if ok
                    found += 1; mla = la; mlb = lb; mrev = rev
                end
            end
            found == 1 && (n_wrap += 1)
        end
        found == 1 || error("build_dg_faces_2D!: facet $f (elements $a, $b) matched $found slice pairs, expected exactly 1 — numbering/geometry inconsistency")
        push_face!(a, mla, b, mlb, mrev)
        n_int += 1
        # Discover Gridap's local edge order empirically. Learned from BOTH
        # sides of the face: facet_cell_ids lists the lower element first, so
        # a facet is always a's x-max or y-max slice and never its x-min or
        # y-min one. Learning only from a leaves positions 1 and 3 of the map
        # at 0 forever (measured on hexa_TFI_10x20_periodic: [0, 2, 0, 3]),
        # and the boundary list below cannot place a facet on an element's
        # x-min or y-min side — which is every left and bottom wall there is.
        note_conv!(a, f, mla)
        note_conv!(b, f, mlb)
    end
    native_periodic && println(" # build_dg_faces_2D!: ", n_wrap, " of ", n_int, " interior faces matched across the wrap")
    println(" # build_dg_faces_2D!: cell_face_ids order → slice lfid map (1=x-min, 2=x-max, 3=y-min, 4=y-max; 0 = never observed): ", conv_map)
    sort(conv_map) == [1, 2, 3, 4] ||
        println(" # build_dg_faces_2D!: WARNING — the map is not a permutation of 1:4; a physical boundary facet on an unobserved side will be refused below")

    # --- periodic pairs: upstream's centroid match, filter inverted ---------
    function periodic_pairs!(tag::String)
        # Which axis is NORMAL to this tag's faces? Never inferred from the
        # tag's name — measured 2026-08-11 on hexa_TFI_10x20_periodic: the tag
        # names the axis the edge RUNS ALONG ("periodicx" = bottom/top edges,
        # y-normal; "periodicz" = left/right, x-normal — 2D remaps y→z) — and
        # not taken from any other routine's reading of these tags either.
        # Derived geometrically: each tagged element votes for the axis on
        # which it has a constant-coordinate slice at that axis's domain
        # extremum; corner elements vote both, the rest disambiguate; a tie is
        # a hard error.
        xlo, xhi = extrema(mesh.x); ylo, yhi = extrema(mesh.y)
        tolx = 1.0e-8 * (xhi - xlo); toly = 1.0e-8 * (yhi - ylo)
        vx = 0; vy = 0
        seen = Set{Int}()
        for iedge_bdy = 1:length(mesh.bdy_edge_type)
            mesh.bdy_edge_type[iedge_bdy] == tag || continue
            e = mesh.bdy_edge_in_elem[iedge_bdy]
            (e in seen) && continue
            push!(seen, e)
            for lf = 1:4
                sxlo = TF(Inf); sxhi = TF(-Inf); sylo = TF(Inf); syhi = TF(-Inf)
                for k = 1:ngl
                    ip = slice_ip(e, lf, k)
                    sxlo = min(sxlo, mesh.x[ip]); sxhi = max(sxhi, mesh.x[ip])
                    sylo = min(sylo, mesh.y[ip]); syhi = max(syhi, mesh.y[ip])
                end
                if (sxhi - sxlo) <= tolx && (abs(sxlo - xlo) <= tolx || abs(sxhi - xhi) <= tolx)
                    vx += 1
                end
                if (syhi - sylo) <= toly && (abs(sylo - ylo) <= toly || abs(syhi - yhi) <= toly)
                    vy += 1
                end
            end
        end
        (vx + vy) == 0 && return 0                # tag absent from this mesh
        vx == vy && error("build_dg_faces_2D!: cannot decide normal axis for tag $tag (votes x=$vx, y=$vy)")
        xnormal = vx > vy
        println(" # build_dg_faces_2D!: tag \"$tag\" → $(xnormal ? "x" : "y")-normal faces (votes x=$vx, y=$vy)")
        nc(ip) = xnormal ? mesh.x[ip] : mesh.y[ip]
        tc(ip) = xnormal ? mesh.y[ip] : mesh.x[ip]

        els = Int[]; lfs = Int[]; ncm = TF[]; tcm = TF[]
        for iedge_bdy = 1:length(mesh.bdy_edge_type)
            mesh.bdy_edge_type[iedge_bdy] == tag || continue
            e = mesh.bdy_edge_in_elem[iedge_bdy]
            for lf = 1:4                           # normal-constant slices of e
                ip1 = slice_ip(e, lf, 1); ipn = slice_ip(e, lf, ngl)
                Lf  = hypot(mesh.x[ipn] - mesh.x[ip1], mesh.y[ipn] - mesh.y[ip1])
                ncsum = zero(TF); tcsum = zero(TF); nclo = TF(Inf); nchi = TF(-Inf)
                for k = 1:ngl
                    ip = slice_ip(e, lf, k)
                    ncsum += nc(ip) / ngl; tcsum += tc(ip) / ngl
                    nclo = min(nclo, nc(ip)); nchi = max(nchi, nc(ip))
                end
                (nchi - nclo) <= 1.0e-8 * Lf || continue
                push!(els, e); push!(lfs, lf); push!(ncm, ncsum); push!(tcm, tcsum)
            end
        end
        isempty(els) && return 0
        lo_val, hi_val = extrema(ncm)
        span = hi_val - lo_val
        span > 0 || error("build_dg_faces_2D!: $tag candidates all at one coordinate — mesh/tag inconsistency")
        tolside = 1.0e-8 * span
        lo = Int[]; hi = Int[]
        for idx = 1:length(els)
            if abs(ncm[idx] - lo_val) <= tolside
                push!(lo, idx)
            elseif abs(ncm[idx] - hi_val) <= tolside
                push!(hi, idx)
            end   # element-interior normal-constant slices fall through — correct
        end
        length(lo) == length(hi) || error("build_dg_faces_2D!: $tag side counts differ ($(length(lo)) vs $(length(hi)))")
        # Pair by sorted tangential order — no float-keyed Dict. The former sigdigits=6
        # key was RELATIVE rounding, which cannot collapse ~1e-12 arithmetic noise around
        # a tangential centroid at exactly 0 (any domain-symmetric mesh, e.g. 5 elements
        # on [-5,5]), so the two sides produced distinct keys and pairing failed.
        # Sorted-order pairing needs no quantization; alignment is asserted per pair
        # with an ABSOLUTE tolerance below.
        sort!(lo; by = idx -> tcm[idx])
        sort!(hi; by = idx -> tcm[idx])
        tspan = length(lo) > 1 ?
            max(Float64(tcm[lo[end]] - tcm[lo[1]]), Float64(tcm[hi[end]] - tcm[hi[1]])) : 0.0
        tolt = 1.0e-6 * max(tspan, Float64(span))
        for k = 2:length(lo)
            (tcm[lo[k]] - tcm[lo[k-1]]) > tolt || error("build_dg_faces_2D!: duplicate $tag tangential key on the min side — degenerate/1-wide mesh")
            (tcm[hi[k]] - tcm[hi[k-1]]) > tolt || error("build_dg_faces_2D!: duplicate $tag tangential key on the max side — degenerate/1-wide mesh")
        end
        n = 0
        for k = 1:length(lo)
            imin = lo[k]; imax = hi[k]
            abs(tcm[imax] - tcm[imin]) <= tolt || error("build_dg_faces_2D!: $tag sorted-order pair mismatch at k=$k ($(tcm[imin]) vs $(tcm[imax])) — non-conforming periodic boundary?")
            eL = els[imax]; lfL = lfs[imax]        # L = max side → outward normal points +direction
            eR = els[imin]; lfR = lfs[imin]
            eL != eR || error("build_dg_faces_2D!: $tag pairs element $eL with itself — 1-element-wide direction; DG face pairing needs at least two elements across each periodic direction")
            ok, rev = xnormal ? slices_match(eL, lfL, eR, lfR; usex=false, usey=true) :
                                slices_match(eL, lfL, eR, lfR; usex=true,  usey=false)
            ok || error("build_dg_faces_2D!: $tag pair (elements $eL, $eR) does not align in either orientation — numbering inconsistency")
            push_face!(eL, lfL, eR, lfR, rev)
            n += 1
        end
        return n
    end

    n_per = periodic_pairs!("periodicx") + periodic_pairs!("periodicz")
    native_periodic && n_per != 0 &&
        error("build_dg_faces_2D!: $n_per periodic pairs built on a natively periodic mesh — the boundary-edge list still holds periodic-tagged edges, which should have been removed before the face list is built")

    # --- 2:1 mortar faces: from the p4est non-conforming glue ----------------
    empty!(mesh.dg_ncf_c);   empty!(mesh.dg_ncf_p);   empty!(mesh.dg_ncf_half)
    empty!(mesh.dg_ncf_lfc); empty!(mesh.dg_ncf_lfp)
    empty!(mesh.dg_ncf_nx);  empty!(mesh.dg_ncf_ny)
    empty!(mesh.dg_ncf_Jfc); empty!(mesh.dg_ncf_Jfp)
    empty!(mesh.dg_ncfp_p);  empty!(mesh.dg_ncfp_lfp)
    empty!(mesh.dg_ncfp_h1); empty!(mesh.dg_ncfp_h2)

    # Which slice of element e holds exactly the point ids ips[1:ngl], in that
    # order? Exact integer match against connijk — no tolerance, no coordinate
    # test. A reversed match is reported separately so the caller can refuse it.
    function slice_of(e, ips)
        for lf = 1:4
            fwd = true; rev = true
            for k = 1:ngl
                fwd &= slice_ip(e, lf, k) == ips[k]
                rev &= slice_ip(e, lf, ngl - k + 1) == ips[k]
            end
            fwd && return (lf, false)
            rev && return (lf, true)
        end
        return (0, false)
    end

    n_ncf = length(mesh.non_conforming_facets)
    n_ncf == mesh.num_ncf || error("build_dg_faces_2D!: non_conforming_facets has $n_ncf entries but num_ncf = $(mesh.num_ncf)")
    pface = Dict{Tuple{Int,Int},Int}()          # (p, lfp) → row in dg_ncfp_*
    for idx = 1:n_ncf
        c, p, _, half = mesh.non_conforming_facets[idx]
        (half == 1 || half == 2) || error("build_dg_faces_2D!: mortar entry $idx has half = $half, expected 1 or 2")
        mesh.ad_lvl[c] == mesh.ad_lvl[p] + 1 || error("build_dg_faces_2D!: mortar entry $idx (child $c level $(mesh.ad_lvl[c]), parent $p level $(mesh.ad_lvl[p])) is not a one-level 2:1 face")
        ipc = @view mesh.IPc_list[:, idx]
        ipp = @view mesh.IPp_list[:, idx]
        lfc, revc = slice_of(c, ipc)
        lfp, revp = slice_of(p, ipp)
        lfc != 0 || error("build_dg_faces_2D!: child trace of mortar entry $idx (element $c) matches no slice of connijk")
        lfp != 0 || error("build_dg_faces_2D!: parent trace of mortar entry $idx (element $p) matches no slice of connijk")
        (revc || revp) && error("build_dg_faces_2D!: mortar entry $idx trace runs against the slice direction (child rev=$revc, parent rev=$revp) — the projection operators assume ascending traces")
        # normal from the child slice tangent, oriented out of the child (= toward the parent)
        tx = mesh.x[ipc[ngl]] - mesh.x[ipc[1]]; ty = mesh.y[ipc[ngl]] - mesh.y[ipc[1]]
        Lc = hypot(tx, ty)
        nx = ty / Lc; ny = -tx / Lc
        fcx = zero(TF); fcy = zero(TF)
        for k = 1:ngl
            fcx += mesh.x[ipc[k]] / ngl; fcy += mesh.y[ipc[k]] / ngl
        end
        ecx, ecy = cent(c)
        if nx * (fcx - ecx) + ny * (fcy - ecy) < 0
            nx = -nx; ny = -ny
        end
        Lp = hypot(mesh.x[ipp[ngl]] - mesh.x[ipp[1]], mesh.y[ipp[ngl]] - mesh.y[ipp[1]])
        push!(mesh.dg_ncf_c, c);        push!(mesh.dg_ncf_p, p)
        push!(mesh.dg_ncf_half, half)
        push!(mesh.dg_ncf_lfc, lfc);    push!(mesh.dg_ncf_lfp, lfp)
        push!(mesh.dg_ncf_nx, nx);      push!(mesh.dg_ncf_ny, ny)
        push!(mesh.dg_ncf_Jfc, Lc / 2); push!(mesh.dg_ncf_Jfp, Lp / 2)
        row = get!(pface, (p, lfp)) do
            push!(mesh.dg_ncfp_p, p); push!(mesh.dg_ncfp_lfp, lfp)
            push!(mesh.dg_ncfp_h1, 0); push!(mesh.dg_ncfp_h2, 0)
            length(mesh.dg_ncfp_p)
        end
        slot = half == 1 ? mesh.dg_ncfp_h1 : mesh.dg_ncfp_h2
        slot[row] == 0 || error("build_dg_faces_2D!: parent face (element $p, slice $lfp) has two children claiming half $half")
        slot[row] = idx
    end
    n_pf = length(mesh.dg_ncfp_p)
    for r = 1:n_pf
        (mesh.dg_ncfp_h1[r] != 0 && mesh.dg_ncfp_h2[r] != 0) || error("build_dg_faces_2D!: parent face (element $(mesh.dg_ncfp_p[r]), slice $(mesh.dg_ncfp_lfp[r])) is missing a child half")
    end

    # --- physical boundary faces: facet_cell_ids entries with ONE cell -----
    #
    # Everything the gmsh file tags that is not a periodic pair: the faces
    # where the domain ends. They are a separate list because they have no
    # second trace — surface_rhs_el! builds that trace from the case's
    # user_bc_dirichlet! (see dg_boundary_ghost!) and then runs the same
    # numerical flux as an interior face. Without this list a DG run on a
    # walled domain has no boundary term at all: the elements on the rim
    # keep the raw volume flux, mass leaves through the wall, and nothing
    # reports it.
    n_bdy = 0
    n_per_facets = 0
    n_untagged = 0
    for f = 1:length(mesh.facet_cell_ids)
        cells = mesh.facet_cell_ids[f]
        length(cells) == 1 || continue
        e   = cells[1]
        tag = f <= length(mesh.edge_type) ? mesh.edge_type[f] : nothing
        # Periodic edges are already rows of the interior list (periodic_pairs!);
        # "periodicy" is the 2D synonym of "periodicz" that the bdy_edge_type
        # remap normalizes but edge_type keeps verbatim, so match by prefix.
        if tag !== nothing && startswith(String(tag), "periodic")
            n_per_facets += 1
            continue
        end
        # An untagged boundary facet has no user routine to ask, so it gets
        # no row and therefore no correction — which IS a boundary condition:
        # F* = F_int, i.e. free/transmissive. Counted and printed rather than
        # skipped in silence, because on a domain meant to be closed it is
        # the difference between a wall and an open side, and the run would
        # otherwise look healthy while draining.
        # On an adapted mesh the mortar facets arrive here too: each coarse
        # parent facet and each hanging half-facet has one cell and no tag.
        # They are coupled by the mortar loop in surface_rhs_el!; the census
        # below tells them apart from free walls and accounts for every
        # untagged facet.
        if tag === nothing
            n_untagged += 1
            continue
        end
        String(tag) == "Laguerre" &&
            error("build_dg_faces_2D!: facet $f is tagged \"Laguerre\" — semi-infinite elements are not supported under :AD => DiscGal()")
        length(mesh.cell_face_ids) >= e && length(mesh.cell_face_ids[e]) == 4 ||
            error("build_dg_faces_2D!: element $e has no 4-entry cell_face_ids row — cannot place boundary facet $f")
        g = findfirst(==(f), mesh.cell_face_ids[e])
        g === nothing &&
            error("build_dg_faces_2D!: boundary facet $f is not listed among element $e's facets — topology inconsistency")
        lf = conv_map[g]
        lf == 0 &&
            error("build_dg_faces_2D!: cell_face_ids position $g was never observed on an interior face, so boundary facet $f cannot be placed. The mesh is one element wide in one direction; DG needs at least two elements across each direction")
        push_bfac!(e, lf, String(tag))
        n_bdy += 1
    end

    # --- census: every element side claimed by exactly one face object -------
    claimed = zeros(Int, mesh.nelem, 4)
    wall = falses(mesh.nelem, 4)
    for f = 1:length(mesh.dg_face_eL)
        claimed[mesh.dg_face_eL[f], mesh.dg_face_lfL[f]] += 1
        claimed[mesh.dg_face_eR[f], mesh.dg_face_lfR[f]] += 1
    end
    for idx = 1:n_ncf
        claimed[mesh.dg_ncf_c[idx], mesh.dg_ncf_lfc[idx]] += 1
    end
    for r = 1:n_pf
        claimed[mesh.dg_ncfp_p[r], mesh.dg_ncfp_lfp[r]] += 1
    end
    n_wall = 0
    for iedge_bdy = 1:length(mesh.bdy_edge_type)
        tag = mesh.bdy_edge_type[iedge_bdy]
        (tag == "periodicx" || tag == "periodicz") && continue
        e = mesh.bdy_edge_in_elem[iedge_bdy]
        lf, _ = slice_of(e, @view mesh.poin_in_bdy_edge[iedge_bdy, 1:ngl])
        lf != 0 || error("build_dg_faces_2D!: boundary edge $iedge_bdy (element $e, tag $tag) matches no slice of connijk")
        claimed[e, lf] += 1
        wall[e, lf] = true
        n_wall += 1
    end
    # Every boundary-flux row sits on a wall side found above, at most once.
    # The two routes share no input (topology and the conv_map there; the
    # boundary-edge table and exact point ids here), so this also checks
    # each row's placement.
    onwall = falses(mesh.nelem, 4)
    for b = 1:length(mesh.dg_bfac_e)
        e = mesh.dg_bfac_e[b]; lf = mesh.dg_bfac_lf[b]
        wall[e, lf] || error("build_dg_faces_2D!: boundary-flux row $b (element $e, slice $lf, tag $(mesh.dg_bfac_tag[b])) is not on a domain-boundary side — it would add a boundary flux to a face that is already coupled")
        onwall[e, lf] && error("build_dg_faces_2D!: element $e slice $lf carries two boundary-flux rows")
        onwall[e, lf] = true
    end
    n_bad = 0
    for e = 1:mesh.nelem, lf = 1:4
        if claimed[e, lf] != 1
            n_bad += 1
            n_bad <= 10 && println(" # build_dg_faces_2D!: element $e slice $lf claimed $(claimed[e, lf]) times")
        end
    end
    n_bad == 0 || error("build_dg_faces_2D!: face census failed — $n_bad element sides are not claimed exactly once (listed above); a missing or duplicated face would couple wrongly and silently")

    # Every one-cell facet is periodic, a tagged wall (a flux row), an
    # untagged wall (free/transmissive), or a mortar facet (a coarse parent
    # facet or a hanging half-facet). An unexplained one is coupled by
    # nothing that knows about it.
    n_free = n_wall - n_bdy
    # On a natively periodic mesh a periodic-tagged one-cell facet is a piece of
    # a non-conforming face across the wrap: a refined facet can keep its tag,
    # but the facet is a mortar facet like the untagged ones.
    n_unpaired = native_periodic ? n_untagged + n_per_facets : n_untagged
    n_unpaired == n_free + n_pf + n_ncf || error("build_dg_faces_2D!: $n_unpaired untagged one-cell facets (counting periodic-tagged ones on a natively periodic mesh), but $n_free untagged walls + $n_pf mortar parent facets + $n_ncf hanging half-facets = $(n_free + n_pf + n_ncf) — an unexplained facet")
    println(" # build_dg_faces_2D!: ", n_int, " interior + ", n_per, " periodic = ",
            length(mesh.dg_face_eL), " conforming faces; ", n_pf, " mortar parent faces (",
            n_ncf, " child halves); ", n_wall, " wall sides (", n_bdy, " with a boundary flux, ",
            n_free, " free/transmissive); census ",
            4 * mesh.nelem, "/", 4 * mesh.nelem, " element sides claimed once")
    println(" # build_dg_faces_2D!: one-cell facets: ", native_periodic ? 0 : n_per_facets, " periodic, ", n_bdy,
            " tagged walls, ", n_free, " untagged walls, ", n_pf + n_ncf, " mortar")
end

function  add_high_order_nodes_volumes!(mesh::St_mesh, lgl, SD::NSD_3D, elm2pelm)

    if (mesh.nop < 2) return end
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ VOLUMES"; msg_rank = rank, suppress = mesh.msg_suppress)
    
    
    x1, y1, z1 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x2, y2, z2 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x3, y3, z3 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x4, y4, z4 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x5, y5, z5 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x6, y6, z6 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x7, y7, z7 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    x8, y8, z8 = TFloat(0.0), TFloat(0.0), TFloat(0.0)
    
    ξ::typeof(lgl.ξ[1]) = 0.0
    η::typeof(lgl.ξ[1]) = 0.0
    ζ::typeof(lgl.ξ[1]) = 0.0

    ngl                      = mesh.nop + 1
    tot_linear_poin          = mesh.npoin_linear
    gtot_linear_poin          = mesh.gnpoin_linear
    tot_edges_internal_nodes = mesh.nedges*(ngl-2)
    gtot_edges_internal_nodes = mesh.gnedges*(ngl-2)
    tot_faces_internal_nodes = mesh.nfaces*(ngl-2)*(ngl-2)
    gtot_faces_internal_nodes = mesh.gnfaces*(ngl-2)*(ngl-2)
    tot_vol_internal_nodes   = mesh.nelem*(ngl-2)*(ngl-2)*(ngl-2)

    el_edges_internal_nodes  = mesh.NEDGES_EL*(ngl-2)
    el_faces_internal_nodes  = mesh.NFACES_EL*(ngl-2)*(ngl-2)
    el_vol_internal_nodes    = (ngl-2)*(ngl-2)*(ngl-2)
    conn_vol_poin::Array{TInt, 4}  = zeros(mesh.ngl, mesh.ngl, mesh.ngl,mesh.nelem)
    #Increase number of grid points from linear count to titak high-order points
    mesh.npoin = tot_linear_poin + tot_edges_internal_nodes + tot_faces_internal_nodes + tot_vol_internal_nodes
    
    if length(mesh.x_ho) < mesh.npoin
        resize!(mesh.x_ho, (mesh.npoin))
    end
    if length(mesh.y_ho) < mesh.npoin
        resize!(mesh.y_ho, (mesh.npoin))
    end
    if length(mesh.z_ho) < mesh.npoin
        resize!(mesh.z_ho, (mesh.npoin))
    end

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    gip::Int64  = 0
    #open("./COORDS_HO_faces_$rank.dat", "w") do f
    #open("./COORDS_HO_vol.dat", "w") do f
        # typed barriers: mesh fields are untyped, so these loops were dynamically
        # dispatched per node (top self-time lines of the B re-adaptation profile)
        _ho_vol_coords!(mesh.cell_node_ids, mesh.x, mesh.y, mesh.z, mesh.x_ho, mesh.y_ho, mesh.z_ho,
                        conn_vol_poin, mesh.connijk, mesh.ip2gip, lgl.ξ, elm2pelm, Int(mesh.nelem), Int(ngl),
                        Int(tot_linear_poin + tot_edges_internal_nodes + tot_faces_internal_nodes + 1),
                        Int(gtot_linear_poin + gtot_edges_internal_nodes + gtot_faces_internal_nodes + 1))
    #end # do f 
    #open("./CONNIJK.dat", "w") do f
        _ho_vol_conn!(mesh.conn, conn_vol_poin, Int(mesh.nelem), Int(ngl),
                      Int(8 + el_edges_internal_nodes + el_faces_internal_nodes))
    #end # do f


    #show(stdout, "text/plain", mesh.conn')
    #for iel = 1:mesh.nelem
    #    show(stdout, "text/plain", mesh.connijk[iel,:,:,:])
    #end

    println_rank(" # POPULATE GRID with SPECTRAL NODES ............................ VOLUMES DONE"; msg_rank = rank, suppress = mesh.msg_suppress)

end

function mod_mesh_build_mesh!(mesh::St_mesh, interpolation_nodes, backend)

    if (mesh.nsd > 1)
        @error(" USE GMSH to build a higher-dimensional grid!")
    end
    
    println(" # BUILD LINEAR CARTESIAN GRID ............................")
    
    mesh.npoin_linear = mesh.npx
    mesh.npoin        = mesh.npoin_linear #This will be updated for high order grids
    mesh.nelem        = mesh.npx - 1
    
    Δx::TFloat=0.0
    resize!(mesh.Δx, mesh.nelem)
    
    Δx = abs(mesh.xmax - mesh.xmin)/(mesh.nelem)
    mesh.npoin = mesh.npx

    mesh.coords[1, 1] = mesh.xmin
    mesh.x[1] = mesh.xmin
    for i = 2:mesh.npx
        mesh.x[i] = mesh.x[i-1] + Δx
        mesh.coords[1, i] = mesh.coords[1, i-1] + Δx
        mesh.Δx[i-1] = Δx #Constant for the sake of simplicity in 1D problems. This may change later
    end
    mesh.NNODES_EL  = 2
    
    println(" # 1D NATIVE LINEAR GRID PROPERTIES")
    println(" # N. elements       : ", mesh.nelem)
    println(" # N. points         : ", mesh.npoin_linear)
    println(" # 1D NATIVE LINEAR GRID PROPERTIES ...................... END")
    
    ngl                     = mesh.nop + 1
    tot_linear_poin         = mesh.npoin_linear    
    tot_vol_internal_nodes  = mesh.nelem*(ngl-2)  
    el_vol_internal_nodes   = (ngl-2)
    
    #Update number of grid points from linear count to total high-order points
    mesh.npoin = tot_linear_poin + tot_vol_internal_nodes
    
    if (mesh.nop > 1)
        println(" # 1D NATIVE HIGH-ORDER GRID PROPERTIES")
        println(" # N. volumes internal points : ", tot_vol_internal_nodes)
        println(" # N. total high order points : ", mesh.npoin)
        println(" # 1D NATIVE HIGH-ORDER GRID PROPERTIES ...................... END")
    end
    
    
    # Resize (using resize! from ElasticArrays) as needed
    resize!(mesh.x, (mesh.npoin))
    resize!(mesh.coords[1, :], (mesh.npoin))
    mesh.npoin_el = ngl
    #allocate mesh.conn and reshape it
    mesh.conn = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.npoin_el))
    mesh.connijk = KernelAbstractions.zeros(backend, TInt, Int64(mesh.nelem), Int64(mesh.ngl), 1, 1)
    for iel = 1:mesh.nelem
        mesh.conn[iel, 1] = iel
        mesh.conn[iel, 2] = iel + 1

        mesh.connijk[iel, 1] = iel
        mesh.connijk[iel, mesh.ngl] = iel + 1
    end
    
    #Add high-order nodes
    if inputs[:AD] == DiscGal()
        add_high_order_nodes_1D_native_mesh_dg!(mesh, interpolation_nodes, backend)
    else
        add_high_order_nodes_1D_native_mesh!(mesh, interpolation_nodes, backend)
    end

    mesh.nelem_semi_inf = 0
    if (inputs[:llaguerre_1d_right]) mesh.nelem_semi_inf +=1 end 
    if (inputs[:llaguerre_1d_left]) mesh.nelem_semi_inf +=1 end
    if (mesh.nelem_semi_inf == 0) mesh.nelem_semi_inf = 1 end  
    mesh.connijk_lag = KernelAbstractions.zeros(backend,TInt, Int64(mesh.nelem_semi_inf), Int64(mesh.ngr), 1, 1)
    mesh.npoin_original = mesh.npoin
    if (inputs[:llaguerre_1d_right])
        x = KernelAbstractions.zeros(backend, TFloat, mesh.npoin+mesh.ngr-1)      
        x[1:mesh.npoin] .= mesh.coords[1, 1:mesh.npoin]
        gr = basis_structs_ξ_ω!(LGR(), mesh.ngr-1,inputs[:laguerre_beta],backend)
        mesh.connijk_lag[1,1,1] = mesh.npoin_linear 
        for i=2:mesh.ngr
            ip = mesh.npoin+i-1
            mesh.connijk_lag[1,i,1] = ip
            x[ip] = mesh.xmax + inputs[:yfac_laguerre]*gr.ξ[i]
        end    
        mesh.npoin = mesh.npoin + mesh.ngr-1
        mesh.x = x
        #mesh.coords[1, :] = x[:]
    end
    if (inputs[:llaguerre_1d_left])
        e = min(2,mesh.nelem_semi_inf)
        x = zeros(Float64,mesh.npoin+mesh.ngr-1)
        x[1:mesh.npoin] .= mesh.x[1:mesh.npoin]
        gr = basis_structs_ξ_ω!(LGR(), mesh.ngr-1,inputs[:laguerre_beta],backend)
        mesh.connijk_lag[e,1,1] = 1
        for i=2:mesh.ngr
            ip = mesh.npoin+i-1
            mesh.connijk_lag[e,i,1] = ip
            x[ip] = mesh.xmin - inputs[:yfac_laguerre]*gr.ξ[i]
        end
        mesh.npoin = mesh.npoin + mesh.ngr-1
        mesh.x = x
        #mesh.coords[1, :] = x[:]
    end 
    mesh.coords = KernelAbstractions.zeros(CPU(), TFloat, 3, Int64(mesh.npoin))     # 3 rows always — see the note at the gmsh fill
    mesh.coords[1, :] = mesh.x[:]
    #plot_1d_grid(mesh)
    resize!(mesh.y, (mesh.npoin))
    println(" # BUILD LINEAR CARTESIAN GRID ............................ DONE")
    
end


"""
    read_ad_lvl_from_p4est(pXest_type, ptr_pXest) -> Vector{TInt}

Walk the local trees of a p4est/p8est forest and return the level of every
local leaf quadrant, in p4est ordering.  This ordering matches the
Jexpresso mesh element ordering when the mesh is built directly from
the same forest (e.g. after an AMR restart via `load_p4est_checkpoint_model`).

Dispatches on 2D (`p4est_tree_t`/`p4est_quadrant_t`) vs 3D
(`p8est_tree_t`/`p8est_quadrant_t`) — these have different memory layouts,
so reading a 2D forest with the 3D struct types silently misreads garbage.
Mirrors the same 2D/3D dispatch already used by write_p4est_checkpoint /
load_p4est_checkpoint_model.
"""
function read_ad_lvl_from_p4est(pXest_type, ptr_pXest)
    TreeT, QuadT = pXest_type isa GridapP4est.P4estType ?
        (P4est_wrapper.p4est_tree_t, P4est_wrapper.p4est_quadrant_t) :
        (P4est_wrapper.p8est_tree_t, P4est_wrapper.p8est_quadrant_t)

    forest    = unsafe_load(ptr_pXest)
    trees_arr = unsafe_load(forest.trees)          # sc_array_t of {p4est,p8est}_tree_t
    levels    = TInt[]
    for t in forest.first_local_tree:forest.last_local_tree
        tree_ptr = Ptr{TreeT}(
            trees_arr.array + t * trees_arr.elem_size)
        tree   = unsafe_load(tree_ptr)
        n_quads = Int(tree.quadrants.elem_count)
        for q in 0:n_quads-1
            quad_ptr = Ptr{QuadT}(
                tree.quadrants.array + q * tree.quadrants.elem_size)
            quad = unsafe_load(quad_ptr)
            push!(levels, TInt(quad.level))
        end
    end
    return levels
end

"""
    load_p4est_checkpoint_model(base_model, forest_file) -> OctreeDistributedDiscreteModel

Load a p4est forest checkpoint saved by `write_p4est_checkpoint` and build a full
`OctreeDistributedDiscreteModel` from it.

`base_model` should be the coarse (or preadapted) `OctreeDistributedDiscreteModel`
built from the original .msh file — its `coarse_model` and `ptr_pXest_connectivity`
provide the geometric context for the loaded forest.  All MPI ranks call collectively.
"""
function load_p4est_checkpoint_model(base_model, forest_file::String)
    # PERF: the `::OctreeDistributedDiscreteModel` annotation was
    # dropped from the signature so this function parses without
    # `using GridapP4est`. The lazy load below guarantees the package
    # is available for the `OctreeDistributedDiscreteModel(...)` and
    # `P4est_wrapper.p8est_*` references in the body. Callers always
    # pass a real OctreeDistributedDiscreteModel — there is only one
    # method, so dispatch behaviour is unchanged.
    _ensure_amr_loaded!()
    pXest_type = base_model.pXest_type
    parts      = base_model.parts

    # Load forest (MPI-collective). p4est_load/p8est_load also fill
    # *connectivity_ref with a freshly allocated connectivity that we leave
    # to be GCed — we use the Gridap-managed connectivity from base_model
    # throughout.
    # Dispatch on 2D (p4est_load) vs 3D (p8est_load) to avoid passing the
    # wrong struct type — mirrors write_p4est_checkpoint's save-side dispatch.
    # p4est_load aborts ("num procs mismatch") on another rank count; the _ext form with
    # autopartition ignores the saved partition and makes it uniform. The writing rank
    # count is that of the dump's VTU pieces next to the forest file.
    nwriters = let d = dirname(forest_file), b = splitext(basename(forest_file))[1]
        count(f -> startswith(f, b * "_") && endswith(f, ".vtu"), readdir(d))
    end
    autop = Cint(nwriters == MPI.Comm_size(get_mpi_comm()) ? 0 : 1)
    MPI.Comm_rank(get_mpi_comm()) == 0 && autop == 1 &&
        println(" # AMR restart: forest written by $nwriters ranks, loading on $(MPI.Comm_size(get_mpi_comm())) (uniform partition, then by column)")
    if pXest_type isa GridapP4est.P4estType
        connectivity_ref = Ref{Ptr{P4est_wrapper.p4est_connectivity_t}}()
        loaded_ptr_pXest = P4est_wrapper.p4est_load_ext(
            forest_file,
            get_mpi_comm(),
            Csize_t(0),      # no per-quadrant data stored
            Cint(0),         # do not read payload
            autop,           # autopartition on another rank count
            Cint(0),         # broadcasthead
            C_NULL,
            connectivity_ref)
    else
        connectivity_ref = Ref{Ptr{P4est_wrapper.p8est_connectivity_t}}()
        loaded_ptr_pXest = P4est_wrapper.p8est_load_ext(
            forest_file,
            get_mpi_comm(),
            Csize_t(0),      # no per-quadrant data stored
            Cint(0),         # do not read payload
            autop,           # autopartition on another rank count
            Cint(0),         # broadcasthead
            C_NULL,
            connectivity_ref)
    end

    # DBG_FOREST_CMP: compare the connectivity read from the checkpoint file with
    # the one the base model was built with.  A mismatch means the forest's tree
    # numbering cannot be reinterpreted with base_model.ptr_pXest_connectivity.
    if get(ENV, "JEXPRESSO_DBG_FOREST", "0") == "1" && MPI.Comm_rank(get_mpi_comm()) == 0
        let co_base = base_model.ptr_pXest_connectivity,
            co_file = connectivity_ref[]
            nb = co_base[].num_trees
            nf = co_file[].num_trees
            println(" # [FOREST-CMP] num_trees: base_connectivity=$nb file_connectivity=$nf")
            println(" # [FOREST-CMP] num_vertices: base=$(co_base[].num_vertices) file=$(co_file[].num_vertices)")
        end
    end

    # Ghost layer and lnodes for a non-conforming (AMR) forest
    ptr_ghost  = GridapP4est.setup_pXest_ghost(pXest_type, loaded_ptr_pXest)
    ptr_lnodes = GridapP4est.setup_pXest_lnodes_nonconforming(pXest_type, loaded_ptr_pXest, ptr_ghost)

    # Build Gridap distributed mesh from the loaded forest.
    # base_model.coarse_model (GmshDiscreteModel) provides physical coordinates.
    fmodel, nc_glue = GridapP4est.setup_non_conforming_distributed_discrete_model(
        pXest_type,
        GridapP4est.PXestUniformRefinementRuleType(),
        parts,
        base_model.coarse_model,
        base_model.ptr_pXest_connectivity,
        loaded_ptr_pXest,
        ptr_ghost,
        ptr_lnodes)

    GridapP4est.pXest_ghost_destroy(pXest_type, ptr_ghost)
    GridapP4est.pXest_lnodes_destroy(pXest_type, ptr_lnodes)

    Dc = num_cell_dims(base_model.dmodel)
    Dp = num_point_dims(base_model.dmodel)

    return OctreeDistributedDiscreteModel(Dc, Dp,
        parts,
        fmodel,
        nc_glue,
        base_model.coarse_model,
        base_model.ptr_pXest_connectivity,
        loaded_ptr_pXest,
        pXest_type,
        GridapP4est.PXestUniformRefinementRuleType(),
        false,         # does not own connectivity (base_model owns it)
        base_model)    # gc_ref: keep base_model alive
end

#
# Build mesh.coords (3, npoin) from the per-direction arrays mesh.x/y/z.
# coords ALWAYS HAS THREE ROWS (see the note where this is called at the end of
# mod_mesh_mesh_driver). Guard on the SOURCE arrays: a 1D or 2D grid leaves
# mesh.y/mesh.z short or empty, and the unfilled rows stay zero, which is
# exactly what mesh.y/mesh.z read as there.
#
function fill_coords_from_xyz!(mesh)
    mesh.coords = KernelAbstractions.zeros(CPU(), TFloat, 3, Int64(mesh.npoin))
    length(mesh.x) >= mesh.npoin && (mesh.coords[1, :] = mesh.x[1:mesh.npoin])
    length(mesh.y) >= mesh.npoin && (mesh.coords[2, :] = mesh.y[1:mesh.npoin])
    length(mesh.z) >= mesh.npoin && (mesh.coords[3, :] = mesh.z[1:mesh.npoin])
    return mesh
end

function mod_mesh_mesh_driver(inputs::Dict, nparts, distribute, args...)
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    lpreadapt = inputs[:lpreadapt]
    max_ad_lv = inputs[:preadapt_max_level]

    adapt_flags, partitioned_model_coarse, omesh = _handle_optional_args4amr(args...)
    
    partitioned_model = nothing
    if (haskey(inputs, :lread_gmsh) && inputs[:lread_gmsh]==true)
        
        println_rank(" # Read gmsh grid and populate with high-order points "; msg_rank = rank, suppress = omesh == !isnothing)
        
        
        
        # Read gmsh grid using the GridapGmsh reader
        n2o_ele_map = nothing
        if isnothing(adapt_flags)
            # Initialize mesh struct: the arrays length will be increased in mod_mesh_read_gmsh
            mesh_tmp = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
                                        nop=TInt(inputs[:nop]),
                                        ngr=TInt(inputs[:nop_laguerre]+1),
                                        SD=NSD_1D())
            partitioned_model_tmp = mod_mesh_read_gmsh!(mesh_tmp, inputs, nparts, distribute)
            if lpreadapt
                current_max_ad_lv = 0
                mesh_r            = mesh_tmp
                p_model_r         = partitioned_model_tmp
                mesh_r_o          = mesh_tmp
                p_model_r_o       = partitioned_model_tmp
                while current_max_ad_lv < max_ad_lv
                    prev_max_ad_lv = current_max_ad_lv
                    mesh_r = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
                                            nop=TInt(inputs[:nop]),
                                            ngr=TInt(inputs[:nop_laguerre]+1),
                                            SD=NSD_1D())
                    preadapt_flags = KernelAbstractions.zeros(CPU(), TInt, Int64(mesh_r_o.nelem))
                    # the pre-adaptation criteria read mesh.coords, which is otherwise only
                    # filled at the end of this driver (below): fill it for this mesh first
                    fill_coords_from_xyz!(mesh_r_o)
                    do_preadapt!(preadapt_flags, inputs, mesh_r_o)
                    mesh_r_o.lneed_redistribute = false
                    p_model_r, n2o_ele_map_tmp = mod_mesh_read_gmsh!(mesh_r, inputs, nparts, distribute, preadapt_flags, p_model_r_o, mesh_r_o)
                    current_max_ad_lv = MPI.Allreduce(maximum(mesh_r.ad_lvl), MPI.MAX, comm)
                    if current_max_ad_lv == prev_max_ad_lv
                        println(" No new refinement occurred: stop refining")
                        break
                    end
                    mesh_r_o          = mesh_r
                    p_model_r_o       = p_model_r
                end
                if (mesh_r.lneed_redistribute)
                    # Initialize mesh struct: the arrays length will be increased in mod_mesh_read_gmsh
                    mesh = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
                                                nop=TInt(inputs[:nop]),
                                                ngr=TInt(inputs[:nop_laguerre]+1),
                                                SD=NSD_1D())
                    preadapt_flags = KernelAbstractions.zeros(CPU(), TInt, Int64(mesh_r.nelem))
                    do_preadapt!(preadapt_flags, inputs, mesh_r)
                    partitioned_model, glue_redistribute = mod_mesh_read_gmsh!(mesh, inputs, nparts, distribute, preadapt_flags, p_model_r, mesh_r)
                else
                    mesh = mesh_r
                    partitioned_model = p_model_r
                end
            else
                mesh              = mesh_tmp
                partitioned_model = partitioned_model_tmp
            end
        else
            # Initialize mesh struct: the arrays length will be increased in mod_mesh_read_gmsh
            mesh_tmp = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
                                        nop=TInt(inputs[:nop]),
                                        ngr=TInt(inputs[:nop_laguerre]+1),
                                        SD=NSD_1D())
            # Balance is restored right after this adaptation (mesh_tmp.lneed_redistribute
            # below). Entering with the PREVIOUS mesh's flag set takes the redistribute-only
            # path instead: no adaptation, and p8est_transfer_q! is handed a RedistributeGlue
            # (MethodError: getindex(::RedistributeGlue, ::Int)). That flag stays set whenever
            # the best achievable balance is above the 1.2 threshold, as with column partitions.
            hasproperty(omesh, :lneed_redistribute) && (omesh.lneed_redistribute = false)
            partitioned_model_tmp, n2o_ele_map_tmp = mod_mesh_read_gmsh!(mesh_tmp, inputs, nparts, distribute, args...)
            _amrt!("  mesh driver: (mesh read #1 done)")
            uaux    = args[end]
            project = args[end-1]
            interp  = args[end-2]
            uaux_refined = nothing
            if !isnothing(uaux)
                uaux_refined = KernelAbstractions.zeros(CPU(),  TFloat, (mesh_tmp.npoin, size(uaux, 2)))
                if !get(inputs, :lrestart_amr, false)
                    p8est_transfer_q!(uaux_refined, uaux, omesh.ad_lvl, mesh_tmp.ad_lvl, mesh_tmp, omesh, n2o_ele_map_tmp, interp, project, mesh_tmp.SD)
                end
            end

            _amrt!("  mesh driver: solution transfer to the adapted mesh")
            # If any periodic boundaries are non-conforming, mark the coarser-side
            # parent elements for refinement and rebuild until conforming.
            total_peri_ncf = MPI.Allreduce(length(mesh_tmp.periodic_ncf_parent_gels), MPI.SUM, comm)
            while total_peri_ncf > 0
                rank == 0 && println(" # Periodic NCF detected: $(total_peri_ncf) parent elements — refining for conformity")
                ncf_parent_set = Set{Int64}(mesh_tmp.periodic_ncf_parent_gels)
                peri_conform_flags = zeros(TInt, Int64(mesh_tmp.nelem))
                for iel = 1:mesh_tmp.nelem
                    if Int64(mesh_tmp.el2gel[iel]) in ncf_parent_set
                        peri_conform_flags[iel] = refine_flag
                    end
                end
                mesh_tmp.lneed_redistribute = false  # force adapt (not redistribute) path
                mesh_prev = mesh_tmp
                uaux_prev = uaux_refined
                mesh_tmp  = St_mesh{TInt,TFloat,CPU()}(nsd=TInt(inputs[:nsd]),
                                                       nop=TInt(inputs[:nop]),
                                                       ngr=TInt(inputs[:nop_laguerre]+1),
                                                       SD=NSD_1D())
                partitioned_model_tmp, n2o_ele_map_tmp = mod_mesh_read_gmsh!(
                    mesh_tmp, inputs, nparts, distribute,
                    peri_conform_flags, partitioned_model_tmp, mesh_prev, interp, project, uaux_prev)
                if !isnothing(uaux_refined)
                    uaux_refined = KernelAbstractions.zeros(CPU(), TFloat, (mesh_tmp.npoin, size(uaux_prev, 2)))
                    p8est_transfer_q!(uaux_refined, uaux_prev,
                                      mesh_prev.ad_lvl, mesh_tmp.ad_lvl,
                                      mesh_tmp, mesh_prev,
                                      n2o_ele_map_tmp, interp, project, mesh_tmp.SD)
                end
                total_peri_ncf = MPI.Allreduce(length(mesh_tmp.periodic_ncf_parent_gels), MPI.SUM, comm)
                _amrt!("  mesh driver: periodic-conformity re-adaptation (read + transfer)")
            end

            if (mesh_tmp.lneed_redistribute && !isnothing(uaux))
                # Initialize mesh struct: the arrays length will be increased in mod_mesh_read_gmsh
                mesh = St_mesh{TInt,TFloat, CPU()}(nsd=TInt(inputs[:nsd]),
                                            nop=TInt(inputs[:nop]),
                                            ngr=TInt(inputs[:nop_laguerre]+1),
                                            SD=NSD_1D())
                partitioned_model, glue_redistribute = mod_mesh_read_gmsh!(mesh, inputs, nparts, distribute, adapt_flags, partitioned_model_tmp, mesh_tmp)
                uaux_new = KernelAbstractions.zeros(CPU(),  TFloat, (mesh.npoin, size(uaux, 2)))
                redistributed_q!(uaux_new, uaux_refined, glue_redistribute, mesh.connijk, mesh_tmp.connijk, mesh.ngl, mesh.SD)
                _amrt!("  mesh driver: redistribution pass (read + transfer)")
            else
                mesh = mesh_tmp
                partitioned_model = partitioned_model_tmp
                uaux_new = uaux_refined
            end
                
        end


        #
        # coords ALWAYS HAS THREE ROWS, whatever nsd is.
        #
        # It used to be (nsd, npoin), except for a 2D manifold which needed
        # three. That made coords a NON-drop-in replacement for the deprecated
        # mesh.x/y/z: those are zero arrays in the unused directions, so
        # mesh.z[ip] reads 0.0 on a 2D grid, while coords[3,ip] was a
        # BoundsError. Every consumer migrated off x/y/z then had to know the
        # dimension to stay in bounds, and one that did not — squall_line_2D,
        # which read an unused z — turned into a crash on the first node.
        #
        # Three rows costs one extra Float64 column per node on a 2D grid and
        # removes that entire class of hazard. Nothing infers the dimension
        # from size(coords, 1); mesh.nsd is what says how many are meaningful.
        #
        fill_coords_from_xyz!(mesh)
        
        println_rank(" # Read gmsh grid and populate with high-order points ........................ DONE"; msg_rank = rank, suppress = mesh.msg_suppress)
        
    else
        
        println(" # Build native grid")
        
        # Initialize mesh struct for native structured grid:
        if (haskey(inputs, :nsd))
            
            if (inputs[:nsd]==1)
                println(" # ... build 1D grid ")
                mesh = St_mesh{TInt,TFloat, CPU()}(coords = KernelAbstractions.zeros(CPU(),TFloat, 3, Int64(inputs[:npx])),
                                                   x = KernelAbstractions.zeros(CPU(),TFloat,Int64(inputs[:npx])),
                                                   npx  = TInt(inputs[:npx]),
                                                   xmin = TFloat(inputs[:xmin]), xmax = TFloat(inputs[:xmax]),
                                                   nop=TInt(inputs[:nop]),
                                                   connijk = KernelAbstractions.zeros(CPU(), TInt,  Int64(inputs[:nelx]), Int64(inputs[:nop]+1), 1, 1),
                                                   ngr=TInt(inputs[:nop_laguerre]+1),
                                                   SD=NSD_1D())
            else
                @error( " INPUT ERROR: native grid can only be built in 1D. Use a GMSH generated grid for 2D/3D")
            end
            
        else
            
            #
            # Default grid is 1D if `nsd` is not defined in user_input.jl
            #
            println(" # ... build DEFAULT 1D grid")
            println(" # ...... DEFINE NSD in your input dictionary if you want a different grid!")
            mesh = St_mesh{TInt,TFloat, CPU()}(x = KernelAbstractions.zeros(CPU(), TFloat, Int64(inputs[:npx]), 1),
                                               npx  = Int64(inputs[:npx]),
                                               xmin = TFloat(inputs[:xmin]), xmax = TFloat(inputs[:xmax]),
                                               nop=Int64(inputs[:nop]),
                                               ngr=Int64(inputs[:nop_laguerre]+1),
                                               SD=NSD_1D())
        end
        mod_mesh_build_mesh!(mesh,  inputs[:interpolation_nodes], CPU())
        #mesh.coords[1, :] .= mesh.x[:]
        
        println(" # Build native grid ........................ DONE")
    end
    
    if (mesh.nsd == 1)
        mesh.SD = NSD_1D()
    elseif (mesh.nsd == 2)
        mesh.SD = NSD_2D()
    elseif (mesh.nsd == 3)
        mesh.SD = NSD_3D()
    else
        error(" Drivers.jl: Number of space dimnnsions unknow! CHECK Your grid!")
    end

    #
    # Element size:
    # 
    #   mesh.Δelem[1:nelem] --> smallest distance between two corner points inside each element
    #   mesh.Δelem_smallest --> size of the smallest element inside a grid (==minimum(mesh.Δelem))
    #   mesh.Δeffective     --> mesh.Δelem_smallest/mesh.nop
    #
    _amrt!("  mesh driver: coords copy")
    compute_element_size_driver(mesh, mesh.SD, Float64, CPU(); inputs = inputs)
    _amrt!("  mesh driver: element sizes")
    
    #check_memory("  END MESH DRIVER BEFORE GC.")
    # A full collection here scans the whole heap while the previous mesh and params are still live
    # (amr_strategy! holds them): ~2.4 s per re-adaptation on 395 elements/rank for little gain. The
    # collection that matters (old mesh gone, then malloc_trim) runs when the Schur device data is
    # rebuilt; Julia collects on its own in between. JEXPRESSO_MESH_DRIVER_GC=1 restores it.
    get(ENV, "JEXPRESSO_MESH_DRIVER_GC", "0") == "1" && GC.gc()
    _amrt!("  mesh driver: full GC (off by default)")
    #check_memory("  END MESH DRIVER Right after SEMSETUP setup.")
        
    if isnothing(adapt_flags)
        return mesh, partitioned_model
    else
        return mesh, partitioned_model, uaux_new
    end
        
end

#-----------------------------------------------------------------------
# This subroutine computes size of the element hexa 
# and the mean spacing !between the lgl points inside the element.
#
# The following local node numbering is assumed
#
#  3----------4
#  |          |
#  |          |
#  |          |
#  |          |
#  1----------2
#
# The following local node numbering is assumed
#
#      7---------8
#     /| Top    /|
#    / |       / |
#   5---------6  |
#   |  |      |  |
#   |  3------|--4
#   | /  Bott | /
#   |/        |/
#   1---------2
#
# WARNING: this only gives an estimate if the grid is not cartesian
#
#----------------------------------------------------------------------
# `inputs` is optional so the standalone callers that only want the sizes keep
# working; it is read for :lstop_on_bad_grid alone.
function compute_element_size_driver(mesh::St_mesh, SD, T, backend; inputs = nothing)
    
    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)
    mesh.Δelem     = KernelAbstractions.zeros(backend, T, mesh.nelem)
    mesh.Δelem_geo    = KernelAbstractions.zeros(backend, T, mesh.nelem)
    mesh.Δelem_filter = KernelAbstractions.zeros(backend, T, mesh.nelem)
    for ie = 1:mesh.nelem
         compute_element_size!(SD, ie, mesh::St_mesh, T)
    end
    mesh.Δelem_s      = MPI.Allreduce(minimum(mesh.Δelem), MPI.MIN, comm) 
    mesh.Δelem_l      = MPI.Allreduce(maximum(mesh.Δelem), MPI.MAX, comm)
    mesh.Δeffective_s = TFloat(mesh.Δelem_s/mesh.nop)
    mesh.Δeffective_l = TFloat(mesh.Δelem_l/mesh.nop)

    # Δelem_s/nop is an EQUISPACED estimate of the nodal resolution and the
    # LGL grid is not equispaced: the nodes crowd towards the element edges,
    # so the smallest gap is smaller than Δelem/nop — by 1.45x at nop = 4, and
    # by more as the order goes up (the clustering is O(1/nop²)). That gap,
    # not Δelem/nop, is what an explicit time step has to resolve, so measure
    # it directly and let computeCFL report against it. Same quantity, and the
    # same reasoning, as the Δmin of kernel/mesh/sphere_metrics.jl.
    #-------------------------------------------------------------------------
    # THE LES FILTER WIDTH -- a modelling choice, made ONCE, here.
    #
    # nu_t = (C_s * Delta)^2 |S|, so this is a direct multiplier on the eddy
    # viscosity and therefore on how dissipative the run is. compute_element_size!
    # has already written max(dx,dy,dz); the other two modes overwrite it.
    #
    #   :max        (default) max(dx,dy,dz). A filter cannot resolve better than
    #               the COARSEST direction of its cell. On a 160 x 160 x 40 m
    #               element the volume-equivalent 100.8 m claims a horizontal
    #               resolution the grid does not have.
    #   :geometric  DELETED 2026-11-03 -- it is 3.8x SAM's mixing length on the
    #               GIGALES grid and ~15x too strong in nu_t (3 h without cloud).
    #               Asking for it is a hard error below, not a silent fallback.
    #   :min        min(dx,dy,dz). Least dissipative; here for completeness.
    #
    # Doing it in ONE place matters more than it looks: the SGS closure in
    # rhs.jl and the SGS-stress diagnostic in les_statistics.jl both read this
    # array, and if they ever disagreed about the filter width the reported
    # subfilter fluxes would not be the ones the model actually applied.
    #-------------------------------------------------------------------------
    # A MISSPELT KEY IS A SILENT NO-OP, and this one costs a factor of the
    # filter width SQUARED on the eddy viscosity. `:les_filter_widthc => :max`
    # sat in two decks in this repo reading exactly like a setting and doing
    # nothing. Nothing else in the deck reader rejects unknown keys, so reject
    # the near-misses of this one here rather than let the next one through.
    if inputs !== nothing
        for k in keys(inputs)
            ks = String(k)
            (startswith(ks, "les_filter_width") || startswith(ks, "les_filterwidth")) &&
                ks != "les_filter_width" &&
                error(" # ERROR mesh.jl: unknown deck key :", ks,
                      " -- did you mean :les_filter_width? A misspelt key is ignored ",
                      "silently, and this one sets the LES filter width, which enters ",
                      "the eddy viscosity SQUARED.")
        end
    end
    fw = inputs === nothing ? :max : Symbol(get(inputs, :les_filter_width, :max))
    fw === :geometric && error(" # ERROR mesh.jl: :les_filter_width => :geometric was DELETED ",
        "(2026-11-03). It gives (dx*dy*dz)^(1/3) = 191.6 m on the GIGALES grid, i.e. 3.8x SAM's ",
        "mixing length Cs*dz and ~15x too strong in nu_t -- the 2026-10-26 test ran 3 h without ",
        "cloud. SAM uses the VERTICAL layer thickness, which is :min here. Use :min (SAM) or :max.")
    fw in (:max, :min) ||
        error(" # ERROR mesh.jl: :les_filter_width must be :max (the default) or :min; got $fw.")
    if fw === :min
        copyto!(mesh.Δelem_filter, mesh.Δelem)
    end
    # COLLECTIVE, so above the rank-0 print: these arrays are rank-local, and a
    # range taken on rank 0 alone would report whatever slice of the mesh that
    # rank happens to own.
    _fwmin = mesh.nelem > 0 ? minimum(mesh.Δelem_filter) :  Inf
    _fwmax = mesh.nelem > 0 ? maximum(mesh.Δelem_filter) : -Inf
    _gmin  = mesh.nelem > 0 ? minimum(mesh.Δelem_geo)    :  Inf
    _gmax  = mesh.nelem > 0 ? maximum(mesh.Δelem_geo)    : -Inf
    _fwmin = MPI.Allreduce(_fwmin, MPI.MIN, comm); _fwmax = MPI.Allreduce(_fwmax, MPI.MAX, comm)
    _gmin  = MPI.Allreduce(_gmin,  MPI.MIN, comm); _gmax  = MPI.Allreduce(_gmax,  MPI.MAX, comm)
    # Nothing to say in 1D: compute_element_size! is a no-op there, so these are
    # all zero by construction and printing "0.0 .. 0.0 m" would be noise that
    # reads like a broken mesh.
    if isfinite(_fwmin) && !(mesh.SD isa NSD_1D)
        # Per ELEMENT; the SGS closure divides by nop, so the filter the model
        # sees is these numbers over nop. Printed per element to match the
        # ELEMENT SIZES block just above.
        println_rank(" #   LES filter width (:les_filter_width => :", fw, "): ",
                     round(_fwmin; digits = 2), " .. ", round(_fwmax; digits = 2),
                     " m per element",
                     fw === :max ? string("   [volume-equivalent would be ",
                                          round(_gmin; digits = 2), " .. ",
                                          round(_gmax; digits = 2), " m, i.e. nu_t x ",
                                          round((_fwmax / max(_gmax, eps()))^2; digits = 2),
                                          " at the coarsest element]") : "";
                     msg_rank = rank, suppress = false)
        # :max IS FOR ANISOTROPY, NOT FOR A DUMMY DIRECTION.
        #
        # It exists because a filter cannot resolve better than the coarsest
        # direction of its cell. That holds for a direction the simulation
        # actually resolves. On a quasi-2D mesh -- one element across y, kept
        # only to make the case three-dimensional -- the coarsest direction is
        # an artefact of the setup, and :max hands the whole domain a filter
        # width set by it. Measured on the meshes in this project:
        #
        #     element             cbrt/nop   max/nop   ratio   nu_t factor
        #     160 x 160 x 40         25.2      40.0     1.59       2.5
        #     640 x  800 x 40        68.4     200.0     2.92       8.5
        #     640 x 1600 x 40        86.2     400.0     4.64      21.5   nely = 1
        #
        # A 21x eddy viscosity is not a modelling choice anyone made. Say so
        # here rather than let it surface later as a run that will not take the
        # step size it was planned for.
        if fw === :max && _fwmax > 2.0 * _gmax
            @warn string("LES filter width :max gives ", round(_fwmax; digits = 1),
                         " m per element against a volume-equivalent ",
                         round(_gmax; digits = 1), " m -- a factor ",
                         round(_fwmax/_gmax; digits = 2), " on the filter and ",
                         round((_fwmax/_gmax)^2; digits = 1), "x on the eddy viscosity. ",
                         "That much usually means ONE element across a direction, where ",
                         "the coarsest edge is an artefact of the setup rather than a ",
                         "resolution the run has. :max is for genuine grid anisotropy; ",
                         "on a quasi-2D mesh consider :les_filter_width => :min.")
        end
    end

    Δnode_local  = compute_min_node_spacing(mesh, mesh.SD, T)
    Δnode_global = MPI.Allreduce(Δnode_local, MPI.MIN, comm)
    # Inf comes back from the 1D no-op (and from a run with no elements at
    # all); store 0.0 = "not measured" so consumers take their fallback.
    mesh.Δnode_s = isfinite(Δnode_global) ? TFloat(Δnode_global) : TFloat(0.0)

    println_rank(" # "; msg_rank = rank, suppress = false)
    println_rank(" # ELEMENT SIZES:"; msg_rank = rank, suppress = false)
    println_rank(" #   The smallest element has size: ", mesh.Δelem_s, " and effective resolution ", mesh.Δeffective_s; msg_rank = rank, suppress = false)
    println_rank(" #   The biggest  element has size: ", mesh.Δelem_l, " and effective resolution ", mesh.Δeffective_l; msg_rank = rank, suppress = false)
    println_rank(" #   Smallest LGL node spacing:     ", mesh.Δnode_s, " (this is the CFL length scale)"; msg_rank = rank, suppress = false)
    println_rank(" # "; msg_rank = rank, suppress = false)

    #
    # A ZERO SMALLEST ELEMENT IS NOT A NUMBER TO PRINT, IT IS A BROKEN MESH.
    #
    # No valid grid has a zero-size element, and this quantity is the CFL
    # length scale: Δeffective_s feeds the SGS filter width, Δnode_s feeds
    # every stability estimate, and both are DIVIDED BY downstream. A zero
    # here propagates as Inf and NaN through the time-step advice, the CFL
    # report and the SGS closure -- none of which say where it came from.
    #
    # The usual cause is a gmsh file read at the wrong dimension (see the
    # num_cell_dims check in mod_mesh_read_gmsh!), where 3D element-size logic
    # measures 2D cells. The second is a genuinely degenerate element.
    #
    # :lstop_on_bad_grid => false to measure a grid that is known to be odd.
    #
    # NOT IN 1D. compute_element_size!(::NSD_1D, ...) is a deliberate no-op --
    # see its definition below -- so Delta_elem stays all zeros and Delta_elem_s,
    # Delta_elem_l and Delta_node_s are ALL legitimately 0.0 there. 1D carries
    # its spacing in mesh.Delta_x instead and never reads these. The first
    # version of this check tested Delta_elem_s unconditionally and so killed
    # every 1D case in the repo (sod1d, wave1d, ...) on a value that has always
    # been zero and has always been fine.
    #
    if !(mesh.SD isa NSD_1D) && (!(mesh.Δelem_s > 0) || !(mesh.Δnode_s > 0))
        msg = string(" # ERROR mesh.jl: this grid reports a smallest element of ",
                     mesh.Δelem_s, " and a smallest LGL node spacing of ", mesh.Δnode_s,
                     ". Neither can be zero on a valid mesh, and both are divided by ",
                     "downstream (the SGS filter width, every CFL estimate), so the run ",
                     "would continue into Inf and NaN with nothing to say why.\n",
                     " #   The usual cause is a gmsh file whose 3D elements are missing, ",
                     "which makes the whole run 2D -- the check in mod_mesh_read_gmsh! ",
                     "names that case explicitly. Otherwise the grid has a degenerate ",
                     "element.\n",
                     " #   Set :lstop_on_bad_grid => false to continue anyway.")
        if inputs === nothing || get(inputs, :lstop_on_bad_grid, true) == true
            error(msg)
        else
            rank == 0 && @warn msg
        end
    end
end

#------------------------------------------------------------------------------------
# Smallest distance between two adjacent LGL nodes, taken along the element's
# own ξ/η/ζ lines. Measured on the grid as it stands, so a refined mesh —
# :linitial_refine or an adapted one — reports its own, smaller, spacing.
#
# Returns Inf on a rank that owns no elements; the caller MIN-reduces, and Inf
# is the identity of MIN.
#------------------------------------------------------------------------------------
compute_min_node_spacing(mesh::St_mesh, SD::NSD_1D, T) = T(Inf)

function compute_min_node_spacing(mesh::St_mesh, SD::NSD_2D, T)

    ngl  = mesh.ngl
    Δmin = T(Inf)
    @inbounds for ie = 1:mesh.nelem
        for j = 1:ngl, i = 1:ngl-1
            ip = mesh.connijk[ie,i,j]; iq = mesh.connijk[ie,i+1,j]
            Δmin = min(Δmin, sqrt((mesh.x[ip]-mesh.x[iq])^2 + (mesh.y[ip]-mesh.y[iq])^2))
        end
        for j = 1:ngl-1, i = 1:ngl
            ip = mesh.connijk[ie,i,j]; iq = mesh.connijk[ie,i,j+1]
            Δmin = min(Δmin, sqrt((mesh.x[ip]-mesh.x[iq])^2 + (mesh.y[ip]-mesh.y[iq])^2))
        end
    end

    return Δmin
end

function compute_min_node_spacing(mesh::St_mesh, SD::NSD_3D, T)
    # typed barrier: mesh fields are untyped (the loop was dispatched per node pair)
    return _min_node_spacing_3d(mesh.connijk, mesh.x, mesh.y, mesh.z, Int(mesh.nelem), Int(mesh.ngl), T)
end

function _min_node_spacing_3d(connijk, x, y, z, nelem::Int, ngl::Int, T)
    Δmin = T(Inf)
    @inbounds for ie = 1:nelem
        for k = 1:ngl, j = 1:ngl, i = 1:ngl-1
            ip = connijk[ie,i,j,k]; iq = connijk[ie,i+1,j,k]
            Δmin = min(Δmin, sqrt((x[ip]-x[iq])^2 + (y[ip]-y[iq])^2 + (z[ip]-z[iq])^2))
        end
        for k = 1:ngl, j = 1:ngl-1, i = 1:ngl
            ip = connijk[ie,i,j,k]; iq = connijk[ie,i,j+1,k]
            Δmin = min(Δmin, sqrt((x[ip]-x[iq])^2 + (y[ip]-y[iq])^2 + (z[ip]-z[iq])^2))
        end
        for k = 1:ngl-1, j = 1:ngl, i = 1:ngl
            ip = connijk[ie,i,j,k]; iq = connijk[ie,i,j,k+1]
            Δmin = min(Δmin, sqrt((x[ip]-x[iq])^2 + (y[ip]-y[iq])^2 + (z[ip]-z[iq])^2))
        end
    end

    return Δmin
end



#------------------------------------------------------------------------------------
#Computes element size assuming flow in a straght-sided cube
#------------------------------------------------------------------------------------
function compute_element_size!(SD::NSD_1D, ie, mesh::St_mesh, T) nothing end

function compute_element_size!(SD::NSD_2D, ie, mesh::St_mesh, T)
    
    #local arrays
    ngl   = mesh.ngl
    
    x     = zeros(T, 4)
    y     = zeros(T, 4)
    inode = zeros(TInt, 4)
    
    inode[1] = mesh.connijk[ie, 1,   ngl]
    inode[2] = mesh.connijk[ie, 1,     1]
    inode[3] = mesh.connijk[ie, ngl, ngl]
    inode[4] = mesh.connijk[ie, ngl,   1]
    
    #Store Coordinates
    for m = 1:4
        x[m] = mesh.x[inode[m]]
        y[m] = mesh.y[inode[m]]
        #@info m, x[m], y[m]
    end
    
    # Nodes distances as if it were linear
    dx = maximum(x) - minimum(x)
    dy = maximum(y) - minimum(y)
    
    mesh.Δelem[ie]     = min(dx, dy)       #shortest distance of two points corner within a given element
    mesh.Δelem_geo[ie]    = sqrt(dx*dy)     #area-equivalent (isotropic) size
    mesh.Δelem_filter[ie] = max(dx, dy)     #longest edge: what SMAG/VREM use
    #mesh.Δelem_largest[ie]  = max(dx, dy) #longest distance of two points corner within a given element
    
end

function compute_element_size!(SD::NSD_3D, ie, mesh::St_mesh, T)
    
    #local arrays
    ngl   = mesh.ngl
    
    x     = zeros(T, 8)
    y     = zeros(T, 8)
    z     = zeros(T, 8)
    inode = zeros(TInt, 8)
    
    inode[1] = mesh.connijk[ie, 1,     1, ngl]
    inode[2] = mesh.connijk[ie, 1,     1,   1]
    inode[3] = mesh.connijk[ie, ngl,   1, ngl]
    inode[4] = mesh.connijk[ie, ngl,   1,   1]
    inode[5] = mesh.connijk[ie, 1,   ngl, ngl]
    inode[6] = mesh.connijk[ie, 1,   ngl,   1]
    inode[7] = mesh.connijk[ie, ngl, ngl, ngl]
    inode[8] = mesh.connijk[ie, ngl, ngl,   1]
    
    #Store Coordinates
    for m = 1:8
        x[m] = mesh.x[inode[m]]
        y[m] = mesh.y[inode[m]]
        z[m] = mesh.z[inode[m]]
        # @info m, x[m], y[m], z[m]
    end

    #Element sizes (as if it were linear)
    dx = maximum(x) - minimum(x)
    dy = maximum(y) - minimum(y)
    dz = maximum(z) - minimum(z)
    
    mesh.Δelem[ie]        = min(dx, dy, dz)     #shortest corner-to-corner distance: the CFL length scale
    mesh.Δelem_geo[ie]    = cbrt(dx*dy*dz)      #volume-equivalent (isotropic) size
    # The LES filter width. Written as the LONGEST edge here and overwritten by
    # compute_element_size_driver when :les_filter_width asks for something
    # else, so the default costs no branch in this per-element loop.
    mesh.Δelem_filter[ie] = max(dx, dy, dz)     #longest edge: what SMAG/VREM use
    
end

function get_bdy_poin_in_face_on_edges!(mesh::St_mesh, isboundary_face, SD::NSD_3D)
    
    for iface_g in  findall(x -> x == true, isboundary_face)
        
        #GGNS numbering
        ip1 = mesh.conn_unique_faces[iface_g][1]
        ip2 = mesh.conn_unique_faces[iface_g][2]
        ip3 = mesh.conn_unique_faces[iface_g][4]
        ip4 = mesh.conn_unique_faces[iface_g][3]
            
        ###find edges belonging to this face and populate edges on poin_in_face array
        for iedge in mesh.face_edge_ids[iface_g]
            ipe1 = mesh.conn_unique_edges[iedge][1]
            ipe2 = mesh.conn_unique_edges[iedge][2]
            if (ipe1 == ip1 && ipe2 == ip2) || (ipe1 == ip2 && ipe2 == ip1)
                for i=2:mesh.ngl-1
                    mesh.poin_in_face[iface_g,i,1] = mesh.poin_in_edge[iedge,i]
                end
            elseif (ipe1 == ip2 && ipe2 == ip3) || (ipe1 == ip3 && ipe2 == ip2)
                for i=2:mesh.ngl-1
                    mesh.poin_in_face[iface_g,mesh.ngl,i] = mesh.poin_in_edge[iedge,i]
                end
            elseif (ipe1 == ip3 && ipe2 == ip4) || (ipe1 == ip4 && ipe2 == ip3)
                for i=2:mesh.ngl-1
                    mesh.poin_in_face[iface_g,i,mesh.ngl] = mesh.poin_in_edge[iedge,i]
                end
            elseif (ipe1 == ip4 && ipe2 == ip1) || (ipe1 == ip1 && ipe2 == ip4)
                for i=2:mesh.ngl-1
                    mesh.poin_in_face[iface_g,1,i] = mesh.poin_in_edge[iedge,i]
                end
            end
        end
    end
end


@inline function calculate_effective_delta(delta::TFloat, ad_lvl::TInt)
    return ldexp(delta, -ad_lvl)
end


# Typed barriers for mod_mesh_read_gmsh! (St_mesh's array fields are untyped, so loops over
# them inside the reader were dynamically dispatched per node; these run on every AMR read)
function _copy_ho_coords!(x, y, z, x_ho, y_ho, z_ho, npoin_linear::Int, npoin::Int, lz::Bool)
    @inbounds for ip = npoin_linear+1:npoin
        x[ip] = x_ho[ip]
        y[ip] = y_ho[ip]
        z[ip] = 0.0
        if lz
            z[ip] = z_ho[ip]
        end
    end
    return nothing
end

# elem_to_face by hash lookup (see the PERF note at the call site); same tie-breaking
function _elem_to_face_3d!(elem_to_face, connijk, poin_in_bdy_face, bdy_face_in_elem,
                           nfaces_bdy::Int, nelem::Int, ngl::Int)
    _e2f = Dict{Tuple{TInt,TInt},Tuple{TInt,TInt,TInt}}()
    for iface = 1:nfaces_bdy
        e1 = bdy_face_in_elem[iface]
        for j1 = 1:ngl
            for i1 = 1:ngl
                key  = (poin_in_bdy_face[iface, i1, j1], e1)
                prev = get(_e2f, key, nothing)
                # unseen, or still on the same face -> later (i1,j1) wins
                (prev === nothing || prev[1] == iface) && (_e2f[key] = (iface, i1, j1))
            end
        end
    end
    for e = 1:nelem
        for k = 1:ngl
            for j = 1:ngl
                for i = 1:ngl
                    hit = get(_e2f, (connijk[e, i, j, k], e), nothing)
                    if hit !== nothing
                        elem_to_face[e, i, j, k, 1] = hit[1]
                        elem_to_face[e, i, j, k, 2] = hit[2]
                        elem_to_face[e, i, j, k, 3] = hit[3]
                    end
                end
            end
        end
    end
    return nothing
end


function _ho_edges_coords!(conn_unique_edges, poin_in_edge, ip2gip, x, y, z, x_ho, y_ho, z_ho, ξs, edge2pedge,
                           nedges::Int, ngl::Int, mngl::Int, tot_linear_poin::Int, gtot_linear_poin::Int)
    ip  = tot_linear_poin + 1
    gip::Int64 = 0
    for iedge_g = 1:nedges
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        poin_in_edge[iedge_g,    1] = ip1
        poin_in_edge[iedge_g, mngl] = ip2
        gip1, gip2 = ip2gip[ip1], ip2gip[ip2]
        if gip1 > gip2
            gip  = gtot_linear_poin + 1 + (edge2pedge[iedge_g] - 1) * (ngl - 2)
            step = 1
        else
            gip  = gtot_linear_poin + (edge2pedge[iedge_g]) * (ngl - 2)
            step = -1
        end
        x1, y1, z1 = x[ip1], y[ip1], z[ip1]
        x2, y2, z2 = x[ip2], y[ip2], z[ip2]
        for l = 2:ngl-1
            ξ = ξs[l]
            x_ho[ip] = x1*(1.0 - ξ)*0.5 + x2*(1.0 + ξ)*0.5
            y_ho[ip] = y1*(1.0 - ξ)*0.5 + y2*(1.0 + ξ)*0.5
            z_ho[ip] = z1*(1.0 - ξ)*0.5 + z2*(1.0 + ξ)*0.5
            poin_in_edge[iedge_g, l] = ip
            ip2gip[ip] = gip
            ip  = ip + 1
            gip = gip + step
        end
    end
    return nothing
end


# typed barriers of add_high_order_nodes_volumes! (3D)
function _ho_vol_coords!(cell_node_ids, x, y, z, x_ho, y_ho, z_ho, conn_vol_poin, connijk, ip2gip, ξs,
                         elm2pelm, nelem::Int, ngl::Int, ip0::Int, gbase::Int)
    gip::Int64 = 0
        ip  = ip0
        # PERF: cache the cell_node_ids Table row — 8*nelem accesses per
        # element otherwise each allocate a fresh SubArray from Gridap.
        _cache_node_ids = array_cache(cell_node_ids)
        for iel = 1:nelem
            gip = gbase + (elm2pelm[iel] - 1) * (ngl-2) * (ngl - 2) * (ngl - 2)
            iconn = 1

            #
            # CGNS numbering
            #
            node_ids = getindex!(_cache_node_ids, cell_node_ids, iel)
            ip1 = node_ids[2]
            ip2 = node_ids[6]
            ip3 = node_ids[8]
            ip4 = node_ids[4]
            ip5 = node_ids[1]
            ip6 = node_ids[5]
            ip7 = node_ids[7]
            ip8 = node_ids[3]
            
            x1, y1, z1 = x[ip1], y[ip1], z[ip1]
            x2, y2, z2 = x[ip2], y[ip2], z[ip2]
            x3, y3, z3 = x[ip3], y[ip3], z[ip3]
            x4, y4, z4 = x[ip4], y[ip4], z[ip4]     
            x5, y5, z5 = x[ip5], y[ip5], z[ip5]
            x6, y6, z6 = x[ip6], y[ip6], z[ip6]
            x7, y7, z7 = x[ip7], y[ip7], z[ip7]
            x8, y8, z8 = x[ip8], y[ip8], z[ip8]
            
            for l=2:ngl-1
                ξ = ξs[l];
                
                for m=2:ngl-1
                    η = ξs[m];
                    
                    for n=2:ngl-1
                        ζ = ξs[n];
                        
	                x_ho[ip] = (x1*(1 - ξ)*(1 - η)*(1 - ζ)*0.125
			                 + x2*(1 + ξ)*(1 - η)*(1 - ζ)*0.125
			                 + x3*(1 + ξ)*(1 + η)*(1 - ζ)*0.125
			                 + x4*(1 - ξ)*(1 + η)*(1 - ζ)*0.125
			                 + x5*(1 - ξ)*(1 - η)*(1 + ζ)*0.125
			                 + x6*(1 + ξ)*(1 - η)*(1 + ζ)*0.125
			                 + x7*(1 + ξ)*(1 + η)*(1 + ζ)*0.125
			                 + x8*(1 - ξ)*(1 + η)*(1 + ζ)*0.125)
                        
	                y_ho[ip] = (y1*(1 - ξ)*(1 - η)*(1 - ζ)*0.125
			                 + y2*(1 + ξ)*(1 - η)*(1 - ζ)*0.125
			                 + y3*(1 + ξ)*(1 + η)*(1 - ζ)*0.125
			                 + y4*(1 - ξ)*(1 + η)*(1 - ζ)*0.125
			                 + y5*(1 - ξ)*(1 - η)*(1 + ζ)*0.125
			                 + y6*(1 + ξ)*(1 - η)*(1 + ζ)*0.125
			                 + y7*(1 + ξ)*(1 + η)*(1 + ζ)*0.125
			                 + y8*(1 - ξ)*(1 + η)*(1 + ζ)*0.125)
                        
	                z_ho[ip] = (z1*(1 - ξ)*(1 - η)*(1 - ζ)*0.125
			                 + z2*(1 + ξ)*(1 - η)*(1 - ζ)*0.125
			                 + z3*(1 + ξ)*(1 + η)*(1 - ζ)*0.125
			                 + z4*(1 - ξ)*(1 + η)*(1 - ζ)*0.125
			                 + z5*(1 - ξ)*(1 - η)*(1 + ζ)*0.125
			                 + z6*(1 + ξ)*(1 - η)*(1 + ζ)*0.125
			                 + z7*(1 + ξ)*(1 + η)*(1 + ζ)*0.125
			                 + z8*(1 - ξ)*(1 + η)*(1 + ζ)*0.125)

                        #mesh.conn[iel, 8 + el_edges_internal_nodes + el_faces_internal_nodes + iconn] = ip
                        conn_vol_poin[l,m,n,iel] = ip
                        connijk[iel,n,l,m] = ip
                        ip2gip[ip] = gip

                        #@printf(f, " %.6f %.6f %.6f %d %d\n", x_ho[ip],  y_ho[ip], z_ho[ip], ip, gip)

                        ip = ip + 1
                        gip = gip + 1
                        iconn = iconn + 1
                    end
                end
            end
        end
    return nothing
end

function _ho_vol_conn!(conn, conn_vol_poin, nelem::Int, ngl::Int, off::Int)
        for iel =1:nelem
            iconn =1
            for n=2:ngl-1
                starter=2
                ender = ngl-1
                iconn_level=1
                while (iconn_level <= (ngl-2)^2)
                    m=starter
                    for l=starter:ender
                        ip = conn_vol_poin[l,m,n,iel] 
                        conn[iel, off + iconn] = ip
                        iconn=iconn+1
                        iconn_level=iconn_level+1
                    end 
                    if (iconn_level > (ngl-2)^2) break end
                    l=ender
                    for m=starter+1:ender
                        ip = conn_vol_poin[l,m,n,iel]
                        conn[iel, off + iconn] = ip
                        iconn=iconn+1
                        iconn_level=iconn_level+1
                    end 
                    if (iconn_level > (ngl-2)^2) break end
                    m=ender
                    for l=ender-1:-1:starter
                        ip = conn_vol_poin[l,m,n,iel]
                        conn[iel, off + iconn] = ip
                        iconn=iconn+1
                        iconn_level=iconn_level+1
                    end 
                    if (iconn_level > (ngl-2)^2) break end
                    l=starter
                    for m=ender-1:starter+1
                        ip = conn_vol_poin[l,m,n,iel]
                        conn[iel, off + iconn] = ip
                        iconn=iconn+1
                        iconn_level=iconn_level+1
                    end
                    starter=starter+1
                    ender = ender-1
                end
            end
        end
    return nothing
end


# typed barrier of add_high_order_nodes_faces! (3D), second pass
function _ho_faces_conn!(conn, connijk, poin_in_face, cell_face_ids, nelem::Int, ngl::Int,
                         p2nsd::Int, el_edges_internal_nodes::Int)
    cache_face_ids = array_cache(cell_face_ids) # allocation here    
    for iel = 1:nelem
        iconn = 0
        face_ids = getindex!(cache_face_ids, cell_face_ids, iel)
        iterate = 1
        starter = 2
        ender = ngl-1
        iface_el = 6 # left
        iface_g = face_ids[iface_el]
        iconn_face =1
        while (iconn_face <= (ngl-2)^2)
            m=starter
            for l=starter:ender
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn_face] = ip
                iconn_face=iconn_face+1
                connijk[iel,1,l,m] = ip # OK for nop=3. need to check nop>3 
            end
            if (iconn_face > (ngl-2)^2) break end
            l=ender
            for m=starter+1:ender
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,1,l,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=ender
            for l=ender-1:-1:starter
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,1,l,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=starter
            for m=ender-1:-1:starter+1
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,1,l,m] = ip
            end
            starter = starter+1
            ender = ender-1
        end
        iconn = iconn+iconn_face-1
        iconn_face = 1 
        iterate = 1
        starter = 2
        ender = ngl-1
        iface_el = 3 # bottom
        iface_g = face_ids[iface_el]
        while (iconn_face <= (ngl-2)^2)
            l=ender
            for m=starter:ender
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,1] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=ender
            for l=ender-1:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,1] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=starter
            for m=ender-1:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn+iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,1] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=starter
            for l=starter+1:ender-1
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,1] = ip
            end
            starter = starter+1
            ender = ender-1
        end
        iconn = iconn+iconn_face-1
        iconn_face = 1 
        iterate = 1
        starter = 2
        ender = ngl-1
        iface_el = 2 # back
        iface_g = face_ids[iface_el]
        while (iconn_face <= (ngl-2)^2)
            l=ender
            for m=starter:ender
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,ngl,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=ender
            for l=ender-1:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,ngl,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=starter
            for m=ender-1:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn+iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,ngl,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=starter
            for l=starter+1:ender-1
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,ngl,m] = ip
            end
            starter = starter+1
            ender = ender-1
        end
        iconn = iconn+iconn_face-1
        iconn_face = 1 
        iterate = 1
        starter = 2
        ender = ngl-1
        iface_el = 4 # top
        iface_g = face_ids[iface_el]
        while (iconn_face <= (ngl-2)^2)
            l=ender
            for m=ender:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,ngl] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=starter
            for l=ender-1:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,ngl] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=starter
            for m=starter+1:ender
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,ngl] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=ender
            for l=starter+1:ender-1
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn+iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,m,ngl] = ip
            end
            starter = starter+1
            ender = ender-1
        end
        iconn = iconn+iconn_face-1
        iconn_face = 1 
        iterate = 1
        starter = 2
        ender = ngl-1
        iface_el = 1 # front
        iface_g = face_ids[iface_el]
        while (iconn_face <= (ngl-2)^2)
            l=ender
            for m=ender:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,1,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=starter
            for l=ender-1:-1:starter
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,1,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=starter
            for m=starter+1:ender
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,1,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=ender
            for l=starter+1:ender-1
                ip = poin_in_face[iface_g, l, m]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn+iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl-l+1,1,m] = ip
            end
            starter = starter+1
            ender = ender-1
        end
        iconn = iconn+iconn_face-1
        iconn_face = 1 
        iterate = 1
        starter = 2
        ender = ngl-1
        iface_el = 5 # right
        iface_g = face_ids[iface_el]
        while (iconn_face <= (ngl-2)^2)
            m=starter
            for l=starter:ender
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl,l,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=ender
            for m=starter+1:ender
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl,l,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            m=ender
            for l=ender-1:-1:starter
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn + iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl,l,m] = ip
            end
            if (iconn_face > (ngl-2)^2) break end
            l=starter
            for m=ender-1:-1:starter+1
                ip = poin_in_face[iface_g, m, l]
                conn[iel, p2nsd + el_edges_internal_nodes + iconn+iconn_face] = ip
                iconn_face = iconn_face + 1
                connijk[iel,ngl,l,m] = ip
            end
            starter = starter+1
            ender = ender-1
        end
        #=istart=p2nsd + el_edges_internal_nodes
        iter =1 
        iconn_face =1
        starter = 2
        ender = ngl-1 =#
        #=for iface_el = 1:length(face_ids)
        iface_g = face_ids[iface_el]
        for l = 2:ngl-1
        for m = 2:ngl-1
        ip = poin_in_face[iface_g, l, m]
        conn[ie, 8 + el_edges_internal_nodes + iconn] = ip
        iconn = iconn + 1
        end
        end
        end=#
    end
    return nothing
end


# typed barrier of add_high_order_nodes_edges! (3D), second pass
function _ho_edges_conn!(conn, connijk, poin_in_edge, conn_unique_edges, cell_edge_ids, nelem::Int, ngl::Int,
                         p2nsd::Int)
    cache_edge_ids = array_cache(cell_edge_ids) # allocation here
    for iel = 1:nelem
        edge_ids = getindex!(cache_edge_ids, cell_edge_ids, iel)
        iconn = 1
        iedge_el = 10
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,1] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,1,l,1] = ip #OK
        end
        iedge_el = 8
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,2] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel, p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,1,ngl,l] = ip
        end
        iedge_el = 12
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,3] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,1,l,ngl] = ip
        end
        iedge_el = 6
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,4] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,1,1,l] = ip
        end
        iedge_el = 1
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,1] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl-l+1,1,1] = ip
        end
        iedge_el = 3
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,2] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl-l+1,ngl,1] = ip
        end
        iedge_el = 4
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,3] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl-l+1,ngl,ngl] = ip
        end
        iedge_el = 2
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,4] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl-l+1,1,ngl] = ip
        end
        iedge_el = 9
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,5] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl,l,1] = ip
        end
        iedge_el = 7
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,6] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl,ngl,l] = ip
        end
        iedge_el = 11
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,7] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl,l,ngl] = ip
        end
        iedge_el = 5
        iedge_g = edge_ids[iedge_el]
        ip1 = conn_unique_edges[iedge_g][1]
        ip2 = conn_unique_edges[iedge_g][2]
        if (conn[iel,4] == ip1)
            starter = 2
            ender = ngl-1
            stepper =1
        else
            starter = ngl-1
            ender = 2
            stepper =-1
        end
        for l = starter:stepper:ender
            ip = poin_in_edge[iedge_g, l]
            conn[iel,p2nsd + iconn] = ip #OK
            iconn = iconn + 1
            connijk[iel,ngl,1,l] = ip
        end
    end
    return nothing
end
