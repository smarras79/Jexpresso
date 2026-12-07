function interpolate!(qh, qj, ψ)
    #
    # in/out: qh(x)  of size [1:Nx] where Nx is the number of interpolation points
    # in:     qj(ξ)  of size [1:Nξ] where Nξ = polynomial order + 1 (e.g. LGL points)
    # in:     ψ(ξ,x) Lagrange basis of size [1:Nξ, 1:Nx]
    #
    # Interpolation rule using Lagrange basis ψ with zeros at the ξ nodes:
    # q(x)     = ∑ⱼ{1,Nξ} ψⱼ(x)qⱼ
    # ∂q(x)/∂ξ = ∑ⱼ{1,Nξ} ∂ψⱼ(x)/∂x qⱼ
    #
    for ix = 1:length(qh)
        qh[ix] = 0
        for jlgl = 1:length(qj)
            qh[ix] = qh[ix] + ψ[jlgl, ix]*qj[jlgl]
        end
    end
    
    return qh
end

#-------------------------------------------------------------------------------------------
# Derivatives of user-defined fields for the source term (:lsource_derivatives => true)
#
# A case that needs a spatial derivative inside its source (∇·(h u), a curl, a
# gradient forcing, ...) defines the fields to differentiate at each node with
# user_source_fields!, and receives them back, with their derivatives at that node,
# in the derivative-aware method of user_source!.
#
# The routines below are the operator in between. They take ONE element's nodal
# values f[i,j(,k),n] and return the strong-form collocation derivative in
# physical space at the same LGL nodes,
#
#   ∂f/∂ξ|ᵢⱼ = ∑ₖ dψ[k,i] f[k,j]        ∂f/∂x = ∂f/∂ξ ∂ξ/∂x + ∂f/∂η ∂η/∂x  (+ ζ in 3D)
#
# i.e. the same basis derivative and metric terms that _expansion_inviscid! applies
# to the fluxes. There is NO quadrature weight here: the source is multiplied by
# ω·Je when it is integrated, like every other source.
#
# The derivative is element-local: at a node shared by several elements each
# element uses its own one-sided value, and the direct stiffness summation of the
# integrated source does the averaging. That is exactly how the flux divergence
# is treated.
#
# PERFORMANCE. These are called once per element from the RHS, so they follow the
# rules of the element loops in rhs.jl / sphere_rhs.jl: every array arrives as a
# concretely-typed positional argument (never read from params/mesh/metrics in
# here), the accumulators are scalars, and nothing is allocated.
#-------------------------------------------------------------------------------------------
function _source_field_gradient!(dfdx::AbstractArray{TF,3}, dfdy::AbstractArray{TF,3},
                                 f::AbstractArray{TF,3},
                                 dψ,
                                 dξdx, dξdy,
                                 dηdx, dηdy,
                                 iel::Int, ngl::Int, nf::Int,
                                 ::NSD_2D) where {TF}

    @inbounds for n = 1:nf
        for j = 1:ngl, i = 1:ngl

            dfdξ = zero(TF)
            dfdη = zero(TF)
            for k = 1:ngl
                dfdξ += dψ[k,i]*f[k,j,n]
                dfdη += dψ[k,j]*f[i,k,n]
            end

            dfdx[i,j,n] = dfdξ*dξdx[iel,i,j] + dfdη*dηdx[iel,i,j]
            dfdy[i,j,n] = dfdξ*dξdy[iel,i,j] + dfdη*dηdy[iel,i,j]
        end
    end

    return nothing
end

function _source_field_gradient!(dfdx::AbstractArray{TF,4}, dfdy::AbstractArray{TF,4},
                                 dfdz::AbstractArray{TF,4},
                                 f::AbstractArray{TF,4},
                                 dψ,
                                 dξdx, dξdy, dξdz,
                                 dηdx, dηdy, dηdz,
                                 dζdx, dζdy, dζdz,
                                 iel::Int, ngl::Int, nf::Int,
                                 ::NSD_3D) where {TF}

    @inbounds for n = 1:nf
        for k = 1:ngl, j = 1:ngl, i = 1:ngl

            dfdξ = zero(TF)
            dfdη = zero(TF)
            dfdζ = zero(TF)
            for l = 1:ngl
                dfdξ += dψ[l,i]*f[l,j,k,n]
                dfdη += dψ[l,j]*f[i,l,k,n]
                dfdζ += dψ[l,k]*f[i,j,l,n]
            end

            dfdx[i,j,k,n] = dfdξ*dξdx[iel,i,j,k] + dfdη*dηdx[iel,i,j,k] + dfdζ*dζdx[iel,i,j,k]
            dfdy[i,j,k,n] = dfdξ*dξdy[iel,i,j,k] + dfdη*dηdy[iel,i,j,k] + dfdζ*dζdy[iel,i,j,k]
            dfdz[i,j,k,n] = dfdξ*dξdz[iel,i,j,k] + dfdη*dηdz[iel,i,j,k] + dfdζ*dζdz[iel,i,j,k]
        end
    end

    return nothing
end

#
# The shell. A 2D manifold in 3D: two reference coordinates, three Cartesian
# components, built from the 3×2 manifold metrics of sphere_rhs.jl
#
#   ∇ₛf = a¹ ∂f/∂ξ + a² ∂f/∂η ,   a¹ = (dξdx,dξdy,dξdz) , a² = (dηdx,dηdy,dηdz)
#
# so (dfdx, dfdy, dfdz) is the SURFACE gradient: it is tangent to the shell and
# carries no radial component.
#
function _source_field_surface_gradient!(dfdx::AbstractArray{TF,3}, dfdy::AbstractArray{TF,3},
                                         dfdz::AbstractArray{TF,3},
                                         f::AbstractArray{TF,3},
                                         dψ,
                                         dξdx, dξdy, dξdz,
                                         dηdx, dηdy, dηdz,
                                         iel::Int, ngl::Int, nf::Int) where {TF}

    @inbounds for n = 1:nf
        for j = 1:ngl, i = 1:ngl

            dfdξ = zero(TF)
            dfdη = zero(TF)
            for k = 1:ngl
                dfdξ += dψ[k,i]*f[k,j,n]
                dfdη += dψ[k,j]*f[i,k,n]
            end

            dfdx[i,j,n] = dfdξ*dξdx[iel,i,j] + dfdη*dηdx[iel,i,j]
            dfdy[i,j,n] = dfdξ*dξdy[iel,i,j] + dfdη*dηdy[iel,i,j]
            dfdz[i,j,n] = dfdξ*dξdz[iel,i,j] + dfdη*dηdz[iel,i,j]
        end
    end

    return nothing
end

function build_gradient(SD::NSD_2D, QT::Inexact, qp, ψ, dψ, ω, mesh::St_mesh, metrics::St_metrics,gradq,nvars)
    for iel = 1:mesh.nelem
        for j = 1:mesh.ngl, i = 1:mesh.ngl
            ip = mesh.connijk[iel, i, j, 1]
            for var = 1:nvars
                dqdξ = zero(eltype(gradq))
                dqdη = zero(eltype(gradq))
                for k = 1:mesh.ngl
                    ipξ = mesh.connijk[iel, k, j, 1]
                    ipη = mesh.connijk[iel, i, k, 1]
                    dqdξ += dψ[k, i] * qp[ipξ, var]
                    dqdη += dψ[k, j] * qp[ipη, var]
                end

                gradq[1, ip, var] = dqdξ * metrics.dξdx[iel, i, j, 1] +
                                    dqdη * metrics.dηdx[iel, i, j, 1]
                gradq[2, ip, var] = dqdξ * metrics.dξdy[iel, i, j, 1] +
                                    dqdη * metrics.dηdy[iel, i, j, 1]
            end
        end
    end
    #show(stdout, "text/plain", el_matrices.D)

    return gradq
end

function build_gradient(SD::NSD_3D, QT::Inexact, qp, ψ, dψ, ω, mesh::St_mesh, metrics::St_metrics)
    nvar = qp.nvars
    gradq = zeros(eltype(qp.qn), 3, mesh.npoin, nvar)

    for iel = 1:mesh.nelem
        for k = 1:mesh.ngl, j = 1:mesh.ngl, i = 1:mesh.ngl
            ip = mesh.connijk[iel, i, j, k]
            for var = 1:nvar
                dqdξ = zero(eltype(qp.qn))
                dqdη = zero(eltype(qp.qn))
                dqdζ = zero(eltype(qp.qn))
                for l = 1:mesh.ngl
                    ipξ = mesh.connijk[iel, l, j, k]
                    ipη = mesh.connijk[iel, i, l, k]
                    ipζ = mesh.connijk[iel, i, j, l]
                    dqdξ += dψ[l, i] * qp.qn[ipξ, var]
                    dqdη += dψ[l, j] * qp.qn[ipη, var]
                    dqdζ += dψ[l, k] * qp.qn[ipζ, var]
                end

                gradq[1, ip, var] = dqdξ * metrics.dξdx[iel, i, j, k] +
                                    dqdη * metrics.dηdx[iel, i, j, k] +
                                    dqdζ * metrics.dζdx[iel, i, j, k]
                gradq[2, ip, var] = dqdξ * metrics.dξdy[iel, i, j, k] +
                                    dqdη * metrics.dηdy[iel, i, j, k] +
                                    dqdζ * metrics.dζdy[iel, i, j, k]
                gradq[3, ip, var] = dqdξ * metrics.dξdz[iel, i, j, k] +
                                    dqdη * metrics.dηdz[iel, i, j, k] +
                                    dqdζ * metrics.dζdz[iel, i, j, k]
            end
        end
    end

    return gradq
end

function build_gradient(SD::NSD_1D, QT::Inexact, qp, ψ, dψ, ω, mesh::St_mesh, metrics::St_metrics)
    nvar = qp.nvars
    gradq = zeros(eltype(qp.qn), 1, mesh.npoin, nvar)

    for iel = 1:mesh.nelem, i = 1:mesh.ngl
        ip = mesh.connijk[iel, i, 1, 1]
        for var = 1:nvar
            dqdξ = zero(eltype(qp.qn))
            for k = 1:mesh.ngl
                ipξ = mesh.connijk[iel, k, 1, 1]
                dqdξ += dψ[k, i] * qp.qn[ipξ, var]
            end
            gradq[1, ip, var] = dqdξ * metrics.dξdx[iel, i, 1, 1]
        end
    end

    return gradq
end

function build_laplacian(SD::NSD_2D, QT::Inexact, qp, ψ, dψ, ω, mesh::St_mesh, metrics::St_metrics)
    nvar = size(qp.qn,2)
    L = zeros(mesh.ngl*mesh.ngl,mesh.ngl*mesh.ngl,mesh.nelem)
    Δq = zeros(mesh.ngl,mesh.ngl,mesh.nelem,nvar)    

    for iel=1:mesh.nelem
        for l=1:mesh.ngl
            for k=1:mesh.ngl #Integration points
                for j=1:mesh.ngl
                    for i=1:mesh.ngl
                        IJ = i + (j-1)*mesh.ngl
                        dψJKdx = dψ[i,k]*ψ[j,l]*metrics.dξdx[k,l,iel] + ψ[i,k]*dψ[j,l]*metrics.dηdx[k,l,iel]
                        dψJKdy = dψ[i,k]*ψ[j,l]*metrics.dξdy[k,l,iel] + ψ[i,k]*dψ[j,l]*metrics.dηdy[k,l,iel]
                        for n=1:mesh.ngl
                            for m=1:mesh.ngl
                                MN = m + (n-1)*mesh.ngl
                                dψIKdx = dψ[m,k]*ψ[n,l]*metrics.dξdx[k,l,iel] + ψ[m,k]*dψ[n,l]*metrics.dηdx[k,l,iel]
                                dψIKdy = dψ[m,k]*ψ[n,l]*metrics.dξdy[k,l,iel] + ψ[m,k]*dψ[n,l]*metrics.dηdy[k,l,iel]
                                L[MN,IJ,iel] += ω[k]*ω[l]*metrics.Je[k,l,iel]*(dψIKdx*dψJKdx + dψIKdy*dψJKdy)
                            end
                        end
                    end
                end
            end
        end
    end
    #show(stdout, "text/plain", el_matrices.D)
    for var=1:nvar
        for iel=1:mesh.nelem
            for j=1:mesh.ngl
                for i=1:mesh.ngl
                    IJ = i + (j-1)*mesh.ngl
                    ip = mesh.connijk[i,j,iel]
                    for n=1:mesh.ngl
                        for m=1:mesh.ngl
                            MN = m + (n-1)*mesh.ngl
                            Δq[i,j,iel,var] += qp.qn[ip,var]*L[MN,IJ,iel]
                        end
                    end
                end
            end
        end
    end
    
    return Δq
end

function build_laplacian(SD::NSD_3D, QT::Inexact, qp, ψ, dψ, ω, mesh::St_mesh, metrics::St_metrics)
    nvar = size(qp.qn,2)
    L = zeros(mesh.ngl*mesh.ngl*mesh.ngl,mesh.ngl*mesh.ngl*mesh.ngl,mesh.nelem)
    Δq = zeros(mesh.ngl,mesh.ngl,mesh.ngl,mesh.nelem,nvar) 

    for iel=1:mesh.nelem
        for q=1:mesh.ngl
            for p=1:mesh.ngl #Integration points
                for o=1:mesh.ngl 
                    for n=1:mesh.ngl
                        for m=1:mesh.ngl
                            for l=1:mesh.ngl
                                IJ = n + mesh.ngl*(m-1 + (l-1)*mesh.ngl)
                                dψJKdx = dψ[n,q]*ψ[m,p]*ψ[l,o]*metrics.dξdx[q,p,o,iel] + ψ[n,q]*dψ[m,p]*ψ[l,o]metrics.dηdx[q,p,o,iel] + ψ[n,q]*ψ[m,p]*dψ[l,o]*metrics.dζdx[q,p,o,iel]
                                dψJKdy = dψ[n,q]*ψ[m,p]*ψ[l,o]*metrics.dξdy[q,p,o,iel] + ψ[n,q]*dψ[m,p]*ψ[l,o]metrics.dηdy[q,p,o,iel] + ψ[n,q]*ψ[m,p]*dψ[l,o]*metrics.dζdy[q,p,o,iel]
                                dψJKdz = dψ[n,q]*ψ[m,p]*ψ[l,o]*metrics.dξdz[q,p,o,iel] + ψ[n,q]*dψ[m,p]*ψ[l,o]metrics.dηdz[q,p,o,iel] + ψ[n,q]*ψ[m,p]*dψ[l,o]*metrics.dζdz[q,p,o,iel]
                                for i=1:mesh.ngl
                                    for j=1:mesh.ngl
                                        for k=1:mesh.ngl
                                            MN = i + mesh.ngl*(j-1 + (k-1)*mesh.ngl)
                                            dψIKdx = dψ[i,q]*ψ[j,p]*ψ[k,o]*metrics.dξdx[q,p,o,iel] + ψ[i,q]*dψ[j,p]*ψ[k,o]metrics.dηdx[q,p,o,iel] + ψ[i,q]*ψ[j,p]*dψ[k,o]*metrics.dζdx[q,p,o,iel]
                                            dψIKdy = dψ[i,q]*ψ[j,p]*ψ[k,o]*metrics.dξdy[q,p,o,iel] + ψ[i,q]*dψ[j,p]*ψ[k,o]metrics.dηdy[q,p,o,iel] + ψ[i,q]*ψ[j,p]*dψ[k,o]*metrics.dζdy[q,p,o,iel]
                                            dψIKdz = dψ[i,q]*ψ[j,p]*ψ[k,o]*metrics.dξdz[q,p,o,iel] + ψ[i,q]*dψ[j,p]*ψ[k,o]metrics.dηdz[q,p,o,iel] + ψ[i,q]*ψ[j,p]*dψ[k,o]*metrics.dζdz[q,p,o,iel]
                                            L[MN,IJ,iel] += ω[q]*ω[p]*ω[o]*metrics.Je[q,p,o,iel]*(dψIKdx*dψJKdx + dψIKdy*dψJKdy + dψIKdz*dψJKdz)
                                        end
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
    #show(stdout, "text/plain", el_matrices.D)
    for var=1:nvar
        for iel=1:mesh.nelem
            for j=1:mesh.ngl
                for i=1:mesh.ngl
                    for k=1:mesh.ngl
                        IJ = i + mesh.ngl*(j-1+ (k-1)*mesh.ngl)
                        ip = mesh.connijk[i,j,k,iel]
                        for n=1:mesh.ngl
                            for m=1:mesh.ngl
                                for l=1:mesh.ngl
                                    MN = n + mesh.ngl*(m-1+(l-1)*mesh.ngl)
                                    Δq[i,j,k,iel,var] += qp.qn[ip,var]*L[MN,IJ,iel]
                                end
                            end
                        end
                    end
                end
            end
        end
    end

    return Δq
end

function build_laplacian(SD::NSD_1D, QT::Inexact, qp, ψ, dψ, ω, mesh::St_mesh, metrics::St_metrics)
    nvar = size(qp.qn,2)
    L = zeros(mesh.ngl,mesh.ngl,mesh.nelem)
    Δq = zeros(mesh.ngl,mesh.nelem,nvar)

    for iel=1:mesh.nelem
        for l=1:mesh.ngl
            for i=1:mesh.ngl
                dψJKdx = dψ[i,l]*metrics.dξdx[l,iel]
                for n=1:mesh.ngl
                    dψIKdx = dψ[n,l]*metrics.dξdx[k,l,iel]
                    L[n,i,iel] += ω[k]*metrics.Je[k,l,iel]*(dψIKdx*dψJKdx)
                end
            end
        end
    end
    #show(stdout, "text/plain", el_matrices.D)
    for var=1:nvar
        for iel=1:mesh.nelem
            for i=1:mesh.ngl
                ip = mesh.connijk[i,iel]
                for m=1:mesh.ngl
                    Δq[i,iel,var] += qp.qn[ip,var]*L[i,m,iel]
                end
            end
        end
    end

    return Δq
end


function _∇f!(∇f_el, f, ngl, dψ, ω, Je,
              dξdx, dξdy,
              iel,
              ::CL, QT::Inexact, SD::NSD_1D, AD::ContGal)
    #
    # ∇f = [∂f∂x]
    #
    for i=1:ngl
        ωJac = ω[i]*Je[iel,i]
        
        dfdξ = 0.0
        @turbo for k = 1:ngl
            dfdξ += dψ[k,i]*f[k]
        end
        dξdx_i = dξdx[iel,i]
        
        ∇f_el[iel,i] = ωJac*dfdξ*dξdx_i
        
    end
end

function _∇fnew!(∇f_el, f, ngl, dψ, ω, Je,
              dξdx, dξdy,
              dηdx, dηdy,
              iel, i, j, 
              ::CL, QT::Inexact, SD::NSD_2D, AD::ContGal)
    #
    # ∇f = [∂f∂x, ∂f/∂y]
    #
    ωJac = ω[i]*ω[j]*Je[iel,i,j]
    
    dfdξ = 0.0
    dfdη = 0.0
    @turbo for k = 1:ngl
        dfdξ += dψ[k,i]*f[k,j]
        dfdη += dψ[k,j]*f[i,k]
    end
    dξdx_ij = dξdx[iel,i,j]
    dξdy_ij = dξdy[iel,i,j]
    dηdx_ij = dηdx[iel,i,j]
    dηdy_ij = dηdy[iel,i,j]
    
    ∇f_el[iel,i,j,1] = ωJac*(dfdξ*dξdx_ij + dfdη*dηdx_ij)
    ∇f_el[iel,i,j,2] = ωJac*(dfdξ*dξdy_ij + dfdη*dηdy_ij)
    
end



function _∇f!(∇f_el, f, ngl, dψ, ω, Je,
              dξdx, dξdy,
              dηdx, dηdy,
              iel,
              ::CL, QT::Inexact, SD::NSD_2D, AD::ContGal)
    #
    # ∇f = [∂f∂x, ∂f/∂y]
    #
    for j=1:ngl
        for i=1:ngl
            ωJac = ω[i]*ω[j]*Je[iel,i,j]
            
            dfdξ = 0.0
            dfdη = 0.0
            @turbo for k = 1:ngl
                dfdξ += dψ[k,i]*f[k,j]
                dfdη += dψ[k,j]*f[i,k]
            end
            dξdx_ij = dξdx[iel,i,j]
            dξdy_ij = dξdy[iel,i,j]
            dηdx_ij = dηdx[iel,i,j]
            dηdy_ij = dηdy[iel,i,j]
            
            ∇f_el[iel,i,j,1] = ωJac*(dfdξ*dξdx_ij + dfdη*dηdx_ij)
            ∇f_el[iel,i,j,2] = ωJac*(dfdξ*dξdy_ij + dfdη*dηdy_ij)
                        
        end
    end
end

function _∇f!(∇f_el, f, ngl, dψ, ω, Je,
              dξdx, dξdy, dξdz,
              dηdx, dηdy, dηdz,
              dζdx, dζdy, dζdz,
              iel,
              ::CL, QT::Inexact, SD::NSD_3D, AD::ContGal)
    #
    # ∇f = [∂f∂x, ∂f/∂y, ∂f/∂z]
    #
    for k=1:ngl
        for j=1:ngl
            for i=1:ngl
                ωJac = ω[i]*ω[j]*ω[k]*Je[iel,i,j,k]
                
                dfdξ = 0.0
                dfdη = 0.0
                dfdζ = 0.0
                @turbo for m = 1:ngl
                    dfdξ += dψ[m,i]*f[m,j,k]
                    dfdη += dψ[m,j]*f[i,m,k]
                    dfdζ += dψ[m,k]*f[i,j,m]
                end
                dξdx_ijk = dξdx[iel,i,j,k]
                dξdy_ijk = dξdy[iel,i,j,k]
                dξdz_ijk = dξdz[iel,i,j,k]
                
                dηdx_ijk = dηdx[iel,i,j,k]
                dηdy_ijk = dηdy[iel,i,j,k]
                dηdz_ijk = dηdz[iel,i,j,k]

                dζdx_ijk = dζdx[iel,i,j,k]
                dζdy_ijk = dζdy[iel,i,j,k]
                dζdz_ijk = dζdz[iel,i,j,k]
                
                ∇f_el[iel,i,j,k,1]   = ωJac*(dfdξ*dξdx_ijk + dfdη*dηdx_ijk + dfdζ*dζdx_ijk)
                ∇f_el[iel,i,j,k,2]   = ωJac*(dfdξ*dξdy_ijk + dfdη*dηdy_ijk + dfdζ*dζdy_ijk)
                ∇f_el[iel,i,j,k,end] = ωJac*(dfdξ*dξdz_ijk + dfdη*dηdz_ijk + dfdζ*dζdz_ijk)
                
            end
        end
    end
end 
