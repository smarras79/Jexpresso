# Surface kernels and node-to-element CSR ported from Jexpresso sm/SWjacc
# (29c3a3242, sphere_rhs_jacc.jl and rhs_jacc.jl).
function _jacc_build_p2e(connijk, npoin::Int, nelem::Int, ngl::Int)

    ntot = nelem*ngl*ngl

    counts = zeros(Int, npoin)
    @inbounds for iel = 1:nelem, j = 1:ngl, i = 1:ngl
        counts[connijk[iel,i,j]] += 1
    end

    ptr = Vector{Int}(undef, npoin+1)
    ptr[1] = 1
    @inbounds for ip = 1:npoin
        ptr[ip+1] = ptr[ip] + counts[ip]
    end
    ptr[npoin+1] == ntot + 1 ||
        error(" # ERROR rhs_jacc.jl: connijk does not cover every node exactly once;",
              " got ", ptr[npoin+1]-1, " entries for ", ntot, " element nodes.")

    cursor = copy(ptr)
    pel = Vector{Int}(undef, ntot)     # not `pi`: that is Base.pi
    pix = Vector{Int}(undef, ntot)
    pjy = Vector{Int}(undef, ntot)
    @inbounds for iel = 1:nelem, j = 1:ngl, i = 1:ngl
        ip = connijk[iel,i,j]
        m  = cursor[ip]
        pel[m] = iel; pix[m] = i; pjy[m] = j
        cursor[ip] = m + 1
    end

    return ptr, pel, pix, pjy
end

function _jacc_sphere_volume!(iel, i, j, q, qe, coords, connijk,
                              flux, source, neq, PhysConst, lpert)

    @inbounds ip = connijk[iel, i, j]

    qip  = @view(q[ip, 1:neq])
    qeip = @view(qe[ip, :])

    # 3*neq values, equation-major: (F₁,G₁,H₁, F₂,G₂,H₂, …)
    @inbounds flux[iel, i, j, 1:3*neq] .= user_flux_gpu(qip, qeip, PhysConst, lpert)

    @inbounds source[iel, i, j, 1:neq] .= user_source_gpu(qip, qeip,
                                                          coords[1, ip], coords[2, ip],
                                                          coords[3, ip],
                                                          PhysConst, lpert)
    return nothing
end

function _jacc_sphere_visc_grad!(iel, i, j, q, connijk,
                                 dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                                 Je, dψ, ω, gξ, gη, μ, νel, ngl, neq)

    T = eltype(gξ)

    @inbounds ωJac = ω[i]*ω[j]*Je[iel, i, j]

    @inbounds a1x = dξdx[iel, i, j]; a1y = dξdy[iel, i, j]; a1z = dξdz[iel, i, j]
    @inbounds a2x = dηdx[iel, i, j]; a2y = dηdy[iel, i, j]; a2z = dηdz[iel, i, j]

    @inbounds for ieq = 1:neq

        ν = μ[ieq]*νel[iel]
        if ν <= zero(T)
            gξ[iel, i, j, ieq] = zero(T)
            gη[iel, i, j, ieq] = zero(T)
            continue
        end

        dqdξ = zero(T)
        dqdη = zero(T)
        for k = 1:ngl
            dqdξ += dψ[k, i]*q[connijk[iel, k, j], ieq]
            dqdη += dψ[k, j]*q[connijk[iel, i, k], ieq]
        end

        # ∇ₛq — tangential by construction, a¹ and a² being tangent vectors
        qx = dqdξ*a1x + dqdη*a2x
        qy = dqdξ*a1y + dqdη*a2y
        qz = dqdξ*a1z + dqdη*a2z

        gξ[iel, i, j, ieq] = ν*(qx*a1x + qy*a1y + qz*a1z)*ωJac
        gη[iel, i, j, ieq] = ν*(qx*a2x + qy*a2y + qz*a2z)*ωJac
    end
    return nothing
end

function _jacc_sphere_divergence!(iel, i, j, flux, source,
                                   dξdx, dξdy, dξdz, dηdx, dηdy, dηdz,
                                   dψ, rhs_el, ngl, neq)

    T = eltype(rhs_el)

    @inbounds a1x = dξdx[iel, i, j]; a1y = dξdy[iel, i, j]; a1z = dξdz[iel, i, j]
    @inbounds a2x = dηdx[iel, i, j]; a2y = dηdy[iel, i, j]; a2z = dηdz[iel, i, j]

    @inbounds for ieq = 1:neq

        b = 3*(ieq - 1)          # equation-major flux base: F=b+1, G=b+2, H=b+3

        dFdξ = zero(T); dFdη = zero(T)
        dGdξ = zero(T); dGdη = zero(T)
        dHdξ = zero(T); dHdη = zero(T)

        for k = 1:ngl
            dψ_ki = dψ[k, i]
            dψ_kj = dψ[k, j]
            dFdξ += dψ_ki*flux[iel, k, j, b+1];  dFdη += dψ_kj*flux[iel, i, k, b+1]
            dGdξ += dψ_ki*flux[iel, k, j, b+2];  dGdη += dψ_kj*flux[iel, i, k, b+2]
            dHdξ += dψ_ki*flux[iel, k, j, b+3];  dHdη += dψ_kj*flux[iel, i, k, b+3]
        end

        dFdx = dFdξ*a1x + dFdη*a2x
        dGdy = dGdξ*a1y + dGdη*a2y
        dHdz = dHdξ*a1z + dHdη*a2z

        rhs_el[iel, i, j, ieq] = (dFdx + dGdy + dHdz) - source[iel, i, j, ieq]
    end
    return nothing
end

# DynSGS uses the unweighted divergence before this weak diffusion pass.
function _jacc_sphere_residual!(iel, i, j, rhs_el, gξ, gη, Je, dψ, ω, ngl, neq)
    @inbounds for ieq = 1:neq
        t = zero(eltype(rhs_el))
        for k = 1:ngl
            t += dψ[i, k]*gξ[iel, k, j, ieq] + dψ[j, k]*gη[iel, i, k, ieq]
        end
        rhs_el[iel,i,j,ieq] = -ω[i]*ω[j]*Je[iel,i,j]*rhs_el[iel,i,j,ieq] - t
    end
    return nothing
end

function _jacc_sphere_dss!(ip, rhs_el, RHS, p2e_ptr, p2e_e, p2e_i, p2e_j, neq)

    T = eltype(RHS)

    @inbounds lo = p2e_ptr[ip]
    @inbounds hi = p2e_ptr[ip+1] - 1

    @inbounds for ieq = 1:neq
        s = zero(T)
        for m = lo:hi
            s += rhs_el[p2e_e[m], p2e_i[m], p2e_j[m], ieq]
        end
        RHS[ip, ieq] = s
    end
    return nothing
end

# Compress each statistic in a fixed order before copying it to the host.
@inline function _sphere_fold_partials!(k, out, work, ops, j=1)
    isempty(ops) && return nothing
    op = first(ops)
    @inbounds begin
        v = work[k,j]
        for i in k+size(out,1):size(out,1):size(work,1)
            v = op(v, work[i,j])
        end
        out[k,j] = v
    end
    return _sphere_fold_partials!(k, out, work, Base.tail(ops), j+1)
end

function _sphere_partial_means!(k, out, q, qe, mass, owner, rank)
    wsum = h = dh = mx = my = mz = zero(eltype(q))
    @inbounds for i in k:size(out,1):size(q,1)
        owner[i] == rank || continue
        w = mass[i]
        wsum += w
        h += w*q[i,1]
        dh += w*(q[i,1] - qe[i,1])
        mx += w*(q[i,2] - qe[i,2])
        my += w*(q[i,3] - qe[i,3])
        mz += w*(q[i,4] - qe[i,4])
    end
    @inbounds begin
        out[k,1] = wsum
        out[k,2] = h
        out[k,3] = dh
        out[k,4] = mx
        out[k,5] = my
        out[k,6] = mz
    end
    return nothing
end

function _sphere_partial_spreads!(k, out, q, qe, dh, mx, my, mz)
    dφ = dm = zero(eltype(q))
    @inbounds for i in k:size(out,1):size(q,1)
        dφ = max(dφ, abs(q[i,1] - qe[i,1] - dh))
        dm = max(dm, sqrt((q[i,2] - qe[i,2] - mx)^2 + (q[i,3] - qe[i,3] - my)^2 +
                          (q[i,4] - qe[i,4] - mz)^2))
    end
    @inbounds out[k,1] = dφ
    @inbounds out[k,2] = dm
    return nothing
end

function _sphere_partial_sgs!(k, out, q, conn, ngl, data, del, ν, cap, nφ, nm)
    vmax = rmax = vsum = zero(eltype(q))
    ncap = nstab = 0
    @inbounds for e in k:size(out,1):length(ν)
        ds = (; data..., del = view(del, e, :, :, :))
        v, res, vmax1, ratio = _sphere_dsgs_coefficient(ds, e, q, conn, ngl, nφ, nm)
        ncap += (res >= vmax1 && vmax1 > 0)
        nstab += (v > cap[e])
        v = min(v, cap[e])
        ν[e] = v
        vmax = max(vmax, v)
        rmax = max(rmax, ratio)
        vsum += v
    end
    @inbounds begin
        out[k,1] = vmax
        out[k,2] = rmax
        out[k,3] = vsum
        out[k,4] = ncap
        out[k,5] = nstab
    end
    return nothing
end

function _sphere_history_node!(i, u, qn, qnm1, qnm2)
    @inbounds for j in 1:4
        qnm2[i,j] = qnm1[i,j]
        qnm1[i,j] = qn[i,j]
        qn[i,j] = u[i,j]
    end
    return nothing
end

function _sphere_pack!(k, buf, a, ids)
    @inbounds for j in 1:4
        buf[k,j] = a[ids[k],j]
    end
    return nothing
end

function _sphere_unpack!(k, buf, a, ids)
    @inbounds for j in 1:4
        a[ids[k],j] = buf[k,j]
    end
    return nothing
end

# A missing local source is filled by the owner exchange.
function _sphere_interface_gather!(k, values, a, source)
    @inbounds for j in 1:4
        ip = source[k]
        values[k,j] = ip == 0 ? zero(eltype(a)) : a[ip,j]
    end
    return nothing
end

# One writer per row, including when multiple fine edges meet at a vertex.
function _sphere_interface_rows!(i, values, dst, ptr, src, weights, add)
    @inbounds for j in 1:4
        k = dst[i]
        v = add ? values[k,j] : zero(eltype(values))
        for l in ptr[i]:ptr[i+1]-1
            v += weights[l] * values[src[l],j]
        end
        values[k,j] = v
    end
    return nothing
end

function _sphere_interface_scatter!(i, a, values, nodes, slots)
    @inbounds for j in 1:4
        a[nodes[i],j] = values[slots[i],j]
    end
    return nothing
end

function _sphere_reproject!(i, u, crd)
    _sphere_project_node!(i, u, crd, 2)
    return nothing
end

function _sphere_mass_scale!(i, a, invmass)
    @inbounds for j in 1:4
        a[i,j] *= invmass[i]
    end
    return nothing
end

# Use element-local slots for the correction, then gather with the RHS CSR.
function _sphere_partial_limiter!(k, out, a, q, conn, ω, Je, ngl, φmin, Fr)
    θh = θm = one(eltype(q))
    nlim = nfail = 0
    @inbounds for e in k:size(out,1):size(conn,1)
        ok, θφ, θu, h, x, y, z = _sphere_cpos_factors(e, q, conn, ω, Je, ngl, φmin, Fr)
        nfail += !ok
        limited = θφ < 1 || θu < 1
        nlim += limited
        θh = min(θh, θφ)
        θm = min(θm, θu)
        for j in 1:ngl, i in 1:ngl
            ip = conn[e,i,j]
            w = ω[i]*ω[j]*Je[e,i,j]
            a[e,i,j,1] = limited ? w*(θu*θφ-1)*(q[ip,1]-h) : zero(h)
            a[e,i,j,2] = limited ? w*(θu-1)*(q[ip,2]-x) : zero(h)
            a[e,i,j,3] = limited ? w*(θu-1)*(q[ip,3]-y) : zero(h)
            a[e,i,j,4] = limited ? w*(θu-1)*(q[ip,4]-z) : zero(h)
        end
    end
    @inbounds begin
        out[k,1] = nlim
        out[k,2] = nfail
        out[k,3] = θh
        out[k,4] = θm
    end
    return nothing
end

function _sphere_partial_floor!(k, out, q, delta, correct, mass, owner, rank, φmin)
    deficit = excess = zero(eltype(q))
    lowest = eltype(q)(Inf)
    count = 0
    @inbounds for i in k:size(out,1):size(q,1)
        if correct
            for j in 1:4
                q[i,j] += delta[i,j]
            end
        end
        h = q[i,1]
        lowest = min(lowest, h)
        owner[i] == rank || continue
        if h < φmin
            deficit += mass[i]*(φmin-h)
            count += 1
        else
            excess += mass[i]*(h-φmin)
        end
    end
    @inbounds begin
        out[k,1] = lowest
        out[k,2] = deficit
        out[k,3] = excess
        out[k,4] = count
    end
    return nothing
end

function _sphere_partial_project!(k, out, q, crd, wn, corner, φmin, scale, correct, project)
    radial = wall = zero(eltype(q))
    @inbounds for i in k:size(out,1):size(q,1)
        if correct
            h = q[i,1]
            hnew = h < φmin ? φmin : φmin + scale*(h-φmin)
            r = h < φmin ? zero(h) : hnew/h
            q[i,1] = hnew
            for j in 2:4
                q[i,j] *= r
            end
        end
        if project
            radial = max(radial, _sphere_project_node!(i, q, crd, 2))
        end
        mn = q[i,2]*wn[1,i] + q[i,3]*wn[2,i] + q[i,4]*wn[3,i]
        wall = max(wall, abs(mn))
        for j in 1:3
            q[i,j+1] = corner[i] ? zero(mn) : q[i,j+1] - mn*wn[j,i]
        end
    end
    @inbounds out[k,1] = radial
    @inbounds out[k,2] = wall
    return nothing
end
