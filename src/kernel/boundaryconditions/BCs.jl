include("custom_bcs.jl")

#
# Did the user's boundary routine prescribe a value for this component?
#
# user_bc_dirichlet! receives qbdy pre-filled with a sentinel and writes the
# components it wants imposed; a component whose value it merely echoes
# (e.g. the tangential momentum of a free-slip wall) must be left alone,
# otherwise its RHS would be zeroed and the wall would become no-slip. That
# "did it change?" test used to be Kopriva's AlmostEqual, which declares two
# numbers equal whenever they are within an ABSOLUTE 2e-6 of each other and
# either is below 1e-6. On a stratified atmosphere spanning many decades of
# density this silently switches the walls off: with ρ ≈ 7e-9 at the top of
# the solar corona of problems/MHD/fluxEmergenceSon2025, the wall-normal
# momentum stays below 2e-6 up to a velocity of ~300 C_s, the prescribed
# zero was never applied and the atmosphere drained through the "wall" with
# an exponentially growing downflow. The test is now RELATIVE, scaled by the
# larger of the two values and of the reference state of that point (which
# keeps the roundoff of the PERT-form projections q + qe - qe, of order
# eps·|qe|, below the threshold, as the old absolute tolerance did).
#
@inline function bc_value_changed(qb, ua, qref)
    return abs(qb - ua) > 1.0e-10*max(abs(qb), abs(ua), abs(qref))
end

"""
    face_node_column(connijk, e, ip, i, j, ngl) -> (a, b)

Element-local horizontal indices of the boundary-face node `ip` on the bottom
(k = 1) layer of element `e`, so that `connijk[e,a,b,k]` walks up the node's
own column. A face's (i,j) ordering is not the element's: indexing connijk
with the face indices pairs the wall node with another column. Returns (i,j)
unchanged if `ip` is not on the element's k = 1 layer.
"""
@inline function face_node_column(connijk, e, ip, i, j, ngl)
    @inbounds connijk[e,i,j,1] == ip && return i, j
    @inbounds for bb in 1:ngl, aa in 1:ngl
        connijk[e,aa,bb,1] == ip && return aa, bb
    end
    return i, j
end

"""
    wall_column_node(connijk, coords, e, ip, i, j, ngl, m) -> point

The m-th point (m = 1: `ip` itself) of the wall point `ip`'s own column in element `e`, counted from the
wall, along the element-local axis that is vertical. On meshes p4est refined near the wall that axis is k
and the wall is the k = 1 layer: connijk[e, a, b, m] with face_node_column's (a, b). Unrefined elements
read from gmsh (DBG_P4EST without pre-refinement) can have their vertical along i or j, or the wall at
index ngl; indexing k = m there gave a point on the wall itself (z_ref = 0 -> log(0) in the CCM flux).
`coords` is 3 x npoin.
"""
@inline function wall_column_node(connijk, coords, e, ip, i, j, ngl, m)
    a, b = face_node_column(connijk, e, ip, i, j, ngl)
    @inbounds if connijk[e, a, b, 1] == ip && coords[3, connijk[e, a, b, ngl]] != coords[3, ip]
        return connijk[e, a, b, m]
    end
    @inbounds for c = 1:ngl, bb = 1:ngl, aa = 1:ngl
        connijk[e, aa, bb, c] == ip || continue
        z0 = coords[3, connijk[e, 1, 1, 1]]
        d1 = abs(coords[3, connijk[e, ngl, 1, 1]] - z0); d2 = abs(coords[3, connijk[e, 1, ngl, 1]] - z0)
        d3 = abs(coords[3, connijk[e, 1, 1, ngl]] - z0)
        ax = d3 >= d1 && d3 >= d2 ? 3 : (d2 >= d1 ? 2 : 1)
        idx = ax == 1 ? aa : ax == 2 ? bb : c
        s = idx == 1 ? m : ngl - m + 1
        return ax == 1 ? connijk[e, s, bb, c] : ax == 2 ? connijk[e, aa, s, c] : connijk[e, aa, bb, s]
    end
    return connijk[e, a, b, m]
end


function apply_boundary_conditions_dirichlet!(u, uaux, t,qe,
                                              coords, 
                                              nx, ny, nz,
                                              npoin, npoin_linear,
                                              poin_in_bdy_edge, poin_in_bdy_face,
                                              nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ψ, dψ,
                                              xmax, ymax, zmax, xmin, ymin, zmin, RHS, rhs_el, ubdy,
                                              connijk_lag,
                                              bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                              connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                              Tabs, qn,
                                              ω, neqs, inputs, AD, SD; bc_cons = nothing)

    if inputs[:lperiodic_1d] && typeof(SD) == NSD_1D

        apply_periodicity!(u, uaux, t,qe,
                           npoin_linear, ψ, dψ,
                           RHS, rhs_el, ubdy,
                           ω, neqs, inputs, AD, SD)
    elseif bc_cons !== nothing
        # constraints inferred at setup (bc_constraints.jl): impose values on the state only;
        # the tendency is constrained after the global assembly (apply_bc_constraints_rhs!).
        apply_bc_constraints_state!(bc_cons, u, uaux, qe, t, coords,
                                    xmin, xmax, ymin, ymax, zmin, zmax, ubdy, neqs, npoin, inputs)
    else
        build_custom_bcs_dirichlet!(SD, t,
                                    coords,
                                    nx, ny, nz, npoin, npoin_linear,
                                    poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                                    xmax, ymax, zmax, xmin, ymin, zmin, ubdy, uaux, u, qe,
                                    connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type, RHS, rhs_el,
                                    connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                          Tabs, qn,
                          neqs, dirichlet!, neumann, inputs)
    end
end

#
# DG (DiscGal): boundary conditions are FLUXES, not node values.
#
# The strong path above overwrites uaux/RHS at the points listed in
# poin_in_bdy_edge. Under DiscGal that array is meaningless twice over: it
# carries CG point ids, while mesh.x/connijk were renumbered to the
# duplicated-DOF DG numbering (add_high_order_nodes_2D_gmsh_dg!), so the
# writes would land on whatever DG node happens to share the index; and even
# with correct ids, clamping a node value and zeroing its RHS is the CG way
# of imposing a boundary condition, not the DG one. DG imposes it weakly,
# through the numerical flux on the boundary faces built by
# build_dg_faces_2D! and consumed by surface_rhs_el! (see dg_boundary_ghost!).
#
# This is a no-op rather than an error because it is also the right answer
# for the periodic DG cases, whose boundary edges are all periodic tags that
# the strong path skips anyway.
#
function apply_boundary_conditions_dirichlet!(u, uaux, t, qe,
                                              coords,
                                              nx, ny, nz,
                                              npoin, npoin_linear,
                                              poin_in_bdy_edge, poin_in_bdy_face,
                                              nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ψ, dψ,
                                              xmax, ymax, zmax, xmin, ymin, zmin, RHS, rhs_el, ubdy,
                                              connijk_lag,
                                              bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                              connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                              Tabs, qn,
                                              ω, neqs, inputs, AD::DiscGal, SD; to_el::Bool = false)
    nothing
end

function apply_boundary_conditions_neumann!(u, uaux, t,qe,
                                            coords,
                                            nx, ny, nz,
                                            npoin, npoin_linear,
                                            poin_in_bdy_edge, poin_in_bdy_face,
                                            nedges_bdy, nfaces_bdy,
                                            ngl, ngr, nelem_semi_inf, ψ, dψ,
                                            xmax, ymax, zmax, xmin, ymin, zmin,
                                            RHS, rhs_el, ubdy,
                                            connijk_lag, bdy_edge_in_elem,
                                            bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                            connijk, Jef,
                                            S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                            τ_f, wθ, wqv,
                                            Tabs, qn,
                                            ω, neqs, inputs, AD, SD; to_el::Bool = false)

    build_custom_bcs_neumann!(SD, t,
                              @view(coords[:, :]),
                              nx, ny, nz, npoin, npoin_linear, 
                              poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                              xmax, ymax, zmax, xmin, ymin, zmin, ubdy, uaux, u, qe,
                              connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type, RHS, rhs_el,
                              connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                              τ_f, wθ, wqv,
                              Tabs, qn,
                              neqs, dirichlet!, neumann, inputs; to_el = to_el)
end


# DG (DiscGal): see the dirichlet method above. The surface integral of a
# boundary flux is the DG boundary term itself, already applied in
# surface_rhs_el!; the CG Neumann builder would add a second one, on
# CG-numbered points.
function apply_boundary_conditions_neumann!(u, uaux, t, qe,
                                            coords,
                                            nx, ny, nz,
                                            npoin, npoin_linear,
                                            poin_in_bdy_edge, poin_in_bdy_face,
                                            nedges_bdy, nfaces_bdy,
                                            ngl, ngr, nelem_semi_inf, ψ, dψ,
                                            xmax, ymax, zmax, xmin, ymin, zmin,
                                            RHS, rhs_el, ubdy,
                                            connijk_lag, bdy_edge_in_elem,
                                            bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                            connijk, Jef,
                                            S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                            τ_f, wθ, wqv,
                                            Tabs, qn,
                                            ω, neqs, inputs, AD::DiscGal, SD)
    nothing
end

function apply_periodicity!(u, uaux, t, qe,
                            npoin_linear, ψ, dψ,
                            RHS, rhs_el, ubdy,
                            ω, neqs, inputs, AD::FD, SD::NSD_1D)

    #this only works for a scalar equation.
    #adjust for systems.
    u[npoin_linear] = u[1]
end


function apply_periodicity!(u, uaux, t,qe,
                            npoin_linear, ψ, dψ,
                            RHS, rhs_el, ubdy,
                            ω, neqs, inputs, AD::ContGal, SD::NSD_1D)
    nothing
end

function apply_periodicity!(u, uaux, t, qe,
                            npoin_linear, ψ, dψ,
                            RHS, rhs_el, ubdy,
                            ω, neqs, inputs, AD::DiscGal, SD::NSD_1D)
    # DG periodicity is a flux face (see surface_rhs_el!), not a node identification.
    nothing
end

function apply_periodicity!(u, uaux, t,qe,
                            npoin_linear, ψ, dψ,
                            RHS, rhs_el, ubdy,
                            ω, neqs, inputs, AD::FD, SD::NSD_2D)
    error(" BCs.jl: FD not implemented for NSD_2D yet! ")
end


function apply_periodicity!(u, uaux, t,qe,
                            npoin_linear, ψ, dψ,
                            RHS, rhs_el, ubdy,
                            ω, neqs, inputs, AD::ContGal, SD::NSD_2D)
    nothing
end


function apply_periodicity!(u, uaux, t,qe,
                            npoin_linear, ψ, dψ,
                            RHS, rhs_el, ubdy,
                            ω, neqs, inputs, AD::DiscGal, SD::NSD_2D)
    # DG periodicity is a flux face (see surface_rhs_el!), not a node identification.
    # NOTE: currently unreachable in 2D — the single call site (this file, dirichlet
    # wrapper) gates on lperiodic_1d && NSD_1D. Defensive, mirroring the ContGal
    # 2D method above.
    nothing
end

function apply_boundary_conditions_lin_solve!(L, t, qe,
                                              coords,
                                              nx, ny, nz,
                                              npoin, npoin_linear,
                                              poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                              ngl, ngr, nelem_semi_inf,
                                              ψ, dψ,
                                              xmax, ymax, zmax, xmin, ymin, zmin,
                                              RHS, rhs_el, ubdy,
                                              connijk_lag, bdy_edge_in_elem, bdy_edge_type,
                                              ω, neqs, inputs, AD, SD)

    if inputs[:lsparse]
        # SM HERE: uncomment this and write it for the Ax=b problem when using Dirichlet.
        build_custom_bcs_lin_solve_sparse!(SD, t, coords, nx, ny, nz, npoin, npoin_linear,
                                           poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                           ngl, ngr, nelem_semi_inf, ω,
                                           xmax, ymax, zmax, xmin, ymin, zmin, ubdy, qe,
                                           connijk_lag, bdy_edge_in_elem, bdy_edge_type, RHS, L,
                                           neqs, dirichlet!, neumann, inputs)
    else
        # SM HERE: uncomment this and write it for the Ax=b problem when using Dirichlet.
        build_custom_bcs_lin_solve!(SD, t, coords, nx, ny, nz, npoin, npoin_linear,
                                    poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                    ngl, ngr, nelem_semi_inf, ω,
                                    xmax, ymax, zmax, xmin, ymin, zmin, ubdy, qe,
                                    connijk_lag, bdy_edge_in_elem, bdy_edge_type, RHS, L,
                                    neqs, dirichlet!, neumann, inputs)
    end
    
end

function build_custom_bcs_dirichlet!(::NSD_1D, t,
                                     coords,
                                     nx, ny, nz, npoin, 
                                     npoin_linear, poin_in_bdy_edge, poin_in_bdy_face,
                                     nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                                     xmax, ymax, zmax, xmin, ymin, zmin, qbdy, uaux, u, qe,
                                     connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                     RHS, rhs_el,
                                     connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                     Tabs, qn,
                                     neqs, dirichlet!, neumann, inputs)
    
    ip = 1
    fill!(qbdy, 4325789.0)
    user_bc_dirichlet!(@view(uaux[ip,:]), @view(coords[:, ip]), t, "left", qbdy, @view(qe[ip,:]),inputs[:SOL_VARS_TYPE])
    for ieq =1:neqs
        if bc_value_changed(qbdy[ieq], uaux[ip,ieq], qe[ip,ieq]) && !AlmostEqual(qbdy[ieq],4325789.0) # WHAT's this for?
            uaux[ip,ieq] = qbdy[ieq]
            RHS[ip, ieq] = 0.0
        end
    end
    
    ip=npoin_linear
    fill!(qbdy, 4325789.0)
    user_bc_dirichlet!(@view(uaux[ip,:]), @view(coords[:, ip]), t, "right", qbdy, @view(qe[ip,:]),inputs[:SOL_VARS_TYPE])
    for ieq =1:neqs
        if bc_value_changed(qbdy[ieq], uaux[ip,ieq], qe[ip,ieq]) && !AlmostEqual(qbdy[ieq],4325789.0) # WHAT's this for?
            uaux[ip,ieq] = qbdy[ieq]
            RHS[ip, ieq] = 0.0
        end
    end

    #Map back to u after applying b.c.
    uaux2u!(u, uaux, neqs, npoin)

end

function build_custom_bcs_neumann!(::NSD_1D, t,
                                   coords,
                                   nx, ny, nz, npoin, 
                                   npoin_linear, poin_in_bdy_edge, poin_in_bdy_face,
                                   nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                                   xmax, ymax, zmax, xmin, ymin, zmin, qbdy, uaux, u, qe,
                                   connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type, RHS, rhs_el,
                                   connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                   τ_f, wθ, wqv,
                                   Tabs, qn,
                                   neqs, dirichlet!, neumann, inputs; to_el::Bool = false)

    # In 1D the boundary integral ∮ ψ F dS is the flux at the two end nodes, "left" (x = xmin,
    # outward normal -1) and "right" (x = xmax, normal +1), the same tags user_bc_dirichlet! sees.
    # Same hook and keywords as in 2D/3D; q1 is the next node inward. Skipped for periodic 1D
    # and on an end that continues into Laguerre (semi-infinite) elements.
    inputs[:bdy_fluxes]::Bool || return nothing
    inputs[:lperiodic_1d]     && return nothing
    SOL_VARS_TYPE = inputs[:SOL_VARS_TYPE]
    PhysConst     = PhysicalConst{Float64}()
    for (ip, tag, n, laguerre) in ((1,            "left",  -1.0, inputs[:llaguerre_1d_left]),
                                   (npoin_linear, "right",  1.0, inputs[:llaguerre_1d_right]))
        laguerre && continue
        ip1 = _neighbour_node_1d(connijk, ngl, ip)
        F = qbdy                     # neqs-long work vector, free once the Dirichlet pass is done
        fill!(F, zero(eltype(F)))
        user_bc_neumann!(F, @view(uaux[ip, :]), @view(uaux[ip1, :]), @view(qe[ip, :]), @view(qe[ip1, :]),
                         tag, @view(coords[:, ip]), zeros(3), zeros(1), SOL_VARS_TYPE, PhysConst;  # τ_f, wθ: unused work vectors, as in 2D/3D
                         t = t, nx = n, ny = 0.0, nz = 0.0)
        for ieq = 1:neqs
            RHS[ip, ieq] += F[ieq]
        end
    end
    return nothing
end

# The node next to the end node ip, inside the element that has ip as its first or last node.
function _neighbour_node_1d(connijk, ngl, ip)
    for e = 1:size(connijk, 1)
        connijk[e, 1,   1, 1] == ip && return connijk[e, 2,       1, 1]
        connijk[e, ngl, 1, 1] == ip && return connijk[e, ngl - 1, 1, 1]
    end
    return ip
end

function build_custom_bcs_dirichlet!(::NSD_2D, t,
                                     coords,
                                     nx, ny, nz, npoin, 
                                     npoin_linear, poin_in_bdy_edge, poin_in_bdy_face,
                                     nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                                     xmax, ymax, zmax, xmin, ymin, zmin, qbdy, uaux, u, qe,
                                     connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type, RHS, rhs_el,
                                     connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                     Tabs, qn,
                                     neqs, dirichlet!, neumann, inputs)

    #
    # WARNING: Notice that the b.c. are applied to uaux[:,:] and NOT u[:]!
    #          That
    for iedge = 1:nedges_bdy 
        iel  = bdy_edge_in_elem[iedge]
        
        if  bdy_edge_type[iedge] != "periodicx" && bdy_edge_type[iedge] != "periodicz" &&
            bdy_edge_type[iedge] != "periodic1" && bdy_edge_type[iedge] != "periodic2" &&
            bdy_edge_type[iedge] != "Laguerre"
            
            for k=1:ngl
                ip = poin_in_bdy_edge[iedge,k]
                nx_l = nx[iedge,k]
                ny_l = ny[iedge,k]
                fill!(qbdy, 4325789.0)
                
                user_bc_dirichlet!(@view(uaux[ip,:]), @view(coords[:, ip]), t, bdy_edge_type[iedge], qbdy, nx_l, ny_l, @view(qe[ip,:]),inputs[:SOL_VARS_TYPE])
                
                for ieq =1:neqs
                    if bc_value_changed(qbdy[ieq], uaux[ip,ieq], qe[ip,ieq]) && !AlmostEqual(qbdy[ieq],4325789.0) # WHAT's this for?
                        uaux[ip,ieq] = qbdy[ieq]
                        RHS[ip, ieq] = 0.0
                    end
                end
            end
        end
    end

    if nelem_semi_inf > 0
        # Semi-infinite layer (see laguerre_side_columns_2D in bc_constraints.jl):
        # a column side continuing a boundary of the finite domain inherits its
        # tag; the far end takes :laguerre_tag when :llaguerre_bc is on.
        sides = laguerre_side_columns_2D(connijk_lag, coords, poin_in_bdy_edge, bdy_edge_type,
                                         nedges_bdy, nelem_semi_inf, ngl, ngr)
        for (e, i, tag, nx_l, ny_l) in sides, k = 2:ngr
            _laguerre_dirichlet_node!(uaux, RHS, qbdy, qe, coords, t, connijk_lag[e,i,k],
                                      tag, nx_l, ny_l, neqs, inputs)
        end
        if inputs[:llaguerre_bc]
            tag = inputs[:laguerre_tag]
            for e = 1:nelem_semi_inf, i = 1:ngl
                nx_l, ny_l = laguerre_far_normal(connijk_lag, coords, e, i, ngr)
                _laguerre_dirichlet_node!(uaux, RHS, qbdy, qe, coords, t, connijk_lag[e,i,ngr],
                                          tag, nx_l, ny_l, neqs, inputs)
            end
        end
    end
    uaux2u!(u, uaux, neqs, npoin)
end
function _laguerre_dirichlet_node!(uaux, RHS, qbdy, qe, coords, t, ip, tag, nx_l, ny_l, neqs, inputs)
    fill!(qbdy, 4325789.0)
    user_bc_dirichlet!(@view(uaux[ip,:]), @view(coords[:, ip]), t, tag, qbdy, nx_l, ny_l, @view(qe[ip,:]), inputs[:SOL_VARS_TYPE])
    for ieq = 1:neqs
        if bc_value_changed(qbdy[ieq], uaux[ip,ieq], qe[ip,ieq]) && !AlmostEqual(qbdy[ieq], 4325789.0)
            uaux[ip,ieq] = qbdy[ieq]
            RHS[ip, ieq] = 0.0
        end
    end
end

function build_custom_bcs_neumann!(::NSD_2D, t,
                                   coords,
                                   nx, ny, nz, npoin,
                                   npoin_linear, poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                                   xmax, ymax, zmax, xmin, ymin, zmin, qbdy, uaux, u, qe,
                                   connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type, RHS, rhs_el,
                                   connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                   τ_f, wθ, wqv,
                                   Tabs, qn,
                                   neqs, dirichlet!, neumann, inputs; to_el::Bool = false)

    # WARNING: Notice that the b.c. are applied to uaux[:,:] and NOT u[:]!
    #          That
    PhysConst        = PhysicalConst{Float64}()
    micro            = size(Tabs, 1)
    lbdy_fluxes      = inputs[:bdy_fluxes]::Bool
    lbulk_fluxes     = inputs[:bulk_fluxes]::Bool
    SOL_VARS_TYPE    = inputs[:SOL_VARS_TYPE]
    ifirst_wall_node = inputs[:ifirst_wall_node_index]::Int
    δhf              = inputs[:δhf]
    user_heatflux    = inputs[:user_heatflux]

    τ_f_local = zeros(Float64, 3)
    wθ_local  = zeros(Float64, 1)
    wqv_local = zeros(Float64, 1)

    if (lbdy_fluxes)
        for iedge = 1:nedges_bdy
            F_surf .= 0.0
            # Periodic seams and Laguerre (semi-infinite) edges are not physical boundaries:
            # no flux enters through them.
            bc_is_skipped_tag(bdy_edge_type[iedge]) && continue
            if (lbulk_fluxes)
                for i = 1:ngl
                    ip  = poin_in_bdy_edge[iedge,i]
                    e   = bdy_edge_in_elem[iedge]
                    ip1 = connijk[e,i,2]
                    if (Tabs[ip] < 1)
                        θ = 0.0
                        θ1 = 0.0
                    else
                        θ = Tabs[ip]*(PhysConst.pref/uaux[ip,end])^(1/PhysConst.cpoverR)
                        θ1 = Tabs[ip1]*(PhysConst.pref/uaux[ip1,end])^(1/PhysConst.cpoverR)
                    end
                    bulk_surface_flux!(@view(F_surf[i,:]),
                                       uaux[ip,:], uaux[ip1,:],
                                       qe[ip,:], qe[ip1,:],
                                       θ, θ1,
                                       qn[ip], qn[ip1])
                end

            else
                for i = 1:ngl
                    ip  = poin_in_bdy_edge[iedge,i]
                    e   = bdy_edge_in_elem[iedge]
                    ip1 = connijk[e, i, ifirst_wall_node]

                    θ  = 0.0
                    θ1 = 0.0
                    qn1 = 0
                    qn2 = 0
                    if (micro > 1)
                        qn1 = qn[ip]
                        qn2 = qn[ip1]
                        if (Tabs[ip] < 1)
                            θ  = uaux[ip,  4]/uaux[ip,  1]
                            θ1 = uaux[ip1, 4]/uaux[ip1, 1]
                        else
                            θ  = Tabs[ip] *(PhysConst.pref/uaux[ip,  end])^(1/PhysConst.cpoverR)
                            θ1 = Tabs[ip1]*(PhysConst.pref/uaux[ip1, end])^(1/PhysConst.cpoverR)
                        end
                    end

                    if (bdy_edge_type[iedge] == "MOST")
                        ipsfc = connijk[e, i, 1]
                        if SOL_VARS_TYPE == TOTAL()
                            ρ        = uaux[ip1, 1]
                            u_inside = uaux[ip1, 2]/ρ
                            w_inside = uaux[ip1, 3]/ρ
                            θ_inside = uaux[ip1, 4]/ρ
                            θ_sfc    = uaux[ipsfc, 4]/uaux[ipsfc, 1]
                        else # PERT
                            ρ        = uaux[ip1, 1] + qe[ip1, 1]
                            u_inside = (uaux[ip1, 2] + qe[ip1, 2])/ρ
                            w_inside = (uaux[ip1, 3] + qe[ip1, 3])/ρ
                            θ_inside = (uaux[ip1, 4] + qe[ip1, 4])/ρ
                            θ_sfc    = (uaux[ipsfc, 4] + qe[ipsfc, 4])/(uaux[ipsfc, 1] + qe[ipsfc, 1])
                        end

                        vprojectedaux = u_inside*nx[iedge,i] + w_inside*ny[iedge,i]
                        u_inside = u_inside - vprojectedaux*nx[iedge,i]
                        w_inside = w_inside - vprojectedaux*ny[iedge,i]

                        if (micro > 1)
                            θ_inside = Tabs[ip1] *(PhysConst.pref/uaux[ip1,  end])^(1/PhysConst.cpoverR)
                            θ_sfc    = Tabs[ipsfc]*(PhysConst.pref/uaux[ipsfc, end])^(1/PhysConst.cpoverR)
                        end

                        Δx = coords[1, ip1] - coords[1, ipsfc]
                        Δy = coords[2, ip1] - coords[2, ipsfc]
                        z_inside = abs(Δx*nx[iedge,i] + Δy*ny[iedge,i])

                        if (micro > 1)
                            T_sfc   = 299.88 #K
                            p_sfc   = 101200.0
                            θ_sfc   = T_sfc*(PhysConst.pref/p_sfc)^(1/PhysConst.cpoverR)
                            qv_in   = uaux[ip1, 5]/ρ
                            qv_sfc  = PhysConst.salt_factor * qsat(T_sfc, p_sfc, PhysConst)
                            CM_MOST!(τ_f_local, wθ_local, wqv_local,
                                     ρ, u_inside, 0.0, w_inside, θ_inside, θ_sfc, z_inside, PhysConst,
                                     qv_in, qv_sfc, 2e-4, 2e-4)
                        else
                            CM_MOST!(τ_f_local, wθ_local,
                                     ρ, u_inside, 0.0, w_inside, θ_inside, θ_sfc, z_inside, PhysConst,
                                     0.1, 0.01)
                        end

                        F_surf[i, 2] = τ_f_local[1]
                        F_surf[i, 3] = τ_f_local[3]

                        if (micro > 1)
                            F_surf[i, 4] = ρ*PhysConst.cp*wθ_local[1] + ρ*PhysConst.Lc*wqv_local[1]
                            F_surf[i, 5] = wqv_local[1]
                        else
                            F_surf[i, 4] = wθ_local[1]*(1.0 - δhf) + user_heatflux*δhf
                        end
                    else
                        user_bc_neumann!(@view(F_surf[i,:]), @view(uaux[ip,:]), @view(uaux[ip1,:]),
                                         @view(qe[ip,:]), @view(qe[ip1,:]),
                                         bdy_edge_type[iedge],
                                         @view(coords[:, ip]),
                                         τ_f_local, wθ_local, SOL_VARS_TYPE, PhysConst;
                                         θ  = θ,
                                         θ1 = θ1,
                                         qn0 = qn1,
                                         qn1 = qn2,
                                         t  = t,                                    # time
                                         nx = nx[iedge,i], ny = ny[iedge,i], nz = 0.0)  # outward unit normal
                    end
                end
            end
            compute_segment_integral!(S_face, F_surf, ω, Jef, iedge, ngl)
        end
    end
    if (lbdy_fluxes)
        DSS_segment_integral!(S_flux, S_face, M_edge_inv, nedges_bdy, ngl, connijk, poin_in_bdy_edge, bdy_edge_in_elem, neqs)

        for ieq = 1:neqs
            RHS[:, ieq] .+= S_flux[:,ieq]
        end

    end
end


function build_custom_bcs_lin_solve_sparse!(::NSD_2D, t, coords, nx, ny, nz,
                                            npoin, npoin_linear, poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                            ngl, ngr, nelem_semi_inf, ω,
                                            xmax, ymax, zmax, xmin, ymin, zmin, qbdy, qe,
                                            connijk_lag, bdy_edge_in_elem, bdy_edge_type, RHS, L,
                                            neqs, dirichlet!, neumann, inputs)

    for iedge = 1:nedges_bdy

        if (bdy_edge_type[iedge] != "periodicx" && bdy_edge_type[iedge] != "periodic1" &&
            bdy_edge_type[iedge] != "periodicz" && bdy_edge_type[iedge] != "periodic3" &&
            bdy_edge_type[iedge] != "Laguerre")
            
             for k=1:ngl
                ip = poin_in_bdy_edge[iedge,k]
                nx_l = nx[iedge,k]
                ny_l = ny[iedge,k]
                fill!(qbdy, 4325789.0)
                
                user_bc_dirichlet!(@view(RHS[ip,:]),
                                   @view(coords[:, ip]), t,
                                   bdy_edge_type[iedge],
                                   qbdy,
                                   nx_l, ny_l,
                                   @view(qe[ip,:]),
                                   inputs[:SOL_VARS_TYPE])
                
                for ieq=1:neqs
                    RHS[ip,ieq] = qbdy[ieq]
                end

            end
        end
    end

    if ("Laguerre" in bdy_edge_type)
        # Column sides continuing a boundary of the finite domain inherit its
        # tag and Dirichlet value (see laguerre_side_columns_2D); the far end
        # j = ngr is homogeneous (decay at infinity).
        sides = laguerre_side_columns_2D(connijk_lag, coords, poin_in_bdy_edge, bdy_edge_type,
                                         nedges_bdy, nelem_semi_inf, ngl, ngr)
        # k = 1 included: the base corner node is a finite-boundary node, but the
        # sparse path does not replace the finite-boundary rows of L when a
        # Laguerre layer is present.
        for (e, i, tag, nx_l, ny_l) in sides, k = 1:ngr
            ip = connijk_lag[e, i, k]
            fill!(qbdy, 4325789.0)
            user_bc_dirichlet!(@view(RHS[ip,:]), @view(coords[:, ip]), t, tag, qbdy,
                               nx_l, ny_l, @view(qe[ip,:]), inputs[:SOL_VARS_TYPE])
            for ip1 = 1:npoin
                L[ip,ip1] = 0.0
            end
            L[ip,ip] = 1.0
            for ieq = 1:neqs
                RHS[ip,ieq] = qbdy[ieq]
            end
        end

        for e=1:nelem_semi_inf
            for i=1:ngl
                ip = connijk_lag[e, i, ngr]
                for ip1 = 1:npoin
                    L[ip,ip1] = 0.0
                end
                L[ip,ip] = 1.0
                RHS[ip] = 0.0
            end
        end

    else
        # Replace bdy rows in global L (in sparse storage):
        apply_dirichlet_bc_inplace!(L, poin_in_bdy_edge, ngl)
    end
    
end

function apply_dirichlet_bc_inplace!(L::SparseMatrixCSC, poin_in_bdy_edge, ngl)
 """
    Apply Dirichlet boundary conditions by modifying sparse matrix in-place
    Sets boundary rows to: L[ip, :] = 0, L[ip, ip] = 1
    
    This is efficient when the number of boundary nodes is small relative to matrix size.
    """
    
    # Get boundary node indices
    boundary_nodes = Int[]
    for iedge = 1:size(poin_in_bdy_edge, 1)
        for k = 1:ngl
            ip = poin_in_bdy_edge[iedge, k]
            if ip > 0  # Valid node index
                push!(boundary_nodes, ip)
            end
        end
    end
    
    # Remove duplicates and sort
    boundary_nodes = unique!(sort!(boundary_nodes))
    
    #println("Applying boundary conditions to $(length(boundary_nodes)) nodes")
    
    # Method 1a: Direct modification (works but not most efficient)
    for ip in boundary_nodes
        # Zero out entire row
        for j = 1:size(L, 2)
            L[ip, j] = 0.0
        end
        # Set diagonal to 1
        L[ip, ip] = 1.0
    end
    
    return L
end


function build_custom_bcs_lin_solve!(::NSD_2D, t, coords,
                                     nx, ny, nz,
                                     npoin, npoin_linear, poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                     ngl, ngr, nelem_semi_inf, ω,
                                     xmax, ymax, zmax, xmin, ymin, zmin, qbdy, qe,
                                     connijk_lag, bdy_edge_in_elem, bdy_edge_type, RHS, L,
                                     neqs, dirichlet!, neumann, inputs)
    
    for iedge = 1:nedges_bdy

        if (bdy_edge_type[iedge] != "periodicx" && bdy_edge_type[iedge] != "periodic1" &&
            bdy_edge_type[iedge] != "periodicz" && bdy_edge_type[iedge] != "periodic3" &&
            bdy_edge_type[iedge] != "Laguerre")
            
            for k=1:ngl
                ip = poin_in_bdy_edge[iedge,k]
                nx_l = nx[iedge,k]
                ny_l = ny[iedge,k]
                fill!(qbdy, 4325789.0)
                
                user_bc_dirichlet!(@view(RHS[ip,:]), @view(coords[:, ip]), t,
                                   bdy_edge_type[iedge], qbdy, nx_l, ny_l, @view(qe[ip,:]),inputs[:SOL_VARS_TYPE])

                for ip1 = 1:npoin
                    L[ip,ip1] = 0.0
                end
                L[ip,ip] = 1.0
                for ieq=1:neqs
                    RHS[ip,ieq] = qbdy[ieq]
                end

            end
        end
    end
    
    if ("Laguerre" in bdy_edge_type)
        # Column sides continuing a boundary of the finite domain inherit its
        # tag and Dirichlet value (see laguerre_side_columns_2D); the far end
        # j = ngr is homogeneous (decay at infinity).
        sides = laguerre_side_columns_2D(connijk_lag, coords, poin_in_bdy_edge, bdy_edge_type,
                                         nedges_bdy, nelem_semi_inf, ngl, ngr)
        # k = 1 included: the base corner node is a finite-boundary node, but the
        # sparse path does not replace the finite-boundary rows of L when a
        # Laguerre layer is present.
        for (e, i, tag, nx_l, ny_l) in sides, k = 1:ngr
            ip = connijk_lag[e, i, k]
            fill!(qbdy, 4325789.0)
            user_bc_dirichlet!(@view(RHS[ip,:]), @view(coords[:, ip]), t, tag, qbdy,
                               nx_l, ny_l, @view(qe[ip,:]), inputs[:SOL_VARS_TYPE])
            for ip1 = 1:npoin
                L[ip,ip1] = 0.0
            end
            L[ip,ip] = 1.0
            for ieq = 1:neqs
                RHS[ip,ieq] = qbdy[ieq]
            end
        end

        for e=1:nelem_semi_inf
            for i=1:ngl
                ip = connijk_lag[e, i, ngr]
                for ip1 = 1:npoin
                    L[ip,ip1] = 0.0
                end
                L[ip,ip] = 1.0
                RHS[ip] = 0.0
            end
        end
    end
    
end


function build_custom_bcs_dirichlet!(::NSD_3D, t, coords, nx, ny, nz, npoin, npoin_linear, poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy, ngl, ngr, nelem_semi_inf, ω,
                                     xmax, ymax, zmax, xmin, ymin, zmin, qbdy, uaux, u, qe,
                                     connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type, RHS, rhs_el,
                                     connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                     Tabs, qn,
                                     neqs, dirichlet!, neumann, inputs)
    #
    # WARNING: Notice that the b.c. are applied to uaux[:,:] and NOT u[:]!
    #          That
    #for ip = 1:npoin
    PhysConst = PhysicalConst{Float64}()
    for iface = 1:nfaces_bdy

        if (bdy_face_type[iface] != "periodicx" && bdy_face_type[iface] != "periodic1" &&
            bdy_face_type[iface] != "periodicz" && bdy_face_type[iface] != "periodic2" &&
            bdy_face_type[iface] != "periodicy" && bdy_face_type[iface] != "periodic3" )
            
            for i=1:ngl
                for j=1:ngl
                    fill!(qbdy, 4325789.0)
                    ip = poin_in_bdy_face[iface,i,j]
                    user_bc_dirichlet!(@view(uaux[ip,:]),
                                       @view(coords[:, ip]), 
                                       t, bdy_face_type[iface], qbdy,
                                       nx[iface,i,j], ny[iface,i,j], nz[iface,i,j],
                                       xmin, xmax,
                                       ymin, ymax,
                                       zmin, zmax,
                                       @view(qe[ip,:]), inputs[:SOL_VARS_TYPE])
                    for ieq =1:neqs
                        if bc_value_changed(qbdy[ieq], uaux[ip,ieq], qe[ip,ieq]) && !AlmostEqual(qbdy[ieq],4325789.0) # WHAT's this for?
                            uaux[ip,ieq] = qbdy[ieq]
                            RHS[ip, ieq] = 0.0
                        end
                    end
                end
            end
        end
    end

    #Map back to u after applying b.c.
    uaux2u!(u, uaux, neqs, npoin)
end


function build_custom_bcs_neumann!(::NSD_3D, t, coords, nx, ny, nz, npoin, npoin_linear,
                                   poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                   ngl, ngr, nelem_semi_inf, ω,
                                   xmax, ymax, zmax, xmin, ymin, zmin,
                                   qbdy, uaux, u, qe,
                                   connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                   RHS, rhs_el,
                                   connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                   τ_f, wθ, wqv,
                                   Tabs, qn,
                                   neqs, dirichlet!,
                                   neumann, inputs; to_el::Bool = false)
    # Function barrier: SOL_VARS_TYPE, δhf and user_heatflux come out of the untyped inputs Dict.
    # Read them once here and pass them as arguments, so the per-node face loop below compiles
    # with concrete types (no dynamic dispatch / allocation per boundary node and RK stage).
    _build_custom_bcs_neumann_3d!(t, coords, nx, ny, nz, npoin, npoin_linear,
                                  poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                  ngl, ngr, nelem_semi_inf, ω,
                                  xmax, ymax, zmax, xmin, ymin, zmin,
                                  qbdy, uaux, u, qe,
                                  connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                  RHS, rhs_el,
                                  connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                  τ_f, wθ, wqv,
                                  Tabs, qn,
                                  neqs, dirichlet!,
                                  neumann, inputs,
                                  inputs[:SOL_VARS_TYPE], Float64(inputs[:δhf]), Float64(inputs[:user_heatflux]),
                                  to_el)
end

function _build_custom_bcs_neumann_3d!(t, coords, nx, ny, nz, npoin, npoin_linear,
                                       poin_in_bdy_edge, poin_in_bdy_face, nedges_bdy, nfaces_bdy,
                                       ngl, ngr, nelem_semi_inf, ω,
                                       xmax, ymax, zmax, xmin, ymin, zmin,
                                       qbdy, uaux, u, qe,
                                       connijk_lag, bdy_edge_in_elem, bdy_edge_type, bdy_face_in_elem, bdy_face_type,
                                       RHS, rhs_el,
                                       connijk, Jef, S_face, S_flux, F_surf, M_surf_inv, M_edge_inv, M_inv,
                                       τ_f, wθ, wqv,
                                       Tabs, qn,
                                       neqs, dirichlet!,
                                       neumann, inputs,
                                       SOL_VARS_TYPE, δhf::Float64, user_heatflux::Float64, to_el::Bool = false)

    PhysConst           = PhysicalConst{Float64}()
    micro               = size(Tabs,1)
    lbdy_fluxes         = inputs[:bdy_fluxes]::Bool
    lbulk_fluxes        = inputs[:bulk_fluxes]::Bool
    ifirst_wall_node    = inputs[:ifirst_wall_node_index]::Int
    # The wall-model arrays τ_f, wθ exist only when the MOST wall model is in use. Otherwise the
    # user hook gets these zeroed work vectors instead (as in 2D), so reading them gives 0 and
    # writing them is harmless; a plain flux condition then needs no wall-model setting.
    lwm       = size(τ_f, 1) >= nfaces_bdy && nfaces_bdy > 0
    τ_f_local = zeros(Float64, 3)
    wθ_local  = zeros(Float64, 1)
    
    for iface = 1:nfaces_bdy
        if (lbdy_fluxes)
            F_surf .= 0.0
            # Periodic seams and Laguerre faces are not physical boundaries: no flux enters there.
            bc_is_skipped_tag(bdy_face_type[iface]) && continue
            if (lbulk_fluxes)
                if (coords[3, poin_in_bdy_face[iface,3,3]] == zmin)
                    for i = 1:ngl
                        for j = 1:ngl
                            ip  = poin_in_bdy_face[iface,i,j]
                            e   = bdy_face_in_elem[iface]
                            ip1 = connijk[e,i,j,2]
                            if (Tabs[ip] < 1)
                                θ = 0.0
                                θ1 = 0.0
                            else
                                θ = Tabs[ip]*(PhysConst.pref/uaux[ip,end])^(1/PhysConst.cpoverR)
                                θ1 = Tabs[ip1]*(PhysConst.pref/uaux[ip1,end])^(1/PhysConst.cpoverR)
                            end
                            bulk_surface_flux!(@view(F_surf[i,j,:]), @view(uaux[ip,:]), @view(uaux[ip1,:]), @view(qe[ip,:]), @view(qe[ip1,:]), θ, θ1, qn[ip], qn[ip1])                        
                            #@info F_surf[i,j,:]
                        end
                    end
                end
            
            else
                #if (coords[3, poin_in_bdy_face[iface,3,3]] == zmin) # FOR YT THIS WOULDN'T WORK WITH TOPOGRAPHY
                    for i = 1:ngl
                        for j = 1:ngl
                            

                            ip  = poin_in_bdy_face[iface,i,j]
                            e   = bdy_face_in_elem[iface]

                            #Inside point
                            ip1 = connijk[e,i,j,ifirst_wall_node]
                            
                            θ = 0.0   
                            θ1 = 0.0 
                            qn1 = 0.0
                            qn2 = 0.0
                            if (micro > 1)
                                qn1 = qn[ip]
                                qn2 = qn[ip1]
                                if (Tabs[ip] < 1)
                                    θ  = uaux[ip,5]/uaux[ip,1]
                                    θ1 = uaux[ip1,5]/uaux[ip1,1]
                                else
                                    θ  = Tabs[ip]*(PhysConst.pref/uaux[ip,end])^(1/PhysConst.cpoverR)
                                    θ1 = Tabs[ip1]*(PhysConst.pref/uaux[ip1,end])^(1/PhysConst.cpoverR)
                                end
                            end

                            # if (false)
                            if (bdy_face_type[iface] == "MOST")
                                ipsfc    = connijk[e,i,j,1]
                                if SOL_VARS_TYPE == TOTAL()
                                    ρ        = uaux[ip1, 1]
                                    u_inside = uaux[ip1, 2]/ρ
                                    v_inside = uaux[ip1, 3]/ρ
                                    w_inside = uaux[ip1, 4]/ρ
                                    θ_inside = uaux[ip1,   5]/ρ
                                    θ_sfc    = uaux[ipsfc, 5]/uaux[ipsfc, 1]
                                else # PERT
                                    ρ        = uaux[ip1, 1] + qe[ip1, 1]
                                    u_inside = (uaux[ip1, 2] + qe[ip1, 2])/ρ
                                    v_inside = (uaux[ip1, 3] + qe[ip1, 3])/ρ
                                    w_inside = (uaux[ip1, 4] + qe[ip1, 4])/ρ
                                    θ_inside = (uaux[ip1,   5] + qe[ip1,   5])/ρ
                                    θ_sfc    = (uaux[ipsfc, 5] + qe[ipsfc, 5])/(uaux[ipsfc, 1] + qe[ipsfc, 1])
                                end

                                vprojectedaux = u_inside*nx[iface,i,j] + v_inside*ny[iface,i,j] + w_inside*nz[iface,i,j]

                                u_inside = u_inside - vprojectedaux*nx[iface,i,j]
                                v_inside = v_inside - vprojectedaux*ny[iface,i,j]
                                w_inside = w_inside - vprojectedaux*nz[iface,i,j]

                                if (micro > 1)
                                    θ_inside = Tabs[ip1]*(PhysConst.pref/uaux[ip1,end])^(1/PhysConst.cpoverR)
                                    θ_sfc    = Tabs[ipsfc]*(PhysConst.pref/uaux[ipsfc,end])^(1/PhysConst.cpoverR)
                                end

                                Δx = coords[1, ip1] - coords[1, ipsfc]
                                Δy = coords[2, ip1] - coords[2, ipsfc]
                                Δz = coords[3, ip1] - coords[3, ipsfc]
                                z_inside = abs(Δx*nx[iface,i,j] + Δy*ny[iface,i,j] + Δz*nz[iface,i,j])

                                if (micro > 1)
                                    T_sfc    = 299.88 #K
                                    p_sfc    = 101200.0
                                    θ_sfc    = T_sfc*(PhysConst.pref/p_sfc)^(1/PhysConst.cpoverR)
                                    qv_in  = uaux[ip1, 6]/ρ
                                    qv_sfc = PhysConst.salt_factor * qsat(T_sfc, p_sfc, PhysConst)
                                    CM_MOST!(@view(τ_f[iface,i,j,:]), @view(wθ[iface,i,j,:]), @view(wqv[iface,i,j,:]),
                                            ρ, u_inside, v_inside, w_inside, θ_inside, θ_sfc, z_inside, PhysConst,
                                            qv_in, qv_sfc, 2e-4, 2e-4)
                                else
                                    CM_MOST!(@view(τ_f[iface,i,j,:]), @view(wθ[iface,i,j,:]),
                                            ρ, u_inside, v_inside, w_inside, θ_inside, θ_sfc, z_inside, PhysConst,
                                            0.1, 0.01)
                                end
                                # @info τ_f[iface,i,j,1], τ_f[iface,i,j,2], τ_f[iface,i,j,3]
                                F_surf[i,j,2] = τ_f[iface,i,j,1]
                                F_surf[i,j,3] = τ_f[iface,i,j,2]
                                F_surf[i,j,4] = τ_f[iface,i,j,3]

                                if (micro > 1)
                                    F_surf[i,j,5] = ρ*PhysConst.cp*wθ[iface,i,j,1] + ρ*PhysConst.Lc*wqv[iface,i,j,1]
                                    F_surf[i,j,6] = wqv[iface,i,j,1]
                                else
                                    F_surf[i,j,5] = wθ[iface,i,j,1]*(1.0- δhf) + user_heatflux*δhf
                                end
                            else
                                user_bc_neumann!(@view(F_surf[i,j,:]), @view(uaux[ip,:]), @view(uaux[ip1,:]),
                                                 @view(qe[ip,:]), @view(qe[ip1,:]),
                                                 bdy_face_type[iface],
                                                 @view(coords[:, ip]),
                                                 lwm ? @view(τ_f[iface,i,j,:]) : fill!(τ_f_local, 0.0),
                                                 lwm ? @view(wθ[iface,i,j,:])  : fill!(wθ_local, 0.0),
                                                 SOL_VARS_TYPE, PhysConst;
                                                 θ = θ,
                                                 θ1 = θ1,
                                                 qn0 = qn1,
                                                 qn1=qn2,
                                                 t  = t,                                  # time
                                                 nx = nx[iface,i,j], ny = ny[iface,i,j],  # outward unit normal
                                                 nz = nz[iface,i,j])
                            end
                        end
                    end
                 #end
            end
            compute_surface_integral!(@view(S_face[iface,:,:,:]), F_surf, ω, @view(Jef[iface,:,:]), ngl, neqs)
        end
        
    end
    #@info maximum(S_face[:,:,:,2]), maximum(S_face[:,:,:,5]), maximum(S_face[:,:,:,6])
    #@info minimum(S_face[:,:,:,2]), minimum(S_face[:,:,:,5]), minimum(S_face[:,:,:,6])
    if (lbdy_fluxes)
        if to_el
            # Face integrals to the ELEMENT RHS, before the non-conforming gather and DSS.
            surface_integral_to_el!(rhs_el, S_face, connijk, poin_in_bdy_face, bdy_face_in_elem,
                                    nfaces_bdy, ngl, neqs)
        else
            DSS_surface_integral!(S_flux, S_face, M_surf_inv, nfaces_bdy, ngl,
                                  @view(coords[3, :]), zmin, connijk, poin_in_bdy_face, bdy_face_in_elem, neqs)
            #@info maximum(S_flux[:,2]), maximum(S_flux[:,5])
            # @info minimum(S_flux[:,2]), minimum(S_flux[:,5])
            RHS[:,:] .= @view(RHS[:,:]) .+ @view(S_flux[:,:])
        end
    end
end
