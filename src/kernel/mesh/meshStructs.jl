export St_extra_mesh
export St_mesh

Base.@kwdef mutable struct St_extra_mesh{TInt, TFloat, NSD, backend}

    # array shapes (fields, not type parameters: see the top of src/kernel/globalStructs.jl)
    dims1
    dims2
    dims3
    dims4
    dims5
    nelem
    npoin

    extra_coords  = KernelAbstractions.zeros(backend,TFloat, dims1)
    extra_coords_cart = KernelAbstractions.zeros(backend,TFloat, dims5)
    extra_connijk = KernelAbstractions.zeros(backend,TInt, dims2)
    extra_nelem::Union{TInt, Missing} = nelem
    extra_npoin::Union{TInt, Missing} = npoin
    extra_nop = KernelAbstractions.zeros(backend,TInt, dims3)
    extra_metrics = allocate_metrics(NSD, dims4[1], dims4[2], dims4[3], TFloat, backend)
    Minv = KernelAbstractions.zeros(backend,TFloat, npoin)
    ωθ = KernelAbstractions.zeros(backend,TInt, 5)
    ωϕ = KernelAbstractions.zeros(backend,TInt, 5)
    ψ = KernelAbstractions.zeros(backend,TInt, 5,5)
    dψ = KernelAbstractions.zeros(backend,TInt, 5,5)
    ref_level = KernelAbstractions.zeros(backend,TInt,nelem)
end

Base.@kwdef mutable struct St_mesh{TInt, TFloat, backend}

    x::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    y::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    z::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    # LAYOUT: coords is (nsd, npoin) -- a node's coordinates are ADJACENT in
    # memory, so touching a node costs one cache line instead of nsd of them.
    coords::Matrix{TFloat} = KernelAbstractions.zeros(backend, TFloat, 1, 2)
    
    x_ho::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    y_ho::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    z_ho::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)

    Δx::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    Δy::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)
    Δz::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 2)

    # ---------------------------------------------------------------------
    # Surface grids embedded in 3D: a 2D MANIFOLD (cell dimension 2, point
    # dimension 3), e.g. a cubed sphere. Such a grid is read by the ordinary
    # gmsh path like every other grid — mod_mesh_read_gmsh! sets `lmanifold`
    # from the mesh model itself, and it changes exactly two things: the
    # linear nodes keep their z, and the high-order LGL nodes are interpolated
    # in (x,y,z) instead of (x,y).
    #
    # `radius > 0` additionally snaps every node radially onto the shell, so
    # the LGL points sit ON the sphere rather than on the chord of the linear
    # element. `lon`/`lat` are then filled from (x,y,z); all four stay at their
    # defaults for ordinary flat grids.
    # ---------------------------------------------------------------------
    lmanifold::Bool = false
    radius::TFloat  = 0.0
    lon::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 0)
    lat::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 0)


    xmin::Union{TFloat, Missing} = -1.0;
    xmax::Union{TFloat, Missing} = +1.0;
    
    ymin::Union{TFloat, Missing} = -1.0;
    ymax::Union{TFloat, Missing} = +1.0;

    zmin::Union{TFloat, Missing} = -1.0;
    zmax::Union{TFloat, Missing} = +1.0;
    
    npx::Union{TInt, Missing} = 1
    npy::Union{TInt, Missing} = 1
    npz::Union{TInt, Missing} = 1
    
    nelem::Union{TInt, Missing} = 1
    nelem_semi_inf::Union{TInt, Missing} = 0# Semi infinite elements for Laguerre BC
    nelem_int::Union{TInt, Missing} = 1    # internal elements
    npoin::Union{TInt, Missing} = 1        # This is updated after populating with high-order nodes
    npoin_original::Union{TInt, Missing} =1# Storage for original npoin if modified for Laguerre semi_inf
    npoin_linear::Union{TInt, Missing} = 1 # This is always the original number of the first-order grid
    nelem_bdy::Union{TInt, Missing} = 1    # bdy elements
    
    nedges::Union{TInt, Missing} = 1       # total number of edges
    nedges_bdy::Union{TInt, Missing} = 1   # bdy edges
    nedges_int::Union{TInt, Missing} = 1   # internal edges
    
    nfaces::Union{TInt, Missing} = 1       # total number of faces
    nfaces_bdy::Union{TInt, Missing} = 1   # bdy faces
    nfaces_int::Union{TInt, Missing} = 1   # internal faces

    # global for MPI
    gnelem::Union{TInt, Missing} = 1
    gnpoin::Union{TInt, Missing} = 1        # This is updated after populating with high-order nodes
    gnpoin_linear::Union{TInt, Missing} = 1 # This is always the original number of the first-order grid
    gnedges::Union{TInt, Missing} = 1       # total number of edges
    gnfaces::Union{TInt, Missing} = 1       # total number of faces
    
    nsd::Union{TInt, Missing} = 1              # number of space dim
    nop::Union{TInt, Missing} = 4              # poly order
    ngl::Union{TInt, Missing} = nop + 1        # number of quad point 
    ngr::Union{TInt, Missing} = 0              # nop_gr
    lLaguerre::Union{Bool, Missing} = false # whether or not Laguerre boundaries are in the mesh
    npoin_el::Union{TInt, Missing} = 1         # Total number of points in the reference element
    

    NNODES_EL::Union{TInt, Missing}  =  2^nsd
    NEDGES_EL::Union{TInt, Missing}  = 12
    NFACES_EL::Union{TInt, Missing}  =  6
    EDGE_NODES::Union{TInt, Missing} =  2
    FACE_NODES::Union{TInt, Missing} =  4
    
    #low and high order connectivity tables
    cell_node_ids::JeGeom.ConnTable{Int64}    = JeGeom.ConnTable(Int64[1, 1], Int64[])
    cell_node_ids_ho::JeGeom.ConnTable{Int64} = JeGeom.ConnTable(Int64[1, 1], Int64[])
    cell_edge_ids::JeGeom.ConnTable{Int64}    = JeGeom.ConnTable(Int64[1, 1], Int64[])
    cell_face_ids::JeGeom.ConnTable{Int64}    = JeGeom.ConnTable(Int64[1, 1], Int64[])
    face_edge_ids::JeGeom.ConnTable{Int64}    = JeGeom.ConnTable(Int64[1, 1], Int64[])
    facet_cell_ids::JeGeom.ConnTable{Int64}   = JeGeom.ConnTable(Int64[1, 1], Int64[])

    connijk_lag::Array{TInt,4} = KernelAbstractions.zeros(backend,TInt, 0, 0, 0, 0)
    connijk::Array{TInt,4} =  KernelAbstractions.zeros(backend,TInt, 0, 0, 0, 0)
    conn_edgesijk::Array{Int64,2} = KernelAbstractions.zeros(backend, TInt, 0, 0)    # edge analogue of connijk
    conn_facesijk::Array{Int64,2} = KernelAbstractions.zeros(backend, TInt, 0, 0)    # face analogue of connijk

    el_min::Matrix{TFloat} = KernelAbstractions.zeros(backend,TFloat, 0, 0)
    el_max::Matrix{TFloat} = KernelAbstractions.zeros(backend,TFloat, 0, 0)

    conn::Array{TInt,2}   = KernelAbstractions.zeros(backend, TInt, 0, 0)
    conn_unique_edges::JeGeom.ConnTable{Int64} = JeGeom.ConnTable(Int64[1, 1], Int64[])
    conn_unique_edges1::Matrix{Int64} = Array{Int64}(undef,  1, 2)
    conn_unique_faces::JeGeom.ConnTable{Int64} = JeGeom.ConnTable(Int64[1, 1], Int64[])
    poin_in_edge::Matrix{TInt}          = Array{TInt}(undef, 0, 0)
    internal_poin_in_edge::Matrix{TInt} = Array{TInt}(undef, 0, 0)
    conn_edge_el::Array{TInt,3}          = Array{TInt}(undef, 0, 0, 0)
    poin_in_face::Array{TInt,3}          = Array{TInt}(undef, 0, 0, 0)
    conn_face_el::Array{TInt,3}          = Array{TInt}(undef, 0, 0, 0)
    face_in_elem::Array{TInt,3}          = Array{TInt}(undef, 0, 0, 0)

    # Skeleton arrays needed by "element learning"
    lengthΓ::Int  = 0  #non-repeated bdy points from mesh.poin_in_bdy_edge
    lengthO::Int  = 0  #all internal, including edges, but without domain's bdy
    length∂τ::Int = 0
    lengthIo::Int = 0
    length∂O::Int = 0
    Γ::Array{TInt, 1}  = KernelAbstractions.zeros(backend, TInt, lengthΓ)
    O::Array{TInt, 1}  = KernelAbstractions.zeros(backend, TInt, lengthO)
    ∂τ::Array{TInt, 1} = KernelAbstractions.zeros(backend, TInt, length∂τ)
    Io::Array{TInt, 1} = KernelAbstractions.zeros(backend, TInt, lengthIo)
    ∂O::Array{TInt, 1} = KernelAbstractions.zeros(backend, TInt, length∂O)
        
    edge_g_color::Array{Int64, 1} = zeros(Int64, 1)
    
    #MPI variables
    rank::Int                = 0
    ip2gip::Vector{TInt}              = KernelAbstractions.zeros(backend, TInt, 0)
    gip2owner::Vector{TInt}           = KernelAbstractions.zeros(backend, TInt, 0)
    gip2ip::Vector{TInt}              = KernelAbstractions.zeros(backend, TInt, 0)
    ip_dup_next::Vector{TInt}         = KernelAbstractions.zeros(backend, TInt, 0)
    ncf_sync::Any = nothing
    parts               = 1
    nparts::Int              = 1
    
    #Auxiliary arrays for boundary conditions
    edge_in_elem::Vector{TInt}              = KernelAbstractions.zeros(backend, TInt, 0)
    bdy_edge_in_elem::Vector{TInt}          = KernelAbstractions.zeros(backend, TInt, 0)
    poin_in_bdy_edge::Matrix{TInt}          = KernelAbstractions.zeros(backend, TInt, 0, 0)
    internal_poin_in_bdy_edge::Matrix{TInt} = KernelAbstractions.zeros(backend, TInt, 0, 0)
    internal_poin_in_elem::Matrix{TInt}     = KernelAbstractions.zeros(backend, TInt, 0, 0)
    bdy_face_in_elem::Vector{TInt}          = KernelAbstractions.zeros(backend, TInt, 0)
    poin_in_bdy_face::Array{TInt,3}          = KernelAbstractions.zeros(backend, TInt, 0, 0, 0)
    elem_to_face::Array{TInt,5}              = KernelAbstractions.zeros(backend, TInt, 0, 0, 0, 0, 0)
    elem_to_edge::Array{TInt,4}              = KernelAbstractions.zeros(backend, TInt, 0, 0, 0, 0)
    edge_type::Vector{Union{Nothing, String}}     = Array{Union{Nothing, String}}(nothing, 1)
    face_type::Vector{Union{Nothing, String}}     = Array{Union{Nothing, String}}(nothing, 1)
    bdy_edge_type::Vector{Union{Nothing, String}} = Array{Union{Nothing, String}}(nothing, 1)
    bdy_face_type::Vector{Union{Nothing, String}} = Array{Union{Nothing, String}}(nothing, 1)
    bdy_edge_type_id::Vector{TInt}          = KernelAbstractions.zeros(backend, TInt, 0)

    # TFloat, not TInt: Δelem holds the shortest corner-to-corner distance in
    # each element (mesh.jl fills it with a TFloat array), and SGS.jl consumes
    # it as Δelem::AbstractVector{TT} with Δ = Δelem[ie]/ngl. The TInt default
    # was the odd one out — Δelem_s/Δelem_l next to it are already 0.0.
    Δelem::Vector{TFloat} = KernelAbstractions.zeros(backend, TFloat, 0)
    Δelem_s::TFloat              = 0.0
    Δelem_l::TFloat              = 0.0
    Δeffective_s::TFloat         = 0.0
    Δeffective_l::TFloat = 0.0
    # Smallest distance between two ADJACENT LGL nodes anywhere in the mesh —
    # the length scale the explicit time step actually has to resolve. It is
    # NOT Δelem_s/nop: LGL points cluster towards the element edges like
    # 1/nop², so the true gap is 0.69·Δelem/nop at nop = 4 and the ratio keeps
    # growing with the order. Filled by compute_element_size_driver (mesh.jl)
    # on the grid as it stands, so it already includes any AMR refinement.
    # 0.0 means "not measured"; computeCFL falls back to Δeffective_s then.
    Δnode_s::TFloat              = 0.0

    SD::AbstractSpaceDimensions

    # for AMR
    ad_lvl::Vector{TInt}                     = KernelAbstractions.zeros(backend, TInt, 0)
    num_hanging_facets::Union{TInt, Missing} = 0
    non_conforming_facets::Vector{Vector{TInt}}                    = Vector{Vector{TInt}}(undef,num_hanging_facets)
    non_conforming_facets_parents_ghost::Vector{Vector{TInt}}      = Vector{Vector{TInt}}(undef,num_hanging_facets)
    non_conforming_facets_children_ghost::Vector{Vector{TInt}}     = Vector{Vector{TInt}}(undef,num_hanging_facets)

    pgip_ghost::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    pgip_owner::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    pgip_local::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    cgip_ghost::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    cgip_owner::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    cgip_local::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)

    q_local_c::Vector{TFloat}  = KernelAbstractions.zeros(backend, TFloat, 0)


    # non_conforming_facets arrays
    cip::Vector{TInt}         = KernelAbstractions.zeros(backend, TInt, 0)
    pip::Vector{TInt}         = KernelAbstractions.zeros(backend, TInt, 0)
    lfid::Vector{TInt}        = KernelAbstractions.zeros(backend, TInt, 0)
    half1::Vector{TInt}       = KernelAbstractions.zeros(backend, TInt, 0)
    half2::Vector{TInt}       = KernelAbstractions.zeros(backend, TInt, 0)
    IPc_list::Matrix{TInt}    = KernelAbstractions.zeros(backend, TInt, 0, 0)
    IPp_list::Matrix{TInt}    = KernelAbstractions.zeros(backend, TInt, 0, 0)
    IPc_list_pg::Matrix{TInt} = KernelAbstractions.zeros(backend, TInt, 0, 0)
    IPp_list_cg::Matrix{TInt} = KernelAbstractions.zeros(backend, TInt, 0, 0)
    # non_conforming_facets arrays for own child facet, ghost parent facet 
    cip_pg::Vector{TInt}   = KernelAbstractions.zeros(backend, TInt, 0)
    lfid_pg::Vector{TInt}  = KernelAbstractions.zeros(backend, TInt, 0)
    half1_pg::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    half2_pg::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    IPpg_list::Matrix{TInt}= KernelAbstractions.zeros(backend, TInt, 0, 0)
    # non_conforming_facets arrays for ghost child facet, own parent facet
    pip_cg::Vector{TInt}   = KernelAbstractions.zeros(backend, TInt, 0)
    lfid_cg::Vector{TInt}  = KernelAbstractions.zeros(backend, TInt, 0)
    half1_cg::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    half2_cg::Vector{TInt} = KernelAbstractions.zeros(backend, TInt, 0)
    IPcg_list::Matrix{TInt}= KernelAbstractions.zeros(backend, TInt, 0, 0)

    num_ncf::Union{TInt, Missing}    = 0
    num_ncf_pg::Union{TInt, Missing} = 0
    num_ncf_cg::Union{TInt, Missing} = 0

    # giga_les-only fields (added so the swapped mesh.jl can populate them):
    el2gel::Vector{TInt}              = KernelAbstractions.zeros(backend, TInt, 0)
    gel2owner::Vector{TInt}           = KernelAbstractions.zeros(backend, TInt, 0)
    el2sib::Vector{TInt}              = KernelAbstractions.zeros(backend, TInt, 0)
    sib2owner::Vector{TInt}           = KernelAbstractions.zeros(backend, TInt, 0)
    num_ncf_peri::Union{TInt, Missing}    = 0
    num_ncf_pg_peri::Union{TInt, Missing} = 0
    num_ncf_cg_peri::Union{TInt, Missing} = 0
    periodic_ncf_parent_gels::Vector{Int64} = Int64[]

    lneed_redistribute::Bool = false

    msg_suppress::Bool = false

    extra_mesh::Matrix{St_extra_mesh} = Array{St_extra_mesh}(undef, 0, 0)

    # ------------------------------------------------------------------
    # DG (DiscGal) interior + periodic face list — built by
    # build_dg_faces_2D! (mesh.jl) inside mod_mesh_read_gmsh!'s cached
    # region; consumed by surface_rhs_el!(::NSD_2D). Flat arrays so the
    # mesh cache saves/restores them (nested containers are skip-listed).
    # Empty under ContGal/FD. lfid slice convention over the (i,j)
    # lattice: 1=x-min(i=1), 2=x-max(i=ngl), 3=y-min(j=1), 4=y-max(j=ngl).
    # ------------------------------------------------------------------
    dg_face_eL::Vector{TInt}    = TInt[]     # left element; unit normal points L→R
    dg_face_eR::Vector{TInt}    = TInt[]     # right element
    dg_face_lfL::Vector{TInt}   = TInt[]     # local facet id of the face in eL
    dg_face_lfR::Vector{TInt}   = TInt[]     # local facet id of the face in eR
    dg_face_revR::Vector{Bool}  = Bool[]     # reverse eR's trace to align with eL's
    dg_face_nx::Vector{TFloat}  = TFloat[]   # unit normal (L→R), x component
    dg_face_ny::Vector{TFloat}  = TFloat[]   # unit normal (L→R), y component
    dg_face_Jf::Vector{TFloat}  = TFloat[]   # face Jacobian = edge length / 2 (straight edges)

    # ------------------------------------------------------------------
    # DG (DiscGal) PHYSICAL boundary face list — the faces of the same
    # build that have no partner element (everything tagged in the gmsh
    # file that is not periodic). Under DG a boundary condition is a flux,
    # not a node value: surface_rhs_el!(::NSD_2D) pairs the interior trace
    # with a ghost state built from the case's user_bc_dirichlet! and
    # sends the pair through the same numerical_flux! as an interior face.
    # The strong (node-overwriting) CG path is switched off under DiscGal
    # in BCs.jl — poin_in_bdy_edge carries CG point ids, which have no
    # meaning in the duplicated-DOF numbering.
    # Empty under ContGal/FD, and on a fully periodic DG mesh.
    # ------------------------------------------------------------------
    dg_bfac_e::Vector{TInt}     = TInt[]     # the one element owning the face
    dg_bfac_lf::Vector{TInt}    = TInt[]     # its local facet id (same slice convention)
    dg_bfac_nx::Vector{TFloat}  = TFloat[]   # unit normal, outward from the domain
    dg_bfac_ny::Vector{TFloat}  = TFloat[]
    dg_bfac_Jf::Vector{TFloat}  = TFloat[]   # face Jacobian = edge length / 2
    dg_bfac_tag::Vector{String} = String[]   # gmsh physical tag, passed to user_bc_dirichlet!

end
