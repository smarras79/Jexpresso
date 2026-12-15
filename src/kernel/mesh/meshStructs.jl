export St_extra_mesh
export St_mesh

Base.@kwdef mutable struct St_extra_mesh{TInt, TFloat, NSD, dims1, dims2, dims3, dims4, dims5, nelem, npoin, backend}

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

    x      = KernelAbstractions.zeros(backend, TFloat, 2)
    y      = KernelAbstractions.zeros(backend, TFloat, 2)
    z      = KernelAbstractions.zeros(backend, TFloat, 2)
    # LAYOUT: coords is (nsd, npoin) -- a node's coordinates are ADJACENT in
    # memory, so touching a node costs one cache line instead of nsd of them.
    coords = KernelAbstractions.zeros(backend, TFloat, 1, 2)
    
    x_ho = KernelAbstractions.zeros(backend, TFloat, 2)
    y_ho = KernelAbstractions.zeros(backend, TFloat, 2)
    z_ho = KernelAbstractions.zeros(backend, TFloat, 2)

    Δx = KernelAbstractions.zeros(backend, TFloat, 2)
    Δy = KernelAbstractions.zeros(backend, TFloat, 2)
    Δz = KernelAbstractions.zeros(backend, TFloat, 2)

    # ---------------------------------------------------------------------
    # Surface grids embedded in 3D: a 2D MANIFOLD (cell dimension 2, point
    # dimension 3), e.g. a cubed sphere. Such a grid is read by the ordinary
    # gmsh path like every other grid — mod_mesh_read_gmsh! sets `lmanifold`
    # from the Gridap model itself, and it changes exactly two things: the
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
    lon = KernelAbstractions.zeros(backend, TFloat, 0)
    lat = KernelAbstractions.zeros(backend, TFloat, 0)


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
    cell_node_ids::Table{Int64,Vector{Int64},Vector{Int64}}    = Gridap.Arrays.Table(zeros(nelem), zeros(1))
    cell_node_ids_ho::Table{Int64,Vector{Int64},Vector{Int64}} = Gridap.Arrays.Table(zeros(nelem), zeros(1))
    cell_edge_ids::Table{Int64,Vector{Int64},Vector{Int64}}    = Gridap.Arrays.Table(zeros(nelem), zeros(1))    
    cell_face_ids::Table{Int64,Vector{Int64},Vector{Int64}}    = Gridap.Arrays.Table(zeros(nelem), zeros(1))
    face_edge_ids::Table{Int64,Vector{Int64},Vector{Int64}}    = Gridap.Arrays.Table(zeros(nfaces), zeros(1))
    facet_cell_ids::Table{Int64,Vector{Int64},Vector{Int64}}   = Gridap.Arrays.Table(zeros(nfaces), zeros(1))

    connijk_lag = KernelAbstractions.zeros(backend,TInt, 0, 0, 0, 0)
    connijk =  KernelAbstractions.zeros(backend,TInt, 0, 0, 0, 0)
    conn_edgesijk::Array{Int64,2} = KernelAbstractions.zeros(backend, TInt, 0, 0)    # edge analogue of connijk
    conn_facesijk::Array{Int64,2} = KernelAbstractions.zeros(backend, TInt, 0, 0)    # face analogue of connijk

    el_min = KernelAbstractions.zeros(backend,TFloat, 0, 0)
    el_max = KernelAbstractions.zeros(backend,TFloat, 0, 0)

    conn::Array{TInt,2}   = KernelAbstractions.zeros(backend, TInt, 0, 0)
    conn_unique_edges     = Array{TInt}(undef,  1, 2)
    conn_unique_edges1    = Array{Int64}(undef,  1, 2)
    conn_unique_faces     = Array{TInt}(undef,  1, 4)
    poin_in_edge          = Array{TInt}(undef, 0, 0)
    internal_poin_in_edge = Array{TInt}(undef, 0, 0)
    conn_edge_el          = Array{TInt}(undef, 0, 0, 0)
    poin_in_face          = Array{TInt}(undef, 0, 0, 0)
    conn_face_el          = Array{TInt}(undef, 0, 0, 0)
    face_in_elem          = Array{TInt}(undef, 0, 0, 0)

    # Skeleton arrays needed by "element learning"
    lengthΓ  = 0  #non-repeated bdy points from mesh.poin_in_bdy_edge    
    lengthO  = 0  #all internal, including edges, but without domain's bdy
    length∂τ = 0
    lengthIo = 0
    length∂O = 0
    Γ::Array{TInt, 1}  = KernelAbstractions.zeros(backend, TInt, lengthΓ)
    O::Array{TInt, 1}  = KernelAbstractions.zeros(backend, TInt, lengthO)
    ∂τ::Array{TInt, 1} = KernelAbstractions.zeros(backend, TInt, length∂τ)
    Io::Array{TInt, 1} = KernelAbstractions.zeros(backend, TInt, lengthIo)
    ∂O::Array{TInt, 1} = KernelAbstractions.zeros(backend, TInt, length∂O)
        
    edge_g_color::Array{Int64, 1} = zeros(Int64, 1)
    
    #MPI variables
    rank                = 0
    ip2gip              = KernelAbstractions.zeros(backend, TInt, 0)
    gip2owner           = KernelAbstractions.zeros(backend, TInt, 0)
    gip2ip              = KernelAbstractions.zeros(backend, TInt, 0)
    parts               = 1
    nparts              = 1
    
    #Auxiliary arrays for boundary conditions
    edge_in_elem              = KernelAbstractions.zeros(backend, TInt, 0)
    bdy_edge_in_elem          = KernelAbstractions.zeros(backend, TInt, 0)
    poin_in_bdy_edge          = KernelAbstractions.zeros(backend, TInt, 0, 0)
    internal_poin_in_bdy_edge = KernelAbstractions.zeros(backend, TInt, 0, 0)
    internal_poin_in_elem     = KernelAbstractions.zeros(backend, TInt, 0, 0)
    bdy_face_in_elem          = KernelAbstractions.zeros(backend, TInt, 0)
    poin_in_bdy_face          = KernelAbstractions.zeros(backend, TInt, 0, 0, 0)
    elem_to_face              = KernelAbstractions.zeros(backend, TInt, 0, 0, 0, 0, 0)
    elem_to_edge              = KernelAbstractions.zeros(backend, TInt, 0, 0, 0, 0)
    edge_type                 = Array{Union{Nothing, String}}(nothing, 1)
    face_type                 = Array{Union{Nothing, String}}(nothing, 1)
    bdy_edge_type             = Array{Union{Nothing, String}}(nothing, 1)
    bdy_face_type             = Array{Union{Nothing, String}}(nothing, 1)
    bdy_edge_type_id          = KernelAbstractions.zeros(backend, TInt, 0)

    # TFloat, not TInt: Δelem holds the shortest corner-to-corner distance in
    # each element (mesh.jl fills it with a TFloat array), and SGS.jl consumes
    # it as Δelem::AbstractVector{TT} with Δ = Δelem[ie]/ngl. The TInt default
    # was the odd one out — Δelem_s/Δelem_l next to it are already 0.0.
    Δelem                = KernelAbstractions.zeros(backend, TFloat, 0)
    # Δelem is min(dx,dy,dz) — the right scale for a CFL bound, and the WRONG
    # one for an LES filter width. The two candidates for that are kept
    # separately:
    #
    #   Δelem_geo     (dx*dy*dz)^(1/3), the volume-equivalent isotropic size.
    #   Δelem_filter  what SMAG and VREM actually divide by nop and use. Filled
    #                 by compute_element_size_driver from :les_filter_width,
    #                 which defaults to :max = max(dx,dy,dz).
    #
    # WHY :max IS THE DEFAULT. A filter cannot resolve better than the COARSEST
    # direction of the cell it lives in. On this project's LES grids the element
    # is 160 x 160 x 40 m, so the volume-equivalent 100.8 m claims a resolution
    # in x and y that the grid does not have, and under-damps by (160/100.8)^2 =
    # 2.5x in eddy viscosity exactly where the horizontal grid is coarsest.
    # :min (min edge / nop) equals SAM's Cs*dz on this project's grids and is
    # what the SAM-alignment runs use. :geometric was REMOVED 2026-11-03: it gave
    # 3.8x SAM's mixing length, ~15x the eddy viscosity, and no cloud in 3 h.
    Δelem_geo            = KernelAbstractions.zeros(backend, TFloat, 0)
    Δelem_filter         = KernelAbstractions.zeros(backend, TFloat, 0)
    Δelem_s              = 0.0
    Δelem_l              = 0.0
    Δeffective_s         = 0.0
    Δeffective_l::TFloat = 0.0
    # Smallest distance between two ADJACENT LGL nodes anywhere in the mesh —
    # the length scale the explicit time step actually has to resolve. It is
    # NOT Δelem_s/nop: LGL points cluster towards the element edges like
    # 1/nop², so the true gap is 0.69·Δelem/nop at nop = 4 and the ratio keeps
    # growing with the order. Filled by compute_element_size_driver (mesh.jl)
    # on the grid as it stands, so it already includes any AMR refinement.
    # 0.0 means "not measured"; computeCFL falls back to Δeffective_s then.
    Δnode_s              = 0.0

    SD::AbstractSpaceDimensions

    # for AMR
    ad_lvl::Vector{TInt}                     = KernelAbstractions.zeros(backend, TInt, 0)
    num_hanging_facets::Union{TInt, Missing} = 0
    non_conforming_facets                    = Vector{Vector{TInt}}(undef,num_hanging_facets)
    non_conforming_facets_parents_ghost      = Vector{Vector{TInt}}(undef,num_hanging_facets)
    non_conforming_facets_children_ghost     = Vector{Vector{TInt}}(undef,num_hanging_facets)

    pgip_ghost = KernelAbstractions.zeros(backend, TInt, 0)
    pgip_owner = KernelAbstractions.zeros(backend, TInt, 0)
    pgip_local = KernelAbstractions.zeros(backend, TInt, 0)
    cgip_ghost = KernelAbstractions.zeros(backend, TInt, 0)
    cgip_owner = KernelAbstractions.zeros(backend, TInt, 0)
    cgip_local = KernelAbstractions.zeros(backend, TInt, 0)

    q_local_c  = KernelAbstractions.zeros(backend, TFloat, 0)


    # non_conforming_facets arrays
    cip         = KernelAbstractions.zeros(backend, TInt, 0)
    pip         = KernelAbstractions.zeros(backend, TInt, 0)
    lfid        = KernelAbstractions.zeros(backend, TInt, 0)
    half1       = KernelAbstractions.zeros(backend, TInt, 0)
    half2       = KernelAbstractions.zeros(backend, TInt, 0)
    IPc_list    = KernelAbstractions.zeros(backend, TInt, 0, 0)
    IPp_list    = KernelAbstractions.zeros(backend, TInt, 0, 0)
    IPc_list_pg = KernelAbstractions.zeros(backend, TInt, 0, 0)
    IPp_list_cg = KernelAbstractions.zeros(backend, TInt, 0, 0)
    # non_conforming_facets arrays for own child facet, ghost parent facet 
    cip_pg   = KernelAbstractions.zeros(backend, TInt, 0)
    lfid_pg  = KernelAbstractions.zeros(backend, TInt, 0)
    half1_pg = KernelAbstractions.zeros(backend, TInt, 0)
    half2_pg = KernelAbstractions.zeros(backend, TInt, 0)
    IPpg_list= KernelAbstractions.zeros(backend, TInt, 0, 0)
    # non_conforming_facets arrays for ghost child facet, own parent facet
    pip_cg   = KernelAbstractions.zeros(backend, TInt, 0)
    lfid_cg  = KernelAbstractions.zeros(backend, TInt, 0)
    half1_cg = KernelAbstractions.zeros(backend, TInt, 0)
    half2_cg = KernelAbstractions.zeros(backend, TInt, 0)
    IPcg_list= KernelAbstractions.zeros(backend, TInt, 0, 0)

    num_ncf::Union{TInt, Missing}    = 0
    num_ncf_pg::Union{TInt, Missing} = 0
    num_ncf_cg::Union{TInt, Missing} = 0

    # giga_les-only fields (added so the swapped mesh.jl can populate them):
    el2gel              = KernelAbstractions.zeros(backend, TInt, 0)
    gel2owner           = KernelAbstractions.zeros(backend, TInt, 0)
    el2sib              = KernelAbstractions.zeros(backend, TInt, 0)
    sib2owner           = KernelAbstractions.zeros(backend, TInt, 0)
    num_ncf_peri::Union{TInt, Missing}    = 0
    num_ncf_pg_peri::Union{TInt, Missing} = 0
    num_ncf_cg_peri::Union{TInt, Missing} = 0
    periodic_ncf_parent_gels::Vector{Int64} = Int64[]

    lneed_redistribute::Bool = false

    msg_suppress::Bool = false

    extra_mesh = Array{St_extra_mesh}(undef, 0, 0)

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
    # DG (DiscGal) 2:1 mortar faces — built by build_dg_faces_2D! from the
    # p4est non-conforming glue (non_conforming_facets + IPc_list/IPp_list),
    # consumed by the mortar loop in surface_rhs_el!(::NSD_2D). Entries are
    # indexed in non_conforming_facets order, so IPc_list[:, idx] /
    # IPp_list[:, idx] are the child and parent trace point ids of entry idx
    # (both ascending along the slice). Slice ids use the same lattice
    # convention as dg_face_lf* and are found by matching the IP lists
    # against connijk, never by translating the glue's facet numbering.
    # Empty on conforming meshes and under ContGal/FD. Flat for the cache.
    # ------------------------------------------------------------------
    dg_ncf_c::Vector{TInt}      = TInt[]     # child element
    dg_ncf_p::Vector{TInt}      = TInt[]     # parent element
    dg_ncf_half::Vector{TInt}   = TInt[]     # 1 = upper half of the parent trace, 2 = lower
    dg_ncf_lfc::Vector{TInt}    = TInt[]     # child's local facet id (slice convention)
    dg_ncf_lfp::Vector{TInt}    = TInt[]     # parent's local facet id (slice convention)
    dg_ncf_nx::Vector{TFloat}   = TFloat[]   # unit normal, child → parent, x component
    dg_ncf_ny::Vector{TFloat}   = TFloat[]   # unit normal, child → parent, y component
    dg_ncf_Jfc::Vector{TFloat}  = TFloat[]   # child face Jacobian = child edge length / 2
    dg_ncf_Jfp::Vector{TFloat}  = TFloat[]   # parent face Jacobian = parent edge length / 2
    # One row per mortar parent face (p, lfp): the dg_ncf_* entry indices of
    # its two children, so the parent correction is assembled once per face.
    dg_ncfp_p::Vector{TInt}     = TInt[]
    dg_ncfp_lfp::Vector{TInt}   = TInt[]
    dg_ncfp_h1::Vector{TInt}    = TInt[]     # entry index with half == 1
    dg_ncfp_h2::Vector{TInt}    = TInt[]     # entry index with half == 2

    # ------------------------------------------------------------------
    # DG (DiscGal) PHYSICAL boundary face list — the faces of the same
    # build that have no partner element (everything tagged in the gmsh
    # file that is not periodic). Under DG a boundary condition is a flux,
    # not a node value: surface_rhs_el!(::NSD_2D) pairs the interior trace
    # with a ghost state built from the case's user_bc_dirichlet! and
    # sends the pair through the same numerical_flux! as an interior face.
    # The strong (node-overwriting) CG path is switched off under DiscGal
    # in BCs.jl: clamping a node value is the CG way of imposing a boundary
    # condition, not the DG one.
    # Empty under ContGal/FD, and on a fully periodic DG mesh.
    # ------------------------------------------------------------------
    dg_bfac_e::Vector{TInt}     = TInt[]     # the one element owning the face
    dg_bfac_lf::Vector{TInt}    = TInt[]     # its local facet id (same slice convention)
    dg_bfac_nx::Vector{TFloat}  = TFloat[]   # unit normal, outward from the domain
    dg_bfac_ny::Vector{TFloat}  = TFloat[]
    dg_bfac_Jf::Vector{TFloat}  = TFloat[]   # face Jacobian = edge length / 2
    dg_bfac_tag::Vector{String} = String[]   # gmsh physical tag, passed to user_bc_dirichlet!

end
