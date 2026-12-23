#---------------------------------------------------------------------------------
# exact_geometry.jl
#
# Curve the high-order nodes of a 2D grid onto the EXACT geometry that the mesh
# generator only approximated by straight sides. The 2D grid is either flat, or
# the spherical shell (a 2D grid on a surface in 3D, mesh.lmanifold): see ON
# THE SPHERE below.
#
# WHY
# ---
# gmsh writes a linear (straight-sided) grid: a `Circle` arc in the .geo comes
# back as a polyline whose vertices happen to sit on the circle. Populating that
# element with LGL nodes puts every high-order node on the CHORD, so no matter
# how large `:nop` is, the boundary the solver sees is a polygon. The wall
# normal is then wrong by O(h) at every node and a slip wall spuriously
# generates vorticity at each polygon corner. This is the 2D analogue of what
# `project_nodes_to_shell!` already does for a spherical shell, where the
# high-order nodes are pushed back out onto the sphere.
#
# HOW  (Kopriva, J. Sci. Comput. 26(3):301-327, 2006)
# ---------------------------------------------------------------------------
# Section 3 of that paper states the standard element mapping: a LINEAR
# BLENDING TRANSFINITE map (Gordon & Hall, 1973) between the four edge curves,
# which is a polynomial in each direction when the curved sides are. That is
# what is built here, in two steps:
#
#   1. Put the N+1 nodes of a boundary EDGE onto the exact curve. The degree-N
#      Lagrange interpolant through them is the boundary representation Γ(ξ) —
#      isoparametric, the same order as the solution. Kopriva's Remark 2 is
#      explicit that this is enough and that representing the boundary to
#      HIGHER order than N does not help.
#
#   2. Fill the element interior by blending the four edge curves. Linear
#      blending of curves in P^N stays in P^N.
#
# Theorem 3 is what says this is safe: in 2D the cross-product metric terms
#
#       J a¹ = Y_η x̂ - X_η ŷ,      J a² = -Y_ξ x̂ + X_ξ ŷ                  (38)
#
# satisfy the discrete metric identities — and the scheme is therefore
# constant-state preserving — iff the mapping they are computed from is in P^N.
# `build_metric_terms!(…, NSD_2D)` differentiates the degree-N interpolant
# through `mesh.x/y`, so its mapping is in P^N however the nodes are placed,
# and curving the grid this way keeps free-stream preservation exactly. (What
# Remark 4 warns against is the other route: substituting metric terms obtained
# by analytically differentiating the true circular map. Jexpresso never does
# that, and this file must not start.)
#
# Written in terms of the DISPLACEMENT δ = (curved node) - (straight node),
# step 2 is
#
#   δ(ξ,η) = (1-η)/2 δ₁(ξ) + (1+η)/2 δ₂(ξ) + (1-ξ)/2 δ₃(η) + (1+ξ)/2 δ₄(η)
#            - [bilinear corner terms]
#
# and the corner terms VANISH whenever the element corners — the linear gmsh
# vertices — already lie on the exact curve, which is where a mesh generator
# puts them (δ = 0 there). Then
#
#   * the blend of a curved edge is identically zero on the two edges adjacent
#     to it, so a neighbouring element that does NOT touch the curved boundary
#     sees its shared edge unmoved — the grid stays exactly conforming;
#   * an element with two curved edges is handled by the plain sum above, with
#     no double counting;
#
# and only the interior nodes of a boundary element, and the interior nodes of
# the curved boundary edges themselves, ever move. Everything else is untouched.
#
# A vertex that is NOT on the curve — an h-refined grid, or a grid file that
# states the curve only to about a metre, like the 65°N wall of the North
# Atlantic grid — is snapped as well. Its corner terms are then kept, and every
# element that has it as a corner is blended, including one that touches the
# boundary only at that point, possibly on another rank: see "FULL Gordon-Hall
# blend" below for why that is still conforming, and
# _share_boundary_displacements! for the one exchange between ranks it takes.
#
# INPUT
# -----
#   :exact_geometry => Dict(<boundary tag> => <shape spec>)
#
# where <boundary tag> is the gmsh `Physical Curve` name and <shape spec> is
# either
#
#   :circle                       centre and radius are FITTED (least squares)
#                                 from the linear vertices the mesh file
#                                 already carries on that boundary, and the fit
#                                 is rejected if they do not actually lie on a
#                                 circle — the same "trust the grid, but check
#                                 it" policy as project_nodes_to_shell!;
#
#   (:circle, xc, yc, r)          centre and radius given explicitly.
#
# Example (problems/CompEuler/shock_circle/user_inputs.jl):
#
#   :exact_geometry => Dict("circle_boundary" => :circle),
#
# On a spherical-shell grid the shapes are curves ON THE SPHERE instead:
#
#   :latitude                     a parallel of latitude, FITTED from the
#                                 boundary's linear vertices and refused if
#                                 they do not lie on one parallel;
#
#   (:latitude, φ0)               the parallel φ0 (degrees north, -90 < φ0 < 90)
#                                 stated explicitly.
#
# Example (problems/ShallowWater/NorthAtlanticReducedGravity/user_inputs.jl):
#
#   :exact_geometry => Dict("north" => (:latitude, 65.0)),
#
# A flat shape on a shell grid, or a parallel on a flat one, is an error.
#
# No key, or an empty Dict, means "do nothing" — every existing case is
# unaffected.
#
# ON THE SPHERE
# -------------
# project_nodes_to_shell! has already pushed every node radially onto the
# sphere, which makes a boundary along a GREAT circle exact by itself: the chord
# between two of its vertices lies in the plane of the great circle, and so does
# every radial projection of a point on it. A meridian or the equator therefore
# needs nothing from this file. A parallel other than the equator is a SMALL
# circle, and there the radial snap puts the edge on the great-circle arc
# through its two vertices, which bows poleward of the parallel — by 454 m at
# 65°N on the North Atlantic 100 km grid — and tilts the wall by up to a degree
# at every vertex. That is the defect corrected here.
#
# The construction is the same as in the plane, on all three components:
#
#   1. Every node of a curved boundary edge slides along its own meridian onto
#      the parallel: same longitude, latitude φ0. That is the nearest point of
#      the parallel, on the sphere and in space alike.
#
#   2. The displacements are blended into the element by the same Gordon-Hall
#      formula, applied to x, y and z.
#
#   3. A blend of displacements tangent to the sphere leaves the interior nodes
#      a hair inside it, so every node the blend moved is put back on the
#      sphere radially, exactly as project_nodes_to_shell! put it there in the
#      first place, and its (lon, lat) are refreshed. Nodes the blend did not
#      move are not touched at all.
#
# build_sphere_metrics differentiates the degree-N interpolant through the
# nodes, as build_metric_terms! does in the plane, so it sees the curved grid
# with no change of its own.
#
# LIMITS
# ------
#   * 2D grids only, flat or on the spherical shell. The 3D construction blends
#     six FACE surfaces rather than four edge curves, and Theorem 5 of the same
#     paper shows the cross-product metrics do NOT satisfy the metric
#     identities there whatever the mapping is — 3D needs the conservative curl
#     form as well, so it is its own change. NSD_1D and NSD_3D are explicit
#     no-ops rather than silent ones. On the shell the only shape is the
#     parallel of latitude (great circles need none; see ON THE SPHERE), and
#     the surface must be a sphere that project_nodes_to_shell! recognised and
#     snapped the nodes onto (:lproject_to_sphere => true).
#
#   * ONE ELEMENT LAYER. Only the elements that own a curved edge are curved,
#     which is the standard construction (it is the mesh of Kopriva's Fig. 2)
#     and is what keeps the correction local and the grid conforming. The grid
#     must therefore already resolve the curvature: an element thinner, normal
#     to the wall, than the sagitta of its own boundary arc folds, and
#     _check_curved_elements stops the run rather than hand a negative Jacobian
#     to build_metric_terms!.
#
#   * REFINEMENT NEEDS THE CIRCLE STATED, not fitted. Refinement happens on the
#     straight-sided model and this routine then runs on the result, which
#     is the right order — but it means each new boundary vertex arrives at the
#     MIDPOINT OF A CHORD, a sagitta inside the circle (3.8e-3 on shock_circle at
#     :init_refine_lvl => 1). The snap handles that: vertices are moved too, and
#     the wall comes out at 3e-16 from the circle, refined or not. What CANNOT
#     survive it is the `:circle` shorthand, because a fit from vertices that are
#     half on the circle and half a sagitta inside it lands exactly between the
#     two clusters and is refused. On a refined grid write the explicit form,
#     `(:circle, xc, yc, r)`. Verified through mod_mesh_mesh_driver at
#     :init_refine_lvl => 1: 32 curved elements, wall at 3.3e-16, no fold.
#     :ladapt (adapting DURING the run) is still untested.
#---------------------------------------------------------------------------------

#---------------------------------------------------------------------------------
# Shapes.
#
# A shape only has to answer one question: given a point, where is the nearest
# point of the exact geometry? Adding :sphere / :cylinder for the 3D case is a
# matter of adding a struct and a `snap_to_shape` method.
#---------------------------------------------------------------------------------
struct ExactCircle{T<:AbstractFloat}
    xc::T
    yc::T
    r::T
end

Base.show(io::IO, c::ExactCircle) =
    print(io, "circle(centre = (", c.xc, ", ", c.yc, "), r = ", c.r, ")")

# Radial projection onto the circle. This is the 2D twin of the radial snap in
# project_nodes_to_shell!, and it is shape-generic: any geometry that can name
# its nearest point plugs in here unchanged. Theorem 3 does not care WHICH
# parametrization of the arc the N+1 nodes end up at — only that they lie on
# the curve, so that the interpolant through them is the P^N boundary.
function snap_to_shape(c::ExactCircle, x, y)
    dx = x - c.xc
    dy = y - c.yc
    d  = sqrt(dx*dx + dy*dy)
    d > 0 || return (x, y)              # node sits on the centre: nothing to do
    s = c.r/d
    return (c.xc + s*dx, c.yc + s*dy)
end


# Characteristic length of a shape, for turning an absolute distance into a
# relative one.
_shape_scale(c::ExactCircle) = c.r


#---------------------------------------------------------------------------------
# A parallel of latitude on the sphere of radius R: the small circle
# z = R sin φ0, x² + y² = (R cos φ0)². The shape of the spherical shell.
#---------------------------------------------------------------------------------
struct ExactLatitude{T<:AbstractFloat}
    lat::T                              # degrees north
    R::T                                # radius of the sphere the grid lies on
end

Base.show(io::IO, c::ExactLatitude) =
    print(io, "parallel(latitude = ", c.lat, "°, R = ", c.R, ")")

# Slide the point along its meridian onto the parallel: same longitude, latitude
# φ0, radius R. For a point on the sphere that is the nearest point of the
# parallel both along the sphere and in space, so it is the radial projection of
# the circle case carried onto the shell.
function snap_to_shape(c::ExactLatitude, x, y, z)
    ρ = sqrt(x*x + y*y)
    ρ > 0 || return (x, y, z)           # on the polar axis: no meridian to slide along
    s, co = sincosd(c.lat)
    f = c.R*co/ρ
    return (f*x, f*y, c.R*s)
end

_shape_scale(c::ExactLatitude) = c.R


#---------------------------------------------------------------------------------
# Least-squares circle through a point cloud (Kåsa / algebraic fit).
#
# Minimises Σ (x² + y² + Dx + Ey + F)², i.e. the 3x3 normal system
#
#   [ Σx²  Σxy  Σx ] [D]     [ Σ x(x²+y²) ]
#   [ Σxy  Σy²  Σy ] [E] = - [ Σ y(x²+y²) ]
#   [ Σx   Σy   n  ] [F]     [ Σ  (x²+y²) ]
#
# with xc = -D/2, yc = -E/2, r = sqrt(xc² + yc² - F). The sums are formed
# locally and Allreduced, so a partitioned grid fits the same circle on every
# rank and the snapped coordinates agree bit-for-bit across a partition
# boundary.
#
# Returns (circle, max relative radial residual) or `nothing` when the cloud is
# degenerate (fewer than 3 points, or collinear — a straight boundary, for
# which the normal system is singular).
#
#---------------------------------------------------------------------------------
function _fit_circle_mpi(xs::AbstractVector, ys::AbstractVector, comm)

    s = zeros(Float64, 7)               # n, Σx, Σy, Σx², Σxy, Σy², Σ(x²+y²)
    t = zeros(Float64, 3)               # Σx·q, Σy·q, Σq   with q = x²+y²
    for k in eachindex(xs)
        x = Float64(xs[k]); y = Float64(ys[k]); q = x*x + y*y
        s[1] += 1.0; s[2] += x;   s[3] += y
        s[4] += x*x; s[5] += x*y; s[6] += y*y; s[7] += q
        t[1] += x*q; t[2] += y*q; t[3] += q
    end
    s = MPI.Allreduce(s, MPI.SUM, comm)
    t = MPI.Allreduce(t, MPI.SUM, comm)

    n = s[1]
    n >= 3.0 || return nothing

    A = [s[4] s[5] s[2];
         s[5] s[6] s[3];
         s[2] s[3] n]
    b = -[t[1], t[2], t[3]]

    # Collinear (or nearly so) => singular A => not a circle. Scale the
    # determinant test by the cloud's own size so it is dimensionless.
    scale = max(s[4] + s[6] - (s[2]^2 + s[3]^2)/n, eps(Float64))   # n·variance
    abs(det(A)) > 1.0e-12 * n * scale^2 || return nothing

    D, E, F = A \ b
    xc = -0.5*D
    yc = -0.5*E
    disc = xc*xc + yc*yc - F
    disc > 0.0 || return nothing
    r = sqrt(disc)
    r > 0.0 || return nothing

    # Residual: how far the fitted circle actually is from the vertices it was
    # fitted to. A polygonal boundary that is not a circle shows up here.
    resid = 0.0
    for k in eachindex(xs)
        resid = max(resid, abs(sqrt((Float64(xs[k]) - xc)^2 + (Float64(ys[k]) - yc)^2) - r))
    end
    resid = MPI.Allreduce(resid, MPI.MAX, comm)

    return (ExactCircle{TFloat}(TFloat(xc), TFloat(yc), TFloat(r)), resid/r)
end


#---------------------------------------------------------------------------------
# Least-squares parallel through the vertices of a boundary on the sphere: the
# latitude φ0 minimising Σ (φ_k - φ0)², i.e. their mean latitude. As in the
# circle fit the sums are Allreduced, so every rank fits the same parallel.
#
# Returns (φ0 in degrees, largest angular residual in radians — the distance of
# the worst vertex from the parallel along its meridian, over R), or `nothing`
# when there are no vertices at all.
#---------------------------------------------------------------------------------
_latitude_deg(x, y, z) = atand(Float64(z), hypot(Float64(x), Float64(y)))

function _fit_latitude_mpi(xs::AbstractVector, ys::AbstractVector, zs::AbstractVector, comm)

    s = zeros(Float64, 2)               # n, Σφ
    for k in eachindex(zs)
        s[1] += 1.0
        s[2] += _latitude_deg(xs[k], ys[k], zs[k])
    end
    s = MPI.Allreduce(s, MPI.SUM, comm)
    s[1] >= 1.0 || return nothing
    φ0 = s[2]/s[1]

    resid = 0.0
    for k in eachindex(zs)
        resid = max(resid, abs(_latitude_deg(xs[k], ys[k], zs[k]) - φ0))
    end
    resid = MPI.Allreduce(resid, MPI.MAX, comm)

    return (φ0, deg2rad(resid))
end


#---------------------------------------------------------------------------------
# D[k,i] = ℓ_i'(ξ_k): the nodal derivative matrix of the degree-N Lagrange basis
# on the interpolation nodes, in barycentric form (Berrut & Trefethen 2004,
# §9.3). Used here to check element validity, and by build_metric_terms! to get
# the tangent along a curved boundary edge.
#---------------------------------------------------------------------------------
function lagrange_nodal_derivative_matrix(ξ::AbstractVector{T}) where {T<:AbstractFloat}
    n = length(ξ)
    w = ones(T, n)
    @inbounds for j = 1:n, k = 1:n
        k == j && continue
        w[j] /= (ξ[j] - ξ[k])
    end
    D = zeros(T, n, n)
    @inbounds for k = 1:n
        acc = zero(T)
        for i = 1:n
            i == k && continue
            D[k,i] = (w[i]/w[k])/(ξ[k] - ξ[i])
            acc += D[k,i]
        end
        D[k,k] = -acc                    # rows sum to zero: d/dξ of a constant
    end
    return D
end


#---------------------------------------------------------------------------------
# Resolve one <boundary tag> => <shape spec> entry into a concrete shape.
#---------------------------------------------------------------------------------
function _resolve_shape(tag::AbstractString, spec, xs, ys, comm, rank, suppress)

    # (:circle, xc, yc, r) — the case deck states the geometry outright.
    if spec isa Tuple && length(spec) == 4 && spec[1] === :circle
        return ExactCircle{TFloat}(TFloat(spec[2]), TFloat(spec[3]), TFloat(spec[4]))
    end

    # :circle — fit it from what the grid file itself says.
    if spec === :circle
        fit = _fit_circle_mpi(xs, ys, comm)
        if fit === nothing
            println_rank(string(" #   :exact_geometry \"", tag,
                                "\" => :circle ignored: its vertices are collinear or too few ",
                                "to define a circle.");
                         msg_rank = rank, suppress = suppress)
            return nothing
        end
        circle, rresid = fit
        if rresid > 1.0e-6
           
            println_rank(string(" #   :exact_geometry \"", tag,
                                "\" => :circle REFUSED: the boundary vertices are not on a circle ",
                                "(best fit ", circle, " leaves a relative residual of ", rresid,
                                "). Nothing was curved.\n",
                                " #   If this grid is h-refined (:linitial_refine / :ladapt), that is ",
                                "expected — refinement puts the new boundary vertices on the chords, ",
                                "so the grid no longer states the circle. Give it outright instead:\n",
                                " #       :exact_geometry => Dict(\"", tag,
                                "\" => (:circle, xc, yc, r))\n",
                                " #   which works on a refined grid: the vertices are snapped too.");
                         msg_rank = rank, suppress = suppress)
            return nothing
        end
        return circle
    end

    # A parallel of latitude is a curve on the sphere, not in the plane.
    if _is_shape(spec, :latitude)
        error(" # ERROR exact_geometry.jl: :exact_geometry[\"" * String(tag) * "\"] => " *
              string(spec) * " is a parallel of latitude, a curve on a spherical\n" *
              " #   shell, but this grid is flat. Use :circle or (:circle, xc, yc, r).")
    end

    error(" # ERROR exact_geometry.jl: :exact_geometry[\"" * String(tag) * "\"] => " *
          string(spec) * " is not a shape I know.\n" *
          " #   Use :circle (centre and radius fitted from the grid) or\n" *
          " #   (:circle, xc, yc, r) to state them explicitly.")
end

_is_shape(spec, name::Symbol) = spec === name || (spec isa Tuple && !isempty(spec) && spec[1] === name)


#---------------------------------------------------------------------------------
# The same for a spherical-shell grid, whose shapes are curves on the sphere of
# radius R. (xs, ys, zs) are the boundary's linear vertices, for the fit.
#---------------------------------------------------------------------------------
function _resolve_shell_shape(tag::AbstractString, spec, xs, ys, zs, R, comm, rank, suppress)

    # (:latitude, φ0) — the case deck states the parallel outright.
    if spec isa Tuple && length(spec) == 2 && spec[1] === :latitude
        φ0 = spec[2]
        (φ0 isa Real && isfinite(φ0) && abs(φ0) < 90) ||
            error(" # ERROR exact_geometry.jl: :exact_geometry[\"" * String(tag) * "\"] => " *
                  string(spec) * ": the latitude must be a number of degrees strictly\n" *
                  " #   between -90 and 90 (a pole is a point, not a parallel).")
        return ExactLatitude{TFloat}(TFloat(φ0), TFloat(R))
    end

    # :latitude — fit it from what the grid file itself says.
    if spec === :latitude
        fit = _fit_latitude_mpi(xs, ys, zs, comm)
        if fit === nothing
            println_rank(string(" #   :exact_geometry \"", tag,
                                "\" => :latitude ignored: no boundary edge carries that tag.");
                         msg_rank = rank, suppress = suppress)
            return nothing
        end
        φ0, resid = fit
        if resid > 1.0e-6
            println_rank(string(" #   :exact_geometry \"", tag,
                                "\" => :latitude REFUSED: the boundary vertices are not on one ",
                                "parallel (the best fit, latitude ", φ0, "°, leaves a vertex ",
                                resid*R, " m off it along its meridian). Nothing was curved.\n",
                                " #   If this grid is h-refined (:linitial_refine / :ladapt), that is ",
                                "expected — refinement puts the new boundary vertices on the chords, ",
                                "so the grid no longer states the parallel. Give it outright instead:\n",
                                " #       :exact_geometry => Dict(\"", tag, "\" => (:latitude, φ0))\n",
                                " #   which works on a refined grid: the vertices are snapped too.");
                         msg_rank = rank, suppress = suppress)
            return nothing
        end
        return ExactLatitude{TFloat}(TFloat(φ0), TFloat(R))
    end

    # The flat shapes do not exist on the sphere.
    if _is_shape(spec, :circle)
        error(" # ERROR exact_geometry.jl: :exact_geometry[\"" * String(tag) * "\"] => " *
              string(spec) * " is a circle in the flat x-y plane,\n" *
              " #   but this grid is a spherical shell. On the sphere the shape is a parallel of\n" *
              " #   latitude: :latitude (fitted from the grid) or (:latitude, φ0) in degrees.\n" *
              " #   A great circle (a meridian, the equator) needs no entry: the radial\n" *
              " #   projection onto the sphere already makes it exact.")
    end

    error(" # ERROR exact_geometry.jl: :exact_geometry[\"" * String(tag) * "\"] => " *
          string(spec) * " is not a shape I know on a spherical shell.\n" *
          " #   Use :latitude (fitted from the grid) or (:latitude, φ0) in degrees.")
end


#---------------------------------------------------------------------------------
# A shell grid can only be curved once its nodes are ON the sphere: the shapes
# live there and the blend is put back there.
#---------------------------------------------------------------------------------
function _check_shell_ready(mesh::St_mesh, inputs::Dict{Symbol,Any})
    get(inputs, :lproject_to_sphere, true) == true ||
        error(" # ERROR exact_geometry.jl: :exact_geometry on a spherical-shell grid needs the\n" *
              " #   nodes ON the sphere, but :lproject_to_sphere => false leaves the high-order\n" *
              " #   nodes on the element chords. Set :lproject_to_sphere => true.")
    (mesh.radius > 0 && length(mesh.lat) == mesh.npoin) ||
        error(" # ERROR exact_geometry.jl: :exact_geometry on a 2D grid in 3D is defined for a\n" *
              " #   spherical shell only, and project_nodes_to_shell! found that this surface\n" *
              " #   is not a sphere.")
    return nothing
end


#---------------------------------------------------------------------------------
# snap_nodes_to_exact_geometry!(mesh, lgl, inputs, SD)
#
# The entry point, called from mod_mesh_read_gmsh! once the high-order nodes,
# `connijk`, and the boundary-edge tables all exist. Rewrites `mesh.x/y` in
# place, and on the spherical shell `mesh.z` and (`mesh.lon`, `mesh.lat`) too;
# `mesh.coords` is filled from x/y/z at the end of mod_mesh_mesh_driver,
# so the curved coordinates propagate everywhere (metrics, BCs, VTK) on their
# own.
#
# 1D and 3D are no-ops for now: the 3D construction blends six FACE surfaces
# rather than four edge curves, and Kopriva's Theorem 5 shows the cross-product
# metrics do NOT satisfy the metric identities there, so it needs the curl form
# as well and is deliberately left for its own change.
#---------------------------------------------------------------------------------
snap_nodes_to_exact_geometry!(mesh::St_mesh, lgl, inputs::Dict{Symbol,Any}, ::NSD_1D) = nothing
snap_nodes_to_exact_geometry!(mesh::St_mesh, lgl, inputs::Dict{Symbol,Any}, ::NSD_3D) = nothing

function snap_nodes_to_exact_geometry!(mesh::St_mesh, lgl, inputs::Dict{Symbol,Any}, ::NSD_2D, model=nothing)

    spec = get(inputs, :exact_geometry, nothing)
    (spec === nothing || isempty(spec)) && return nothing

    comm = get_mpi_comm()
    rank = MPI.Comm_rank(comm)

    ngl = mesh.ngl
    if ngl < 3
        # nop = 1: the grid has no nodes other than the gmsh vertices, which
        # already lie on the geometry. Nothing to curve.
        println_rank(" #   :exact_geometry ignored at :nop => 1 (no high-order nodes to move).";
                     msg_rank = rank, suppress = mesh.msg_suppress)
        return nothing
    end

    # A 2D grid is flat, or the spherical shell: a 2D grid on a surface in 3D,
    # whose nodes project_nodes_to_shell! has already put on the sphere. Only
    # the shapes differ between the two; the snap and the blend below are the
    # same, on (x, y) or on (x, y, z).
    shell = mesh.lmanifold
    shell && _check_shell_ready(mesh, inputs)

    println_rank(" # SNAP HIGH-ORDER NODES ONTO EXACT GEOMETRY ....................";
                 msg_rank = rank, suppress = mesh.msg_suppress)

    #-----------------------------------------------------------------------------
    δx = zeros(TFloat, mesh.npoin)
    δy = zeros(TFloat, mesh.npoin)
    δz = zeros(TFloat, mesh.npoin)              # stays zero on a flat grid
    on_curved = falses(mesh.npoin)              # on a curved boundary edge
    moved     = falses(mesh.npoin)              # ... and given a displacement

    # Sorted by tag, so every rank walks them in the same order: the circle fit
    # below is an MPI collective and must be entered in lockstep. Keys may be
    # written as strings or symbols in the deck; both name the same gmsh group.
    ncurved_tags = 0
    entries = sort!([(String(k), v) for (k, v) in spec]; by = first)
    for (tagstr, shape_spec) in entries

        edges = findall(t -> t !== nothing && String(t) == tagstr, mesh.bdy_edge_type)

        # Vertices of this boundary, for the fit. Only the LINEAR ones: they are
        # the geometry the mesh file asserts; the high-order ones are the chord
        # interpolant we are about to correct.
        xs = TFloat[]; ys = TFloat[]; zs = TFloat[]
        for iedge in edges
            for igl in (1, ngl)
                ip = mesh.poin_in_bdy_edge[iedge, igl]
                push!(xs, mesh.x[ip]); push!(ys, mesh.y[ip])
                shell && push!(zs, mesh.z[ip])
            end
        end

        shape = shell ?
            _resolve_shell_shape(tagstr, shape_spec, xs, ys, zs, mesh.radius, comm, rank, mesh.msg_suppress) :
            _resolve_shape(tagstr, shape_spec, xs, ys, comm, rank, mesh.msg_suppress)
        shape === nothing && continue

        # A tag that exists in no .msh anywhere is a typo in the deck, not a
        # partitioning artifact — check it globally before reporting.
        nedges_glob = MPI.Allreduce(length(edges), MPI.SUM, comm)
        if nedges_glob == 0
            println_rank(string(" #   :exact_geometry \"", tagstr,
                                "\" ignored: no boundary edge carries that tag.");
                         msg_rank = rank, suppress = mesh.msg_suppress)
            continue
        end
        ncurved_tags += 1

        
        vtol = (shell ? 8eps(TFloat) : 1.0e-10)*_shape_scale(shape)

        dmax = 0.0
        dvert = 0.0
        for iedge in edges
            for igl = 1:ngl
                ip = mesh.poin_in_bdy_edge[iedge, igl]
                on_curved[ip] = true
                if shell
                    xs_new, ys_new, zs_new = snap_to_shape(shape, mesh.x[ip], mesh.y[ip], mesh.z[ip])
                    dzi = zs_new - mesh.z[ip]
                else
                    xs_new, ys_new = snap_to_shape(shape, mesh.x[ip], mesh.y[ip])
                    dzi = zero(TFloat)
                end
                dxi = xs_new - mesh.x[ip]
                dyi = ys_new - mesh.y[ip]
                d   = shell ? sqrt(dxi*dxi + dyi*dyi + dzi*dzi) : hypot(dxi, dyi)
                if igl == 1 || igl == ngl
                    d <= vtol && continue                  # already there
                    dvert = max(dvert, d)
                end
                δx[ip] = dxi; δy[ip] = dyi; δz[ip] = dzi
                moved[ip] = true
                dmax = max(dmax, d)
            end
        end

        println_rank(string(" #   \"", tagstr, "\" -> ", shape,
                            " ; ", nedges_glob, " edges ; largest node correction = ",
                            MPI.Allreduce(dmax, MPI.MAX, comm),
                            " (of which at a linear vertex: ",
                            MPI.Allreduce(dvert, MPI.MAX, comm), ")");
                     msg_rank = rank, suppress = mesh.msg_suppress)
    end

    ncurved_tags == 0 && return nothing

    # A moved vertex must move on every rank that holds it (see below).
    _share_boundary_displacements!(δx, δy, δz, on_curved, moved, mesh, comm)

    #-----------------------------------------------------------------------------
    # Linear blending weights. `lgl.ξ` runs from -1 to +1, so for a curved edge
    # sitting at index 1 of a direction the weight is 1 there and decays
    # linearly to 0 at index ngl, and vice versa. Written as a ratio of the end
    # values rather than (1∓ξ)/2 so it stays exact whatever the endpoint
    # convention of the interpolation nodes is.
    #-----------------------------------------------------------------------------
    ξ    = TFloat.(collect(lgl.ξ[1:ngl]))
    span = ξ[ngl] - ξ[1]
    wlo  = TFloat[(ξ[ngl] - ξ[k])/span for k = 1:ngl]      # 1 at index 1, 0 at ngl
    whi  = TFloat[(ξ[k] - ξ[1])/span   for k = 1:ngl]      # 0 at index 1, 1 at ngl

    #-----------------------------------------------------------------------------
    # FULL Gordon-Hall blend, corner terms included:
    #
    #   δ(ξ,η) = wlo(η)Γ₁(ξ) + whi(η)Γ₂(ξ) + wlo(ξ)Γ₃(η) + whi(ξ)Γ₄(η)
    #            - [ wlo(ξ)wlo(η)δ₁₁ + whi(ξ)wlo(η)δ₂₁
    #              + wlo(ξ)whi(η)δ₁₂ + whi(ξ)whi(η)δ₂₂ ]
    #
    # where Γ is the displacement along an element edge and δ.. the four corner
    # displacements. WHY THIS IS CONFORMING once the vertices move:
    #
    #   * a corner is one global node, so both elements sharing it use the same
    #     δ.. ;
    #   * on a CURVED boundary edge, Γ is the snap displacement — and a boundary
    #     edge belongs to exactly one element, so there is nobody to disagree
    #     with;
    #   * on ANY OTHER edge, Γ is defined below as the linear interpolation of
    #     that edge's own two corner displacements. It depends on nothing but
    #     those two global values, so the two elements sharing the edge compute
    #     it identically;
    #   * and the formula reproduces Γ exactly on each edge and δ.. exactly at
    #     each corner (the corner bracket cancels the edge terms there), so the
    #     three bullets above are the whole story: writing it at every one of
    #     the ngl² nodes is single-valued, from whichever element you look.
    #
    # A direction line is a curved boundary edge exactly when all ngl of its
    # nodes are flagged. That cannot be a false positive: for ngl >= 3 the
    # interior nodes of an edge belong to that edge alone, so they carry the
    # flag only if that very edge was snapped.
    #-----------------------------------------------------------------------------
    #
    # The blend acts on each coordinate separately: (x, y) on a flat grid,
    # (x, y, z) on the shell.
    δ = shell ? (δx, δy, δz) : (δx, δy)       # the BOUNDARY data, from above
    δ_gh, mismatch, nelem_curved, dmax_int =
        _gordon_hall_blend(δ, on_curved, mesh.connijk, wlo, whi, ngl, Int(mesh.nelem))

    if shell && model !== nothing && haskey(inputs, :_sphere_root_blend)
        _sphere_root_blend!(δ_gh, on_curved, mesh, model, ξ, inputs, comm)
    end

    # The argument above makes the blend single-valued on each rank, and the
    # displacement exchange extends it across ranks: a node held by several
    # ranks is blended by elements on each of them, from the same corner and
    # edge data. Measured, not trusted, like the guard inside the blend.
    mismatch = max(mismatch, _cross_rank_mismatch(δ_gh, mesh, comm))

    # Round-off is the only disagreement allowed; anything larger is a torn grid.
    mismatch_g = MPI.Allreduce(mismatch, MPI.MAX, comm)
    scale_g    = MPI.Allreduce(maximum(ip -> sqrt(sum(d -> d[ip]^2, δ_gh)), 1:mesh.npoin; init = 0.0),
                               MPI.MAX, comm)
    if mismatch_g > max(1.0e-10*scale_g, 1.0e-13)
        error(" # ERROR exact_geometry.jl: the curved grid is NOT conforming — two elements\n" *
              " #   disagree by " * string(mismatch_g) * " about where a node they share must go\n" *
              " #   (largest displacement in the blend: " * string(scale_g) * ").\n" *
              " #   This is a bug in the Gordon-Hall blend, not in the case: please report it.")
    end

    #-----------------------------------------------------------------------------
    # Commit. One pass over everything: nodes no element blended carry δ = 0 and
    # so are bit-for-bit unchanged.
    #-----------------------------------------------------------------------------
    @inbounds for ip = 1:mesh.npoin
        mesh.x[ip] += δ_gh[1][ip]
        mesh.y[ip] += δ_gh[2][ip]
    end

    # On the shell the blended nodes go back onto the sphere. The boundary nodes
    # are on it already (on the parallel, to round-off); an interior node of a
    # boundary element was moved by a blend of displacements tangent to the
    # sphere at different points, which leaves it O(δ²/R) inside. Radially, as
    # project_nodes_to_shell! did, and with (lon, lat) refreshed the same way.
    # Only the nodes the blend moved: every other node keeps its bits.
    if shell
        R = mesh.radius
        @inbounds for ip = 1:mesh.npoin
            dx = δ_gh[1][ip]; dy = δ_gh[2][ip]; dz = δ_gh[3][ip]
            (dx == 0 && dy == 0 && dz == 0) && continue
            mesh.z[ip] += dz
            r = sqrt(mesh.x[ip]^2 + mesh.y[ip]^2 + mesh.z[ip]^2)
            s = R/r
            mesh.x[ip] *= s; mesh.y[ip] *= s; mesh.z[ip] *= s
            mesh.lon[ip] = atan(mesh.y[ip], mesh.x[ip])
            mesh.lat[ip] = asin(clamp(mesh.z[ip]/R, -1.0, 1.0))
        end
    end

    println_rank(string(" #   ", MPI.Allreduce(nelem_curved, MPI.SUM, comm),
                        " elements curved ; largest interior node correction = ",
                        MPI.Allreduce(dmax_int, MPI.MAX, comm));
                 msg_rank = rank, suppress = mesh.msg_suppress)

    #-----------------------------------------------------------------------------
    # Validity. Curving a boundary on a grid that is too coarse for it — the
    # element radially thinner than the sagitta of its own boundary arc — folds
    # the element and produces a negative Jacobian. Catch it here, where the
    # message can name the geometry, rather than letting it surface as a NaN
    # thousands of time steps later.
    #-----------------------------------------------------------------------------
    _check_curved_elements(mesh, ξ, on_curved, comm, rank)

    # The outer boundary may itself have been curved, so the bounding box that
    # mod_mesh_read_gmsh! computed from the straight-sided grid can be stale.
    mesh.xmax = MPI.Allreduce(maximum(mesh.x), MPI.MAX, comm)
    mesh.xmin = MPI.Allreduce(minimum(mesh.x), MPI.MIN, comm)
    mesh.ymax = MPI.Allreduce(maximum(mesh.y), MPI.MAX, comm)
    mesh.ymin = MPI.Allreduce(minimum(mesh.y), MPI.MIN, comm)

    return nothing
end


#---------------------------------------------------------------------------------
# The Gordon-Hall blend described above, on each of the NC components of the
# boundary displacement δ (NC = 2 on a flat grid, 3 on the shell). A function
# of its own so that it compiles for the concrete tuple and connectivity types.
#
# Returns the blended field δ_gh (a fresh array per component; δ stays the
# boundary data), the worst disagreement between two elements of this rank over
# a node they share, the number of elements blended, and the largest
# displacement of an element-interior node.
#---------------------------------------------------------------------------------
function _gordon_hall_blend(δ::NTuple{NC,AbstractVector{TF}}, on_curved, connijk,
                            wlo, whi, ngl::Int, nelem::Int) where {NC,TF}

    npoin   = length(δ[1])
    δ_gh    = ntuple(_ -> zeros(TF, npoin), Val(NC))   # the blended field, built fresh
    written = falses(npoin)                    # conformity guard, see below
    Γ       = Array{TF}(undef, NC, 4, ngl)     # per-element edge displacements,
                                               # order: j=1, j=ngl, i=1, i=ngl
    dcor    = Array{TF}(undef, NC, 4)          # corner displacements: 11, 21, 12, 22
    mismatch = 0.0                             # worst disagreement between two
                                               # elements over a shared node
    nelem_curved = 0
    dmax_int     = 0.0
    @inbounds for iel = 1:nelem

        jlo = true; jhi = true; ilo = true; ihi = true
        for k = 1:ngl
            jlo &= on_curved[connijk[iel, k, 1]]
            jhi &= on_curved[connijk[iel, k, ngl]]
            ilo &= on_curved[connijk[iel, 1, k]]
            ihi &= on_curved[connijk[iel, ngl, k]]
        end

        # The four corners, and their displacements.
        c11 = connijk[iel, 1, 1];     c21 = connijk[iel, ngl, 1]
        c12 = connijk[iel, 1, ngl];   c22 = connijk[iel, ngl, ngl]
        anycorner = false
        for c = 1:NC
            dcor[c,1] = δ[c][c11]; dcor[c,2] = δ[c][c21]
            dcor[c,3] = δ[c][c12]; dcor[c,4] = δ[c][c22]
            anycorner |= (dcor[c,1] != 0) | (dcor[c,2] != 0) | (dcor[c,3] != 0) | (dcor[c,4] != 0)
        end

        # Nothing to do unless this element owns a curved edge or has a moved
        # corner. (A moved corner reaches elements that touch the boundary only
        # at a point — they have to be blended too, or their edge into that
        # corner would tear away from it.)
        (jlo || jhi || ilo || ihi || anycorner) || continue
        nelem_curved += 1

        # Edge displacements Γ. Curved boundary edge -> the snapped δ; any other
        # edge -> linear in its own two corner δ, which is what both of its
        # elements compute.
        for c = 1:NC
            δc  = δ[c]
            d11 = dcor[c,1]; d21 = dcor[c,2]; d12 = dcor[c,3]; d22 = dcor[c,4]
            for k = 1:ngl
                Γ[c,1,k] = jlo ? δc[connijk[iel, k, 1]]   : wlo[k]*d11 + whi[k]*d21
                Γ[c,2,k] = jhi ? δc[connijk[iel, k, ngl]] : wlo[k]*d12 + whi[k]*d22
                Γ[c,3,k] = ilo ? δc[connijk[iel, 1, k]]   : wlo[k]*d11 + whi[k]*d12
                Γ[c,4,k] = ihi ? δc[connijk[iel, ngl, k]] : wlo[k]*d21 + whi[k]*d22
            end
        end

        for j = 1:ngl, i = 1:ngl
            ip = connijk[iel, i, j]
            mis2 = 0.0; nrm2 = 0.0
            for c = 1:NC
                d11 = dcor[c,1]; d21 = dcor[c,2]; d12 = dcor[c,3]; d22 = dcor[c,4]
                v = wlo[j]*Γ[c,1,i] + whi[j]*Γ[c,2,i] + wlo[i]*Γ[c,3,j] + whi[i]*Γ[c,4,j] -
                    (wlo[i]*wlo[j]*d11 + whi[i]*wlo[j]*d21 +
                     wlo[i]*whi[j]*d12 + whi[i]*whi[j]*d22)
                written[ip] && (mis2 += (v - δ_gh[c][ip])^2)
                δ_gh[c][ip] = v
                nrm2 += v*v
            end
            # CONFORMITY GUARD. A node on a shared edge is blended by both of
            # its elements, and the argument above says they must agree. If they
            # ever do not, the grid tears at that edge and every symptom of it
            # appears far downstream (a DSS summing values at two different
            # points), so measure the disagreement here rather than trust the
            # argument. Costs one comparison per element-node at grid-build time.
            written[ip] && (mismatch = max(mismatch, sqrt(mis2)))
            written[ip] = true
            (1 < i < ngl && 1 < j < ngl) && (dmax_int = max(dmax_int, sqrt(nrm2)))
        end
    end

    return δ_gh, mismatch, nelem_curved, dmax_int
end


#---------------------------------------------------------------------------------
# Give every rank the boundary displacement of every node it holds.
#
# The interior nodes of a curved boundary edge belong to that edge alone, and a
# boundary edge to one element, so they live on one rank. A VERTEX does not: on
# an unstructured grid a boundary vertex can also be the corner of an element,
# on another rank, that touches the boundary only at that point. When the snap
# moves the vertex — it does whenever the vertex is not on the exact shape to
# round-off: on an h-refined grid, or a grid that states the shape only to
# metres — that rank has to move its copy, and blend its element, too, but it
# has no curved edge there to learn it from. So the displacements are
# assembled: each rank that computed one contributes it with a count of one,
# assemble_mpi! totals them on the owner and sends the totals back, and every
# copy gets total/count. The ranks that computed it computed the same value
# (same coordinates, same shape), so that is the value; the point is that now
# every rank holding the node has it, and the very same bits of it.
#
# assemble_mpi! also combines the periodic images a rank holds (repeated global
# ids), which are different points and must not share a displacement: on such a
# grid nothing is exchanged, as before this exchange existed. The test is
# collective, so every rank takes the same branch.
#---------------------------------------------------------------------------------
function _share_boundary_displacements!(δx, δy, δz, on_curved, moved, mesh, comm)

    _exchange_ok(mesh, comm) || return nothing

    npoin = length(δx)
    S = zeros(Float64, npoin, 4)
    @inbounds for ip = 1:npoin
        moved[ip] || continue
        S[ip,1] = δx[ip]; S[ip,2] = δy[ip]; S[ip,3] = δz[ip]; S[ip,4] = 1.0
    end
    assemble_mpi!(S, setup_assembler(mesh.SD, S, mesh.ip2gip, mesh.gip2owner))
    @inbounds for ip = 1:npoin
        n = S[ip,4]
        n > 0 || continue
        δx[ip] = S[ip,1]/n; δy[ip] = S[ip,2]/n; δz[ip] = S[ip,3]/n
        moved[ip] = true; on_curved[ip] = true
    end
    return nothing
end

# More than one rank, and no rank holding the same global node twice.
function _exchange_ok(mesh, comm)
    MPI.Comm_size(comm) > 1 || return false
    gids = view(mesh.ip2gip, 1:Int(mesh.npoin))
    repeats = length(Set(gids)) < length(gids)
    return MPI.Allreduce(repeats ? 1 : 0, MPI.MAX, comm) == 0
end

# The largest disagreement, over every node held by more than one rank, between
# the blended displacements the ranks hold for it: assembled once with max and
# once with min, which leaves every copy holding the extremes over all copies.
function _cross_rank_mismatch(δ_gh, mesh, comm)

    _exchange_ok(mesh, comm) || return 0.0

    npoin = length(δ_gh[1]); nc = length(δ_gh)
    hi = zeros(Float64, npoin, nc)
    for c = 1:nc
        hi[:, c] .= δ_gh[c]
    end
    lo    = copy(hi)
    cache = setup_assembler(mesh.SD, hi, mesh.ip2gip, mesh.gip2owner)
    assemble_mpi!(hi, cache; operator = max)
    assemble_mpi!(lo, cache; operator = min)
    worst = 0.0
    @inbounds for ip = 1:npoin
        s = 0.0
        for c = 1:nc
            s += (hi[ip,c] - lo[ip,c])^2
        end
        worst = max(worst, sqrt(s))
    end
    return worst
end


#---------------------------------------------------------------------------------
# Jacobian sign check on the elements that were touched, using the same
# cross-product form (Kopriva eq. 38) that build_metric_terms! will use:
#
#   J = X_ξ Y_η - Y_ξ X_η ,  differentiated at the nodes.
#
# On the spherical shell the same thing is the signed area element of the
# surface, J = x̂·(x_ξ × x_η) with x̂ the outward radial unit vector at the node
# — v̂·(a_ξ × a_η) of build_sphere_metrics with v̂ = x̂.
#
# Only the sign matters here, and it must agree with the sign the grid already
# had — an element that flipped is a folded element.
#---------------------------------------------------------------------------------
function _check_curved_elements(mesh::St_mesh, ξ::AbstractVector, on_curved, comm, rank)

    ngl   = mesh.ngl
    D     = lagrange_nodal_derivative_matrix(ξ)
    shell = mesh.lmanifold

    nbad  = 0
    ratio = Inf                          # min |J| / max |J| over curved elements
    for iel = 1:mesh.nelem
        touched = false
        for k = 1:ngl
            touched |= on_curved[mesh.connijk[iel, k, 1]]   | on_curved[mesh.connijk[iel, k, ngl]] |
                       on_curved[mesh.connijk[iel, 1, k]]   | on_curved[mesh.connijk[iel, ngl, k]]
        end
        touched || continue

        Jmin = Inf; Jmax = 0.0; sgn = 0
        for j = 1:ngl, i = 1:ngl
            xξ = 0.0; yξ = 0.0; xη = 0.0; yη = 0.0; zξ = 0.0; zη = 0.0
            for k = 1:ngl
                p = mesh.connijk[iel, k, j]
                xξ += D[i,k]*mesh.x[p]; yξ += D[i,k]*mesh.y[p]
                q = mesh.connijk[iel, i, k]
                xη += D[j,k]*mesh.x[q]; yη += D[j,k]*mesh.y[q]
                if shell
                    zξ += D[i,k]*mesh.z[p]; zη += D[j,k]*mesh.z[q]
                end
            end
            if shell
                ip = mesh.connijk[iel, i, j]
                X = mesh.x[ip]; Y = mesh.y[ip]; Z = mesh.z[ip]
                J = (X*(yξ*zη - zξ*yη) + Y*(zξ*xη - xξ*zη) + Z*(xξ*yη - yξ*xη))/
                    sqrt(X*X + Y*Y + Z*Z)
            else
                J = xξ*yη - yξ*xη
            end
            s = J > 0 ? 1 : (J < 0 ? -1 : 0)
            sgn == 0 && (sgn = s)
            if s != sgn                                      # J changed sign inside: folded
                nbad += 1
                break
            end
            Jmin = min(Jmin, abs(J)); Jmax = max(Jmax, abs(J))
        end
        Jmax > 0 && (ratio = min(ratio, Jmin/Jmax))
    end

    nbad = MPI.Allreduce(nbad, MPI.SUM, comm)
    if nbad > 0
        error(" # ERROR exact_geometry.jl: curving the boundary folded " * string(nbad) *
              " element(s): the Jacobian changes sign inside them.\n" *
              " #   The grid is too coarse normal to the curved boundary for its own\n" *
              " #   curvature. Refine the boundary layer, or drop the :exact_geometry entry.")
    end
    println_rank(string(" #   curved-element Jacobian check passed ; min|J|/max|J| within an element = ",
                        MPI.Allreduce(ratio, MPI.MIN, comm));
                 msg_rank = rank, suppress = mesh.msg_suppress)

    return nothing
end

# A shared root edge can be evaluated in opposite directions. Use one copy
# before evaluating the wind, the wall normal or the tangent projection.
function _sync_shell_nodes!(mesh, comm)
    MPI.Comm_size(comm) == 1 && return
    length(mesh.lat) == mesh.npoin || return
    rank = MPI.Comm_rank(comm)
    xyz = zeros(TFloat, mesh.npoin, 3)
    for ip in 1:mesh.npoin
        mesh.gip2owner[ip] == rank || continue
        xyz[ip,1] = mesh.x[ip]
        xyz[ip,2] = mesh.y[ip]
        xyz[ip,3] = mesh.z[ip]
    end
    assemble_mpi!(xyz, setup_assembler(mesh.SD, xyz, mesh.ip2gip, mesh.gip2owner))
    for ip in 1:mesh.npoin
        mesh.x[ip], mesh.y[ip], mesh.z[ip] = xyz[ip,1], xyz[ip,2], xyz[ip,3]
        mesh.lon[ip] = atan(xyz[ip,2], xyz[ip,1])
        mesh.lat[ip] = asin(clamp(xyz[ip,3]/mesh.radius, -1.0, 1.0))
    end
    return
end
