#----------------------------------------------------------------------------------------------
# immersed_boundary.jl
#
# Immersed boundaries for continuous-Galerkin spectral elements (2D, CPU, CompEuler layout:
# momentum in equations 2:3).
#
# The body is NOT in the mesh. The grid covers fluid and solid alike (typically a Cartesian
# gmsh grid) and the body is described by a signed distance φ(x, y), positive in the fluid,
# with the outward unit normal n = ∇φ. Everything is nodal: φ and n are evaluated at the LGL
# nodes, which makes every MPI copy and every element copy of a node agree by construction,
# exactly like the Dirichlet constraints of bc_constraints.jl that this file is modelled on.
#
# The wall treatment acts at the same two places of _build_rhs! as a strong boundary:
#
#   ibm_apply_state!   on uaux/u, right after the Dirichlet values     (rhs.jl)
#   ibm_apply_rhs!     on the assembled RHS, right after apply_bc_constraints_rhs!, i.e.
#                      after DSS_global_RHS! and before the division by the mass
#
# METHOD "penalization" (the only one so far; the ghost-node method comes next)
# ---------------------------------------------------------------------------------
# Brinkman-type volume penalization of the momentum, in a slip-wall form:
#
#     ∂ₜ m = R(q) − (χₙ/η) (m·n) n − (χₜ/η) (m − (m·n) n)
#
#   χₙ(φ)  normal mask:      1 inside the body (φ ≤ 0), 0 in the fluid
#   χₜ(φ)  tangential mask:  1 deeper than :ibm_solid_depth below the surface, 0 above it
#
# so the band 0 ≥ φ > −depth only loses its wall-NORMAL momentum (the flow may slip along
# the wall, as the Euler equations require), and the interior of the body is brought to
# rest. Mass and energy are not penalized: with m·n = 0 nothing is advected through the
# surface, and they only change inside the body through whatever tangential flow and
# artificial diffusion there is.
#
# With a diagonal mass matrix the penalization is a pointwise linear ODE per node, so it is
# integrated exactly instead of being added to the explicit RHS, where η ≪ Δt would be
# unusably stiff. For a frozen tendency R over one Δt,
#
#     mₙ(Δt) = d·mₙ(0) + g·Δt·Rₙ,      a = χ Δt/η,   d = e^{−a},   g = (1 − d)/a
#
# which is what the two hooks apply: the state component is scaled by d and the tendency
# component by g. For a → ∞ (η → 0, the default) d = g = 0: the momentum component and its
# tendency are projected out, which is the direct-forcing limit and, on the normal
# component, exactly the no-penetration projector of bc_constraints.jl. With η = 0 and a
# smoothed mask (:ibm_eps > 0) the factors are d = g = 1 − χ.
#
# The factors are applied at every RHS evaluation, i.e. at every RK stage, not once per
# step, so for finite η the effective time constant is shorter than η by roughly the number
# of stages. It is a model parameter either way; in the η → 0 limit it does not matter.
#
# Inputs (user_inputs.jl)
# ---------------------------------------------------------------------------------
#   :libm              => true
#   :ibm_method        => "penalization"
#   :ibm_geometry      => (:circle, xc, yc, R)            body = the disc
#                         (:halfplane, x0, y0, nx, ny)    body = the side n points away from
#                         a function (x, y) -> (φ, nx, ny)
#                         or a vector/tuple of the above (union of bodies)
#   :ibm_eta           => 0.0     penalization time [s]; 0 = projection
#   :ibm_eps           => 0.0     mask smoothing width [m], on the solid side only; 0 = sharp
#   :ibm_solid_depth   => -1.0    depth [m] below which the whole momentum is damped;
#                                 < 0 = two node spacings (2 h/nop of the largest element),
#                                 Inf = never (normal damping only, everywhere in the body)
#
# Output: "ibm_phi" and "ibm_node_type" (0 fluid, 1 slip band, 2 solid) in the VTK files.
#----------------------------------------------------------------------------------------------

const IBM_FLUID = Int8(0)
const IBM_BAND  = Int8(1)
const IBM_SOLID = Int8(2)

struct St_ibm{TF<:AbstractFloat}
    method :: String
    φ      :: Vector{TF}      # (npoin) signed distance, > 0 in the fluid
    nx     :: Vector{TF}      # (npoin) outward unit normal ∇φ (0 where it is undefined)
    ny     :: Vector{TF}
    ntype  :: Vector{Int8}    # (npoin) IBM_FLUID | IBM_BAND | IBM_SOLID
    ip     :: Vector{Int}     # forced nodes (ntype != IBM_FLUID, or a non-trivial factor)
    dn     :: Vector{TF}      # per forced node: factor on the normal momentum
    gn     :: Vector{TF}      #                  factor on the normal tendency
    dt     :: Vector{TF}      #                  factor on the tangential momentum
    gt     :: Vector{TF}      #                  factor on the tangential tendency
    depth  :: TF              # the solid depth actually used
end

# The structure of the last build, for the output routines (write_output.jl), which are not
# handed params. Rebuilt with params, so it follows the mesh through AMR.
const _IBM_OUT = Ref{Any}(nothing)

#----------------------------------------------------------------------------------------------
# Geometry: signed distance and outward normal
#----------------------------------------------------------------------------------------------
ibm_signed_distance(f::Function, x, y) = f(x, y)

function ibm_signed_distance(spec::Tuple{Symbol,Vararg{Any}}, x, y)
    shape = spec[1]
    if shape === :circle
        length(spec) == 4 || error(" :ibm_geometry (:circle, xc, yc, R) takes 3 numbers.")
        xc = Float64(spec[2]); yc = Float64(spec[3]); R = Float64(spec[4])
        dx = x - xc; dy = y - yc
        r  = sqrt(dx*dx + dy*dy)
        # the normal is undefined at the centre; (0,0) marks it (see ibm_classify)
        return r > 1.0e-14*max(R, 1.0) ? (r - R, dx/r, dy/r) : (-R, 0.0, 0.0)
    elseif shape === :halfplane
        length(spec) == 5 || error(" :ibm_geometry (:halfplane, x0, y0, nx, ny) takes 4 numbers.")
        x0 = Float64(spec[2]); y0 = Float64(spec[3])
        nx = Float64(spec[4]); ny = Float64(spec[5])
        nn = sqrt(nx*nx + ny*ny)
        nn > 0 || error(" :ibm_geometry (:halfplane, ...): the normal must not be zero.")
        nx /= nn; ny /= nn
        return ((x - x0)*nx + (y - y0)*ny, nx, ny)
    end
    error(" :ibm_geometry: unknown shape :$(shape). Known: :circle, :halfplane, or a function (x, y) -> (φ, nx, ny).")
end

# union of bodies: the nearest surface wins
function ibm_signed_distance(specs::Union{AbstractVector,Tuple}, x, y)
    isempty(specs) && error(" :ibm_geometry is empty.")
    φ, nx, ny = ibm_signed_distance(specs[1], x, y)
    for i = 2:length(specs)
        φi, nxi, nyi = ibm_signed_distance(specs[i], x, y)
        if φi < φ
            φ, nx, ny = φi, nxi, nyi
        end
    end
    return (φ, nx, ny)
end

#----------------------------------------------------------------------------------------------
# Mask and exact-integration factors
#----------------------------------------------------------------------------------------------
# 1 in the body, 0 in the fluid; C¹ ramp of width ε on the SOLID side (the fluid is never
# touched by the smoothing). Sharp for ε ≤ 0, where the surface node φ = 0 is in the body.
@inline function ibm_mask(φ, ε)
    φ > 0  && return 0.0
    ε <= 0 && return 1.0
    s = min(-φ/ε, 1.0)
    return s*s*(3.0 - 2.0*s)
end

# (d, g): factors on a penalized momentum component and on its tendency over one Δt
@inline function ibm_factors(χ, Δt, η)
    χ <= 0 && return (1.0, 1.0)
    η <= 0 && return (1.0 - χ, 1.0 - χ)
    a = χ*Δt/η
    d = exp(-a)
    g = a < 1.0e-8 ? 1.0 - 0.5*a : (1.0 - d)/a
    return (d, g)
end

#----------------------------------------------------------------------------------------------
# Largest node spacing scale h/nop over the elements (straight edge between the corners)
#----------------------------------------------------------------------------------------------
function ibm_node_spacing(coords, connijk, nelem::Int, ngl::Int)
    h = 0.0
    @inbounds for e = 1:nelem
        i1 = connijk[e, 1, 1, 1]; i2 = connijk[e, ngl, 1, 1]; i3 = connijk[e, 1, ngl, 1]
        hx = sqrt((coords[1, i2] - coords[1, i1])^2 + (coords[2, i2] - coords[2, i1])^2)
        hy = sqrt((coords[1, i3] - coords[1, i1])^2 + (coords[2, i3] - coords[2, i1])^2)
        h  = max(h, hx, hy)
    end
    return h/max(ngl - 1, 1)
end

#----------------------------------------------------------------------------------------------
# Classification of the nodes and the per-node factors. No package state: testable alone
# (test/test_immersed_boundary.jl).
#----------------------------------------------------------------------------------------------
function ibm_classify(coords, npoin::Int, geometry, Δt::Real;
                      method::String = "penalization", η::Real = 0.0, ε::Real = 0.0,
                      depth::Real = Inf, TF = Float64)

    φ     = zeros(TF, npoin)
    nx    = zeros(TF, npoin)
    ny    = zeros(TF, npoin)
    ntype = fill(IBM_FLUID, npoin)
    ip    = Int[]
    dn    = TF[]; gn = TF[]; dt = TF[]; gt = TF[]

    @inbounds for i = 1:npoin
        φi, nxi, nyi = ibm_signed_distance(geometry, coords[1, i], coords[2, i])
        φ[i] = φi; nx[i] = nxi; ny[i] = nyi

        χn = ibm_mask(φi, ε)
        χt = isfinite(depth) ? ibm_mask(φi + depth, ε) : 0.0
        (χn > 0 || χt > 0) || continue

        dni, gni = ibm_factors(χn, Δt, η)
        dti, gti = ibm_factors(χt, Δt, η)
        if nxi == 0 && nyi == 0
            # no normal here (the centre of a disc): the whole vector takes the normal factor
            dti = min(dti, dni); gti = min(gti, gni)
        end
        ntype[i] = χt > 0 ? IBM_SOLID : IBM_BAND
        push!(ip, i)
        push!(dn, dni); push!(gn, gni); push!(dt, dti); push!(gt, gti)
    end

    return St_ibm{TF}(method, φ, nx, ny, ntype, ip, dn, gn, dt, gt, TF(depth))
end

#----------------------------------------------------------------------------------------------
# Setup entry point (params_setup.jl). Returns nothing unless :libm is on.
#----------------------------------------------------------------------------------------------
function build_ibm(mesh, inputs, neqs, Δt, backend, AD; rank = 0)

    _IBM_OUT[] = nothing
    get(inputs, :libm, false) == true || return nothing

    mesh.SD == NSD_2D() || error(" :libm => true is implemented for 2D only.")
    backend == CPU()    || error(" :libm => true is implemented on the CPU only.")
    AD isa ContGal      || error(" :libm => true is implemented for continuous Galerkin only.")
    neqs >= 3           || error(" :libm => true needs the momentum in equations 2:3.")
    haskey(inputs, :ibm_geometry) ||
        error(" :libm => true needs :ibm_geometry, e.g. (:circle, xc, yc, R).")

    method = lowercase(string(inputs[:ibm_method]))
    method == "penalization" ||
        error(" :ibm_method => \"$(method)\" is not implemented. Available: \"penalization\".")

    npoin = Int(mesh.npoin)
    η     = Float64(inputs[:ibm_eta])
    ε     = Float64(inputs[:ibm_eps])
    depth = Float64(inputs[:ibm_solid_depth])
    if depth < 0
        hloc  = ibm_node_spacing(mesh.coords, mesh.connijk, Int(mesh.nelem), Int(mesh.ngl))
        depth = 2.0*MPI.Allreduce(hloc, MPI.MAX, mesh.parts.comm)
    end

    ibm = ibm_classify(mesh.coords, npoin, inputs[:ibm_geometry], Float64(Δt);
                       method = method, η = η, ε = ε, depth = depth)

    comm  = mesh.parts.comm
    nband = MPI.Allreduce(count(==(IBM_BAND),  ibm.ntype), MPI.SUM, comm)
    nsol  = MPI.Allreduce(count(==(IBM_SOLID), ibm.ntype), MPI.SUM, comm)
    println_rank(" # Immersed boundary ($(method)): $(nband) slip-band nodes, $(nsol) solid nodes (incl. copies); η = $(η) s, ε = $(ε) m, solid depth = $(depth) m";
                 msg_rank = rank, suppress = mesh.msg_suppress)
    nband + nsol > 0 ||
        println_rank(" # WARNING immersed boundary: no node is inside :ibm_geometry. The body is not seen by this grid.";
                     msg_rank = rank, suppress = mesh.msg_suppress)

    _IBM_OUT[] = ibm
    return ibm
end

#----------------------------------------------------------------------------------------------
# Per-stage kernels
#----------------------------------------------------------------------------------------------
# State: scale the normal and tangential momentum of the forced nodes, in uaux and in the
# flat integrator state u (like the Dirichlet path, which ends in uaux2u!). In PERT() mode
# the wall acts on the total momentum q + qe.
function ibm_apply_state!(u, uaux, qe, ibm::St_ibm, npoin::Int, lpert::Bool)
    nx = ibm.nx; ny = ibm.ny
    @inbounds for k = 1:length(ibm.ip)
        ip = ibm.ip[k]
        ex = lpert ? qe[ip, 2] : zero(eltype(uaux))
        ey = lpert ? qe[ip, 3] : zero(eltype(uaux))
        mx = uaux[ip, 2] + ex
        my = uaux[ip, 3] + ey
        mn = mx*nx[ip] + my*ny[ip]
        tx = mx - mn*nx[ip]
        ty = my - mn*ny[ip]
        mx = ibm.dt[k]*tx + ibm.dn[k]*mn*nx[ip] - ex
        my = ibm.dt[k]*ty + ibm.dn[k]*mn*ny[ip] - ey
        uaux[ip, 2] = mx
        uaux[ip, 3] = my
        u[npoin + ip]   = mx
        u[2*npoin + ip] = my
    end
    return nothing
end

# Tendency: the same split on the assembled momentum RHS (before the mass division; the
# factors are per node, so the order relative to it does not matter).
function ibm_apply_rhs!(RHS, ibm::St_ibm)
    nx = ibm.nx; ny = ibm.ny
    @inbounds for k = 1:length(ibm.ip)
        ip = ibm.ip[k]
        rx = RHS[ip, 2]
        ry = RHS[ip, 3]
        rn = rx*nx[ip] + ry*ny[ip]
        tx = rx - rn*nx[ip]
        ty = ry - rn*ny[ip]
        RHS[ip, 2] = ibm.gt[k]*tx + ibm.gn[k]*rn*nx[ip]
        RHS[ip, 3] = ibm.gt[k]*ty + ibm.gn[k]*rn*ny[ip]
    end
    return nothing
end

#----------------------------------------------------------------------------------------------
# Output (write_output.jl): the signed distance and the node type as point data
#----------------------------------------------------------------------------------------------
function ibm_vtk_fields!(vtkf, npoin)
    ibm = _IBM_OUT[]
    (ibm === nothing || length(ibm.φ) != npoin) && return nothing
    vtkf["ibm_phi",       VTKPointData()] = ibm.φ
    vtkf["ibm_node_type", VTKPointData()] = Float64.(ibm.ntype)
    return nothing
end
