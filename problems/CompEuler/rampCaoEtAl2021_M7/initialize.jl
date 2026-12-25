#---------------------------------------------------------------------------------
# 2D hypersonic compression-ramp flow with laminar separation.
#
# FORK OF problems/CompEuler/rampCaoEtAl2021.  The physics, the geometry,
# the conditions and the starting profile are identical; see README.md for
# the three-line list of what is different (entropy-conservative flux
# differencing, the positivity repair, one named Mach constant) and
# user_inputs.jl for why.  The two meshes are read from the original
# directory rather than duplicated.
#
#   S. Cao, J. Hao, I. Klioutchnikov, H. Olivier, C.-Y. Wen,
#   "Unsteady effects in a hypersonic compression ramp flow with laminar
#    separation", J. Fluid Mech. 912, A3 (2021), doi:10.1017/jfm.2020.1093
#
# The paper's DNS is three-dimensional and periodic in the span; this deck
# is the x-y version of it, i.e. the TWO-DIMENSIONAL flow that the paper
# itself computes twice -- as the starting field of the 3D runs (Section
# 2.3: "the three-dimensional simulations are initialised by duplicating
# the two-dimensional converged solution in the spanwise direction") and as
# the base flow of the global stability analysis of Section 3.2.  Nothing
# in the 2D problem is an approximation of the 3D one: the geometry is
# two-dimensional, and the three-dimensionality of the paper is an
# INSTABILITY of exactly this flow, not an ingredient of it.
#
# What this case reproduces (2D, steady once converged):
#   - the laminar flat-plate boundary layer, delta = 1.38 mm at separation
#   - the separation bubble, 0.59 < x/L < 1.26 (Section 3.1)
#   - the separation shock, the reattachment shock and their interaction
#   - the surface pressure and heat flux of figure 2(a) / figure 3(c)
#
# What it cannot reproduce, by construction: the streamwise heat-flux
# streaks, the spanwise modulation and the low-frequency unsteadiness of
# Sections 3-5.  Those are the global 3D instability of this base flow.
#
# GEOMETRY (Section 2.2, model of Roghelia et al. 2017b)
#   sharp leading edge, flat plate L = 100 mm, ramp 15 deg also 100 mm,
#   1 mm of free stream ahead of the leading edge.  See ramp15.geo.
#
# FLOW CONDITIONS (Table 1, shock tunnel TH2, RWTH Aachen)
#   M_inf = 7.7,  T_inf = 125 K,  p_inf = 760 Pa,  u_inf = 1726 m/s,
#   Re_inf = 4.2e6 1/m  (Re_inf,L = 4.2e5),  isothermal wall T_w = 293 K,
#   gamma = 1.4, Pr = 0.71, Sutherland's law for mu.
#
# The total enthalpy, 1.7 MJ/kg, is low enough for the perfect gas
# assumption the paper makes (Section 2.2), so no high-temperature
# chemistry is needed here either.
#---------------------------------------------------------------------------------

#
# Free-stream state, shared by initialize() and by the supersonic-inflow /
# free-stream boundary conditions in user_bc.jl.
#
# Returns (rho, u, v, p, T, rhoE) in SI units.
#
# Table 1 quotes M = 7.7, T = 125 K, p = 760 Pa and u = 1726 m/s.  The
# velocity is rebuilt here from M_inf and the code's own PhysConst rather
# than hardcoded, so the stream is exactly Mach 7.7 for the gas the solver
# integrates; what comes out is 1725.6 m/s, i.e. the paper's value.
#
# CONSISTENCY OF THE REYNOLDS NUMBER.  The paper gives BOTH Re_inf and the
# conditions it is built from, so the two must agree, and they pin down the
# viscosity law:
#
#   rho_inf = p/(R T)                            = 0.021185 kg/m^3
#   mu(125 K) by Sutherland (1.716e-5, 273.15, 110.4)
#                                                = 8.656e-6 Pa s
#   Re_inf,L = rho_inf u_inf L / mu(T_inf)       = 4.22e5
#
# against the paper's 4.2e5 -- so the standard air Sutherland constants,
# which is what user_inputs.jl sets, are the ones the paper used.  Change
# :sutherland_muref and this case stops being the paper's case.
#
#
# THE ONE MACH NUMBER.  7.7 is Table 1 of the paper and it is what makes
# this the paper's case.  It used to be written twice -- here and again,
# hardcoded, in the recovery temperature T_aw below -- so a stepping-stone
# run at a lower Mach silently kept the Mach-7.7 wall enthalpy in the
# starting field.  It is one constant now, read by both.
#
# Set it to 7.0 to get the stepping stone that matches ffs_step_M7 and
# shock_circle_M7; nothing else in the deck needs to change, and the
# printed free-stream banner reports back what you chose.  Everything
# BELOW this line (the mesh, delta_ref = 1.38 mm at s = 59 mm, T_w = 293 K)
# is still calibrated on 7.7, so a lower Mach is a numerics experiment,
# not the paper's flow.
#
const RAMP_MACH = 7.7

function ramp_freestream()

    PhysConst = PhysicalConst{Float64}()

    M∞ = RAMP_MACH                            # free stream Mach number
    p∞ = 760.0                                # Pa
    T∞ = 125.0                                # K

    ρ∞ = p∞/(PhysConst.Rair*T∞)               # kg/m^3
    c∞ = sqrt(PhysConst.γ*PhysConst.Rair*T∞)  # m/s
    u∞ = M∞*c∞
    v∞ = 0.0

    ρE∞ = p∞/PhysConst.γm1 + 0.5*ρ∞*(u∞*u∞ + v∞*v∞)

    return ρ∞, u∞, v∞, p∞, T∞, ρE∞
end

#
# Isothermal wall temperature, Table 1.  Used by user_bc.jl.
#
ramp_Twall() = 293.0   # K


#---------------------------------------------------------------------------------
# STARTING FIELD: a compressible laminar boundary layer, not a uniform stream.
#
# WHY NOT A UNIFORM FREE STREAM.  problems/CompEuler/ffs_step starts from
# one, and copying that here does not work -- it is the single reason this
# case failed on its first run, at step 3.  ffs_step's walls are FREE SLIP,
# so a uniform stream already satisfies its boundary conditions at t = 0.
# This wall is NO SLIP and ISOTHERMAL, so a uniform stream violates it at
# every wall node: u steps 1726 -> 0 and T steps 125 -> 293 across the
# first LGL interval, 8e-6 m, along the whole plate and ramp.  That is a
# step discontinuity INSIDE a spectral element, and the discretisation has
# no way to carry it -- DynSGS least of all, since its residual sensor is
# held at zero for the first `:dsgs_hold_steps + 1` steps (rhs.jl,
# _dsgs_hold_steps) precisely so that it cannot misread a fresh initial
# condition.  The solution is unstabilised exactly when it is least
# defensible, and it dies on the step the sensor wakes up.
#
# So the starting field carries the boundary layer from the first instant:
#
#   velocity   Pohlhausen quartic u/ue = 2z - 2z^3 + z^4 in the Howarth
#              variable, i.e. the laminar shape with the right wall slope
#              and a smooth join to the free stream at z = 1
#   temperature Crocco-Busemann, T = Tw + (Taw - Tw)(u/ue) + (Te - Taw)(u/ue)^2,
#              which is exactly Tw at the wall and Te at the edge, with the
#              recovery bump (peak ~530 K here) in between
#   density    from the boundary-layer approximation dp/dn = 0, so p = p_inf
#              across the layer and rho = p_inf/(R T)
#
# The wall-normal coordinate is stretched by the Howarth integral
# int (T/Te) dz, which is what makes the cold dense sublayer thin and the
# hot outer part fat -- get this wrong and the profile has the right
# thickness but the wrong wall gradient, which is the one thing that
# matters for the heat flux.
#
# delta(s) is calibrated on the paper's own number, delta = 1.38 mm at the
# separation location s = 59 mm (Section 2.2), and grown as sqrt(s) from
# there.  It is floored at 1.4e-4 m -- three wall elements -- over the
# first 0.6 mm, because the sharp leading edge is a genuine singularity
# where the true delta is thinner than the grid and no starting field can
# resolve it.
#
# This is NOT the converged solution: it carries no shock, no separation,
# no pressure rise.  It is a smooth, boundary-condition-consistent field
# that the run develops FROM, and it is consistent to the last digit where
# it matters -- at the wall it gives rho = p_inf/(R*293) and hence
# rho*E = p_inf/(gamma-1), which is exactly what the isothermal no-slip
# condition in user_bc.jl imposes.  Section 2.5 / figure 2(b) compares the
# CONVERGED profiles against the similarity solution; this is the same
# family of profile used as a starting guess, not as an answer.
#---------------------------------------------------------------------------------

#
# Wall-normal profile, tabulated once: returns (zeta_table, y_over_delta).
#
function ramp_profile_table(Te, Tw, Taw; nz=400)
    z  = collect(range(0.0, 1.0, length=nz+1))
    Tt = similar(z)
    for i in eachindex(z)
        su    = 2z[i] - 2z[i]^3 + z[i]^4          # u/ue, Pohlhausen
        Tt[i] = Tw + (Taw - Tw)*su + (Te - Taw)*su*su
    end
    yy = similar(z); yy[1] = 0.0
    for i = 1:nz
        yy[i+1] = yy[i] + 0.5*(Tt[i] + Tt[i+1])/Te*(z[i+1] - z[i])   # Howarth
    end
    yy ./= yy[end]
    return z, yy
end

#
# (u/ue, T) at a wall-normal distance n inside a layer of thickness delta.
#
function ramp_profile_at(n, δ, z, yy, Te, Tw, Taw)
    (n >= δ || δ <= 0.0) && return 1.0, Te
    target = n/δ
    lo, hi = 1, length(yy)
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        yy[mid] < target ? (lo = mid) : (hi = mid)
    end
    w  = (yy[hi] - yy[lo]) > 0 ? (target - yy[lo])/(yy[hi] - yy[lo]) : 0.0
    ζ  = z[lo] + w*(z[hi] - z[lo])
    su = 2ζ - 2ζ^3 + ζ^4
    return su, Tw + (Taw - Tw)*su + (Te - Taw)*su*su
end

#---------------------------------------------------------------------------------
# THE INLET DATUM, IN ONE PLACE.
#
# user_bc.jl's "inflow" branch and the starting field below both read this, so
# they cannot drift apart. They used to, and that disagreement is the defect this
# file's header called "inherent to the no-strip choice". It is not inherent.
#
# WHAT WAS WRONG. Section 2.3 puts a 1 mm strip of free stream ahead of the
# leading edge; this deck removed it (see the mesh block in user_inputs.jl), so
# the inflow plane IS the leading edge. The starting field then took
# s_wall = -1 on the x = 0 column, which forced the free-stream branch, and
# user_bc.jl clamped the same column to the free stream — while the "wall"
# condition clamped the corner node (0,0) to u = v = 0 and T = T_w. So along
# x = 0 the node at y = 0 was held at 0 m/s and 293 K and the node one spacing
# above it at 1726 m/s and 125 K, BY TWO DIRICHLET CONDITIONS FIGHTING EACH
# OTHER, across dy = 1.5e-4 m. That is the same illegal starting field this
# file's own fix-2 note describes for the top boundary — "a 446 m/s shear across
# 2.58e-5 m held open by a Dirichlet condition" — at 3.9x the velocity jump, and
# with a 168 K temperature jump on top of it. The starting field also jumped in x:
# free stream at x = 0, a boundary layer at the first interior column.
#
# THE FIX. The inflow plane carries the SAME laminar profile the interior does,
# evaluated at s = 0, where delta = delta_floor. Three disagreements close at once:
#
#   * ramp_profile_at(0, delta, ...) returns su = 0 and T = T_w EXACTLY, so the
#     inlet datum at y = 0 IS the no-slip isothermal wall. The two conditions
#     that claim the corner node now agree instead of fighting.
#   * at y >= delta_floor the profile returns su = 1 and T = T_inf exactly, so the
#     datum is the undisturbed free stream there, agreeing with the "top"
#     condition and with the interior to the last bit.
#   * delta(s) -> delta_floor as s -> 0, so the starting field is now continuous
#     in x across the inflow plane.
#
# This is what the upstream strip was for, done without the strip — and without
# the strip's own cost, the worst cell on the grid (see user_bc.jl).
#
# Filled by initialize() before any boundary condition can be evaluated; the
# accessor errors rather than silently returning a free stream if it ever is not.
#---------------------------------------------------------------------------------
if !@isdefined(ramp_inlet_δ)
    const ramp_inlet_δ  = Ref(-1.0)                    # delta at s = 0; < 0 = unset
    const ramp_inlet_z  = Ref(Float64[])               # the tabulated profile
    const ramp_inlet_yy = Ref(Float64[])
    const ramp_inlet_T  = Ref((0.0, 0.0, 0.0))         # (T_e, T_w, T_aw)
end

#
# The conserved inlet state (ρ, ρu, ρv, ρE) at height y on the inflow plane.
# v = 0: the inflow plane is on the flat plate, where the profile does not turn.
# p = p_inf across the layer, the same boundary-layer approximation the starting
# field makes, so ρ follows from T.
#
function ramp_inlet_state(y)
    δ = ramp_inlet_δ[]
    δ > 0.0 || error(string(" problems/CompEuler/rampCaoEtAl2021_M7: ramp_inlet_state(",
                            y, ") was called before initialize() filled the inlet profile. ",
                            "The inflow boundary condition and the starting field share this ",
                            "datum deliberately — see the note above it."))
    Te, Tw, Taw = ramp_inlet_T[]
    su, T = ramp_profile_at(y, δ, ramp_inlet_z[], ramp_inlet_yy[], Te, Tw, Taw)

    PhysConst = PhysicalConst{Float64}()
    _, u∞, _, p∞, _, _ = ramp_freestream()

    u  = su*u∞
    ρ  = p∞/(PhysConst.Rair*T)
    ρE = p∞/PhysConst.γm1 + 0.5*ρ*u*u

    return ρ, ρ*u, 0.0, ρE
end

function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)

    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    if rank == 0
        @printf(" Initialize fields for 2D CompEuler (rampCaoEtAl2021_M7: Mach-%.1f 15-deg compression ramp, flux differencing + positivity) ... \n", RAMP_MACH)
    end

    #---------------------------------------------------------------------------------
    # Solution variables.
    #
    # Slot 4 is the TOTAL ENERGY, not rho*theta: theta is an entropy
    # variable, conserved across a contact but not across a shock, so the
    # Euler-theta system carries the wrong speed for the separation and
    # reattachment shocks no matter how it is stabilized.  :energy_equation
    # => "energy" in user_inputs.jl selects the matching kernel branches.
    #
    # NOTICE: the length of qvars defines neqs; qoutvars can hold at most
    # neqs+1 entries, which is why the output stops at T.
    #---------------------------------------------------------------------------------
    qvars    = ["ρ", "ρu", "ρv", "ρE"]
    qoutvars = ["ρ", "u", "v", "p", "T"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs=length(qvars), qoutvars=qoutvars)
    #---------------------------------------------------------------------------------

    ρ∞, u∞, v∞, p∞, T∞, ρE∞ = ramp_freestream()

    if rank == 0
        PhysConst = PhysicalConst{Float64}()
        M∞  = u∞/sqrt(PhysConst.γ*p∞/ρ∞)
        μ∞  = 1.716e-5*(T∞/273.15)^1.5*(273.15 + 110.4)/(T∞ + 110.4)
        ReL = ρ∞*u∞*0.1/μ∞
        @printf("    free stream: rho = %.6f kg/m3, u = %.1f m/s, p = %.1f Pa, T = %.1f K, M = %.3f\n",
                ρ∞, u∞, p∞, T∞, M∞)
        @printf("    mu(T_inf) = %.4e Pa.s -> Re_inf,L = %.3e  (paper: 4.2e5)\n", μ∞, ReL)
        @printf("    isothermal wall T_w = %.1f K,  T_w/T_inf = %.2f\n", ramp_Twall(), ramp_Twall()/T∞)
    end

    #
    # Geometry of the wall, mirroring ramp15.geo: sharp leading edge at the
    # origin, plate to x = L, then a ramp at alpha.  For a node we need the
    # arclength s from the leading edge and the wall-normal distance n.
    #
    PhysConst = PhysicalConst{Float64}()
    L, α = 0.1, deg2rad(15.0)
    cα, sα = cos(α), sin(α)

    Tw  = ramp_Twall()
    r   = sqrt(0.71)                                  # laminar recovery factor
    Taw = T∞*(1.0 + r*0.5*PhysConst.γm1*RAMP_MACH^2)  # ~1374 K at M = 7.7
    zt, yyt = ramp_profile_table(T∞, Tw, Taw)

    #-----------------------------------------------------------------------------
    # delta(s): SMOOTH, and floored at a thickness the grid can actually carry.
    #
    # MEASURED, not guessed. On a 1-rank run of this case the positivity repair
    # named the first negative pressure in the whole domain at
    #
    #     (x, y) = (7.103784e-4, 1.496259e-4)
    #
    # and that node decodes exactly:
    #   y  = 0.06/401, the top of the FIRST wall element of ramp15_uniform.msh
    #   x  = the mid-LGL node of streamwise ELEMENT 2, [4.7264e-4, 9.4812e-4]
    #   y/delta there = 0.988, i.e. the boundary-layer EDGE
    #
    # Two defects met in that one cell, and both are in this starting field
    # rather than in the scheme (the inviscid operator, the metrics, the
    # outflow and the flux differencing were all cleared to machine zero
    # by problems/CompEuler/rampFreeStreamTest):
    #
    # (1) THE max() WAS A KINK. delta = max(delta_floor, delta_ref*sqrt(s/sref))
    #     has a SLOPE DISCONTINUITY where the two branches cross, at
    #     s = sref*(delta_floor/delta_ref)^2 = 6.0723e-4 m. That is 28% of the
    #     way along element 2 -- the same element whose mid-node went negative
    #     first. A C0-but-not-C1 field INSIDE a spectral element is a Gibbs
    #     generator: the element cannot represent a slope jump and rings
    #     instead, and at M = 7.7 the internal energy is 5.7% of the total, so
    #     the ringing reaches p amplified 17.5x and takes it below zero.
    #
    #     sqrt(delta_floor^2 + delta_ref^2*s/sref) is the same two asymptotes
    #     with no kink at all: it is delta_floor at s = 0, it approaches
    #     delta_ref*sqrt(s/sref) for large s, and it is smooth everywhere in
    #     between. One line, and the crossover stops being an event.
    #
    # (2) THE FLOOR WAS TOO THIN TO RESOLVE. At that station delta = 1.514e-4
    #     against an element height of 0.06/401 = 1.496e-4, so the ENTIRE
    #     boundary layer was one element -- five LGL nodes -- thick. At
    #     x = 100 mm the same layer spans 12 elements. The leading edge was
    #     therefore 12x less resolved than the rest of the plate, on a mesh
    #     that is uniform in y precisely because stretching broke this case.
    #
    #     6.0e-4 m is four element heights. It is the honest reading of what
    #     this grid can carry, and it is what the original comment already
    #     claimed to be doing ("~3 wall elements") while actually setting one.
    #     The floor now dominates over the first
    #         sref*(6.0e-4/1.38e-3)^2 = 1.115e-2 m = 11 mm
    #     of plate, i.e. 11% of it and far upstream of separation at 59 mm, so
    #     the flow this case exists to compute is untouched. What is smeared is
    #     the sharp-leading-edge singularity, which no starting field on any
    #     grid could resolve anyway.
    #
    # WHAT IS NOT FIXED HERE: the leading edge still sits ON the inflow plane,
    # because this deck removed the paper's 1 mm upstream strip (see the mesh
    # block in user_inputs.jl). The starting field is free stream at x = 0 and
    # carries a boundary layer at the first interior node, so a jump remains
    # there. That is inherent to the no-strip choice, not to these two lines.
    #-----------------------------------------------------------------------------
    δref, sref = 1.38e-3, 0.059                       # Section 2.2

    #
    # delta_floor IS A MESH QUANTITY, so it is read FROM the mesh.
    #
    # It used to be the literal 6.0e-4, commented "4 element heights (0.06/401)"
    # — true of ramp15_uniform.msh and of no other grid. On the graded
    # ramp15.msh (dy_wall = 4.6e-5) that literal is 13 element heights, and on
    # any coarser grid it is a FRACTION of one, which is the thing the floor
    # exists to prevent. Nothing would have said so: the case would simply have
    # started with a boundary layer its grid cannot carry.
    #
    # mesh.Δelem_s is MPI.Allreduce(minimum(Δelem), MIN) — the globally smallest
    # element, the same quantity the CFL report prints — so every rank gets the
    # same floor. mesh.nelem would NOT do: it is rank-local, and on 64 ranks each
    # rank would pick a different boundary-layer thickness. Δelem[ie] is the
    # SHORTEST element side (mesh.jl, compute_element_size!), which on this grid
    # family is the wall-normal spacing, since dy = 1.5e-4 against dx >= 4.7e-4.
    #
    # 4 element heights is Cao et al.'s resolution of the layer kept intact: at
    # :nop => 4 that is 16 LGL intervals across delta. On ramp15_uniform.msh this
    # evaluates to 5.985e-4, i.e. the 6.0e-4 it replaces, so the production grid
    # is unchanged to three digits and any other grid now scales with it.
    #
    h_elem = Float64(mesh.Δelem_s)
    if !(isfinite(h_elem) && h_elem > 0.0)
        error(string(" problems/CompEuler/rampCaoEtAl2021_M7: mesh.Δelem_s = ", mesh.Δelem_s,
                     " — cannot size the boundary-layer floor from this mesh."))
    end
    δfloor = 4.0*h_elem                               # 4 element heights, from THIS mesh

    #
    # The inlet datum (see ramp_inlet_state above): the inflow plane carries the
    # profile at s = 0, where delta = delta_floor. Filled HERE, before the time
    # loop can evaluate a boundary condition.
    #
    ramp_inlet_δ[]  = δfloor
    ramp_inlet_z[]  = zt
    ramp_inlet_yy[] = yyt
    ramp_inlet_T[]  = (T∞, Tw, Taw)

    nbl = 0
    for ip = 1:mesh.npoin
        # @view(mesh.coords[1,:])/@view(mesh.coords[2,:]) are deprecated; the node coordinates live in
        # mesh.coords[dim, ip] (3 x npoin) on the current kernel.
        x, y = mesh.coords[1,ip], mesh.coords[2,ip]

        if x <= 1.0e-12
            # THE INFLOW PLANE IS THE LEADING EDGE (no upstream strip), so
            # s_wall = 0 and the column carries the profile at delta = delta_floor
            # — the same datum user_bc.jl imposes there. This used to be -1.0,
            # which forced the free-stream branch below and set the whole column
            # to 1726 m/s and 125 K, against a wall node clamped to 0 m/s and
            # 293 K one spacing away. See the note on ramp_inlet_state.
            s_wall, n_wall = 0.0, y
        elseif x <= L
            s_wall, n_wall = x, y                     # flat plate
        else
            ξ = x - L                                 # ramp frame
            s_wall = L + ξ*cα + y*sα
            n_wall = -ξ*sα + y*cα
        end

        # BOTH tests are now STRICT, and both matter.
        #
        # s_wall == 0 is the inflow plane and must take the profile branch
        # (delta = delta_floor there) -- see the note on ramp_inlet_state.
        #
        # n_wall == 0 is THE WALL ITSELF, and it used to take the free-stream
        # branch: every node on the plate and the ramp started at 1725.6 m/s and
        # 125 K, and user_bc.jl clamped it to 0 m/s and 293 K on the first RHS
        # evaluation. That is an impulsive start along the WHOLE wall, not just at
        # the leading edge, and it is the same class of defect as the inflow one
        # (a Dirichlet condition fighting the field it is handed). With the strict
        # test, n_wall == 0 takes the profile and ramp_profile_at returns su = 0
        # and T = T_w EXACTLY, so the starting field satisfies the no-slip
        # isothermal wall identically, everywhere, at t = 0. Only n_wall < 0 --
        # genuinely below the wall contour -- is free stream.
        if s_wall < 0.0 || n_wall < 0.0
            u, v, T = u∞, v∞, T∞                      # free stream
        else
            δ  = sqrt(δfloor*δfloor + δref*δref*(s_wall/sref))   # smooth: no kink
            su, T = ramp_profile_at(n_wall, δ, zt, yyt, T∞, Tw, Taw)
            n_wall < δ && (nbl += 1)
            #-------------------------------------------------------------------
            # DIRECTION: wall-tangent at the wall, HORIZONTAL at the edge of
            # the layer. The turn belongs to the boundary layer, not to the
            # free stream.
            #
            # THE BUG THIS REPLACES, and it is the one that has been killing
            # this case. The old line was
            #
            #     u, v = su*u∞*cα, su*u∞*sα        for every node with x > L
            #
            # and ramp_profile_at returns su = 1 for every node OUTSIDE the
            # layer. So the starting field turned the UNDISTURBED FREE STREAM
            # by 15 degrees over the whole of block B -- all the way up to the
            # top boundary 60 mm above the ramp, where nothing physical had
            # happened and nothing ever turns the flow before the shock exists.
            #
            # Two things were then true at t = 0:
            #
            #   * along the entire vertical line x = 0.1, from the wall to
            #     y = 60 mm, v jumped 0 -> u∞ sin15 = 446.4 m/s; and
            #   * along the entire "top" boundary of block B, user_bc.jl
            #     prescribes the free stream, v = 0, while the node one LGL
            #     interval below it carried v = 446.4 m/s.
            #
            # That second one is a 446 m/s shear across 2.58e-5 m held open by
            # a Dirichlet condition -- the same illegal starting field this
            # file's own header warns about for the no-slip wall, only at the
            # top of the domain instead. MEASURED: the positivity repair's
            # first intervention in the whole domain was at
            #
            #     (x, y) = (0.10036588, 0.06007220)   on RHS call 180
            #
            # i.e. 0.37 mm past the ramp corner and 2.5836e-5 m below the top
            # boundary -- exactly one LGL interval, exactly that shear -- on
            # step 36, when the fastest signal had travelled 0.07 mm and the
            # wall was 60 mm away. Nothing propagated there. It was put there
            # by this line.
            #
            # THE REPLACEMENT. Turn the direction by theta(n) = alpha*(1 - su):
            # wall-tangent where su = 0, horizontal where su = 1. It is
            # continuous in n, it reduces to the old plate behaviour when
            # alpha = 0, and outside the layer it is the exact free stream, so
            # it agrees with the inflow and top Dirichlet conditions to the
            # last bit instead of fighting them.
            #-------------------------------------------------------------------
            θ    = (x <= L) ? 0.0 : α*(1.0 - su)
            u, v = su*u∞*cos(θ), su*u∞*sin(θ)
        end

        # Boundary-layer approximation: p is constant across the layer.
        p = p∞
        ρ = p/(PhysConst.Rair*T)
        ρE = p/PhysConst.γm1 + 0.5*ρ*(u*u + v*v)

        q.qn[ip,1]   = ρ
        q.qn[ip,2]   = ρ*u
        q.qn[ip,3]   = ρ*v
        q.qn[ip,4]   = ρE
        q.qn[ip,end] = p

        # Reference state = the FREE STREAM, not the starting field.  qe is
        # what the DynSGS norms measure the departure from and what the
        # perturbation output subtracts, and both want the undisturbed
        # stream as the datum.
        q.qe[ip,1]   = ρ∞
        q.qe[ip,2]   = ρ∞*u∞
        q.qe[ip,3]   = ρ∞*v∞
        q.qe[ip,4]   = ρE∞
        q.qe[ip,end] = p∞
    end

    #
    # GLOBAL, not rank-local. On 32 ranks this printed "laminar BL on 0 of
    # 56333 nodes" and read like the starting field had no boundary layer at
    # all; in fact rank 0's partition simply holds no near-wall nodes. The
    # same rank-0 blind spot sent the positivity report's first-repair
    # coordinate to the outflow plane. A count that reads global must BE
    # global.
    #
    # Both sums count shared interface nodes once per owning rank, so npo_g
    # slightly exceeds the true node count -- but nbl_g is summed the same
    # way, so the ratio is right and that is what the line is for.
    #
    nbl_g = MPI.Allreduce(nbl,         MPI.SUM, comm)
    npo_g = MPI.Allreduce(mesh.npoin,  MPI.SUM, comm)
    if rank == 0
        @printf("    starting field: laminar BL on %d of %d nodes (global; %d of %d on rank 0), T_aw = %.0f K\n",
                nbl_g, npo_g, nbl, mesh.npoin, Taw)
        @printf("    delta_floor = %.4e m = 4 x mesh.Delta_elem_s (%.4e m); delta_ref = %.3e m at s = %.3f m -> floor/ref = %.2f\n",
                δfloor, h_elem, δref, sref, δfloor/δref)
        @printf("    inlet datum = the profile at s = 0: u(0) = 0, T(0) = %.1f K (the wall), u(y>=delta_floor) = %.1f m/s (the free stream)\n",
                Tw, u∞)
        if δfloor > δref
            @warn string(" problems/CompEuler/rampCaoEtAl2021_M7: delta_floor = ", δfloor,
                         " m EXCEEDS delta_ref = ", δref, " m, the physical thickness at separation. ",
                         "This grid is too coarse in the wall-normal direction for the boundary layer ",
                         "to be the paper's: the whole plate runs a floor-dominated layer, so the case ",
                         "is a STABILITY test and not a prediction of the separation bubble.")
        end
    end

    if rank == 0
        println(" Initialize fields for 2D CompEuler (rampCaoEtAl2021_M7) ... DONE ")
    end

    return q
end
