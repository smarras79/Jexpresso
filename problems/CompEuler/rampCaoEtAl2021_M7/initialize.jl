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
# THE CORNER SHOCK, IN THE STARTING FIELD.
#
# WHY. Before this, the IC carried the undisturbed free stream everywhere outside
# the boundary layer -- including over the ramp, where a HORIZONTAL stream is
# pointed straight into a wall inclined at 15 degrees. There is no oblique shock
# in that field, and the ramp geometry requires one, so the solution is not even
# approximately a solution on block B at t = 0: the shock has to appear out of
# nothing on the first few steps.
#
# MEASURED, and this is what sent us here. With C_max at 0.1 the first positivity
# repair in the whole domain was at
#
#     (x, y) = (0.11635148, 0.00648136)   on RHS call 287  (step 57)
#
# which is 2.1000 mm above the RAMP SURFACE at s = 117 mm, where delta = 2.2835 mm
# -- i.e. inside the element that holds the boundary-layer edge, 16 mm along the
# ramp. The profile was checked for a slope kink at n = delta and has none (su -> 1
# with d(su)/dn -> 0), so the starting field was clean there; what was missing was
# the shock. The repair then ran 1 127 622 node-visits by step 280 -- 2.6x the whole
# domain -- and because it repairs p < p_min by SCALING MOMENTUM at fixed rho*E it
# conserves energy exactly (injected: 0.0) while converting kinetic energy into
# heat. max c implied T = 7882 K against T_aw = 1374 K, that heat inflated the
# DynSGS cap through w_max = |u| + sqrt(gamma*T), nu reached 0.636 m2/s, the viscous
# CFL reached 0.948, and the run died at step 517.
#
# WHAT THIS ADDS. The exact weak oblique-shock solution for the deck's own Mach
# number and ramp angle, painted into the OUTER flow only:
#
#   * above the boundary layer (n >= delta) the node takes the free stream above
#     the shock line and the post-shock state below it, blended over obl_w normal
#     to the shock so the discontinuity is not sharp inside an element;
#   * inside the layer (n < delta) the profile is scaled to the state at the
#     layer EDGE (s_wall, delta), not at the node.
#
# That second rule is the important one. The shock leaves the corner only 6.06
# degrees above the ramp surface, so for the first ~22 mm of ramp it sits INSIDE
# the boundary layer -- and that region is the viscous interaction, the separation
# bubble and the separation/reattachment shocks this paper is about, not an
# inviscid oblique shock. Painting one there would be wrong, so the layer keeps its
# profile and only its edge state follows the shock, which near the corner is still
# the free stream (the edge is above the shock there) and downstream is post-shock.
#
# It reduces EXACTLY to the previous field where there is no shock: with phi = 0 the
# edge state is the free stream, theta = alpha*(1 - su) as before, and p = p_inf.
#---------------------------------------------------------------------------------

#
# Weak-solution oblique shock for deflection alpha at Mach M1. Solved from the
# theta-beta-M relation by bisection on beta in (alpha, pi/2), which is where the
# weak root lives; the strong root is above the maximum-deflection beta and is not
# what a straight compression corner produces.
#
function ramp_oblique(M1, alpha, gam)
    f(b) = tan(alpha) - 2.0/tan(b)*(M1^2*sin(b)^2 - 1.0)/(M1^2*(gam + cos(2.0*b)) + 2.0)
    lo, hi = alpha + 1.0e-9, 0.5*pi - 1.0e-9
    flo = f(lo)
    flo == 0.0 && (return (beta = lo,))
    for _ = 1:200
        mid = 0.5*(lo + hi)
        f(lo)*f(mid) <= 0.0 ? (hi = mid) : (lo = mid)
    end
    beta = 0.5*(lo + hi)

    M1n = M1*sin(beta)
    p21 = 1.0 + 2.0*gam/(gam + 1.0)*(M1n*M1n - 1.0)
    r21 = ((gam + 1.0)*M1n*M1n)/((gam - 1.0)*M1n*M1n + 2.0)
    T21 = p21/r21
    M2n = sqrt((1.0 + 0.5*(gam - 1.0)*M1n*M1n)/(gam*M1n*M1n - 0.5*(gam - 1.0)))
    M2  = M2n/sin(beta - alpha)
    return (beta = beta, p21 = p21, r21 = r21, T21 = T21, M2 = M2)
end

#
# Post-shock fraction at (x, y). d is the signed distance to the shock line, which
# leaves the corner (L, 0) at angle beta above the UPSTREAM direction; d > 0 is the
# pre-shock side. Upstream of the corner d > 0 for every y >= 0, so the plate is
# free stream without a special case. Blended with the same smootherstep the jet's
# nozzle lip uses: compactly supported, so it reaches 0 and 1 exactly.
#
@inline ramp_smootherstep(xi) = xi*xi*xi*(10.0 + xi*(-15.0 + 6.0*xi))

@inline function ramp_shock_phi(x, y, beta, L, w)
    d = -(x - L)*sin(beta) + y*cos(beta)
    w <= 0.0 && return d < 0.0 ? 1.0 : 0.0
    d >=  w && return 0.0
    d <= -w && return 1.0
    return 1.0 - ramp_smootherstep((d + w)/(2.0*w))
end

#
# The point on the boundary-layer edge directly above the wall station s_wall.
#
@inline function ramp_edge_point(s_wall, delta, L, ca, sa)
    s_wall <= L && return (s_wall, delta)
    xi = s_wall - L
    return (L + xi*ca - delta*sa, xi*sa + delta*ca)
end

#
# The local outer (edge) state: speed, flow direction, p, T, and the recovery
# temperature that goes with them. Primitives are blended, never conserved
# variables -- blending rho*E across a shock of this strength gives a pressure
# that belongs to neither side (the jet's nozzle lip taught us that one).
#
@inline function ramp_outer_state(x, y, obl, w, u8, p8, T8, M8, L, alpha, r_rec, gam, Rgas)
    phi = ramp_shock_phi(x, y, obl.beta, L, w)
    #
    # phi = 0 returns the free stream BIT FOR BIT, not a blend that happens to
    # evaluate to it: the "top" boundary condition prescribes the free stream and
    # the IC has to agree with it exactly, which is the lesson of fix 2 above.
    #
    recov(T, M) = T*(1.0 + r_rec*0.5*(gam - 1.0)*M*M)
    phi <= 0.0 && return (u8, 0.0, p8, T8, recov(T8, M8))

    T2 = obl.T21*T8
    p2 = obl.p21*p8
    u2 = obl.M2*sqrt(gam*Rgas*T2)                   # |u| behind the shock
    phi >= 1.0 && return (u2, alpha, p2, T2, recov(T2, obl.M2))

    # PRIMITIVES are blended, never conserved variables: blending rho*E across a
    # shock this strong gives a pressure that belongs to neither side. That cost
    # the astrophysical jet two runs.
    u  = (1.0 - phi)*u8 + phi*u2
    pp = (1.0 - phi)*p8 + phi*p2
    TT = (1.0 - phi)*T8 + phi*T2
    MM = (1.0 - phi)*M8 + phi*obl.M2
    th = phi*alpha                                  # 0 upstream -> alpha behind
    return (u, th, pp, TT, recov(TT, MM))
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
        @printf(" Initialize fields for 2D CompEuler (rampCaoEtAl2021_M7: Mach-%.1f 15-deg compression ramp, KEP + positivity) ... \n", RAMP_MACH)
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
    RAMP_LEN, DOM_H = 0.1, 0.06        # ramp length along the surface, height above it
    x_end  = L + RAMP_LEN*cα           # ramp15.geo / generate_mesh.py: X_END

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
    # outflow and the KEP flux differencing were all cleared to machine zero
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
    # THE CORNER SHOCK (see the block above the helpers). Solved from the deck's
    # OWN Mach number and ramp angle, so it cannot drift from RAMP_MACH or the
    # geometry, and smeared over two element heights normal to the shock -- the
    # same rule the astrophysical jet's nozzle lip uses, and for the same reason:
    # a discontinuity inside an LGL element is a Gibbs oscillation, not a shock.
    #
    obl   = ramp_oblique(RAMP_MACH, α, PhysConst.γ)
    obl_w = 2.0*h_elem

    #
    # The shock must LEAVE THROUGH THE OUTFLOW, not through the top: "top"
    # prescribes the free stream, and a shock arriving there would be the fix-2
    # defect all over again. It exits at x = L + H/tan(beta); check it against the
    # domain rather than trusting the numbers in the README.
    #
    x_shock_top = L + DOM_H/tan(obl.beta)
    if x_shock_top <= x_end
        @warn string(" problems/CompEuler/rampCaoEtAl2021_M7: the corner shock reaches the",
                     " TOP boundary at x = ", x_shock_top, " m, inside the domain (x_end = ",
                     x_end, " m). The \"top\" condition prescribes the free stream there,",
                     " so it would fight the shock. Raise the domain or shorten the ramp.")
    end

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
            u, v, T, p = u∞, v∞, T∞, p∞               # free stream (below the contour)
        else
            δ  = sqrt(δfloor*δfloor + δref*δref*(s_wall/sref))   # smooth: no kink
            n_wall < δ && (nbl += 1)

            # THE LOCAL OUTER STATE (see THE CORNER SHOCK above). Taken at the
            # boundary-layer EDGE (s_wall, δ) for a node inside the layer, and at
            # the node itself outside it. The two coincide at n_wall == δ, so the
            # field is continuous across the edge.
            xe, ye = ramp_edge_point(s_wall, δ, L, cα, sα)
            ue, θe, pe, Te, Tawe = ramp_outer_state(xe, ye, obl, obl_w, u∞, p∞, T∞,
                                                    RAMP_MACH, L, α, r, PhysConst.γ,
                                                    PhysConst.Rair)
            su, T = ramp_profile_at(n_wall, δ, zt, yyt, Te, Tw, Tawe)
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
            # GENERALISED to the local outer state. With no shock (φ = 0) θe = 0,
            # ue = u∞ and pe = p∞, so these three lines reduce EXACTLY to the
            # previous θ = α*(1 - su), u = su*u∞*cos θ, p = p∞.
            if n_wall >= δ
                # Outer flow: the shock lives HERE, so evaluate it at the node.
                un, θn, p, T, _ = ramp_outer_state(x, y, obl, obl_w, u∞, p∞, T∞,
                                                   RAMP_MACH, L, α, r, PhysConst.γ,
                                                   PhysConst.Rair)
                u, v = un*cos(θn), un*sin(θn)
            else
                # Inside the layer: wall-tangent at the wall, the EDGE direction
                # at the edge. θwall = 0 on the plate, α on the ramp.
                θwall = (x <= L) ? 0.0 : α
                θ     = θe*su + θwall*(1.0 - su)
                u, v  = su*ue*cos(θ), su*ue*sin(θ)
                p     = pe        # BL approximation: p constant across the layer
            end
        end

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
        @printf("    corner shock IN THE STARTING FIELD: beta = %.3f deg (ramp %.1f deg), M2 = %.3f, p2/p1 = %.3f, rho2/rho1 = %.3f, T2 = %.1f K\n",
                rad2deg(obl.beta), rad2deg(α), obl.M2, obl.p21, obl.r21, obl.T21*T∞)
        @printf("      smeared over %.4e m = 2 x mesh.Delta_elem_s, normal to the shock; outer flow only (the layer keeps its profile)\n", obl_w)
        @printf("      it leaves through the OUTFLOW: reaches y = %.3f m above the contour at x = %.4f m, past x_end = %.4f m\n",
                DOM_H, x_shock_top, x_end)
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
