#---------------------------------------------------------------------------------
# Overrides, all optional, all read once. The mesh and the time step move
# TOGETHER (see RAMP_MESHES) because Delta_t is set by the wall-normal spacing:
# choosing a grid and keeping the other grid's Delta_t is how a run silently
# changes its Courant number instead of its resolution.
#
#   JEXPRESSO_RAMP_MESH  "coarse" (default) | "uniform"
#   JEXPRESSO_RAMP_DT    time step, overriding the per-mesh default
#   JEXPRESSO_RAMP_STEPS run this many TIME STEPS (converted with the selected
#                        mesh's Delta_t; the right knob for a diagnostic probe)
#   JEXPRESSO_RAMP_TEND  final time (default 2e-3, the paper's)
#   JEXPRESSO_RAMP_CMAX  DynSGS cap coefficient (default 0.1 -- 0.5 is MEASURED
#                        unstable here: viscous CFL 0.582, died at step 597)
#   JEXPRESSO_RAMP_HOLD  :dsgs_hold_steps (default 0 -- see the note; the hold holds
#                        nu at ZERO, so it is the wrong way round for this case)
#   JEXPRESSO_RAMP_CMIN  :dsgs_Cmin background viscosity floor (default 0.01)
#---------------------------------------------------------------------------------
_ramp_mesh() = String(lowercase(strip(get(ENV, "JEXPRESSO_RAMP_MESH", "coarse"))))
# Final time. JEXPRESSO_RAMP_STEPS is the one to reach for on a diagnostic run:
# it asks for a number of TIME STEPS and converts with the Delta_t of whichever
# mesh is selected, so "5000 steps" means the same amount of integration on either
# grid. Asking for a time instead means a probe silently runs 4x longer on the
# coarse grid than on the uniform one, which is the mesh/Delta_t coupling this
# deck already keeps in one place (RAMP_MESHES) leaking back out through tend.
# Every failure of this case so far has been inside the first few hundred steps,
# so a few thousand is a generous probe. STEPS wins over TEND if both are set.
_ramp_steps() = tryparse(Int, get(ENV, "JEXPRESSO_RAMP_STEPS", ""))
function _ramp_tend()
    n = _ramp_steps()
    n === nothing || return n*_ramp_dt()
    return something(tryparse(Float64, get(ENV, "JEXPRESSO_RAMP_TEND", "")), 2.0e-3)
end
_ramp_cmax() = something(tryparse(Float64, get(ENV, "JEXPRESSO_RAMP_CMAX", "")), 0.1)
_ramp_hold() = something(tryparse(Int,     get(ENV, "JEXPRESSO_RAMP_HOLD", "")), 0)
_ramp_cmin() = something(tryparse(Float64, get(ENV, "JEXPRESSO_RAMP_CMIN", "")), 0.01)

# mesh -> (file, Delta_t). Both grids are UNSTRETCHED (the stretching is what
# this fork exists to avoid, see the mesh block); they differ by 2x in the
# wall-normal spacing and ~2x in the streamwise, and the Delta_t beside each puts
# them at the SAME operating point:
#
#   grid              elements   dy        LGL gap    dt      CFL     diff.no(Cmax=.5)
#   uniform 269x401    107 869   1.496e-4  2.584e-5   1e-9    0.076   0.044
#   coarse  135x200     27 000   3.000e-4  5.180e-5   4e-9    0.151   0.087
#
# so the coarse grid is 4x fewer elements AND 4x fewer steps -- 16x cheaper per
# unit physical time -- at a Courant number still only half the production
# grid's headroom. Its cost is the boundary layer: delta_floor = 4 element
# heights = 1.2e-3 m against delta_ref = 1.38e-3 m at separation, so the layer is
# floor-dominated over the whole plate and the coarse grid is a STABILITY test,
# not a prediction of the separation bubble. initialize.jl prints that ratio and
# warns when the floor exceeds delta_ref.
if !@isdefined(RAMP_MESHES)
    const RAMP_MESHES = Dict(
        "coarse"  => ("ramp15_coarse.msh",  4.0e-9),
        "uniform" => ("ramp15_uniform.msh", 1.0e-9))
end

# Output times built from Delta_t: every 100 steps to step 2,000, every 1,000 to
# step 20,000, then every 25,000 -- the shape the front-loading note below asks
# for, expressed in STEPS so it survives a change of mesh or Delta_t.
function _ramp_outtimes(dt, tend)
    t = vcat(collect(0.0 : 100*dt : 2_000*dt),
             collect(2_100*dt : 1_000*dt : 20_000*dt),
             collect(25_000*dt : 25_000*dt : tend))
    return sort(unique(filter(x -> x <= tend, t)))
end

function _ramp_mesh_entry()
    k = _ramp_mesh()
    haskey(RAMP_MESHES, k) || error(string(" problems/CompEuler/rampCaoEtAl2021_M7: ",
        "JEXPRESSO_RAMP_MESH=\"", k, "\" is not one of ",
        join(sort(collect(keys(RAMP_MESHES))), ", "), "."))
    return RAMP_MESHES[k]
end
_ramp_gmsh() = string("./problems/CompEuler/rampCaoEtAl2021/", _ramp_mesh_entry()[1])
_ramp_dt()   = something(tryparse(Float64, get(ENV, "JEXPRESSO_RAMP_DT", "")), _ramp_mesh_entry()[2])

function user_inputs()

    inputs = Dict(
        #---------------------------------------------------------------------------
        #
        # 2D CompEuler + Navier-Stokes: Mach-7.7 hypersonic flow over a
        # 15-degree compression ramp with laminar separation.
        #
        # THIS DECK IS problems/CompEuler/rampCaoEtAl2021 PLUS THE THREE
        # THINGS THAT CAME OUT OF THE Mach-7 DEBUGGING (ffs_step_M7,
        # ffs_step_M7_round, shock_circle_M7).  The original is untouched
        # and is still the paper-faithful reference; run both if you want
        # the comparison.  What is different here, and nothing else:
        #
        #   (a) :flux_differencing => true with :volume_flux => ranocha().  The inviscid
        #       volume term becomes entropy-conservative flux differencing
        #       instead of the aliased collocation flux.  This is the
        #       stabilisation aimed at the actual M-squared mechanism --
        #       see the block at :flux_differencing below.
        #
        #   (b) :lpositivity => true.  A last-resort repair of rho and of
        #       the internal energy, applied to uaux once per RHS call
        #       (src/kernel/positivity/).  It is NOT a positivity-preserving
        #       scheme -- Zhang-Shu cannot be built on a continuous
        #       Galerkin space -- it is a floor that keeps one bad node from
        #       taking the run down, and it AUDITS ITSELF so you find out
        #       whether it ever fired and how much mass and energy it
        #       injected.  Read src/kernel/positivity/README.md before
        #       trusting a run it engaged on.
        #
        #   (c) ONE Mach number.  initialize.jl used to write 7.7 twice --
        #       once for the free stream and once, hardcoded, inside the
        #       recovery temperature of the starting profile.  It is
        #       const RAMP_MACH now, so a stepping-stone run at M = 7.0 is
        #       genuinely one line.
        #
        # And one deprecation fix: initialize.jl reads mesh.coords[dim,ip]
        # instead of the deprecated per-axis node arrays.
        #
        # WHAT IS DELIBERATELY UNCHANGED: every DynSGS setting.  :dsgs_sensor
        # stays "legacy", :dsgs_Cmax stays 0.1, :mu stays [1,1,1,1],
        # :ldsgs_nodal stays off.  Changing the sensor at the same time as
        # adding (a) and (b) would make the result unattributable, and that
        # mistake has already been made once in this debugging campaign.
        # If this deck survives longer than the original, (a) is why.
        #
        #   S. Cao, J. Hao, I. Klioutchnikov, H. Olivier, C.-Y. Wen,
        #   "Unsteady effects in a hypersonic compression ramp flow with
        #    laminar separation", J. Fluid Mech. 912, A3 (2021),
        #   doi:10.1017/jfm.2020.1093
        #
        # Flat plate L = 100 mm with a sharp leading edge, then a 15-degree
        # ramp also 100 mm long; M = 7.7, Re_L = 4.2e5, T_inf = 125 K,
        # p_inf = 760 Pa, isothermal wall at 293 K (Table 1, shock tunnel
        # TH2).  See initialize.jl for the conditions and ramp15.geo for
        # the grid.
        #
        # This is the x-y flow of the paper: the base flow its 3D DNS is
        # started from (Section 2.3) and the one its global stability
        # analysis linearises about (Section 3.2).  The ramp-induced
        # pressure rise separates the laminar boundary layer at x/L = 0.59
        # and it reattaches at x/L = 1.26, with a separation shock, a
        # reattachment shock and their interaction above the bubble.  The
        # streaks and the low-frequency unsteadiness of the paper are the
        # 3D instability of this flow and cannot appear here.
        #
        # THREE DECISIONS, all forced by that description:
        #
        # (1) :energy_equation => "energy".  Slot 4 is rho*E, not rho*theta.
        #     theta is an entropy variable: conserved across a contact, NOT
        #     across a shock, so the Euler-theta system carries the wrong
        #     speed for the separation and reattachment shocks no matter
        #     how it is stabilized.
        #
        # (2) :visc_model => DSGS().  Residual-based artificial viscosity as
        #     shock capturing (Nazarov & Hoffman, IJNMF 71:339-357, 2013,
        #     eq. 3.4-3.7): the coefficient is proportional to the local
        #     residual of the conservation laws, so it appears at the shocks
        #     and stays near zero over the smooth 90% of the field.  A
        #     constant coefficient large enough to hold a Mach-7.7 shock
        #     would drown the boundary layer this case exists to resolve.
        #     This is the same choice, and the same total-energy branch, as
        #     problems/CompEuler/ffs_step.
        #
        # (3) :lsutherland => true.  DynSGS is a SENSOR, so it vanishes
        #     exactly where the physics of this case lives: the laminar
        #     boundary layer is smooth and well resolved.  Without a
        #     molecular viscosity there is no boundary layer, no separation
        #     and no bubble — the case degenerates into inviscid flow over a
        #     ramp.  The flag adds mu(T) of Sutherland's law at every node
        #     on top of DynSGS (rhs.jl, _viscous_rhs_el_2d_dsgs!); the 2D
        #     assembly it feeds is the real Navier-Stokes viscous operator,
        #     deviatoric stress tensor + viscous work + Fourier conduction.
        #     The air constants below reproduce the paper's Reynolds number
        #     from its own p, T and u to within 0.5% — see the note in
        #     initialize.jl.
        #---------------------------------------------------------------------------
        #
        # TIME INTEGRATOR.  Explicit, and it should stay explicit.
        #
        # WHY NOT IMEX / HEVI.  The grid is anisotropic -- hx/hy reaches 23
        # at the wall -- so a directionally-split integrator looks
        # attractive.  The CFL is NOT anisotropic, and that is what
        # matters.  Swept over all 16,140 elements against a modelled
        # compressible laminar profile (Crocco-Busemann temperature,
        # Pohlhausen velocity, calibrated to the paper's delta = 1.38 mm
        # at separation):
        #
        #   streamwise only   (|u|+c)/dx      ->  dt = 1.77e-8 s
        #   wall-normal only  (|v|+c)/dy      ->  dt = 1.79e-8 s      ratio 0.99
        #   fully explicit    both            ->  dt = 1.27e-8 s
        #   y taken implicit  (HEVI-like)     ->  dt = 1.77e-8 s      1.40x
        #
        # The two anisotropies cancel.  Where dy is smallest (7.98e-6 m at
        # the wall) the wave speed is smallest too -- no slip pins u = 0 and
        # the isothermal wall pins T = 293 K, so |u|+c = 343 m/s.  Where the
        # wave speed is largest (|u|+c ~ 2000 m/s at the boundary-layer edge
        # and in the free stream) the wall-normal mesh has already stretched
        # past 2.5e-5 m.  A vertical implicit solve would buy 1.40x and cost
        # more than that per stage.
        #
        # The second reason is independent of the grid: at M = 7.7 the
        # ACOUSTICS ARE THE SLOW WAVES.  c/u = 0.13, so advection is the
        # fast part.  HEVI and IMEX in atmospheric codes take the pressure
        # terms implicitly precisely because M << 1 there makes sound the
        # fast, uninteresting wave; here that split removes the small
        # eigenvalue and leaves the large one explicit.  (src/kernel/
        # operators/imex.jl splits exactly that pressure Jacobian, has no
        # directional form, and is not wired to any live case.)
        #
        # WHY CarpenterKennedy2N54.  It is what the total-energy DynSGS path
        # is calibrated against -- ffs_step's :μ sweep was measured with this
        # stage layout, and with :dsgs_sensor => "legacy" the sensor takes a
        # BDF2 of the stage state at EVERY stage, so the stage layout is part
        # of the effective viscosity.  SSPRK54 trades imaginary-axis
        # stability for the SSP property, which is worth nothing here: DynSGS
        # is the shock capturing, not a TVD limiter.  If you want to
        # experiment, RDPK3SpFSAL49 is the one to try (built for compressible
        # DG, better stability per RHS call) -- but re-check the shocks, not
        # just that it runs.
        #
        # DO NOT set :ode_adaptive_solver => true.  params.Δt is the deck
        # constant (params_setup.jl:299), and DynSGS reads it twice: the
        # BDF2 weights are built on h = params.Δt and the once-per-step
        # history gate fires on time - thist >= 0.999*params.Δt (rhs.jl).
        # An integrator changing dt underneath that desynchronises the
        # sensor from the step it is supposed to measure, silently.
        #
        :ode_solver           => CarpenterKennedy2N54(),
        :tinit                => 0.0,
        # 2.0e-3 s is t*u_inf/L = 34.5, about 17 flow-throughs of the
        # 197 mm domain.  The paper's 3D field is fully developed by
        # t*u_inf/L = 60 (Section 2.4), but that clock starts AFTER the 2D
        # solution has converged; the 2D bubble itself settles in well
        # under half of it.  Watch the separation and reattachment points
        # in the output and extend with :lrestart if they are still moving.
        :tend                 => _ramp_tend(),
        :lrestart             => false,
        :restart_time         => 0.0,
        #
        # TIME STEP.  Explicit, and the binding constraint is VISCOUS, not
        # advective -- the same lesson ffs_step's deck records ("DynSGS
        # saturates its own mu_max bound ... mu*dt/(rho*dx^2) is already
        # 0.22"), and getting it backwards here is what made the first
        # version of this deck blow up.
        #
        # THE MECHANISM.  DynSGS bounds its coefficient by the first-order
        # upwind viscosity, nu_cap = Cmax * Delem * (|u| + c).  Delem is the
        # SHORTEST element side (mesh.jl, compute_element_size!), but the
        # diffusion is resolved on the LGL spacing, which at nop = 4 is only
        # 0.17267 of it.  So wherever the sensor saturates, the diffusion
        # number it implies is
        #
        #     nu_cap*dt/dy_LGL^2 = (Cmax/0.17267^2) * (|u|+c)*dt/Delem
        #
        # i.e. 5.8*Cmax times the advective CFL at the same node.  At the
        # default Cmax = 0.5 that is 2.9x, and the viscous limit binds by a
        # factor of a few everywhere the shocks live.  THIS is where the
        # grid anisotropy bites -- not in the advective CFL, which the note
        # below the integrator shows is isotropic to 1%.
        #
        # :dsgs_Cmax => 0.1 (set under the DynSGS block) is the answer to
        # the 5.8: Nazarov's cap is meant to be the first-order upwind
        # viscosity at the NODAL spacing, and using Delem with Cmax = 0.5
        # overestimates it by exactly that factor on an LGL grid.  ffs_step
        # keeps 0.5 because its grid is isotropic and it simply accepts the
        # small dt; this grid cannot afford to.
        #
        # WHAT BINDS NOW.  With Cmax = 0.1 and the upstream strip removed
        # (see the mesh block), at a diffusion number of 0.22:
        #
        #   where                   Delem      |u|+c    nu_cap     dt
        #   leading-edge column     4.62e-5   1950     9.0e-3    1.6e-9
        #   mid-boundary-layer      1.48e-4   2094     3.1e-2    4.6e-9
        #   first wall element      4.62e-5    343     1.6e-3    8.9e-9
        #   top of the domain       4.53e-3   1950     8.8e-1    1.5e-7
        #
        # so ~1.6e-9, set by the leading edge, where the inflow holds the
        # free stream right down onto the wall-clustered mesh.  The
        # advective limit is 2.0e-8 (CFL = 1), so it is NOT what sets dt.
        #
        # 1.0e-9 is that with room to spare.  It is MEASURED, not derived:
        # 5.0e-9 died at step 3 and 1.0e-9 ran 304 steps before dying at the
        # strip, which is the cell this deck no longer has.
        #
        # CORRECTION TO THE ANALYSIS ABOVE, and it changes both Cmax and Delta_t.
        #
        # The formula this block uses, nu_cap = Cmax*Delem*(|u|+c), is NOT what the
        # kernel computes. _dsgs_2d_energy! (SGS.jl) caps on
        #
        #     h = Delem[ie]/ngl        and    mu_cap = Cmax * h * rho_max * w_max
        #
        # i.e. Delem ALREADY divided by the polynomial count, and a DYNAMIC cap, so
        # rho cancels in the parabolic limit and the kinematic cap is
        # Cmax*(Delem/5)*(|u|+c) -- FIVE TIMES SMALLER than the block above assumes.
        # Verified against SGS.jl, and it is the same misreading that the sibling
        # problems/MHD/astroJetWuShu2018 ran into from the other direction.
        #
        # So the "5.8*Cmax times the advective CFL" above is really 5.8/5 = 1.16
        # times it, and the table of dt values is 5x too conservative. Measured
        # against the kernel's own numbers, on the uniform grid at dt = 1e-9:
        #
        #   Cmax   diffusion number     advective CFL
        #   0.1    0.0087               0.0755
        #   0.5    0.0437               0.0755
        #
        # Cmax = 0.5 -- Nazarov's parameter-free value -- costs a diffusion number
        # of 0.044, not the ~2 the old factor implied. The cap was given up for
        # nothing, on a case whose whole difficulty is that it has too little
        # dissipation at a singularity. It is restored below.
        #
        # ON Delta_t. The measured ladder ("5.0e-9 died at step 3 and 1.0e-9 ran
        # 304 steps") was taken against a starting field that was ILLEGAL at the
        # inflow plane -- see initialize.jl's ramp_inlet_state note -- and a death
        # at step 3 at CFL 0.19 is not a Courant violation, it is that datum. So
        # the ladder has to be re-measured now, and the per-mesh defaults in
        # RAMP_MESHES are deliberately conservative (CFL 0.08 and 0.15) so that
        # the first run after the inlet fix tests the inlet fix and nothing else.
        # The headroom, once it survives: CFL 0.30 is dt = 4e-9 on the uniform
        # grid and 8e-9 on the coarse one, which is 500k and 250k steps for the
        # full tend instead of 2,000,000.
        :Δt                   => _ramp_dt(),
        # OUTPUT CADENCE IS FRONT-LOADED, and that is deliberate.
        # (0:2.5e-5:2.0e-3) put the first output after t = 0 at t = 2.5e-5,
        # which at :Δt => 1e-9 is 25,000 steps -- and the positivity repair
        # on this case engages at RHS call 437 (~step 88) and is already
        # unbounded by step 1,000.  The whole failure therefore happened
        # between the initial condition and the first frame: there was
        # nothing to look at.  The first block below writes every 100 steps
        # so the leading-edge/wall region can be watched degrade frame by
        # frame; the tail is the original cadence for a run that survives.
        # ~117 frames in total, so this costs disk, not wall clock.
        #
        # The cadence is now built FROM Delta_t, so "every 100 steps" stays every
        # 100 steps when the mesh (and with it Delta_t) changes. Hard-coded times
        # would have become every 25 steps on the coarse grid's 4e-9 -- 4x the
        # frames for no reason -- and every 400 on a grid four times finer, which
        # is how the first version of this deck came to have no frame at all
        # before the failure.
        :diagnostics_at_times => _ramp_outtimes(_ramp_dt(), _ramp_tend()),
        # Wall-clock note, not a setting: 2.0e-3 s at 1e-9 is 2,000,000
        # steps on 16,140 elements, about 380 core-hours (see README).
        # A long silence between the CFL/VTK lines is the run working, not a
        # hang; :lstep_heartbeat => true turns on a per-step trace.
        :lsource              => false,
        :SOL_VARS_TYPE        => TOTAL(),
        #---------------------------------------------------------------------------
        # Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes  => "lgl",
        :nop                  => 4,               # ramp15.geo is sized for this
        #---------------------------------------------------------------------------
        # Physical parameters / constants
        #---------------------------------------------------------------------------
        :energy_equation      => "energy",        # slot 4 is rho*E — see note (1)
        :lvisc                => true,
        #
        # Molecular viscosity — note (3).  Standard air Sutherland
        # constants; mu(125 K) = 8.656e-6 Pa.s, which with the paper's
        # p_inf, T_inf, u_inf and L gives Re_L = 4.22e5 against its 4.2e5.
        #
        :lsutherland          => true,
        :sutherland_muref     => 1.716e-5,        # Pa.s
        :sutherland_Tref      => 273.15,          # K
        :sutherland_S         => 110.4,           # K
        :Pr_lam               => 0.71,            # molecular Pr (Section 2.1)
        #---------------------------------------------------------------------------
        # (a) KINETIC-ENERGY / ENTROPY-CONSERVATIVE FLUX DIFFERENCING.
        #
        # With :flux_differencing the inviscid volume term is not assembled from the
        # pointwise flux in user_flux.jl.  _expansion_inviscid_flux_differencing! (rhs.jl)
        # builds it from SYMMETRIC TWO-POINT fluxes instead; the per-node
        # auxiliary state (user_fluxaux!) and the two-point fluxes
        # (flux_turbo) are in src/kernel/operators/volume_fluxes_2d.jl.
        #
        # WHY THIS AND NOT MORE VISCOSITY.  A collocation CG/SEM integrates
        # the nonlinear flux with the same LGL rule it interpolates on, so
        # the flux is ALIASED: energy goes into the grid-scale modes and CG
        # has nothing to take it back out.  At hypersonic Mach that is not a
        # cosmetic error, because
        #
        #     p = (gamma-1)(rhoE - rho|u|^2/2)
        #
        # is a difference of two nearly equal numbers: a relative error in
        # rhoE or rho u comes out of that subtraction amplified by
        #
        #     (gamma-1) rhoE/p = 1 + gamma(gamma-1) M^2/2
        #
        # which is 3.5 at M = 3 and 17.5 at M = 7.7.  The same aliasing
        # error buys five times the pressure error here, the pressure drives
        # the momentum flux, and the loop closes.  Flux differencing with an
        # EC two-point flux removes that transfer BY CONSTRUCTION, which is
        # the term this failure is made of -- artificial viscosity only
        # damps the symptom, and enough of it to hold a Mach-7.7 shock also
        # drowns the boundary layer this case exists to resolve.
        #
        # ranocha() is entropy conservative and is the default.
        # kennedy_gruber() is kinetic-energy preserving only.
        # central_euler() is the plain central flux written in
        # flux-differencing form: it is the CONTROL -- if the case behaves
        # the same under it as under ranocha(), the two-point machinery is
        # not what is helping and the diagnosis is somewhere else.
        #---------------------------------------------------------------------------
        :flux_differencing    => true,
        :volume_flux          => ranocha(),
        # Floor on ρ and p in the flux-differencing aux state (see
        # volume_fluxes_2d.jl). ranocha() takes log(ρ) and log(p), so a single
        # node at p <= 0 in the startup transient (p = -0.296 Pa against 5 Pa,
        # measured on shock_circle_M7) throws a DomainError inside the RHS.
        # 1e-14 is far below any physical ρ or p here, so it only acts on
        # states that have already left the realizable set.
        :fluxaux_floor        => 1.0e-14,
        #---------------------------------------------------------------------------
        # (b) POSITIVITY REPAIR.  src/kernel/positivity/, applied to uaux
        # once per RHS call, after the filter and before the fluxes are
        # taken.  What it does, exactly:
        #
        #   rho < rho_min            -> rho := rho_min
        #   rhoE - ke < e_min        -> scale the MOMENTUM by
        #                               theta = sqrt(max((rhoE - e_min)/ke, 0))
        #                               leaving rhoE untouched, so energy is
        #                               conserved and only kinetic energy is
        #                               moved into internal energy.  Only if
        #                               ke is already ~0 does it instead
        #                               raise rhoE, which is the one branch
        #                               that injects energy.
        #
        # It is a REPAIR, not a preserving scheme.  The CG-native answer is
        # invariant-domain preservation with convex limiting
        # (Guermond-Popov-Tomas); this is the floor that keeps a single bad
        # node from ending a 2,000,000-step run, and its value is as much
        # diagnostic as numerical -- it prints how many node-visits it
        # repaired out of how many RHS calls, how much mass and energy that
        # injected, the smallest rho and p it saw, and where and when the
        # FIRST repair happened.  That report is MPI-collective (summed over
        # all ranks) and goes to stdout.
        #
        # Floors are 1e-6 of the free stream: rho_inf = 760/(287*125) =
        # 2.1185e-2 kg/m3 and p_inf = 760 Pa.  Both are far below anything
        # physical in this flow -- the coldest state in the domain is the
        # isothermal wall, rho = p_inf/(R*293) = 9.04e-3, and every shock
        # here RAISES p -- so the floors engage only on a state that has
        # already left the realizable set.
        #
        # IF THE REPORT SHOWS REPAIRS AWAY FROM THE FIRST FEW STARTUP STEPS,
        # THE RUN IS WRONG.  Do not raise the floors to make the message go
        # away; the message is the finding.
        #---------------------------------------------------------------------------
        :lpositivity          => true,
        :positivity_rho_min   => 2.1e-8,          # 1e-6 * rho_inf
        :positivity_p_min     => 7.6e-4,          # 1e-6 * p_inf
        :positivity_report    => true,
        # Every 1000 RHS calls the ranks reduce their counters and rank 0
        # prints if anything fired.  It is a collective, so every rank must
        # reach it: the trigger is the CALL COUNT, which is identical on all
        # ranks, never the repair count, which is not.
        # Every 200 RHS calls (= 40 steps), not 1000: the report is SILENT
        # when nothing was repaired, so a fine cadence costs nothing on a
        # healthy run and is the difference between seeing the engagement
        # curve and seeing four points on it.
        :positivity_report_every => 200,
        #
        # Shock capturing — note (2).
        #
        # :dsgs_sensor "legacy" is the sensor the total-energy DynSGS path
        # was validated with on ffs_step (the assembled RHS against a fixed
        # BDF2 of the stage state, in effect a |dq/dt| sensor); "residual",
        # the default, is the element-wise strong residual, DSGS.md 1.2.
        :visc_model           => DSGS(),
        :dsgs_sensor          => "legacy",
        # Per-equation multiplier on the DynSGS coefficient.  The method is
        # parameter-free, so 1.0 is the papers' own setting and it is what
        # this case starts from — unlike ffs_step, which needed x4 on the
        # momentum and energy slots, here those slots also carry the
        # physical mu and an over-large artificial part would show up
        # directly in the wall heat flux, the quantity being measured.
        #
        # Slot 1 is NOT zero: the total-energy DynSGS carries the density
        # diffusion beta*grad(rho) of eq. (3.3), and it is what keeps the
        # density jump across the leading-edge and separation shocks from
        # ringing.  Turning it off is the single most destabilising change
        # measured on ffs_step.
        #
        # If the shocks still ring, raise slots 2-4 together (ffs_step's
        # note applies: dissipation only helps when :Δt is cut to match),
        # and check the wall Stanton number afterwards — an artificial
        # conductivity that reaches the wall falsifies figure 3(c).
        :μ                    => [1.0, 1.0, 1.0, 1.0],
        # Cap on the DynSGS coefficient, nu_cap = Cmax*Delem*(|u|+c).  The
        # default 0.5 is Nazarov's, for a grid whose Delem IS the nodal
        # spacing; on an LGL grid at nop = 4 the nodal spacing is 0.17267
        # of Delem, so 0.5 overestimates the intended first-order-upwind
        # bound by 5.8x and the viscous CFL it implies is 2.9x tighter than
        # the advective one. 0.1 restores the intended magnitude and buys
        # 5x in :Δt. It lowers the CAP only -- the residual coefficient
        # itself is untouched, so this is a bound on how much artificial
        # dissipation the sensor may apply, not a change to the sensor.
        # IT WAS RAISED TO NAZAROV'S 0.5 AND THAT KILLED THE CASE. Measured on the
        # coarse grid at dt = 4e-9: viscous CFL 0.582 (max nu = 0.390 m2/s), over
        # the ~0.4 an explicit 2D step carries, with max c implying T = 4401 K
        # against T_aw = 1374 K by step 500. It died at step 597.
        #
        # The argument for 0.5 held that the kernel caps on Delem/ngl rather than
        # Delem, so the Delta_t block's factor 5.8 was really 1.16. The Delem/ngl
        # part is right (h/dx_min = 1.1583 here). What it dropped is that the cap
        #
        #     mu_cap = Cmax * h * rho_max|K * w_max|K
        #
        # is a DYNAMIC viscosity, and rho does NOT cancel: the nu = mu/rho the
        # integrator feels acts where rho is SMALLEST, so it is amplified by
        # rho_max/rho, which this case's 125 K -> 1374 K wall swing makes ~3.5.
        # And w_max = |u| + sqrt(gamma*T) with T the cv = 1 SCALED internal energy,
        # so sqrt(gamma*T) = c/sqrt(gamma-1) = 1.581*c, not c. Product 6.39x, which
        # reproduces the measured ratio exactly. So 5.8*Cmax was close and
        # 1.1583*Cmax was not.
        #
        # Hence 0.1. Nazarov's parameter-free 0.5 is not available on a cold-wall
        # hypersonic case with an explicit integrator at this dt.
        #
        # JEXPRESSO_RAMP_CMAX overrides. If a run survives and the shocks look
        # over-damped, lower it. To tell WHICH term binds, compare the CFL block's
        # "max nu" against Cmax*(Delem/ngl)*(rho_max/rho)*(|u| + 1.581*c) -- NOT
        # against Cmax*(Delem/ngl)*(|u|+c), which is what the superseded note said
        # and which reads 6.4x low. That line is already MPI-reduced and printed by
        # rank 0, so it needs no debug flag. If max nu is BELOW the cap, :dsgs_CR
        # is the binding one instead and raising this does nothing.
        :dsgs_Cmax            => _ramp_cmax(),
        # STARTUP HOLD OFF, for the reason problems/CompEuler/ffs_step turns it off
        # and measures: that deck "runs this case to t = 8e-3; with the hold on it
        # dies at 1.46e-3, in that corner". The hold exists because on SMOOTH data
        # the BDF2 seeded from the initial condition makes the residual the whole
        # flux divergence, so the sensor reads a resolved field as unresolved and
        # pins nu at its cap on step one. This initial condition is not that: a
        # Mach-7.7 stream against a cold no-slip wall has its most violent steps
        # FIRST, at the leading edge, and holding nu at zero through them
        # integrates exactly the steps that need dissipation with none at all.
        #
        # It was at the kernel default of 2 here, which is 10 RHS calls -- and the
        # positivity repair on this case engages at RHS call 437, so the hold is
        # not what killed it. It is off because it costs nothing and because every
        # measurement on this family says off.
        :dsgs_hold_steps      => _ramp_hold(),
        #
        # :dsgs_Cmin -- A BACKGROUND VISCOSITY FLOOR, and the right way round.
        #
        # SGS.jl:1500 computes mu_fl = Cmin*h*rho_max*w_max and takes
        # mu = max(mu_fl, min(mu_cap, mu_res)), so the floor applies even when the
        # residual sensor sees nothing. That is exactly the gap this case falls
        # into: the sensor is seeded from the initial condition and needs a
        # developed gradient before it reports one, while a Mach-7.7 stream over a
        # cold wall has its most violent steps FIRST. The startup hold is the
        # opposite instrument -- it holds nu at ZERO (rhs.jl:220) -- which is why
        # it stays 0 here and why turning it up would make this worse.
        #
        # 0.01 is a tenth of :dsgs_Cmax, so the floor costs a viscous CFL of about
        # 0.002 on the coarse grid at dt = 4e-9: negligible against the ~0.4 an
        # explicit 2D step carries, but not zero on step one.
        :dsgs_Cmin            => _ramp_cmin(),
        # Made EXPLICIT here, not because the values change -- both are the
        # kernel defaults -- but because they are the two DynSGS knobs that
        # were got wrong during the Mach-7 debugging and a reader of this
        # deck should not have to go look them up.
        #
        # :dsgs_norms => "domain" normalises the residual by norms taken over
        # the WHOLE domain, so the viscosity does not depend on how many MPI
        # ranks the run uses.  "rank" makes the answer partition-dependent.
        #
        # :ldsgs_nodal => false is the elementwise DynSGS kernel.  The
        # nodal kernel reads the ASSEMBLED residual, which vanishes on an
        # under-resolved solution exactly as it does on a resolved one
        # (DSGS.md 1.2) -- so :ldsgs_nodal => true together with
        # :dsgs_sensor => "residual" is a BLIND sensor, and on
        # shock_circle_M7 that pairing was measured as a 17x regression
        # (231 steps against 3969).  Paired with "legacy", which is what
        # this deck runs, the nodal form is legitimate and it is the knob
        # worth trying next if this deck still needs more -- change it
        # ALONE, and only after (a) has been scored against the original.
        :dsgs_norms           => "domain",
        :ldsgs_nodal          => false,
        # Artificial Prandtl number P of eq. (3.7): kappa = P/(gamma-1)*mu.
        # Nazarov & Hoffman use P ~ 0.1.  This is NOT :Pr_lam above; the
        # two coefficients are added on the same slot and are separately
        # meaningful.
        :Pr                   => 0.1,
        #---------------------------------------------------------------------------
        # Mesh
        #
        # ramp15.msh is a two-block transfinite quad mesh of the ramp,
        # 269 x 60 elements, which at :nop => 4 is 1077 x 241 LGL points —
        # case G1 of Section 2.2 (1080 x 240), the coarser of the paper's
        # two grids in x and y.  Wall spacing 7.98e-6 m against its 8e-6 m.
        #
        # NO UPSTREAM STRIP.  Section 2.3 puts 20 points in 1 mm ahead of
        # the leading edge; this deck does not, and the 269 streamwise
        # elements are spent on the body instead (137 plate + 132 ramp).
        # The strip was the worst cell on the grid: conforming blocks force
        # it to carry the wall-clustered dy = 8e-6 m while its lower
        # boundary is a symmetry line, so it has no boundary layer and runs
        # the full 1726 m/s at the finest wall-normal spacing in the domain.
        # Measured: with the strip the case died at step 304 at exactly that
        # node. The cost is that the leading-edge singularity now sits on
        # the inflow plane, which is what Section 2.3 used the strip to
        # avoid; user_bc.jl gives that node to the wall.
        #
        # Regenerate with `python3 generate_mesh.py` (no gmsh needed) or
        # `gmsh -2 ramp15.geo -o ramp15.msh`; both files carry the same
        # numbers.  To go to case G2 (1600 x 320) set NX_PLATE/NX_RAMP/NY
        # in generate_mesh.py — but the mesh refiner below is the cheaper
        # way to add resolution uniformly.
        #---------------------------------------------------------------------------
        :lread_gmsh           => true,
        # The meshes are NOT duplicated into this directory -- ramp15.msh and
        # ramp15_uniform.msh are 9.6 MB together and identical to the
        # originals, so this deck reads them from the case it was forked
        # from.  Regenerate them there (`python3 generate_mesh.py`).
        :gmsh_filename        => _ramp_gmsh(),
        #
        # DIAGNOSTIC GRID, no vertical stretching.  ramp15_uniform.msh is the
        # same geometry with a UNIFORM wall-normal distribution: 401 elements
        # over H, dy_wall = 2.58e-5 m, y+ = 1.00 (against 0.3 on G1).  Swap
        # the line above for
        #
        #   "./problems/CompEuler/rampCaoEtAl2021/ramp15_uniform.msh"
        #
        # It exists because the stretching is what breaks this case, and that
        # is measured, not suspected: a five-rung ladder from ffs_step showed
        # that ffs_step passes; this geometry and these Mach-7.7 conditions
        # pass on ffs_step's isotropic grid; this case passes on an
        # unstretched grid; and it fails with the free-slip wall, the
        # adiabatic wall and the isothermal wall alike on the stretched one.
        # Conditions, geometry and boundary conditions are therefore all
        # cleared, and dy_wall = 7.98e-6 m is the variable left standing.
        #
        # 269 x 401 = 107,869 elements, 6.7x the production grid, because a
        # uniform grid fine enough at the wall has to carry that spacing all
        # the way to H = 60 mm.  :Δt => 1.0e-9 runs it unchanged (the limits
        # relax by ~5x on this grid); up to ~4e-9 should hold.
        #
        # AND A COARSE ONE, which is the default (JEXPRESSO_RAMP_MESH=uniform for
        # the one above). ramp15_coarse.msh is the same geometry and the same
        # unstretched distribution at 135 x 200 = 27,000 elements, generated by the
        # same script:
        #
        #   python3 generate_mesh.py --nx-plate 69 --nx-ramp 66 --ny 200 --py 1.0 \
        #           -o ramp15_coarse.msh
        #
        # 4x fewer elements and, at the Delta_t paired with it in RAMP_MESHES, 4x
        # fewer steps: 16x cheaper per unit physical time, which is what makes this
        # case something one can iterate on at all. Every failure so far has been
        # in the first few hundred steps, so a short run on this grid tests the
        # thing in question; the uniform grid is for once it survives.
        #
        # What it costs: delta_floor is 4 element heights = 1.2e-3 m against
        # delta_ref = 1.38e-3 m at separation, so the boundary layer is
        # floor-dominated over the whole plate. The coarse grid is a STABILITY
        # test, not a prediction of the separation bubble. initialize.jl prints the
        # floor/ref ratio every run and warns if the floor exceeds delta_ref.
        #---------------------------------------------------------------------------
        # Plotting
        #---------------------------------------------------------------------------
        :outformat            => "vtk",
        :loverwrite_output    => true,
        :lwrite_initial       => true,
        :output_dir           => "./output",
        :loutput_pert         => false,           # plot the total state
        # Numerical schlieren from rho, computed at output times only
        # (kernel/physics/schlieren.jl).  Adds two point-data fields to the
        # VTU on top of :outvars —
        #   schlieren_grad_rho  |grad rho| [kg/m^4], quantitative
        #   schlieren           exp(-k|grad rho|/max|grad rho|), the picture
        # Colour "schlieren" with a REVERSED greyscale in ParaView for the
        # familiar dark-shock look.  This is the field that makes the
        # leading-edge shock, the separation shock, the reattachment shock
        # and the shear layer over the bubble visible at once, and it is
        # the direct counterpart of the experimental schlieren of Roghelia
        # et al. (2017b) that the paper is validated against.
        :lschlieren           => true,
        :schlieren_k          => 20.0,            # contrast; Hadjadj uses 10-100
        #---------------------------------------------------------------------------
        # Refinement.
        #
        # OFF: ramp15.msh already IS the paper's coarse grid (case G1), so
        # a level of initial refinement puts this case between G1 and G2 in
        # x-y at four times the cost.  Set :linitial_refine => true with
        # :init_refine_lvl => 1 to do exactly that — and remember to halve
        # :Δt with it, the advective limit scales with the element size.
        #---------------------------------------------------------------------------
        :linitial_refine      => false,
        :init_refine_lvl      => 1,
        :ladapt               => false,
        :lxy_partition => false,
    ) #Dict

    return inputs

end
