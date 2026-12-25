"""
A research software for the numerical solution of a system of an arbitrary number of conservation laws using continuous spectral elements. DISCLAIMER: this is WIP and only 2D is being maintained until parallelization is complete.

If you are interested in contributing, please get in touch.
[Simone Marras](mailto:smarras@njit.edu), [Yassine Tissaoui](mailto:yt277@njit.edu)
"""
module Jexpresso

using QuadGK
using MPI
# Initialise MPI when this file is evaluated as a real module body — i.e. the
# script form `julia src/Jexpresso.jl CompEuler theta`, where run.jl is included
# at the bottom and expects a live MPI.
#
# NOT while generating precompile output. A precompile worker that calls
# MPI.Init() also runs MPI.jl's atexit MPI_Finalize when it exits, and that
# finalize can fail and take the whole precompilation with it — MPICH on a
# machine with a VPN interface aborts there because libfabric selected the
# tunnel as its NIC:
#
#   Fatal error in internal_Finalize: Other MPI error
#   MPIDI_OFI_mpi_finalize_hook(861): flush_send(771): OFI call tsenddata
#   failed (default nic=utun7: No such file or directory
#
# Nothing in this module body needs an initialised MPI at precompile time. The
# opt-in @compile_workload at the bottom of this file goes through run.jl,
# which initialises MPI itself (and pins FI_PROVIDER first), so that path is
# unaffected. `using Jexpresso` from a cache never evaluates this body at all;
# those callers get MPI.Init() from run.jl / je_init_mpi_and_split_comm.
if ccall(:jl_generating_output, Cint, ()) == 0
    MPI.Init()
end
using KernelAbstractions
# PERF: the following five `using`s eagerly load big package binaries
# on every MPI rank (Revise ~150 MB, BenchmarkTools, SnoopCompile,
# UnicodePlots, Geodesy) and were not referenced anywhere in the source
# tree. Removed to cut the per-rank baseline. Re-add at the REPL if
# you need them interactively.
using Revise
# using BenchmarkTools
using Dates
using CSV, DataFrames
# PERF: removed `using DataStructures`, `using DelimitedFiles`,
# `using InternedStrings`, `using ElasticArrays` — none of these
# packages were actually referenced anywhere in src/. They each cost
# load time on every Julia start; re-add only when an actual user
# turns up.
using LoopVectorization
# using Geodesy
using LinearAlgebra
# PERF: `using LinearOperators` moved into _ensure_rt_loaded!() —
# the only call site is src/kernel/operators/Axb_rad_mpi.jl, which is
# part of the radiative-transfer code path.
using SpecialFunctions
using SparseArrays
using StaticArrays
using StaticArrays: SVector, MVector
using OrdinaryDiffEq
using OrdinaryDiffEq: solve
# using SnoopCompile  # incompatible with sysimage builds
using LinearSolve
using LinearSolve: solve
using SciMLBase: CallbackSet, DiscreteCallback,
                 ODEProblem, ODESolution, ODEFunction,
                 SplitODEProblem, FullSpecialize,
                 successful_retcode
# PERF: `using HDF5` moved into Jexpresso._ensure_hdf5_loaded!() —
# only `write_hdf5`/`read_hdf5` in src/io/write_output.jl reference
# h5* functions, and both call the loader before touching them. The
# local sentinel `HDF5()` (abstractTypes.jl) is just a dispatch tag
# and does not need the package.
import SciMLBase: get_du, get_tmp_cache, u_modified!,
                  AbstractODEIntegrator, init, step!, check_error,
                  get_proposed_dt, set_proposed_dt!,
                  terminate!, remake,
                  # solve! drives an already-`init`-ed integrator to the end of
                  # its tspan. Used by the two-phase pre-compilation pass in
                  # TimeIntegrators.jl, which splits `solve` into
                  # `init` + `step!` (phase 1) + `solve!` (phase 2).
                  # NOTE the LinearSolve call sites spell theirs
                  # `LinearSolve.solve!(...)` explicitly, so this bare name
                  # collides with nothing.
                  solve!
import ClimaParams as CP
import Thermodynamics as TD
import Thermodynamics.Parameters as TP

# PERF: the radiative-transfer dependency tree (RRTMGP + 11
# submodules, ClimaComms with its MPI-backend macro, NCDatasets) used
# to be `using`-d at the top of this file. They are
# only referenced from:
#
#   * src/kernel/mesh/phys_grid.jl :: compute_radiative_fluxes!(...)
#   * src/io/read_dp_scream.jl     :: read_atmospheric_data + helpers
#   * src/kernel/operators/Axb_rad_mpi.jl :: LinearOperators
#
# All three are gated by `inputs[:lRT_problem]` (set in user_inputs.jl).
# city2d and every other non-RT case pays the load cost for nothing.
#
# Defer to `_ensure_rt_loaded!()` (see bottom of this file) which is
# called from drivers.jl when an RT run is detected. Function bodies
# parse fine without the names in scope — Julia resolves them at first
# call, by which time the lazy loader will have run.
using Serialization

# PERF: UnicodePlots was only referenced from a commented-out
# `UnicodePlots.heatmap` debug call in Projection.jl. Removed from the
# eager load path — the import alone adds ~50 MB per rank.
# using UnicodePlots
using Printf

using Gridap
using Gridap.Arrays
using Gridap.Arrays: Table
using Gridap.Geometry
using Gridap.Fields
using Gridap.ReferenceFEs
using Gridap.CellData
using Gridap.Adaptivity
# PERF: `using Gridap.Geometry: GridMock` was unused (only re-imported
# in src/kernel/mesh/Geom.jl, never referenced). Removed.
using GridapDistributed
using PartitionedArrays
using GridapGmsh

import Jansson_jll
using GridapP4est
using P4est_wrapper

using PrecompileTools
import Preferences   # the coupled precompile workload's case (bottom of this file)


TInt   = Int64
# JEXPRESSO_PREC=32 selects single precision for the whole solve (default 64).
# Everything downstream keys off TFloat, including the device-layer annotations
# genericised for this switch (schur_gpu/schur_dev/rhs_device/schur_gpu_ncx/schur_kernel).
const TFloat = get(ENV, "JEXPRESSO_PREC", "64") == "32" ? Float32 : Float64
# JEXPRESSO_PREC_SOLVE=32 (mixed precision): the state, the explicit RHS and the physics stay
# in TFloat, while the implicit Schur solve (matvec, Krylov vectors, element kernels) runs in
# TSolve.  The solve is ~46% of a step and is pure linear algebra, i.e. the one place where the
# 64x FP32:FP64 rate of a GA102 card is usable; the tolerance-sensitive numerics (saturation
# adjustment, positivity repair) stay in TFloat.
const TSolve = get(ENV, "JEXPRESSO_PREC_SOLVE", "64") == "32" ? Float32 : TFloat
cpu    = true

using DocStringExtensions
using Profile          # take_heap_snapshot, for the JEXPRESSO_HEAP_SNAP probe

include(joinpath( "..", "problems", "AbstractEquations.jl"))

include(joinpath( "macros", "je_macros.jl"))

include(joinpath( "auxiliary", "timing.jl"))

include(joinpath( "kernel", "abstractTypes.jl"))

include(joinpath( "kernel", "mesh", "meshStructs.jl"))

include(joinpath( "kernel", "elementLearningStructs.jl"))

include(joinpath( "kernel", "globalStructs.jl"))

include(joinpath( "kernel", "ArtificialViscosity","viscousStructs.jl"))

include(joinpath( "kernel", "ArtificialViscosity","Wall_model.jl"))

include(joinpath( "kernel", "coupling", "couplingStructs.jl"))

include(joinpath( "kernel", "physics", "microphysicsStructs.jl"))

include(joinpath( "kernel", "physics", "microphysics.jl"))

include(joinpath( "kernel", "physics", "saturation.jl"))

include(joinpath( "kernel", "physics", "soundSpeed.jl"))
include(joinpath( "kernel", "physics", "schlieren.jl"))

include(joinpath( "kernel", "physics", "globalConstantsPhysics.jl"))

include(joinpath( "kernel", "physics", "constitutiveLaw.jl"))

include(joinpath( "kernel", "physics", "large_scale.jl"))

include(joinpath( "kernel", "physics", "largescaleStructs.jl"))

include(joinpath( "kernel", "physics", "turbul.jl"))

include(joinpath( "kernel", "physics", "sgsStructs.jl"))

include(joinpath( "kernel", "physics", "SGS.jl"))

# Node-wise realizability repair for the compressible Euler state. Own module,
# own directory: Positivity.jl is self-contained numerics with no Jexpresso
# dependency, positivity_driver.jl is the adapter. OFF unless a deck sets
# :lpositivity => true. See src/kernel/positivity/README.md.
include(joinpath( "kernel", "positivity", "Positivity.jl"))
include(joinpath( "kernel", "positivity", "positivity_driver.jl"))

include(joinpath( "kernel", "physics", "CM_MOST.jl"))
include(joinpath( "kernel", "physics", "uv_nudging.jl"))

include(joinpath( "kernel", "physics", "atmos_to_rad.jl"))

include(joinpath( "kernel", "physics", "shortwave_rad.jl"))

include(joinpath( "kernel", "physics", "longwave_rad.jl"))

include(joinpath( "kernel", "physics", "radiative_heating.jl"))

include(joinpath( "kernel", "physics", "optical_depth_integral.jl"))

include(joinpath( "kernel", "mesh", "Geom.jl"))

include(joinpath( "kernel", "mesh", "mesh.jl"))

include(joinpath( "kernel", "mesh", "extra_mesh_spatial_amr.jl"))

include(joinpath( "kernel", "mesh", "pole_handling.jl"))

# High-order grid on a CLOSED spherical shell (2D manifold embedded in 3D).
# Self-contained on purpose: the flat 2D reader in mesh.jl stores only (x,y).

# Cube-face -> sphere maps (gnomonic / equiangular / conformal) and the
# post-read node remap that switches a cubed-sphere grid from one to another.
include(joinpath( "kernel", "mesh", "cubed_sphere_maps.jl"))

# Metric terms of the 2D manifold + the diagonal mass matrix.
include(joinpath( "kernel", "mesh", "sphere_metrics.jl"))

include(joinpath( "kernel", "bases", "basis_structs.jl"))

include(joinpath( "kernel", "mesh", "metric_terms.jl"))

include(joinpath( "kernel", "infrastructure", "element_matrices.jl"))

include(joinpath( "kernel", "mesh", "phys_grid.jl"))

include(joinpath( "kernel", "infrastructure", "params_setup.jl"))

include(joinpath( "kernel", "infrastructure", "sem_setup.jl"))

include(joinpath( "kernel", "infrastructure", "Kopriva_functions.jl"))

include(joinpath( "kernel", "infrastructure", "convert_to_gpu.jl"))

include(joinpath( "kernel", "boundaryconditions", "surface_integral.jl"))

include(joinpath( "kernel", "boundaryconditions", "BCs.jl"))
include(joinpath( "kernel", "boundaryconditions", "bc_constraints.jl"))

include(joinpath( "kernel", "operators", "operators.jl"))

include(joinpath( "kernel", "operators", "dg_fluxes.jl"))
include(joinpath( "kernel", "operators", "fv.jl"))

include(joinpath( "kernel", "operators", "volume_fluxes_2d.jl"))

include(joinpath( "kernel", "operators", "volume_fluxes_3d.jl"))

include(joinpath( "kernel", "operators", "rhs.jl"))

# SEM right-hand side on the spherical shell (+ the modal filter).
include(joinpath( "kernel", "operators", "sphere_rhs.jl"))

# Stochastic small-scale forcing and large-scale dissipation on the shell
# (Scott & Polvani 2007). Needs St_sphere_params and the DSS helper from
# sphere_rhs.jl, so it is included straight after it.
include(joinpath( "kernel", "operators", "sphere_forcing.jl"))

include(joinpath( "kernel", "operators", "rhs_2point.jl"))

include(joinpath( "kernel", "operators", "rhs_gpu.jl"))

include(joinpath( "kernel", "operators", "rhs_laguerre_gpu.jl"))

include(joinpath( "kernel", "operators", "rhs_laguerre.jl"))

include(joinpath( "kernel", "operators", "filter.jl"))

# JEXPRESSO_FILTER_GPU=1: the whole per-step 3D ::TOTAL filter on the device
# (kernel/operators/filter_gpu_step.jl, included below once CUDA is loaded).  The
# implementation installs itself into FILTER_GPU_IMPL at load time; while that Ref is
# empty -- i.e. with the flag off, the default -- ark_step_filter! calls the host
# filter! exactly and only as before.
const FILTER_GPU      = Ref(get(ENV, "JEXPRESSO_FILTER_GPU", "0") == "1")
const FILTER_GPU_IMPL = Ref{Any}(nothing)       # (u, p, t; ladapt, repeat) -> Bool
const FILTER_GPU_STATE_IMPL = Ref{Any}(nothing) # (u_dev, p, t, dt; ladapt, repeat) -> Bool,
                                                # for JEXPRESSO_STATE_DEV=1 (state on the device)

#-----------------------------------------------------------------------------
# Split time integration: HEVI (vertically implicit), acoustic substepping,
# and IMEX3D (fully three-dimensional implicit acoustics).
#
# Order matters here only where one file names another's types in a method
# signature: columns.jl defines ColumnTopology/ColumnComm, operator.jl defines
# HEVIOperator, and both are referenced by factorize.jl. ark.jl is
# independent of all three -- it talks to the implicit operator only through
# the hooks `ark_hooks` resolves off `params` -- and hevi.jl / imex3d.jl tie
# them together. krylov.jl is self-contained and must precede imex3d.jl, which
# names GMRESWorkspace in a field type.
#-----------------------------------------------------------------------------
include(joinpath( "kernel", "solvers", "hevi", "columns.jl"))
include(joinpath( "kernel", "solvers", "hevi", "vdiffusion.jl"))
include(joinpath( "kernel", "solvers", "hevi", "operator.jl"))
include(joinpath( "kernel", "solvers", "hevi", "factorize.jl"))
include(joinpath( "kernel", "solvers", "hevi", "acoustic.jl"))
include(joinpath( "kernel", "solvers", "hevi", "ark.jl"))
include(joinpath( "kernel", "solvers", "hevi", "hevi.jl"))
include(joinpath( "kernel", "solvers", "hevi", "cfl_diagnostics.jl"))
include(joinpath( "io", "wall_watch.jl"))
include(joinpath( "kernel", "solvers", "hevi", "substep.jl"))
include(joinpath( "kernel", "solvers", "hevi", "krylov.jl"))
# precond_api.jl declares the three generic functions a stage-solve
# preconditioner answers and the `:imex_precond => :custom` build path. It names
# no concrete type, so it goes before the two files that add methods to it
# (schur_precond.jl, imex3d.jl) and before the two builders that call it
# (schur_stage.jl, imex3d.jl).
include(joinpath( "kernel", "solvers", "hevi", "precond_api.jl"))
include(joinpath( "kernel", "solvers", "hevi", "vprecond_algebraic.jl"))
# schur.jl builds its operator out of hevi_apply_A!, so it follows operator.jl;
# imex3d.jl is the only consumer, so it precedes that.
# schur_kernel.jl defines SchurKernel, which schur.jl names in a field type,
# so it precedes it.
include(joinpath( "kernel", "solvers", "hevi", "schur_kernel.jl"))
include(joinpath( "kernel", "solvers", "hevi", "schur.jl"))
# schur_precond.jl probes schur.jl's operator and factorises it with the
# machinery in factorize.jl / columns.jl, so it follows all three.
include(joinpath( "kernel", "solvers", "hevi", "schur_precond.jl"))
# schur_stage.jl is the production stage solve built on the two above; it
# names GMRESWorkspace, so it follows krylov.jl, and imex3d.jl consumes it.
include(joinpath( "kernel", "solvers", "hevi", "schur_stage.jl"))
# JEXPRESSO_SCHUR_GPU=1: the scalar Schur stage solve on a CUDA GPU (needs CUDA.jl in the env)
if get(ENV, "JEXPRESSO_SCHUR_GPU", "0") == "1"
    using CUDA
    include(joinpath( "kernel", "solvers", "hevi", "schur_gpu.jl"))
    # the same stage solve with both ends on the device (JEXPRESSO_STATE_DEV=1
    # in _ark_step_dev!); it reuses schur_gpu.jl's data, sweeps and GMRES, so it
    # must follow it
    include(joinpath( "kernel", "solvers", "hevi", "schur_dev.jl"))
    include(joinpath( "kernel", "solvers", "hevi", "dev_stage_test.jl"))
end
# JEXPRESSO_FILTER_GPU=1: the whole per-step 3D ::TOTAL filter on the device.  Independent
# of the Schur path: load CUDA here if nothing above did (the tree is run as a script, so
# this test is evaluated on every start and not baked into a precompile image).
if get(ENV, "JEXPRESSO_FILTER_GPU", "0") == "1"
    isdefined(@__MODULE__, :CUDA) || @eval using CUDA
    include(joinpath( "kernel", "operators", "filter_gpu_step.jl"))
end
include(joinpath( "kernel", "solvers", "hevi", "imex3d.jl"))

include(joinpath( "kernel", "solvers", "TimeIntegrators.jl"))

# Proper Orthogonal Decomposition and the reduced-order-model basis it builds.
# pod_core.jl is the decomposition itself and depends on nothing in Jexpresso;
# pod.jl is what samples a running case and writes the result out. Included
# BEFORE the time loop, which records snapshots through them.
include(joinpath( "kernel", "rom", "pod_core.jl"))
include(joinpath( "kernel", "rom", "pod.jl"))

# SSP-RK3 time loop for the spherical shell, with the Lagrange projection
# applied at every stage.
include(joinpath( "kernel", "solvers", "sphere_time_loop.jl"))

include(joinpath("kernel", "operators", "Axb_rad_mpi.jl"))

include(joinpath("kernel", "operators", "asm_preconditioner.jl"))

include(joinpath( "kernel", "solvers", "Axb.jl"))

include(joinpath("kernel", "operators", "build_rad.jl"))

include(joinpath( "kernel", "operators", "angular_comms.jl"))

include(joinpath( "kernel", "operators", "spatial_amr_cache.jl"))

include(joinpath( "kernel", "operators", "spatial_constraint_matrices.jl"))

include(joinpath( "kernel", "operators", "spatial_ghost_comms.jl"))

include(joinpath( "kernel", "operators", "extra_amr_matrices.jl"))

include(joinpath( "kernel", "operators", "element_refinement_tracking.jl"))

include(joinpath( "kernel", "operators", "debug_amr_parallel.jl"))

include(joinpath( "kernel", "operators", "mass_assembly_jacc.jl"))

include(joinpath( "kernel", "Adaptivity", "Projection.jl"))

include(joinpath( "kernel", "mpi", "mpi_communications.jl"))

include(joinpath( "io", "mod_inputs.jl"))

include(joinpath( "io", "les_statistics.jl"))
include(joinpath( "io", "les_projection.jl"))

include(joinpath( "io", "mod_print_io.jl"))

include(joinpath( "io", "write_output.jl"))

# Nodal fields on a pixel raster (flat and spherical), and the POD figures
# drawn on them.
# After write_output.jl, which is what brings Plots into the module (jeplots.jl).
include(joinpath( "io", "plotting", "mesh_raster.jl"))

include(joinpath( "io", "plotting", "pod_plots.jl"))

include(joinpath( "io", "diagnostics.jl"))

include(joinpath( "io", "Extract_topo.jl"))

include(joinpath( "io", "print_matrix.jl"))

include(joinpath( "io", "soundings.jl"))

include(joinpath( "io", "read_dp_scream.jl"))

include(joinpath( "io", "qn_profile.jl"))
include(joinpath( "io", "gigales_stats.jl"))

include(joinpath( "io", "crash_guard.jl"))

include(joinpath( "auxiliary", "auxiliary_functions.jl"))

include(joinpath( "auxiliary", "checks.jl"))

# Record of which case's user_*.jl files are currently loaded in this
# session (case dir + per-file mtimes). run.jl consults this to skip
# re-`include`ing them when the SAME case is re-run unchanged. Re-including
# redefines user_flux!/user_source!/… which invalidates the compiled rhs!,
# forcing the RHS + SciML integrator to recompile inside the warm-up on
# every run_case call (the ~30 s "Precompile warm-up" freeze on a re-run).
# Skipping the redundant include keeps an unchanged re-run launch-cost-only;
# switching cases or editing any user_*.jl bumps the check so changes still
# take effect.
#
# Must be defined before the script-mode auto-run include below, since
# run.jl (included at module-body time when invoked as a script) reads it.
const _LOADED_CASE_DIR  = Ref{String}("")
const _CASE_FILE_MTIMES = Dict{String,Float64}()

# The case the coupled precompile workload baked into this package image, as
# "eqs/eqs_case" ("" for none). Set by the workload at the bottom of this file
# and serialised with the image; run.jl compares it with a coupled launch.
const _COUPLED_PRECOMPILE_CASE = Ref{String}("")

# run.jl loads a case's files with this while a package image is being
# generated (a precompile workload). A plain include() records the file as a
# dependency of the image, so editing the case's user_inputs.jl would mark all
# of Jexpresso stale and rerun the whole workload at the next `using`. Loaded
# this way, an edited case file is just reloaded at run time, as in any
# session (run.jl compares mtimes).
function _include_untracked(path::AbstractString)
    tls  = task_local_storage()
    prev = get(tls, :SOURCE_PATH, nothing)
    tls[:SOURCE_PATH] = path    # as include() does, for includes inside the file
    try
        return Base.include_string(@__MODULE__, read(path, String), path)
    finally
        prev === nothing ? delete!(tls, :SOURCE_PATH) : (tls[:SOURCE_PATH] = prev)
    end
end

# The coupled precompile workload bakes its case's hooks (user_source!,
# user_flux!, initialize, …) into the package image, so they exist in every
# process that loads it. Another case's files replace only the hooks they
# define at exactly the same signature, and a baked hook at a more specific
# one still wins dispatch: 3dAlya's user_source!(…, ::CL, ::TOTAL) outranks
# kopriva's user_source!(…, ::CL, ::AbstractPert), and kopriva would run
# 3dAlya's source term. A baked method cannot be deleted (see the note in
# run.jl), so run.jl calls this after loading any other case: each baked method
# the case left in place is redefined, at its own signature, to `invoke` the
# method dispatch would pick without the baked ones. The compiler inlines the
# `invoke`, so a call costs the same as before. Returns how many methods it
# redirected.
const _BAKED_HOOK_REDIRECTS = Dict{Any,Tuple{Method,Any}}()  # baked signature => (redirecting method, signature it invokes)

function _redirect_baked_hooks!(case_dir::AbstractString)
    baked = _COUPLED_PRECOMPILE_CASE[]
    isempty(baked) && return 0
    baked_dir = joinpath(normpath(joinpath(dirname(@__DIR__), "problems", baked)), "")
    joinpath(normpath(case_dir), "") == baked_dir && return 0
    mod = @__MODULE__
    n   = 0
    for name in names(mod; all = true)
        startswith(string(name), '#') && continue     # keyword bodies, closures
        isdefined(mod, name) || continue
        f = getfield(mod, name)
        (f isa Function && parentmodule(f) === mod && nameof(f) === name) || continue
        ms = collect(methods(f))
        # Still the image's, or already redirected for an earlier case.
        baked_ms = filter(m -> startswith(normpath(string(m.file)), baked_dir) ||
                               get(_BAKED_HOOK_REDIRECTS, m.sig, (nothing,))[1] === m, ms)
        isempty(baked_ms) && continue
        others = filter(m -> !any(b -> b === m, baked_ms), ms)
        for mb in baked_ms
            # Without the baked methods, a call that reaches mb would go to the
            # most specific of the others whose signature covers mb's, if any.
            cover = filter(m -> mb.sig <: m.sig, others)
            i = findfirst(m -> all(c -> m.sig <: c.sig, cover), cover)
            i === nothing && continue
            to = cover[i].sig
            r  = get(_BAKED_HOOK_REDIRECTS, mb.sig, nothing)
            r !== nothing && r[1] === mb && r[2] == to && continue   # already goes there
            mr = _redirect_method!(f, mb, to)
            mr === nothing && continue
            _BAKED_HOOK_REDIRECTS[mb.sig] = (mr, to)
            n += 1
        end
    end
    return n
end

# Redefine method `mb` of `f`, at its own signature, as an `invoke` of the
# method of `f` at signature `to`. Returns the new method, or nothing for a
# signature with type parameters or a vararg, which this does not rebuild.
function _redirect_method!(f::Function, mb::Method, @nospecialize(to))
    mb.sig isa DataType || return nothing
    types = mb.sig.parameters[2:end]
    any(t -> t isa Core.TypeofVararg, types) && return nothing
    args  = [Symbol("x", i) for i in eachindex(types)]
    tosig = Base.rewrap_unionall(Tuple{Base.unwrap_unionall(to).parameters[2:end]...}, to)
    Core.eval(@__MODULE__,
        :(function $(nameof(f))($((:($a::$t) for (a, t) in zip(args, types))...); kw...)
              invoke($f, $tosig, $(args...); kw...)
          end))
    return only(filter(m -> m.sig == mb.sig, collect(methods(f))))
end

# ──────────────────────────────────────────────────────────────────────
# Lazy dependency loaders.
#
# Heavy packages whose symbols are only touched by a specific feature
# (radiative transfer, HDF5 I/O, NetCDF I/O, AMR) are kept out of the
# top-level `using` block and brought into Jexpresso's namespace on
# demand by these helpers. The contract is that each `_ensure_*!()`
# call MUST happen before any code that references the corresponding
# package symbols — i.e. at the top of the entry-point function for
# that feature. Function bodies parse fine without the names in scope:
# Julia resolves them at the first call, by which time the loader has
# run.
#
# Why this design (as opposed to Julia 1.9 package extensions): the
# feature code already lives inside Jexpresso (phys_grid.jl,
# Axb_rad_mpi.jl, write_output.jl, mesh.jl). Splitting them into ext/
# would require moving those files and re-wiring the include chain.
# Deferred `@eval using` keeps the source layout intact and saves the
# same load time for the common non-feature run (city2d et al.).
#
# Macros are an exception: macroexpansion happens at parse time, so any
# `Package.@macro` reference in a function body would fail to expand
# even if the call site is dead code. None of the deferred packages
# are referenced this way at present; if a future caller needs e.g.
# `Infiltrator.@exfiltrate` they must either eager-load it or wrap the
# call in `@eval`.
#
# Must be defined before the script-mode auto-run include below, since
# run.jl (included at module-body time when invoked as a script) calls
# through to driver()/sem_setup synchronously and may reach any of
# these loaders before this file's module body resumes past that
# include.
# ──────────────────────────────────────────────────────────────────────

# ─── Radiative-transfer dependency tree ───────────────────────────────
# Touched only by:
#   * src/kernel/mesh/phys_grid.jl  :: compute_radiative_fluxes!
#   * src/kernel/operators/Axb_rad_mpi.jl :: LinearOperators wrappers
#   * src/kernel/operators/build_rad_*.jl
# All gated by `inputs[:lRT_problem]` (drivers.jl).
const _RT_LOADED = Ref(false)
"""
    Jexpresso._ensure_rt_loaded!()

Lazily bring RRTMGP + its submodules, ClimaComms and LinearOperators
into Jexpresso's namespace. No-op after the first call.
"""
function _ensure_rt_loaded!()
    _RT_LOADED[] && return nothing
    # Import ClimaComms first in its own @eval so that the @static macro
    # expansion in the next @eval sees ClimaComms already in scope.
    # (Macros expand across the full @eval begin...end block before any
    # statement executes, so a combined block would fail with UndefVarError.)
    @eval Jexpresso import ClimaComms
    @eval Jexpresso @static pkgversion(ClimaComms) >= v"0.6" && ClimaComms.@import_required_backends
    @eval Jexpresso begin
        using RRTMGP
        using RRTMGP.Vmrs
        using RRTMGP.LookUpTables
        using RRTMGP.AtmosphericStates
        using RRTMGP.Optics
        using RRTMGP.Sources
        using RRTMGP.BCs
        using RRTMGP.Fluxes
        using RRTMGP.AngularDiscretizations
        using RRTMGP.RTE
        using RRTMGP.RTESolver
        using RRTMGP.ArtifactPaths
        import RRTMGP.Parameters.RRTMGPParameters
        import RRTMGP: get_artifact_path
        # LinearOperators: used by Axb_rad_mpi.jl (matvec wrappers)
        using LinearOperators
        # Preconditioner stack: used by asm_preconditioner.jl
        using KLU
        using ILUZero
        using IncompleteLU
        using Krylov
        using AMD
        using MUMPS
        # KrylovPreconditioners: used by the 2D RT solver in build_rad.jl
        using KrylovPreconditioners
    end
    # NCDatasets is also touched from this code path (Dataset(...) in
    # compute_radiative_fluxes!), so pull it in via its dedicated loader.
    _ensure_netcdf_loaded!()
    _RT_LOADED[] = true
    return nothing
end

# ─── NetCDF I/O (via NCDatasets) ──────────────────────────────────────
# Touched only by:
#   * src/io/write_output.jl     :: write_NetCDF (outformat=NETCDF())
#   * src/io/read_dp_scream.jl   :: read_atmospheric_data (RT data)
#   * src/kernel/mesh/phys_grid.jl :: compute_radiative_fluxes! (RT)
const _NETCDF_LOADED = Ref(false)
"""
    Jexpresso._ensure_netcdf_loaded!()

Lazily `using NCDatasets`. Safe to call from any NetCDF entry point
(write_NetCDF, read_atmospheric_data, compute_radiative_fluxes!).
"""
function _ensure_netcdf_loaded!()
    _NETCDF_LOADED[] && return nothing
    @eval Jexpresso using NCDatasets
    _NETCDF_LOADED[] = true
    return nothing
end

# ─── HDF5 I/O ─────────────────────────────────────────────────────────
# Touched only by:
#   * src/io/write_output.jl :: write_hdf5, read_hdf5
# Reached when `outformat::HDF5` dispatch fires (diagnostic write or
# restart). The local sentinel `HDF5()` (abstractTypes.jl) is unrelated
# to the package import — it's just a dispatch tag — so it stays even
# without `using HDF5`.
const _HDF5_LOADED = Ref(false)
"""
    Jexpresso._ensure_hdf5_loaded!()

Lazily bring HDF5.jl's entry points into scope. Called from
write_hdf5/read_hdf5 before the first `h5open`/`h5read`.

Only the functions are imported, never the package binding: `using HDF5`
would bring in the name `HDF5`, which this module already uses for its own
output-format dispatch tag (abstractTypes.jl), and Julia would print

    WARNING: using HDF5.HDF5 in module Jexpresso conflicts with an existing
    identifier.

on the first HDF5 write of every run.
"""
function _ensure_hdf5_loaded!()
    _HDF5_LOADED[] && return nothing
    @eval Jexpresso import HDF5: h5open, h5read, h5write
    _HDF5_LOADED[] = true
    return nothing
end

# ─── AMR / p4est forest ──────────────────────────────────────────────
# GridapP4est + P4est_wrapper are touched only by the AMR-style paths:
#   * mesh.jl  :: UniformlyRefinedForestOfOctreesDiscreteModel,
#                 OctreeDistributedDiscreteModel, GridapP4est.pXest_copy
#   * mesh.jl  :: load_p4est_checkpoint_model (uses P4est_wrapper.p8est_*)
#   * sem_setup.jl :: AMR restart branch
#   * TimeIntegrators.jl :: write_p4est_checkpoint
# All gated by `inputs[:ladapt]`, `inputs[:linitial_refine]`,
# `inputs[:lamr]`, or `inputs[:lrestart_amr]`.
const _AMR_LOADED = Ref(true)
# GridapP4est and P4est_wrapper are loaded eagerly at module load time
# (top of Jexpresso.jl) to avoid Julia world-age errors: the @eval lazy-
# load approach bumped the world counter after mesh.jl was compiled,
# making OctreeDistributedDiscreteModel inaccessible from compiled code.
function _ensure_amr_loaded!()
    return nothing
end

# PERF: only evaluate run.jl at module-body time when this file was
# invoked as a Julia SCRIPT (`julia src/Jexpresso.jl CompEuler 3d`).
# When the package is being precompiled the @compile_workload block at
# the bottom of this file already includes run.jl with sod1d args, and
# including it from here too would define `parse_commandline` twice
# during precompile and violate Julia ≥ 1.10's no-method-overwrite
# rule:
#
#   WARNING: Method definition parse_commandline() in module Jexpresso
#   ... overwritten on the same line (check for duplicate calls to
#   `include`).
#   ERROR: Method overwriting is not permitted during Module
#   precompilation.
#
# When the package is loaded via `using Jexpresso` (precompile cache
# hit) the module body doesn't re-evaluate at all, so this branch is
# moot — REPL users invoke `Jexpresso.run_case(eqs, eqs_case)` to
# start a case (defined further down).
#
# The script-form `julia src/Jexpresso.jl CompEuler 3d` still works:
# `abspath(PROGRAM_FILE)` matches this file's path AND
# `jl_generating_output` returns 0 (we're not generating precompile
# output), so the include fires and the historic auto-run path is
# preserved.
if abspath(PROGRAM_FILE) == abspath(@__FILE__) &&
   ccall(:jl_generating_output, Cint, ()) == 0
    include("./run.jl")
end

export @timers

# Run the test
# test_create_2d_projection_matrices_numa2d()


# ──────────────────────────────────────────────────────────────────────
# REPL entry point.
#
# Lets the user run a case after a single `using Jexpresso`:
#
#     julia> using Jexpresso                       # ← once, hits precompile cache
#     julia> Jexpresso.run_case("CompEuler", "3d") # ← every subsequent run, fast
#
# This replaces the older `include("./src/Jexpresso.jl")` pattern which
# evaluated the whole `module Jexpresso ... end` body again and
# triggered `WARNING: replacing module Jexpresso` on every iteration —
# along with throwing away the precompile cache for the orchestration
# layer.
#
# What's actually cheap on the second call: every dependency is already
# loaded, every Jexpresso source file is already compiled, and the
# typed-barrier RHS specialisations from the previous call stay hot in
# the method cache. The only re-evaluated code is the case-specific
# `user_inputs.jl` / `user_flux.jl` / … plus the per-call orchestration
# in `run.jl` (no module redefinition, so no warning).
#
# CI_MODE=true points the case loader at test/CI-runs/<eqs>/<eqs_case>
# instead of problems/<eqs>/<eqs_case>; matches the third positional
# arg of the historical command-line form.
"""
    Jexpresso.run_case(eqs, eqs_case; CI_MODE=false)

Run a single Jexpresso case from the REPL. `eqs` and `eqs_case` are
the directory names under `problems/<eqs>/<eqs_case>/` (e.g.
`run_case("CompEuler", "3d")`). Returns `nothing`.

Prefer this to `include("./src/Jexpresso.jl")` — the include path
re-defines the module on every call (the `WARNING: replacing module
Jexpresso` you see) and discards the precompile cache for the
orchestration layer. With `run_case`, `using Jexpresso` happens
exactly once per session and the second case onward is launch-cost-only.
"""
function run_case(eqs::AbstractString, eqs_case::AbstractString;
                  CI_MODE::Bool=false)
    push!(empty!(ARGS), String(eqs), String(eqs_case), string(CI_MODE))
    # run.jl is a script — no `module …` declaration — so re-`include`ing
    # it from inside the already-loaded Jexpresso module just re-runs
    # the orchestration top-to-bottom in this module's scope. The
    # function/case-file redefinitions it performs are silent (only
    # module redefinitions print the WARNING).
    Base.invokelatest(Base.include, @__MODULE__, joinpath(@__DIR__, "run.jl"))
    return nothing
end


"""
    Jexpresso.set_coupled_precompile!(eqs, eqs_case)
    Jexpresso.set_coupled_precompile!(nothing)

Bake a coupled case into Jexpresso's package image, so that a coupled launch
whose ranks load the package (`using Jexpresso; Jexpresso.run_case(eqs,
eqs_case)`, as `run_coupled.sh` does) starts without compiling it first.
`nothing` turns it off.

The choice is stored in `LocalPreferences.toml` and marks the image stale;
the next precompile — `Pkg.precompile()`, or the next `using Jexpresso` —
runs the case dry to build it (the coupled workload at the bottom of
src/Jexpresso.jl). That precompile takes several minutes, and happens again
whenever Jexpresso's source changes.
"""
function set_coupled_precompile!(eqs::AbstractString, eqs_case::AbstractString)
    isdir(joinpath(dirname(@__DIR__), "problems", eqs, eqs_case)) ||
        throw(ArgumentError("no case problems/$eqs/$eqs_case"))
    Preferences.set_preferences!(@__MODULE__,
        "coupled_precompile" => string(eqs, "/", eqs_case); force = true)
    return nothing
end
function set_coupled_precompile!(::Nothing)
    Preferences.delete_preferences!(@__MODULE__, "coupled_precompile"; force = true)
    return nothing
end

# One dry run of a coupled case, "eqs/eqs_case", for the coupled workload.
function _dry_coupled_run(spec::AbstractString)
    eqs, eqs_case = split(spec, '/')
    push!(empty!(ARGS), String(eqs), String(eqs_case), "false")
    # The case's relative paths, e.g. its gmsh file, are relative to the
    # repository root, where a real launch starts.
    cd(dirname(@__DIR__)) do
        include(joinpath(@__DIR__, "run.jl"))
    end
    return nothing
end


# PERF: precompile workload — runs `test/CI-runs/CompEuler/sod1d`
# one driver pass through during `Pkg.precompile()` so PrecompileTools
# records every method that fires inside the integrator + RHS chain
# and bakes it into the package cache. Without this the very first
# `Jexpresso.run_case(...)` in a fresh REPL pays the full JIT cost
# for the integrator step + callback-specialised RHS — tens of
# seconds. With it, the first call is launch-cost-only.
#
# Why sod1d: it's the smallest case in the tree that exercises the
# full pipeline (1D mesh built by Jexpresso so no GMSH dependency,
# `nelx=100`, `nop=4`, `lvisc=true`, `tend=0.2` with `Δt=1e-4` →
# 2000 timesteps). Trades a few seconds of precompile time for
# baked-in code for every downstream case that uses the same RHS
# kernels.
#
# Files exercised: test/CI-runs/CompEuler/sod1d/user_inputs.jl plus
# the five sibling user_*.jl + initialize.jl files (all six are
# included unconditionally by src/run.jl, so all six must exist for
# the workload to succeed — this is what tripped us up before sod1d
# was added back).
@setup_workload begin
    # The workload below calls MPI.Init() (via run.jl). If precompilation
    # is triggered from a process that was itself launched by mpiexec —
    # e.g. a cold-cache `mpiexec -n 3 julia -e 'using Jexpresso; ...'` —
    # the precompile worker inherits the launcher's PMI/hydra environment
    # variables (PMI_FD, PMI_RANK, ...). MPICH then attempts a full PMI
    # handshake against a socket it doesn't own and aborts with
    # `PMI_Get_appnum returned -1`, failing precompilation on every rank.
    # Scrub those variables so MPI.Init falls back to singleton init
    # inside the precompile sandbox, exactly as it does when
    # `Pkg.precompile()` runs from a plain serial REPL. This only runs
    # during precompilation (@setup_workload is a no-op otherwise), so
    # the actual mpiexec-launched compute processes are unaffected.
    for k in collect(keys(ENV))
        if startswith(k, "PMI_")    || startswith(k, "PMIX_")  ||
           startswith(k, "HYDRA_")  || startswith(k, "HYDI_")  ||
           startswith(k, "MPIEXEC_")|| startswith(k, "OMPI_")  ||
           startswith(k, "MPI_LOCALRANKID") || startswith(k, "MPI_LOCALNRANKS")
            delete!(ENV, k)
        end
    end

    # ── MPI-driven driver workload ──────────────────────────────────────
    # Running the sod1d driver below bakes the hot-path JIT (RHS, the SciML
    # integrator, the callback-specialized warm-up) into the precompile
    # cache, so the first `run_case` in a fresh process is launch-cost-only
    # instead of paying ~tens of seconds of JIT. The workload is kept *lean*
    # — drivers.jl caps the run to 3 timesteps while `jl_generating_output`
    # is set — so precompilation stays fast; a full 2000-step sod1d pass is
    # NOT run here.
    #
    # The driver calls MPI.Init(), which on an InfiniBand cluster brings up
    # the libfabric (OFI) fabric. On a login node that step is hostile:
    #
    #   * verbs/mlx5 (the IB default) tries to allocate an RDMA queue pair
    #     and aborts — verbs are disabled / locked memory too low:
    #         Failed to modify UD QP to INIT on mlx5_0: Operation not permitted
    #         create_vni_context: Cannot allocate memory
    #   * tcp enumerates every NIC (IPoIB, bonded, …) and does reverse-DNS
    #     during MPI.Init — this can stall for many minutes.
    #
    # So for the single-process precompile worker we steer libfabric onto
    # the shared-memory `shm` provider (unless the user pinned FI_PROVIDER),
    # which needs no network and is the singleton-init happy path, and
    # restore the previous state afterwards so nothing leaks past
    # precompilation.
    #
    # The workload is OFF by default: on an InfiniBand login node MPI.Init
    # cannot reliably bring up a fabric (verbs aborts, tcp/shm can stall for
    # many minutes), and we will not let precompilation hang on that. The
    # package still precompiles fully without it; you only lose the warm-up,
    # so the first solve of a given problem shape pays its JIT at runtime.
    #
    # Opt in — only on a compute node where the fabric is healthy, or any
    # machine where MPI.Init is cheap (e.g. a laptop) — with:
    #
    #     JEXPRESSO_PRECOMPILE_WORKLOAD=1   (also: true / yes / on)
    #
    # When opted in the run is lean (drivers.jl caps it to 3 steps while
    # generating precompile output) and pins a cheap libfabric provider for the
    # single-process worker.
    #
    # The provider is OS-dependent: libfabric's `shm` is LINUX-ONLY. Requesting
    # it on macOS leaves libfabric with nothing to return and MPI_Init fails
    # with `OFI call getinfo failed (default nic=(n/a))` — turning a
    # precompilation that would have worked into a hard error. On macOS pin the
    # tcp provider to loopback instead, which is equally network-free in
    # practice and is a provider that actually exists there.
    _run_workload = lowercase(get(ENV, "JEXPRESSO_PRECOMPILE_WORKLOAD", "0")) in
                    ("1", "true", "yes", "on")

    # ── Coupled workload ────────────────────────────────────────────────
    # A coupled launch starts new Julia processes, and each compiles Jexpresso
    # before its first step: about 60 % of a 3dAlya launch. Code compiled by a
    # standalone run does not help, because a coupled run calls different
    # specialisations — `params` carries the CouplingData and the integrator
    # the coupling callback. So this workload runs a coupled case dry (see
    # JEXPRESSO_DRY_COUPLING in couplingStructs.jl): no Alya, but the same code
    # on the same types.
    #
    # It runs the case twice. The first run builds the case's mesh and SEM
    # caches if they do not exist yet; the second loads them, which is the path
    # every later real launch takes.
    #
    # The case comes from a preference, not an environment variable. That way,
    # whatever triggers the next precompile (a REPL, an mpiexec rank, Pkg)
    # bakes in the same case, and changing it marks the image stale. Set it
    # with Jexpresso.set_coupled_precompile!("CompEuler", "3dAlya"), or with
    # `PRECOMPILE_COUPLED=1 ./run_coupled.sh …`.
    #
    # It replaces the sod1d workload rather than adding to it. run.jl cannot
    # load two cases while the image is generated, because the second case's
    # hooks would redefine the first's methods, which is an error then.
    #
    # The function, not @load_preference: the macro looks the package up when it
    # expands, and run as the script src/Jexpresso.jl this module is not one.
    _coupled_case = Preferences.load_preference(Base.PkgId(@__MODULE__).uuid,
                                                "coupled_precompile", "")
    _run_coupled  = !isempty(_coupled_case)
    if _run_coupled && !isdir(joinpath(dirname(@__DIR__), "problems", _coupled_case))
        @warn "coupled_precompile = \"$_coupled_case\" names no case under problems/; skipping the coupled workload"
        _run_coupled = false
    end

    _fi_provider_was_set = haskey(ENV, "FI_PROVIDER")
    _fi_provider_prev    = get(ENV, "FI_PROVIDER", "")
    _pin_provider        = _run_workload || _run_coupled
    if _pin_provider && !_fi_provider_was_set
        # Linux: `shm` is the network-free happy path.
        # macOS: `shm` does not exist there, and `tcp` needs an interface that
        # can host an endpoint — loopback frequently cannot, failing with
        # `ep_enable ... Bad file descriptor`. `sockets` needs no interface at
        # all, so it is the one provider that is safe to pick blind. Anyone who
        # has tuned FI_PROVIDER themselves keeps their setting (checked above).
        ENV["FI_PROVIDER"] = Sys.islinux() ? "shm" : "sockets"
    end

    @compile_workload begin
        if _run_coupled
            _env_coupled = get(ENV, "JEXPRESSO_COUPLED", nothing)
            ENV["JEXPRESSO_COUPLED"] = "1"
            JEXPRESSO_DRY_COUPLING[] = true
            try
                for _ in 1:2
                    _dry_coupled_run(_coupled_case)   # lean driver pass (3 steps)
                    je_reset_coupling_state!()
                end
                _COUPLED_PRECOMPILE_CASE[] = _coupled_case
            catch e
                # The image is still sound without the workload's code, so a
                # failing workload must not fail precompilation — and with it
                # every `using Jexpresso`. Say so, and go on.
                @warn "the coupled precompile workload for $_coupled_case failed; the package image will not include it" exception = (e, catch_backtrace())
            finally
                # Nothing from the dry runs may reach the image (see
                # je_reset_coupling_state!).
                je_reset_coupling_state!()
                JEXPRESSO_DRY_COUPLING[] = false
                _env_coupled === nothing ? delete!(ENV, "JEXPRESSO_COUPLED") :
                                           (ENV["JEXPRESSO_COUPLED"] = _env_coupled)
            end
        elseif _run_workload
            push!(empty!(ARGS), "CompEuler", "sod1d", "true")
            include(joinpath(@__DIR__, "run.jl"))   # lean driver pass (3 steps)
        end
    end

    # Undo the temporary FI_PROVIDER override (no-op if we never set it, or
    # if the user had pinned it — we left theirs untouched above).
    if _pin_provider && !_fi_provider_was_set
        delete!(ENV, "FI_PROVIDER")
    elseif _pin_provider
        ENV["FI_PROVIDER"] = _fi_provider_prev
    end
end
end
