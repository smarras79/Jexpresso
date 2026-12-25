using Gridap
using GridapDistributed
using PartitionedArrays
using Base.Threads
using Printf
using JLD2

# ───────────────────────────────────────────────────────────────────────────
# Mesh / SEM preprocess cache: location, invalidation, fingerprint.
#
# Caching is on by default — first run pays the full gmsh-read + metric-build
# cost, subsequent runs of the same case re-use the JLD2 caches.  Users do
# NOT have to set anything; they can opt out with inputs[:luse_mesh_cache]
# = false.
#
# Cache files live in a hidden directory next to user_inputs.jl
# (case_name_dir/.jexpresso_cache/).  This is what makes "running a new
# case" automatically miss — different cases have different case_name_dirs.
# A shared gmsh file used by two cases does NOT cross-contaminate: the case
# tag (<equations>_<case>) is part of the file NAME as well, so even the
# fallback location (used when Jexpresso is driven outside run.jl) keeps two
# cases that read the same .msh apart.  Running `SoliWaveIsland_amr` right
# after `SoliWaveIsland` must never reuse the latter's mesh/metrics.
#
# Five invalidation triggers (any one fires → cache discarded):
#   1. cache file path differs (different case, different gmsh basename,
#      different :nop, different rank count) — handled by encoding all of
#      those in the directory + filename
#   2. gmsh file mtime newer than cache mtime — handled by _cache_is_stale
#   3. fingerprint of preprocessing-relevant inputs does not match — handled
#      by _cache_fingerprint stored inside the JLD2 and checked on load.
#   4. the CACHED STRUCTS themselves changed shape (a field added to St_mesh
#      or St_metrics — e.g. `coords`) — handled by __struct_schema__ in the
#      fingerprint, which is derived from the field sets at run time so no
#      one has to remember to bump a version by hand.
#   5. the loaded payload does not match the mesh actually in hand (wrong
#      npoin / nelem / quadrature order) — handled by the shape gates in
#      _try_load_mesh_cache! (mesh.jl) and _sem_cache_shape_ok (sem_setup.jl).
#
# Adaptive runs (:lamr / :ladapt / :lpreadapt / :linitial_refine /
# :lrestart_amr) neither read nor write these caches: the mesh they run on is
# not the mesh either cache was built from.  See _adaptive_mesh_run.
#
# In coupled mode rank0 is Alya, but get_mpi_comm() returns Jexpresso's
# LOCAL communicator, so MPI.Comm_rank(get_mpi_comm()) is the local rank
# inside Jexpresso (0..nparts-1) — the rank suffix in the cache filename
# does not collide with Alya.
# ───────────────────────────────────────────────────────────────────────────
_use_mesh_cache(inputs) = get(inputs, :luse_mesh_cache, true) !== false

# True when the run adapts the mesh in space — pre-adaptation before t=0,
# initial refinement, runtime AMR, or an AMR restart off a p4est checkpoint.
# Such a run does NOT execute on the mesh that mod_mesh_read_gmsh! /
# sem_setup would build from the deck alone, so neither the mesh-topology
# cache nor the SEM preprocess cache describes it: they are skipped on BOTH
# read and write.  (Historically only the write side was guarded, so an AMR
# case could load metrics/matrices built on the un-adapted base mesh and then
# fail with a DimensionMismatch far downstream.)
function _adaptive_mesh_run(inputs)
    inputs === nothing && return false
    for k in (:lamr, :ladapt, :lpreadapt, :linitial_refine, :lrestart_amr)
        get(inputs, k, false) == true && return true
    end
    return false
end

# Keep cache path components filesystem-safe: anything that is not a letter,
# digit, dash or underscore becomes an underscore.
_sanitize_tag(s::AbstractString) = replace(String(s), r"[^A-Za-z0-9_-]" => "_")

# Identity of the CASE being run: "<equations>_<case>", e.g.
# "ShallowWater_SoliWaveIsland_amr".  run.jl always supplies
# :_parsed_equations / :_parsed_case_name; when Jexpresso is driven directly
# (tests, coupled drivers) fall back to the last two components of
# :_case_dir.  Returns "" when the case cannot be identified at all — the
# callers then refuse to share a cache location rather than guess.
function _case_tag(inputs)
    inputs === nothing && return ""
    eqs  = string(get(inputs, :_parsed_equations, ""))
    case = string(get(inputs, :_parsed_case_name, ""))
    if !isempty(eqs) || !isempty(case)
        return _sanitize_tag(string(eqs, "_", case))
    end
    if haskey(inputs, :_case_dir)
        d = String(inputs[:_case_dir])
        if !isempty(d)
            parts = splitpath(rstrip(d, '/'))
            return _sanitize_tag(join(parts[max(1, end-1):end], "_"))
        end
    end
    return ""
end

# Resolve the directory where cache files live.  Prefer the per-case
# directory (set in run.jl as inputs[:_case_dir]).  When the case dir is not
# available (e.g. when Jexpresso is driven outside run.jl) fall back to a
# per-case SUBDIRECTORY of the gmsh directory — never the bare gmsh
# directory, which is shared by every case that reads the same .msh.
# Returns "" when neither a case dir nor a case tag is known; callers treat
# that as "no cache" (correctness beats a cache hit we cannot attribute).
function _cache_dir(inputs)
    if haskey(inputs, :_case_dir)
        d = String(inputs[:_case_dir])
        isempty(d) || return joinpath(d, ".jexpresso_cache")
    end
    tag = _case_tag(inputs)
    isempty(tag) && return ""
    if haskey(inputs, :gmsh_filename)
        d = dirname(String(inputs[:gmsh_filename]))
        return joinpath(isempty(d) ? "." : d, ".jexpresso_cache", tag)
    end
    return ""
end

# Build a small identifier for the gmsh source used by the case.  When
# :gmsh_filename is absent (native meshes) the stem is just "native".
function _gmsh_stem(inputs)
    haskey(inputs, :gmsh_filename) || return "native"
    return splitext(basename(String(inputs[:gmsh_filename])))[1]
end

# "<case-tag>_" prefix for cache file names.  Belt and braces with
# _cache_dir: the case is in the directory AND in the file name, so two
# cases can never end up reading the same file even if a future caller
# hands us a shared directory.
function _cache_name_prefix(inputs)
    tag = _case_tag(inputs)
    return isempty(tag) ? "" : string(tag, "_")
end

# ---------------------------------------------------------------------------
# Inputs that change the MESH GEOMETRY after the .msh has been read.
#
# WHY THE CACHE KEY HAS TO CARRY THEM. mod_mesh_read_gmsh! applies the vertical
# stretching and the terrain warping to mesh.coords (~line 2786), and the cache
# is saved AFTER that (~line 4073) -- while a cache HIT returns immediately,
# before either runs. So the cached file holds an already-stretched grid, and a
# key built only from the .msh name, the case and nop cannot tell two different
# stretchings apart.
#
# The consequence is silent and nasty: edit :first_zelement_size, or flip
# :lstretch, and NOTHING HAPPENS. The run keeps using whatever vertical grid
# the cache was built with, the deck and the mesh disagree, and the disagreement
# only surfaces when some unrelated change (a new St_mesh field, say) discards
# the cache and the real grid appears -- at which point a case that "worked
# yesterday" starts failing on a stability guard, and the change that exposed
# it looks like the change that caused it.
#
# Hashing them into the file name means an edited stretch invalidates its own
# cache, which is the only behaviour that cannot mislead.
# ---------------------------------------------------------------------------
const _GEOM_CACHE_KEYS = (:lstretch, :stretch_type, :stretch_factor,
                          :first_zelement_size, :zlevel_transition,
                          :lwarp, :h_mount, :a_mount,
                          :z_transition_start, :z_transition_end,
                          :lperiodic_x, :lperiodic_y, :lperiodic_z)

function _geom_tag(inputs)
    io = IOBuffer()
    for k in _GEOM_CACHE_KEYS
        print(io, k, '=', get(inputs, k, "-"), ';')
    end
    # Truncated hex of the hash: long enough that two real configurations will
    # not collide, short enough to keep the file name readable. A hash that
    # changes between Julia versions only costs one rebuild.
    return string("_g", last(string(hash(String(take!(io))); base = 16), 8))
end

function _mesh_cache_path(inputs, nparts::Int)
    _use_mesh_cache(inputs) || return ""
    _adaptive_mesh_run(inputs) && return ""
    dir = _cache_dir(inputs)
    isempty(dir) && return ""
    rank   = MPI.Comm_rank(get_mpi_comm())
    stem   = _gmsh_stem(inputs)
    suffix = nparts > 1 ? "_rank$(rank)of$(nparts)" : ""
    return joinpath(dir, "MESH_$(_cache_name_prefix(inputs))$(stem)_nop$(inputs[:nop])$(_geom_tag(inputs))$(suffix).jld2")
end

function _preprocess_cache_path(inputs, Nξ::Int, Qξ::Int, nparts::Int)
    _use_mesh_cache(inputs) || return ""
    _adaptive_mesh_run(inputs) && return ""
    dir = _cache_dir(inputs)
    isempty(dir) && return ""
    rank   = MPI.Comm_rank(get_mpi_comm())
    stem   = _gmsh_stem(inputs)
    suffix = nparts > 1 ? "_rank$(rank)of$(nparts)" : ""
    # Same tag: the metrics, the mass matrix and everything else in here are
    # built ON the stretched coordinates, so a geometry change invalidates this
    # cache exactly as it invalidates the mesh one.
    return joinpath(dir, "PREPROCESS_$(_cache_name_prefix(inputs))$(stem)_nop$(Nξ)_Q$(Qξ)$(_geom_tag(inputs))$(suffix).jld2")
end

# Make sure the .jexpresso_cache directory exists before a save.  Called
# from the cache-writing helpers in mesh.jl / sem_setup.jl.
function _ensure_cache_dir(path::String)
    isempty(path) && return
    d = dirname(path)
    (isempty(d) || isdir(d)) && return
    try
        mkpath(d)
    catch
        # Best-effort — if mkpath fails the JLD2 write will surface the error.
    end
end

# Cache is considered stale if the source gmsh file is newer than the cache
# file.  Returns false when the gmsh file is not provided (native meshes).
function _cache_is_stale(cache_path::String, gmsh_path::String)
    (isfile(cache_path) && isfile(gmsh_path)) || return false
    return mtime(gmsh_path) > mtime(cache_path)
end

# Fingerprint of every input that meaningfully changes what mod_mesh_read_gmsh!
# / sem_setup compute.  Two runs with the same fingerprint MUST produce the
# same mesh struct + metric tensors + matrix.  Stored inside both the mesh
# and SEM JLD2 files; on load we recompute it from the current inputs and
# discard the cache if it differs.  Anything that affects topology, node
# placement, metric tensors, mass/Laplace/differentiation matrices, or
# physics-grid construction belongs here.
# Note: full gmsh path is NOT in the fingerprint — only basename + mtime —
# so moving the repo or switching to a relative-vs-absolute path doesn't
# spuriously invalidate the cache.
const _CACHE_FINGERPRINT_KEYS = (
    :nop, :nsd, :backend,
    # The discretization determines the numbering itself — ContGal shares
    # interface nodes, DiscGal duplicates them — so a cached mesh or SEM
    # file is only valid for the :AD it was built under.
    :AD,
    :lexact_integration, :interpolation_nodes, :quadrature_nodes,
    :llump, :ldss_laplace, :ldss_differentiation,
    :llaguerre_1d_right, :llaguerre_1d_left,
    :laguerre_beta, :llaguerre_bc, :nop_laguerre,
    # the layer's stretching sets its node coordinates, metrics and mass
    :xfac_laguerre, :yfac_laguerre,
    :lperiodic_1d, :lperiodic_laguerre,
    :lphysics_grid, :nlay_pg, :nx_pg, :ny_pg,
    :ladapt, :linitial_refine, :init_refine_lvl, :lamr,
    :lpreadapt, :preadapt_max_level, :amr_max_level, :lrestart_amr,
    :lxy_partition, :lxy_partition_balanced, :lwarp,
    :les_filter_width, :allow_geometric_filter,
    :lproject_to_sphere, :sphere_radius, :cubed_sphere_map,
    # Curving the boundary onto an exact shape MOVES nodes, so a cached mesh
    # built with a different (or absent) :exact_geometry must not be reused.
    :exact_geometry,
    :xscale, :yscale, :zscale, :xdisp, :ydisp, :zdisp,
    # Natively-built (non-gmsh) grids: the deck's element counts and domain
    # bounds ARE the mesh, and the cache file name only carries "native".
    :lread_gmsh, :nelx, :nely, :nelz,
    :xmin, :xmax, :ymin, :ymax, :zmin, :zmax,
    # 2D manifold / spherical shell: :sphere_metrics selects which metric
    # terms build_sphere_metrics produces, so cached metrics built with the
    # other choice must not be reused.
    :lspherical_shell, :sphere_metrics,
    :_parsed_equations, :_parsed_case_name,
)

# Bump this any time the cache schema changes in a way the automatic
# struct signature below cannot see (a change in what a cached FIELD
# MEANS rather than in the set of fields). On-disk caches written with an
# older schema then fail the fingerprint check and are regenerated
# automatically — no manual `rm -rf .jexpresso_cache` needed.
# v3: 2D y-periodicity fix in mod_mesh_read_gmsh! (restructure was
# called with the dead "periodicy" tag) — caches written before the
# fix carry a mesh with no top/bottom periodic pairing and must be
# rebuilt.
# v4: cache identity reworked — per-case paths, adaptive runs never read a
# cache, struct-shape signature added to the fingerprint.
# v5: Laguerre layers — the LGR nodes/weights are now evaluated by recurrence
# (they were inaccurate past ~25 nodes) and the layer global ids no longer
# collide when an edge runs towards decreasing coordinate (the global mass
# summed unrelated nodes); cached metrics and mass of Laguerre meshes are
# wrong. :xfac_laguerre/:yfac_laguerre added to the fingerprint.
# v6: :lxy_partition = false (the p4est / distributed-gmsh path) used to keep
# the GHOST cells Gridap puts in each rank's local model, so every cached mesh
# written on that path carries surplus elements and a mass matrix inflated by
# the ghost fraction. The element counts change but no struct field does, so
# the struct-shape signature cannot see this — it needs the manual bump.
# v7: cached LES widths now default to the global scale.
const _CACHE_SCHEMA_VERSION = 7

# Signature of the field sets of the structs that get serialized into the
# caches (St_mesh in the mesh cache, St_metrics in the SEM cache).
#
# This is what makes "someone added a field to St_mesh" invalidate every
# on-disk cache automatically. The mesh loader copies field-by-field and
# skips fields the cache does not carry, so a cache written before, say,
# `coords` was added would otherwise load a mesh whose `coords` silently
# keeps its 1×2 constructor default — and the failure surfaces much later
# as a broadcast/dimension error in code that has nothing to do with
# caching.
#
# Deterministic FNV-1a over the sorted field names, so the value does not
# depend on the Julia version's `hash` seed and stays comparable across
# sessions and machines.
function _fnv1a(s::AbstractString, h::UInt64 = UInt64(0xcbf29ce484222325))
    for b in codeunits(s)
        h = (h ⊻ UInt64(b)) * UInt64(0x100000001b3)
    end
    return h
end

const _STRUCT_SCHEMA_SIGNATURE = Ref{Union{Nothing,String}}(nothing)

function _struct_schema_signature()
    sig = _STRUCT_SCHEMA_SIGNATURE[]
    sig === nothing || return sig
    h = UInt64(0xcbf29ce484222325)
    for tname in (:St_mesh, :St_metrics)
        h = _fnv1a(string(tname), h)
        try
            T = getfield(@__MODULE__, tname)
            for f in sort!(collect(string.(fieldnames(T))))
                h = _fnv1a(f, h)
            end
        catch
            # Type not defined yet / not introspectable: fall back to the
            # name alone. Still stable, just coarser.
            h = _fnv1a("__unknown__", h)
        end
    end
    sig = string(h, base = 16)
    _STRUCT_SCHEMA_SIGNATURE[] = sig
    return sig
end

function _cache_fingerprint(inputs, nparts::Int)
    fp = Dict{String,Any}()
    fp["__schema_version__"] = _CACHE_SCHEMA_VERSION
    fp["__struct_schema__"]  = _struct_schema_signature()
    fp["__case_tag__"]       = _case_tag(inputs)
    fp["__nparts__"] = nparts
    for k in _CACHE_FINGERPRINT_KEYS
        if haskey(inputs, k)
            v = inputs[k]
            # Stringify non-trivial values so JLD2 round-trips cleanly and
            # equality stays meaningful across Julia / package versions.
            # Printed as seen from inside this module: plain `string(v)`
            # qualifies a Jexpresso type by where the module was loaded —
            # `Main.Jexpresso.ContGal()` from the script src/Jexpresso.jl,
            # `Jexpresso.ContGal()` after `using Jexpresso` — so switching
            # between the two ways of launching threw every cache away.
            fp[string(k)] = (v isa Number || v isa AbstractString || v isa Bool) ?
                            v : sprint(print, v; context = :module => @__MODULE__)
        end
    end
    if haskey(inputs, :gmsh_filename)
        gmsh = String(inputs[:gmsh_filename])
        fp["__gmsh_basename__"] = basename(gmsh)
        # mtime is a coarse content-change signal — cheaper than hashing the
        # whole mesh file and good enough to detect remesh / re-export.
        fp["__gmsh_mtime__"] = isfile(gmsh) ? mtime(gmsh) : 0.0
    end
    return fp
end

# Compare a fingerprint dict loaded from a JLD2 cache against the current
# inputs.  Returns true if they match → cache is reusable.
function _cache_fingerprint_matches(saved::Dict, inputs, nparts::Int)
    current = _cache_fingerprint(inputs, nparts)
    length(saved) == length(current) || return false
    for (k, v) in current
        haskey(saved, k) || return false
        if v isa AbstractFloat || saved[k] isa AbstractFloat
            try
                abs(Float64(v) - Float64(saved[k])) < 1e-6 || return false
            catch
                v == saved[k] || return false
            end
        else
            v == saved[k] || return false
        end
    end
    return true
end

# Validate the cache by reading ONLY the fingerprint, without touching
# any custom-typed payload field. JLD2's full-file `load(path)` triggers
# reconstruction of every struct in the file - including types whose
# field set has changed since the cache was written - and that
# reconstruction can fail HARD before any user code gets a chance to
# check the schema version. By reading only `fingerprint` (a plain
# `Dict{String,Any}`), we get a portable validity check that works
# across struct-shape changes.
#
# Returns (valid::Bool, action_taken::Symbol) where action_taken is one
# of :missing, :unopenable, :no_fingerprint, :mismatch, :ok. On any
# non-:ok / non-:missing outcome the file is deleted before returning,
# so the next save can write a clean replacement.
function _check_cache_validity(path::String, inputs, nparts::Int;
                                gmsh_path::String = "")
    isempty(path)   && return (false, :missing)
    isfile(path)    || return (false, :missing)

    # gmsh source newer than cache -> stale by definition; delete and
    # rebuild. Cheap mtime comparison, no JLD2 work.
    if !isempty(gmsh_path) && _cache_is_stale(path, gmsh_path)
        try; rm(path; force=true); catch _; end
        return (false, :mismatch)
    end

    # Pre-load fingerprint check.  Reading `fingerprint` with `read(f, key)`
    # only touches the Dict — it does NOT walk other fields or trigger
    # struct-type reconstruction for them.  So even if `matrix` /
    # `metrics` in the same file have struct shapes that have drifted
    # since the cache was written, this read succeeds.
    valid = try
        JLD2.jldopen(path, "r") do f
            haskey(f, "fingerprint") || return false
            fp = read(f, "fingerprint")
            fp isa Dict || return false
            _cache_fingerprint_matches(fp, inputs, nparts)
        end
    catch _
        # Truly unopenable (corrupted, wrong magic, JLD2 version skew).
        # Treat as mismatch and delete.
        false
    end

    if !valid
        try; rm(path; force=true); catch _; end
        return (false, :mismatch)
    end
    return (true, :ok)
end

# ===========================================================================
# USER SETTING
#
# SEND_COORDS: controls what Julia sends to Alya at every timestep.
#
#   false  →  interpolate the solution and send velocity [u, v, ...]
#             (normal coupled run)
#   true   →  interpolate Jexpresso mesh coordinates [x, y, ...] to the
#             Alya grid points via the same SEM Lagrange pipeline used for
#             velocity, then send those interpolated coordinates
#             (verification / debug — result should match the Alya coords)
#
# Both options produce a buffer of identical size [npoin × ndime].
# Alya receives the same buffer either way and knows nothing about this flag.
# ===========================================================================
const SEND_COORDS = false

# ===========================================================================
# GLOBAL MPI COMMUNICATOR REFS
# ===========================================================================
const JEXPRESSO_MPI_COMM       = Ref{Union{MPI.Comm,Nothing}}(nothing)
const JEXPRESSO_MPI_COMM_WORLD = Ref{Union{MPI.Comm,Nothing}}(nothing)
const JEXPRESSO_COUPLING_DATA  = Ref{Union{Dict{Symbol,Any},Nothing}}(nothing)

# Pre-fetched JLD2 cache data — populated before with_mpi (see je_prefetch_caches!)
# to move JLD2 JIT cost and disk I/O out of the Alya-blocking critical path.
const JEXPRESSO_PREFETCHED_MESH_CACHE  = Ref{Union{Nothing, Dict}}(nothing)
const JEXPRESSO_PREFETCHED_SEM_CACHE   = Ref{Union{Nothing, Tuple}}(nothing)
# Pre-computed Alya point geometry (coords, ids, owner_ranks) — avoids running
# extract_local_alya_coordinates inside with_mpi where Alya is already waiting.
const JEXPRESSO_PREFETCHED_ALYA_COORDS = Ref{Union{Nothing, Tuple}}(nothing)
# Case the prefetched payloads above belong to. These Refs live for the whole
# Julia session, so a second run_case() in the same session would otherwise
# inherit the first case's mesh/metrics without any path or fingerprint check.
# Consumers compare this against _case_tag(inputs) and ignore a payload that
# was prefetched for a different case.
const JEXPRESSO_PREFETCHED_CASE_TAG    = Ref{String}("")

# Drop any prefetched cache payload. Called by run.jl at the start of every
# run so nothing carries over between cases in a long-lived session.
function je_clear_prefetched_caches!()
    JEXPRESSO_PREFETCHED_MESH_CACHE[]  = nothing
    JEXPRESSO_PREFETCHED_SEM_CACHE[]   = nothing
    JEXPRESSO_PREFETCHED_ALYA_COORDS[] = nothing
    JEXPRESSO_PREFETCHED_CASE_TAG[]    = ""
    return nothing
end

# True when a prefetched payload may be used for `inputs`. An untagged
# payload (prefetched by code that predates the tag) is refused: we cannot
# attribute it to a case, and a wrong mesh is worse than a slow start.
function _prefetch_usable(inputs)
    tag = _case_tag(inputs)
    return !isempty(tag) && JEXPRESSO_PREFETCHED_CASE_TAG[] == tag
end

# Early coupling sync: Barrier + Alltoall + send done BEFORE with_mpi when
# geometry is available, so Alya unblocks from MPI_Barrier right after geometry
# rather than waiting for the full sem_setup JIT inside with_mpi.
const JEXPRESSO_EARLY_SYNC_DONE      = Ref{Bool}(false)
const JEXPRESSO_EARLY_NPOIN_SEND     = Ref{Union{Nothing, Vector{Int32}}}(nothing)
const JEXPRESSO_EARLY_SEND_TO_RANKS  = Ref{Union{Nothing, Vector{Int32}}}(nothing)

# Put every coupling Ref back to its state at load time. The coupled precompile
# workload calls this after each dry run: whatever these hold when the package
# image is written is what every later session starts with — an MPI
# communicator from the precompile process, or an early sync marked done that
# a real run then skips, leaving Alya waiting for it.
function je_reset_coupling_state!()
    JEXPRESSO_MPI_COMM[]            = nothing
    JEXPRESSO_MPI_COMM_WORLD[]      = nothing
    JEXPRESSO_COUPLING_DATA[]       = nothing
    je_clear_prefetched_caches!()
    JEXPRESSO_EARLY_SYNC_DONE[]     = false
    JEXPRESSO_EARLY_NPOIN_SEND[]    = nothing
    JEXPRESSO_EARLY_SEND_TO_RANKS[] = nothing
    return nothing
end

function set_mpi_comm(comm::MPI.Comm)
    JEXPRESSO_MPI_COMM[] = comm
end
function get_mpi_comm()
    return JEXPRESSO_MPI_COMM[] === nothing ? MPI.COMM_WORLD : JEXPRESSO_MPI_COMM[]
end

function set_mpi_comm_world(comm::MPI.Comm)
    JEXPRESSO_MPI_COMM_WORLD[] = comm
end
function get_mpi_comm_world()
    return JEXPRESSO_MPI_COMM_WORLD[] === nothing ? MPI.COMM_WORLD : JEXPRESSO_MPI_COMM_WORLD[]
end

# ===========================================================================
# DRY COUPLING — the coupled precompile workload (src/Jexpresso.jl)
# ===========================================================================
#
# Precompilation runs in a single process, with no Alya to couple to. To bake
# a coupled case into the package image anyway, the workload runs it "dry":
# every coupling function below runs exactly as in a real coupled run — the
# same code on the same types, which is what the image has to hold — while
# Alya's side is simulated in this process:
#
#   * the world is virtual: Alya's master and one worker at world ranks 0 and
#     1, the Jexpresso ranks after them (_je_world_size/_je_world_rank);
#   * Alya's grid, which a real Alya broadcasts, is a few points per direction
#     inside Jexpresso's own mesh (_je_dry_alya_grid!);
#   * nothing is sent to Alya, and nothing is waited for.
#
# Only the workload sets this, and it resets it before the image is written.
const JEXPRESSO_DRY_COUPLING = Ref{Bool}(false)
const _DRY_NALYA = 2   # a master, which owns no points, and one worker

_je_dry() = JEXPRESSO_DRY_COUPLING[]

_je_world_size(world) = _je_dry() ? _DRY_NALYA + MPI.Comm_size(get_mpi_comm()) :
                                    MPI.Comm_size(world)
_je_world_rank(world) = _je_dry() ? _DRY_NALYA + MPI.Comm_rank(get_mpi_comm()) :
                                    MPI.Comm_rank(world)

# Alya's grid for a dry run: 4 points per direction, inset by a tenth of the
# domain on each side of its global bounding box so that every point lies
# inside an element. Filled in on first use, when a mesh exists; a no-op in a
# real run, where Alya's broadcast has already filled these entries.
function _je_dry_alya_grid!(coupling_data, mesh, local_comm)
    get(coupling_data, :dry, false) === true || return
    haskey(coupling_data, :ndime) && return
    ndime   = Int(mesh.nsd)
    rem_min = zeros(Float64, 3)
    rem_max = zeros(Float64, 3)
    rem_nx  = ones(Int32, 3)
    for d in 1:ndime
        lo    = MPI.Allreduce(minimum(@view(mesh.coords[d, :])), MPI.MIN, local_comm)
        hi    = MPI.Allreduce(maximum(@view(mesh.coords[d, :])), MPI.MAX, local_comm)
        inset = 0.1 * (hi - lo)
        rem_min[d] = lo + inset
        rem_max[d] = hi - inset
        rem_nx[d]  = 4
    end
    coupling_data[:ndime]   = ndime
    coupling_data[:rem_min] = rem_min
    coupling_data[:rem_max] = rem_max
    coupling_data[:rem_nx]  = rem_nx
    return
end

"""
    je_init_mpi_and_split_comm()

Initialize MPI, split COMM_WORLD by APPID, and detect coupling mode.

Returns a tuple `(world, local_comm, wsize, wrank, lsize, lrank, is_coupled)`.
Used by run.jl when running coupled with another MPI code (e.g. Alya).
When invoked standalone, `lsize == wsize` and `is_coupled == false`.

# Environment Variables
- `APPID`: Application ID for communicator splitting (default: 2). Alya
  typically uses APPID=1; Jexpresso uses APPID=2.
"""
function je_init_mpi_and_split_comm()
    if !MPI.Initialized()
        MPI.Init()
    end

    world = MPI.COMM_WORLD
    wsize = MPI.Comm_size(world)
    wrank = MPI.Comm_rank(world)

    appid = try
        parse(Int, get(ENV, "APPID", "2"))
    catch
        2
    end

    local_comm = MPI.Comm_split(world, appid, wrank)
    lsize = MPI.Comm_size(local_comm)
    lrank = MPI.Comm_rank(local_comm)

    set_mpi_comm(local_comm)
    set_mpi_comm_world(world)

    is_coupled = (lsize < wsize) || _je_dry()

    if lrank == 0 && _je_dry()
        println("[Jexpresso] Dry coupling (precompile workload): Alya is simulated in this process.")
        flush(stdout)
    elseif lrank == 0 && is_coupled
        println("[Jexpresso] Coupled mode detected:")
        println("            World size = $wsize, Local size = $lsize, APPID = $appid")
        println("            Handshake deferred to driver.")
        flush(stdout)
    end

    return world, local_comm, wsize, wrank, lsize, lrank, is_coupled
end

function set_coupling_data(data::Dict{Symbol,Any})
    JEXPRESSO_COUPLING_DATA[] = data
end
function get_coupling_data()
    return JEXPRESSO_COUPLING_DATA[]
end

# ===========================================================================
# DATA STRUCTURES
# ===========================================================================

struct ElemBins
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
    nx::Int
    ny::Int
    dx::Float64
    dy::Float64
    bins::Vector{Vector{Int}}
end

# 3D analogue of ElemBins.  Bins are stored in a flat vector indexed by
# ix + iy*nx + iz*nx*ny + 1.  Used by the coupling SEM-interpolation pipeline
# when ndime == 3.
struct ElemBins3D
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
    zmin::Float64
    zmax::Float64
    nx::Int
    ny::Int
    nz::Int
    dx::Float64
    dy::Float64
    dz::Float64
    bins::Vector{Vector{Int}}
end

mutable struct CouplingData
    npoin_recv::Vector{Int32}
    npoin_send::Vector{Int32}
    recv_from_ranks::Vector{Int32}
    send_to_ranks::Vector{Int32}

    comm_world::MPI.Comm
    lrank::Int
    neqs::Int
    ndime::Int

    # --------------------------------------------------------------------------
    # send_coords: user-settable flag in setup_coupling_and_mesh.
    #   false (default) → interpolate solution, send ndime velocity components
    #                     per point each step.
    #   true            → interpolate Jexpresso mesh coordinates (x, y, …) to
    #                     Alya point locations via the same SEM Lagrange pipeline,
    #                     then send ndime coordinate values per point each step.
    # Both modes produce a buffer of size [npoin × ndime], so Alya's receive
    # path is identical either way. Only the physical meaning differs.
    # --------------------------------------------------------------------------
    send_coords::Bool

    # --------------------------------------------------------------------------
    # exchange_enabled: false suspends the per-step exchange. time_loop! turns
    # it off around its throw-away warm-up step: Alya posts exactly one receive
    # per step of ITS time loop, so a warm-up exchange is a message it never
    # receives (see the warm-up in TimeIntegrators.jl).
    #
    # nexchange: exchanges sent so far. Reported at the end of the run so it can
    # be checked against Alya's step count — the two must be equal.
    # --------------------------------------------------------------------------
    exchange_enabled::Bool
    nexchange::Int

    send_bufs::Union{Nothing, Vector{Vector{Float64}}}

    alya_local_coords::Union{Nothing, Matrix{Float64}}
    alya_local_ids::Union{Nothing, Vector{Int32}}
    alya_owner_ranks::Union{Nothing, Vector{Int32}}

    # 2D bboxes are NTuple{4,Float64}; 3D bboxes are NTuple{6,Float64}.
    elem_bboxes::Union{Nothing, Vector{NTuple{4,Float64}}, Vector{NTuple{6,Float64}}}
    interp_bins::Union{Nothing, ElemBins, ElemBins3D}
    elem_conn::Union{Nothing, Matrix{Int}}
    elem_x::Union{Nothing, Matrix{Float64}}
    elem_y::Union{Nothing, Matrix{Float64}}
    elem_z::Union{Nothing, Matrix{Float64}}
    ξ_nodes_ref::Union{Nothing, Vector{Float64}}
    ω_bary::Union{Nothing, Vector{Float64}}

    qout::Union{Nothing, Matrix{Float64}}
    u_interp::Union{Nothing, Matrix{Float64}}

    ψξ_scratch::Union{Nothing, Vector{Float64}}
    ψη_scratch::Union{Nothing, Vector{Float64}}
    ψζ_scratch::Union{Nothing, Vector{Float64}}
    dψξ_scratch::Union{Nothing, Vector{Float64}}
    dψη_scratch::Union{Nothing, Vector{Float64}}
    dψζ_scratch::Union{Nothing, Vector{Float64}}
    α_scratch::Union{Nothing, Vector{Float64}}
    x_e_scratch::Union{Nothing, Vector{Float64}}
    y_e_scratch::Union{Nothing, Vector{Float64}}
    z_e_scratch::Union{Nothing, Vector{Float64}}

    # --------------------------------------------------------------------------
    # Interpolation location cache (see build_interp_cache_*! below).
    #
    # Locating each Alya point in the Jexpresso mesh — bin lookup, bounding-box
    # test, then a Newton solve in physical_to_reference[_3d] — depends only on
    # the two geometries, not on the solution. On a static mesh the answer is
    # identical at every timestep, so it is computed once and reused; the
    # per-step cost then collapses to one dot product per point per equation.
    #
    #   interp_elem[ipt]     owning element, or 0 when the point fell back to
    #                        nearest-node
    #   interp_near[ipt]     nearest mesh node, used when interp_elem[ipt] == 0
    #   interp_wts[idx, ipt] tensor-product Lagrange weight for the idx-th node
    #   interp_conn[idx,ipt] the mesh node that weight multiplies
    #
    # Both are stored POINT-PER-COLUMN. Julia is column-major and the per-step
    # loop runs over idx with ipt fixed, so this makes each point's weights and
    # node indices contiguous. The transposed layout strides by n_points on
    # every iteration, which for a few thousand points means a cache miss per
    # multiply and can cost more than it saves.
    #
    # interp_conn holds elem_conn's row for the owning element, gathered once,
    # so the hot loop touches neither elem_conn nor interp_elem.
    #
    # Left as `nothing` (and the original search path used every step) when the
    # mesh can change under us — see _couple_cache_enabled.
    # --------------------------------------------------------------------------
    interp_elem::Union{Nothing, Vector{Int}}
    interp_near::Union{Nothing, Vector{Int}}
    interp_wts::Union{Nothing, Matrix{Float64}}
    interp_conn::Union{Nothing, Matrix{Int}}

    function CouplingData(; npoin_recv, npoin_send, recv_from_ranks, send_to_ranks,
                          comm_world, lrank, neqs, ndime, send_coords=false)
        new(npoin_recv, npoin_send, recv_from_ranks, send_to_ranks,
            comm_world, lrank, neqs, ndime, send_coords,
            true, 0,
            nothing,
            nothing, nothing, nothing,
            nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
            nothing, nothing,
            nothing, nothing, nothing, nothing, nothing, nothing, nothing,
            nothing, nothing, nothing,
            nothing, nothing, nothing, nothing)
    end
end

struct Alya_Point_Ownership
    alya_coords::Matrix{Float64}
    owner_jrank::Vector{Int32}
    owner_wrank::Vector{Int32}
    alya_point_id::Vector{Int32}
    ndime::Int32
end

# ===========================================================================
# CACHE PRE-FETCH (called before with_mpi to move JLD2 JIT + I/O off the
# Alya-blocking critical path)
# ===========================================================================
#
# Alya blocks at MPI_Barrier+Alltoall waiting for Julia to answer the matching
# call inside setup_coupling_and_mesh.  Between je_receive_alya_data returning
# and that Alltoall, Julia must:
#   1. JIT-compile driver / setup_coupling_and_mesh / sem_setup (unavoidable)
#   2. Load the mesh-topology JLD2 cache       ← moved here
#   3. Load the SEM-preprocess JLD2 cache      ← moved here
#   4. Run extract_local_alya_coordinates      (geometry, not movable)
#
# By pre-loading (2) and (3) as plain top-level calls right after
# je_receive_alya_data, we:
#   • JIT-compile the JLD2 machinery once, before the Alya wait begins
#   • put the cache data in globals so _try_load_mesh_cache! and
#     _try_load_sem_cache just copy from memory rather than re-reading disk
#   • print timing diagnostics so any remaining delay is visible
#
# _mesh_cache_path / _preprocess_cache_path are defined later in mesh.jl /
# sem_setup.jl but are looked up at call time (same module scope), so the
# forward references are fine.
# ===========================================================================
function je_prefetch_caches!(inputs, nparts::Int,
                              local_comm::MPI.Comm, world::MPI.Comm)
    rank = MPI.Comm_rank(local_comm)

    gmsh_path = get(inputs, :gmsh_filename, "")

    # Payloads left over from a previous case in this session are not ours.
    if JEXPRESSO_PREFETCHED_CASE_TAG[] != _case_tag(inputs)
        je_clear_prefetched_caches!()
    end
    JEXPRESSO_PREFETCHED_CASE_TAG[] = _case_tag(inputs)

    # ── 1. Mesh topology cache ──────────────────────────────────────────────
    if JEXPRESSO_PREFETCHED_MESH_CACHE[] === nothing
        mesh_path = _mesh_cache_path(inputs, nparts)
        # Fingerprint-only pre-check via jldopen.  Survives custom-struct
        # shape changes that would otherwise crash JLD2.load() before
        # the fingerprint mismatch could even be checked.  Auto-deletes
        # the stale / mismatched / unopenable file inside the helper.
        valid_mesh, why_mesh = _check_cache_validity(mesh_path, inputs, nparts;
                                                     gmsh_path=gmsh_path)
        if valid_mesh
            rank == 0 && (print("[prefetch] mesh cache … "); flush(stdout))
            t0 = time_ns()
            try
                raw = JLD2.load(mesh_path)
                if haskey(raw, "mesh_fields")
                    JEXPRESSO_PREFETCHED_MESH_CACHE[] = raw
                    rank == 0 && @printf("%.2f s  (%s)\n", (time_ns()-t0)/1e9, mesh_path)
                else
                    rank == 0 && println("missing mesh_fields — ignoring")
                    try; rm(mesh_path; force=true); catch _; end
                end
            catch e
                # Fingerprint was valid but full load still failed.
                # Delete and rebuild.
                rank == 0 && @warn "[prefetch] mesh cache full load failed" exception=e
                try; isfile(mesh_path) && rm(mesh_path; force=true); catch _; end
            end
            flush(stdout)
        elseif why_mesh === :mismatch
            # _check_cache_validity has already deleted the file, so ask it
            # what it found rather than looking for the file.
            rank == 0 && println("[prefetch] mesh cache … incompatible / stale (will rebuild)")
        end
    end

    # ── 2. SEM preprocess cache ─────────────────────────────────────────────
    if JEXPRESSO_PREFETCHED_SEM_CACHE[] === nothing
        Nξ       = inputs[:nop]
        Qξ       = get(inputs, :lexact_integration, false) ? Nξ + 1 : Nξ
        sem_path = _preprocess_cache_path(inputs, Nξ, Qξ, nparts)
        # Same fingerprint-only pre-check as the mesh path. Avoids the
        # AssemblerCache/St_metrics reconstruct failure that previously
        # forced a manual clean_cache.sh.
        valid_sem, why_sem = _check_cache_validity(sem_path, inputs, nparts;
                                                   gmsh_path=gmsh_path)
        if valid_sem
            rank == 0 && (print("[prefetch] SEM cache  … "); flush(stdout))
            t0 = time_ns()
            try
                d = JLD2.load(sem_path)
                if haskey(d, "metrics") && haskey(d, "matrix")
                    # Re-inject the dead g_dss_cache slot stripped
                    # at save time so the loaded NamedTuple shape
                    # matches what matrix_wrapper would have built
                    # (see _matrix_for_cache in sem_setup.jl).
                    matrix_loaded = d["matrix"]
                    if matrix_loaded isa NamedTuple && !haskey(matrix_loaded, :g_dss_cache)
                        matrix_loaded = merge(matrix_loaded, (; g_dss_cache = nothing))
                    end
                    JEXPRESSO_PREFETCHED_SEM_CACHE[] = (d["metrics"], matrix_loaded)
                    rank == 0 && @printf("%.2f s  (%s)\n", (time_ns()-t0)/1e9, sem_path)
                else
                    rank == 0 && println("missing metrics/matrix — ignoring")
                    try; rm(sem_path; force=true); catch _; end
                end
            catch e
                # Fingerprint was valid but full load still failed.
                rank == 0 && @warn "[prefetch] SEM cache full load failed" exception=e
                try; isfile(sem_path) && rm(sem_path; force=true); catch _; end
            end
            flush(stdout)
        elseif why_sem === :mismatch
            rank == 0 && println("[prefetch] SEM cache  … incompatible / stale (will rebuild)")
        end
    end

    # ── 3. Alya point geometry (extract_local_alya_coordinates) ────────────
    # Build a minimal St_mesh from the prefetched cache and run the geometry
    # search before with_mpi.  This moves the JIT cost of the geometry pipeline
    # (+ its MPI.Allreduce calls) out of the Alya-blocking window.
    # extract_local_alya_coordinates only needs x/y/nelem/ngl/connijk/nsd —
    # all available in the mesh cache — and local_comm/world for Allreduce.
    _je_prefetch_geometry!(inputs, local_comm, world, rank)
end

# Agree across every Jexpresso rank on a local yes/no. Returns true only when
# ALL ranks of `comm` passed `ok`. Used to keep collective-calling code paths
# from being entered by a subset of the ranks: a rank that skips a collective
# the others enter is a deadlock with no error message, which in a coupled run
# also strands Alya (see je_early_coupling_sync! / _je_prefetch_geometry!).
function _je_all_ranks(ok::Bool, comm::MPI.Comm)
    return MPI.Allreduce(ok ? Int32(1) : Int32(0), MPI.MIN, comm) == Int32(1)
end

# Separated into its own function so the try/catch/return flow is clean.
function _je_prefetch_geometry!(inputs, local_comm::MPI.Comm,
                                 world::MPI.Comm, rank::Int)
    already = JEXPRESSO_PREFETCHED_ALYA_COORDS[] !== nothing

    raw  = JEXPRESSO_PREFETCHED_MESH_CACHE[]
    flds = (raw !== nothing && haskey(raw, "mesh_fields")) ? raw["mesh_fields"] : nothing

    # The prefetch is a pure optimisation, but extract_local_alya_coordinates
    # below calls MPI.Allreduce on local_comm. The mesh cache is a PER-RANK
    # file, so "do I have a usable cache?" can legitimately differ between
    # ranks (one cache file deleted, half-written, or written by an older
    # schema). Entering the geometry path on only some ranks would hang the
    # rest inside that Allreduce. Decide collectively instead: unless every
    # rank can prefetch, nobody does and all ranks fall back to the in-with_mpi
    # path together. Every early return below is therefore taken by all ranks
    # or none.
    _je_all_ranks(already, local_comm) && return

    # The cache holds the grid as mod_mesh_read_gmsh! built it, BEFORE sem_setup
    # applies :xscale/:xdisp/:yscale/:ydisp. Locating Alya's points on it would
    # then use the wrong geometry, so a deck that rescales does not prefetch.
    rescaled = get(inputs, :xscale, 1.0) != 1.0 || get(inputs, :xdisp, 0.0) != 0.0 ||
               get(inputs, :yscale, 1.0) != 1.0 || get(inputs, :ydisp, 0.0) != 0.0

    have_inputs = (flds !== nothing) && (JEXPRESSO_COUPLING_DATA[] !== nothing) && !rescaled
    if !_je_all_ranks(!already && have_inputs, local_comm)
        JEXPRESSO_PREFETCHED_ALYA_COORDS[] = nothing
        if rank == 0
            println("[prefetch] geometry   … skipped (not all ranks can prefetch)")
            flush(stdout)
        end
        return
    end

    ok = true
    try
        rank == 0 && (print("[prefetch] geometry   … "); flush(stdout))
        t0 = time_ns()

        nsd_val = haskey(flds, "__SD_nsd__") ? Int(flds["__SD_nsd__"]) :
                                               Int(get(inputs, :nsd, 2))

        # extract_local_alya_coordinates reads the nodes from `coords` (3 × npoin),
        # as on the live mesh. The CACHED `coords` cannot be used: the cache is
        # written by mod_mesh_read_gmsh! before mod_mesh_mesh_driver fills
        # `coords` from x/y/z, so it holds zeros. Rebuild it from the cached
        # x/y/z the same way mod_mesh_mesh_driver does.
        npoin_c  = haskey(flds, "npoin") ? Int(flds["npoin"]) :
                                           length(get(flds, "x", Float64[]))
        coords_c = zeros(Float64, 3, npoin_c)
        for (d, key) in enumerate(("x", "y", "z"))
            v = get(flds, key, Float64[])
            length(v) >= npoin_c && (coords_c[d, :] .= @view(v[1:npoin_c]))
        end

        # Use a NamedTuple instead of St_mesh{...} — extract_local_alya_coordinates
        # only accesses coords/nelem/ngl/connijk/nsd via duck typing.  A NamedTuple
        # avoids the expensive @kwdef constructor JIT of a 150+-field struct.
        mesh_tmp = (
            coords  = coords_c,
            nelem   = haskey(flds,"nelem")   ? Int(flds["nelem"])   : 0,
            ngl     = haskey(flds,"ngl")     ? Int(flds["ngl"])     : 0,
            connijk = haskey(flds,"connijk") ? flds["connijk"]      : Array{Int64}(undef,0,0,0,0),
            nsd     = nsd_val,
        )

        ξ_nodes = haskey(flds, "__ξω_ξ__") ? Vector{Float64}(flds["__ξω_ξ__"]) : nothing

        coords, ids, owners = extract_local_alya_coordinates(
            mesh_tmp, JEXPRESSO_COUPLING_DATA[], local_comm, world;
            block_size=(64,64,64), use_cropping=true, ξ_nodes=ξ_nodes)

        JEXPRESSO_PREFETCHED_ALYA_COORDS[] = (coords, ids, owners)
        rank == 0 && @printf("%.2f s\n", (time_ns()-t0)/1e9)
    catch e
        ok = false
        # Warn on EVERY failing rank, not just rank 0: when the failure is
        # rank-local, silencing it on rank != 0 turns a diagnosable error into
        # a silent hang.
        @warn "[prefetch] geometry pre-computation failed (lrank=$rank)" exception=e
    end
    flush(stdout)

    # If it failed anywhere, drop it everywhere — otherwise the ranks that
    # succeeded would take the early-sync path (world collectives) while the
    # ranks that failed would not.
    if !_je_all_ranks(ok, local_comm)
        JEXPRESSO_PREFETCHED_ALYA_COORDS[] = nothing
        if rank == 0
            println("[prefetch] geometry   … discarded on all ranks (failed on at least one)")
            flush(stdout)
        end
    end
end

# ===========================================================================
# EARLY COUPLING SYNC
# ===========================================================================
#
# When geometry is available before with_mpi (via _je_prefetch_geometry!),
# Julia can complete the Barrier + Alltoall + node-list send right away — with
# NO dependency on sem_setup.  This lets Alya unblock from MPI_Barrier and
# receive the node list while Julia is still JIT-compiling sem_setup inside
# with_mpi.  Alya then starts its time loop and posts MPI_Irecv; Julia's
# MPI_Waitall in the time loop only blocks Alya until Julia finishes sem_setup
# and sends the first time-step data.
#
# setup_coupling_and_mesh detects that the sync was already done and skips
# the redundant Barrier/Alltoall/send.
# ===========================================================================
function je_early_coupling_sync!(local_comm::MPI.Comm, world::MPI.Comm)
    JEXPRESSO_EARLY_SYNC_DONE[] && return

    rank  = MPI.Comm_rank(local_comm)
    wsize = _je_world_size(world)

    # MPI.Barrier(world) / MPI.Alltoall!(world) below are collectives over the
    # FULL MPMD world — Alya is already blocked in the matching pair. Every
    # Jexpresso rank must therefore make the same decision about entering them.
    # The two conditions are per-rank state (the geometry prefetch can succeed
    # on some ranks and not others), so reduce them before acting: if any rank
    # cannot early-sync, no rank does, and the Barrier/Alltoall happens later
    # in setup_coupling_and_mesh where all ranks reach it together.
    ready = (JEXPRESSO_PREFETCHED_ALYA_COORDS[] !== nothing &&
             JEXPRESSO_COUPLING_DATA[]          !== nothing)
    if !_je_all_ranks(ready, local_comm)
        if rank == 0
            println("[early-sync] skipped — deferring Barrier/Alltoall/send to setup_coupling_and_mesh")
            flush(stdout)
        end
        return
    end

    alya_local_coords, alya_local_ids, alya_owner_ranks =
        JEXPRESSO_PREFETCHED_ALYA_COORDS[]

    npoin_send = zeros(Int32, wsize)
    for wr in alya_owner_ranks; npoin_send[wr+1] += 1; end
    send_to_ranks = Int32[i-1 for i in 1:wsize if npoin_send[i] > 0]

    rank == 0 && (print("[early-sync] Barrier + Alltoall + send … "); flush(stdout))
    t0 = time_ns()

    recv_counts_dummy = zeros(Int32, wsize)
    if !_je_dry()
        MPI.Barrier(world)
        MPI.Alltoall!(Vector{Int32}(npoin_send), recv_counts_dummy, 1, world)
    end
    je_send_node_list(Int32.(alya_local_ids), alya_owner_ranks, send_to_ranks, world)

    JEXPRESSO_EARLY_NPOIN_SEND[]    = npoin_send
    JEXPRESSO_EARLY_SEND_TO_RANKS[] = send_to_ranks
    JEXPRESSO_EARLY_SYNC_DONE[]     = true
    rank == 0 && @printf("%.2f s\n", (time_ns()-t0)/1e9)
    flush(stdout)
end

# ===========================================================================
# MPI HANDSHAKE
# ===========================================================================

function je_perform_coupling_handshake(world, nparts)
    wsize = _je_world_size(world)
    wrank = _je_world_rank(world)
    wsize <= nparts && return false
    local_chars = Vector{UInt8}(rpad("JEXPRESSO", 128, ' '))
    _je_dry() || MPI.Gather!(local_chars, nothing, 0, world)
    if wrank == nparts
        println("[Driver] Handshake complete - Jexpresso ready.")
        flush(stdout)
    end
    return true
end

function je_receive_alya_data(world, nparts)
    wsize = _je_world_size(world)
    wsize <= nparts && (@warn "je_receive_alya_data called but not in coupled mode"; return)

    # Idempotency guard: if coupling data was already received (e.g. from run.jl
    # before driver() was called), skip the MPI operations entirely.
    JEXPRESSO_COUPLING_DATA[] !== nothing && return

    # Dry run: nothing to receive. The virtual Alya sits at world ranks
    # 0 (master) and 1 (worker); its grid is filled in from the mesh once one
    # exists (_je_dry_alya_grid!).
    if _je_dry()
        set_coupling_data(Dict{Symbol,Any}(
            :dry        => true,
            :alya2world => Int32.(0:_DRY_NALYA-1),
        ))
        return
    end

    ndime_buf = Vector{Int32}(undef, 1)
    MPI.Bcast!(ndime_buf, 0, world)
    ndime = Int(ndime_buf[1])

    rem_min = Vector{Float64}(undef, 3)
    rem_max = Vector{Float64}(undef, 3)
    rem_nx  = Vector{Int32}(undef, 3)
    for idime in 1:3
        MPI.Bcast!(@view(rem_min[idime:idime]), 0, world)
        MPI.Bcast!(@view(rem_max[idime:idime]), 0, world)
        MPI.Bcast!(@view(rem_nx[idime:idime]),  0, world)
    end

    nranks_alya  = wsize - nparts
    alya2world_l = zeros(Int32, nranks_alya)
    alya2world   = MPI.Allreduce(alya2world_l, MPI.SUM, world)

    set_coupling_data(Dict{Symbol,Any}(
        :ndime      => ndime,
        :rem_min    => rem_min,
        :rem_max    => rem_max,
        :rem_nx     => rem_nx,
        :alya2world => alya2world,
    ))

    lrank = MPI.Comm_rank(get_mpi_comm())
    if lrank == 0
        println("[je_receive_alya_data] ndime=$ndime  min=$rem_min  max=$rem_max  nx=$rem_nx")
        println(RED_FG(string(" ... NOW BE PATIENT and GO HAVE A CUP OF TEA ...")))
        println(RED_FG(string("  ... while Julia is precompiling. It's not running Jexpresso YET!!!!!! ....")))
        flush(stdout)
    end
end

function je_send_node_list(alya_local_ids::Vector{Int32},
                           alya_owner_ranks::Vector{Int32},
                           send_to_ranks::Vector{Int32},
                           world::MPI.Comm)
    lrank = MPI.Comm_rank(get_mpi_comm())
    wrank = _je_world_rank(world)
    send_requests = MPI.Request[]
    for dest_rank in send_to_ranks
        mask    = alya_owner_ranks .== dest_rank
        gid_buf = Int32.(alya_local_ids[mask])
        _je_dry() || push!(send_requests, MPI.Isend(gid_buf, dest_rank, 0, world))
        println("[je_send_node_list] lrank=$lrank (wrank=$wrank) → Alya world rank $dest_rank: ",
                "$(length(gid_buf)) node IDs")
    end
    isempty(send_requests) || MPI.Waitall(send_requests)
    flush(stdout)
end

# ===========================================================================
# GEOMETRY / INTERPOLATION HELPERS
# ===========================================================================

function _make_conn_accessor(mesh)
    connijk = getfield(mesh, :connijk)
    nsd = mesh.nsd
    return nsd <= 2 ? (e -> vec(@view connijk[e, :, :, 1])) :
                      (e -> vec(@view connijk[e, :, :, :]))
end

_num_elems(mesh) = mesh.nelem

function barycentric_weights(nodes::AbstractVector{<:Real})
    n = length(nodes)
    w = ones(Float64, n)
    for j in 1:n
        xj = nodes[j]
        denom = 1.0
        @inbounds for k in 1:n
            k != j && (denom *= (xj - nodes[k]))
        end
        w[j] = 1.0 / denom
    end
    return w
end

function _build_elem_bins(elem_bboxes::Vector{NTuple{4,Float64}}; bins_per_dim::Int=64)
    ne = length(elem_bboxes)
    xmin = +Inf; xmax = -Inf; ymin = +Inf; ymax = -Inf
    for (x0,x1,y0,y1) in elem_bboxes
        xmin = min(xmin, x0); xmax = max(xmax, x1)
        ymin = min(ymin, y0); ymax = max(ymax, y1)
    end
    nx = max(1, bins_per_dim); ny = max(1, bins_per_dim)
    dx = (xmax > xmin) ? (xmax - xmin) / nx : 1.0
    dy = (ymax > ymin) ? (ymax - ymin) / ny : 1.0
    bin_lists = [Int[] for _ in 1:(nx*ny)]
    for e in 1:ne
        (x0,x1,y0,y1) = elem_bboxes[e]
        ix0 = clamp(Int(floor((x0 - xmin)/dx)), 0, nx-1)
        ix1 = clamp(Int(floor((x1 - xmin)/dx)), 0, nx-1)
        iy0 = clamp(Int(floor((y0 - ymin)/dy)), 0, ny-1)
        iy1 = clamp(Int(floor((y1 - ymin)/dy)), 0, ny-1)
        for iy in iy0:iy1, ix in ix0:ix1
            push!(bin_lists[iy*nx + ix + 1], e)
        end
    end
    fallback = collect(1:ne)
    for i in eachindex(bin_lists)
        isempty(bin_lists[i]) && (bin_lists[i] = fallback)
    end
    return ElemBins(xmin, xmax, ymin, ymax, nx, ny, dx, dy, bin_lists)
end

@inline function _bin_candidates(bins::ElemBins, x::Float64, y::Float64)
    ix = clamp(Int(floor((x - bins.xmin) / bins.dx)), 0, bins.nx - 1)
    iy = clamp(Int(floor((y - bins.ymin) / bins.dy)), 0, bins.ny - 1)
    return bins.bins[iy * bins.nx + ix + 1]
end

# 3D analogue of _build_elem_bins.
function _build_elem_bins(elem_bboxes::Vector{NTuple{6,Float64}}; bins_per_dim::Int=64)
    ne = length(elem_bboxes)
    xmin = +Inf; xmax = -Inf
    ymin = +Inf; ymax = -Inf
    zmin = +Inf; zmax = -Inf
    for (x0,x1,y0,y1,z0,z1) in elem_bboxes
        xmin = min(xmin, x0); xmax = max(xmax, x1)
        ymin = min(ymin, y0); ymax = max(ymax, y1)
        zmin = min(zmin, z0); zmax = max(zmax, z1)
    end
    nx = max(1, bins_per_dim); ny = max(1, bins_per_dim); nz = max(1, bins_per_dim)
    dx = (xmax > xmin) ? (xmax - xmin) / nx : 1.0
    dy = (ymax > ymin) ? (ymax - ymin) / ny : 1.0
    dz = (zmax > zmin) ? (zmax - zmin) / nz : 1.0
    bin_lists = [Int[] for _ in 1:(nx*ny*nz)]
    for e in 1:ne
        (x0,x1,y0,y1,z0,z1) = elem_bboxes[e]
        ix0 = clamp(Int(floor((x0 - xmin)/dx)), 0, nx-1)
        ix1 = clamp(Int(floor((x1 - xmin)/dx)), 0, nx-1)
        iy0 = clamp(Int(floor((y0 - ymin)/dy)), 0, ny-1)
        iy1 = clamp(Int(floor((y1 - ymin)/dy)), 0, ny-1)
        iz0 = clamp(Int(floor((z0 - zmin)/dz)), 0, nz-1)
        iz1 = clamp(Int(floor((z1 - zmin)/dz)), 0, nz-1)
        for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
            push!(bin_lists[(iz*ny + iy)*nx + ix + 1], e)
        end
    end
    fallback = collect(1:ne)
    for i in eachindex(bin_lists)
        isempty(bin_lists[i]) && (bin_lists[i] = fallback)
    end
    return ElemBins3D(xmin, xmax, ymin, ymax, zmin, zmax,
                      nx, ny, nz, dx, dy, dz, bin_lists)
end

@inline function _bin_candidates(bins::ElemBins3D, x::Float64, y::Float64, z::Float64)
    ix = clamp(Int(floor((x - bins.xmin) / bins.dx)), 0, bins.nx - 1)
    iy = clamp(Int(floor((y - bins.ymin) / bins.dy)), 0, bins.ny - 1)
    iz = clamp(Int(floor((z - bins.zmin) / bins.dz)), 0, bins.nz - 1)
    return bins.bins[(iz*bins.ny + iy)*bins.nx + ix + 1]
end

function evaluate_lagrange_1d!(ψ::Vector{Float64}, ξ::Float64,
                                ξ_nodes::Vector{Float64}, ω::Vector{Float64})
    n = length(ξ_nodes)
    @inbounds for i in 1:n
        if abs(ξ - ξ_nodes[i]) < 1e-14
            fill!(ψ, 0.0); ψ[i] = 1.0; return
        end
    end
    sum_val = 0.0
    @inbounds for i in 1:n
        ψ[i] = ω[i] / (ξ - ξ_nodes[i])
        sum_val += ψ[i]
    end
    inv_s = 1.0 / sum_val
    @inbounds for i in 1:n; ψ[i] *= inv_s; end
end

function evaluate_lagrange_1d_derivative!(dψ::Vector{Float64}, ξ::Float64,
                                          ξ_nodes::Vector{Float64}, ω::Vector{Float64},
                                          α::Vector{Float64})
    n = length(ξ_nodes)
    @inbounds for j in 1:n
        if abs(ξ - ξ_nodes[j]) < 1e-14
            fill!(dψ, 0.0)
            for k in 1:n
                k == j && continue
                dψ[k]  =  ω[k] / (ω[j] * (ξ_nodes[j] - ξ_nodes[k]))
                dψ[j] -= 1.0 / (ξ_nodes[j] - ξ_nodes[k])
            end
            return
        end
    end
    sum_α = 0.0
    @inbounds for i in 1:n
        α[i] = ω[i] / (ξ - ξ_nodes[i])
        sum_α += α[i]
    end
    sum_dα = 0.0
    @inbounds for i in 1:n; sum_dα -= α[i] / (ξ - ξ_nodes[i]); end
    inv_sum2 = 1.0 / (sum_α * sum_α)
    @inbounds for i in 1:n
        dψ[i] = (-α[i]/(ξ - ξ_nodes[i]) * sum_α - α[i] * sum_dα) * inv_sum2
    end
end

@inline function physical_to_reference(px::Float64, py::Float64,
                                        x_elem::AbstractVector, y_elem::AbstractVector,
                                        ξ_nodes::Vector{Float64}, ω::Vector{Float64},
                                        ngl::Int,
                                        ψξ::Vector{Float64}, ψη::Vector{Float64},
                                        dψξ::Vector{Float64}, dψη::Vector{Float64},
                                        α::Vector{Float64})
    # Converged once the residual is down to round-off. x_c sums ngl² terms of
    # size up to S = max |node coordinate|, so its error is ~eps·S; an absolute
    # 1e-12 is below that for a domain in metres (S ~ 10³–10⁴), Newton then never
    # "converges", and the point silently falls back to its nearest node.
    tol = 1e-12 * max(1.0, maximum(abs, x_elem), maximum(abs, y_elem))
    ξ, η = 0.0, 0.0
    for _ in 1:20
        evaluate_lagrange_1d!(ψξ, ξ, ξ_nodes, ω)
        evaluate_lagrange_1d!(ψη, η, ξ_nodes, ω)
        evaluate_lagrange_1d_derivative!(dψξ, ξ, ξ_nodes, ω, α)
        evaluate_lagrange_1d_derivative!(dψη, η, ξ_nodes, ω, α)
        x_c = y_c = dxdξ = dxdη = dydξ = dydη = 0.0
        idx = 1
        @inbounds for j in 1:ngl, i in 1:ngl
            ψv  = ψξ[i]*ψη[j]; dξv = dψξ[i]*ψη[j]; dηv = ψξ[i]*dψη[j]
            x_c  += ψv *x_elem[idx]; y_c  += ψv *y_elem[idx]
            dxdξ += dξv*x_elem[idx]; dxdη += dηv*x_elem[idx]
            dydξ += dξv*y_elem[idx]; dydη += dηv*y_elem[idx]
            idx += 1
        end
        rx = px - x_c; ry = py - y_c
        sqrt(rx*rx + ry*ry) < tol && return ξ, η, true
        det_J = dxdξ*dydη - dxdη*dydξ
        abs(det_J) < 1e-15 && return ξ, η, false
        inv_d = 1.0 / det_J
        ξ += inv_d*( dydη*rx - dxdη*ry)
        η += inv_d*(-dydξ*rx + dxdξ*ry)
        (abs(ξ) > 10.0 || abs(η) > 10.0) && return ξ, η, false
    end
    return ξ, η, false
end

@inline function physical_to_reference_3d(px::Float64, py::Float64, pz::Float64,
                                           x_elem::AbstractVector,
                                           y_elem::AbstractVector,
                                           z_elem::AbstractVector,
                                           ξ_nodes::Vector{Float64}, ω::Vector{Float64},
                                           ngl::Int,
                                           ψξ::Vector{Float64}, ψη::Vector{Float64}, ψζ::Vector{Float64},
                                           dψξ::Vector{Float64}, dψη::Vector{Float64}, dψζ::Vector{Float64},
                                           α::Vector{Float64})
    # Round-off-relative convergence test, as in physical_to_reference.
    tol = 1e-12 * max(1.0, maximum(abs, x_elem), maximum(abs, y_elem), maximum(abs, z_elem))
    ξ, η, ζ = 0.0, 0.0, 0.0
    for _ in 1:20
        evaluate_lagrange_1d!(ψξ, ξ, ξ_nodes, ω)
        evaluate_lagrange_1d!(ψη, η, ξ_nodes, ω)
        evaluate_lagrange_1d!(ψζ, ζ, ξ_nodes, ω)
        evaluate_lagrange_1d_derivative!(dψξ, ξ, ξ_nodes, ω, α)
        evaluate_lagrange_1d_derivative!(dψη, η, ξ_nodes, ω, α)
        evaluate_lagrange_1d_derivative!(dψζ, ζ, ξ_nodes, ω, α)
        x_c = y_c = z_c = 0.0
        dxdξ = dxdη = dxdζ = 0.0
        dydξ = dydη = dydζ = 0.0
        dzdξ = dzdη = dzdζ = 0.0
        idx = 1
        @inbounds for k in 1:ngl, j in 1:ngl, i in 1:ngl
            ψv  = ψξ[i]*ψη[j]*ψζ[k]
            dξv = dψξ[i]*ψη[j]*ψζ[k]
            dηv = ψξ[i]*dψη[j]*ψζ[k]
            dζv = ψξ[i]*ψη[j]*dψζ[k]
            x_c  += ψv *x_elem[idx]; y_c  += ψv *y_elem[idx]; z_c  += ψv *z_elem[idx]
            dxdξ += dξv*x_elem[idx]; dxdη += dηv*x_elem[idx]; dxdζ += dζv*x_elem[idx]
            dydξ += dξv*y_elem[idx]; dydη += dηv*y_elem[idx]; dydζ += dζv*y_elem[idx]
            dzdξ += dξv*z_elem[idx]; dzdη += dηv*z_elem[idx]; dzdζ += dζv*z_elem[idx]
            idx += 1
        end
        rx = px - x_c; ry = py - y_c; rz = pz - z_c
        sqrt(rx*rx + ry*ry + rz*rz) < tol && return ξ, η, ζ, true
        # 3×3 Jacobian determinant (rule of Sarrus).
        det_J = dxdξ*(dydη*dzdζ - dydζ*dzdη) -
                dxdη*(dydξ*dzdζ - dydζ*dzdξ) +
                dxdζ*(dydξ*dzdη - dydη*dzdξ)
        abs(det_J) < 1e-15 && return ξ, η, ζ, false
        inv_d = 1.0 / det_J
        # Inverse of the Jacobian times r — adjugate (cofactor transpose).
        Δξ = inv_d * ( (dydη*dzdζ - dydζ*dzdη)*rx -
                       (dxdη*dzdζ - dxdζ*dzdη)*ry +
                       (dxdη*dydζ - dxdζ*dydη)*rz )
        Δη = inv_d * (-(dydξ*dzdζ - dydζ*dzdξ)*rx +
                       (dxdξ*dzdζ - dxdζ*dzdξ)*ry -
                       (dxdξ*dydζ - dxdζ*dydξ)*rz )
        Δζ = inv_d * ( (dydξ*dzdη - dydη*dzdξ)*rx -
                       (dxdξ*dzdη - dxdη*dzdξ)*ry +
                       (dxdξ*dydη - dxdη*dydξ)*rz )
        ξ += Δξ; η += Δη; ζ += Δζ
        (abs(ξ) > 10.0 || abs(η) > 10.0 || abs(ζ) > 10.0) && return ξ, η, ζ, false
    end
    return ξ, η, ζ, false
end

function interpolate_solution_to_alya_coords!(u_interp::Matrix{Float64},
                                              alya_coords::Matrix{Float64},
                                              u_mat::Matrix{Float64},
                                              ξ_nodes::Vector{Float64},
                                              ω::Vector{Float64},
                                              neqs::Int,
                                              elem_bboxes::Vector{NTuple{4,Float64}},
                                              bins::ElemBins,
                                              elem_conn::Matrix{Int},
                                              elem_x::Matrix{Float64},
                                              elem_y::Matrix{Float64},
                                              ψξ::Vector{Float64}, ψη::Vector{Float64},
                                              dψξ::Vector{Float64}, dψη::Vector{Float64},
                                              α::Vector{Float64},
                                              x_e::Vector{Float64}, y_e::Vector{Float64},
                                              mesh_x::Vector{Float64},
                                              mesh_y::Vector{Float64})
    n_points = size(alya_coords, 1)
    ngl      = length(ξ_nodes)
    ngl2     = ngl * ngl
    npoin    = size(u_mat, 1)

    @inbounds for ipt in 1:n_points
        px, py = alya_coords[ipt, 1], alya_coords[ipt, 2]
        candidates = _bin_candidates(bins, px, py)
        found = false
        for e in candidates
            bb = elem_bboxes[e]
            (px < bb[1]-1e-10 || px > bb[2]+1e-10 ||
             py < bb[3]-1e-10 || py > bb[4]+1e-10) && continue
            @inbounds for k in 1:ngl2
                x_e[k] = elem_x[e, k]; y_e[k] = elem_y[e, k]
            end
            ξ_ref, η_ref, converged = physical_to_reference(
                px, py, x_e, y_e, ξ_nodes, ω, ngl, ψξ, ψη, dψξ, dψη, α)
            (!converged || abs(ξ_ref) > 1.0+1e-10 || abs(η_ref) > 1.0+1e-10) && continue
            evaluate_lagrange_1d!(ψξ, ξ_ref, ξ_nodes, ω)
            evaluate_lagrange_1d!(ψη, η_ref, ξ_nodes, ω)
            for q in 1:neqs
                val = 0.0; idx = 1
                for j in 1:ngl, i in 1:ngl
                    val += ψξ[i] * ψη[j] * u_mat[elem_conn[e, idx], q]
                    idx += 1
                end
                u_interp[ipt, q] = val
            end
            found = true; break
        end
        if !found
            nearest = 1
            min_d2  = (mesh_x[1]-px)^2 + (mesh_y[1]-py)^2
            @inbounds for ip in 2:npoin
                d2 = (mesh_x[ip]-px)^2 + (mesh_y[ip]-py)^2
                if d2 < min_d2; min_d2 = d2; nearest = ip; end
            end
            @inbounds for q in 1:neqs; u_interp[ipt, q] = u_mat[nearest, q]; end
        end
    end
end

# 3D variant.  Same algorithm as the 2D version, with an extra reference
# coordinate ζ and trilinear tensor-product Lagrange evaluation.
function interpolate_solution_to_alya_coords!(u_interp::Matrix{Float64},
                                              alya_coords::Matrix{Float64},
                                              u_mat::Matrix{Float64},
                                              ξ_nodes::Vector{Float64},
                                              ω::Vector{Float64},
                                              neqs::Int,
                                              elem_bboxes::Vector{NTuple{6,Float64}},
                                              bins::ElemBins3D,
                                              elem_conn::Matrix{Int},
                                              elem_x::Matrix{Float64},
                                              elem_y::Matrix{Float64},
                                              elem_z::Matrix{Float64},
                                              ψξ::Vector{Float64}, ψη::Vector{Float64}, ψζ::Vector{Float64},
                                              dψξ::Vector{Float64}, dψη::Vector{Float64}, dψζ::Vector{Float64},
                                              α::Vector{Float64},
                                              x_e::Vector{Float64}, y_e::Vector{Float64}, z_e::Vector{Float64},
                                              mesh_x::Vector{Float64},
                                              mesh_y::Vector{Float64},
                                              mesh_z::Vector{Float64})
    n_points = size(alya_coords, 1)
    ngl      = length(ξ_nodes)
    ngl3     = ngl * ngl * ngl
    npoin    = size(u_mat, 1)

    @inbounds for ipt in 1:n_points
        px = alya_coords[ipt, 1]
        py = alya_coords[ipt, 2]
        pz = alya_coords[ipt, 3]
        candidates = _bin_candidates(bins, px, py, pz)
        found = false
        for e in candidates
            bb = elem_bboxes[e]
            (px < bb[1]-1e-10 || px > bb[2]+1e-10 ||
             py < bb[3]-1e-10 || py > bb[4]+1e-10 ||
             pz < bb[5]-1e-10 || pz > bb[6]+1e-10) && continue
            @inbounds for k in 1:ngl3
                x_e[k] = elem_x[e, k]; y_e[k] = elem_y[e, k]; z_e[k] = elem_z[e, k]
            end
            ξ_ref, η_ref, ζ_ref, converged = physical_to_reference_3d(
                px, py, pz, x_e, y_e, z_e, ξ_nodes, ω, ngl,
                ψξ, ψη, ψζ, dψξ, dψη, dψζ, α)
            (!converged || abs(ξ_ref) > 1.0+1e-10 ||
                            abs(η_ref) > 1.0+1e-10 ||
                            abs(ζ_ref) > 1.0+1e-10) && continue
            evaluate_lagrange_1d!(ψξ, ξ_ref, ξ_nodes, ω)
            evaluate_lagrange_1d!(ψη, η_ref, ξ_nodes, ω)
            evaluate_lagrange_1d!(ψζ, ζ_ref, ξ_nodes, ω)
            for q in 1:neqs
                val = 0.0; idx = 1
                for k in 1:ngl, j in 1:ngl, i in 1:ngl
                    val += ψξ[i] * ψη[j] * ψζ[k] * u_mat[elem_conn[e, idx], q]
                    idx += 1
                end
                u_interp[ipt, q] = val
            end
            found = true; break
        end
        if !found
            nearest = 1
            min_d2  = (mesh_x[1]-px)^2 + (mesh_y[1]-py)^2 + (mesh_z[1]-pz)^2
            @inbounds for ip in 2:npoin
                d2 = (mesh_x[ip]-px)^2 + (mesh_y[ip]-py)^2 + (mesh_z[ip]-pz)^2
                if d2 < min_d2; min_d2 = d2; nearest = ip; end
            end
            @inbounds for q in 1:neqs; u_interp[ipt, q] = u_mat[nearest, q]; end
        end
    end
end

# ===========================================================================
# INTERPOLATION LOCATION CACHE
# ===========================================================================
#
# interpolate_solution_to_alya_coords! locates every Alya point in the
# Jexpresso mesh on every call: bin lookup, bounding-box rejection, then a
# Newton solve (physical_to_reference[_3d]) to recover the reference
# coordinates. That search is a function of the two GEOMETRIES only — it does
# not involve the solution — so on a static mesh it produces the same answer at
# every timestep, and redoing it 2000 times is pure waste.
#
# The builders below run that identical search once and store, per point, the
# owning element and the tensor-product Lagrange weights. interpolate_cached!
# then evaluates the same sum with the same weights, so the values produced are
# those the search path would have produced.
#
# Disabled automatically when the mesh can change between steps (adaptivity /
# AMR), and manually with :lcouple_cache_interp => false.
# ===========================================================================

_couple_cache_enabled(inputs) =
    get(inputs, :lcouple_cache_interp, true) !== false &&
    get(inputs, :ladapt, false) !== true &&
    get(inputs, :lamr,   false) !== true

function build_interp_cache_3d!(cpg::CouplingData,
                                alya_coords::Matrix{Float64},
                                ξ_nodes::Vector{Float64}, ω::Vector{Float64},
                                elem_bboxes::Vector{NTuple{6,Float64}},
                                bins::ElemBins3D,
                                elem_conn::Matrix{Int},
                                elem_x::Matrix{Float64},
                                elem_y::Matrix{Float64},
                                elem_z::Matrix{Float64},
                                ψξ::Vector{Float64}, ψη::Vector{Float64}, ψζ::Vector{Float64},
                                dψξ::Vector{Float64}, dψη::Vector{Float64}, dψζ::Vector{Float64},
                                α::Vector{Float64},
                                x_e::Vector{Float64}, y_e::Vector{Float64}, z_e::Vector{Float64},
                                mesh_x::Vector{Float64},
                                mesh_y::Vector{Float64},
                                mesh_z::Vector{Float64})
    n_points = size(alya_coords, 1)
    ngl      = length(ξ_nodes)
    nb       = ngl * ngl * ngl
    npoin    = length(mesh_x)

    elem = zeros(Int, n_points)
    near = zeros(Int, n_points)
    wts  = zeros(Float64, nb, n_points)
    conn = zeros(Int, nb, n_points)

    @inbounds for ipt in 1:n_points
        px = alya_coords[ipt, 1]
        py = alya_coords[ipt, 2]
        pz = alya_coords[ipt, 3]
        found = false
        for e in _bin_candidates(bins, px, py, pz)
            bb = elem_bboxes[e]
            (px < bb[1]-1e-10 || px > bb[2]+1e-10 ||
             py < bb[3]-1e-10 || py > bb[4]+1e-10 ||
             pz < bb[5]-1e-10 || pz > bb[6]+1e-10) && continue
            for k in 1:nb
                x_e[k] = elem_x[e, k]; y_e[k] = elem_y[e, k]; z_e[k] = elem_z[e, k]
            end
            ξ_ref, η_ref, ζ_ref, converged = physical_to_reference_3d(
                px, py, pz, x_e, y_e, z_e, ξ_nodes, ω, ngl,
                ψξ, ψη, ψζ, dψξ, dψη, dψζ, α)
            (!converged || abs(ξ_ref) > 1.0+1e-10 ||
                            abs(η_ref) > 1.0+1e-10 ||
                            abs(ζ_ref) > 1.0+1e-10) && continue
            evaluate_lagrange_1d!(ψξ, ξ_ref, ξ_nodes, ω)
            evaluate_lagrange_1d!(ψη, η_ref, ξ_nodes, ω)
            evaluate_lagrange_1d!(ψζ, ζ_ref, ξ_nodes, ω)
            idx = 1
            for k in 1:ngl, j in 1:ngl, i in 1:ngl
                wts[idx, ipt]  = ψξ[i] * ψη[j] * ψζ[k]
                conn[idx, ipt] = elem_conn[e, idx]
                idx += 1
            end
            elem[ipt] = e
            found = true
            break
        end
        if !found
            nearest = 1
            min_d2  = (mesh_x[1]-px)^2 + (mesh_y[1]-py)^2 + (mesh_z[1]-pz)^2
            for ip in 2:npoin
                d2 = (mesh_x[ip]-px)^2 + (mesh_y[ip]-py)^2 + (mesh_z[ip]-pz)^2
                if d2 < min_d2; min_d2 = d2; nearest = ip; end
            end
            near[ipt] = nearest
        end
    end

    cpg.interp_elem = elem
    cpg.interp_near = near
    cpg.interp_wts  = wts
    cpg.interp_conn = conn
    return count(!=(0), elem)
end

function build_interp_cache_2d!(cpg::CouplingData,
                                alya_coords::Matrix{Float64},
                                ξ_nodes::Vector{Float64}, ω::Vector{Float64},
                                elem_bboxes::Vector{NTuple{4,Float64}},
                                bins::ElemBins,
                                elem_conn::Matrix{Int},
                                elem_x::Matrix{Float64},
                                elem_y::Matrix{Float64},
                                ψξ::Vector{Float64}, ψη::Vector{Float64},
                                dψξ::Vector{Float64}, dψη::Vector{Float64},
                                α::Vector{Float64},
                                x_e::Vector{Float64}, y_e::Vector{Float64},
                                mesh_x::Vector{Float64},
                                mesh_y::Vector{Float64})
    n_points = size(alya_coords, 1)
    ngl      = length(ξ_nodes)
    nb       = ngl * ngl
    npoin    = length(mesh_x)

    elem = zeros(Int, n_points)
    near = zeros(Int, n_points)
    wts  = zeros(Float64, nb, n_points)
    conn = zeros(Int, nb, n_points)

    @inbounds for ipt in 1:n_points
        px = alya_coords[ipt, 1]
        py = alya_coords[ipt, 2]
        found = false
        for e in _bin_candidates(bins, px, py)
            bb = elem_bboxes[e]
            (px < bb[1]-1e-10 || px > bb[2]+1e-10 ||
             py < bb[3]-1e-10 || py > bb[4]+1e-10) && continue
            for k in 1:nb
                x_e[k] = elem_x[e, k]; y_e[k] = elem_y[e, k]
            end
            ξ_ref, η_ref, converged = physical_to_reference(
                px, py, x_e, y_e, ξ_nodes, ω, ngl, ψξ, ψη, dψξ, dψη, α)
            (!converged || abs(ξ_ref) > 1.0+1e-10 || abs(η_ref) > 1.0+1e-10) && continue
            evaluate_lagrange_1d!(ψξ, ξ_ref, ξ_nodes, ω)
            evaluate_lagrange_1d!(ψη, η_ref, ξ_nodes, ω)
            idx = 1
            for j in 1:ngl, i in 1:ngl
                wts[idx, ipt]  = ψξ[i] * ψη[j]
                conn[idx, ipt] = elem_conn[e, idx]
                idx += 1
            end
            elem[ipt] = e
            found = true
            break
        end
        if !found
            nearest = 1
            min_d2  = (mesh_x[1]-px)^2 + (mesh_y[1]-py)^2
            for ip in 2:npoin
                d2 = (mesh_x[ip]-px)^2 + (mesh_y[ip]-py)^2
                if d2 < min_d2; min_d2 = d2; nearest = ip; end
            end
            near[ipt] = nearest
        end
    end

    cpg.interp_elem = elem
    cpg.interp_near = near
    cpg.interp_wts  = wts
    cpg.interp_conn = conn
    return count(!=(0), elem)
end

# Per-step evaluation against the cache. Same arithmetic as the search path's
# inner loop, with the search skipped.
function interpolate_cached!(u_interp::Matrix{Float64},
                             u_mat::Matrix{Float64},
                             neqs::Int,
                             interp_elem::Vector{Int},
                             interp_near::Vector{Int},
                             interp_wts::Matrix{Float64},
                             interp_conn::Matrix{Int})
    n_points = length(interp_elem)
    nb       = size(interp_wts, 1)
    @inbounds for ipt in 1:n_points
        if interp_elem[ipt] == 0
            ip = interp_near[ipt]
            for q in 1:neqs
                u_interp[ipt, q] = u_mat[ip, q]
            end
        else
            for q in 1:neqs
                val = 0.0
                # Column ipt of both arrays: contiguous in idx.
                for idx in 1:nb
                    val += interp_wts[idx, ipt] * u_mat[interp_conn[idx, ipt], q]
                end
                u_interp[ipt, q] = val
            end
        end
    end
end

# Report the cache totals over ALL Jexpresso ranks: a point that no rank locates
# takes its nearest node's value instead of the interpolant, so the two numbers
# should be equal. Collective on the Jexpresso communicator; every rank builds
# its cache at the same exchange.
function _report_interp_cache(cpg::CouplingData, nloc::Int, n_points::Int)
    tot = MPI.Allreduce(Int[nloc, n_points], MPI.SUM, get_mpi_comm())
    if cpg.lrank == 0
        println("[coupling] interpolation cache built: $(tot[1])/$(tot[2]) ",
                "points located in elements (rest use nearest-node). ",
                "Per-step point search now skipped.")
        flush(stdout)
    end
end

# ===========================================================================
# ALYA COORDINATE EXTRACTION
# ===========================================================================

function extract_local_alya_coordinates(mesh, coupling_data, local_comm, world_comm;
                                        block_size::NTuple{3,Int}=(64,64,64),
                                        use_cropping::Bool=true,
                                        ξ_nodes::Union{Nothing,Vector{Float64}}=nothing)
    _je_dry_alya_grid!(coupling_data, mesh, local_comm)
    ndime      = coupling_data[:ndime]
    alya2world = coupling_data[:alya2world]
    @assert ndime == 2 || ndime == 3 "Only ndime==2 or ndime==3 supported"
    @assert length(alya2world) > 0   "alya2world must be non-empty"

    rem_min = Float64.(coupling_data[:rem_min])
    rem_max = Float64.(coupling_data[:rem_max])
    rem_nx  = Int.(coupling_data[:rem_nx])

    rem_dx = zeros(Float64, 3)
    for d in 1:ndime
        rem_dx[d] = rem_nx[d] > 1 ? (rem_max[d]-rem_min[d]) / (rem_nx[d]-1) : 0.0
    end

    nmax        = rem_nx[1] * rem_nx[2] * rem_nx[3]
    nranks_alya = length(alya2world)
    alya_worker_indices = [k for k in 1:nranks_alya if alya2world[k] != Int32(0)]
    nworkers_alya = length(alya_worker_indices)

    # Alya's local rank 0 is a master that owns no grid points — the proxy
    # splits the grid over its ranks 1..asize-1 (see
    # AlyaProxy/alya_all2all_time_loop.f90, "Alya local rank 0 owns no
    # points"). So a single Alya rank has NO workers, no point is ever
    # assigned, and the coupling silently degrades to nothing: Alya receives
    # zero values, races through its time loop, writes its VTS files before
    # Jexpresso has sent anything, and the two codes never actually couple.
    #
    # That used to be a warning and the run continued. It cannot produce a
    # meaningful result, so fail loudly instead — the fix is one character in
    # the launch line.
    if nworkers_alya == 0
        error("""
        Coupled run misconfigured: Alya has no worker ranks (alya2world=$(alya2world)).

        Alya's rank 0 is a master that owns no grid points; the grid is split
        over its ranks 1..N-1. Launching Alya with a single rank therefore
        assigns zero points and the codes do not couple at all.

        Give Alya at least TWO ranks:
            ./run_coupled.sh 2 2
            mpirun -np 2 ./AlyaProxy/Alya.x : -np 2 julia --project=. ./src/Jexpresso.jl <eqs> <case>

        Alya's rank count must be (number of grid-owning workers + 1).
        """)
    end

    r_w  = mod(nmax, nworkers_alya)
    np_w = div(nmax, nworkers_alya)

    xmin_local = minimum(@view(mesh.coords[1,:])); xmax_local = maximum(@view(mesh.coords[1,:]))
    ymin_local = minimum(@view(mesh.coords[2,:])); ymax_local = maximum(@view(mesh.coords[2,:]))
    zmin_local = ndime == 3 ? minimum(@view(mesh.coords[3,:])) : 0.0
    zmax_local = ndime == 3 ? maximum(@view(mesh.coords[3,:])) : 0.0
    tol = 1e-10

    lrank = MPI.Comm_rank(local_comm)
    wrank = _je_world_rank(world_comm)

    use_elem_containment = (ξ_nodes !== nothing && ndime == 2)
    if use_elem_containment
        ω_bary    = barycentric_weights(ξ_nodes)
        nelem_loc = _num_elems(mesh)
        ngl_loc   = mesh.ngl
        ngl2_loc  = ngl_loc * ngl_loc
        gc_loc    = _make_conn_accessor(mesh)

        local_elem_bboxes = Vector{NTuple{4,Float64}}(undef, nelem_loc)
        @inbounds for e in 1:nelem_loc
            ns = gc_loc(e)
            local_elem_bboxes[e] = (minimum(mesh.coords[1,ns]), maximum(mesh.coords[1,ns]),
                                    minimum(mesh.coords[2,ns]), maximum(mesh.coords[2,ns]))
        end
        local_elem_bins = _build_elem_bins(local_elem_bboxes; bins_per_dim=64)

        local_ex = Matrix{Float64}(undef, nelem_loc, ngl2_loc)
        local_ey = Matrix{Float64}(undef, nelem_loc, ngl2_loc)
        @inbounds for e in 1:nelem_loc
            ns = gc_loc(e)
            for k in 1:ngl2_loc
                local_ex[e, k] = mesh.coords[1,ns[k]]
                local_ey[e, k] = mesh.coords[2,ns[k]]
            end
        end

        ψξ_s  = Vector{Float64}(undef, ngl_loc)
        ψη_s  = Vector{Float64}(undef, ngl_loc)
        dψξ_s = Vector{Float64}(undef, ngl_loc)
        dψη_s = Vector{Float64}(undef, ngl_loc)
        α_s   = Vector{Float64}(undef, ngl_loc)

        @inline function in_any_local_elem(px::Float64, py::Float64)
            for e in _bin_candidates(local_elem_bins, px, py)
                bb = local_elem_bboxes[e]
                (px < bb[1]-1e-10 || px > bb[2]+1e-10 ||
                 py < bb[3]-1e-10 || py > bb[4]+1e-10) && continue
                ξr, ηr, conv = physical_to_reference(
                    px, py, @view(local_ex[e,:]), @view(local_ey[e,:]),
                    ξ_nodes, ω_bary, ngl_loc, ψξ_s, ψη_s, dψξ_s, dψη_s, α_s)
                (conv && abs(ξr) <= 1.0+1e-10 && abs(ηr) <= 1.0+1e-10) && return true
            end
            return false
        end
    end

    @inline idx_to_xyz(i1,i2,i3) = (rem_min[1]+i1*rem_dx[1],
                                     rem_min[2]+i2*rem_dx[2],
                                     rem_min[3]+i3*rem_dx[3])
    @inline idx_to_ipoin(i1,i2,i3) = i1 + rem_nx[1]*(i2 + rem_nx[2]*i3) + 1

    @inline function inside_local(x,y,z)
        ndime == 2 ? (x >= xmin_local-tol && x <= xmax_local+tol &&
                      y >= ymin_local-tol && y <= ymax_local+tol) :
                     (x >= xmin_local-tol && x <= xmax_local+tol &&
                      y >= ymin_local-tol && y <= ymax_local+tol &&
                      z >= zmin_local-tol && z <= zmax_local+tol)
    end

    @inline function owner_alya_rank(ipoin::Int)
        iworker = ipoin <= r_w*(np_w+1) ? div(ipoin-1, np_w+1) :
                                          r_w + div(ipoin - r_w*(np_w+1) - 1, np_w)
        return alya_worker_indices[iworker + 1]
    end

    @inline function crop_1d(minA, dx, nx, minB, maxB)
        nx <= 1 && return 0, 0
        ilo = max(0,    Int(clamp(floor((minB-minA)/dx + 1e-12), 0, nx-1)) - 1)
        ihi = min(nx-1, Int(clamp( ceil((maxB-minA)/dx - 1e-12), 0, nx-1)) + 1)
        return ilo, ihi
    end

    i1_lo, i1_hi = 0, rem_nx[1]-1
    i2_lo, i2_hi = 0, rem_nx[2]-1
    i3_lo, i3_hi = 0, ndime == 3 ? rem_nx[3]-1 : 0

    if use_cropping
        rem_nx[1] > 1 && ((i1_lo, i1_hi) = crop_1d(rem_min[1], rem_dx[1], rem_nx[1], xmin_local-tol, xmax_local+tol))
        rem_nx[2] > 1 && ((i2_lo, i2_hi) = crop_1d(rem_min[2], rem_dx[2], rem_nx[2], ymin_local-tol, ymax_local+tol))
        ndime == 3 && rem_nx[3] > 1 &&
            ((i3_lo, i3_hi) = crop_1d(rem_min[3], rem_dx[3], rem_nx[3], zmin_local-tol, zmax_local+tol))
        if i1_lo > i1_hi || i2_lo > i2_hi || i3_lo > i3_hi
            println("[extract] (lrank=$lrank) no overlap with local domain.")
            flush(stdout)
            return zeros(Float64, 0, ndime), Int32[], Int32[]
        end
    end

    Bx, By, Bz = block_size
    Bx = max(1,Bx); By = max(1,By); Bz = max(1, ndime==3 ? Bz : 1)
    est = (i1_hi-i1_lo+1)*(i2_hi-i2_lo+1)*(i3_hi-i3_lo+1)
    X = Float64[]; Y = Float64[]; Z = Float64[]
    ids = Int32[]; owners = Int32[]
    sizehint!(X, est); sizehint!(Y, est)
    ndime == 3 && sizehint!(Z, est)
    sizehint!(ids, est); sizehint!(owners, est)

    @inline bin_bbox(i1s,i1e,i2s,i2e,i3s,i3e) =
        (rem_min[1]+i1s*rem_dx[1], rem_min[1]+i1e*rem_dx[1],
         rem_min[2]+i2s*rem_dx[2], rem_min[2]+i2e*rem_dx[2],
         rem_min[3]+i3s*rem_dx[3], rem_min[3]+i3e*rem_dx[3])

    @inline function outside_local(xmn,xmx,ymn,ymx,zmn,zmx)
        ndime==2 ? (xmx<xmin_local-tol || xmn>xmax_local+tol ||
                    ymx<ymin_local-tol || ymn>ymax_local+tol) :
                   (xmx<xmin_local-tol || xmn>xmax_local+tol ||
                    ymx<ymin_local-tol || ymn>ymax_local+tol ||
                    zmx<zmin_local-tol || zmn>zmax_local+tol)
    end

    @inline function inside_box(xmn,xmx,ymn,ymx,zmn,zmx)
        ndime==2 ? (xmn>=xmin_local-tol && xmx<=xmax_local+tol &&
                    ymn>=ymin_local-tol && ymx<=ymax_local+tol) :
                   (xmn>=xmin_local-tol && xmx<=xmax_local+tol &&
                    ymn>=ymin_local-tol && ymx<=ymax_local+tol &&
                    zmn>=zmin_local-tol && zmx<=zmax_local+tol)
    end

    for i3s in i3_lo:Bz:i3_hi
        i3e = min(i3s+Bz-1, i3_hi)
        for i2s in i2_lo:By:i2_hi
            i2e = min(i2s+By-1, i2_hi)
            for i1s in i1_lo:Bx:i1_hi
                i1e = min(i1s+Bx-1, i1_hi)
                bxmn,bxmx,bymn,bymx,bzmn,bzmx = bin_bbox(i1s,i1e,i2s,i2e,i3s,i3e)
                outside_local(bxmn,bxmx,bymn,bymx,bzmn,bzmx) && continue
                if !use_elem_containment && inside_box(bxmn,bxmx,bymn,bymx,bzmn,bzmx)
                    @inbounds for i3 in i3s:i3e, i2 in i2s:i2e, i1 in i1s:i1e
                        x,y,z = idx_to_xyz(i1,i2,i3)
                        ipoin = idx_to_ipoin(i1,i2,i3)
                        push!(X,x); push!(Y,y); ndime==3 && push!(Z,z)
                        push!(ids, Int32(ipoin))
                        push!(owners, Int32(alya2world[owner_alya_rank(ipoin)]))
                    end
                else
                    @inbounds for i3 in i3s:i3e, i2 in i2s:i2e, i1 in i1s:i1e
                        x,y,z = idx_to_xyz(i1,i2,i3)
                        accept = use_elem_containment ? in_any_local_elem(x, y) :
                                                        inside_local(x,y,z)
                        accept || continue
                        ipoin = idx_to_ipoin(i1,i2,i3)
                        push!(X,x); push!(Y,y); ndime==3 && push!(Z,z)
                        push!(ids, Int32(ipoin))
                        push!(owners, Int32(alya2world[owner_alya_rank(ipoin)]))
                    end
                end
            end
        end
    end

    n_local = length(ids)

    local_claim = fill(Int32(-1), nmax)
    @inbounds for i in 1:n_local; local_claim[Int(ids[i])] = Int32(lrank); end
    global_claim = MPI.Allreduce(local_claim, MPI.MAX, local_comm)

    if n_local > 0
        keep = [global_claim[Int(ids[i])] == Int32(lrank) for i in 1:n_local]
        if !all(keep)
            X = X[keep]; Y = Y[keep]
            ndime == 3 && (Z = Z[keep])
            ids = ids[keep]; owners = owners[keep]
            n_local = length(ids)
            println("[extract] (lrank=$lrank) after phase-1 dedup: $n_local points kept.")
            flush(stdout)
        end
    end

    rescue_claim = fill(Int32(typemax(Int32)), nmax)
    for gid in 1:nmax
        global_claim[gid] != -1 && continue
        i1 = (gid-1) % rem_nx[1]
        i2 = div(gid-1, rem_nx[1]) % rem_nx[2]
        i3 = div(gid-1, rem_nx[1]*rem_nx[2])
        x,y,z = idx_to_xyz(i1,i2,i3)
        inside_local(x,y,z) || continue
        rescue_claim[gid] = Int32(lrank)
    end
    global_rescue = MPI.Allreduce(rescue_claim, MPI.MIN, local_comm)

    n_rescued = 0
    for gid in 1:nmax
        global_claim[gid] != -1             && continue
        global_rescue[gid] == typemax(Int32) && continue
        global_rescue[gid] != Int32(lrank)   && continue
        i1 = (gid-1) % rem_nx[1]
        i2 = div(gid-1, rem_nx[1]) % rem_nx[2]
        i3 = div(gid-1, rem_nx[1]*rem_nx[2])
        x,y,z = idx_to_xyz(i1,i2,i3)
        push!(X,x); push!(Y,y); ndime==3 && push!(Z,z)
        push!(ids, Int32(gid))
        push!(owners, Int32(alya2world[owner_alya_rank(gid)]))
        n_rescued += 1
    end
    n_local = length(ids)
    n_rescued > 0 && println("[extract] (lrank=$lrank) rescued $n_rescued unclaimed points.")

    alya_local_coords = zeros(Float64, n_local, ndime)
    @inbounds for i in 1:n_local
        alya_local_coords[i,1] = X[i]
        alya_local_coords[i,2] = Y[i]
        ndime == 3 && (alya_local_coords[i,3] = Z[i])
    end

    if n_local > 1
        perm  = sortperm(collect(zip(owners, ids)))
        alya_local_coords = alya_local_coords[perm, :]
        ids    = ids[perm]
        owners = owners[perm]
    end

    println("[extract] (lrank=$lrank, wrank=$wrank) collected $n_local Alya points.")
    flush(stdout)
    return alya_local_coords, ids, owners
end

# ===========================================================================
# DIAGNOSTICS
# ===========================================================================

function build_alya_point_ownership_map(mesh, coupling_data, local_comm, world_comm)
    _je_dry_alya_grid!(coupling_data, mesh, local_comm)
    ndime      = coupling_data[:ndime]
    rem_min    = coupling_data[:rem_min]
    rem_max    = coupling_data[:rem_max]
    rem_nx     = coupling_data[:rem_nx]
    alya2world = coupling_data[:alya2world]
    wrank = _je_world_rank(world_comm)
    lrank = MPI.Comm_rank(local_comm)
    rem_dx = zeros(Float64, 3)
    for idim in 1:ndime
        rem_dx[idim] = rem_nx[idim] > 1 ?
            (rem_max[idim]-rem_min[idim])/(rem_nx[idim]-1) : 0.0
    end
    nmax   = rem_nx[1]*rem_nx[2]*rem_nx[3]
    xmin_l = minimum(@view(mesh.coords[1,:])); xmax_l = maximum(@view(mesh.coords[1,:]))
    ymin_l = minimum(@view(mesh.coords[2,:])); ymax_l = maximum(@view(mesh.coords[2,:]))
    zmin_l = ndime==3 ? minimum(@view(mesh.coords[3,:])) : 0.0
    zmax_l = ndime==3 ? maximum(@view(mesh.coords[3,:])) : 0.0
    tol    = 1e-10
    local_coords      = zeros(Float64, nmax, ndime)
    local_owner_jrank = fill(Int32(-1), nmax)
    local_owner_wrank = fill(Int32(-1), nmax)
    for ipoin in 1:nmax
        i0  = ipoin - 1
        ri3 = div(i0, rem_nx[1]*rem_nx[2])
        ri2 = div(i0 - ri3*rem_nx[1]*rem_nx[2], rem_nx[1])
        ri1 = mod(i0 - ri3*rem_nx[1]*rem_nx[2] - ri2*rem_nx[1], rem_nx[1])
        x = [rem_min[1]+ri1*rem_dx[1], rem_min[2]+ri2*rem_dx[2], rem_min[3]+ri3*rem_dx[3]]
        for d in 1:ndime; local_coords[ipoin,d] = x[d]; end
        in_r = ndime==2 ? (x[1]>=xmin_l-tol && x[1]<=xmax_l+tol &&
                           x[2]>=ymin_l-tol && x[2]<=ymax_l+tol) :
                          (x[1]>=xmin_l-tol && x[1]<=xmax_l+tol &&
                           x[2]>=ymin_l-tol && x[2]<=ymax_l+tol &&
                           x[3]>=zmin_l-tol && x[3]<=zmax_l+tol)
        if in_r
            local_owner_jrank[ipoin] = lrank
            local_owner_wrank[ipoin] = wrank
        end
    end
    global_owner_jrank = MPI.Allreduce(local_owner_jrank, MPI.MAX, local_comm)
    global_owner_wrank = MPI.Allreduce(local_owner_wrank, MPI.MAX, local_comm)
    return Alya_Point_Ownership(local_coords, global_owner_jrank, global_owner_wrank,
                                collect(Int32(1):Int32(nmax)), Int32(ndime))
end

function print_alya_point_ownership(ownership, coupling_data; max_points_to_print=20, only_owned=false)
    MPI.Comm_rank(get_mpi_comm()) != 0 && return
    npoints = length(ownership.alya_point_id)
    ndime   = ownership.ndime
    n_owned = count(x -> x >= 0, ownership.owner_jrank)
    println("\n" * "="^70); println("Alya Point Ownership Map"); println("="^70)
    println("Total Alya points: $npoints  (owned: $n_owned, unowned: $(npoints-n_owned))")
    println("-"^70)
    n_to_print = max_points_to_print < 0 ? npoints : max_points_to_print
    printed = 0
    for i in 1:npoints
        only_owned && ownership.owner_jrank[i] < 0 && continue
        if printed >= n_to_print
            remaining = only_owned ? count(x->x>=0, ownership.owner_jrank[i+1:end]) : npoints-i
            remaining > 0 && println("... ($remaining more not shown)")
            break
        end
        coord_str = ndime==2 ?
            @sprintf("(%10.2f, %10.2f)", ownership.alya_coords[i,1], ownership.alya_coords[i,2]) :
            @sprintf("(%10.2f, %10.2f, %10.2f)", ownership.alya_coords[i,1],
                     ownership.alya_coords[i,2], ownership.alya_coords[i,3])
        jr = ownership.owner_jrank[i]; wr = ownership.owner_wrank[i]
        owner_str = jr >= 0 ? @sprintf("Jexpresso rank %d (world rank %d)", jr, wr) : "NOT OWNED"
        println(@sprintf("%8d | %s | %s", ownership.alya_point_id[i], coord_str, owner_str))
        printed += 1
    end
    println("="^70); println(); flush(stdout)
end

function verify_alya_point_distribution(ownership, coupling_data)
    MPI.Comm_rank(get_mpi_comm()) != 0 && return
    lsize   = MPI.Comm_size(get_mpi_comm())
    npoints = length(ownership.alya_point_id)
    println("\n" * "="^70); println("Alya Point Distribution Statistics"); println("="^70)
    pts_per_rank = zeros(Int, lsize)
    for i in 1:npoints
        jr = ownership.owner_jrank[i]
        jr >= 0 && (pts_per_rank[jr+1] += 1)
    end
    for r in 0:lsize-1
        println(@sprintf("  Jexpresso rank %d: %d points (%.1f%%)",
                r, pts_per_rank[r+1], 100.0*pts_per_rank[r+1]/npoints))
    end
    println("-"^70)
    n_unowned = count(x->x<0, ownership.owner_jrank)
    n_unowned > 0 ? println("WARNING: $n_unowned Alya points are not owned by any Jexpresso rank!") :
                    println("✓ All Alya points are owned by Jexpresso ranks")
    println("="^70); println(); flush(stdout)
end

# ===========================================================================
# COUPLING SETUP ORCHESTRATOR
# ===========================================================================
#    setup_coupling_and_mesh(world, lsize, inputs, nranks, distribute, rank,
#                            OUTPUT_DIR, TFloat; send_coords=false)
#
# Set up the coupled simulation.
#
# Keyword argument
# - `send_coords=false` *(default)*: Julia interpolates the solution and sends
#   **velocity** components `[u, v, ...]` (columns `2:neqs-1`) to Alya each step.
# - `send_coords=true`: Julia treats the Jexpresso mesh coordinates `[x, y, …]`
#   as a field, interpolates them to the Alya grid point locations using the same
#   SEM Lagrange pipeline as for velocity, and sends the interpolated coordinates
#   (useful for verifying that the interpolation is locating points correctly).
#
# Both modes produce a buffer of shape `[npoin × ndime]` with the same
# field-fastest layout, so Alya's receive path is identical either way.
# ===========================================================================
function setup_coupling_and_mesh(world, lsize, inputs, nranks, distribute, rank,
                                 OUTPUT_DIR, TFloat;
                                 send_coords::Bool = SEND_COORDS)
    
    if rank == 1
        println("[setup_coupling] JIT ... — starting mesh setup")
    end
    je_receive_alya_data(world, lsize)
    coupling_data = get_coupling_data()
    local_comm    = get_mpi_comm()
    lrank         = MPI.Comm_rank(local_comm)
    wsize         = _je_world_size(world)

    # Sign-of-life print: appears as soon as setup_coupling_and_mesh has been
    # JIT-compiled.  This breaks up the otherwise-silent period between
    # je_receive_alya_data and the "Read gmsh grid" message from sem_setup.
    if lrank == 0
        println("[setup_coupling] JIT done — starting mesh setup")
        flush(stdout)
    end

    t_sem = @elapsed begin
        sem, partitioned_model = sem_setup(inputs, nranks, distribute)
        if inputs[:backend] != CPU()
            convert_mesh_arrays!(sem.mesh.SD, sem.mesh, inputs[:backend], inputs)
        end
    end
    lrank == 0 && (@printf("[setup_coupling] sem_setup done in %.2f s\n", t_sem); flush(stdout))

    t_geom = @elapsed begin
        if JEXPRESSO_PREFETCHED_ALYA_COORDS[] !== nothing
            alya_local_coords, alya_local_ids, alya_owner_ranks =
                JEXPRESSO_PREFETCHED_ALYA_COORDS[]
            lrank == 0 && println("[setup_coupling] using prefetched geometry")
        else
            alya_local_coords, alya_local_ids, alya_owner_ranks =
                extract_local_alya_coordinates(sem.mesh, coupling_data, local_comm, world;
                                               block_size=(64,64,64), use_cropping=true,
                                               ξ_nodes=Vector{Float64}(sem.ξ))
        end
    end
    lrank == 0 && (@printf("[setup_coupling] geometry done in %.2f s\n", t_geom); flush(stdout))

    if JEXPRESSO_EARLY_SYNC_DONE[]
        # Barrier + Alltoall + send already done before with_mpi; reuse results.
        npoin_send    = JEXPRESSO_EARLY_NPOIN_SEND[]
        send_to_ranks = JEXPRESSO_EARLY_SEND_TO_RANKS[]
        lrank == 0 && println("[setup_coupling] early-sync already done — skipping Barrier/Alltoall/send")
    else
        npoin_send = zeros(Int32, wsize)
        for wr in alya_owner_ranks; npoin_send[wr+1] += 1; end
        send_to_ranks = Int32[i-1 for i in 1:wsize if npoin_send[i] > 0]

        lrank == 0 && (println("[setup_coupling] Alltoall to exchange point counts…"); flush(stdout))

        recv_counts_from_alya = zeros(Int32, wsize)
        if !_je_dry()
            MPI.Barrier(world)
            MPI.Alltoall!(Vector{Int32}(npoin_send), recv_counts_from_alya, 1, world)
        end

        je_send_node_list(Int32.(alya_local_ids), alya_owner_ranks, send_to_ranks, world)
    end

    verify_coupling_communication_pattern(npoin_send, alya_owner_ranks, alya_local_ids,
                                          coupling_data, local_comm, world)

    if lrank == 0
        println("[setup_coupling] Send pattern: ",
                [(i-1, npoin_send[i]) for i in 1:wsize if npoin_send[i]>0])
        println("[setup_coupling] send_coords=$send_coords  ",
                send_coords ? "→ sending COORDINATES each step" :
                              "→ sending VELOCITY each step")
        flush(stdout)
    end

    ownership = build_alya_point_ownership_map(sem.mesh, coupling_data, local_comm, world)
    print_alya_point_ownership(ownership, coupling_data; max_points_to_print=20, only_owned=true)
    verify_alya_point_distribution(ownership, coupling_data)

    qp    = initialize(sem.mesh.SD, 0, sem.mesh, inputs, OUTPUT_DIR, TFloat)
    ndime = coupling_data[:ndime]

    # In velocity mode nfields = neqs-2 must equal ndime (Alya's assumption).
    # In coords mode nfields is always ndime, so no additional check is needed.
    if !send_coords
        @assert qp.neqs - 2 == ndime """
            nfields mismatch: Julia sends $(qp.neqs-2) velocity fields (neqs-2)
            but Alya expects ndime=$ndime.
        """
    end

    coupling = CouplingData(
        npoin_recv      = zeros(Int32, wsize),
        npoin_send      = npoin_send,
        recv_from_ranks = Int32[],
        send_to_ranks   = send_to_ranks,
        comm_world      = world,
        lrank           = lrank,
        neqs            = qp.neqs,
        ndime           = ndime,
        send_coords     = send_coords,
    )

    coupling.send_bufs = [zeros(Float64, npoin_send[i] * ndime) for i in 1:wsize]

    coupling.alya_local_coords = alya_local_coords
    coupling.alya_local_ids    = alya_local_ids
    coupling.alya_owner_ranks  = alya_owner_ranks

    let mesh  = sem.mesh,
        nelem = _num_elems(sem.mesh),
        ngl   = sem.mesh.ngl,
        gc    = _make_conn_accessor(sem.mesh)

        if ndime == 3
            ngln    = ngl * ngl * ngl
            bb3     = Vector{NTuple{6,Float64}}(undef, nelem)
            @inbounds for e in 1:nelem
                ns = gc(e)
                bb3[e] = (minimum(mesh.coords[1,ns]), maximum(mesh.coords[1,ns]),
                          minimum(mesh.coords[2,ns]), maximum(mesh.coords[2,ns]),
                          minimum(mesh.coords[3,ns]), maximum(mesh.coords[3,ns]))
            end
            coupling.elem_bboxes = bb3
            coupling.interp_bins = _build_elem_bins(bb3; bins_per_dim=64)

            conn_mat = Matrix{Int}(undef, nelem, ngln)
            ex_mat   = Matrix{Float64}(undef, nelem, ngln)
            ey_mat   = Matrix{Float64}(undef, nelem, ngln)
            ez_mat   = Matrix{Float64}(undef, nelem, ngln)
            @inbounds for e in 1:nelem
                ns = gc(e)
                for k in 1:ngln
                    conn_mat[e,k] = ns[k]
                    ex_mat[e,k]   = mesh.coords[1,ns[k]]
                    ey_mat[e,k]   = mesh.coords[2,ns[k]]
                    ez_mat[e,k]   = mesh.coords[3,ns[k]]
                end
            end
            coupling.elem_conn = conn_mat
            coupling.elem_x    = ex_mat
            coupling.elem_y    = ey_mat
            coupling.elem_z    = ez_mat
        else
            ngl2 = ngl * ngl
            bb = Vector{NTuple{4,Float64}}(undef, nelem)
            @inbounds for e in 1:nelem
                ns = gc(e)
                bb[e] = (minimum(mesh.coords[1,ns]), maximum(mesh.coords[1,ns]),
                         minimum(mesh.coords[2,ns]), maximum(mesh.coords[2,ns]))
            end
            coupling.elem_bboxes = bb
            coupling.interp_bins = _build_elem_bins(bb; bins_per_dim=64)

            conn_mat = Matrix{Int}(undef, nelem, ngl2)
            ex_mat   = Matrix{Float64}(undef, nelem, ngl2)
            ey_mat   = Matrix{Float64}(undef, nelem, ngl2)
            @inbounds for e in 1:nelem
                ns = gc(e)
                for k in 1:ngl2
                    conn_mat[e,k] = ns[k]
                    ex_mat[e,k]   = mesh.coords[1,ns[k]]
                    ey_mat[e,k]   = mesh.coords[2,ns[k]]
                end
            end
            coupling.elem_conn = conn_mat
            coupling.elem_x    = ex_mat
            coupling.elem_y    = ey_mat
        end

        ξ_nodes_v        = Vector{Float64}(sem.ξ)
        coupling.ξ_nodes_ref = ξ_nodes_v
        coupling.ω_bary      = barycentric_weights(ξ_nodes_v)

        ngln_scratch = ndime == 3 ? ngl*ngl*ngl : ngl*ngl
        coupling.ψξ_scratch  = Vector{Float64}(undef, ngl)
        coupling.ψη_scratch  = Vector{Float64}(undef, ngl)
        coupling.dψξ_scratch = Vector{Float64}(undef, ngl)
        coupling.dψη_scratch = Vector{Float64}(undef, ngl)
        coupling.α_scratch   = Vector{Float64}(undef, ngl)
        coupling.x_e_scratch = Vector{Float64}(undef, ngln_scratch)
        coupling.y_e_scratch = Vector{Float64}(undef, ngln_scratch)
        if ndime == 3
            coupling.ψζ_scratch  = Vector{Float64}(undef, ngl)
            coupling.dψζ_scratch = Vector{Float64}(undef, ngl)
            coupling.z_e_scratch = Vector{Float64}(undef, ngln_scratch)
        end

        coupling.qout     = zeros(Float64, mesh.npoin,             coupling.neqs)
        coupling.u_interp = zeros(Float64, length(alya_local_ids), coupling.neqs)
    end

    return coupling, sem, partitioned_model, qp
end

# ===========================================================================
# TIME-LOOP DATA EXCHANGE
# ===========================================================================

# Pack Alya coordinates [x, y, ...] into send buffers — coord-fastest layout,
# identical to the field-fastest velocity layout Alya already expects.
function pack_coord_data!(cpg::CouplingData,
                          alya_coords::Matrix{Float64},
                          alya_owner_ranks::Vector{Int32})
    n_local = size(alya_coords, 1)
    ndime   = cpg.ndime
    wsize   = length(cpg.npoin_send)
    for i in 1:wsize; fill!(cpg.send_bufs[i], 0.0); end
    send_offsets = zeros(Int, wsize)
    @inbounds for i in 1:n_local
        bidx = alya_owner_ranks[i] + 1
        cpg.npoin_send[bidx] > 0 || continue
        off = send_offsets[bidx]
        for d in 1:ndime
            cpg.send_bufs[bidx][off+d] = alya_coords[i, d]
        end
        send_offsets[bidx] += ndime
    end
end

# Pack interpolated velocity components [u, v, ...] into send buffers.
function pack_velocity_data!(cpg::CouplingData,
                              interp_values::AbstractMatrix{Float64},
                              alya_owner_ranks::Vector{Int32})
    n_local = size(interp_values, 1)
    nfields = size(interp_values, 2)
    wsize   = length(cpg.npoin_send)
    for i in 1:wsize; fill!(cpg.send_bufs[i], 0.0); end
    send_offsets = zeros(Int, wsize)
    @inbounds for i in 1:n_local
        bidx = alya_owner_ranks[i] + 1
        cpg.npoin_send[bidx] > 0 || continue
        off = send_offsets[bidx]
        for q in 1:nfields
            cpg.send_bufs[bidx][off+q] = interp_values[i, q]
        end
        send_offsets[bidx] += nfields
    end
end

function coupling_exchange_data!(cpg::CouplingData)
    send_requests = MPI.Request[]
    for dest_rank in cpg.send_to_ranks
        cpg.npoin_send[dest_rank+1] > 0 || continue
        _je_dry() && continue
        push!(send_requests, MPI.Isend(cpg.send_bufs[dest_rank+1], dest_rank, 0, cpg.comm_world))
    end
    isempty(send_requests) || MPI.Waitall(send_requests)
    cpg.nexchange += 1
end

# Full per-step exchange.  Branches on cpg.send_coords (set once at startup):
#   false -> interpolate solution, pack velocity columns 2:neqs-1, send.
#   true  -> build a coordinate field at Jexpresso mesh nodes, interpolate it
#            to Alya point locations via the same SEM Lagrange pipeline used
#            for velocity, then pack and send the interpolated coordinates.
function je_perform_coupling_exchange(u, u_mat, t, cpg::CouplingData,
                                      qout::Matrix{Float64},
                                      u_interp::Matrix{Float64},
                                      ξ_nodes::Vector{Float64},
                                      ω::Vector{Float64},
                                      e_conn::Matrix{Int},
                                      elem_x::Matrix{Float64},
                                      elem_y::Matrix{Float64},
                                      ψξ::Vector{Float64},  ψη::Vector{Float64},
                                      dψξ::Vector{Float64}, dψη::Vector{Float64},
                                      α::Vector{Float64},
                                      x_e::Vector{Float64}, y_e::Vector{Float64},
                                      alya_coords::Matrix{Float64},
                                      owner_ranks::Vector{Int32},
                                      mesh_x::Vector{Float64},
                                      mesh_y::Vector{Float64},
                                      inputs, neqs::Int,
                                      elem_bboxes::Vector{NTuple{4,Float64}},
                                      bins::ElemBins)
    # See the 3D variant / the cache section: the point search is geometry-only,
    # so on a static mesh it is done once and reused.
    use_cache = _couple_cache_enabled(inputs)
    if use_cache && cpg.interp_elem === nothing
        nloc = build_interp_cache_2d!(cpg, alya_coords, ξ_nodes, ω,
                                      elem_bboxes, bins, e_conn, elem_x, elem_y,
                                      ψξ, ψη, dψξ, dψη, α, x_e, y_e,
                                      mesh_x, mesh_y)
        _report_interp_cache(cpg, nloc, size(alya_coords, 1))
    end

    if cpg.send_coords
        # Build a (npoin × ndime) matrix whose columns are the Jexpresso mesh
        # node coordinates, then interpolate those fields to Alya point locations
        # using the same SEM Lagrange pipeline as for velocity.
        ndime     = cpg.ndime
        npoin     = length(mesh_x)
        coord_mat = Matrix{Float64}(undef, npoin, ndime)
        @inbounds for ip in 1:npoin
            coord_mat[ip, 1] = mesh_x[ip]
            ndime >= 2 && (coord_mat[ip, 2] = mesh_y[ip])
        end
        if use_cache
            interpolate_cached!(u_interp, coord_mat, ndime,
                                cpg.interp_elem, cpg.interp_near,
                                cpg.interp_wts, cpg.interp_conn)
        else
            interpolate_solution_to_alya_coords!(
                u_interp, alya_coords, coord_mat,
                ξ_nodes, ω, ndime,
                elem_bboxes, bins,
                e_conn, elem_x, elem_y,
                ψξ, ψη, dψξ, dψη, α, x_e, y_e,
                mesh_x, mesh_y)
        end
        pack_velocity_data!(cpg, @view(u_interp[:, 1:ndime]), owner_ranks)
    else
        npoin = size(qout, 1)
        u2uaux!(u_mat, u, neqs, npoin)
        call_user_uout(qout, u_mat, u_mat, 0, inputs[:SOL_VARS_TYPE], npoin, neqs, neqs)
        if use_cache
            interpolate_cached!(u_interp, qout, neqs,
                                cpg.interp_elem, cpg.interp_near,
                                cpg.interp_wts, cpg.interp_conn)
        else
            interpolate_solution_to_alya_coords!(
                u_interp, alya_coords, qout,
                ξ_nodes, ω, neqs,
                elem_bboxes, bins,
                e_conn, elem_x, elem_y,
                ψξ, ψη, dψξ, dψη, α, x_e, y_e,
                mesh_x, mesh_y)
        end
        pack_velocity_data!(cpg, @view(u_interp[:, 2:neqs-1]), owner_ranks)
    end
    coupling_exchange_data!(cpg)
end

# 3D variant of je_perform_coupling_exchange.  Same structure as the 2D
# function, but uses the trilinear SEM interpolation path and pulls the
# z-coordinate machinery (elem_z, ψζ/dψζ, z_e, mesh_z, NTuple{6} bboxes,
# ElemBins3D) from the CouplingData.
function je_perform_coupling_exchange_3d(u, u_mat, t, cpg::CouplingData,
                                          qout::Matrix{Float64},
                                          u_interp::Matrix{Float64},
                                          ξ_nodes::Vector{Float64},
                                          ω::Vector{Float64},
                                          e_conn::Matrix{Int},
                                          elem_x::Matrix{Float64},
                                          elem_y::Matrix{Float64},
                                          elem_z::Matrix{Float64},
                                          ψξ::Vector{Float64}, ψη::Vector{Float64}, ψζ::Vector{Float64},
                                          dψξ::Vector{Float64}, dψη::Vector{Float64}, dψζ::Vector{Float64},
                                          α::Vector{Float64},
                                          x_e::Vector{Float64}, y_e::Vector{Float64}, z_e::Vector{Float64},
                                          alya_coords::Matrix{Float64},
                                          owner_ranks::Vector{Int32},
                                          mesh_x::Vector{Float64},
                                          mesh_y::Vector{Float64},
                                          mesh_z::Vector{Float64},
                                          inputs, neqs::Int,
                                          elem_bboxes::Vector{NTuple{6,Float64}},
                                          bins::ElemBins3D)
    # Build the location cache on the first exchange (see the cache section
    # above). Doing it lazily here keeps it next to its only consumer and needs
    # nothing from setup ordering.
    use_cache = _couple_cache_enabled(inputs)
    if use_cache && cpg.interp_elem === nothing
        nloc = build_interp_cache_3d!(cpg, alya_coords, ξ_nodes, ω,
                                      elem_bboxes, bins, e_conn, elem_x, elem_y, elem_z,
                                      ψξ, ψη, ψζ, dψξ, dψη, dψζ, α,
                                      x_e, y_e, z_e, mesh_x, mesh_y, mesh_z)
        _report_interp_cache(cpg, nloc, size(alya_coords, 1))
    end

    if cpg.send_coords
        ndime     = cpg.ndime
        npoin     = length(mesh_x)
        coord_mat = Matrix{Float64}(undef, npoin, ndime)
        @inbounds for ip in 1:npoin
            coord_mat[ip, 1] = mesh_x[ip]
            coord_mat[ip, 2] = mesh_y[ip]
            coord_mat[ip, 3] = mesh_z[ip]
        end
        if use_cache
            interpolate_cached!(u_interp, coord_mat, ndime,
                                cpg.interp_elem, cpg.interp_near,
                                cpg.interp_wts, cpg.interp_conn)
        else
            interpolate_solution_to_alya_coords!(
                u_interp, alya_coords, coord_mat,
                ξ_nodes, ω, ndime,
                elem_bboxes, bins,
                e_conn, elem_x, elem_y, elem_z,
                ψξ, ψη, ψζ, dψξ, dψη, dψζ, α,
                x_e, y_e, z_e,
                mesh_x, mesh_y, mesh_z)
        end
        pack_velocity_data!(cpg, @view(u_interp[:, 1:ndime]), owner_ranks)
    else
        npoin = size(qout, 1)
        u2uaux!(u_mat, u, neqs, npoin)
        call_user_uout(qout, u_mat, u_mat, 0, inputs[:SOL_VARS_TYPE], npoin, neqs, neqs)
        if use_cache
            interpolate_cached!(u_interp, qout, neqs,
                                cpg.interp_elem, cpg.interp_near,
                                cpg.interp_wts, cpg.interp_conn)
        else
            interpolate_solution_to_alya_coords!(
                u_interp, alya_coords, qout,
                ξ_nodes, ω, neqs,
                elem_bboxes, bins,
                e_conn, elem_x, elem_y, elem_z,
                ψξ, ψη, ψζ, dψξ, dψη, dψζ, α,
                x_e, y_e, z_e,
                mesh_x, mesh_y, mesh_z)
        end
        pack_velocity_data!(cpg, @view(u_interp[:, 2:neqs-1]), owner_ranks)
    end
    coupling_exchange_data!(cpg)
end

# ===========================================================================
# SETUP-TIME COMMUNICATION VERIFICATION
# ===========================================================================

function verify_coupling_communication_pattern(npoin_send, alya_owner_ranks, alya_local_ids,
                                               coupling_data, local_comm, world_comm)
    lrank       = MPI.Comm_rank(local_comm)
    wrank       = _je_world_rank(world_comm)
    wsize       = _je_world_size(world_comm)
    nranks_alya = length(coupling_data[:alya2world])
    total_local = length(alya_owner_ranks)

    println("="^80)
    println("[VERIFY] Julia lrank=$lrank, wrank=$wrank")
    println("="^80)

    println("\n[CHECK 1] Verifying npoin_send against alya_owner_ranks...")
    local_counts = zeros(Int32, wsize)
    for wr in alya_owner_ranks; local_counts[wr+1] += 1; end
    mismatch = false
    for i in 1:wsize
        if local_counts[i] != npoin_send[i]
            println("  MISMATCH at world rank $(i-1): extracted=$(local_counts[i]) vs npoin_send=$(npoin_send[i])")
            mismatch = true
        end
    end
    mismatch ? (@warn "npoin_send does NOT match alya_owner_ranks!") :
               println("  ✓ npoin_send matches alya_owner_ranks distribution")

    println("\n[CHECK 2] Global point conservation...")
    rem_nx       = coupling_data[:rem_nx]
    total_alya   = rem_nx[1]*rem_nx[2]*rem_nx[3]
    global_owned = MPI.Allreduce(total_local, MPI.SUM, local_comm)
    println("  Total Alya grid points: $total_alya")
    println("  Owned by all Julia ranks: $global_owned")
    global_owned == total_alya ? println("  ✓ All Alya points accounted for") :
                                 (@warn "Point conservation failed! Expected $total_alya, got $global_owned")

    println("\n[CHECK 3] Send pattern (npoin_send):")
    for i in 1:wsize
        npoin_send[i] == 0 && continue
        wr  = i-1
        tag = wr < nranks_alya ? "Alya rank $wr" : "Julia rank $(wr-nranks_alya)"
        println("    $(npoin_send[i]) pts TO world rank $wr ($tag)")
    end

    println("\n[CHECK 4] Sample point ownership (first $(min(10,length(alya_local_ids)))):")
    for i in 1:min(10, length(alya_local_ids))
        wr  = alya_owner_ranks[i]
        tag = wr < nranks_alya ? "Alya rank $wr" : "Julia rank $(wr-nranks_alya)"
        println("    ID $(alya_local_ids[i]) → world rank $wr ($tag)")
    end

    println("\n[CHECK 5] Julia-wide send totals...")
    send_to_alya = Int32[npoin_send[i] for i in 1:nranks_alya]
    g_send       = MPI.Allreduce(send_to_alya, MPI.SUM, local_comm)
    if lrank == 0
        for i in 1:nranks_alya
            g_send[i] > 0 && println("  Alya rank $(i-1): total Julia→Alya = $(g_send[i]) pts")
        end
    end

    println("\n" * "="^80)
    println("[VERIFY] Complete for Julia lrank=$lrank")
    println("="^80)
    return true
end

# ===========================================================================
# DIFFERENTIALEQUATIONS.JL CALLBACK
# ===========================================================================

function setup_coupling_callback(is_coupled, params, inputs)
    is_coupled === false && return nothing

    cpg = params.coupling
    @assert cpg !== nothing "params.coupling must be set during setup."

    t0   = params.tspan[1]
    tol0 = get(inputs, :couple_time_tol, 1e-12)

    # The exchange fires on EVERY step and only reads the state, so the callback
    # must leave the integrator alone:
    #   save_positions = (false, false) — the default (true, true) copies the
    #     whole state into the returned solution before and after each firing:
    #     2 copies per step (4000 for 3dAlya) held until solve returns, and never
    #     read. Memory grows with the length of the run.
    #   u_modified!(integrator, false) — otherwise the integrator assumes u was
    #     changed, and an FSAL method (Tsit5, BS3, …) pays one extra RHS
    #     evaluation per step to refresh its first stage.
    @inline coupling_condition(u_state, t, integrator) = cpg.exchange_enabled && t > t0 + tol0

    neqs = params.neqs
    mesh = params.mesh

    _qout        = cpg.qout::Matrix{Float64}
    _u_interp    = cpg.u_interp::Matrix{Float64}
    _ξ_nodes     = cpg.ξ_nodes_ref::Vector{Float64}
    _ω           = cpg.ω_bary::Vector{Float64}
    _e_conn      = cpg.elem_conn::Matrix{Int}
    _elem_x      = cpg.elem_x::Matrix{Float64}
    _elem_y      = cpg.elem_y::Matrix{Float64}
    _ψξ          = cpg.ψξ_scratch::Vector{Float64}
    _ψη          = cpg.ψη_scratch::Vector{Float64}
    _dψξ         = cpg.dψξ_scratch::Vector{Float64}
    _dψη         = cpg.dψη_scratch::Vector{Float64}
    _α           = cpg.α_scratch::Vector{Float64}
    _x_e         = cpg.x_e_scratch::Vector{Float64}
    _y_e         = cpg.y_e_scratch::Vector{Float64}
    _alya_coords = cpg.alya_local_coords::Matrix{Float64}
    _owner_ranks = cpg.alya_owner_ranks::Vector{Int32}
    # Plain Vector{Float64} copies, taken once like the element geometry in
    # cpg: the exchange kernels are typed on Vector{Float64}, and a row of the
    # (3, npoin) coords matrix is a SubArray.
    _mesh_x      = Vector{Float64}(mesh.coords[1,:])
    _mesh_y      = Vector{Float64}(mesh.coords[2,:])

    if cpg.ndime == 3
        _elem_z      = cpg.elem_z::Matrix{Float64}
        _ψζ          = cpg.ψζ_scratch::Vector{Float64}
        _dψζ         = cpg.dψζ_scratch::Vector{Float64}
        _z_e         = cpg.z_e_scratch::Vector{Float64}
        _mesh_z      = Vector{Float64}(mesh.coords[3,:])
        _elem_bboxes3 = cpg.elem_bboxes::Vector{NTuple{6,Float64}}
        _bins3        = cpg.interp_bins::ElemBins3D

        function do_coupling_exchange_3d!(integrator)
            je_perform_coupling_exchange_3d(
                integrator.u, integrator.p.uaux, integrator.t, cpg,
                _qout, _u_interp, _ξ_nodes, _ω,
                _e_conn, _elem_x, _elem_y, _elem_z,
                _ψξ, _ψη, _ψζ, _dψξ, _dψη, _dψζ, _α,
                _x_e, _y_e, _z_e,
                _alya_coords, _owner_ranks,
                _mesh_x, _mesh_y, _mesh_z,
                inputs, neqs, _elem_bboxes3, _bins3)
            u_modified!(integrator, false)
        end

        return DiscreteCallback(coupling_condition, do_coupling_exchange_3d!;
                                save_positions = (false, false))
    else
        _elem_bboxes = cpg.elem_bboxes::Vector{NTuple{4,Float64}}
        _bins        = cpg.interp_bins::ElemBins

        function do_coupling_exchange!(integrator)
            je_perform_coupling_exchange(
                integrator.u, integrator.p.uaux, integrator.t, cpg,
                _qout, _u_interp, _ξ_nodes, _ω, _e_conn, _elem_x, _elem_y,
                _ψξ, _ψη, _dψξ, _dψη, _α, _x_e, _y_e,
                _alya_coords, _owner_ranks, _mesh_x, _mesh_y,
                inputs, neqs, _elem_bboxes, _bins)
            u_modified!(integrator, false)
        end

        return DiscreteCallback(coupling_condition, do_coupling_exchange!;
                                save_positions = (false, false))
    end
end
