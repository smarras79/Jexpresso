# Running a case

Complete [Getting started](../getting_started.md) first. The two case
arguments are the equation directory and its case subdirectory under
`problems/`. Run from the Jexpresso checkout.

## Serial

Start Julia with the solver project and run the two-dimensional thermal
bubble in a fresh process.

```bash
julia --project=. -e 'using Jexpresso; Jexpresso.run_case("CompEuler", "theta")'
```

In an interactive Julia session use the same entry point. For example,
the following case adds two passive tracers.

```julia
using Jexpresso
Jexpresso.run_case("CompEuler", "thetaTracers")
```

Output normally appears under `output/<equations>/<case>/`. Check the
path printed at the end of the run. Keep a copy of the entire output
directory when using it as a restart point.

## MPI

MPI.jl can select the launcher that matches its active MPI library. This
example runs the 3D Euler case on four processes with one Julia thread
per process.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
julia --project=. -e '
    using MPI
    code = "using Jexpresso; Jexpresso.run_case(\"CompEuler\", \"3d\")"
    run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. -e $code`)'
```

If the site supplies a compatible launcher, the script entry point also
accepts the same two case arguments.

```bash
mpiexec -n 4 julia --project=. src/Jexpresso.jl CompEuler 3d
```

### Check the MPI configuration

The launcher, MPI.jl and the p4est library used by JeGeom must agree on
the MPI implementation. To inspect Julia's selection, run the following
in the same environment used for the case.

```bash
julia --project=. -e 'using MPI; MPI.versioninfo()'
```

For a system Open MPI or MPICH installation, load the site's MPI module
first. Where automatic detection works, select it in a serial session.

```bash
julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
```

Start a new Julia process after a preference change. For installations
with multiple MPI libraries, see section 5 of `INSTALL.md` for explicit
library and launcher paths. Check that the solver reports the requested
rank count before using the results.

## Adaptive and GPU runs

- [Planar and volume AMR](../../amr_setup.md) uses `:lamr` and a case marking hook.
- [Curved shells](../../sphere_restart.md) use a surface marking hook and a fixed step.
- [North Atlantic with JACC](../../sphere_jacc.md) binds one GPU per local MPI rank.
  The short regression runs in a separate directory and leaves the production
  case unchanged.
