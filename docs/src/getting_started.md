# Getting started

Use Julia 1.11 and Git. The solver and JeGeom are separate Julia projects.
Keep both checkouts in the same parent directory for these commands.
If you already have a Jexpresso checkout, keep its branch and start from
the directory containing it.

```bash
git clone --branch hw/jegeom-mesh https://github.com/smarras79/Jexpresso.git
git clone https://github.com/Jexpresso/JeGeom.jl.git
cd Jexpresso
```

## Select the mesh library

For a fresh installation use the revision selected by the solver's CI.
Skip the next two lines when using a development checkout of JeGeom.

```bash
ref=$(awk '$1 == "ref:" {print $2}' .github/actions/setup-jegeom/action.yml)
git -C ../JeGeom.jl checkout --detach "$ref"
```

Point Julia at the selected checkout. If either checkout moves, repeat
this command with the new path.

```bash
export JEGEOM_PATH=../JeGeom.jl
julia --project=. -e '
    using Pkg
    Pkg.develop(path=ENV["JEGEOM_PATH"])
    Pkg.instantiate()
    using Jexpresso, JeGeom
    println(pathof(JeGeom))'
```

## Choose a case

Jexpresso looks up `problems/<equations>/<case>/user_inputs.jl`. Run
commands from the solver root so relative paths resolve correctly. Inspect
the mesh path, end time, output interval and overwrite settings first.

The North Atlantic 20S–75N case includes its own mesh and wind data.
For cases that read from `./meshes`, put the JexpressoMeshes checkout
beside Jexpresso and create the link once if it is missing.

```bash
git clone https://github.com/smarras79/JexpressoMeshes.git ../JexpressoMeshes
ln -s ../JexpressoMeshes/meshes meshes
```

Continue with [CPU and MPI runs](tutorials/running-jexpresso.md) or
[GPU setup](../sphere_jacc.md). The repository's `INSTALL.md` also covers
system MPI libraries, cluster environments and precompilation.
