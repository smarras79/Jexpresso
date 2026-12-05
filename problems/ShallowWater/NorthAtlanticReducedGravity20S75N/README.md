# North Atlantic reduced-gravity 20S--75N test

This test uses the variable-resolution 20--100 km North Atlantic mesh spanning
20S to 75N. Its physical and numerical parameters match
`NorthAtlanticReducedGravity`; the only mesh-specific adjustment is that the
northern exact-geometry boundary is the 75N parallel rather than 65N.

The mesh contains 26,968 quadrilateral domain elements. The case is
self-contained: `user_inputs.jl` contains the full Jexpresso input dictionary,
and the mesh and monthly Hellerman--Rosenstein wind climatology are stored in
this directory.

Run in serial from the repository root with:

```bash
julia --project=. src/Jexpresso.jl ShallowWater NorthAtlanticReducedGravity20S75N
```

For example, run on eight MPI processes with:

```bash
./jexp_mpich.sh 8 ShallowWater NorthAtlanticReducedGravity20S75N
```

Output is written beneath
`output/ShallowWater/NorthAtlanticReducedGravity20S75N/`.
