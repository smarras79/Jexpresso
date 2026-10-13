# Two-layer reduced-gravity double gyre

This case advances two active hydrostatic shallow-water layers without a
barotropic/baroclinic time split.  It uses the 2000 km square basin, upper
layer depth, beta plane and wind stress of the existing reduced-gravity
double-gyre test.  The 3850 m lower layer and density ratio are chosen so the
slow internal mode is close to the one-active-layer reduced-gravity limit
`g' = 0.015 m/s^2`.

The state is

    [h1, h1*u1, h1*v1, h2, h2*u2, h2*v2]

and the implementation is written as loops over layer blocks.  The only
two-layer-specific data are `_ML_NLAYERS`, `_ML_RHO`, and the initialization.

The default deck retains the six-year forcing period of the reduced-gravity
experiment.  Because this unsplit model must resolve the fast external mode,
it uses a much shorter timestep.  A ten-step end-to-end smoke run is available
with the command below. It writes initial and final HDF5 states for numerical
validation:

    JEXPRESSO_MULTILAYER_QUICK=1 julia --project=. -e \
      'using Jexpresso; Jexpresso.run_case("ShallowWater", "TwoLayerReducedGravity")'

Then validate the HDF5 result with:

    julia --project=. test/validate_two_layer_smoke.jl

For a timestep-refinement check, set `JEXPRESSO_MULTILAYER_QUICK_DT` while
quick mode is active; the final time remains 200 s.

To exercise the VTK path in the same short run, also set
`JEXPRESSO_MULTILAYER_QUICK_OUTFORMAT=vtk`.

The element-gradient pressure coupling is currently supported on CPU only.

The pressure potential for layer `k`, excluding its self-pressure flux, is

    B_k = sum(i < k, rho_i/rho_k * h_i) + sum(i > k, h_i),

and the element hook adds `-g*h_k*grad(B_k-B_ke)`. This is the unsplit form;
no barotropic/baroclinic variables or substeps are introduced.
