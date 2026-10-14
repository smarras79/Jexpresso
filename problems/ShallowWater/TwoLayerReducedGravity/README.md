# Two-layer double gyre

This case advances two active hydrostatic shallow-water layers without a
barotropic/baroclinic time split. It implements the 20 km, free-slip,
`A_H=500 m^2/s` configuration from Section 5.3 of Gahounzo et al. (2026),
*Journal of Computational Physics* 545, 114496. The 2000 km square basin has
1.5 km and 8.5 km layers with densities 1027.01037 and 1027.22136 kg/m3.
The beta plane uses `f0=9.3e-4 s^-1` and `beta=2e-11 m^-1 s^-1`; surface wind
stress has amplitude 0.1 N/m2 and linear bottom drag is `1e-7 s^-1`.

The state is

    [h1, h1*u1, h1*v1, h2, h2*u2, h2*v2]

and the implementation is written as loops over layer blocks.  The only
two-layer-specific data are `_ML_NLAYERS`, `_ML_RHO`, and the initialization.

The default deck uses the paper's 20-year integration period. Because this
unsplit model must resolve the fast external mode, it uses a 20 s timestep
instead of the paper's split 600 s baroclinic and 30 s barotropic timesteps.
A ten-step end-to-end smoke run is available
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
