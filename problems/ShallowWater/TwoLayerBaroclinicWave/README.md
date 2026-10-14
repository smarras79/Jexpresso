# Two-layer baroclinic wave

This case reproduces Section 5.2 of Gahounzo et al., *Journal of
Computational Physics* 545 (2026), 114496, using Jexpresso's unsplit two-layer
shallow-water equations (no barotropic/baroclinic time splitting).

The closed domain is `[0,2000] x [0,2000]` m with a flat bottom at -40 m.
Both resting layers are 20 m deep, with densities 1027.01037 and 1027.22136
kg/m3. The initial interface is

    z1 = -20 + 0.5*(1 + cos(pi*r/250)) m,  r < 250 m,
    z1 = -20 m,                            r >= 250 m,

where `r` is measured from `(1000,1000)` m. Thus `h1=20-bump` and
`h2=20+bump`, keeping the free surface exactly flat. Gravity is 10 m/s2, as
implied by the paper's quoted equal-layer analytical speed of 0.1434 m/s.
There is no Coriolis force, wind stress, viscosity, or bottom friction.

For the unsplit two-layer system, the slow eigenvalue is

    c_bc^2 = g/2 * (D - sqrt(D^2 - 4*(1-rho1/rho2)*h1*h2)),

which gives 0.143346 m/s and rounds to the paper's 0.1434 m/s.

Run the benchmark:

    julia --project=. -e \
      'using Jexpresso; Jexpresso.run_case("ShallowWater", "TwoLayerBaroclinicWave")'

Measure the outward wave speed from the VTK time series:

    julia --project=. tools/measure_two_layer_baroclinic_wave.jl

The included 25x25-element mesh and fourth-order basis give a nominal 20 m
nodal resolution. The run defaults to `dt=1 s`, `tend=4200 s`, and VTK output every 300 s.
Override these with `JEXPRESSO_BCW_DT`, `JEXPRESSO_BCW_TEND`, and
`JEXPRESSO_BCW_OUTPUT_DT`.

The reference run (`dt=1 s`) measures 0.143450 m/s from a linear fit to the
outward crest between 1500 and 4200 s. Its absolute difference from the
paper's value is 4.99e-5 m/s, comfortably below the paper's 1e-3 m/s error
level.
