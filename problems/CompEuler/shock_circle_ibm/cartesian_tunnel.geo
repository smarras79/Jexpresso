// ============================================================
// cartesian_tunnel: uniform Cartesian quad grid of the
// shock_circle wind tunnel, WITHOUT the cylinder.
//
//   [0, 3] x [-1, 1],  nx x ny square elements of side h.
//
// The cylinder of CompEuler/shock_circle (centre (1, 0), radius
// 0.2) is not in this grid: CompEuler/shock_circle_ibm describes
// it with an immersed boundary (:ibm_geometry in user_inputs.jl).
//
// The grid is symmetric about y = 0 and has an element vertex at
// the cylinder centre for every ref, so the discrete problem is
// symmetric like the physical one.
//
// Boundary tags are those of plate_hole_circle_unit.geo, minus
// "circle_boundary":
//   "inflow"  x = 0     "outflow"  x = 3
//   "bottom"  y = -1    "top"      y = 1
//
// Generate with:
//   gmsh -2 cartesian_tunnel.geo -o cartesian_tunnel.msh
// ============================================================

xmin =  0.0;
xmax =  3.0;
ymin = -1.0;
ymax =  1.0;

// ref = 1 : h = 0.05   ( 60 x 40); with :init_refine_lvl => 1 the solver runs h = 0.025
// ref = 2 : h = 0.025  (120 x 80)
ref = 1;

nx = 60 * ref;
ny = 40 * ref;

Point(1) = {xmin, ymin, 0};
Point(2) = {xmax, ymin, 0};
Point(3) = {xmax, ymax, 0};
Point(4) = {xmin, ymax, 0};

Line(1) = {1, 2};   // bottom
Line(2) = {2, 3};   // outflow
Line(3) = {3, 4};   // top
Line(4) = {4, 1};   // inflow

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Transfinite Curve{1, 3} = nx + 1;
Transfinite Curve{2, 4} = ny + 1;
Transfinite Surface{1};
Recombine Surface{1};

Physical Curve("bottom", 1)  = {1};
Physical Curve("outflow", 2) = {2};
Physical Curve("top", 3)     = {3};
Physical Curve("inflow", 4)  = {4};
Physical Surface("domain")   = {1};

Mesh.ElementOrder = 1;
