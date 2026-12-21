// Unit square (0,1)^2, 16 x 16 quadrilaterals.
// Mesh of the 2D cases of docs/ElementLearning/systematic_condensation_report.pdf
// Build with: gmsh unit_square_16x16.geo -2 -format msh41 -o unit_square_16x16.msh
nelemx = 16;
nelemy = 16;

xmin = 0;
xmax = 1;
ymin = 0;
ymax = 1;
gridsize = (xmax-xmin) / nelemx;

Point(1) = {xmin, ymin, 0, gridsize};
Point(2) = {xmax, ymin, 0, gridsize};
Point(3) = {xmax, ymax, 0, gridsize};
Point(4) = {xmin, ymax, 0, gridsize};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Transfinite Line {1, 3}  = nelemx + 1;
Transfinite Line {4, -2} = nelemy + 1;

Line Loop(11) = {4, 1, 2, 3};
Plane Surface(12) = {11};

Transfinite Surface {12};
Recombine Surface {12};

Physical Point("boundary", 1) = {1, 2, 3, 4};
Physical Curve("top", 2)    = {3};
Physical Curve("bottom", 3) = {1};
Physical Curve("left", 4)   = {4};
Physical Curve("right", 5)  = {2};
Physical Surface("domain")  = {12};

// NOTE: gmsh writes the node coordinates of this transfinite mesh with errors of
// about 2e-12. The .msh file in this folder has its coordinates snapped to exact
// multiples of 1/16 afterwards: the Jacobi-CG iteration counts of the benchmark
// (tolerance 1e-12) are sensitive to mesh perturbations of that size.
