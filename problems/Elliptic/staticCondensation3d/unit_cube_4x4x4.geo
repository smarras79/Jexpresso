// Unit cube (0,1)^3, 4 x 4 x 4 hexahedra.
// Mesh of the 3D cases of docs/ElementLearning/systematic_condensation_report.pdf
// Build with: gmsh unit_cube_4x4x4.geo -3 -format msh41 -o unit_cube_4x4x4.msh
// (change n for another resolution)
n = 4;

Point(1) = {0, 0, 0};
Point(2) = {1, 0, 0};
Point(3) = {1, 1, 0};
Point(4) = {0, 1, 0};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Transfinite Line {1, 2, 3, 4} = n + 1;

Line Loop(11) = {1, 2, 3, 4};
Plane Surface(12) = {11};
Transfinite Surface {12};
Recombine Surface {12};

out[] = Extrude {0, 0, 1} { Surface{12}; Layers{n}; Recombine; };

Physical Surface("bottom", 1) = {12};
Physical Surface("top", 2)    = {out[0]};
Physical Surface("front", 3)  = {out[2]};
Physical Surface("right", 4)  = {out[3]};
Physical Surface("back", 5)   = {out[4]};
Physical Surface("left", 6)   = {out[5]};
Physical Volume("internal", 7) = {out[1]};

// NOTE: the node coordinates in the .msh file of this folder are snapped to exact
// multiples of 1/n after meshing. gmsh writes them with errors of about 1e-12,
// and the CG iteration counts of the benchmark (tolerance 1e-12) are sensitive
// to mesh perturbations of that size.
