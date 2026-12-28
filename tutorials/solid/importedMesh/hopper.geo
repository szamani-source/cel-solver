// A plane hopper with one upright and one inclined wall, one cell thick, for Gmsh:
//   gmsh -3 hopper.geo -o hopper.msh
// hopper.msh next to this file is the result, so Gmsh is only needed to change the shape.
//
// What celFoam needs from a mesh made elsewhere:
//  - hexahedra: Transfinite + Recombine below, or "map" or "structured" in other programs;
//  - one cell thick for a plane case, its two big sides together in one named surface;
//  - a name for every other side: the names come back in celSetup.yaml under boundaries.
SetFactory("Built-in");
Mesh.MshFileVersion = 2.2;     // the format that OpenFOAM's gmshToFoam reads
// Sizes in m
W = 0.30;                      // width of the bin
b = 0.06;                      // width of the outlet, at the upright right wall
hc = 0.42;                     // height of the hopper part: the left wall stands at 30 deg
H = 0.75;                      // height of the mesh
t = 0.01;                      // thickness of the slice
n = 16;                        // cells across: 3.75 mm in the outlet, 19 mm in the bin
Point(1) = {W - b, 0, 0};  Point(2) = {W, 0, 0};
Point(3) = {W, hc, 0};     Point(4) = {0, hc, 0};
Point(5) = {W, H, 0};      Point(6) = {0, H, 0};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Line(5) = {3, 5}; Line(6) = {5, 6}; Line(7) = {6, 4};
Transfinite Curve {1, 3, 6} = n + 1;
// rows from 5 mm at the outlet to 17 mm: line 4 runs downwards, so its ratio is inverted
Transfinite Curve {2} = 43 Using Progression 1.03;
Transfinite Curve {4} = 43 Using Progression 1 / 1.03;
Transfinite Curve {5, 7} = 21;
Curve Loop(1) = {1, 2, 3, 4};  Plane Surface(1) = {1};
Curve Loop(2) = {-3, 5, 6, 7}; Plane Surface(2) = {2};
Transfinite Surface {1, 2}; Recombine Surface {1, 2};
low[] = Extrude {0, 0, t} { Surface{1}; Layers{1}; Recombine; };
top[] = Extrude {0, 0, t} { Surface{2}; Layers{1}; Recombine; };
// low[0], top[0]: the far side; low[1], top[1]: the volumes; then the sides in loop order
Physical Surface("outlet") = {low[2]};
Physical Surface("uprightWall") = {low[3], top[3]};
Physical Surface("inclinedWall") = {low[5]};
Physical Surface("leftWall") = {top[5]};
Physical Surface("lid") = {top[4]};
Physical Surface("frontAndBack") = {1, 2, low[0], top[0]};
Physical Volume("internal") = {low[1], top[1]};
