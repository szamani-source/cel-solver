// Author: Sia Zamani, first version 2026-11-11, celFoam 2.3.0 of 2026-12-26
// The Eulerian solid: fields, material model and the explicit cycle steps
// (library celEulerian, WP 2.1). Reads constant/materialProperties and the
// fields rho, U, sigma, epsP, epsPEq of the start time if present.
eulerianSolid solid(mesh);
