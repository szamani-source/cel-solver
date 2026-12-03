# 0148: Setup GUI in tabs, every setting of the case editable (version 2.1)

## Context

Sia tried the version 2.0 GUI (2026-12-03) and asked for (1) separate tabs or pages per
section (geometry/mesh, properties, numerical setup, one per model: solid, fluid,
thermal), (2) every setting that ends up in the OpenFOAM case editable from the GUI,
pre-filled with the defaults, and (3) a navigator map to jump to any section.

celFoam is an explicit solver of our own: most of its numerical choices are not in
fvSchemes or fvSolution but in controlDict (maxCo, secondOrder, damping), in
materialProperties (the flow switches, remap limiters), gasProperties (tolerances,
linear solver, its own laplacian and divergence schemes) and thermalProperties (limiter).
Only the gas solver uses fvSchemes (one gradient and one face interpolation).

## Decision

1. **Tabs are a view, the input file keeps its sections.** Each schema entry gets an
   optional `tab` (default: its section's tab) and `foam` (the dictionary key when it
   differs). Version 1.1 and 2.0 input files keep working unchanged.
2. **Tabs**: Case type, Geometry & mesh, Solid model, Gas model, Thermal model,
   Boundaries, Numerics, Run & output, Review & run. Numerics collects the scheme
   settings from every dictionary, and fvSchemes and fvSolution as editable entries with
   a note on what each affects.
3. **Navigator map**: a panel listing every tab and its groups of entries, with a mark for
   complete, changed and in error; a click jumps there.
4. **Coverage test** (`tests/test_celsetup_coverage.sh`): the input keys celFoam reads are
   found in its source; each must be settable from the setup tool or listed as restart
   state with the reason. A key added to the solver later fails the test until the GUI has
   it. OpenFOAM's own entries of controlDict, fvSchemes, fvSolution and decomposeParDict
   count as input keys.

## Consequences

- Inventory 2026-12-03: 86 of 146 input keys settable; missing: solid expert switches
  (overfillStress, yieldShearJump, slowFlowJump, slowFlowMin, wallCornerFaces,
  remapLimiters, restRelax, Princeton packing pressure, phi0/phiC/bPhi/KDil), gas
  numerics (laplacian, divUg, nCorr, solver, USolver, inertiaForce, liftRatio,
  parallelCheck), rigid and deformable bodies, controlDict (secondOrder, solveMomentum,
  output entries), fvSchemes, fvSolution, decomposition method.
- Packages GT.0-GT.5 in `docs/work-packages.md`; released as version 2.1.
