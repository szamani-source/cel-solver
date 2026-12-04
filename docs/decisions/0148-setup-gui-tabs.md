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

## Update (GT.2-GT.4, 2026-12-03)

- New entries take the solver's default as their schema default and are written only
  when changed (material, gas); a case left at the defaults has the same dictionaries,
  so every tutorial rebuilds unchanged. controlDict entries are always written.
- Where an entry goes is named in one place: `schema.foam_place(section, key)` for the
  shared sections, `FOAM_PLACE` in a template module for its own (the footing body).
  The coverage test reads both; 146 of 146 keys are settable.
- fvSchemes and fvSolution live in a new input section `schemes:`, shown on the
  Numerics tab. Sub-dictionaries (remap limiters, gas linear solvers, rest relaxation,
  the deformable footing) are flat entries in the input file, built into their
  sub-dictionary when written.
- Linear solver choices are limited to what the matrix accepts (the gas pressure matrix
  is symmetric: DIC, FDIC, diagonal, none).
