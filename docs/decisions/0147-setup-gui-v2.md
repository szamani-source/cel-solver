# 0147 Case-setup GUI for version 2: one schema, the v1.1 tool extended

Date: 2026-12-02. Status: accepted (Sia, 2026-11-27: a professional, highly
user-friendly, comprehensive GUI for case setup and run-script generation at the end of
v2; 2026-12-02: part of the version 2 release, "proceed with all").

## Context

Version 1.1 shipped `celSetup` (decisions 0119-0122): a YAML case generator with three
templates (conical hopper, flat bottom, user mesh), the `celCheck` mesh checker and a
local browser GUI built from the same schema. Version 2 added gas (`gasProperties`,
decisions 0125-0135) and temperature (`thermalProperties`, decision 0136) and eleven new
tutorials, none of which the setup tool can write.

## Decision

1. **Extend, do not replace.** The GUI stays a local page served by Python on
   127.0.0.1 (no install, offline). Every GUI field is a schema entry, so the command
   line, the commented template file, `--describe`, the GUI and the manual list the
   same options from one place.
2. **Gas and temperature are shared sections** (`gas:`, `thermal:`) beside `material:`
   and `run:`, usable with every template, off (`model: none`) by default so version 1
   inputs give the same case. Keywords and defaults follow `docs/manual/case-setup.html`.
3. **Patch conditions without knowing the mesh first**: start fields are written with a
   `".*"` default (sealed / adiabatic) and explicit entries for the patches the case
   names (outlets, inlets, open patches, heated walls), so user meshes work too.
4. **The GUI becomes a wizard** (UI.5): case type, geometry and mesh, material, gas,
   temperature, boundaries, run, review. The meshers stay blockMesh and Gmsh.
5. **Every tutorial is a case type or example** (UI.3, UI.8), checked by a round-trip
   test, so the GUI can be trusted to write what the validated cases ran.

## Consequences

- Version 1.1 YAML files keep working unchanged (tested).
- A few gas and thermal options are expert switches (route B, `frictionOnly`,
  `parallelCheck`): they appear as advanced entries with the manual's warning text.
- Packages UI.0-UI.9 in `docs/work-packages.md`; the v2 release waits for UI.9.

## Addendum 2026-12-02 (UI.8): the tutorials as setup-tool inputs

- Each tutorial folder has `celSetup.yaml` (setupPlaneTank: `planeTank.yaml`): the same
  case for the setup tool and its GUI (Open...). `tests/test_celsetup_tutorials.sh` opens
  and saves each through the GUI server, reopens the saved file (same settings), checks
  that the written material, gas and temperature dictionaries carry every entry of the
  tutorial's own, and runs 20 steps.
- To cover them, the box template gained a floor outlet (`outletWidth`) and a lid inlet
  (`inletWidth`): the T0 tanks (siloDischarge, siloCohesion, siloFed, hotSiloDischarge)
  are written with the tutorials' own mesh (40 columns of 10 mm, split at the outlet).
  New boundary type `load` (a pressure on an open patch, `loads` in materialProperties;
  consolidatingColumn), material `freeSurface: no` (a column that stays full) and
  `sigmaT: none` (no tension cut-off). A yes/no read by YAML as true/false is kept as
  yes/no, and expert material entries are written back to the saved file.
- Known differences, listed in the test with the reason: stlSilo, stlHopper and
  airImpededHopper get the setup tool's body-fitted walls (box patches, or the hopper's
  aligned mesh with a thin STL shell) instead of their STL bodies on a Cartesian mesh or
  their own patch names (Sia 2026-11-19: body-fitted meshes); ergunPackedBed and
  hotAirPackedBed get box walls where the tutorial lists none (the bed is held still);
  fluidisationOnset starts with gravity on instead of initFields.py's at-rest stress.
- Not setup-tool cases: `smokeBox` (the install smoke test: a 3D cube without gravity,
  started by setFields), `rigidBodyMotion` (a demonstration of `constant/rigidBodies`) and
  `heatedAirChannel` (air alone, started from a developed Poiseuille profile).
