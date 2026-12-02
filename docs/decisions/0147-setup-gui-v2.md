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
