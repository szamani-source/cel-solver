# 0145 User manual for version 2: one chapter per tutorial, three categories

Date: 2026-11-30. Status: accepted (Sia, 2026-11-26 and 2026-11-30: redo the HTML manual
to a professional level, each tutorial with case setup, numerics, modelling approach,
snapshots and results, organised as solid only, solid-fluid, solid-fluid-temperature,
with all model details and assumptions; then the version 2 release).

## Context

The manual of PR #76 (decision 0116) had eleven pages written for version 1: theory,
case setup, meshing, validation. Version 2 added the gas (decisions 0125 to 0135) and
temperature (decision 0136), and the tutorials were split into three category folders
(decision 0140). The gas and temperature theory existed only as keyword tables on the
case setup page; tutorials were described only in their READMEs; the Couto validation
had moved on (decision 0144) and the manual still showed the celFoam 1.0 runs first.

## Decision

1. **One chapter per tutorial**, `docs/manual/tut-<name>.html`, grouped in the menu by
   category ("Tutorials: solid only", "... solid and gas", "... solid, gas and
   temperature"), with an overview page `tutorials.html`. Every chapter has the same
   sections (ids `problem`, `setup`, `modelling`, `numerics`, `run`, `results`,
   `summary`) and a facts box (category, folder, what it shows, run time, what checks it).
   Content comes from the README and the decisions it cites; figures are copied to
   `docs/manual/figures/tutorials/<category>/<name>/` so the manual stays self-contained
   (it is shipped and published on its own). No new runs.
2. **New theory chapters**: `theory-gas.html` (fractions, pore pressure, drag laws,
   effective stress, void, gas flow, route B, numerics, range of validity) and
   `theory-thermal.html` (equilibrium and two-temperature equations, Gunn,
   Zehner-Schluender, walls, numerics, verification).
3. **`assumptions.html`** gathers every model assumption and limit on one page, including
   that the nonlocal law is not a fix for mesh dependence at practical cell sizes (box
   test 2026-11-24) and the gravity-on initial state.
4. **`validation-couto.html`** is the main validation chapter: Drucker-Prager with
   constant friction, standard and fine meshes (runs of 2026-11-29/30), with the open
   points stated. The celFoam 1.0 runs stay on `validation.html` for the record.
5. **The checker enforces it**: `tools/check_manual.py` (`tests/test_manual.sh`) now
   fails if a folder under `tutorials/<category>/` has no chapter, if the chapter is in
   the wrong menu group, lacks a shared section or a figure, or is missing from
   `tutorials.html`. A new tutorial therefore needs its chapter in the same pull request.

## Consequences

- 36 pages (was 12); about 2.5 MB more figures in `docs/manual/figures/`.
- A tutorial whose figures change must copy them to the manual too; the checker does not
  compare the copies.
- Stale version 1 statements updated: gas "in progress", the fluidised dam break "not
  validated", the Couto known issue, the nonlocal law as the cure for mesh dependence.

## Addendum (2026-11-30): case-setup sketch on every tutorial page

Sia asked for a picture of the case at the top of each tutorial page, showing what is
simulated and its boundary conditions. Every tutorial chapter now opens with an inline
SVG sketch (domain, walls and their friction, material and starting state, outlets and
when they open, inflows, loads, heat fluxes, gravity) drawn by `tools/manual_sketches.py`
from the geometry in each case. Inline SVG rather than PNG so the sketch follows the light
and dark themes and stays sharp; one script so that a changed case means one changed
entry, not a redrawn picture. The checker requires the sketch (`figure#setup-sketch` with
an svg and a caption) before the Problem section. Long thin domains are drawn with a
stretched axis and the caption says so.
