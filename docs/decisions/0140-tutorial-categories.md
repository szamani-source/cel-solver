# 0140: Tutorials in three category folders; solid-only set

Date: 2026-11-27 (WP TU.1)

## Context

Sia (2026-11-26) asked for tutorial cases built from the validated cases, as templates
for users, and a professional user manual organised in three categories: solid only,
solid-fluid, and solid-fluid-temperature. The tutorials had grown one folder per work
package at the top of `tutorials/`, with READMEs of different shapes and some results
from older versions of the solver.

## Decision

- `tutorials/` has one folder per category: `solid/`, `solidFluid/`,
  `solidFluidThermal/`. `tutorials/README.md` is the index. The solid tutorials moved
  into `tutorials/solid/` under their old names, so earlier notes still find them by
  name; tests, the installer, `celfoam tutorials` and the manual follow the new paths.
- The solid set is `smokeBox`, `siloDischarge`, `siloCohesion`, `siloFed`, `stlSilo`,
  `stlHopper`, `coutoHopper`, `setupPlaneTank`, `stripFooting` (new: the WP 4.4
  Prandtl footing, the coupled Eulerian-Lagrangian demonstration) and
  `rigidBodyMotion`. The old `stlTank` (a 0.3 s settling demo with no README) is
  removed: `stlSilo` covers it.
- Every tutorial README has the sections Setup, Numerics, How to run and Expected
  results, and shows at least one result figure, so the manual can take them as they
  are. `tests/test_solid_tutorials.sh` checks this and runs a short stretch of each case.
- Figures come from full runs of the tutorials as shipped, on the current solver. The
  Couto hopper is the exception: its figures are from the validated 4 mm runs of
  2026-11-23 (PR #78, decision 0117), which take 8 h on 4 cores; nothing in the solid
  solver has changed since that affects it.
- The compaction cap gets no tutorial: it is checked at one point and in a box, but it
  did not close the at-rest gap in the Couto silo (Sia closed the item 2026-11-24).
- `hotSiloDischarge` stays at the top level until the solid-fluid-temperature tutorials
  are gathered, because the temperature thread (T.7) is still changing it.

## Consequences

- Installed copies put the tutorials in `<dest>/solid/<name>`; the first command in
  README.md, INSTALL.md and the manual's quick start changed accordingly.
- The gas and temperature tutorials go into `solidFluid/` and `solidFluidThermal/` with
  the same README sections; a test like `tests/test_solid_tutorials.sh` can cover them.

## TU.3: solid-fluid-temperature set (2026-11-28)

- `tutorials/solidFluidThermal/` holds the three validated temperature cases as
  templates, beside `hotSiloDischarge` (moved there in T.7): `hotAirPackedBed`
  (T.4, Schumann), `movingBedHeatedWall` (T.6, Adapa et al. 2024) and
  `heatedAirChannel` (T.5, Graetz). Their dictionaries are those of the done-when
  tests, with comments; each `plot.py` carries its own copy of the reference
  solution (tools/ is not installed with the tutorials) and prints the comparison.
- `heatedAirChannel` starts from the Poiseuille profile: `initFields.py` writes it
  from the channel size and cell counts, so the case works on another mesh.
- No new physics case: the temperature series has no validated case with gas and a
  moving bed together; `hotSiloDischarge` stays the flowing example.
- `tests/test_thermal_tutorials.sh` runs a short stretch of each new case (about 20 s)
  and checks the energy balance; the full checks stay in the done-when tests and the
  thermal validation pack.

## TU.2: solid-fluid set (2026-11-30)

- `tutorials/solidFluid/` gains the three gas validation pack cases as templates,
  simplest first, beside `airImpededHopper` and `fluidisedDamBreak` (F.9c):
  `ergunPackedBed` (pack test 1, Ergun; `./Allrun sweep` adds the other three speeds),
  `consolidatingColumn` (pack test 3, Terzaghi) and `fluidisationOnset` (pack test 2,
  Wen and Yu; `initFields.py` writes the bed and its at-rest stress).
- They run at the default `pTolerance` (1e-4 Pa), as users will; the pack keeps its
  tighter test tolerance. Ergun and Terzaghi give the pack's numbers to the digit;
  the onset gives U_mf -3.6 % (pack -3.05 %): see the next point.
- Found while checking: in `fluidisationOnset` a trace of grains (under 0.1 % fill)
  thrown into the first void row takes the packed bed's gas resistance over that
  cell, about one row's share of the drop (up to 5 % on 20 rows). Whether a trace
  appears depends on round-off (here on the write times). Recorded as a known issue;
  no solver change in a tutorial package.
- `tests/test_gas_tutorials.sh` [3] runs a short stretch of each with its reference
  check (`tests/gas/tutorial_checks.py`, about 1 minute more).
