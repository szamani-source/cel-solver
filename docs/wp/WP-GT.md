# WP GT: setup GUI in tabs, every setting editable (decision 0148)

## Goal

Version 2.1 of the setup GUI: one tab per section, a navigator map, and every input
key of the case (celFoam's dictionaries and OpenFOAM's own files) editable with its
default. Sia's request 2026-12-03.

## Read first

- `docs/decisions/0147-setup-gui-v2.md`, `0148-setup-gui-tabs.md`
- `tools/celsetup/schema.py` (entries), `case.py` (writers), `gui/app.js` (the page)
- `tests/celsetup/coverage_checks.py` (the key inventory)

## Log

- 2026-12-03: GT.0 done. 146 input keys (celFoam's reads plus OpenFOAM's case entries),
  86 settable. Coverage test lists the 60 others. Next: GT.1 tabs and the map.
- 2026-12-03: GT.1 done. Tab bar (nine pages, gas and thermal marked "off" when their
  model is none), navigator map (pages and groups; changed and error marks; click jumps
  and flashes the group), groups in app.js `GROUPS` with leftovers in "Other". Preview
  screenshots sent to Sia. `tests/test_celsetup_wizard.sh` checks tabs, map, jump and
  error marks. Next: GT.2 numerics entries.

Note (GT.1): `tests/run_tests.sh` runs every `tests/test_*.sh`, so the coverage test
carries the 60 keys still to come in a PENDING list: it fails on any other missing key
and on a PENDING key that is already settable, so each of GT.2-GT.4 must take its keys
off. GT.4 is done when PENDING is empty.

## GT.2 (2026-12-03): Numerics tab entries

- Material (advanced): yieldShearJump, slowFlowJump, slowFlowMin, overfillStress,
  wallCornerFaces, five remap limiters (`limiterRho` ... `limiterEpsPEq`, written as the
  `remapLimiters` sub-dictionary), rest relaxation (`restRelaxTime`, `restRelaxSpeed`,
  `restRelaxK0` as `restRelax { }`), Princeton law, mu(I) dilatancy (all four or none).
- Gas (advanced): liftRatio, nCorr, inertiaForce, laplacian, divUg, the pressure and
  velocity linear solvers (`pSolver` ... `UMaxIter`, written as the `solver` and
  `USolver` sub-dictionaries; the pressure matrix is symmetric, so DILU is not offered),
  parallelCheck, parallelCheckEvery.
- Run: secondOrder, solveMomentum (controlDict, always written).
- New section `schemes:` (fvSchemes entries, fvSolution `solvers`), defaults as before.
- Every new material and gas entry is written only when it differs from the solver's
  default, so the tutorials' dictionaries are unchanged (tutorial test ALL PASS).
- `schema.foam_place(section, key)` names where each entry is written; the coverage
  test reads it. 121 of 146 keys settable; 25 pending (GT.3, GT.4).
- Test `tests/test_celsetup_numerics.sh`: ALL PASS (edited case runs 21 steps to End).
