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
