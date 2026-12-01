# WP TU.2: Solid-fluid tutorials

State: done
Branch: `claude/project-thread-7m5266`

## Goal

Finish the solid-fluid tutorial set (`tutorials/solidFluid/`, decision 0140) so the
manual rebuild can use it: ready-to-run templates built from the validated gas cases,
each with a README (Setup, Numerics, How to run, Expected results), `plot.py` and
figures (Sia, 2026-11-30: "proceed with the rest of the remaining items").

## Read first

- `tutorials/solidFluid/` (airImpededHopper, fluidisedDamBreak, from F.9c),
  `tutorials/solidFluidThermal/` (layout to copy), `tests/validation/gas/`,
  decisions 0127, 0128, 0131, 0132, 0140, 0141.

## Build

- Three tutorials from the gas validation pack, set up as templates:
  `ergunPackedBed` (pack test 1, Ergun), `consolidatingColumn` (pack test 3,
  Terzaghi), `fluidisationOnset` (pack test 2, Wen and Yu).
- `tests/test_gas_tutorials.sh` [3]: short runs of the three with their reference
  checks (`tests/gas/tutorial_checks.py`).
- Index README rows; check the existing two and the solid-fluid-temperature set still
  run (`tests/test_gas_tutorials.sh`, `tests/test_thermal_tutorials.sh`).

## Done when

- `tests/test_gas_tutorials.sh` passes with the three new tutorials: layout, README
  sections, figures, short runs; Ergun inlet within 1 %, Terzaghi degree within 3 % at
  T = 0.1, onset floor pressure within 5 % of Ergun before the lift.

## Out of scope

- Solver changes, the manual pages (manual rebuild thread), new validation.

## Log

- 2026-11-30: Started. Cases taken from the pack generators (`tests/gas/pore_cases.py`,
  `consolidation_cases.py`, `fluid_cases.py`), default `pTolerance` (1e-4 Pa).
- 2026-11-30: Done. Full runs: Ergun -0.0013 to -0.0071 % (four speeds), Terzaghi U
  within 0.66 % from T = 0.05, U_mf 33.2 mm/s (-3.6 % of Wen and Yu). Surface trace
  finding (known issues). `tests/test_gas_tutorials.sh`, `test_thermal_tutorials.sh`
  and `test_hot_silo_tutorial.sh` pass.
