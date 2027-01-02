# WP CAL: material calibration from experiments (decision 0217)

## Goal

Give celFoam measured curves from common characterisation tests and get material entries that reproduce
them, with uncertainty bands, through a staged and systematic search. Sia's request 2026-12-31. Plan doc with
the experiment table, datasets and reasoning: https://claude.ai/artifact/YRmQub5hKggLwodd9gkMmE

## Read first

- `docs/decisions/0217-material-calibration.md`
- `docs/constitutive-models.md` and `src/celConstitutive/constitutiveModels/*/` (the entries each model reads)
- `prototype/constitutive/driver.py` (mixed strain and stress control at one point, Python)
- `tests/constitutive/*.C` (existing C++ kernel checks, the pattern for `celPointTest`)
- `docs/spec/calibration-data/README.md` (data format)
- `tutorials/LESSONS.md` before any celFoam virtual test

## Rules that apply to every CAL package

- Write the "done when" test first; prove the method on a twin experiment (synthetic data, known entries,
  noise) before real data.
- Values and data from published sources only; never ask Sia for them.
- Coarse before fine; analyse saved results before new runs; every celFoam run checkpoints.
- Every result is compared with a closed form (Mohr-Coulomb or Drucker-Prager strength, K0, cap line,
  Ergun, Zehner-Schluender, Janssen, Beverloo).
- Silo or hopper discharge validates; it is never fitted.

## Log

- 2026-12-31: CAL.0 done. Plan, decision 0217, data format, packages CAL.1 to CAL.10. First wave with no
  dependencies: CAL.1, CAL.2, CAL.5a.
- 2026-12-31: CAL.1 done (decision 0218). Point driver `celPointDriver` in the kernel, application
  `celPointTest` (example case `applications/utilities/celPointTest/example`), `tests/test_point_test.sh`.
  For CAL.3: call `celPointTest -case <dir> [-material file] [-test name]` and read the CSV (columns in the
  application header); a stress target past the strength stops it with an error (catch it as a failed run).
- 2027-01-01: CAL.2 done (decision 0219). Datasets `moya2024-wheat`, `wichtmann2016-karlsruhe`, `couto2013-wheat`;
  reader `tools/celcalib/calibdata.py` for CAL.3 (`calibdata.load_all()`); `tests/test_calib_data.sh`. For CAL.6:
  Moya's Table 4 dilatancy angles are not what their Figure 10 curves give (1 to 5 deg against up to 17 deg); fit
  psi to the curves. Moya's box size and filling density are not stated. Couto's wall friction (0.17 to 0.21 at
  filling, 0.19 to 0.28 in discharge) is back-calculated in the silo, not a wall-shear tester value.
- 2027-01-01: CAL.5a done (decision 0220, PR 129). Templates `shearBox`, `wallShear`, reader `tools/virtual_shear.py`,
  tutorial `solid/directShear`. Coarse box at 25, 50, 100 kPa: slope 0.513 against sin(phi) 0.5 (+2.6 %), wall shear +0.8 %.
  Shear at 10 mm/s or slower, E above 500 times the load, load through a free platen. Open: an extra 0.6 kPa at every load.
