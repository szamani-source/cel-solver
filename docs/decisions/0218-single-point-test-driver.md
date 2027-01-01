# 0218 Single-point test driver: the celFoam kernel along lab paths, mixed control by Newton

Date: 2026-12-31. Status: accepted. WP CAL.1 of the calibration series (decision 0217).

## Context

Calibration (decision 0217) runs the uniform lab tests (isotropic compression, oedometer, drained and
undrained triaxial, simple shear) thousands of times. They must use exactly the return mapping celFoam uses in
every cell, or a fitted entry would mean something else in a case. `prototype/constitutive/driver.py` already
drives the Python models along such paths (WP 1.4), but the C++ kernel has grown past them (cap, cohesion
curve, mu(I), dilatancy, nonlocal hooks), and Python is too slow for the search.

## Decision

1. **Driver in the plain C++ kernel** (`src/celConstitutive/kernel/celPointDriver.{H,C}`, no OpenFOAM), so the
   kernel test builds it with g++ alone and the calibration engine can call it through the application. Thin
   OpenFOAM application `celPointTest` reads the material with `constitutiveModel::New`, the same file and
   entries as celFoam (`constant/materialProperties`, or `-material`, or a `material` block), and the tests
   from `system/pointTestDict`; one CSV curve per test in `postProcessing/celPointTest/`.
2. **Mixed control per component**, solved as in `driver.py`: elastic predictor for the free strains, then
   Newton with a forward-difference Jacobian (step 1e-9), tolerance 1e-12 of the largest stress. No model
   needs a tangent operator, so every present and future model works.
3. **Minimum-norm step when the Jacobian is singular.** On a Mohr-Coulomb edge (radial stresses equal on the
   triaxial plateau) the stress sees only the sum of the two radial strains: the Jacobian is exactly singular
   and the split is free. The driver then takes the pseudo-inverse (eigenvalues of J^T J below 1e-12 of the
   largest dropped; a pivot under 1e-8 of the largest entry counts as singular), so the radial strains stay
   equal (1e-17 seen). Python's `lstsq` drifts by finite-difference noise (1e-9 split at step 30); the C++
   driver is compared with it on the sum of the radial strains, which is defined.
4. **Tests are stages that share the state.** Stage types `isotropic`, `oedometer`, `triaxial` (drained:
   radial stress held; undrained: constant volume), `simpleShear` (drained: normal stress held, normal strain
   free; undrained: constant volume) and `mixed` (any control). Strain entries are changes over the stage,
   stress entries values at its end; held stresses keep their value at the stage start. Axis z is axial, y the
   simple-shear normal. Each stage has a duration (default 1 s a step) for rate-dependent materials.
5. **Closed forms beside every result.** The kernel holds the textbook results (Mohr-Coulomb and
   Drucker-Prager triaxial strength for all three fits, elastic K0, triaxial dilatancy, Davis' steady simple
   shear ratio and tan(psi)); `celPointTest` prints them beside each stage (rule of decision 0217).
6. A nonlocal model is driven with its local law: one point has no neighbours.

## Consequences

- `tests/test_point_test.sh`: triaxial strengths to 1e-6 at three confining stresses (seen: 1e-16), K0 to 1e-12,
  cap loading on the lambda* line to 1e-9 (1e-13), dilatancy to 1e-6, steady simple shear to 1e-4, the Python
  driver to 1e-9 (3e-12), plus the application on its example case against closed forms written again in Python.
- The cap line is exact only while the friction return keeps the mean stress (psi = 0, or inside the friction
  cone); with dilatancy an oedometer path reaches the cone and the return adds volume. The cap acts only below
  p = K capLambda (decision 0113); `celPointTest` warns past it.
- `prototype/constitutive/driver.py` path functions take an optional `tol` (default unchanged).
- The tutorial and manual page for `celPointTest` come with CAL.10 (`tutorials/calibration/`); until then the
  example case `applications/utilities/celPointTest/example` documents every entry.
