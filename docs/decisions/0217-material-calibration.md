# 0217 Material calibration from experiments: two layers, staged, discharge validates

Date: 2026-12-31. Status: accepted (plan). Sia asked on 2026-12-31 for a way to give data from common
characterisation experiments and run celFoam systematically until the material entries reproduce them.

## Context

celFoam already reads every entry a calibration needs (`E`, `nu`, `phi`, `c`, `psi`, `sigmaT`, `fit`,
`cohesionCurve`, `capLambda`, `capP0`, the mu(I) and dilatancy entries, wall friction, drag law and particle
size, thermal entries). What it lacks is a way to run the lab tests virtually and fit the entries to measured
curves. Fitting everything to one silo discharge curve gives many equally good answers; we met this in the
silo work, and Mendez et al. (2023, arXiv 2303.07234) found it even for one sand and one model with 37 tests.

## Decision

1. **Two layers of virtual test.** Tests that load a sample almost uniformly (oedometer, isotropic compression,
   drained triaxial, simple shear, unconfined compression, wall slip) run in a new point driver
   `celPointTest`, which calls the same C++ return mapping as celFoam (no model mismatch, well under 0.1 s a
   curve). Tests with boundaries that matter (direct shear box, shear cell, wall shear, heap, chute, silo) run
   as coarse celFoam cases with checkpoints.
2. **Stages, each with 1 to 3 entries, frozen before the next:** density and compaction, stiffness, strength,
   dilation and softening, wall friction, rate and nonlocal entries (optional), gas and heat (independent).
3. **Silo or hopper discharge is validation only**, never a fit target. A miss sends us back to the stage that
   the sensitivity study names.
4. **Objective weighted by measured scatter** (J near 1 = within scatter); default scatter 5 % of the curve's
   range when a paper gives none, printed in the report.
5. **Search:** identifiability check first (entries the data cannot see are fixed and flagged), bounded least
   squares from several starts for point stages, Gaussian-process Bayesian optimisation for celFoam stages,
   every run cached so a study resumes.
6. **Uncertainty bands, not one number:** Markov chain Monte Carlo on point stages, the surrogate on celFoam
   stages; the validation silo runs at the best set and at corner sets of the bands.
7. **Every package proves itself on a twin experiment** (synthetic data from celFoam with known entries plus
   noise) before real data.
8. **Engine in Python** (`tools/celcalib/`, `celfoam calibrate`), like the setup tool; only the point driver is
   C++. No code is copied from GrainLearning (GPLv2 per PyPI); its published method is read first.

## Consequences

- Work in the CAL series, CAL.0 to CAL.10 (`docs/work-packages.md`, brief `docs/wp/WP-CAL.md`).
- Calibrated entries depend on the numerical settings (damping, reduced stiffness, slow-flow switches) and, for
  flow entries, on the cell size; the calibrated file records both and the tool refuses to mix sets.
- Constant E cannot fit a wide pressure range; E is fitted at the application's stress level. A pressure
  dependent stiffness is a later package only if the fits show the need.
- New tutorial folder `tutorials/calibration/` and a manual chapter (CAL.10).

Plan doc with the reasoning, experiment table and datasets: https://claude.ai/artifact/YRmQub5hKggLwodd9gkMmE
