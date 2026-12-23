# 0159: Drucker-Prager cohesion that follows the plastic strain

Date: 2026-12-23. Work package SC.7.

## Context

Sia asked to reproduce Ngo, Kellogg, Zamani et al. (2027), CMAME 464, 119610. Their wheat
hardens, peaks and softens (Fig. 15b); the flat-bottomed bin localises only because of the
softening. Our Drucker-Prager model was perfectly plastic.

## Decision

- `cohesionCurve ((strain factor) ...)` for `druckerPrager`: the cohesion is `c` times the
  factor at the equivalent plastic strain at the start of the step. A factor and not a table
  of strengths, so that `c` keeps its meaning for the rules that read it (shear cap, normal
  cap, tension limit). They use the constant `c`; give the peak as `c`, factor 1.
- Explicit in the plastic strain (one step of lag). A time step strains 1e-5 or less, so the
  lag is far below the width of the curve.
- Without the entry the model is unchanged, bit for bit.
- No nonlocal average: Sia stopped the nonlocal work on 2026-11-24. With softening the
  result depends on the mesh, as the local model of the paper does.

## Conversion of the paper's inputs

Abaqus: q = p tan(beta) + d, flow angle in the p-q plane. Our `plane_strain` fit is the
associated one, so the angles are not those of the paper's Eq. (29) either. beta 41 deg,
psi 5 deg, sigma_c 100 Pa are phi 31.63 deg, psi 2.90 deg, c 50.3 Pa here (theory page of the
manual has the formulas). The Couto runs until now (phi 30.17, psi 1) are beta 39.9 deg,
psi 1.7 deg in their terms.

## Consequences

`tests/test_cohesion_curve.sh` checks the curve in uniaxial and triaxial compression. The
Lode-angle factor K of the extended model is still missing (K = 1 only).
