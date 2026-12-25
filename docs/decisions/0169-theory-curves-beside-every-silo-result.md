# 0169: Theory curves beside every silo result

Status: accepted (2026-12-25, WP SC.16)

## Context

Sia (2026-12-25): "always compare with theoretical formulation as well (such as nederrman or
other available formulas) the comparison could also guide you better." Until now Janssen's
formula and single published values stood beside our silo results, and variants of the scheme
were judged against each other and against finer meshes.

## Decision

`tools/conical_silo_theory.py` gives the section mean, the vertical stress at the wall and the
stress normal to the wall over the height of a conical silo: Janssen in the cylinder (active
state), Walters' slices in the cone (passive state, uneven stress over the section), the form
Nedderman gives and Zheng and Yu (2015) use for the Couto silo. Two things are added: a rounded
transition with the local wall angle, and the inertia of the discharge. For the solver's
Drucker-Prager cone (`fit plane_strain`, phi 30.17 degrees) the friction angle that counts is
21.5 degrees in the cylinder and 29.1 degrees in the cone.

A silo result is shown with these curves, and a change of the scheme is judged against them too.

## Consequences

- `tests/test_conical_silo_theory.sh` holds the tool to the published values (K_A 0.338, C_p
  2.23, m 3.73, 4.4 and 29 kPa) and to its own force balance.
- The slice balance needs the term 2 (D - 1) in the exponent when the vertical stress at the
  wall is D times the mean. Without it the stress low in the cone comes out at twice the value.
- The theory moves each slice as one piece and switches the state at the transition at once. It
  gives the size of the jump there, not how the stress spreads over the centimetres around it.
