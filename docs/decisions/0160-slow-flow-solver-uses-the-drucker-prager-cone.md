# 0160 The slow-flow face solver checks the Drucker-Prager cone itself (WP SC.8)

Date: 2026-12-23. Status: accepted; the options stay opt-in.

## Context

The plane wedge hopper of Ngo et al. (2027, Fig. 34) discharges at 1.2 falling to 1.1 kg/s
in Abaqus CEL and at 0.45 kg/s in celFoam with the default face solver (780 cells). Only one
input was changed at a time: the rate falls with the elastic modulus (1.06, 0.82, 0.45 kg/s
at 0.1, 1, 10.674 MPa). Slow granular flow should hardly depend on it, but the damping of the
acoustic face solver grows with rho c, so the damping holds the flow back.

`yieldShearJump no` and `slowFlowJump yes` (decisions 0137, 0138) remove that damping between
yielding cells, but did nothing here (0.47 kg/s). They tested yielding against the
Mohr-Coulomb surface of the same phi. A Drucker-Prager material flows on its own cone, which
lies inside that surface for most stress states, so flowing cells were not recognised.

## Decision

`constitutiveModel::strengthRatio` gives the shear stress over the strength on the model's
own surface (Drucker-Prager: sqrt(J2)/(xi c - eta p), with the cohesion curve). A cell yields
when it is above 1 - 0.03. Models without it (Mohr-Coulomb) keep the check of 0137.

## Consequences

Steady rate of the hopper [kg/s], paper inputs, K = 1 instead of 0.95:

| Face solver | 1 MPa | 10.674 MPa |
| --- | --- | --- |
| Default | 0.82 | 0.45 |
| yieldShearJump no, slowFlowJump yes, this check | not run | 0.86 |
| The same with linearWalls yes (0158) | 1.11 | 1.00 |

- 10 % dependence on E is left on this mesh, 25 % on the coarse mesh of the test. It is not
  the stress caps, nor `slowFlowMin`. Its source is not known.
- `tests/test_flow_stiffness.sh`: rate at 10.674 over 1 MPa at least 0.70 with the options,
  and at most 0.50 with the default solver (control).
- Changes Drucker-Prager runs that use `yieldShearJump no`; defaults are unchanged.
- Conical silo of the same paper (12 mm mesh, sharp transition, 1 degree dilation, restarted at
  the opening): steady rate 133 kg/s against 131 in the paper and 116 with the default solver;
  wall-normal and vertical stresses change by less than about 1.5 kPa.
- The stress layer at a rounded transition (0157, 0158) stays: 12 mm, 0.1 s after opening, wall
  cell over next cell in pressure at y = 0.445 m +19 % (default solver +11 %).
