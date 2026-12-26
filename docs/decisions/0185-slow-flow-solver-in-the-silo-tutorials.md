# 0185 The silo tutorials and the setup tool use the slow-flow face solver

2026-12-26, WP 3.7h. Changes the advice of decisions 0050 and 0160.

## Context

The face solver damps every jump in speed between two cells with the impedance rho c, which grows with the stiffness E. In
sand that is flowing this damping has no counterpart in nature. The rule set of 2026-11-18 (0050: mu(I) friction with
`shearCap`, `spreadLayers`, `flowImpedance`, `normalCap`) was meant to remove it, and was checked on a plane tank only. The
options that leave the damping out between flowing cells (`yieldShearJump no`, `slowFlowJump yes`, `fullBlendVoid (0.02 0.2)`,
decisions 0137, 0138 and 0160) stayed optional.

The re-check of all tutorials for 2.3.0 ran both on a round silo: 0.2 m wide, outlet 60 mm, sand with a friction angle of
35 degrees, a 5 degree wedge of 10 mm cells (`tests/wedgesilo`). C is the Beverloo factor; measured values for round outlets
are 0.55 to 0.65.

| Rules | C at E = 0.1 MPa | 1 MPa | 10 MPa |
| --- | --- | --- | --- |
| 0050 | 0.70 | 0.87 | **0.35** |
| 0050 in version 2.2.3 | 0.69 | 0.89 | **0.36** |
| 0050 with the slow-flow options | 0.73 | 0.70 | 0.74 |
| the same with constant friction (no mu(I)) | 0.80 | 0.79 | 0.86 |

The rate of a real silo does not depend on the stiffness of the bed. With the old rules it changes by a factor of 2.5, and at
the stiffness of the tutorials it is about half of what is measured.

The rate still rises with a finer mesh, as it does in published mu(I) calculations, which also end above the measured values:

| Rules, E = 0.1 MPa | 10 mm (3 cells across the outlet radius) | 5 mm | 2.5 mm |
| --- | --- | --- | --- |
| 0050 (E 0.1 MPa, before decisions 0182 to 0184) | 0.69 | 0.72 | 0.84 |
| 0050 with the slow-flow options | 0.73 | 0.78 | 0.87 |

The plane tank T0 (10 mm cells, means of three runs that differ by round-off, `tests/manual/test_discharge_scatter.sh`,
final solver of 2.3.0) gives 89.5 / 79.9 / 74.1 kg/s per metre at E = 0.1 / 1 / 10 MPa with the new set (range 1 to 2 %).
In 2.2.3 with 0050 it gave 73.6 / 61.0 / 58.8, with a range of 27 % at 10 MPa.

## Decision

- All tutorials of flowing sand or grain in tanks and silos use mu(I) friction, `flowImpedance`, `shearCap`, `normalCap`,
  `spreadLayers`, `fullBlend yes`, `fullBlendVoid (0.02 0.2)`, `yieldShearJump no` and `slowFlowJump yes`. The cases that
  repeat a published run keep their friction law.
- `rules: recommended` of the setup tool writes the same set. With `fullBlend: no` it writes the four old rules only, because
  the slow-flow options need the blend (0160). `rules: none` writes nothing, as before.
- The solver's own defaults do not change: a case that names no rule runs as it did.
- `linearWalls` belongs to inclined walls (0158, 0160) and stays off elsewhere.

## Consequences

- Case files written by an earlier version keep their rules and their results. To move one, add the last four entries.
- A new case from the setup tool discharges faster than the same case from 2.2.3 if E is above about 3 MPa.
- `tests/test_celsetup_numerics.sh` checks what the tool writes.

## Follow-up, 2026-12-26: with the wall friction of decision 0191

Decisions 0187 to 0191 came after the tables above. The same silo with the final solver, Beverloo's C over the same window
(tank mass 90 to 70 % of the mass at opening):

| Rules | Cells | E = 0.1 MPa | 1 MPa | 10 MPa |
| --- | --- | --- | --- | --- |
| 0050 | 10 mm | 0.74 | 0.57 | 0.17 |
| 0050 with the slow-flow options | 10 mm | 0.80 | 0.82 | 0.93 |
| 0050 with the slow-flow options | 5 mm | 0.85 | 0.86 | 0.90 |
| 0050 with the slow-flow options | 2.5 mm | 0.98 | | |
| The same with a constant friction angle | 10 mm | 0.90 | 0.89 | 0.84 |

The decision holds: with the old set the rate still falls to a quarter at a real stiffness, with the new one it changes by
5 % on 5 mm cells. All rates are higher than before because a rough floor and the still sand beside the stream now hold the
moving sand with the friction they should, not with more (0191).

The first half second is the same on all three meshes (C 0.79, 0.85 and 0.83 on 10, 5 and 2.5 mm). On 2.5 mm the rate then
rises by a fifth for 0.3 s and comes back. Pictures of that stretch show the whole core falling freely between two shear
bands one or two cells wide: a band is as thin as the cells let it be, and the thinner it is the less it holds. That is the
known mesh dependence of Mohr-Coulomb and mu(I) materials, not a fault of a term. The plane tank gives 94 / 94 / 86 kg/s per
metre at 0.1 / 1 / 10 MPa on 10 mm cells, and 97 / 90 at 0.1 / 10 MPa on 5 mm. A round silo with a flat floor therefore
flows 25 to 50 % faster than Beverloo's formula with its measured constant (0.55 to 0.65).
