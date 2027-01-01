# 0230: Rounding does not decide about a face

Date: 2027-01-01. Status: accepted.

## Context

A silo with STL walls gave stresses on two processors that differed from those on one by 1e-7 to 6e-6, by chance from run to run, with 2.4.0 as
with the changes after it. The difference started in a single step, in a single cell, from 1e-13. Every step of both runs was written
out and the step before the jump started again from both states, with one rule after the other switched off. Two rules let the last digit decide.

## Findings

1. **The limit on the normal jump** (rule 12, `normalCap`; in 3D also rule 8, `shearCap`). The part of the jump that a face takes
   was found by 20 halvings, so to 1e-6. A face that with its whole jump lies on the limit but for the last digit took the whole jump in one
   run and 1e-6 less of it in the other.
2. **Contact in a falling stream.** Cells that fall together carry a normal stress of 1e-12 Pa, the rounding of their speeds times the impedance.
   A face with -1e-12 Pa counted as touching and passed shear on between its cells, one with +1e-12 Pa counted as open and passed nothing.

## Decision

1. The part is found by false position with the Illinois rule, down to rounding (`largestShare` in `shearShare.H`). The yield function along a jump is convex,
   so 5 calls of it do on average, where the halvings took 20.
2. A contact face opens when its normal stress pulls harder than the tensile strength by more than rounding: 1e-12 of the impedance times the
   speeds of its cells, about 1e-8 Pa. Within that the face touches.

There is no setting.

## Results

| | Before | Now |
| --- | --- | --- |
| Silo with STL walls, 83 steps, stress on 1 and 2 processors | 1e-7 to 6e-6 | 2e-12 |
| The same after one step from states that differ by 1e-13 | 3e-10 and 3e-7 | 1e-13 |
| `squareSilo3D`, time per step while it empties | 0.34 s | 0.31 s |

`tests/test_shear_share.sh` has the two new checks: the share is that of 60 halvings in fewer calls, and a stress over the limit in its last digit costs no part of the jump.

## Consequences

Results change in the sixth digit at most where a face is on its limit, and by chance where a stream falls. In flowing material such a
difference grows with time, as any other does, so two long runs on different numbers of processors still agree in their means only.
