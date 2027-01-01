# 0225 A face that yields and hardly carries shear

Date: 2027-01-01. Status: accepted. Follow-up of 0182. Work package SC.22.

## Context

The pressure check of Couto's silo with Drucker-Prager, `tests/manual/test_hopper_pressure.sh dp`, stopped on a user's cluster with a division of
zero by zero ("sigFpe") in the routine behind `shearCap`: at 1.50 s on four processors and at 1.24 s on two, each time at the same step.

## Finding

`capShear` takes the share x of the shear jump tj of a face that keeps the shear tb of the face within its limit, |tb + x tj|^2 <= |tb|^2 + d2 (0182).
Where the jump adds to tb, x = dn/(bn + D) with bn = tb.tj/|tj|^2, dn = d2/|tj|^2 and D = sqrt(bn^2 + dn). On a face that yields without the jump d2 is zero, and x
should be zero. But where tb is below some 1e-320 Pa, next to the smallest number a computer holds, bn rounds to zero as well, and x is 0/0.

## Decision

The share is zero where d2 is zero and the jump adds to the shear, without a division. All other values are the same to the last digit. The formula has its own
header, `shearShare.H`, so that a test can call it alone: `tests/test_shear_share.sh`.

## Consequences

- No result changes. A run that stopped there goes on.
- The setting `shearCap` is on in all tutorials with sand, so the stop could have come in any of them; it needs a shear that fades to nothing beside a cell that
  moves.
