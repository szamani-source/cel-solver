# 0240: The lower half of a flowing cone is compared with Jenike's radial stress field

Date: 2027-01-02. Status: accepted. Follow-up of 0169 and 0236.

## Context

The large silo tutorial showed a mean vertical stress in the cone up to 50 % above Walters, and we had no explanation. In the same rows the
wall stress agreed with Walters. Both cannot be right unless the stress is spread over the width in another way than Walters takes.

## Finding

Walters balances whole slices. To close the balance he needs the ratio D of the vertical stress at the wall to the mean of the slice. He gets it by
taking the horizontal stress as uniform over the slice. For the cone of the tutorial (25 deg, wall 0.40, friction 35 deg) D is 1.98.

The radial stress field (Jenike 1964; Nedderman 1992, chapter 7) needs no such guess. It solves both equations of equilibrium, with yielding everywhere
and the wall slipping, for stresses that grow in proportion to the distance from the apex. In mass flow every cone approaches it on the way down. It
gives D = 1.55.

| Height above the outlet | celFoam, mean of 1.5 s | Jenike | Walters |
| --- | --- | --- | --- |
| 0.5 m | 3.6 kPa | 4.2 | 2.6 |
| 1.0 m | 6.3 | 6.4 | 4.2 |
| 1.5 m | 7.7 | 8.6 | 6.0 |
| 2.0 m | 10.3 | 10.9 | 8.6 |

celFoam lies 2 to 14 % below the full solution. Nothing is wrong with the mean stress there.

## Decision

- `tools/conical_silo_theory.py` has the field: `radial_field`, `ConicalSilo.radial` and the option `--radial`.
- Its checks: a slice carries its weight to 2e-6, for a cone and for a wedge, and the field ends within 1.5 deg of Jenike's limit of mass
  flow, `90 - (acos((1 - sin phi)/(2 sin phi)) + phi_w + asin(sin phi_w/sin phi))/2`, for three pairs of friction angles.
- The tutorial compares the lower half of the cone with Jenike, above it with Walters. The field knows nothing of the load from above, so it does not hold in the upper half.

## Consequences

- The field exists only for mass flow. The cone of the tutorial is right at the limit (24.8 deg by the formula).
- Walters stays the reference for the wall stress and for the upper half of a cone.
- A mean far above both theories, as in the middle of the cone of a still larger silo, stays an open question.
