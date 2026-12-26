# 0183 Principal stresses of a face by a square root, not by a cubic

2026-12-26, WP 3.7g. Found by following one difference between one and two processors to the face where it began.

## Context

The shear cap (0023, `shearCap`), the normal cap (0028) and the flow rules that ask whether a cell yields need the largest
and the smallest principal stress. The Lagrange step took them from OpenFOAM's `eigenValues` (v2512), which solves the
characteristic cubic. Where two principal stresses are nearly equal, rounding decides if the cubic has three real roots
or one. With one real root the function warns "Eigenvalue computation fails" and returns 0 for one of the others. The
warning had been switched off because it filled the logs of wedge runs, and the value was kept, to stay the same bit for
bit.

Two equal principal stresses are no rare case. In every bed at rest the two sideways stresses are equal. For a stress of
618 Pa down and 265 Pa sideways, 200 values each:

| Shear stress | Wrong largest principal stress |
| --- | --- |
| 1e-4 Pa and less | none (the shear is ignored) |
| 3e-4 to 0.02 Pa | 36 to 62 % of the values: 0 in place of -265 Pa |
| 0.07 Pa | 10 % |
| 0.2 Pa and more | none |

With 0 in place of -265 Pa the state seems to lie beyond yield, and the face is allowed no more shear than it has. The face
slips although the sand is far from slipping. This happens at the edge of moving regions, where the shear is small but not
zero. The material models are not affected; they have used Jacobi rotations from the start.

## Decision

`principal` in `eulerianSolidLagrange.C`: in a plane or a wedge the direction across the plane is a principal one, and the
other two stresses are c - r and c + r with c = (sxx + syy)/2 and r = sqrt(((sxx - syy)/2)^2 + sxy^2). In 3D the Jacobi
rotations of the material models (`symmetricEigen`). The two other places that called OpenFOAM's `eigenValues` or
`eigenVectors` in our libraries use them too.

## Consequences

- No face slips below yield. It also removed one of the two causes why runs on one and two processors parted; the other
  is in decision 0184.
- Every flow changes a little. All tutorials were run again.
- Do not call `eigenValues` or `eigenVectors` of OpenFOAM on a stress.
