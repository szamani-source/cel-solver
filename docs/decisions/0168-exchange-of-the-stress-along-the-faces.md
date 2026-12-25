# 0168: Exchange of the stress along the faces between two cells

Status: accepted (2026-12-25, WP SC.15)

## Context

With decision 0167 the stress of cut wall cells lies on straight lines. In the discharge of the
small silo (sharp corner, 4 mm cells) one error stayed: just above the corner the vertical
stress alternates from cell column to cell column, and the alternation grows up the wall with
time. It also shows with a mesh-boundary wall (0.1 s after the opening, 8 mm above the corner,
first five columns: 2.92, 2.23, 2.64, 2.81, 3.00 kPa).

1. The stress components along a face (P s P with P = I - nn, for a vertical face the vertical
   and the hoop stress) do not act on that face. The force balance does not see their jump, and
   the wave solution at the face has no dissipation for it: it is a stationary contact.
2. An alternating vertical stress does push the columns apart where it changes with height:
   it drives an alternating velocity, which only the shear dissipation of the face solution
   holds (speed c_s), and that velocity strains the columns again. Together this is a diffusion
   up the column with D = c^2 h/(2 c_s) (c, c_s pressure and shear wave speed, h cell width),
   about 0.4 m2/s here. An error that enters at the corner reaches 0.1 m within 0.03 s. This
   explains why every earlier variant looked good at 0.02 s and worse at 0.1 s.
3. Particle methods for granular material have the same noise and cure it with a diffusion of
   the stress (Feng, Fourtakas, Rogers, Lombardi, Computers and Geotechnics 138, 2021,
   104356): coefficient 2 zeta h c with zeta = 0.1, all stress components, less the
   hydrostatic part.

## Decision

A new setting `stressExchange` (materialProperties), a fraction a of the pressure wave speed. At
the end of the Lagrange step two full cells side by side across gravity exchange through their
open face

    a c A P (2 d - d_O - d_N)/4 P,   P = I - nn,

with d the difference of their stress and d_O, d_N the next differences along the row of cells on
either side, all less the hydrostatic part. It is built from the second difference of the stress
in each cell, which is zero in a cell without a neighbour on one side (wall, void). An alternation
from cell to cell is exchanged in full (a c A times its difference), a straight profile not at all.
The components that act on the face are not touched, so the force balance is the same. What one
cell gains the other loses. Horizontal faces have no exchange, a leaning face the share
1 - (n.g)^2/g^2. Without gravity the term is off.

**The term must be linear in the stress.** Three forms with a switch were tried first: the jump of
the limited face states (as in the particle method), the same without the cases where that jump
has the sign opposite to the difference of the cells, and only the part of the difference that
alternates. All three act more in one direction than in the other. Each pressure wave that lifts
the wall column then loses stress to its neighbour, and nothing comes back when the wave drops: at
the usual wall position (wall cells 52 % open) the wall stress just above the corner was 5 to 7 %
below the run without the term 0.05 s after the opening. The linear form gives the value of the
run without it there.

The exchange stops the diffusion of point 2 at the distance sqrt(D h/(4 a c)) = h
sqrt(c/(8 a c_s)), about 2 cells at a = 0.05: the reach of a corner error is a number of cells
and goes to zero with the mesh.

The default is 0.05 on axisymmetric wedge meshes with the second-order scheme, 0 elsewhere (no
case of this kind has been compared there yet).

## Consequences

Small silo of decision 0167, sharp corner, 4 mm cells. Stress waves move the stress by a third up
and down with a period of 15 ms after the opening, so the values are means of 20 outputs from
0.081 to 0.1 s after it; such a mean repeats within 1 % with another Courant number.

Vertical stress [kPa] in the first five columns from the wall, 84 mm above the corner:

| Wall | Version 2.2.3 | With 0167, 0168 and 0170 |
|---|---|---|
| Mesh boundary | 2.68 2.55 2.70 2.59 2.58 | 2.69 2.67 2.66 2.64 2.62 |
| STL, wall cells 48 % open | 2.81 2.56 2.72 2.60 2.57 | 2.70 2.67 2.65 2.64 2.62 |
| STL, usual position, 52 % open | 2.74 2.66 2.73 2.61 2.64 | 2.68 2.67 2.66 2.65 2.63 |

- The alternation is gone along the whole cylinder, and the wall position changes the stress of the
  cylinder by less than 1 %. In version 2.2.3 it is there with every wall, also without STL.
- What is left is the first column of cells in the last five rows above the corner. 10 mm above it
  the first column carries 3.61 kPa with the mesh-boundary wall, 3.85 at 48 % open and 3.14 at the
  usual position (version 2.2.3: 3.59, 3.93, 3.19); from the second column inward all agree. The
  exact flow has a slip surface that starts at the corner and rises inward at about 45 degrees. It
  is 3 to 4 mm wide on 1 mm cells and about 12 mm on 4 mm cells, so these cells lie inside it.
  Four times the exchange changes the value by 1 % (3.81 for 3.85): the rest is made at the corner,
  not carried there.
- The same silo on 2 mm cells with this version (usual position) lies on the 4 mm curves above that:
  2.71 kPa in the wall cells 84 mm above the corner, 3.19 at 40 mm (4 mm cells 3.14 to 3.33). Its
  own uneven first column is again about five rows high, 10 instead of 20 mm.
- At the usual wall position the stress at the corner no longer depends on the cell size (added
  2026-12-25). In that 2 mm run the wall lies almost on a mesh line (the last wall cells are 5 % open and
  merged), a position that reads high at the corner like the other three. A run with 2 mm cells only
  within 30 mm of the wall and of the corner, wall cells 54 % open, gives the 4 mm values. Vertical
  stress [kPa] in the first 6 mm at the wall, by height above the corner:

  | Wall | Cells | 2-6 mm | 6-10 mm | 10-14 mm | 14-20 mm | 20-30 mm | 60-100 mm |
  |---|---|---|---|---|---|---|---|
  | STL, 52 % open (usual) | 4 mm | 2.99 | 3.12 | 3.19 | 3.21 | 3.23 | 2.74 |
  | STL, 54 % open | 2 mm at the corner | 2.99 | 3.09 | 3.17 | 3.24 | 3.25 | 2.71 |
  | STL, 5 % open | 2 mm | 3.40 | 3.40 | 3.41 | 3.39 | 3.34 | 2.76 |
  | STL on a mesh line | 4 mm | 3.70 | 3.86 | 3.71 | 3.54 | 3.36 | 2.74 |
  | STL, 48 % open | 4 mm | 3.70 | 3.85 | 3.74 | 3.62 | 3.50 | 2.79 |
  | Mesh boundary | 4 mm | 3.48 | 3.61 | 3.51 | 3.39 | 3.29 | 2.76 |

  So the positions other than the usual one read up to 25 % high in the last 20 mm above the corner,
  and that excess halves with the cell size (the 5 % open run used version 2.2.3 until 0.06 s after the
  opening). The tutorials and the setup tool use the usual one.
- Against theory (decision 0169) the cone follows Walters within about 10 %. In the cylinder the
  wall stress leaves the Janssen curve 200 mm above the corner and is 20 to 30 % above it near the
  corner, on 4 and 2 mm cells alike.
- Couto silo with the 50 mm rounding (decision 0165), 4 mm cells, wall cells 58 % open, 0.1 s after
  the opening from the same resting state. Vertical stress [kPa] in the first five columns from
  the wall:

  | Height | Version 2.2.3 | With 0167, 0168 and 0170 |
  |---|---|---|
  | 0.60 m | 11.5 14.0 13.3 13.1 13.3 | 13.2 13.2 13.3 13.4 13.4 |
  | 0.56 m | 11.5 14.4 13.5 13.3 13.6 | 13.0 13.3 13.5 13.7 13.8 |
  | 0.52 m | 11.5 14.6 14.3 14.3 14.7 | 13.5 14.3 14.8 15.0 15.1 |

  The strip one cell wide is gone, and the section averages of both versions coincide. The layer
  on the rounding stays, as the force balance requires (0165): its peak in the wall cells is 30.5
  instead of 26.1 kPa. The hoop stress of the wall cells along the cone, 60 mm below the corner, is
  16 % above that of the third cell instead of 33 %; with a sharp corner (12 mm cells) it is 0 to 6 %.
- Against a 1 mm mesh (version 2.2.3, 0.05 s after the opening, 10 mm above the corner, columns to
  10 mm from the wall: 2.99 to 3.35 kPa) the usual position gives 3.00, 3.04, 3.47 kPa.
- `tests/manual/test_cut_wall_alignment.sh` checks four wall positions with these means.
- `tests/test_stress_exchange.sh`: an alternation of the stress decays at the rate of the
  formula, the sum over the cells is kept, a straight profile stays as it is, a step up and a step
  down give mirror images, two ranks give the serial result.
- Merging only cells less than 30 % open was tried again with the exchange and rejected: the wall
  cell then reads 12 % low 0.02 s after the opening (ratio 0.77, 1 mm mesh 0.88).
- The staggered step (`lagrangeScheme staggered`, 0156, optional) keeps `stressExchange` 0 by
  default. The exchange was built for the face velocities of the cell-centred step. In the
  staggered step the silo of `tests/test_staggered_step.sh` crept at 0.0102 mm/s at rest with it
  (limit 0.01) and at 0.0026 mm/s without it.
- `tests/test_graded_wall.sh` (0155) compares the two face positions without the exchange now: with
  it the jump in the wall column is 0.1 to 2.5 Pa for both, instead of 7 to 22 Pa. It also checks
  that the default settings stay below 5 Pa.
