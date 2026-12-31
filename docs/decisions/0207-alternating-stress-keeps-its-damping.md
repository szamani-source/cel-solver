# 0207: A stress that alternates from cell to cell keeps its damping

Date: 2026-12-30. Status: accepted. Completes 0206, before its release. Completed by 0212.

## Context

Decision 0206 keeps the lasting part D of the stress-jump velocity out of the strain, except for a small share where
material flows. Before the release all tests and tutorials ran again. One of them, a thin band that slides inside a layer
of softening cohesive powder, had become wrong: the shear stress went up and down from cell to cell in the blocks
beside the band, 1.9 and 1.3 kPa where the band carries 1.26 kPa, and grew until a second row of cells yielded.

## Finding

A stress that alternates from cell to cell along a line exerts no net force on any cell: the mean of two neighbours is the same
at every face. So the momentum equation does not see it. Only the correction d, which follows the difference of
the two cells, takes it away. That is why the cell-centred step needs d at all.

Something has to feed it. A band one cell wide does: the speed jumps by V within one cell, its centre moves with V/2,
and the mean velocity at its faces moves the block beside it by V/8 to V/4 although the block is rigid. In the step of 2.3.0 D
grew until it held the face still. With 0206 the share that stays is a^2/(a^2 + D^2) of D, at most a/2 = 0.05 of the
speed difference: too little for this, and the more D grows the less stays. The block's first row is strained in every step.

A real peak or step also has a lasting D, but a different pattern. Along a line of cells the D of a peak are 0, +, -, 0, those of a
step 0, +, 0, those of the alternating stress +, -, +, -.

## Decision

The part of D that alternates stays in the strain (`eulerianSolid::alternatingJump`). For a face, take the face opposite to it in
the owner cell and the one in the neighbour cell. What stays is the part of D that both of them turn back: the smallest of the
three, if both have the opposite sign, else nothing. Across and along the face are taken apart. A cell without an open face on
its other side (a wall) sets no limit. No new setting: it belongs to the memory of 0163 and 0206.

It uses the running means of the end of the last step, for all faces, so the result does not depend on the order of the faces or on
the number of processors. The first try took the share from the old mean and applied it to the new one: where a wave arrives the old mean is
round-off, its sign is chance, and 1 and 2 processors differed by 6e-10. Now the old mean itself is what stays.

With the pattern of a band the alternating part falls by a factor 0.3 from cell to cell (r^3 + r^2 + 3r = 1), so it is gone after three
cells.

## Other forms

- The usual filter (2 D - D_left - D_right)/4, as in 0168: best at the band (as 2.3.0), but it keeps three quarters of a peak of one cell. The
  corner of `test_corner_creep.sh` then drifts by 7.1 % in a second, as in 2.3.0 (7.2 %).
- The geometric mean of the two opposite faces instead of the smaller one: between the two, no gain.

## Results

- Shear layer, one row soft, plate at 0.02 m/s (`tests/test_slip_band.sh`, new): the two rows on each side of the band are within 8 % of its strength
  and stay so (version 2.3.0: 5 %; 0206 alone: 72 % after half a second and growing). The blocks carry an even stress.
- Corner of a 6 m silo at rest (`tests/test_corner_creep.sh`): below the corner 73.8 kPa after 0.5 s and 74.1 after 1.5 s (0206 alone
  73.6 and 73.3, finite elements 73.8), above it 28.8 and 28.9 (29.2 and 29.6).
- Waves (`test_lagrange_step.sh`, `test_stress_jump_time.sh`): all limits as before, 1, 2 and 4 processors the same to 1e-14.
- Hopper of `test_flow_stiffness.sh`: 1.094 kg/s at 1 MPa and 0.857 at 10.7 MPa (0206 alone 1.080 and 0.850, version 2.3.0 1.114
  and 0.863).

- The same corner for longer: 74.3 kPa after 2 s, 74.5 after 4 s, 74.7 after 6 s. A drift of 0.15 % a second is left (0206 alone 0.2 to
  0.4 %, version 2.3.0 7 %).
- Cohesive tank of `tutorials/solid/siloCohesion`, outlets 80 and 100 mm (Jenike's critical width 109 mm), fill let out in the first
  second:

  | | 80 mm, 10 mm cells | 80 mm, 5 mm cells | 100 mm, 10 mm cells | 100 mm, 5 mm cells |
  | --- | --- | --- | --- | --- |
  | 2.3.0 | 0.15 % | | 3.7 %, breaks through | 1.35 % |
  | 0206 alone | 0.02 % | 0.03 % | 0.25 %, stops | 3.0 % after 0.4 s, breaks through |
  | 0206 and 0207 | 0.08 % | 0.03 % | 0.58 % | 1.0 % |

  So 0206 alone looked better on 10 mm cells only. At 100 mm, 8 % below the critical width, every version creeps on fine cells.

## Also tried and left out

- The alternating part limited to half of the speed difference of the two cells: corner, band and tank the same.
- No alternating part between two yielding cells: a third less creep at 80 mm, none less at 100 mm.

## Remaining

A band one cell wide carries more shear than its strength, because the face force keeps all of its damping: about rho c V/9 with c the
shear wave speed and V the slip speed, against rho c V/14 in 2.3.0. That is 4 % in the test and 10 % at 0.05 m/s (3 and 7 %).
It does not shrink with the cells while the band stays one cell wide. A material with a length scale of its own does not have it.
