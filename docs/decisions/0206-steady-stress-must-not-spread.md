# 0206: A steady stress peak must not spread along the wall

Date: 2026-12-30. Status: accepted. Follow-up of 0158 and 0163. Completed by 0207 and 0212.

## Context

Sia (2026-12-30), on a large axisymmetric silo with a sharp corner between cylinder and cone, run with
version 2.3.0: "The stress pattern, specially near the sharp corner, is wrong. we get fish hooks that we
never got before." Along the wall the normal stress peaked about ten cells below the corner and turned back
towards it, where theory has its peak, and just above the corner it jumped up before it fell to the value of the
cylinder. Both were there before the outlet opened. The sum of the vertical forces was right.

## Finding

A coarse silo of that kind at rest shows the hooks. They do not come from the wall rules of 2.3.0: with
`stressExchange 0`, with `wallLines no` and with both the wall stress is the same within 3 %. They grow while
nothing moves: from 0.5 to 1.5 s the stress just above the corner rose by 14 %, and the peak moved from 4.5 to 5.5 cells
below the corner.

The face solver corrects the velocity of a face by the stress difference of its two cells over the impedance, d =
(s_O - s_N) n/(2 rho c). That damps waves. At rest the cells stand still, but where the stress has a peak or a step
the reconstructed stresses of the two sides differ for good, d stays, and through the strain it moves stress from the
peak to its surroundings in every step. This is a diffusion of the stress of third order in the cell size where the
profile is smooth and of first order where the slope limiter acts. Its reach grows with time and with the number of
wave crossings of a cell: about h (c t/8h)^(1/4), 3 cells after a hundredth of a second in a 1 m silo and 7 to 10 cells
after ten seconds in a large one. That is why short runs of small silos did not show it.

Test of the cause: the same silo with d kept out of the strain (`stressJumpVelocity 0.02`) has its peak and the dip
above the corner where a finite element model without any code in common has them.

Two earlier texts judged this wrongly. Decision 0163 kept the part of d across the face, "it ties the pressures of
neighbouring cells together", and called the dip above a sharp corner a false one; the reference then was celFoam on 1
mm cells, which carries the same diffusion. The finite element model shows that the dip is real while the silo rests.

## Decision

With the second-order cell-centred step the part of d that lasts is cut from the strain, along and across the face:
`stressJumpVelocity 0`, `stressJumpTime 100` and the new switch `stressJumpAcross yes` are the defaults, for all flow
rules. A wave keeps its damping, because the running mean of d over 100 wave crossings of a cell is zero for it. What
a steady d can still move is d times that time, however long the run: the peak is spread over two to three cells and
stays there. The force on the face keeps all of its damping.

Where material flows, a share of the lasting part stays. With du the speed difference of the two cells of a face and
D the lasting part, the face keeps the share a^2/(a^2 + D^2) of D, a = `stressJumpShare` du, 0.1 by default. At rest and in
creep D is larger than du and nearly all of it goes; in a flowing silo D is 0.01 to 0.05 du and nearly all of it stays.

`stressJumpVelocity 1` gives the step of 2.3.0.

## Why a share stays in flow

The first version cut D everywhere. On coarse cells silos then discharged more slowly: the tank of
`tutorials/solid/siloDischarge` at 1 MPa by 7 %, the hopper of `test_flow_stiffness.sh` by 6 % at 1 MPa and 10 % at
10.7 MPa, the tank of `test_discharge.sh` by 16 %. Finer cells, Beverloo and Abaqus all lie on the other side, so this
was an error added and not one removed. D is small in flow, but it lets the stress even out at the edge of the dead
corners, against the damping of the coarse cells.

Tried for the share: min(a, D) of D (switches; the sharp wave of `test_lagrange_step.sh` then misses its limit by
1e-4), a/(a + D) (keeps too much at rest: 2.3 % change above the corner in a second), a^2/(a^2 + D^2) (kept). With
`stressJumpShare 0.2` the sharp wave misses its limit.

## Results

Numbers of this section: before decision 0207, which leaves the part of D that alternates from cell to cell in the strain. The
pages of the tutorials have the numbers with both.

Silo of 6 m, cone at 25 degrees, 0.15 m cells, at rest; pressure on the wall [kPa], mean over 1 to 3 cells
(`tests/test_corner_creep.sh`):

| | below the corner, 0.5 s | 1.5 s | above it, 0.5 s | 1.5 s |
|---|---|---|---|---|
| Version 2.3.0 | 69.1 | 66.7 | 32.9 | 35.3 |
| Now | 73.6 | 73.3 | 29.2 | 29.6 |
| Finite elements, 75 mm | | 73.8 | | 22.4 |

- The rest above the corner is the spread over two to three cells; it shrinks with the cells, not with time.
- Waves: all checks of `test_lagrange_step.sh` pass, with the default and with the whole lasting part cut
  (`tests/test_stress_jump_time.sh`). With a memory of 30 crossings a wave along the diagonal of 3D cells grows by
  2e-4 per crossing; with 10 the order falls below the limit.
- A run stopped and started again gives the same bits.
- Flow, before and now: tank of `tutorials/solid/siloDischarge` at 1 MPa 93.9 and 93.3 kg/s per metre; hopper of
  `test_flow_stiffness.sh` 1.114 and 1.080 kg/s at 1 MPa, 0.863 and 0.850 at 10.7 MPa. With the plain rules the soft
  tank of `test_discharge.sh` loses most, 74 and 68 kg/s per metre.
- Cohesive tank, outlet 8 % below Jenike's critical width (`tutorials/solid/siloCohesion`, 100 mm): it holds. Before, it
  crept and broke through after 0.8 s, so the drift also was a creep of material that should stand. (With 0207 it creeps
  at 1 % of the free rate; on 5 mm cells it creeps with 0206 alone too, and faster. See 0207.)
- Slow pile in clay (a flat pile of 50 mm pushed at 0.1 m/s into clay of 10 kPa, the old setup of
  `tutorials/solid/adhesivePile`). Here D is larger than du all over, so the change is large. Force at 5 to 6 cm depth [N per 10
  mm of width], sticky pile:

  | | 10 mm cells | 5 mm cells |
  |---|---|---|
  | Version 2.3.0 | 46.2 | 34.1 |
  | Now | 35.9 | 33.8 |

  Both tend to the same value and the new step is there on the coarse cells. The clay stands beside the pile without
  touching it, as clay that strong does; the drift had pressed it on, and the page took the false adhesion (1.34 of the
  hand value) for a result. The tutorial now has a pile of 0.5 m in clay of 2 kPa, where the weight keeps the contact:
  force within 2 % of Skempton's bearing capacity plus weight, adhesion 0.94 of the hand value (with 0212).
- Rough pile section moving through clay (`tests/test_rough_pile.sh`, 10 mm cells): 11.57 c D per metre against 11.94
  (Randolph and Houlsby), 10.47 with version 2.3.0.
- `tests/test_graded_wall.sh`, part 1, tests an earlier remedy for a one-cell jump at a graded wall (0155) by itself. It now
  sets `stressJumpVelocity 1` beside `stressExchange 0`: with the new step 3 Pa of the 20 Pa are left without that remedy,
  so there is nothing to compare. The limits are the same, and part 3 (default settings, 5 Pa) gives 1.6 Pa.
- The other tutorials: see their pages.

The setup tool cut the straight walls of its STL shell in steps of 5 mm; on a silo of 7 m the triangles then took
minutes. The step is now 1 % of the radius, 5 mm at least.
