# 0214 A wedge and a 3D sector are compared with the same time step

Date: 2026-12-31. Status: accepted. Follow-up of 0193 and 0206.

## Context

`tests/test_wedge_silo.sh` compares one axisymmetric wedge of 15 degrees with a 90 degree sector of six such wedges in 3D: "the
cells are the same, so only the wedge treatment can differ", Beverloo's C within 1 %. With the step of 0206 to 0213 the wedge gave 0.801 and
the sector 0.790, 1.4 % apart. The step of 2.3.0 gave 0.786 and 0.788.

## Finding

The cells are the same but the time step was not. The sector's cells at the axis are 2.6 mm wide around the axis, the wedge has
no neighbours there and only its radial and vertical size counts. The sector took 21 725 steps, the wedge 6341. The same wedge
with other time steps (E 0.1 MPa, 10 mm cells, `stressJumpVelocity 1` is the step of 2.3.0):

| Courant number of the wedge | 0.7 | 0.4 | 0.2 | 0.13 | 0.1167 | 0.05 |
| --- | --- | --- | --- | --- | --- | --- |
| Rate, present step [kg/s] | 3.741 | 3.739 | 3.722 | 3.712 | 3.701 | 3.708 |
| Rate, step of 2.3.0 [kg/s] | | 3.703 | | 3.630 | | 3.643 |

The rate settles as the step gets smaller, so this is the usual error of a finite time step and not something that adds up from
step to step: 0.8 % at the usual Courant number of 0.4, and 1.7 % with the step of 2.3.0. The sector gave 3.688 kg/s with the present step and
3.713 with the old one. At the sector's time step the wedge is therefore

- 0.4 % above the sector with the present step (Courant number 0.1167, as many steps as the sector),
- 2.2 % below it with the step of 2.3.0 (Courant number 0.13). The 0.2 % found before was two errors that cancelled.

Round-off is not the reason: g changed by 1e-7 moves the wedge's rate by 0.1 %.

## Decision

The test gives the wedge the time step of the sector (`maxCo` 0.1167) and checks that the numbers of steps agree within 2 %. The limit of
1 % stays. The rate of the wedge with its own step is printed with its distance to the sector.

## Consequences

- No change of the solver.
- The comparison is stricter: the step of 2.3.0 would not pass it.
- Rates carry an error of up to 1 % from the time step at `maxCo 0.4`. Compare two runs of different meshes with this in mind, and
  give both the same step where less than that matters.
