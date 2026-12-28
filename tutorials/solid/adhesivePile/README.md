# adhesivePile: clay that sticks to a pile

Wall adhesion: a pile is pushed two widths deep into undrained clay, once with a surface the
clay sticks to and once with a smooth one. Use it as the template for sticky material on
walls, blades and chutes.

## What this case teaches

- Friction grows with the pressure on the wall, adhesion does not. `footingFriction` is an
  angle, `footingAdhesion` a stress. A wall can have both.
- Adhesion never exceeds the strength of the material: a fully rough wall has the clay's own
  strength, here 10 kPa.
- Undrained clay is Mohr-Coulomb with `phi: 0`, `c` equal to the undrained strength, and nu
  close to 0.5 (0.45 here).
- The flow rules for grains are off (`rules: none`). They are made for frictional material.
- Compare two runs that differ in one line. The difference belongs to that line.

More: [material](../../LESSONS.md#material), [walls and corners](../../LESSONS.md#walls-corners-and-outlets).

## Setup

A flat pile of width B = 50 mm is pushed at 0.1 m/s into 0.4 m of clay with a strength of 10
kPa. The rough pile holds the clay with its full strength, the smooth pile lets it slide.
The difference in force is the adhesion on the two sides, and a little more at the foot.

| | |
| --- | --- |
| Pile | rigid, 50 mm wide, 0.1 m/s down, 100 mm in all |
| Surface | rough: adhesion 10 kPa; smooth: 0 (`./Allrun` makes both, in `case/` and `smooth/`) |
| Clay | 0.4 m deep, c 10 kPa, phi 0, E 3 MPa, nu 0.45, rho 1800 kg/m^3 |
| Walls | smooth sides and floor |
| Mesh | 60 x 46 cells of 10 mm, one cell deep: 5 cells across the pile |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The pile is an STL surface that cuts the cells. The shear on each cut face is limited to
  adhesion plus pressure times the tangent of the friction angle.
- The weight of the clay closes the gap above the foot of the pile, so gravity is on.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/adhesivePile
./Allrun          # both runs, about 10 minutes
python3 plot.py   # snapshots.png, force.png
./Allclean
```

## Expected results

![Clay around the rough and the smooth pile](snapshots.png)

Clay round the pile. The rough pile drags it down, beside it the surface rises by 17 mm.

![Force on the rough and on the smooth pile against depth](force.png)

Force on both piles, and their difference against the adhesion on the two sides.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Rough minus smooth | 1.34 of the hand value, from 1.27 to 1.47 | adhesion x 2 sides x depth |
| Force at 98 mm, rough | 11.6 c B |  |
| Force at 98 mm, smooth | 6.6 c B | 5.14 c B for a strip on the surface (Prandtl), more with depth |

Run of 2026-12-26 with 2.3.0.

- The difference is above the hand value because a rough foot also carries more than a
  smooth one, and the hand value counts only the sides.
- Five cells across the pile read the force high. `tests/test_rough_pile.sh` compares a deep
  section with the exact solution (11.94 c B, within 15 % at this cell size).
- Do not read the speed of the one column of cells beside the smooth pile. The shear stress falls to
  zero there within a cell, and the scheme lets such a cell run ahead of its neighbour by about the
  difference of the shear stress over (shear wave speed x density): 2 kPa / (24 m/s x 1800 kg/m3) = 0.05 m/s
  between the two cells, half the speed of the pile. This hardly touches the stress and the force. It is
  small wherever material flows faster than that, and by its formula it halves with the cells.

## Make it your own case

- Sticky walls of a silo or chute: give the walls as STL bodies and set `adhesion` beside
  `friction` in `constant/rigidBodies`. Mesh sides (the `walls` list) have friction only.
- A sticky powder: give the material cohesion as well, see
  [siloCohesion](../siloCohesion/README.md).
- For a force you want to use, halve the cell size and compare.
