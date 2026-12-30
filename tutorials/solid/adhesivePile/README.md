# adhesivePile: clay that sticks to a pile

Wall adhesion: a pile is pushed two widths deep into soft undrained clay, once with a surface the
clay sticks to and once with a smooth one. Use it as the template for sticky material on
walls, blades and chutes.

## What this case teaches

- Friction grows with the pressure on the wall, adhesion does not. `footingFriction` is an
  angle, `footingAdhesion` a stress. A wall can have both.
- Adhesion is a shear strength. It needs contact, and a wall never pulls: where nothing presses the
  clay against the pile, the clay lifts off and the adhesion is lost. Stiff clay near the surface does that.
- Adhesion never exceeds the strength of the material: a fully rough wall has the clay's own
  strength, here 2 kPa.
- Undrained clay is Mohr-Coulomb with `phi: 0`, `c` equal to the undrained strength, and nu
  close to 0.5 (0.45 here).
- The flow rules for grains are off (`rules: none`). They are made for frictional material.
- Compare two runs that differ in one line. The difference belongs to that line.

More: [material](../../LESSONS.md#material), [walls and corners](../../LESSONS.md#walls-corners-and-outlets).

## Setup

A flat pile of width B = 0.5 m is pushed at 0.05 m/s into 4 m of soft clay with a strength of 2
kPa, as near the sea bed. The rough pile holds the clay with its full strength, the smooth pile lets it slide.
The difference in force is the adhesion on the two sides.

| | |
| --- | --- |
| Pile | rigid, 0.5 m wide, 0.05 m/s down, 1 m in all |
| Surface | rough: adhesion 2 kPa; smooth: 0 (`./Allrun` makes both, in `case/` and `smooth/`) |
| Clay | 4 m deep, c 2 kPa, phi 0, E 0.6 MPa, nu 0.45, rho 1800 kg/m^3 |
| Walls | smooth sides and floor |
| Mesh | 60 x 46 cells of 0.1 m, one cell deep: 5 cells across the pile |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The pile is an STL surface that cuts the cells. The shear on each cut face is limited to
  adhesion plus pressure times the tangent of the friction angle.
- The weight of the clay presses it against the pile, so gravity is on. What counts is the strength over the
  weight, c/(rho g B): 0.23 here. With 10 (a pile of 50 mm in clay of 10 kPa) the clay stands beside
  the pile without touching it.
- The pile is slow beside the shear wave speed of the clay, 11 m/s. Faster, the damping of the stress waves
  adds to the force.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/adhesivePile
./Allrun          # both runs, about 10 minutes
python3 plot.py   # snapshots.png, force.png
./Allclean
```

## Expected results

![Shear stress in the clay beside the rough and the smooth pile](snapshots.png)

Shear stress in the clay after 0.95 m. Under the foot both piles look the same. Beside the rough pile the
adhesion shears the clay, beside the smooth one the shear stress is zero at the wall.

![Force on the rough and on the smooth pile against depth](force.png)

Force on both piles against theory, and their difference against the adhesion on the two sides.

| Quantity | celFoam | Theory |
| --- | --- | --- |
| Force on the smooth pile, 0.4 to 1 m deep | 1 % below to 2 % above | bearing capacity 5 (1 + 0.2 z/B) c B (Skempton 1951) and the weight of the clay in its place, rho g z B |
| Rough minus smooth, 0.4 to 1 m deep | 0.91 of the hand value, from 0.84 to 0.96 | adhesion x 2 sides x depth |
| Force at 0.98 m, rough | 19.5 kN/m | 19.5 kN/m |
| Force at 0.98 m, smooth | 15.8 kN/m | 15.6 kN/m |

Run of 2026-12-30 with 2.4.0.

- The difference is a little below the hand value because the uppermost 0.1 to 0.2 m of clay hardly press on the pile.
- Over the first 0.2 m the clay is still loading up under the foot. The formula is for the full strength.
- `tests/test_rough_pile.sh` compares a deep section with the exact solution (11.94 c B, within 15 %).
- Up to version 2.3.0 this tutorial had a pile of 50 mm in clay of 10 kPa, and the adhesion added 1.34 of the hand
  value. That was wrong: on cells half as large the same version gives a quarter less force, and the clay lifts off the
  pile. A lasting stress difference drifted through the clay (decision 0206) and pressed it on.

Skempton A.W. (1951), The bearing capacity of clays, Building Research Congress, London, 1, 180-189.

## Make it your own case

- Sticky walls of a silo or chute: give the walls as STL bodies and set `adhesion` beside
  `friction` in `constant/rigidBodies`. Mesh sides (the `walls` list) have friction only.
- A sticky powder: give the material cohesion as well, see
  [siloCohesion](../siloCohesion/README.md).
- For a force you want to use, halve the cell size and compare.
