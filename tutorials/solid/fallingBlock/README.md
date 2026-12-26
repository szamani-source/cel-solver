# fallingBlock: a steel block falls into sand and tips over

A free rigid body: nobody prescribes its path. A steel block hits a bed of sand while it
turns, digs in, topples and comes to rest, carried by the sand. Use it as the template for
anything that falls, sinks, is thrown or is carried along by the material.

## What this case teaches

- `footingMotion: free` hands the body to the material: its weight and the contact forces
  move and turn it. The other choices are `prescribed`
  ([stripFooting](../stripFooting/README.md)) and `deformable`
  ([deformablePad](../deformablePad/README.md)).
- Mass and inertia belong to the slice that is meshed, not to one metre of depth. Here the
  slice is 10 mm deep.
- The left edge starts a quarter of a cell off a mesh line. An STL face exactly on a mesh
  line gives a false pressure.
- Settling damping is off, because it would brake the body too.

More: [walls and corners](../../LESSONS.md#walls-corners-and-outlets), [judging a result](../../LESSONS.md#judging-a-result).

## Setup

A steel block, 60 mm wide and 160 mm high, stands on a 150 mm bed of dry sand. It moves down
at 1 m/s, as after a fall from 5 cm, and turns clockwise at 6 rad/s. The sand stops it, the
spin carries its centre past the corner, and it falls on its side.

| | |
| --- | --- |
| Block | 60 x 160 mm steel, 7850 kg/m^3: 0.7536 kg and 1.834e-3 kg m^2 in the 10 mm slice |
| Start | 1 m/s down, 6 rad/s clockwise (`footingSpeed`, `footingOmega`) |
| Sand | 150 mm deep, Mohr-Coulomb: rho 1800 kg/m^3, E 10 MPa, nu 0.3, phi 35 deg, c 0 |
| Friction | 20 deg on the block, the sides and the floor |
| Mesh | 40 x 40 cells of 10 mm, one cell deep |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The block is an STL surface that cuts the cells. Its six equations of motion (here three:
  two directions and one turn) are solved in every step with the force and torque of the
  material.
- `postProcessing/rigidBodies/footing.dat` holds position, rotation, velocity and spin;
  `postProcessing/bodyForces.dat` holds the force on it.
- The flow rules are the recommended set of the setup tool (mu(I) friction with
  `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`, `fullBlend` and the slow-flow
  options, decision 0185).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/fallingBlock
./Allrun          # 0.5 s simulated, about 90 s
python3 plot.py   # snapshots.png, motion.png
./Allclean
```

## Expected results

![The block hits the sand, digs in, tips over and lies still](snapshots.png)

The block hits the sand, digs in, tips over and lies on its side.

![Height, angle and force on the block against time](motion.png)

Height, tilt and the force of the sand on the block. At the end the force equals the weight.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Force on the block at rest | 7.42 N | 7.39 N, its weight |
| Tilt at which it falls over | past 21 deg, keeps turning | 20.6 deg, where the centre passes over the corner (atan 60/160) |
| Final tilt | 69.0 deg | 90 deg on a hard floor; here the edge has dug into the sand |
| Mass of the sand | constant to round-off | no loss through the moving block |

Run of 2026-12-26 with 2.3.0.

- Look at the force at rest first. If it is not the weight, the run is not finished or the
  block touches a wall.
- The first impact force depends on the cell size and on E. Do not read it as a design load
  without a finer mesh.

## Make it your own case

- Another shape: write your own STL and name it in `constant/rigidBodies`; the shape made
  here is a box.
- Another weight: change `footingMass` and `footingInertia` together. For a box with sides
  a, b and depth d: inertia about z is m (a^2 + b^2)/12.
- A body that is dragged or pushed on a fixed path: `footingMotion: prescribed`.
