# stlHopper: a 60 deg hopper from STL walls

The stlSilo tank (T0 material) with its flat floor replaced by two STL hopper walls at
60 deg to the horizontal (half angle 30 deg), meeting the side walls at y = 0.32 m and
leaving a 0.06 m gap over the mesh outlet patch (WP 4.5, decisions 0047, 0051, 0052).
The hopper walls cut the 10 mm mesh at every angle. Material settles for 0.3 s with the
outlet closed, then the hopper runs empty.

## What this case teaches

- Inclined STL walls in a plain mesh: quick to set up, right for the flow rate.
- For wall stresses use a mesh that follows the hopper wall, as
  [wedgeHopper](../wedgeHopper/README.md) or [conicalSilo](../conicalSilo/README.md) do. Here
  the wall cuts every cell differently, so the stress of a single wall cell is less certain.
- On steep walls the whole fill moves (mass flow) and nothing stays behind. For mass flow there
  is a theory of the flow rate, the hour-glass theory (`tools/silo_reference.py --hopper 30`).

More: [mesh](../../LESSONS.md#mesh).

## Setup

| | |
| --- | --- |
| Walls | STL bodies `leftWall`, `rightWall`, `leftHopper`, `rightHopper` (constant/triSurface), friction 20 deg |
| Fill | to y = 0.61 m, void above |
| Material | as siloDischarge (Mohr-Coulomb phi 35, c 0, mu(I) placeholders); E = 0.1 MPa by default |
| Mesh | 46 x 65 cells of 10 mm, one cell deep |

## Numerics

- Explicit Lagrange step plus remap onto the fixed mesh (decision 0013): MUSCL-Hancock
  face states with an acoustic Riemann solver, Jaumann stress rate (Hughes-Winget),
  time step from the CFL limit with `maxCo 0.4` (`system/controlDict`).
- Remap: unsplit, face based; default limiters (MC for the main fields, superbee for the
  plastic history, decision 0017).
- Material plus void with the free-surface rules (decisions 0021-0028); the flow rules for
  tanks and silos: mu(I) friction with `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`,
  `fullBlend` and the slow-flow options `yieldShearJump no`, `slowFlowJump yes`,
  `fullBlendVoid (0.02 0.2)` (decision 0185).
- Settling: gravity ramps in over 0.1 s (`gravityRamp`) and the velocity is damped at
  250 1/s (`damping`) until the outlet opens (decision 0020). The outlet is a wall with
  friction until `openTime`, then an outflow face (decisions 0026, 0027).
- STL walls are immersed cut cells (decisions 0047, 0051, 0052): the 60 deg hopper
  walls cut the square cells at every angle; small cut cells are merged with a
  neighbour in the Lagrange step.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
cd tutorials/solid/stlHopper
./Allrun          # E = 0.1 MPa, runs to empty, about 2 minutes
./Allrun 10       # T0 stiffness, about 25 minutes
python3 plot.py   # snapshots.png, mass.png, rate.txt (needs numpy, matplotlib)
./Allclean
```

## Expected results

![Snapshots](snapshots.png)

![Mass in the hopper](mass.png)

- Mass flow: the whole fill moves and the hopper empties completely (no dead zones on
  the 60 deg walls), 3.5 s after opening. The mass falls on a straight line: the rate does not
  depend on how full the hopper is.
- Steady rate per metre of depth, run of 2026-12-26 with 2.3.0:

| | Rate (kg/s/m) | Against theory |
| --- | --- | --- |
| This tutorial, 10 mm cells (6 across the outlet) | 101 | -8 % |
| 5 mm cells | 107 | -4 % |
| Hour-glass theory | 111 | |

The hour-glass theory (Nedderman, Statics and Kinematics of Granular Materials, 1992, chapter 10)
takes a radial flow in which the material yields everywhere and no stress is left on the arc
through the outlet edges. With the angle of internal friction phi, the wall friction mu_w, the half
angle alpha, K = (1 + sin phi)/(1 - sin phi), N = K - 1 + K mu_w/alpha and
r0 = D/(2 sin alpha), the speed on that arc is
v0^2 = g (sin alpha/alpha) r0 (N + 2)/(N - 1), and the rate is 2 alpha r0 rho v0.
`plot.py` prints it beside the result.

The flat tank of `stlSilo` gives 71 to 74 with the same material: there the sand itself has to
form the funnel, so it is slower. Up to version 2.2.3 this hopper gave 66, no more than the flat
tank, because cells above the outlet were filled too densely (decisions 0180, 0181, 0185).
