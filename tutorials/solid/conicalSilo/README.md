# conicalSilo: the conical wheat silo of Ngo et al. (2027)

A full-scale cylindrical silo on a conical hopper, computed with Abaqus CEL by Ngo et al.
(2027). This tutorial runs the same silo in celFoam and compares the wall stress and the
outlet flow with the published curves.

## What this case teaches

- How to repeat an Abaqus CEL case: conversion of the material, the same corner, the same
  averaging of the wall stress. The published curve is a mean over 100 mm of wall.
- The full set of slow-flow options, with constant friction. It is the closest to Abaqus and the
  best start for a new conical silo.
- A silo is one short YAML file: `celfoam setup celSetup.yaml case` builds the wall-aligned
  mesh, the STL shell and all dictionaries.
- Stress waves run through the silo after the opening. Compare means over 20 ms, or the same
  moment in both codes.

More: [judging a result](../../LESSONS.md#judging-a-result), [flow
rules](../../LESSONS.md#flow-rules).

## Setup

A steel cylinder, 1.0 m across and 2.0 m tall, stands on a cone at 34.3 degrees to the
vertical with a 0.35 m outlet. It starts full of wheat. Gravity comes on with the outlet
closed for 0.5 s, then the outlet opens. Compared with the paper: the stress normal to the
wall 0.05 s after opening (Fig. 42), and the mass flow, speed and density at the outlet
(Fig. 44).

| | |
| --- | --- |
| Geometry | template `conicalHopper` of `celfoam setup`: cylinder 1.0 m, cone 34.3 deg, outlet 0.35 m; the cylinder-cone corner is sharp as in the paper (`filletTransition 0.002`) |
| Material | wheat, linear Drucker-Prager: beta 41 deg, dilation 1 deg; as inputs of the plane-strain fit phi 31.63 deg, psi 0.577 deg, c 1.2 Pa (uniaxial strength 2 Pa); rho 856 kg/m3, E 10.674 MPa, nu 0.3 |
| Walls | friction coefficient 0.2 |
| Mesh | 7,584 cells on a 5 deg wedge, 12 mm in the cone, 3 to 5 mm at the outlet |
| Run | outlet opens at 0.5 s, end 1.0 s, writes every 0.05 s |

- **Same silo, other method.** Abaqus uses node velocities and an octant or quarter model;
  celFoam uses cell velocities and a wedge with one cell around the circumference.
- **Corner.** Keep the corner sharp, as in the paper. A rounded corner carries a layer of high
  stress a few mm wide: material that turns along a wall smoother than itself needs it
  (decision 0165), and it grows with the radius.
- **Outlet.** celFoam has a 20 mm vertical lip and a rounded outlet edge; the paper's cone
  ends at the outlet. Without the lip the flow changes by about 2 %.
- **Dilation.** The paper also shows 5 degrees (`psi: 2.90` in `celSetup.yaml`). There celFoam
  settles at 122 kg/s, 3 to 5 % below Abaqus.

## Numerics

- Explicit Lagrange step plus remap, `maxCo 0.4`.
- Rules for partly filled cells: `shearCap`, `spreadLayers`, `normalCap`, `fullBlend`. The
  friction is constant (no mu(I)), as in the paper.
- The four slow-flow options `yieldShearJump no`, `slowFlowJump yes`, `linearWalls yes`
  and `fullBlendVoid (0.02 0.2)` (decisions 0158 to 0160). They need `fullBlend yes` and are off
  by default.
  Without them the damping meant for fast waves holds slow Drucker-Prager flow back.
- Gravity ramps in over 0.1 s, and the velocity is damped until the outlet opens.

## How to run

```bash
celfoam tutorials ~/celfoam-cases && cd ~/celfoam-cases/solid/conicalSilo
./Allrun          # writes ./case, checks it and runs 1 s on 4 processors
./Allrun 0.002    # a short check
./Allrun 1 1      # on one processor
python3 plot.py   # outlet.png, wall-stress.png, snapshots.png and rate.txt
./Allclean
```

In a source checkout run the same commands here after sourcing OpenFOAM and building
celFoam. A stopped run continues from its last write: run `./Allrun` again.

## Expected results

Run of 2026-12-31 on the shipped settings:

|  | celFoam, 12 mm | Abaqus, paper |
| --- | --- | --- |
| Mass flow 0.1 s after opening, kg/s | 90 | 87 |
| Mass flow 0.2 s after opening, kg/s | 125 | 119 |
| Mass flow 0.3 s after opening, kg/s | 134 | 129 |
| Mass flow 0.4 s after opening, kg/s | 136 | 131 |
| Peak wall stress 0.05 s after opening, kPa | 24.5 | 26.0 |

![Mass flow, outlet speed and outlet density](outlet.png)

Mass flow, speed and density at the outlet against the paper's curves for 1 degree of
dilation.

![Stress normal to the wall](wall-stress.png)

Stress normal to the wall 0.05 s after opening. The published curve is averaged along the
wall over about 100 mm, so celFoam is averaged the same way; the thin line shows every
wall cell.

The dotted line is silo theory with the inertia of the computed flow: Janssen in the
cylinder, Walters' passive state in the cone (`tools/conical_silo_theory.py`, decision
0169). The right panel is the mean of the outputs from 0.25 s after opening to the end
of the run. The mean lies on Janssen in the cylinder (within 6 % from 0.8 to 1.8 m, 16 % above it at
0.6 m) and reaches the peak of Walters' theory at the corner, 27.2 against 26.0 kPa in the
wall cells; in the middle of the cone it is about 25 % below theory, near the outlet a third.
At 0.05 s celFoam and Abaqus agree with each other (within 7 % from 0.7 to 1.5 m) and are both
20 to 40 % above Janssen in the cylinder.

![Speed and pressure in the silo](snapshots.png)

Speed and pressure at the end of the run.

The flow is 3 to 5 % above the published curve at every time in the table. The outlet
density falls to 830 kg/m3 against 844 in the paper. The pale bands in the pressure near
0.55 m are one or two rows of cells high. They sit where the plug above begins to deform and
jump from row to row between two outputs, by up to a quarter of the pressure. Read stresses
there from a mean over several outputs. No cell is denser than its pressure says
(`tools/density_check.py`); the material that accelerates through the outlet is up to 2.6 % looser.
