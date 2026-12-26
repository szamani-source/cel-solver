# wedgeHopper: the plane wedge hopper of Ngo et al. (2027)

A small wedge hopper with steep walls that empties in mass flow. The speed and the mass
flow at the outlet are compared with the Abaqus CEL run of Ngo et al. (2027).

## What this case teaches

- Mass flow in a steep hopper on a mesh of leaning cells. One family of mesh lines stays
  horizontal, which the free surface rules need.
- This case showed that the default face solver holds slow, stiff material back: 0.45 kg/s on
  the first mesh we tried, against 1.0 with the slow-flow options and about 1.1 in Abaqus
  (0160).
- To find such an error, change only `E`. A slow flow of grains should hardly depend on it.

More: [flow rules](../../LESSONS.md#flow-rules).

## Setup

A slice, 25 mm thick, of a wedge hopper with walls at 30 degrees to the vertical and a 0.1
m slot. It is filled to 0.59 m. The wheat settles for 0.3 s, then the slot opens and the
hopper discharges for 0.3 s. Compared with the paper: the mean speed and the mass flow at
the outlet (Fig. 34).

| | |
| --- | --- |
| Geometry | half of the hopper: outlet half width 0.05 m, wall at 30 deg to the vertical up to a half width of 0.3 m, filled to 0.59 m; slice of 25 mm |
| Material | wheat, linear Drucker-Prager: beta 41 deg, dilation 5 deg, uniaxial strength about 100 Pa; inputs phi 30.65 deg, psi 2.9 deg, c 48.4 Pa; rho 856 kg/m3, E 10.674 MPa, nu 0.3 |
| Walls | friction coefficient 0.2; `left` is the symmetry plane |
| Mesh | 1,400 cells that follow the wall, 3 mm at the outlet growing to 17 mm |
| Run | outlet opens at 0.3 s, end 0.6 s, writes every 0.025 s |

- **Yield surface.** The paper's run uses a rounded cross-section of the cone (K = 0.95).
  celFoam has the circular one only, so phi is lowered from 31.63 to 30.65 deg to match
  its mean strength (decision 0160).
- **Mesh.** The rows of cells follow the hopper wall; the solver treats every cell as a
  general hex.
- **Inclined walls.** `linearWalls` matters here: it takes the velocity at the wall from a
  straight line through the neighbouring cells.

## Numerics

- Explicit Lagrange step plus remap, `maxCo 0.4`.
- Rules for partly filled cells: `shearCap`, `spreadLayers`, `normalCap`, `fullBlend`;
  constant friction.
- The four slow-flow options `yieldShearJump no`, `slowFlowJump yes`, `linearWalls yes`
  and `fullBlendVoid (0.02 0.2)` (decisions 0158 to 0160). They need `fullBlend yes` and are off
  by default.
  Without them the damping meant for fast waves holds slow Drucker-Prager flow back.
- Gravity ramps in over 0.1 s, and the velocity is damped until the outlet opens.

## How to run

```bash
celfoam tutorials ~/celfoam-cases && cd ~/celfoam-cases/solid/wedgeHopper
./Allrun             # E 10.674 MPa on 2 processors
./Allrun 10.674 1    # on one processor
python3 plot.py      # outlet.png, snapshots.png and rate.txt
./Allclean
```

In a source checkout run the same commands here after sourcing OpenFOAM and building
celFoam. A stopped run continues from its last write: run `./Allrun` again.

## Expected results

Run of 2026-12-26 with 2.3.0 on the shipped settings:

|  | celFoam | Abaqus, paper |
| --- | --- | --- |
| Mean outlet speed 0.1 s after opening, m/s | 0.86 | 0.87 |
| Mean outlet speed 0.2 s after opening, m/s | 1.11 | 1.16 |
| Mean mass flow 0.15 to 0.25 s after opening, kg/s | 1.10 | 1.14 |
| Mass flow at the end, 0.29 s after opening, kg/s | 1.13 | 1.18 |

![Outlet speed and mass flow](outlet.png)

Mean speed and mass flow at the outlet against Fig. 34 of the paper.

![Speed in the hopper](snapshots.png)

Speed in the hopper at the end of the run: the whole width moves (mass flow).

celFoam stays within about 3 % of the Abaqus speed from 0.05 to 0.15 s after opening and is 6 % slower at 0.3 s; the mass flow is 1 to 4 % lower from 0.14 s on.

Two formulas bracket both codes (this half slice of 25 mm). Beverloo for a slot in a flat floor
gives 1.09 kg/s (C = 1.03). The hour-glass theory for a mass-flow hopper gives 1.66 kg/s; it leaves out the
stress on the free arch at the outlet, so it is an upper limit
(`tools/silo_reference.py --hopper 30 --rho 856 --phi 30.65 --delta_w 11.31 --D 0.1`).
