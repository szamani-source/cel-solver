# flatBottomedBin: funnel flow in the flat-bottomed bin of Ngo et al. (2027)

A flat-bottomed bin discharging in funnel flow: a fast core over the outlet between
standing material. The speed across the bin is compared with the Abaqus CEL curves of Ngo
et al. (2027).

## What this case teaches

- Funnel flow: a fast core beside material that stands still. The edge between them forms
  because the strength falls with strain (`cohesionCurve`).
- Softening makes the shear band as thin as the cells. Compare meshes of the same cell size, as
  the paper does.
- The stiffness is ten times lower than in the paper to save time. At the paper's stiffness the
  flow is 6 % lower and the peak speeds still agree within 5 %.
- The outlet needs low cells: the rate depends on their height.

More: [material](../../LESSONS.md#material), [limits and open
questions](../../LESSONS.md#limits-and-open-questions).

## Setup

The bin is 0.5 m wide, 0.142 m deep and filled to 1.0 m, with a 0.1 m slot in the middle
of the floor. The wheat settles for 1 s, then the slot opens. The wall friction is too low
to hold the material, but the flat floor is not steep enough to slide on, so zones beside
the outlet stay in place. Compared with the paper: the speed 80 and 120 mm above the
outlet, 2.85 s after opening (Fig. 39).

| | |
| --- | --- |
| Geometry | half of the bin, 0.25 m wide, in plane strain; outlet half width 0.05 m; filled to 1.0 m |
| Material | wheat, linear Drucker-Prager: beta 41 deg, dilation 5 deg; inputs phi 31.63 deg, psi 2.9 deg; strength about 150 Pa rising to 160 Pa and falling to 115 Pa with plastic strain (`cohesionCurve`); rho 856 kg/m3 |
| Stiffness | E 1 MPa, about ten times softer than in the paper, which makes the run about three times faster (see Expected results) |
| Walls | friction coefficient 0.2 on the side wall and the floor; `left` is the symmetry plane |
| Mesh | 7,332 cells: 7 mm; above the outlet 5 mm wide and 2.5 mm high |
| Run | outlet opens at 1.0 s, end 3.85 s, writes every 0.05 s |

- **Plane strain.** The front and back faces are frictionless, so one layer of cells
  stands for the full depth.
- **Local model.** The paper compares a local and a nonlocal softening law. This tutorial
  uses the local one; on 7, 6 and 5 mm meshes the flow in celFoam stayed the same within 1
  %.
- **Outlet cells.** The flow depends on the height of the cells above the outlet: use
  about 20 cells across the half outlet or cells of 2.5 mm height, as here.

## Numerics

- Explicit Lagrange step plus remap, `maxCo 0.4`.
- Rules for partly filled cells: `shearCap`, `spreadLayers`, `normalCap`, `fullBlend`;
  constant friction.
- The four slow-flow options `yieldShearJump no`, `slowFlowJump yes`, `linearWalls yes`
  and `fullBlendVoid (0.02 0.2)` (decisions 0158 to 0160). They need `fullBlend yes` and are off
  by default.
  Without them the damping meant for fast waves holds slow Drucker-Prager flow back.
- Gravity ramps in over 1 s, and the velocity is damped until the outlet opens.

## How to run

```bash
celfoam tutorials ~/celfoam-cases && cd ~/celfoam-cases/solid/flatBottomedBin
./Allrun           # E 1 MPa on 4 processors
./Allrun 10.674    # the paper's stiffness
./Allrun 1 1       # on one processor
python3 plot.py    # speed.png, snapshots.png and rate.txt
./Allclean
```

In a source checkout run the same commands here after sourcing OpenFOAM and building
celFoam. A stopped run continues from its last write: run `./Allrun` again.

## Expected results

Two runs of 2026-12-31 with 2.4.0 on the shipped settings, on four processors and on one (pictures), and one of 2027-01-02
with 2.5.0. The speeds are those of one moment, and there the runs differ by up to 11 %; the mass flow, a mean over 1.4 s, by 0.1 %:

|  | celFoam, 7 mm | Abaqus, 7 mm |
| --- | --- | --- |
| Peak speed 80 mm above the outlet, m/s | 0.60 to 0.64 | 0.613 |
| Peak speed 120 mm above the outlet, m/s | 0.43 to 0.48 | 0.406 |
| Mass flow of the full bin, 1.4 to 2.8 s after opening, kg/s | 8.81 | 8.1 to 9.4 |

![Speed across the bin at two heights](speed.png)

Speed 80 and 120 mm above the outlet, 2.85 s after opening, against Fig. 39 of the
paper. Between the core and the standing zone, 60 to 190 mm from the centre, celFoam is 10 to 20 %
slower (0.11 to 0.12 against 0.13 m/s at 150 mm). The standing zone begins where it does in the paper, about 200 mm
from the centre at the lower height and 235 mm at the upper one. The paper's own 7, 6 and 5 mm curves differ as much.

![Speed and plastic strain in the bin](snapshots.png)

Speed and plastic strain 2.85 s after opening. The material beside the outlet hardly moves.

The mass flow of the paper is worked out from the speeds in Fig. 39 and the bin's depth of
0.142 m; the flow plotted in Fig. 36 is about twice as high and does not fit that depth.

Beverloo's law for a slot gives rho sqrt(g) D^1.5 = 12.0 kg/s times a constant C for this outlet (D 0.1 m, depth
0.142 m, no grain size). celFoam gives C = 0.74, the paper 0.67 to 0.78. Published continuum runs
with less friction give 1.4 to 1.55 (`docs/spec/silo-reference.md`), and C falls with the friction.

**Stiffness.** With the paper's 10.674 MPa (`./Allrun 10.674`, about 1.8 h on 4 cores) the flow is 6 % lower: 8.3 kg/s,
with peak speeds of 0.58 and 0.41 m/s at the two heights, 6 % below the paper and equal to it. Up to version 2.2.3 it was
about 15 % lower: the solver overestimated the friction inside stiff material (decision 0191).
