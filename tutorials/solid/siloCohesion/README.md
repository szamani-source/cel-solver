# siloCohesion: the T0 tank with cohesion

Sia's target tank (T0, `tutorials/siloDischarge`) with a cohesive material: c = 500 Pa
instead of 0. The material settles for 0.3 s with the outlet closed, then the outlet
opens. With a narrow outlet the material arches over it and the flow stops; with a wide
one it flows. Allrun runs three outlet widths side by side: below, just below and above the
critical width.

## What this case teaches

- Cohesion needs only `c`. The material then carries tension up to c/tan(phi) and tears where it
  exceeds that.
- A tank that stops flowing can be right: below Jenike's critical width the material arches over
  the outlet. Run narrow and wide outlets side by side to see that the solver knows the
  difference.
- Close to the critical width a small error decides. The 100 mm outlet is 8 % below it: no free flow, but the
  fill creeps down at about 1 % of the free rate; on 5 mm cells a dome falls out and the arch above it stands. Up to version 2.3.0 a false drift of
  the stress (0206) made it creep faster and, on 10 mm cells, break through after 0.8 s. Real silos are designed
  well above the critical width, and a verdict is safe where the width differs from the critical one by more
  than about 30 % (0097).

More: [material](../../LESSONS.md#material).

## Setup

| | |
| --- | --- |
| Tank | 0.40 m wide, filled to 0.60 m, outlet centred in the floor: 80, 100 and 140 mm |
| Material | rho 1800 kg/m3, E 10 MPa (T0), nu 0.3, Mohr-Coulomb phi 35 deg, c 500 Pa (placeholder) |
| Tensile strength | c cot(phi) = 714 Pa (default; `sigmaT` sets another value) |
| Friction | mu(I) placeholders as `siloDischarge` (decision 0037) |
| Flow rules | the set for tanks and silos (decision 0185) |
| Walls, floor | friction 20 deg; outlet closed until 0.3 s; walls have no adhesion |
| Mesh | 10 mm square cells, 40 x 62, one cell deep |

Jenike's critical width for a slot outlet is B_c = sigma_c / (rho g), with the
unconfined strength sigma_c = 2 c cos(phi) / (1 - sin(phi)) = 1920 Pa here: B_c = 109 mm.
Below it a cohesive arch can carry the material above the outlet; above it, it cannot.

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
- Cohesion: contact faces carry tension up to `sigmaT` (default c cot(phi)) and tear
  beyond it; a cell stretched beyond it opens void (decision 0054).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # tools/setup_openfoam.sh installs it
./Allwmake                                          # from the repository root, once
cd tutorials/solid/siloCohesion
./Allrun                # outlets 80, 100 and 140 mm, side by side (folders D80, D100, D140)
./Allrun "60 120"       # other widths: multiples of 20 mm
python3 plot.py         # snapshots.png, mass.png, result.txt (needs numpy, matplotlib)
./Allclean
```

Change `c` (and optionally `sigmaT`) in `constant/materialProperties` before `./Allrun`
to try another cohesion; `E` 1e6 runs about three times faster and gives the same
critical width (decision 0054).

## Expected results

![Snapshots](snapshots.png)

The outlet opens at 0.3 s. With 80 mm (top row, well below Jenike's 109 mm) the cohesive material
carries itself over the open outlet and next to nothing falls out. With 100 mm (middle row, 8 % below
the critical width) no flowing zone forms, but the fill creeps down slowly. With
140 mm (bottom row) a flowing zone forms above the outlet and the tank empties; grey cells inside
the stream are void, where the material tears apart at its tensile strength.

![Mass in the tank](mass.png)

| Outlet | Discharged in 1 s | Rate over the last 0.2 s |
| --- | --- | --- |
| 80 mm | 0.1 % of the fill | 0.3 kg/s/m (0.3 % of Beverloo with C = 1): holds |
| 100 mm | 0.6 % of the fill | 2.4 kg/s/m (1.3 % of Beverloo with C = 1): creeps, no free flow |
| 140 mm | 30 % of the fill | 160 kg/s/m (54 % of Beverloo with C = 1): flows |

Run of 2026-12-31 with 2.4.0 (E 10 MPa, 10 mm). Cohesive material falls in lumps, so the rate goes up and down by a fifth
from one tenth of a second to the next. Runs that differ in the last digits, or by 0.01 to 0.1 % in the cohesion, gave 130 to 179 kg/s/m with the 140 mm outlet and
29 to 32 % of the fill: compare such rates over a longer time or over several runs. On 5 mm cells the 80 mm outlet lets out 0.03 % of the fill
and then nothing, so its creep is an effect of the cells. With 100 mm on 5 mm cells a dome 65 to 85 mm high comes loose above the outlet, falls
out within a second of the opening (3.6 and 4.5 % of the fill in two runs), and the arch above it holds the rest. That is the
picture behind Jenike's formula; so close to the critical width the fine cells are needed to see it. With soft material (E 1 MPa) a tank near its critical width still creeps at about 1 % of Beverloo's rate:
a plug of the whole fill slides down slowly (decision 0097), and Jenike's criterion looks at the arch
only.

The test `tests/test_cohesion.sh` watches the first 0.5 s. In that time the critical width at
c = 500 Pa lies between 100 and 120 mm (Jenike 109 mm), at E = 1 and 10 MPa; at c = 250 Pa it
lies between 40 and 60 mm (Jenike 55 mm).

## Dictionaries first used here

`c` was already an entry of the Mohr-Coulomb model; since WP 3.5 (decision 0054) it also
sets the tensile strength of the free-surface rules: contact faces between material
cells carry tension up to `sigmaT` (default c cot(phi)) and tear beyond it, and a cell
stretched beyond it opens void. With c = 0 (or `sigmaT 0`) the material separates as
soon as it pulls, as in `siloDischarge`.
