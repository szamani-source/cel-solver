# heatedMetalPunch: metal that heats up while it is formed

Heat from plastic work: a punch is pressed 3 mm into aluminium, and the metal heats up where
it flows. It also shows that the solver is not only for grains: here the material is a metal
with a von Mises yield stress that hardens. Use it as the template for forming, forging,
cutting and impact.

## What this case teaches

- `plasticHeating: 0.9` turns 90 % of the plastic work into heat, the usual value for
  metals. The rest stays in the metal as stored energy.
- `model: vonMises` with `sigmaY` and `H` is a metal with linear hardening. The flow rules
  for grains are off (`rules: none`).
- `thermal` without `gas` is the mode *material and temperature*: one temperature per cell.
- The punch moves at 4 m/s to save time steps. This is allowed while rho v^2 (43 kPa) is far
  below the yield stress (100 MPa). Check this number when you speed up a slow process.

More: [temperature](../../LESSONS.md#temperature).

## Setup

A smooth rigid punch, 10 mm wide, is pressed 3 mm into a 60 x 30 mm block of aluminium in a
smooth die, in 0.75 ms. The metal flows sideways and up beside the punch. Its plastic work
heats it, and there is no time for the heat to spread.

| | |
| --- | --- |
| Metal | rho 2700 kg/m^3, E 70 GPa, nu 0.33, yield stress 100 MPa, hardening 100 MPa |
| Punch | rigid, smooth, 10 mm wide, 4 m/s, 3 mm deep |
| Heat | c 900 J/(kg K), k 200 W/(m K), 90 % of the plastic work, start at 20 deg C |
| Die | smooth sides and floor |
| Mesh | 60 x 34 cells of 1 mm, one cell deep: 10 cells across the punch |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The energy equation is solved on the same cells; its heat source is the plastic work of
  the stress update.
- The log prints `Plastic heat` (sum since the start) and the balance of the energy in every
  step.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solidFluidThermal/heatedMetalPunch
./Allrun          # 0.75 ms simulated, about 90 s
python3 plot.py   # snapshots.png, punch.png
./Allclean
```

## Expected results

![Temperature rise under the punch](snapshots.png)

The metal is hottest under the edges of the punch, where it deforms most.

![Pressure on the punch and energy](punch.png)

Pressure on the punch against Prandtl's formula, and where the work of the punch goes.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Pressure at 0.2 to 0.6 mm | 3.07 yield stresses | 2.97 (Prandtl, (2 + pi)/sqrt(3)); more later, as the metal hardens |
| Work of the punch | 10.14 J |  |
| Heat in the metal | 7.66 J, 76 % of the work | at most 90 %; the rest is elastic energy and numerical damping |
| Hottest cell | +32.2 K at a plastic strain of 0.69 | +34.4 K by hand from its strain, before heat flows away |
| Energy balance | closed to 1e-9 J |  |

Run of 2026-12-26 with 2.3.0.

- The heat must stay below `plasticHeating` times the work. If it is above, the time step or
  the cells are too large.
- By hand the heat of a cell is `plasticHeating` (sigmaY e + H e^2/2)/(rho c), with `e` the field
  `epsPEq`. Compare a hot cell like this in your own case. Versions before 2.3.0 failed this check:
  the hottest cell stayed almost cold (decision 0189).
- The temperature does not change the strength here. celFoam has no thermal softening.

## Make it your own case

- Another metal: `rho`, `E`, `nu`, `sigmaY`, `H` in `material`, `c` and `k` in `thermal`.
- A free projectile instead of a punch: `tests/test_taylor_bar.sh` runs a copper rod against
  a wall.
- The same `plasticHeating` works for grains; there the heat comes from friction and is far
  below 1 K in a silo.
