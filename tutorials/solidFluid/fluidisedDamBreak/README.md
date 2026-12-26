# fluidisedDamBreak: a fluidised column of fine beads collapsing

A column of fine glass beads, 0.2 m wide and 0.4 m high, stands against the end wall of
a long channel with its weight carried by air blown up through it. At t = 0 the gate
is gone and the column collapses. Because the pore pressure takes the grains' friction
away, the fluidised flow runs out more than twice as far as the same column dry. The
case reproduces the experiments of Roche et al. (2008, J. Geophys. Res. 113, B12203)
with the published model of the same experiments (route B: Gueugneau et al. 2017,
Aravena et al. 2021; WP F.8, decisions 0133, 0137, 0138).

## What this case teaches

- A fast collapse. Both flow-rule sets meet here: mu(I) friction, and no elastic damping between
  yielding cells. Without the second part the run-out changes with the mesh (0137, 0138).
- The gas is not solved from the drag here. The pore pressure is carried with the grains and
  fades with one `diffusivity`, as published models of this experiment do (0133). Reading them
  first saved us from inventing our own.
- The dry collapse comes first. Only when it is right does the fluidised one tell something
  about the gas.
- Define the front before you compare: continuous material, without grains sprayed ahead.

More: [gas in the pores](../../LESSONS.md#gas-in-the-pores), [flow
rules](../../LESSONS.md#flow-rules).

## Setup

| | |
| --- | --- |
| Channel | 3.0 m long, 0.45 m high, open at the top; one cell (10 mm) deep |
| Column | 0.2 m wide (x0) and 0.4 m high (h0) against the left wall; the gate opens at t = 0 |
| Grains | glass beads, d 75 um, rho_p 2500 kg/m3, gas fraction 0.42 (expanded packing), bulk 1450 kg/m3 |
| Material | Mohr-Coulomb phi 24 deg (static angle of the beads), c 0, psi 0, E 1 MPa, nu 0.3; mu(I) with mu_2 tan 33 deg, I0 0.3; compaction cap (lambda* 0.0044 from 1 Pa: soft until it compacts by its 3.5 % expansion) |
| Walls | side walls smooth; floor 22 deg (Sia, WP F.8k); the reservoir's porous floor (`floorRes`, under the column) blows air at the rate that carries the column's weight |
| Start | pore pressure p = rho_b g (h0 - y) (fully supported, as in Roche's experiments); stress isotropic, the total stress -rho_b g (h0 - y) |
| Gas | route B: the pore pressure moves with the grains and diffuses with kappa = k p0/(mu e) = 0.110 m2/s (the packing's own value, no fit), and only lowers the friction (`frictionOnly`) |
| Mesh | square cells: 10 mm (300 x 45, default) or 5 mm (600 x 90, the validated mesh) |

`makeColumn.py` writes the start fields (`0/alpha`, `rho`, `p`, `sigma`) for the chosen
cell size; `dry/` is the same column without gas (`constant/gasProperties` removed, the
stress at rest with K0 = nu/(1 - nu)).

## The gas input

```
model        poreGas;
rhoP         2500.0;        // glass density [kg/m^3]
d            7.5e-05;       // bead diameter [m]
T            293.15;        // [K]
p0           101325.0;      // [Pa]; p is gauge
drag         ergunWenYu;
coupled      yes;
diffusivity  0.11;          // route B: the pressure is carried with the grains
                            // and diffuses [m^2/s]
frictionOnly yes;           // p lowers the friction only; the grains carry the
                            // support ratio p/P
inflow { floorRes 0.006478660196634505; }   // air through the reservoir floor [m/s]
```

`0/p`: `fixedValue` 0 at the open top, `fixedGradient` on `floorRes` (its flux is set by
`inflow`), `zeroGradient` on the walls. The material keywords first used here
(`overfillStress`, `yieldShearJump`, `slowFlowJump`, the cap's `capLambda` and
`capP0`) are commented in `constant/materialProperties` and listed in the manual.

## Numerics

- The solid as in version 1 (explicit Lagrange step plus remap, `maxCo 0.4`), with two
  rules for flowing granular material: no elastic shear jump between yielding cells
  (`yieldShearJump no`, decision 0137) and the normal jump between yielding cells
  scaled by the flow's Mach number (`slowFlowJump yes`, decision 0138). With them the
  collapse converges with the mesh: the front at 20 mm thickness agrees within 3.8 % on
  10, 5 and 2.5 mm cells (`tests/manual/test_collapse_convergence.sh`).
- Route B (decision 0133): each step the pressure is carried with the material across
  the faces (as its support ratio p/P with P the mean total stress, second order,
  bounded), then diffuses implicitly with kappa; void cells and the open surface are at
  p = 0 (WP F.8i). The pore pressure lowers the grains' friction: the yield uses
  sigma + p I.
- Gravity acts from the start, no damping (`damping 0`).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # tools/setup_openfoam.sh installs it
./Allwmake                                          # from the repository root, once
cd tutorials/solidFluid/fluidisedDamBreak
./Allrun            # 10 mm cells: fluidised, then dry/; about 10 minutes each on one core
./Allrun 5 4        # 5 mm cells (the validated mesh; about 8 times the work) on 4 processors
./Allrun 10 1 gas   # only the fluidised run
python3 plot.py     # front.png, snapshots.png, front.txt (numpy, matplotlib)
./Allclean
```

The run writes every 0.02 s to 1.82 s, 9 sqrt(h0/g). A restart (`startFrom latestTime;`)
matches the continuous run bit for bit (the gas solver's state, including the support
ratios, is written in `<time>/uniform/poreGas`, WP F.9).

## Expected results

![Front against time](front.png)

The front of the deposit (the end of the continuous material from the gate; grains
sprayed ahead do not count) against time, in Roche's units, from the run of this
tutorial as shipped (10 mm, default `pTolerance`, 2026-12-26 with 2.3.0):

| | Run-out from the gate | Front speed, t/sqrt(h0/g) 1.5 to 4 |
| --- | --- | --- |
| Fluidised, 10 mm (this run) | 5.15 h0 (-10 % of 5.75) | 2.01 m/s (-28 % of sqrt(2 g h0) = 2.80) |
| Dry, 10 mm (this run) | 2.88 h0 (+9 % of 2.63, Breard et al. 2019) | 1.23 m/s |
| Fluidised, 5 mm (WP F.8k, `tests/manual/test_fluidised_collapse.sh`) | 6.24 h0 (+8.5 %) | 2.26 m/s (-19.5 %) |
| Dry, 5 mm (WP F.8k) | 2.73 h0 (+5 %) | |
| Roche et al. (2008), fluidised | 5.5 to 6 h0, stops at about 6.5 sqrt(h0/g) | sqrt(2 g h0) |

The fluidised column runs out about twice as far as the dry one: the pore pressure
carries the weight, so the grains have no friction until it diffuses away (time scale
h0^2/kappa = 1.5 s, about 7 sqrt(h0/g)). The front keeps a nearly constant speed while
the flow is supported, then slows and stops. It is 20 to 28 % slower than Roche's
sqrt(2 g h0): a column kept fully supported throughout reaches Fr 1.54, the
frictionless value 1.55 (Roche 1.41), so full support alone does not close the gap
(decision 0133). The front curve steps back where the thin sheet behind
the front breaks into patches less than half a cell thick.

**The front is not repeatable, the material behind it is.** Five runs that differ only by round-off
(`E` changed by 1e-13), on 10 mm cells:

| | Run-out | Front speed | 95 % of the material within |
| --- | --- | --- | --- |
| five runs (one of 2026-11-28 gave a run-out of 4.90) | 5.15 to 5.72 h0 | 2.01 to 2.16 m/s | 5.94 to 6.17 h0 |

Round-off decides where the thin sheet at the front breaks up, and the front is counted to the first
gap. The distance that holds 95 % of the material moves by 2 % only. Compare two runs by it
(`front.txt` lists it), and read run-out and front speed as the bands above. The 5 mm mesh cuts the
sheet less.

![Snapshots](snapshots.png)

Material fraction at t = 0, 2, 4 and 9 sqrt(h0/g): the fluidised column (left) spreads
as a thin flowing layer; the dry one (right) stops as a wedge from the wall.

`log.celFoam` shows the lift check's warning from the first steps (decision 0135): the
column is fluidised by design, and route B represents that support as lost friction,
with the grains at their packed density, as the published models of this experiment
do; the warning is expected here.

Why round-off matters here: the column starts at zero effective stress, where it decides which
cells yield first (decision 0141). Runs on more processors land in the same bands.
