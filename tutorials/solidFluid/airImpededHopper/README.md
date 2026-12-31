# airImpededHopper: fine sand discharging against the air in its pores

A plane-flow (slot) hopper of fine quartz sand, run twice: with the gas in the pores
(version 2) and dry. When fine grains flow out, the material dilates near the outlet;
air has to flow in through the narrow pores to fill the new pore volume, and the
pressure drop that drives it holds the grains back. The finer the grains, the slower
the discharge (WP F.5, decision 0130).

## What this case teaches

- When gas matters: 0.2 mm sand is slowed by 17 %, 4 mm grains not at all. The permeability
  grows with the square of the grain size.
- What slows the sand is its loosening on the way to the outlet, so the dilation angle `psi` sets the
  size of the effect. Choose it with care, or fit it to a measured rate.
- Run the case dry and with gas on the same mesh. The ratio is far more certain than either
  rate.
- The gas sucks at the grains: the pressure in the bed falls *below* the ambient pressure while
  it flows.

More: [gas in the pores](../../LESSONS.md#gas-in-the-pores).

## Setup

| | |
| --- | --- |
| Hopper | plane flow, bin 0.20 m wide and 0.20 m high above a hopper with walls 30 deg from vertical down to a 60 mm slot (outlet) |
| Fill | 0.15 m above the transition, gas fraction 0.40 (bulk density 1590 kg/m3) |
| Grains | quartz, 2650 kg/m3, diameter 0.2 mm (`./Allrun <d in mm>` changes it) |
| Material | Mohr-Coulomb phi 30 deg, c 0, psi 1 deg, E 1 MPa, nu 0.3; flow rules for tanks and silos (decision 0185) with mu(I) at the grain diameter |
| Walls | friction 20 deg; the outlet is a wall until 0.15 s, then opens |
| Gas | air at 20 C, atmospheric (gauge 0) at the top and the outlet; walls carry no gas; drag law `ergunWenYu` |
| Mesh | body-fitted blockMesh, 544 cells: 16 columns that fan out from the slot, rows graded 4:1 towards the outlet; one cell (12.5 mm) deep |

The material settles under gravity with the outlet closed (velocity damped at 50 1/s),
then the outlet opens at 0.15 s and the run continues to 0.5 s. `dry/` is the same case
without `constant/gasProperties`.

## The gas input

`constant/gasProperties` switches the gas on; without it celFoam runs exactly as
version 1. The file of this case, commented:

```
model    poreGas;       // pore pressure; gasFlow adds gas momentum (WP F.6, F.7)
rhoP     2650.0;        // grain density [kg/m^3]: solids fraction rho/rhoP
d        0.0002;        // grain diameter [m]: the permeability (Ergun)
T        293.15;        // gas temperature [K]
p0       101325.0;      // reference pressure [Pa]; the field p is gauge
drag     ergunWenYu;    // or ergun, wenYu, diFelice, syamlalOBrien, beetstra
coupled  yes;           // two-way: sigma is the effective stress
```

`0/p` holds the gauge gas pressure and its boundary conditions: `fixedValue` 0 where the
gas meets the atmosphere (`top`, `outlet`; an outlet must be fixedValue), `zeroGradient`
on walls (no gas through them). All keywords are in the manual (case setup, gas).

## Numerics

- The solid as in version 1: explicit Lagrange step plus remap, acoustic Riemann
  solver, CFL time step (`maxCo 0.4`).
- After each solid step the pore gas pressure is solved implicitly over the same step
  (WP F.2, decision 0127): gas mass balance with the flux law q = -lambda grad p, the
  mobility lambda from the drag law at each face, Newton iterations with Anderson
  acceleration to `pTolerance` (1e-4 Pa by default, decision 0141), PCG for each
  correction; the gas mass is conserved to round-off whatever the tolerance.
- Coupling (WP F.3, decision 0128): sigma is the effective stress; the grains feel
  -grad p through the face pressures, and their volume change and motion carry and
  squeeze the gas (gas mass conserved to round-off).
- Free surface and void (WP F.4, decision 0129): cells below alpha 1e-4 are void at the
  atmosphere's pressure; the open outlet holds p = 0.
- Range of validity (decision 0135): the grains stay at their packed density, so the
  model holds while the gas does not lift or expand the bed; the lift check prints the
  share of the grain mass whose weight the gas carries (`Gas lift:` in `log.celFoam`).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # tools/setup_openfoam.sh installs it
./Allwmake                                          # from the repository root, once
cd tutorials/solidFluid/airImpededHopper
./Allrun          # 0.2 mm grains: the case with gas, then dry/; about 2 minutes
./Allrun 1        # 1 mm grains: the gas hardly acts
./Allrun 0.2 2    # on 2 processors
python3 plot.py   # discharge.png, snapshots.png, discharge.txt (numpy, matplotlib)
./Allclean
```

`log.celFoam` prints at each write the discharged mass and, each step, the gas solve
(`Pore gas: n solves ..., mass ... kg, net in ... kg`: the gas mass less what came in
stays constant to round-off). To continue a run, set `startFrom latestTime;` and a later
`endTime`: celFoam writes the gas solver's state with the fields
(`<time>/uniform/poreGas`, WP F.9) and the restarted run matches the continuous one bit
for bit.

## Expected results

![Discharge](discharge.png)

The outlet opens at 0.15 s. Dry, the hopper settles into a steady rate of
85.8 kg/(m s). Beverloo's rate for a slot in a flat floor is 75.1, the hour-glass theory for a mass-flow hopper
gives 105, an upper limit (`tools/silo_reference.py --hopper 30`). With the gas, the 0.2 mm sand flows at
71.4 kg/(m s), 17 % slower (run of 2026-12-31 with 2.4.0; slightly disturbed copies repeat both rates
within 0.2 %). The formula that Verghese and
Nedderman (1995) fitted to their experiments with sands, rate / dry rate =
sqrt(1 - 1.48e-8 m2 / d2), says 21 % slower. `plot.py` prints both.

Version 2.2.3 and older gave 27 % slower: the top of the bed drew its air
through the grains while it sank, and that suction held the whole bed back (decision 0176).

![Grain speed and gas pressure](snapshots.png)

Before the outlet opens (0.15 s) the gas is a little above atmospheric: the settling
compacted the bed. Once the material flows it loosens on its way down the hopper, and the
pressure there falls below atmospheric (blue, down to about -240 Pa in the lower half of the
bed, nothing at the surface). Air is drawn in from the outlet and from the top, and the
pressure gradient over the outlet region holds the grains back.

### Against the published rates of fine sand

| Grain size | Dry, kg/(m s) | With gas, kg/(m s) | Ratio | Verghese and Nedderman (1995) |
| --- | --- | --- | --- | --- |
| 4 mm (means of 5 runs with 2.3.0) | 80.7 | 80.6 | 1.00 | 1.00 |
| 1 mm | 84.9 | 84.5 | 1.00 | 0.99 |
| 0.5 mm | 85.7 | 83.3 | 0.97 | 0.97 |
| 0.2 mm | 85.8 | 71.4 | 0.83 | 0.79 |
| 0.15 mm | 85.7 | 62.3 | 0.73 | 0.59 |
| 0.1 mm | 85.4 | 44.1 | 0.52 | 0 |

Air does not slow 4 mm grains at all: five pairs of runs, four of them with gravity changed by 0.02 or 0.04 %, give
ratios of 0.990 to 1.005 (one pair with 2.4.0: 81.3 and 80.3, 0.989). One run alone is good to 1 %. Repeat a run with a slightly different gravity before you read
anything into a per cent or two. Coarse grains flow 5 % slower, with and without air, because the friction of the flow
rule grows with the grain size.

Above about 0.2 mm the two agree within 5 %. Below, the formula falls to zero at 0.12 mm and the
run does not: the formula takes a fixed suction, while in the run (and in Darcy's law) the suction
shrinks together with the flow that causes it. With that feedback in it, the same constant gives
ratio^2 + ratio x 1.48e-8 m2 / d2 = 1, that is 0.83, 0.72 and 0.50 for the last three rows, within 0.02 of the runs. This is
our reading, not a published result; treat rates below 0.2 mm as estimates. At 0.1 mm the lift
check also warns, from about 0.3 s: just above the outlet the gas carries the weight of about 2 %
of the grains, which would loosen there in reality, and the model keeps them at their packed density.

### What the result depends on

0.2 mm sand, one change at a time (runs with 2.3.0; 2.4.0 gives the first row within 1 %):

| Change | Dry | With gas | Ratio |
| --- | --- | --- | --- |
| this case | 85.9 | 71.8 | 0.84 |
| cells half the size | 91.8 | 76.7 | 0.84 |
| written by the setup tool (`celSetup.yaml`: STL walls, finer outlet) | 95.4 | 81.5 | 0.85 |
| `E` 5 MPa instead of 1 | 81.9 | 68.5 | 0.84 |
| `psi` 0 deg | 90.2 | 88.1 | 0.98 |
| `psi` 5 deg | 69.5 | 44.2 | 0.64 |

- The **ratio** hardly depends on the mesh, the kind of wall or the stiffness (0.84 to 0.85). The **rates** do, by 11 %:
  so always run the case dry as well, and compare the two.
- The ratio depends on `psi`: it says how much the sand loosens as it shears, and that is the pore
  volume the air has to fill. With 1 deg the case agrees with the formula; other powders need their own value.

Gas on costs about 1.3 times a dry step here (47 s against 35 s on one core) at the
default `pTolerance` of 1e-4 Pa (decision 0141; 1.4 times on the 8,704-cell version of
this hopper, `tests/manual/test_gas_scaling.sh`).
