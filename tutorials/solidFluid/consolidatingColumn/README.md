# consolidatingColumn: a loaded powder column breathing out its air

A column of fine powder is loaded on its top at t = 0. At first the air in the pores
carries part of the load (it cannot leave at once); then it flows out through the
drained top, the pore pressure decays and the grains take the load. The pore pressure
follows Terzaghi's (1943) one-dimensional consolidation, with the gas's own
compressibility in the storage term. This is gas validation pack test 3 (WP F.3,
decision 0128) and the template for two-way coupling of the gas and the grains
(effective stress): powder compaction, the air in a bin as it is filled or loaded.

## What this case teaches

- The two-way coupling: a load first raises the gas pressure, then the gas leaves and the grains
  take over.
- `sigma` is the effective stress between the grains. The total stress is `sigma` minus `p`.
- Terzaghi's theory has no elastic waves. `damping` removes them, and the first moments after
  the load are not comparable.

More: [gas in the pores](../../LESSONS.md#gas-in-the-pores).

## Setup

| | |
| --- | --- |
| Column | 1.0 m tall, 80 cells of 12.5 mm, one cell wide (1D) |
| Powder | quartz, grains 0.1 mm, 2650 kg/m3, gas fraction 0.40 (bulk density 1590 kg/m3); linear elastic E 1 MPa, nu 0.3 (constrained modulus M = 1.346 MPa); no gravity |
| Walls | sides and base smooth (`friction 0`) and sealed to the gas |
| Load | 2 kPa on the top from t = 0 (`loads` in `constant/materialProperties`); top drained (gauge 0) |
| Gas | air at 20 C, `model poreGas`, drag `ergunWenYu`, `coupled yes` |
| Run | 7.2 s (time factor T = c t / H^2 = 1), written every 0.18 s |

Theory: c = k / (mu (e/p0 + 1/M)) = 0.1393 m2/s with k the Ergun (Kozeny-Carman)
permeability e^3 d^2 / (150 (1 - e)^2); the undrained pore pressure just after the load
is p_i = q (1/M) / (e/p0 + 1/M) = 316.75 Pa, 16 % of the load: the air is about six
times stiffer than the skeleton here.

`constant/materialProperties`:

```
rho  1590.0;            // bulk density (1 - 0.4) x 2650 [kg/m^3]
type linearElastic;
E    1.0e6;             // [Pa]: M = 1.346 MPa
nu   0.3;
walls                   // smooth sealed sides and base
{
    left   { friction 0; }
    right  { friction 0; }
    bottom { friction 0; }
}
loads                   // 2 kPa on the drained top from t = 0
{
    top { pressure 2000.0; startTime 0; }
}
```

`constant/gasProperties` is that of `ergunPackedBed` with `d 0.0001` and `coupled yes`
(no inflow): the stress the solver carries is then the effective stress, and the pore
pressure gradient pushes on the grains.

## Numerics

- Gas: pore-gas mass balance with the grains' volume change as a source, solved
  implicitly for p each step together with the grains' motion (decision 0128).
- Solid: explicit, step from the CFL limit (`maxCo 0.4`), 1.7e-4 s, 41,881 steps.
  `damping 50` (1/s, in `system/controlDict`) settles the elastic waves of the sudden
  load, which the quasi-static theory does not have; by T = 0.05 they are gone.
- Gas mass less the flow out of the top stays at round-off, 1e-15.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
cd tutorials/solidFluid/consolidatingColumn
./Allrun                      # about 16 seconds on one core
./Allrun 2                    # on 2 processors (cut across the column)
python3 plot.py               # profiles.png, degree.png, results.txt
./Allclean
```

`tests/test_gas_tutorials.sh` runs it to T = 0.1 and checks the degree of
consolidation; the gas validation pack (`tests/validation/gas/terzaghiColumn`) runs it
on 1, 2 and 4 processors.

## Expected results

![Pore pressure profiles against Terzaghi](profiles.png)

The pressure leaves from the drained top first; the sealed base keeps it longest. Each
profile lies on Terzaghi's series (dashed) to within 0.008 p_i.

![Degree of consolidation against Terzaghi](degree.png)

| T | U celFoam | U Terzaghi | difference |
| --- | --- | --- | --- |
| 0.05 | 0.2515 | 0.2527 | -0.50 % |
| 0.1 | 0.3550 | 0.3574 | -0.66 % |
| 0.2 | 0.5021 | 0.5049 | -0.56 % |
| 0.5 | 0.7623 | 0.7649 | -0.33 % |
| 1.0 | 0.9304 | 0.9318 | -0.15 % |

The degree of consolidation U = 1 - mean(p)/p_i is within 0.7 % of the theory from
T = 0.05. Before that the damped elastic waves of the load are still in the column.
To try a stiffer or coarser powder change `E` or `d`: c scales with d^2 and, while the
air is the stiffer of the two, hardly with E.
