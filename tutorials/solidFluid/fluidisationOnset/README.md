# fluidisationOnset: air lifting a sand bed

Air is blown up into a bed of sand at a slowly rising speed. The pressure drop over the
bed rises with the speed as Ergun's law says until it carries the bed's weight; there
the bed starts to lift (minimum fluidisation, U_mf) and the pressure drop stays at the
weight. The U_mf of the run is compared with Wen and Yu's (1966) correlation. This is
gas validation pack test 2 (WP F.7, decision 0132) and the template for gas in the pores
and in the void above a bed (`model gasFlow`).

The gas model holds for packed beds that the gas does not expand (decision 0135); as
the onset nears, the bed starts to lift and `log.celFoam` warns about it (lift check;
here from 0.168 s, when the gas carries more than 1 % of the grain mass, first the loose
surface layer). The run stops at 1.4 U_mf, at the start of the lift.

## What this case teaches

- It marks the edge of what the gas model can do. Up to the point where the gas carries the bed,
  the pressure follows Ergun. Beyond it the results have no meaning (0135).
- `liftCheck` warns in the log when a run gets there. Look for `Gas lift` in every gas case.
- The minimum fluidisation speed comes from a fit below the onset, not from watching the bed
  rise.

More: [gas in the pores](../../LESSONS.md#gas-in-the-pores).

## Setup

| | |
| --- | --- |
| Column | 20 mm wide, 100 mm tall, 8 x 40 cells of 2.5 mm (2D) |
| Bed | quartz sand, grains 0.2 mm, 2650 kg/m3, packed at gas fraction 0.38 (bulk density 1643 kg/m3), 50 mm deep (lowest 20 rows), void above; set by `initFields.py` with the at-rest stress (vertical rho g depth, horizontal K0 = nu/(1 - nu) of it) |
| Material | Mohr-Coulomb phi 30 deg, c 0, psi 0, E 10 MPa, nu 0.3; `freeSurface yes`; gravity 9.81 m/s2 |
| Walls | smooth (`friction 0`) sides and floor |
| Gas | air at 20 C, `model gasFlow` (Darcy in the bed, Navier-Stokes in the void), drag `ergunWenYu`, `coupled yes`; in through the floor at a speed ramped from 0 to 48.2 mm/s (1.4 times Wen and Yu's U_mf) over 0.28 s, out at the open top |
| Run | 0.28 s, written every 5 ms |

`constant/gasProperties`:

```
model   gasFlow;        // gas in the pores (Darcy) and in the void above (Navier-Stokes)
rhoP    2650.0;         // grain density [kg/m^3]: gas fraction 1 - 1643/2650 = 0.38
d       0.0002;         // grain diameter [m]
T       293.15;         // gas temperature [K]
p0      101325.0;       // ambient pressure [Pa]; p is the gauge pressure
drag    ergunWenYu;     // drag law (also: ergun, wenYu, diFelice, syamlalOBrien, beetstra)
coupled yes;            // the drag pushes the grains
inflow
{
    bottom table ((0 0) (0.28 0.048249359136650245));   // Function1 of time [m/s]
}
```

`inflow` takes any OpenFOAM Function1 of time (constant, table, ...). Change the bed
depth or the mesh in `initFields.py` and `system/blockMeshDict` together.

## Numerics

- Gas: one pressure for the pores and the void, solved implicitly each step; in the
  void the gas momentum (PISO, decision 0131), in the bed Darcy-Forchheimer with the pore
  gas momentum (decision 0132). The drag pushes the grains.
- Solid: explicit, step from the CFL limit (`maxCo 0.4`), 1.1e-5 s, 25,368 steps; no
  damping (`damping 0`).
- U_mf from the run (`plot.py`): a fit p = a U + b U^2 to the floor pressure below
  0.85 of the weight, solved for p = weight (as the pack test).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
cd tutorials/solidFluid/fluidisationOnset
./Allrun                      # about 40 seconds on one core
./Allrun 2                    # on 2 processors (vertical cut)
python3 plot.py               # pressure.png, bed.png, results.txt
./Allclean
```

`tests/test_gas_tutorials.sh` runs it to 0.1 s and checks the floor pressure against
Ergun; the gas validation pack (`tests/validation/gas/fluidOnset`) runs it on 1, 2 and 4
processors.

## Expected results

![Pressure drop against the air speed](pressure.png)

The floor pressure follows Ergun's line for the packed bed (dotted) up to the bed's
weight per area, 805.9 Pa, and stays there as the speed rises further: the bed is
carried. U_mf from the run is 33.7 mm/s: +0.5 % of the drag law's own 33.6 mm/s at this
packing and -2.2 % of Wen and Yu's 34.5 mm/s (their constants stand for packings near
0.38, and U_mf moves about 9 % per 0.01 of gas fraction).

The points lie 6 to 9 Pa below Ergun's line, the same at every speed. That is the ramp, not
an error: the pressure trails a flow that grows steadily by H^2/(3c), with c = k p0/(mu e) =
0.56 m^2/s the pressure diffusivity. For H = 50 mm that is 1.5 ms, 6 Pa here. The rest is
the bed itself rising slowly with the air.

![The bed at the start, at Wen and Yu's U_mf and at the end](bed.png)

At the end of the ramp the bed's centre of mass has risen 0.5 mm: the lowest row has
loosened and a thin layer at the surface has lifted.

Past this point a real bed would bubble or expand; that is outside the model's range
(decision 0135).

Up to version 2.2.3 a trace of grains in the first void row resisted the air like a full
row, up to 5 % of the floor pressure here. Now a cell resists only over the part that its
material fills (decision 0176).
