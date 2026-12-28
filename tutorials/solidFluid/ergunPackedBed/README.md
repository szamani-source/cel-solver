# ergunPackedBed: air blown through a packed bed of sand

Air is blown up through a column of sand that does not move. The gas pressure falls
along the column as Ergun's (1952) law says, with the viscous (Darcy) term and the
inertial (Forchheimer) term, for a compressible gas. This is gas validation pack test 1
(WP F.2, decision 0127) set up as a template for any rigid porous bed with a gas flowing
through it: filters, packed columns, the pressure drop of a bin before it moves.

## What this case teaches

- The smallest gas case: `constant/gasProperties`, the field `p` and one inflow side. Start here
  when you add gas to a case.
- `coupled no` gives a rigid bed, which isolates the drag law. Compare with Ergun before you let
  the bed move.
- `sweep` runs several speeds and prints the difference from the formula: a pattern to copy for
  your own drag law.

More: [gas in the pores](../../LESSONS.md#gas-in-the-pores).

## Setup

| | |
| --- | --- |
| Column | 0.05 m wide, 0.3 m tall, 10 x 60 cells of 5 mm (2D, one cell deep) |
| Bed | quartz sand, grains 0.5 mm, 2650 kg/m3, gas fraction 0.40 (bulk density 1590 kg/m3); elastic, no gravity, so it stays at rest |
| Gas | air at 20 C (`model poreGas`, drag `ergunWenYu`, not coupled to the grains); blown in through the floor at 0.1 m/s superficial (`inflow`), out at the top (gauge 0); sides sealed |
| Run | 0.1 s (about five pressure relaxation times L^2/c = 0.02 s), written every 0.05 s |

`constant/gasProperties`:

```
model   poreGas;        // Darcy-Forchheimer gas in the pores
rhoP    2650.0;         // grain density [kg/m^3]: gas fraction 1 - rho/rhoP = 0.4
d       0.0005;         // grain diameter [m]
T       293.15;         // gas temperature [K]
p0      101325.0;       // ambient pressure [Pa]; p is the gauge pressure
drag    ergunWenYu;     // drag law (also: ergun, wenYu, diFelice, syamlalOBrien, beetstra)
coupled no;             // the gas does not push the grains (rigid bed)
inflow
{
    bottom 0.1;         // superficial air speed in through the floor [m/s]
}
```

`0.orig/p` is the gauge pressure: `fixedValue 0` at the open top, `fixedGradient` at the
floor (the solver sets the gradient that carries the `inflow` speed), `zeroGradient`
(sealed) elsewhere. The gas fraction comes from the bulk density, 1 - rho/rhoP.

## Numerics

- Gas: the mass balance of the gas in the pores with the drag law's
  Darcy-Forchheimer flux, solved implicitly for p each step by Newton iterations
  (decision 0127); gas density from the ideal gas law at p0 + p.
- The grains do not move (no gravity, `coupled no`); the solid's CFL limit (`maxCo 0.4`)
  sets the step, 6.9e-5 s, 1,456 steps.
- `log.celFoam` prints the gas mass balance (mass - inflow); it stays at round-off,
  4e-16 of the gas mass.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
./Allwmake                    # from the repository root, once
cd tutorials/solidFluid/ergunPackedBed
./Allrun                      # about 3 seconds on one core
./Allrun 2                    # on 2 processors (cut across the column)
./Allrun sweep                # also 0.02, 0.05 and 0.2 m/s, in sweep/ (about 10 s)
python3 plot.py               # profile.png, speeds.png (after sweep), results.txt
./Allclean
```

`tests/test_gas_tutorials.sh` runs it and checks the inlet pressure against Ergun; the
gas validation pack (`tests/validation/gas/ergunBed`) runs all four speeds on 1, 2 and 4
processors.

## Expected results

![Pressure up the column against Ergun](profile.png)

The gauge pressure falls from 1936 Pa at the floor to 0 at the top, slightly curved
because the gas expands as its pressure falls. Ergun's law integrated for an ideal gas,
p^2 = p0^2 + 2 R T (a m + b m^2)(L - h) with m = rho_g U, lies on every cell.

![Inlet pressure against the air speed](speeds.png)

| U [m/s] | inlet [Pa] | Ergun [Pa] | difference |
| --- | --- | --- | --- |
| 0.02 | 371.25 | 371.26 | -0.0013 % |
| 0.05 | 943.22 | 943.24 | -0.0018 % |
| 0.1 | 1935.97 | 1936.02 | -0.0030 % |
| 0.2 | 4064.29 | 4064.58 | -0.0071 % |

Above about 0.05 m/s the inertial term matters: at 0.2 m/s it adds 10 % to the Darcy
drop. Processor counts agree to 1e-12 of the drop (pack test 1).
