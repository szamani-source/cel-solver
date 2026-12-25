# cylindricalSilo: hot wheat and hot air

The small flat-bottomed silo of `solidFluid/cylindricalSilo` (0.2 m across, wheat to
0.5 m, 60 mm outlet, air in the pores) at 70 C, a hot-air grain-drying temperature,
with the gas density, viscosity and conductivity following the temperature (WP T.7).
The wall loses heat to the room. Compared with the cold runs, with Crewdson et al.
(1977), with the convective wall law and with the energy balance (WP CS.1, decision
0146).

## What this case teaches

- Mode: material, gas and temperature. The same silo stands in `solid` (dry) and `solidFluid`
  (with cold air), so the three runs show what each file adds.
- The full set: grains, air and heat in one run. Build such a case in steps, and check dry, then
  with air, then hot.
- STL walls are insulated. The heat loss through the silo wall is set on a side of the mesh,
  with the resistance of the steel wall in `h`.
- Hot air is more viscous, but for 4 mm grains the rate changes by less than the scatter of this
  mesh.

More: [temperature](../../LESSONS.md#temperature), [gas in the
pores](../../LESSONS.md#gas-in-the-pores).

## Setup

| | |
| --- | --- |
| Silo, fill, mesh, material, walls, gas | as `solidFluid/cylindricalSilo` (wheat of `coutoHopper`, mu(I), 4 mm kernels) |
| Temperature | wheat and its air at 70 C (343.15 K) from `setFields`; `model equilibrium` (kernels and pore gas share T), `variableGas yes` (`constant/thermalProperties`) |
| Heat | wheat c 1620 J/(kg K) (hard red spring wheat at 11.7 % moisture, Viravanichai 1971, Table 5.3); bulk conductivity 0.16 W/(m K) (Tavman and Tavman 1998: 0.159 to 0.201) |
| Walls | silo wall convective, h 10 W/(m2 K) to 20 C outside; floor adiabatic |

![Mesh](mesh.png)

The differences from `solidFluid/cylindricalSilo` are `constant/thermalProperties`,
`0.orig/T` and the temperature in `system/setFieldsDict`.

## Numerics

- Solid and gas as in `solidFluid/cylindricalSilo`.
- Temperature (WP T.1 to T.7, decision 0136): carried by the remap mass weighted; gas
  heat carried upwind with the gas mass flux before conduction; conduction explicit,
  sub-cycled; the convective wall puts the film 1/h and the half wall cell in series;
  the gas pressure of each cell follows its temperature at constant gas mass.
- `log.celFoam` reports at each write `Thermal energy`, `Heat in` (through walls),
  `Heat carried in` (through outlets) and `Energy balance`. A continued run keeps these
  from the first start (`<time>/uniform/heatTransfer`, decision 0146).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
cd tutorials/solidFluidThermal/cylindricalSilo
./Allrun          # coarse mesh on 4 processors, about 35 minutes
python3 plot.py   # wallStress.png, discharge.png, snapshots.png, silo.txt
./Allclean
```

`plot.py` compares with the dry and the cold runs when their `silo.txt` exist.

## Expected results

Coarse mesh, run of 2026-12-25 with celFoam 2.3.0.

![Discharge](discharge.png)

Air at 70 C is 13 % more viscous than at 20 C (Sutherland), but with 4 mm kernels the
air gradient at the outlet is still only 1.4 % of the bulk weight (-115 Pa/m): Crewdson's
law gives 0.993 of the dry rate. The hot run discharges at 0.845 kg/s, 0.96 of the dry
0.880 kg/s; the cold run (`solidFluid/cylindricalSilo`) at 0.98 of it. Differences of a few
per cent are within the scatter of this coarse outlet (six cells across its radius).

![Grain speed and gas pressure](snapshots.png)

Heat:

- The wall loses heat at the rate of the convective wall law U dT A with
  U = 1/(1/h + delta/k) = 0.91 h: 0.998 of it over the run (the wall cells stay within
  about 1 K of 70 C in 1.4 s).
- The wheat leaves the outlet at 69.93 C on average (charged at 70 C).
- The energy balance (energy - start - heat in - carried in) closes to 9e-6 of the
  thermal energy: not round-off, a known issue with pore gas and the void (decision
  0146, not traced).

![Wall normal stress](wallStress.png)

Wall stress at rest as in the dry silo (Janssen K 0.43 within 2.5 % up to 0.30 m). Mass is
conserved to 2e-14 kg.
