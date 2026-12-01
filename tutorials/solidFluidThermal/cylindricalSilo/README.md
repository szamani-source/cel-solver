# cylindricalSilo: hot wheat and hot air

The small flat-bottomed silo of `solidFluid/cylindricalSilo` (0.2 m across, wheat to
0.5 m, 60 mm outlet, air in the pores) at 70 C, a hot-air grain-drying temperature,
with the gas density, viscosity and conductivity following the temperature (WP T.7).
The wall loses heat to the room. Compared with the cold runs, with Crewdson et al.
(1977), with the convective wall law and with the energy balance (WP CS.1, decision
0145).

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
  from the first start (`<time>/uniform/heatTransfer`, decision 0145).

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

Coarse mesh, run of 2026-12-01.

![Discharge](discharge.png)

Air at 70 C is 13 % more viscous than at 20 C (Sutherland), but with 4 mm kernels the
air gradient at the outlet is still under 1 % of the bulk weight (-73 Pa/m): Crewdson's
law gives 0.996 of the dry rate, and the hot run discharges at 0.871 kg/s, 1.005 of the
dry 0.867 kg/s (see `solidFluid/cylindricalSilo` for the cold run, whose coarse outlet
changed flow state after 0.95 s).

![Grain speed and gas pressure](snapshots.png)

Heat:

- The wall loses heat at the rate of the convective wall law U dT A with
  U = 1/(1/h + delta/k) = 0.91 h: 0.998 of it over the run (the wall cells stay within
  about 1 K of 70 C in 1.4 s).
- The wheat leaves the outlet at 69.95 C on average (charged at 70 C).
- The energy balance (energy - start - heat in - carried in) closes to 1.4e-5 of the
  thermal energy: not round-off, a known issue with pore gas and the void (decision
  0145, not traced).

![Wall normal stress](wallStress.png)

Wall stress at rest as in the dry silo (Janssen K 0.43 within 2 % up to 0.30 m). Mass is
conserved to 4e-14 kg.
