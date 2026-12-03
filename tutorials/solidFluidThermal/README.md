# Solid, fluid and temperature tutorials

The material, the gas in its pores and in the void, and the energy equation (version 2,
decision 0136). Each folder has `Allrun`, `Allclean`, `plot.py` and a `README.md` with
the sections Setup, Numerics, How to run and Expected results (decision 0140). The first
three are the validated cases of the temperature series, set up as templates.

| Tutorial | What it shows | Checked against | Run time (1 core) |
| --- | --- | --- | --- |
| `hotAirPackedBed` | Hot air blown through a cold packed bed: gas and grain temperatures, grain-gas exchange (`twoTemperature`, Gunn) | Schumann (1929): 0.5 % | 15 s |
| `movingBedHeatedWall` | Particles flowing in plug flow past a plate heated by a uniform flux (`equilibrium`, wall `q`) | Adapa et al. (2024): mean h -0.5 % | 45 s |
| `heatedAirChannel` | Laminar air cooled between two plates in the void (`gasFlow`, `twoTemperature`, fixed wall temperature) | Shah and London (1978), Nu 7.5407: -1.1 % | 100 s |
| `cylindricalSilo` | The small cylindrical silo with hot wheat and hot air (70 C, `variableGas`): discharge, wall cooling, energy balance (WP CS.1) | Crewdson et al. (1977) 1 %, wall law 0.998 | 35 min on 4 cores |
| `hotSiloDischarge` | Hot sand under cold sand in the T0 tank: temperature carried by the discharge, cooled side walls | energy balance, outlet temperature | 10 min, 1 min with `./Allrun 0.1` |

From the setup GUI: every tutorial folder here except `heatedAirChannel`
(air alone, no material) has `celSetup.yaml`,
the same case as a setup-tool input: open it in `celfoam setup --gui`, or write the case
with `celfoam setup celSetup.yaml case`. `tests/test_celsetup_tutorials.sh` checks that
it writes the tutorial's dictionaries (decision 0147, UI.8).

`tests/test_thermal_tutorials.sh` checks the layout and the READMEs and runs a short
stretch of each case; `tests/test_hot_silo_tutorial.sh` runs `hotSiloDischarge` to 0.8 s.
