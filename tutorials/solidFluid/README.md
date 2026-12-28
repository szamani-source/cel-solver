# Solid and fluid tutorials

Version 2 of celFoam solves the gas in the pores of the material and in the void with
the granular solid (decisions 0125-0135). `constant/gasProperties` switches it on;
without that file a case runs exactly as version 1. The gas model holds for packed
beds that the gas does not lift or expand (decision 0135); the lift check in
`log.celFoam` warns when a run leaves that range. Read
[Gas in the pores in LESSONS.md](../LESSONS.md#gas-in-the-pores) before you add gas to your own case: whether
it matters, which files to write, and what to check.

| Tutorial | What it shows | Run time (one core) |
| --- | --- | --- |
| [`ergunPackedBed`](ergunPackedBed/README.md) | Air blown through a rigid packed bed of sand: pressure drop against Ergun (1952), four speeds (gas pack test 1) | about 3 seconds |
| [`consolidatingColumn`](consolidatingColumn/README.md) | A loaded fine-powder column: the pore pressure decays through the drained top as Terzaghi (1943) says; two-way coupling, effective stress (gas pack test 3) | about 16 seconds |
| [`fluidisationOnset`](fluidisationOnset/README.md) | Air lifting a sand bed: pressure drop up to the bed's weight, U_mf against Wen and Yu (1966); `gasFlow` with gas in the void (gas pack test 2) | about 40 seconds |
| [`airImpededHopper`](airImpededHopper/README.md) | Fine sand discharging from a slot hopper, slowed by the air it must draw in (WP F.5); with gas and dry | about 2 minutes |
| [`cylindricalSilo`](cylindricalSilo/README.md) | The small cylindrical silo of `solid/cylindricalSilo` with air in the pores of 4 mm wheat: almost no air effect, 0.996 of the dry rate against 0.993 from Crewdson et al. (1977) (WP CS.1) | about 35 minutes on 4 cores |
| [`fluidisedDamBreak`](fluidisedDamBreak/README.md) | A fluidised column of glass beads collapsing along a channel against Roche et al. (2008) (WP F.8); fluidised and dry | about 20 minutes (10 mm) |

From the setup GUI: every tutorial folder here has `celSetup.yaml`,
the same case as a setup-tool input: open it in `celfoam setup --gui`, or write the case
with `celfoam setup celSetup.yaml case`. `tests/test_celsetup_tutorials.sh` checks that
it writes the tutorial's dictionaries (decision 0147, UI.8).

The first three are the gas validation pack's cases (`tests/validation/gas`) set up as
templates, simplest first. Each folder has `Allrun`, `Allclean`, a `README.md` with the
sections Setup, Numerics, How to run and Expected results, and `plot.py` for its figures
(and `results.txt` with the numbers the README quotes).
`tests/test_gas_tutorials.sh` checks the layout and runs a short stretch of each.
