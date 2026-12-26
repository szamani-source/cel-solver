# celFoam tutorials

celFoam runs in four modes. The tutorials for them are in three folders (decision 0140): the
folder `solidFluidThermal` holds every case with a temperature, with and without gas.

| Mode | Files that switch it on | Tutorials |
| --- | --- | --- |
| Material alone | none | all of [`solid/`](solid/README.md) |
| Material and gas | `constant/gasProperties`, `0/p` | all of [`solidFluid/`](solidFluid/README.md) (decisions 0125-0135) |
| Material and temperature | `constant/thermalProperties`, `0/T` | `hotSiloDischarge`, `movingBedHeatedWall`, `heatedMetalPunch` in [`solidFluidThermal/`](solidFluidThermal/README.md) (decision 0136) |
| Material, gas and temperature | both, `0/p`, `0/T` (and `0/Tg`) | `cylindricalSilo`, `hotAirPackedBed` in [`solidFluidThermal/`](solidFluidThermal/README.md); `heatedAirChannel` there is gas and temperature without material |

The small cylindrical silo comes dry, with gas and hot with gas: three runs that differ only in
these files. How to add gas or temperature to your own case, and what to check, is in
[LESSONS.md](LESSONS.md#the-four-modes-material-gas-temperature).

**New here, or a Claude agent? Read [LESSONS.md](LESSONS.md) first.** It says which case to
start from, what each group of settings does, how to compare with theory, which symptom has
which cause, and what is still wrong.

Every tutorial folder has `Allrun`, `Allclean` and a `README.md` with the same sections: What
this case teaches, Setup, Numerics, How to run and Expected results, and the result figures.
Every entry of every input file has a comment that says what it does
(`tests/test_tutorial_comments.sh` checks this).
`tests/test_solid_tutorials.sh` checks the solid ones, `tests/test_gas_tutorials.sh` the
solid-fluid ones (layout, READMEs, a short run of each) and
`tests/test_thermal_tutorials.sh` the solid-fluid-temperature ones (`hotSiloDischarge`,
run by `tests/test_hot_silo_tutorial.sh`).

Copy the tutorials before running them: `celfoam tutorials ~/celfoam-cases` (installed
copy), or run them in place in a source checkout and `./Allclean` afterwards.
