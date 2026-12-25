# celFoam tutorials

The tutorials are grouped in three categories, one folder each (decision 0140):

| Folder | Category | What is solved |
| --- | --- | --- |
| [`solid/`](solid/README.md) | Solid only | The granular or solid material and void; walls, outlets, inlets, bodies |
| [`solidFluid/`](solidFluid/README.md) | Solid and fluid | The above plus the gas in the pores and the void (version 2, decisions 0125-0135) |
| [`solidFluidThermal/`](solidFluidThermal/README.md) | Solid, fluid and temperature | The above plus the energy equation (decision 0136) |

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
