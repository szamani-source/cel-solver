# CEL solver (celFoam)

An open-source Coupled Eulerian-Lagrangian solver for large-deformation solid mechanics
(soil penetration, impact, bulk material flow), in the spirit of Abaqus/Explicit CEL and
LS-DYNA multi-material ALE.

- Eulerian side: explicit, cell-centred finite volume, built on OpenFOAM v2512 (openfoam.com).
- Lagrangian side: rigid bodies, then explicit hex8 finite elements.
- Coupling: penalty contact between Lagrangian surfaces and Eulerian material.

Version 2.4.0 (the wall stress at the corner of large silos no longer drifts with time, wall rules on plane and 3D meshes; 2.3.0 ended the one-cell strip of wrong stress at STL walls in silo flow, options for slow discharge, silo theory curves, three tutorials against Abaqus CEL; 2.2.3 gives the same results on glibc 2.34 clusters as on Ubuntu, wedge free-surface fixes, multi-node Apptainer over ssh, gmsh on compute nodes; 2.2.2 installs and runs across nodes on module-based clusters: wheels for Python 3.9 to 3.14, MPI check, multi-node Apptainer runs; 2.2.1 installs on clusters without internet from one bundle file; 2.2.0 installs on HPC clusters: OpenFOAM from modules, bundled OpenFOAM v2512,
an Apptainer image and SLURM job scripts; 2.1.0 put the case-setup GUI in tabs; 2.0.0 added gas in the pores and the void, temperature, tutorials in three categories and a
rebuilt manual): release notes in
[docs/release-notes/v2.4.0.md](docs/release-notes/v2.4.0.md),
[docs/release-notes/v2.3.0.md](docs/release-notes/v2.3.0.md),
[docs/release-notes/v2.2.3.md](docs/release-notes/v2.2.3.md),
[docs/release-notes/v2.2.2.md](docs/release-notes/v2.2.2.md),
[docs/release-notes/v2.2.1.md](docs/release-notes/v2.2.1.md),
[docs/release-notes/v2.2.0.md](docs/release-notes/v2.2.0.md),
[docs/release-notes/v2.1.0.md](docs/release-notes/v2.1.0.md),
[docs/release-notes/v2.0.1.md](docs/release-notes/v2.0.1.md) and
[docs/release-notes/v2.0.0.md](docs/release-notes/v2.0.0.md), changes in
[CHANGELOG.md](CHANGELOG.md), work status in [docs/STATUS.md](docs/STATUS.md).

## Install

Any Linux with OpenFOAM v2512 (openfoam.com; v2412 and v2406 work too), any Linux with a
compiler and MPI (`./install.sh --build-openfoam` builds OpenFOAM v2512 for you), or any
Linux with Docker, Podman or Apptainer. HPC clusters with modules and SLURM: see
[INSTALL.md, HPC clusters](INSTALL.md#hpc-clusters-modules-no-root-slurm).
Step by step, with the packages per distribution: **[INSTALL.md](INSTALL.md)**. Short form:

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # OpenFOAM v2512 loaded
./install.sh                                       # build, install, smoke test
celfoam tutorials ~/cases && cd ~/cases/solid/siloDischarge && celfoam ./Allrun
```

or `./install.sh --container` without OpenFOAM on the host.

## Build and test (developers)

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
./Allwmake
tests/run_tests.sh
```

## Documentation

- [docs/manual/index.html](docs/manual/index.html): the user manual (HTML, works offline)

- [docs/work-packages.md](docs/work-packages.md): the plan, split into 28 small packages
- [docs/decisions/](docs/decisions/): why things are the way they are
- [docs/spec/target-problems.md](docs/spec/target-problems.md): what the solver must solve
- [docs/reuse-survey.md](docs/reuse-survey.md): existing open-source codes and what we reuse

## Author

Sia Zamani, version 2.4.0 of 2026-12-31. To cite celFoam use [CITATION.cff](CITATION.cff).

## Licence

GPL-3.0 ([LICENSE](LICENSE)), because the code links against OpenFOAM (GPL-3.0). See decision 0003.
