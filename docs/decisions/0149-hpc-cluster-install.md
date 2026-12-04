# 0149: Installing on HPC clusters (modules, no root, SLURM)

Date: 2026-12-04. Thread "Make installer work on Rocky Linux clusters" (WP L.6).

## Context

Sia (2026-12-04) needs celFoam on a Rocky Linux cluster where OpenFOAM, the compilers
and MPI come from environment modules in non-standard paths, without root, and asked
whether OpenFOAM v2512 can ship with the package. `install.sh` (decision 0118) found
OpenFOAM v2512 only in the loaded environment or the usual paths, accepted no other
release, re-sourced OpenFOAM's `etc/bashrc` at every start (which can undo a module's
MPI settings), and its Apptainer note needed Docker on another machine.

Checked on 2026-12-04 by building celFoam against the OpenCFD images: v2412 and v2406
build cleanly, and v2412 passed smokeBox, constitutive_cpp, eulerian_cycle, discharge,
stl_walls, angled_cells, wedge, restart and angled_mpi_restart. v2312 does not build
(`GeometricField::New(name, registerOption, field)` is newer than v2312).

## Decision

1. Supported OpenFOAM: openfoam.com v2512 (tested in CI), v2412 and v2406 (build; the
   checks above). Older releases and openfoam.org are refused with a clear message;
   `--any-version` tries an untested openfoam.com release anyway.
2. OpenFOAM is taken from the loaded environment first: `WM_PROJECT_DIR`, or the
   `FOAM_BASH` that EasyBuild-style modules set before the bashrc is sourced. When it is
   fully loaded, the build uses it as it is.
3. The modules loaded at install time (`LOADEDMODULES`, set by Lmod and Environment
   Modules) are recorded in `etc/celfoam.sh` with `MODULEPATH` and `MODULESHOME`.
   `etc/celfoam.sh` initialises the module command if the shell lacks it (batch jobs),
   loads those modules, and sources OpenFOAM's bashrc only if they did not load it.
   `--modules "A B"` or `--modules none` override.
4. Bundled OpenFOAM: `--build-openfoam` builds OpenFOAM v2512 from the SourceForge
   tarball (sha256 pinned in install.sh) into `<prefix>/OpenFOAM-v2512` with the loaded
   compiler and MPI (`--mpi` sets WM_MPLIB). No ThirdParty: celFoam's cases use the
   `simple` decomposition, so Scotch, METIS, CGAL, FFTW are not needed. A release asset
   `celfoam-<v>-with-openfoam.tar.gz` holds the tarball in `thirdparty/` for clusters
   without internet. Chosen over shipping prebuilt OpenFOAM binaries, which would not
   match the cluster's MPI and would lose multi-node performance.
5. Apptainer: each release pushes the Docker image to `ghcr.io/szamani-source/celfoam`;
   `install.sh --apptainer` pulls it (or `--sif FILE`) and installs a `celfoam` wrapper
   (`exec --cleanenv`, CEL_* variables passed in). MPI stays inside the image, so it is
   for one node per run; the job-script generator refuses `-N` > 1 there.
6. `celfoam slurm` writes `job.slurm`: either a given command (a tutorial's Allrun, with
   CEL_NPROCS set) or decomposePar, `<solver> -parallel` with mpirun or `--srun`, and
   reconstructPar, fixing numberOfSubdomains and the simple split.
7. Version 2.2.0: the release publishes the image and the bundle.

## Consequences

- CI (`install.yml`): a Rocky Linux 9 job builds OpenFOAM with `--build-openfoam` as a
  normal user with Rocky's Open MPI module under Lmod, runs a generated job script on two
  ranks from a clean environment, then installs again from a site module in /apps that
  only sets FOAM_BASH. It takes 1 to 2 hours. The container job also builds an
  Apptainer image and runs the `--sif` route.
- `tests/test_cluster_install.sh` checks the module recording, a clean-shell start, the
  job script on two ranks and the version refusals with a stand-in module command.
- The GHCR package must be public for anonymous `apptainer pull`; if GitHub creates it
  private, its visibility is changed once in the package settings.
- v2412 and v2406 are not run through the full test suite in CI; v2512 stays the
  reference.
