# 0151: Installing and running on a module-toolchain cluster (first real offline install)

Date: 2026-12-12. Thread "Repackage solver for the cluster" (WP L.9).

## Context

Sia installed the 2.2.1 offline bundle (made with `--python 3.11 --image`) on their
offline Rocky 9.8 cluster (glibc 2.34, Lmod, EasyBuild toolchains such as
`gompi/2026.1` = GCC 15.2.0 + Open MPI 5.0.10 with PMIx 6, UCX, InfiniBand; SLURM 23.11
with `MpiDefault = none`; Apptainer 1.5.4). The cluster's assistant wrote a profile of
what happened. The native route worked only after hand fixes:

1. The bundle had cp311 wheels only, but the user loads `python/3.12`; the site Python
   modules have neither numpy nor pip.
2. `pip install --target` leaves out gmsh's `data/lib/libgmsh.so.4.15`; `gmsh.py` looks
   for it in `<target>/lib`.
3. The system `/usr/bin/mpicc` belongs to a broken Open MPI (no libpmix); a build with it
   fails late, inside OpenFOAM.
4. The cluster tests start "clean" shells with `/usr/bin` only, where this cluster has no
   usable MPI or numpy.
5. `sbatch` exports the submitting shell (including from Ubuntu workbench nodes);
   `module purge` drops the el9 module tree, `module reset` is right.
6. SLURM needs `srun --mpi=pmix`. The Apptainer route refused more than one node.

Then 120 of 123 tests pass. `test_inlet` (check 6), `test_deformable_push` and the `drop`
case of `test_mpi_bodies` fail natively and pass in the image; the cluster assistant
showed that the same GCC 15 binaries pass inside the image, so the cause is glibc's libm
(last-bit differences in transcendental functions) on cases sitting on a round-off edge,
not the compiler or the package.

## Decision

1. The offline bundle fetches wheels for Python 3.9 to 3.14 by default (a missing
   default version is skipped with a note; a version named with `--python` must work) and
   pip's own wheel. `--image` builds the image locally with docker or podman when the
   version is not published yet; `--build-image` always does.
2. `install.sh` runs pip from the bundled wheel when the Python has no pip (so matplotlib
   and its dependencies install too), copies gmsh's library to `<prefix>/python/lib`,
   and says when gmsh is installed but cannot load on this node (libGLU).
3. `--build-openfoam` builds and links a tiny MPI program with the `mpicc` on the PATH
   before unpacking OpenFOAM, and stops with the linker error and a toolchain hint if
   that fails.
4. `celfoam slurm` writes `#!/bin/bash -l` scripts that run `module reset` before
   sourcing `etc/celfoam.sh` (`--no-reset` skips it). `--srun` now means
   `srun --mpi=pmix` (`--srun-mpi TYPE`, `none` for the plain srun of 2.2.1).
5. Apptainer route across nodes: `celfoam slurm -N 2 --srun` writes
   `srun --mpi=pmix <wrapper> celFoam -parallel`. The image's Ubuntu Open MPI 4.1.6 is
   built with external PMIx 5, UCX, verbs and SLURM support, and has the mlx5 provider;
   the Dockerfile names those libraries so they stay. The wrapper passes `SLURM_*`,
   `PMIX_*` and `PMI_*` into the image only in tasks started by srun (`PMIX_RANK` or
   `PMI_RANK` set), so single-node `mpirun` inside the image is unchanged. No host MPI is
   bound in (the host libfabric clashed with the image's).
6. The cluster tests honour `CEL_CLEAN_PATH`, `CEL_CLEAN_LD_LIBRARY_PATH` and
   `CEL_CLEAN_PYTHONPATH` for their clean shells (defaults unchanged).
7. The three libm-sensitive tests are documented as known on glibc older than 2.39
   (`docs/CLUSTER_AGENT_INSTALL.md`, section 8). They are not loosened. Removing the
   dependence (correctly rounded math functions, or freezing sub-threshold slivers such
   as the alpha 7e-9 cell in `test_inlet`) is solver work, left for a separate package.
8. Version 2.2.2.

## Consequences

- An offline bundle is about 300 MB larger (six Python versions) but works with any
  Python module the user loads.
- Plain `srun` users of 2.2.1 who relied on a cluster `MpiDefault` get `--mpi=pmix`; use
  `--srun-mpi none` for the old line.
- Multi-node Apptainer runs are untested on real hardware until Sia's cluster runs the
  2-node check in the guide (section 8); the single-node path is unchanged.
- Native results on Rocky 9 still differ from the Ubuntu reference in the last bits;
  the Apptainer route is the bit-identical choice.
