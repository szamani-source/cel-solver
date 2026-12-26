# 0154: Cluster packaging for 2.2.3: ssh launch, gmsh libraries, glibc 2.34 CI

## Context

The cluster report for 2.2.2 (Sia's brief, 2026-12-13: Rocky 9.8, glibc 2.34, Lmod and
EasyBuild `gompi`, SLURM, Apptainer 1.5.4) listed what still failed besides the libm
issue (decisions 0152, 0153):

- four test bugs in the cluster tests (a `-S` Python still reading `PYTHONPATH`, an
  `-I` Python ignoring it, Lmod's `BASH_ENV` replacing a stand-in `module`,
  `CELFOAM_HOST_CMD` leaking into the native checks inside the image);
- `install.sh` copied the prefix's own `python/` over a test's stand-in when installing
  from an installed prefix;
- `srun --mpi=pmix` does not work there (broken plugin, admin-only fix) and the image's
  Open MPI has no PMI-2, so the Apptainer route had no multi-node launch. The image's
  `mpirun` over ssh worked: 2 x 2 ranks gave results identical file for file to 4 ranks
  on one node;
- gmsh did not load on compute nodes: only `libGLU.so.1` was missing.

## Decision

1. The brief's test patch, as written.
2. The copy into the prefix excludes `python/`, `OpenFOAM-v2512/`, its tarball, `bin/`,
   `etc/`, `log.build` and `celfoam-*.sif` at the top of the tree.
3. `tools/celfoam-mpirun-ssh`, installed next to the Apptainer wrapper with the image
   path filled in, builds a hostfile from `SLURM_JOB_NODELIST` and
   `SLURM_TASKS_PER_NODE`, checks passwordless ssh to the other nodes, and runs the
   image's `mpirun` with `plm rsh`, `orte_launch_agent "apptainer exec --cleanenv SIF
   orted"`, `pml ucx` (a missing InfiniBand path fails instead of falling back to TCP),
   every `CEL_*` variable and `CELFOAM_MPIRUN_ARGS`. `celfoam slurm --launch
   mpirun|srun|ssh`; for the Apptainer route with `-N` above 1 the default is ssh,
   because it does not depend on the site's PMIx plugin. `--srun` stays.
   The launcher's ssh accepts any compute-node host key (`StrictHostKeyChecking=no`,
   `UserKnownHostsFile=/dev/null`); documented in the guide.
4. gmsh: `libGLU.so.1` (Mesa GLU 9.0.3, SGI Free Software License B) and
   `libOpenGL.so.0` (libglvnd 1.7.1, which libGLU needs and which was missing on the
   test container too) from conda-forge's builds for glibc 2.17 and newer, sha256
   pinned (`tools/fetch_gl_libs.sh`), go into `<prefix>/python/lib`, where libgmsh's
   RUNPATH (`$ORIGIN/../lib`) finds them; nothing is patched. The offline bundle carries
   them in `thirdparty/gl`; an online install fetches them. On a machine with neither
   library, `import gmsh` and a 3D mesh then worked.
5. CI job `build-and-test-glibc234-libm`: the whole suite with every libm double
   function taken from AlmaLinux 9.8's glibc 2.34-283.el9_8 (the cluster's) through
   `tests/libm/shim.c`; `tests/libm/check_shim.sh` first proves the shim is active
   (about 12 % of random `hypot` inputs differ without it, none with it).
6. The glibc 2.34 job found one more round-off flip: `test_angled_free_surface`
   judged the run-out front by the centre of the last half-full cell, which jumped a
   cell (0.2825 or 0.2906 m) under 1e-12 nudges of maxCo on glibc 2.39 too (2 of 7
   runs failed the 3-cell limit). The front is now interpolated where alpha falls
   through 0.5 (lean left 0.2896 to 0.2908 m on both glibc versions; Cartesian
   0.2551 m). That shows the real lean-left gap is 3.5 cells (2.2.2: 0.2894 m). Sia
   chose (2026-12-14): steady front, limit 4 cells, gap listed as a known issue.
   The job runs in two halves (`CELFOAM_TEST_SHARD`), as the whole suite under the shim
   took longer than the 6 h job limit of the CI machines.
   Update 2026-12-25: the main job reached the limit too (137 tests, 5.9 h on a slow machine), so
   both jobs run in three parts.
7. Version 2.2.3.

## Consequences

- The ssh launch was run on the cluster with 2 nodes and short runs only (brief,
  jobs 1922200 and 1922201); more nodes and long runs are the cluster acceptance step.
- The CI job checks libm, not the rest of the cluster's toolchain (GCC 15, Open MPI
  5): the cluster acceptance run stays the final check.
- gmsh still needs the node's X11 libraries; the installer's message names whatever
  is missing.
