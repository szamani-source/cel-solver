# celFoam cluster install: guide for an assistant (Claude or another agent)

**Who this is for.** You are an AI assistant running on (or with a shell on) an HPC
cluster. A person will ask you to help them install celFoam there. Read this whole file
first, then walk them through it **one step at a time**: run (or ask them to run) one
block, read its output, decide the next step from the tables below. Do not skip the
checks in step 1; the route depends on them. The full reference is
[`INSTALL.md`](../INSTALL.md), sections "HPC clusters" and "Clusters without internet".

**Rules for you, the assistant.**
- Nothing here needs root. Never use `sudo`, never edit system files, never change
  module files. Everything installs into the user's home (`~/celfoam-<version>`).
- Long builds (route 2) go to the scheduler as a batch job, not on the login node.
- Do not invent module names. Use exactly what `module avail` printed on this cluster.
- When a step fails, match the message in the [Troubleshooting](#7-troubleshooting)
  table before trying anything else. Show the person the exact error.
- `<version>` below means the celFoam version being installed (the `VERSION` file in the
  source folder, e.g. `2.2.2`).

## Does the package include the right OpenFOAM?

celFoam is built for **OpenFOAM v2512 from openfoam.com** (v2412 and v2406 also build and
pass the checks; v2312 and older do not; openfoam.org versions 8 to 13 are a different
code line and never work). What each download contains:

| What you have | OpenFOAM inside? |
| --- | --- |
| `git clone` of the repository, or `celfoam-<version>.tar.gz` | **No.** Uses an OpenFOAM module, or downloads v2512's source with `--build-openfoam` (needs internet). |
| `celfoam-<version>-with-openfoam.tar.gz` (release page) | **Yes, v2512 source** (`thirdparty/OpenFOAM-v2512.tgz`, the official 55 MB tarball, sha256 checked). `install.sh --build-openfoam` compiles it on the cluster (1 to 2 hours). Not a prebuilt binary. |
| `celfoam-<version>-offline.tar.gz` (made on a laptop with `tools/make_offline_bundle.sh`) | **Yes, v2512 source**, same as above, plus numpy wheels; with `--image` also the container image below. |
| Apptainer image `ghcr.io/szamani-source/celfoam:<version>` | **Yes, v2512 already built** (OpenCFD's own `opencfd/openfoam-dev:2512` image, pinned by digest) with celFoam built inside. Nothing to compile. |

So: the bundles carry the correct OpenFOAM (v2512), either as source the installer
builds or as a ready image. The plain source does not.

**Which file to take to a cluster without internet:** the offline bundle,
`celfoam-<version>-offline.tar.gz` (section 3B). It has everything in one file: celFoam,
the OpenFOAM v2512 source, numpy for the cluster's Python, and with `--image` the
Apptainer image too. Make it with `--image` when unsure of the route; then any of the
three routes works from the same file.

## 1. Checks (5 minutes, on the login node)

Run these and keep the output; every later choice comes from it.

```bash
uname -m                       # must be x86_64
cat /etc/os-release | head -3  # Rocky, RHEL, Alma, Ubuntu...: all fine
df -h ~ | tail -1              # need about 3 GB free (route 2: about 5 GB during the build)
module avail 2>&1 | grep -i -E "openfoam|gcc|openmpi|intel-?mpi|mpich|python|scipy|apptainer|singularity"
command -v sbatch && sinfo -s  # SLURM present? partitions
curl -sI https://github.com | head -1   # internet from this node? (timeout or error = no)
```

Then load a Python module (if any) and check it:

```bash
module load <python module>    # skip if python3 is already on the PATH
python3 -V                     # note X.Y, e.g. 3.11
python3 -c "import numpy; print(numpy.__version__)" || echo "no numpy"
```

If `module avail` lists an OpenFOAM, check which one it is:

```bash
module load <openfoam module>
echo "$WM_PROJECT $WM_PROJECT_VERSION"   # want: OpenFOAM v2512 (or v2412, v2406)
which blockMesh
module purge
```

A version like `v2512` (with the `v`) is openfoam.com. A plain number like `11` or `12`
is openfoam.org and **does not count**.

## 2. Pick the route

Go down the list; take the first row that fits.

| If the checks show | Route | Install time | Parallel runs |
| --- | --- | --- | --- |
| An openfoam.com OpenFOAM module, v2512, v2412 or v2406 | **1. Cluster's OpenFOAM** | 3 minutes | any number of nodes |
| No such module, but a GCC 9 or newer and an MPI (Open MPI best) | **2. Bundled OpenFOAM v2512, built here** | 1 to 2 hours, once | any number of nodes |
| Neither, but `apptainer` or `singularity` | **3. Apptainer image** | minutes | one node per run |
| None of these | Stop. Ask the admins for a GCC + Open MPI module or Apptainer. | | |

Then the **internet** answer from step 1 decides how the files get there:
- **Internet works**: section 3A.
- **No internet** (common on clusters): section 3B. The person prepares one file on a
  machine that has internet (their laptop) and copies it over.

## 3A. Get the files (cluster has internet)

```bash
cd ~
git clone https://github.com/szamani-source/cel-solver.git
cd cel-solver
```

(No git: download `celfoam-<version>.tar.gz` from
https://github.com/szamani-source/cel-solver/releases and `tar -xzf` it.)
Continue at section 4.

## 3B. Get the files (cluster has no internet)

**On the laptop** (needs internet, Python 3 with pip; route 3 also needs apptainer,
docker or podman there):

```bash
git clone https://github.com/szamani-source/cel-solver.git   # or: cd cel-solver && git pull
cd cel-solver
tools/make_offline_bundle.sh            # routes 1 and 2
tools/make_offline_bundle.sh --image    # all three routes (adds the image, ~1 GB)
```

Keep the default Python list (wheels for Python 3.9 to 3.14, about 50 MB each, plus pip
itself): the person may load a different Python module on the cluster later, and a
narrow `--python` list is the most common reason an offline install stops. If the
version being bundled has no published image yet, `--image` builds it on the laptop with
docker or podman (10 to 20 minutes).

It writes `celfoam-<version>-offline.tar.gz` and `celfoam-<version>-offline.tar.gz.sha256`.
Copy **both** to the cluster (`scp`, `rsync`, or the cluster's transfer node).

**On the cluster:**

```bash
cd ~
sha256sum -c celfoam-<version>-offline.tar.gz.sha256   # must print OK
tar -xzf celfoam-<version>-offline.tar.gz
cd celfoam-<version>
```

`install.sh` finds the OpenFOAM source, wheels and image in `thirdparty/` by itself and
never goes online. Continue at section 4.

## 4. Install (in the source folder from section 3)

Start each route from a clean shell: `module reset` first (Lmod; on Environment
Modules without `reset`, `module purge`). On clusters whose module tree is itself a
module (EasyBuild sites such as `module load el9`), `module purge` drops that tree;
use `module reset`.

**Route 1. Cluster's OpenFOAM**

```bash
module reset
module load <openfoam module> <python module>
source "$FOAM_BASH" 2>/dev/null || true      # only some modules need this
./install.sh
```

If it says OpenFOAM is not found although the module is loaded: `./install.sh --openfoam
DIR`, where DIR is the folder holding `etc/bashrc` (`which blockMesh` shows a path inside
it, e.g. `.../OpenFOAM-v2412/platforms/.../bin/blockMesh` means DIR is `.../OpenFOAM-v2412`).

**Route 2. Bundled OpenFOAM v2512** (as a batch job; adjust partition, account, time)

```bash
module reset
sbatch -c 16 -t 03:00:00 -p <partition> -A <account> -o build-%j.log --wrap \
  "module load <gcc module> <openmpi module> <python module> && ./install.sh --build-openfoam --jobs 16"
squeue -u $USER                 # wait until it is gone
tail -30 build-*.log            # must end with the smoke test PASS
```

- Pick the compiler and the MPI **built with it** from the same toolchain. On EasyBuild
  clusters that is e.g. `GCC/15.2.0 OpenMPI/5.0.10-GCC-15.2.0` (or the toolchain module
  `gompi/2026.1`); `OpenMPI/...` only appears after the `GCC/...` module is loaded.
- Never build with the system `/usr/bin/mpicc` unless `module avail` offers nothing else:
  on some clusters it is broken (no libpmix). The installer test-links an MPI program
  first and stops with `does not build a working MPI program` if the MPI is unusable.
- Intel MPI or MPICH instead of Open MPI: add `--mpi SYSTEMMPI` (and `MPI_ROOT` must be set).
- The build needs `flex` and zlib headers; the installer checks and names anything missing.
- If the job hits its time limit, submit the same command again: finished parts are reused.

**Route 3. Apptainer image**

```bash
module reset
module load apptainer           # or singularity (skip if `command -v apptainer` finds it)
./install.sh --apptainer        # internet: pulls the image; offline bundle: uses thirdparty/
```

Without the offline bundle but with an image file copied by hand:
`./install.sh --sif /path/to/celfoam.sif`.

**What every route does:** installs into `~/celfoam-<version>`, puts the `celfoam`
command in `~/.local/bin`, records the loaded modules in
`~/celfoam-<version>/etc/celfoam.sh` (so later shells and jobs need no `module load`), and
runs a smoke test. A successful install ends with `celfoam test: PASS`.

## 5. Verify

In a **new login shell** with no modules loaded:

```bash
~/.local/bin/celfoam version          # prints <version>
~/.local/bin/celfoam test             # celfoam test: PASS, a few seconds
~/.local/bin/celfoam celFoam -help | head -3   # routes 1, 2: OpenFOAM banner says v2512 (or your module's version)
```

If `celfoam` is not found, add `~/.local/bin` to the PATH (`echo 'export
PATH=$HOME/.local/bin:$PATH' >> ~/.bashrc`, then a new shell).

Then one small job through the scheduler (proves MPI and modules work on compute nodes):

```bash
celfoam tutorials ~/cases
cd ~/cases/solid/smokeBox
celfoam slurm -n 2 -t 00:10:00 -p <partition> -A <account> -- ./Allrun
sbatch job.slurm
squeue -u $USER                        # then read the slurm-*.out file
```

The install is done when that job ends without errors.

## 6. Running real cases with SLURM

```bash
cd ~/cases/solid/siloDischarge
celfoam slurm -n 8 -t 02:00:00 -p <partition> -A <account> -- ./Allrun 10 8
sbatch job.slurm
```

- `-- COMMAND` runs that command (a tutorial's `Allrun`). Without it the job runs a case
  already meshed: `decomposePar`, `celFoam -parallel`, `reconstructPar`.
- Other options: `-N` nodes, `--mem`, `--srun` (start ranks with `srun --mpi=pmix`; the
  plugin can be changed with `--srun-mpi`, e.g. `pmi2`, or `none` for the cluster's
  default), `--sbatch "LINE"` for any other `#SBATCH` line. `celfoam slurm -h` lists
  them all.
- Job scripts start as login shells (`#!/bin/bash -l`) and run `module reset` before
  loading the modules recorded at install, so a job does not inherit whatever the
  submitting shell had loaded (sbatch exports it by default). The option that skips the
  reset is in `celfoam slurm -h`.
- Route 3 (Apptainer): one node with the default `mpirun` inside the image; several nodes
  with `-N 2 --srun` (srun starts the image on every rank, the image's Open MPI joins
  them through PMIx and uses InfiniBand through UCX). Check a 2-node run once before
  long jobs (section 8).
- Long runs (coutoHopper, cylindricalSilo) checkpoint; if a job hits its time limit,
  `sbatch job.slurm` again resumes it.
- Case setup GUI: easiest on the laptop, then copy the case folder over. On the cluster:
  `ssh -L 8765:127.0.0.1:8765 <cluster>` from the laptop, then `celfoam setup --gui
  --no-browser` on the cluster, and open http://127.0.0.1:8765 on the laptop.

## 7. Troubleshooting

| Message or symptom | What to do |
| --- | --- |
| `OpenFOAM (openfoam.com ...) not found` | Load the OpenFOAM module; else `--openfoam DIR` (folder with `etc/bashrc`); else route 2 (`--build-openfoam`). |
| `... is OpenFOAM v2312; ... do not build` (or older) | That module is too old. Route 2. |
| `$WM_PROJECT_VERSION` is a plain number (11, 12) | openfoam.org, not usable. Route 2. |
| `--build-openfoam needs: ...` | Load the named compiler or MPI module; `flex` or zlib headers missing: ask the admins. |
| Route 2 build stopped half way | Submit the same job again; it continues. Look at the end of `build-*.log` for the first `Error`. |
| `numpy for Python X.Y ... is not in .../wheels` | The bundle was made for another Python. On the laptop: `tools/make_offline_bundle.sh --python X.Y` (several: `--python "3.9 3.11"`), copy again. |
| `No module named 'numpy'` (internet available) | `module load` a SciPy-bundle module, or `python3 -m pip install --user numpy`. |
| `... does not build a working MPI program` | The MPI on the PATH is broken or does not match the compiler. Load the compiler and the MPI built with it from one toolchain (`module avail gompi foss OpenMPI`). |
| `gmsh: installed, but its library does not load on this node` | gmsh needs libGLU and X11 libraries, often missing on compute nodes. Mesh on a login or visualisation node, or use blockMesh; the solver does not need gmsh. |
| `numpy ... not in .../wheels` although the bundle has wheels | The Python loaded now is not one the bundle was made for. Make the bundle again without `--python` (3.9 to 3.14), or load one of the bundled versions. |
| Exactly `test_inlet`, `test_deformable_push` and `test_mpi_bodies` fail, everything else passes | Known on older glibc (section 8). Not an install fault. |
| `celfoam: no module command` | The job or shell has no `module` function. Add `source /etc/profile.d/modules.sh` (or the cluster's equivalent) to `~/.bashrc`, or set `CELFOAM_MODULES` in `~/celfoam-<version>/etc/celfoam.sh`. |
| Recorded modules wrong or renamed later | Edit `CELFOAM_MODULES` in `~/celfoam-<version>/etc/celfoam.sh`, or install again with `--modules "A B C"`. |
| `sha256sum -c` says FAILED | The copy is damaged. Copy the file again. |
| MPI errors about slots, PMI or PMIx in a job | Try `celfoam slurm ... --srun`, and with it `--sbatch "--mpi=pmix"`; ask the admins which launcher the cluster wants. |
| Apptainer: `FATAL ... permission denied` or no user namespaces | Ask the admins whether Apptainer is allowed on login and compute nodes; else route 1 or 2. |
| Apptainer run cannot see a folder | Only home, the current folder and /tmp are visible: run from the case folder. |

## 8. Module-toolchain clusters (Rocky 9, EasyBuild, Lmod): what to expect

Found on the first real offline cluster install (decision 0151):

- **Python.** Site Python modules often have neither numpy nor pip. The installer puts
  numpy, matplotlib and gmsh from the bundle into `~/celfoam-<version>/python`, running
  pip from the bundled pip wheel if needed. The Python module loaded at install time is
  recorded and loaded again by `celfoam` and job scripts; scripts use that Python.
- **gmsh** loads only where libGLU and X11 libraries exist (usually login and
  visualisation nodes, not compute nodes). Only the case-setup tool's gmsh mesher
  needs it.
- **Mixed CPU generations.** OpenFOAM's default flags (`-O3`, no `-march=native`) give
  binaries that run on every node; do not add `-march=native`. Choose a node type with
  `--sbatch "--constraint=..."` if needed.
- **Nodes without modules or Apptainer** (for example Ubuntu workbench or VS Code
  nodes): celFoam cannot run there. Submit jobs from a login node; job scripts reset
  the modules anyway.
- **Running the test suite on such a cluster.** `tests/test_cluster_install.sh`,
  `tests/test_offline_install.sh` and `tests/test_cluster_toolchain.sh` start "clean"
  shells with only `/usr/local/bin:/usr/bin:/bin`. Where the compiler, MPI and a Python
  with numpy exist only as modules, set `CEL_CLEAN_PATH`, `CEL_CLEAN_LD_LIBRARY_PATH` and
  `CEL_CLEAN_PYTHONPATH` to their folders (no OpenFOAM or celFoam folders) before
  running them.
- **Three reproducibility tests fail on glibc older than Ubuntu 24.04's (Rocky 9 has
  2.34): `test_inlet` (check 6), `test_deformable_push` and the `drop` case of
  `test_mpi_bodies`.** Measured on the cluster: the same binaries pass inside the image
  (glibc 2.39) and fail outside it, with GCC 11 and GCC 15 alike, so the cause is the last
  bit of some math-library functions, on cases that sit on a round-off edge. The physics
  validation tests (Couto, Terzaghi, Ergun, Taylor bar and the rest) pass. Report these
  three as known; do not loosen them. The Apptainer route passes all tests.
- **Multi-node check** (once, about 5 minutes):

```bash
cd ~/cases/solid/smokeBox
celfoam bash -c "cp -r 0.orig 0 && blockMesh > log.blockMesh && setFields > log.setFields"
celfoam slurm -N 2 -n 4 -t 00:10:00 -p <partition> --sbatch "--ntasks-per-node=2" --srun
sbatch job.slurm        # then: grep "nProcs\|^End" log.celFoam (nProcs : 4, End);
                        # slurm-*.out shows two node names and no MPI errors
```

Native route: the same job without `--srun` (mpirun from the MPI module) should also
work across nodes.

Still stuck: collect the command, the full error, `module list`, `echo
$WM_PROJECT_VERSION` and `cat ~/celfoam-<version>/etc/celfoam.sh`, and report them
(GitHub issues: https://github.com/szamani-source/cel-solver/issues).
