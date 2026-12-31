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
  source folder, e.g. `2.4.0`).

## Does the package include the right OpenFOAM?

celFoam is built for **OpenFOAM v2512 from openfoam.com** (v2412 and v2406 also build and
pass the checks; v2312 and older do not; openfoam.org versions 8 to 13 are a different
code line and never work). What each download contains:

| What you have | OpenFOAM inside? |
| --- | --- |
| `celfoam-<version>.tar.gz`, or a clone of the source | **No.** Uses an OpenFOAM module, or downloads v2512's source with `--build-openfoam` (needs internet). |
| `celfoam-<version>-with-openfoam.tar.gz` | **Yes, v2512 source** (`thirdparty/OpenFOAM-v2512.tgz`, the official 55 MB tarball, sha256 checked). `install.sh --build-openfoam` compiles it on the cluster (1 to 2 hours). Not a prebuilt binary. |
| `celfoam-<version>-offline.tar.gz` (made on a laptop with `tools/make_offline_bundle.sh`) | **Yes, v2512 source**, same as above, plus numpy wheels; with `--image` also the container image below. |
| Apptainer image `celfoam-<version>.sif` (or the `.tar` of `docker save`) | **Yes, v2512 already built** (OpenCFD's own `opencfd/openfoam-dev:2512` image, pinned by digest) with celFoam built inside. Nothing to compile. |
| `celfoam-<version>-offline-with-addons.tar.gz` | **Yes**, as the offline bundle. It also holds one or more add-on libraries in `addons/` (section 9). |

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
curl -sI https://sourceforge.net | head -1   # internet from this node? (timeout or error = no)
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
| Neither, but `apptainer` or `singularity` | **3. Apptainer image** | minutes | any number of nodes (image's `mpirun` over ssh; passwordless ssh between nodes) |
| None of these | Stop. Ask the admins for a GCC + Open MPI module or Apptainer. | | |

On module-toolchain clusters (Lmod, EasyBuild `gompi`/`foss`) routes 2 and 3 both work
and give the same results (decision 0152): route 2 runs natively with the cluster's MPI
and InfiniBand; route 3 needs no compiler and is the fallback. Installing both (separate
prefixes) lets you compare them.

Then the **internet** answer from step 1 decides how the files get there:
- **Internet works**: section 3A.
- **No internet** (common on clusters): section 3B. The person prepares one file on a
  machine that has internet (their laptop) and copies it over.

## 3A. Get the files (cluster has internet)

```bash
cd ~
tar -xzf celfoam-<version>.tar.gz     # the package the person has
cd celfoam-<version>
```

Continue at section 4.

## 3B. Get the files (cluster has no internet)

**On the laptop** (needs internet, Python 3 with pip; route 3 also needs docker or
podman there):

```bash
tar -xzf celfoam-<version>.tar.gz && cd celfoam-<version>      # or the person's clone of the source
tools/make_offline_bundle.sh            # routes 1 and 2
tools/make_offline_bundle.sh --image    # all three routes (adds the image, ~1 GB)
```

Keep the default Python list (wheels for Python 3.9 to 3.14, about 50 MB each, plus pip
itself): the person may load a different Python module on the cluster later, and a
narrow `--python` list is the most common reason an offline install stops. `--image` builds
the image on the laptop with docker or podman (10 to 20 minutes).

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

**An older celFoam of route 2 is already there** (for example `~/celfoam-2.2.3`): its OpenFOAM can
be used again, and the installation takes minutes instead of hours. Load the same compiler, MPI and
Python modules as then (`~/celfoam-2.2.3/etc/celfoam.sh` names them):

```bash
module reset
module load <gcc module> <openmpi module> <python module>
./install.sh --openfoam ~/celfoam-2.2.3/OpenFOAM-v2512
```

Keep the old folder: OpenFOAM stays in it.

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
./install.sh --apptainer        # uses the image in thirdparty/; another image file: --sif FILE
```

Without the offline bundle but with an image file copied by hand:
`./install.sh --sif /path/to/celfoam.sif`.

**Routes 2 and 3 side by side** (to compare them, or to have a fallback): give the second one its own
folder and leave the `celfoam` on the PATH alone.

```bash
./install.sh --apptainer --prefix ~/celfoam-<version>-apptainer --no-link
~/celfoam-<version>-apptainer/bin/celfoam version     # call this one by its full path
```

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

Then check that **everything celFoam can do works here**: one check for each capability (materials,
silos, inlets, bodies, gas, temperature, MPI, restart, setup tool, tutorials, add-ons), without
the internet, 30 to 60 minutes on 4 processors. Run it in a job, not on the login node:

```bash
mkdir -p ~/celfoam-check && cd ~/celfoam-check
celfoam slurm -n 4 -t 02:00:00 -J celfoam-test -- celfoam test --all     # add -p and -A
sbatch job.slurm
```

The job's output ends with `ALL PASS`. If not, it names each capability that failed and its log in
`celfoam-test-all/`; report those logs. `celfoam test --all -l` lists the checks, and `celfoam
test --all gas` runs only those with that word.

Then one small job through the scheduler (proves MPI and modules work on compute nodes):

```bash
celfoam tutorials ~/cases
cd ~/cases/solid/smokeBox
celfoam slurm -n 2 -t 00:10:00 -p <partition> -A <account> -- ./Allrun
sbatch job.slurm
squeue -u $USER                        # then read the slurm-*.out file
```

The install is done when that job ends without errors. Then one 2-node job, for each
route you installed (section 8 has the commands): it checks that ranks start on both nodes.

## 6. Running real cases with SLURM

```bash
cd ~/cases/solid/siloDischarge
celfoam slurm -n 8 -t 02:00:00 -p <partition> -A <account> -- ./Allrun 10 8
sbatch job.slurm
```

- `-- COMMAND` runs that command (a tutorial's `Allrun`). Without it the job runs a case
  already meshed: `decomposePar`, `celFoam -parallel`, `reconstructPar`.
- The OpenFOAM that `install.sh` builds has no Scotch library. Keep `method simple` or `hierarchical` in
  `system/decomposeParDict`, as in all tutorials; `method scotch` stops with "without the scotchDecomp library loaded".
- Other options: `-N` nodes, `--mem`, `--launch mpirun|srun|ssh` (how ranks start; see
  below), `--srun` (same as `--launch srun`: `srun --mpi=pmix`; the plugin can be changed
  with `--srun-mpi`, e.g. `pmi2`, or `none` for the cluster's default), `--sbatch "LINE"`
  for any other `#SBATCH` line. `celfoam slurm -h` lists them all.
- Job scripts start as login shells (`#!/bin/bash -l`) and run `module reset` before
  loading the modules recorded at install, so a job does not inherit whatever the
  submitting shell had loaded (sbatch exports it by default). The option that skips the
  reset is in `celfoam slurm -h`.
- Routes 1 and 2 (native): `mpirun` from the MPI module starts the ranks on all the job's
  nodes by itself; no option needed.
- Route 3 (Apptainer): one node with `mpirun` inside the image. Several nodes (`-N 2`):
  the default is `--launch ssh`, which runs `celfoam-mpirun-ssh` (installed next to the
  `celfoam` command): the image's own `mpirun` starts the other nodes' ranks over ssh,
  inside the image, with InfiniBand through UCX (decision 0154). It needs passwordless
  ssh between compute nodes (section 7) and no SLURM MPI plugin. Where `srun
  --mpi=pmix` works, `--launch srun` is the alternative. `CELFOAM_MPIRUN_ARGS` passes
  extra `mpirun` arguments. Security note: the launcher's ssh accepts any compute-node
  host key (`StrictHostKeyChecking=no`, `UserKnownHostsFile=/dev/null`), as usual inside
  a cluster; stale keys in `~/.ssh/known_hosts` then do not matter. Check a 2-node run
  once before long jobs (section 8).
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
| `gmsh: installed, but its library does not load on this node` | The bundle ships libGLU and libOpenGL next to gmsh (`~/celfoam-<version>/python/lib`); the message names what else is missing (X11 libraries). Mesh on a login or visualisation node, or use blockMesh; the solver does not need gmsh. |
| `numpy ... not in .../wheels` although the bundle has wheels | The Python loaded now is not one the bundle was made for. Make the bundle again without `--python` (3.9 to 3.14), or load one of the bundled versions. |
| Exactly `test_inlet`, `test_deformable_push` and `test_mpi_bodies` fail, everything else passes | celFoam 2.2.2 or older on glibc 2.34 (section 8). Fixed in 2.2.3: install 2.2.3. |
| `celfoam: no module command` | The job or shell has no `module` function. Add `source /etc/profile.d/modules.sh` (or the cluster's equivalent) to `~/.bashrc`, or set `CELFOAM_MODULES` in `~/celfoam-<version>/etc/celfoam.sh`. |
| Recorded modules wrong or renamed later | Edit `CELFOAM_MODULES` in `~/celfoam-<version>/etc/celfoam.sh`, or install again with `--modules "A B C"`. |
| `sha256sum -c` says FAILED | The copy is damaged. Copy the file again. |
| `Bus error` or `signal 7` in runs with several processors | MPI has too little shared memory: `df -h /dev/shm`. A node normally gives it half of its memory. Remove files of dead jobs there, ask SLURM for more memory, and start a Docker or Podman container with `--shm-size=2g`. Not a fault of the build. |
| `PMIX ERROR: PMIX_ERR_FILE_OPEN_FAILURE ... gds_shmem` at the start of a parallel run | A run that was killed left files `pmix-gds-shmem.*` in `/tmp`, and they belong to another user or an older job with the same number. Remove your own (`find /tmp -maxdepth 1 -user $USER -name 'pmix-gds-shmem.*' -delete`, with none of your runs going on that node), or set `TMPDIR` to an empty folder and start again. Not a fault of the build. |
| MPI errors about slots, PMI or PMIx in a job | Native: try `celfoam slurm ... --srun`; ask the admins which launcher the cluster wants. Apptainer on several nodes: use the default `--launch ssh`. |
| `srun: error: ... mpi/pmix ... cannot load plugin` (or `srun --mpi=list` has no pmix) | The cluster's SLURM PMIx plugin is broken or missing (only admins can fix it). Native: the default `mpirun` works. Apptainer: the default `--launch ssh`. |
| `MPI_Init` aborts under `srun --mpi=pmi2` or `--mpi=none` with the Apptainer route | The image's Open MPI has PMIx but no PMI-2. Use the default `--launch ssh`. |
| `celfoam-mpirun-ssh: ssh from A to B without a password failed` | Passwordless ssh between compute nodes is needed: `ssh-keygen -t ed25519` (empty passphrase), `cat ~/.ssh/id_ed25519.pub >> ~/.ssh/authorized_keys` (home is shared), test with `ssh <node> true` inside a job. If the site forbids it: `--launch srun` where PMIx works, else the native route. |
| In a job or test, `module` behaves as the real Lmod although a script defined its own | Lmod sets `BASH_ENV`, which reloads its `module` in every non-interactive `bash`. Run such scripts with `BASH_ENV=` (the test suite does). |
| Apptainer: `FATAL ... permission denied` or no user namespaces | Ask the admins whether Apptainer is allowed on login and compute nodes; else route 1 or 2. |
| Apptainer run cannot see a folder | Only home, the current folder and /tmp are visible: run from the case folder. |

## 8. Module-toolchain clusters (Rocky 9, EasyBuild, Lmod): what to expect

Found on the first real offline cluster install (decision 0151):

- **Python.** Site Python modules often have neither numpy nor pip. The installer puts
  numpy, matplotlib and gmsh from the bundle into `~/celfoam-<version>/python`, running
  pip from the bundled pip wheel if needed. The Python module loaded at install time is
  recorded and loaded again by `celfoam` and job scripts; scripts use that Python.
- **gmsh** needs libGLU, libOpenGL and X11 libraries. Compute nodes often lack libGLU;
  2.2.3 ships libGLU and libOpenGL next to gmsh's library (decision 0154), so
  `celfoam python3 -c "import gmsh"` works where the X11 libraries exist. Only the
  case-setup tool's gmsh mesher needs it.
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
- **glibc 2.34 (Rocky 9) against 2.39 (Ubuntu 24.04, the image).** Up to 2.2.2,
  `test_inlet`, `test_deformable_push` and the `drop` case of `test_mpi_bodies` failed
  natively. Root cause (decision 0152): glibc 2.35 rewrote `hypot`, which OpenFOAM's
  cubic eigenvalue solver calls for the principal stresses; one last bit tipped an
  isolated sliver of material (now inert) and two checks that were single samples of a
  round-off spread (now judged against the measured spread). 2.2.3 passes all tests on
  both; a CI job runs them with glibc 2.34's `hypot`. Results agree within round-off,
  not bit for bit (different `hypot`).
- **SLURM.** On the first cluster `srun --mpi=pmix` could not load its plugin (admin-only
  fix), and the image's Open MPI has no PMI-2. Native runs use the module's `mpirun`;
  the Apptainer route uses the ssh launch (default for `-N` above 1). Jobs started with
  2 x 2 ranks over ssh gave results identical file for file to 4 ranks on one node.
- **Test suite environment.** Lmod's `BASH_ENV` and the Apptainer wrapper's
  `CELFOAM_HOST_CMD` leak into child shells; the tests clear them where they matter.
  Tests also run from an installed prefix (`<prefix>/tests`).
- **Multi-node check** (once, about 5 minutes):

```bash
cd ~/cases/solid/smokeBox
celfoam bash -c "cp -r 0.orig 0 && blockMesh > log.blockMesh && setFields > log.setFields"
celfoam slurm -N 2 -n 4 -t 00:10:00 -p <partition> --sbatch "--ntasks-per-node=2"
sbatch job.slurm        # then: grep "nProcs\|^End" log.celFoam (nProcs : 4, End);
                        # slurm-*.out shows two node names and no MPI errors
```

The same commands work for both routes: native jobs use the module's `mpirun`, Apptainer
jobs the ssh launcher (`log.celFoam` names both hosts; with InfiniBand, UCX picks
`rc_mlx5`). The ssh launch was checked on one cluster with 2 nodes and short runs; runs on
more nodes or for hours have not been tried yet.

## 9. Add-ons

An add-on is a library outside the celFoam repository that adds a model (decision 0171). The file
`celfoam-<version>-offline-with-addons.tar.gz` holds them in `addons/<name>/`, and its
`OFFLINE.txt` lists them. Nothing extra to do: unpack it as in section 3B (with this file name)
and install by any route of section 4. Then check:

```bash
celfoam version      # last line: add-ons: <name>
celfoam test         # ends with "add-on <name>: PASS" and "celfoam test: PASS" (some minutes)
celfoam tutorials ~/cases && ls ~/cases/addons/<name>
```

- Read `~/celfoam-<version>/addons/<name>/README.md` and `CLAUDE.md` (route 3: `celfoam cat
  /opt/celfoam/addons/<name>/README.md`) before you use the model: they say what it does, which
  entries a case needs, and what to check.
- An add-on may be private although celFoam is public. Do not upload the bundle, the image or
  the `addons/` folder anywhere, and do not quote their code in a public place.
- To make such a bundle: `tools/make_offline_bundle.sh --image --addon DIR` on the laptop.
- The add-on's checks may start 2 or 3 MPI processes. If the login node forbids that, run
  `celfoam test` in a small job.

Still stuck: collect the command, the full error, `module list`, `echo
$WM_PROJECT_VERSION` and `cat ~/celfoam-<version>/etc/celfoam.sh`, and report them
to the author of celFoam.
