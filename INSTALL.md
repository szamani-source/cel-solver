# Installing celFoam on Linux

celFoam is a set of libraries and programs built on top of **OpenFOAM v2512 from
openfoam.com** (v2412 and v2406 work too). Installing it means three things: get
OpenFOAM, load its environment, and build celFoam against it. This page does that by hand
on any Linux distribution. Shortcuts follow the same steps for you. **On an HPC cluster**
(modules, no root, SLURM), go to [HPC clusters](#hpc-clusters-modules-no-root-slurm); **without
internet** there, [Clusters without internet](#clusters-without-internet).
Want an AI assistant on the cluster to walk you through it? Give it
[docs/CLUSTER_AGENT_INSTALL.md](docs/CLUSTER_AGENT_INSTALL.md).

| Route | Works on | What you do |
| --- | --- | --- |
| A. By hand (this page) | any Linux, x86-64 | steps 1 to 5 below |
| B. `./install.sh` | any Linux that has OpenFOAM v2512 (step 1); with `--get-openfoam` it also installs OpenFOAM on Ubuntu 24.04 and its derivatives | `./install.sh` |
| C. Container | any Linux with Docker or Podman | `./install.sh --container` |
| D. Bundled OpenFOAM | any Linux with g++ 9+ and an MPI, no root | `./install.sh --build-openfoam` |
| E. Apptainer image | HPC clusters with Apptainer or Singularity | `./install.sh --sif FILE` |

All of them give the same `celfoam` command (step 4). Tested in CI on every change to the
installer: route B on a clean Ubuntu 24.04, as root and as a normal user; route C with
Docker; route E with Apptainer; and route D plus route B from a site module on Rocky
Linux 9 as a normal user (workflow `install.yml`).

## What you need

| Item | Version | Needed for | Notes |
| --- | --- | --- | --- |
| Linux | x86-64 | everything | Ubuntu 24.04 is what CI uses. Any distribution that can run OpenFOAM v2512 works. |
| **OpenFOAM** | **v2512 (openfoam.com)**; v2412 and v2406 also build and pass the checks | building and running | v2312 and older do not build. OpenFOAM 8 to 13 from **openfoam.org** are a different code line and will not build celFoam. Both can be installed side by side (step 2). Without a suitable one, route D builds v2512 for you. |
| C++ compiler | g++ 9 or newer (C++17) | building | The one OpenFOAM was built with. |
| make | any | building | |
| MPI | Open MPI (the one OpenFOAM uses) | parallel runs | Serial runs need no MPI. |
| Python 3 | 3.8 or newer | tutorial scripts, tests | |
| numpy | any recent | tutorial scripts, tests | **required** |
| matplotlib | any recent | plots (`plot.py`, mesh pictures) | optional |
| ParaView | any that reads OpenFOAM | viewing results | optional |
| git | any | getting the source | optional (a tarball works too) |
| Disk, memory | about 3 GB disk, 4 GB memory | | OpenFOAM is about 2 GB. |

## Step 1. Install OpenFOAM v2512 and the system packages

Pick the section for your distribution. If there is no ready-made OpenFOAM v2512
package for it, use **From source** (works everywhere, about an hour) or route C.

### Ubuntu and Debian

OpenCFD's packages (Ubuntu and Debian releases they support):

```bash
curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash
sudo apt-get update
sudo apt-get install openfoam2512-dev
sudo apt-get install g++ make python3 python3-numpy python3-matplotlib
```

OpenFOAM goes to `/usr/lib/openfoam/openfoam2512`.

**Ubuntu 24.04, Linux Mint 22 and other 24.04 derivatives**, shortcut: the repository
script installs the exact OpenFOAM build CI uses (pinned, checksummed, about a minute),
plus g++, make, Open MPI, python3 and numpy:

```bash
sudo tools/setup_openfoam.sh
```

### openSUSE Leap

OpenCFD's packages come from the openSUSE "science" repository:

```bash
curl -s https://dl.openfoam.com/add-science-repo.sh | sudo bash
sudo zypper refresh
sudo zypper install openfoam2512-devel
sudo zypper install gcc-c++ make python3 python3-numpy python3-matplotlib
```

If `openfoam2512-devel` is not offered for your Leap release yet, build from source.

### Fedora, RHEL, Rocky, AlmaLinux, CentOS Stream

No OpenCFD package is maintained for these at the moment; build OpenFOAM from source
(below; `./install.sh --build-openfoam` does it for you, without root) or use route C. The system packages for the source build:

```bash
sudo dnf install gcc-c++ make cmake flex bison zlib-devel boost-devel fftw-devel \
    readline-devel openmpi-devel python3 python3-numpy python3-matplotlib
module load mpi/openmpi-x86_64      # puts mpicc/mpirun on the PATH (add to ~/.bashrc)
```

(On RHEL-type systems some of these come from EPEL / CRB: `sudo dnf install epel-release`
and `sudo dnf config-manager --set-enabled crb`.)

### Arch Linux and Manjaro

The AUR package `openfoam-com` builds the openfoam.com release; check that its version
is v2512 before using it. Otherwise build from source. System packages:

```bash
sudo pacman -S base-devel cmake flex bison zlib boost fftw openmpi python python-numpy python-matplotlib
```

### From source (any distribution)

Install your distribution's packages for the source build (listed above for each family;
on Debian and Ubuntu: `sudo apt-get install build-essential cmake flex bison zlib1g-dev
libboost-system-dev libfftw3-dev libreadline-dev libopenmpi-dev openmpi-bin
libscotch-dev libptscotch-dev python3-numpy`), then:

```bash
mkdir -p ~/OpenFOAM && cd ~/OpenFOAM
curl -L -o OpenFOAM-v2512.tgz https://sourceforge.net/projects/openfoam/files/v2512/OpenFOAM-v2512.tgz/download
tar -xzf OpenFOAM-v2512.tgz
cd OpenFOAM-v2512
source etc/bashrc          # loads the environment of this tree
foamSystemCheck            # checks the system is ready
./Allwmake -j -s -q -l     # about an hour on 4 cores; log in log.linux64GccDPInt32Opt
```

OpenFOAM is then in `~/OpenFOAM/OpenFOAM-v2512`, and every `source .../etc/bashrc` below
uses that path. No root is needed. If `Allwmake` stops, the end of its log names the
missing package. The SourceForge page for v2512 also has a `ThirdParty-v2512.tgz`; it is
only needed when the system has no MPI or no Scotch.

## Step 2. Load the OpenFOAM environment

Every new terminal needs OpenFOAM's environment before building or running:

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc      # packages and tools/setup_openfoam.sh
# or
source ~/OpenFOAM/OpenFOAM-v2512/etc/bashrc            # from source
```

Check it: `echo $WM_PROJECT_VERSION` prints `v2512`, and `which blockMesh` points into
that tree.

**Another OpenFOAM on the same machine** (for example OpenFOAM 13 in `/opt/openfoam13`):
load only one per terminal. If `~/.bashrc` loads the other one, open a fresh terminal
with that line commented out, or use the `celfoam` command (step 4), which loads v2512
for you.

## Step 3. Get and build celFoam

```bash
tar -xzf celfoam-2.4.0.tar.gz      # the package; or use your clone of the source
cd celfoam-2.4.0
```

**Route B** (recommended once OpenFOAM is there): one command does the build, the
environment file, the `celfoam` command and a smoke test:

```bash
./install.sh                       # as root: /opt/celfoam-2.4.0, celfoam in /usr/local/bin
                                   # as a user: ~/celfoam-2.4.0, celfoam in ~/.local/bin
./install.sh --openfoam DIR        # OpenFOAM v2512 somewhere it does not look
./install.sh --prefix DIR          # install somewhere else
./install.sh --help
```

It finds OpenFOAM v2512 in the loaded environment or the usual places
(`/usr/lib/openfoam/openfoam2512`, `/usr/lib64/openfoam/openfoam2512`, `/opt/openfoam2512`,
`~/OpenFOAM/OpenFOAM-v2512`), checks g++, make, python3 and numpy, copies the source to
the prefix and builds there (2 to 4 minutes).

**By hand** (developers; builds in the checkout, programs go to OpenFOAM's user folders
under `~/OpenFOAM`, which are already on the path once OpenFOAM is loaded):

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
./Allwmake                         # libraries, celFoam, celBodyCells, celPointTest
wmake tests/void/voidCheck         # celVoidCheck: the driver for the coutoHopper case
celFoam -help
```

## Step 4. Load the celFoam environment

After route B or C:

```bash
celfoam                            # a shell with OpenFOAM v2512 and celFoam loaded
celfoam <command>                  # one command, e.g. celfoam ./Allrun
source /opt/celfoam-2.4.0/etc/celfoam.sh    # the same in the current shell (your prefix)
celfoam test                       # smoke test, under a second
celfoam test --all                 # one check for each capability, 30 to 60 minutes on 4 processors
celfoam version
celfoam manual                     # path of the HTML manual (opens it on a desktop)
celfoam setup --gui                # the case setup page in your browser (manual: Setup tool)
celfoam check myCase               # mesh and time-step checks of a case
```

`etc/celfoam.sh` sources OpenFOAM's `etc/bashrc` and puts `<prefix>/platforms/bin` and
`<prefix>/platforms/lib` first on `PATH` and `LD_LIBRARY_PATH`. It also sets
`CELFOAM_DIR`, which the tutorials use to find their scripts.

After the by-hand build, loading OpenFOAM (step 2) is all that is needed.

## Step 5. Run a tutorial

```bash
celfoam tutorials ~/celfoam-cases          # copies all tutorials there
cd ~/celfoam-cases/solid/siloDischarge
celfoam ./Allrun                           # tank: settle, open, discharge (about 11 min)
celfoam python3 plot.py                    # snapshots.png, mass.png (needs matplotlib)
```

The tutorials are grouped by category: `solid/` (solid only), `solidFluid/` (with gas)
and `solidFluidThermal/` (with gas and temperature). The solid ones
(`tutorials/solid/README.md` lists them with run times):

| Tutorial | What | Time |
| --- | --- | --- |
| `smokeBox` | 10 x 10 x 10 elastic box, checks the install | seconds |
| `siloDischarge` | 2D tank discharging through a floor opening (T0) | about 11 min (`./Allrun 0.1`: 40 s) |
| `siloCohesion`, `siloFed` | cohesive material; a tank fed from the top while it discharges | 7 to 60 min |
| `stlSilo`, `stlHopper` | walls from STL files | 2 to 10 min |
| `coutoHopper` | the validated Couto wheat silo (axisymmetric, MC or DP) | 2 h (standard) or 8 h (fine) on 4 cores |
| `conicalSilo`, `flatBottomedBin`, `wedgeHopper` | silos of Ngo et al. (2027) against Abaqus CEL | 10 min (1 core) to 1 h (4 cores) |
| `setupPlaneTank` | a plane tank written by `celfoam setup` from a short YAML file | about 1 h (`./Allrun 0.1`: minutes) |
| `stripFooting` | a rigid footing pushed into clay (coupled Eulerian-Lagrangian) | about 1 min |
| `coutoHopperFed` | the Couto silo fed through a solid inlet | 20 min |
| `importedMesh`, `squareSilo3D` | a mesh from Gmsh; a silo in three dimensions | 4 and 15 min |
| `compactionColumn` | powder that packs under its own weight | seconds |
| `fallingBlock`, `deformablePad`, `adhesivePile` | a free body, a soft body, clay that sticks to a pile | 2 to 10 min |
| `clusterRun` | SLURM job with MPI, time limit and restart | 1 min |
| `rigidBodyMotion` | prescribed rigid bodies from STL files | seconds |

Every tutorial folder has a `README.md`. Results are standard OpenFOAM time folders: open
them in ParaView with `touch case.foam && paraview case.foam`.

Parallel runs: `celfoam mpirun -np 4 celFoam -parallel` after `decomposePar`, as in any
OpenFOAM case. As root, Open MPI needs `OMPI_ALLOW_RUN_AS_ROOT=1
OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`; with more ranks than cores add `--oversubscribe`.

## HPC clusters (modules, no root, SLURM)

On a cluster (Rocky Linux, RHEL, AlmaLinux, any distribution) software comes from
environment modules (`module avail`, `module load`), you have no root, and runs go
through a scheduler such as SLURM. Pick one of three routes; all install into your home
folder and give the `celfoam` command.
A step-by-step version written for an AI assistant on the cluster (checks, route choice,
verification job, troubleshooting) is [docs/CLUSTER_AGENT_INSTALL.md](docs/CLUSTER_AGENT_INSTALL.md).

| Route | When | Modules to load first | Install time | Parallel runs |
| --- | --- | --- | --- | --- |
| 1. The cluster's OpenFOAM | `module avail openfoam` lists **OpenFOAM v2512, v2412 or v2406** (openfoam.com; names like `OpenFOAM/v2412-foss-2023a`) | that OpenFOAM module (it brings its compiler and MPI), and a Python with numpy | 3 minutes | full speed, any number of nodes |
| 2. Bundled OpenFOAM v2512 | no suitable OpenFOAM module | a GCC compiler (9 or newer) and an Open MPI built with it, and a Python with numpy | 1 to 2 hours once (best as a batch job) | full speed, any number of nodes |
| 3. Apptainer image | `module avail apptainer singularity` lists one; nothing to compile | apptainer (or singularity) | minutes (1 GB download) | one node with mpirun; several with the ssh launch (default) or `--launch srun` |

Not needed on any route: CMake, Boost, CGAL, FFTW, Scotch or METIS (celFoam's cases use
the `simple` decomposition). Module names differ between clusters; `module avail gcc
openmpi python` shows yours. numpy is often in a `Python` or `SciPy-bundle` module; if
there is none, `python3 -m pip install --user numpy`.

### Route 1. The cluster's OpenFOAM

```bash
tar -xzf celfoam-2.4.0.tar.gz && cd celfoam-2.4.0
module load OpenFOAM/v2412-foss-2023a        # your cluster's name for it
module load Python                           # or SciPy-bundle: anything that has numpy
source $FOAM_BASH                            # only if your OpenFOAM module asks for it
./install.sh                                 # ~/celfoam-<version>, celfoam in ~/.local/bin
```

`install.sh` uses the OpenFOAM that is loaded, wherever it lives (or `--openfoam DIR`), and
**records the modules you had loaded** in `~/celfoam-<version>/etc/celfoam.sh`. `celfoam`,
`source .../etc/celfoam.sh` and job scripts load exactly those modules again, so later
you need no `module load` of your own. To record other modules: `--modules "A B C"`;
none: `--modules none`; or edit `CELFOAM_MODULES` in that file.

### Route 2. Bundled OpenFOAM v2512

```bash
module load GCC/12.3.0 OpenMPI/4.1.5 Python  # your cluster's names (module avail gcc openmpi)
./install.sh --build-openfoam --jobs 8
```

This downloads the OpenFOAM v2512 source (55 MB, checked against its sha256), builds it
into `~/celfoam-<version>/OpenFOAM-v2512` with the loaded compiler and MPI, then builds
celFoam against it. Login nodes often limit long jobs, so run it as a batch job:

```bash
sbatch -c 8 -t 03:00:00 --wrap "module load GCC/12.3.0 OpenMPI/4.1.5 Python && ./install.sh --build-openfoam --jobs 8"
```

If it stops, run the same command again; a finished OpenFOAM build is reused. An earlier celFoam
installed this way has an OpenFOAM that the new one can use, with the same modules loaded:
`./install.sh --openfoam ~/celfoam-2.2.3/OpenFOAM-v2512` (minutes instead of hours; keep that folder). Notes:
- No internet on the cluster: see [Clusters without internet](#clusters-without-internet)
  (one file with everything), or copy `celfoam-<version>-with-openfoam.tar.gz` over,
  unpack it and run `./install.sh --build-openfoam` inside (the OpenFOAM source is in
  its `thirdparty/` folder). Or `--openfoam-source FILE`.
- Intel MPI or MPICH instead of Open MPI: add `--mpi SYSTEMMPI` (and set `MPI_ROOT`, see
  OpenFOAM's `etc/config.sh/mpi`).
- The build also needs `flex` and the zlib headers. Rocky has both (`flex`,
  `zlib-devel`); if they are missing, the installer says so: ask the admins or load
  modules that provide them.

### Route 3. Apptainer image

```bash
module load apptainer                        # or singularity
./install.sh --sif celfoam-2.4.0.sif         # the image file; or --apptainer in an offline package that holds it
```

It saves the image as `~/celfoam-<version>/celfoam-<version>.sif` and installs a
`celfoam` command that runs everything inside it. Your home, the current folder and /tmp
are visible inside. To make the image: `tools/make_offline_bundle.sh --image` on a machine with Docker or
Podman packs it into the offline package (or `docker build -t celfoam .` and `docker save celfoam -o celfoam.tar`,
then `./install.sh --sif celfoam.tar`). If you keep the image in a registry of your own, name it:
`CELFOAM_IMAGE=registry/name:tag ./install.sh --apptainer`. MPI runs inside the image: on one node with `mpirun`
(the default of `celfoam slurm`); across nodes `celfoam slurm -N 2 ...` uses
`celfoam-mpirun-ssh`, installed next to `celfoam`: the image's `mpirun` starts the other
nodes' ranks over passwordless ssh, inside the image, with InfiniBand through UCX
(decision 0154). Where SLURM's PMIx plugin works, `--launch srun` starts the image on
every rank instead (decision 0151).

### Clusters without internet

Everything is prepared on a machine that has internet (your laptop), packed into **one
file**, copied over and installed there. Nothing on the cluster goes online. Module
paths can be anywhere: `install.sh` finds OpenFOAM from what the loaded modules set
(`WM_PROJECT_DIR`, `FOAM_BASH`, `FOAM_ETC`, or just `blockMesh` on the `PATH`, links
followed) and Python from the `python3` on the `PATH`, and records the module names, not
their paths.

**On the cluster, first (2 minutes):** find out what you have.

```bash
module avail 2>&1 | grep -i -E "openfoam|gcc|openmpi|mpi|python|apptainer|singularity"
module load <your python module>; python3 -V    # e.g. Python 3.11.5: note 3.11
```

Pick the route: an OpenFOAM v2512, v2412 or v2406 module means route 1; otherwise a
GCC (9 or newer) plus an Open MPI module means route 2; only apptainer means route 3.

**On the laptop (5 minutes):**

```bash
cd celfoam-2.4.0                        # the unpacked package
tools/make_offline_bundle.sh            # wheels for Python 3.9 to 3.14
# route 3 also needs the image (needs docker or podman on the laptop):
# tools/make_offline_bundle.sh --image
```

This writes `celfoam-<version>-offline.tar.gz` and its `.sha256` in the current folder:
the source, OpenFOAM v2512's source (sha256 checked), and Python wheels for Linux
(numpy; matplotlib and gmsh optional) for Python 3.9 to 3.14 and pip itself, plus the
image with `--image` (built on the laptop if this version is not published yet). Keep
the default Python list; `--python "3.11"` makes a smaller file that works only with
that Python. Copy both files over (`scp`, `rsync`, or a USB disk via the
cluster's transfer node).

**On the cluster:**

```bash
sha256sum -c celfoam-<version>-offline.tar.gz.sha256
tar -xzf celfoam-<version>-offline.tar.gz && cd celfoam-<version>

# route 1: the cluster's OpenFOAM
module load <openfoam module> <python module>
./install.sh

# route 2: bundled OpenFOAM, built here (1 to 2 hours, as a batch job)
sbatch -c 8 -t 03:00:00 --wrap "module load <gcc> <openmpi> <python> && ./install.sh --build-openfoam --jobs 8"

# route 3: the image in the bundle
module load apptainer
./install.sh --apptainer
```

When the loaded Python lacks numpy, `install.sh` installs it from the bundle's wheels
into `~/celfoam-<version>/python` (pip not needed) and `celfoam` puts that folder on the
`PYTHONPATH`. If it says numpy for your Python is missing, make the bundle again with
that version. A module that needs a `source $FOAM_BASH` after loading still works; or
pass the folder that holds `etc/bashrc` with `--openfoam DIR`.

**Check it:** in a new login shell, with no modules loaded,

```bash
~/.local/bin/celfoam test                       # PASS in a few seconds
celfoam tutorials ~/cases && cd ~/cases/solid/smokeBox
celfoam slurm -n 2 -t 00:10:00 -p <partition> -- ./Allrun && sbatch job.slurm
```

`celfoam` loads the recorded modules itself, so job scripts need nothing else.

**Check every capability** on a compute node (materials, silos, inlets, bodies, gas, temperature,
MPI, restart, setup tool, tutorials, add-ons; no internet, decision 0174):

```bash
celfoam slurm -n 4 -t 02:00:00 -J celfoam-test -p <partition> -- celfoam test --all
sbatch job.slurm                                # ends with ALL PASS, or names each failure and its log
```

**With an add-on** (a library outside this repository that adds a model, decision 0171): give
its folder when you make the bundle, and it is installed, checked and copied by the same
commands as above, on all three routes.

```bash
tools/make_offline_bundle.sh --image --addon ../my-addon   # celfoam-<version>-offline-with-addons.tar.gz
```

With `--addon`, `--image` builds the image on the laptop (docker or podman, 10 to 20 minutes), so
that the add-on is inside. Do not publish such a file if the add-on is private. Without a bundle:
`./install.sh --addon ../my-addon`. `tests/addon` is a small complete one to copy.

**Case setup:** the setup GUI (`celfoam setup --gui`) is a local web page. Easiest is to
set cases up on the laptop and copy the case folder over. On the cluster it works through
an SSH tunnel: `ssh -L 8765:127.0.0.1:8765 cluster`, then `celfoam setup --gui
--no-browser` there, and open http://127.0.0.1:8765 on the laptop. Gmsh meshes need the
gmsh wheel and, on some clusters, OpenGL libraries (the container has both); blockMesh meshes need
nothing extra.

### Running with SLURM

`celfoam slurm` writes a job script for the case in the current folder:

```bash
celfoam tutorials ~/cases && cd ~/cases/solid/siloDischarge
celfoam slurm -n 8 -t 02:00:00 -p compute -A myproject -- ./Allrun 10 8
sbatch job.slurm
```

With `-- COMMAND` the job runs that command (a tutorial's `Allrun`; `CEL_NPROCS` is set
to the rank count for the tutorials that read it). Without it, the job runs a case that
is already meshed and initialised: `decomposePar`, `celFoam -parallel` on all ranks,
`reconstructPar`, setting `numberOfSubdomains` (and, for `simple`, the split, along x
unless `--split y|z`). Other options: `-N` nodes, `--mem`, `--solver celVoidCheck`,
`--launch mpirun|srun|ssh` (how ranks start; `ssh` is the default for the Apptainer
route on several nodes), `--srun` (same as `--launch srun`: `srun --mpi=pmix`;
`--srun-mpi TYPE` changes the plugin, `none` leaves it to the cluster), `--no-reset` (job scripts run
`module reset` before loading the recorded modules unless told not to), `--sbatch
"LINE"` for any other `#SBATCH` line, `-o FILE`.
`celfoam slurm -h` lists them. The job script loads the recorded modules and celFoam
itself, so it works from a plain login shell. Interactive tests on a compute node:
`srun -n 4 --pty bash`, then `celfoam`.

Long runs: the tutorials that checkpoint (coutoHopper, cylindricalSilo) resume from the
latest checkpoint when the same job is submitted again, so a job that hits its time
limit can simply be resubmitted.

## Route C: the container

Any Linux with Docker or Podman (no OpenFOAM on the host):

```bash
./install.sh --container           # builds image celfoam:2.4.0, installs a celfoam command
celfoam tutorials cases            # same commands as above
cd cases/solid/coutoHopper && celfoam ./Allrun mc mesh
```

The image is built from the same pinned OpenFOAM v2512 image CI uses (`Dockerfile`), so
the first build downloads about 1 GB. The `celfoam` command runs each command in a fresh
container with **the current folder mounted** as its working folder, under your own user
id, so results land in your folder. Paths outside the current folder are not visible
inside; run from the case folder or a parent of it. By hand:

```bash
docker build -t celfoam:2.4.0 .
docker run --rm -it --shm-size=2g -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/work celfoam:2.4.0
```

Apptainer / Singularity (HPC clusters): see [HPC clusters](#hpc-clusters-modules-no-root-slurm),
route 3.

## Troubleshooting

| Message | Cause and fix |
| --- | --- |
| `OpenFOAM (openfoam.com ...) not found` (install.sh) | Load it (`module load ...`, step 2), or pass `--openfoam DIR` (the folder holding `etc/bashrc`), or use `--build-openfoam`. |
| `... is OpenFOAM v2312; ... do not build` | Use v2512, v2412 or v2406, or `--build-openfoam` (v2512 inside the prefix). |
| `celfoam: no module command` | The modules recorded at install could not be loaded in this shell. Load them yourself, or set `CELFOAM_MODULES` in `etc/celfoam.sh`. |
| `--build-openfoam needs: ...` | Load a compiler and MPI module (HPC clusters, route 2); `flex` and `zlib-devel` come from the system. |
| `wmake: command not found`, `WM_PROJECT_DIR: parameter null or not set` | OpenFOAM is not loaded in this terminal (step 2). |
| Build errors about unknown OpenFOAM classes | The loaded OpenFOAM is not v2512 (`echo $WM_PROJECT_VERSION`), often openfoam.org's. |
| `celFoam: command not found` | Load the environment (`celfoam`, or step 2 after a by-hand build). |
| `celVoidCheck not found` (coutoHopper) | By-hand builds: `wmake tests/void/voidCheck`. Route B builds it. |
| `No module named 'numpy'` | Install python3-numpy (step 1 for your distribution). |
| `Bus error`, `signal 7`, in runs with several processors | MPI has too little shared memory (`df -h /dev/shm`). A container gets 64 MB unless it is started with `--shm-size=2g`, which the `celfoam` command of Route C does. |
| MPI error about slots, or about running as root | See Parallel runs in step 5. |
| `numpy for Python X.Y ... is not in .../wheels` | The offline bundle has no numpy for the cluster's Python: make it again on the laptop without `--python` (3.9 to 3.14), or with `--python X.Y`. |
| `... does not build a working MPI program` | The MPI on the PATH is broken (some clusters' system `/usr/bin/mpicc`) or does not match the compiler: load a compiler and the MPI built with it from one toolchain. |
| Exactly `test_inlet`, `test_deformable_push`, `test_mpi_bodies` fail natively on Rocky 9 | celFoam 2.2.2 or older with the math library of glibc 2.34. Fixed in 2.2.3 (`docs/CLUSTER_AGENT_INSTALL.md`, section 8). |
| `OpenFOAM ... not found` with an OpenFOAM module loaded | The module sets nothing `install.sh` recognises: `--openfoam DIR` (the folder with `etc/bashrc`; `which blockMesh` shows a path inside it). |
| `--get-openfoam ... needs Ubuntu 24.04` | That shortcut installs the Ubuntu 24.04 build only; elsewhere use step 1. |

The HTML manual (`docs/manual/index.html`, also `celfoam manual`) has the case setup
reference, meshing, theory and validation. Release notes: `docs/release-notes/`.
