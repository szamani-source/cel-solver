# 0150: Installing on a cluster without internet

Date: 2026-12-08. Thread "Install on offline cluster" (WP L.7).

## Context

Sia's cluster has no internet, and its modules load software from unusual paths. With
2.2.0 (decision 0149) an offline install needed several separate downloads (the
with-openfoam release asset, the image pulled with Apptainer on another machine) and
numpy had to come from the cluster or from pip with internet. `install.sh` found an
OpenFOAM module only through `WM_PROJECT_DIR` or `FOAM_BASH`.

## Decision

1. `tools/make_offline_bundle.sh`, run on a machine with internet, writes one file
   `celfoam-<v>-offline.tar.gz` (plus `.sha256`): the source (git HEAD), OpenFOAM v2512's
   source in `thirdparty/` (sha256 pinned in install.sh), Python wheels for Linux x86_64
   in `thirdparty/wheels` for the Python versions asked for (numpy needed; matplotlib and
   gmsh optional; glibc 2.28 or older tags, so Rocky/RHEL 8 and newer), and with
   `--image` the release image (`.sif` from apptainer, or a `docker save` tar).
   Wheels are fetched with pip, or without pip from PyPI's JSON (numpy and gmsh).
2. `install.sh` uses `thirdparty/` by itself: the OpenFOAM source (already, 0149),
   the wheels (or `--wheels DIR`), and the image for `--apptainer`. `--sif` also takes a
   docker-archive tar and builds the .sif on the cluster.
3. Python packages missing from the loaded Python go into `<prefix>/python`, not into
   the user's site-packages, and `etc/celfoam.sh` puts that folder on `PYTHONPATH`; so
   the install does not depend on pip or on which Python module happens to be loaded
   later in an unrelated shell. Without pip a wheel is unpacked directly (numpy and gmsh
   need no other package).
4. OpenFOAM is also found from `FOAM_ETC`, `WM_PROJECT_INST_DIR`/`WM_PROJECT_VERSION`,
   and by walking up from `blockMesh`, `foamEtcFile` or `foamVersion` on the `PATH` (as
   found and with links resolved) to the folder with `etc/bashrc`. Modules are recorded
   by name (0149), so their paths never matter.

## Consequences

- `tests/test_offline_install.sh`: bundle, unpack, install with proxies pointing nowhere,
  an OpenFOAM "module" that only adds its `bin` to the PATH behind a link, a Python
  without numpy and pip; numpy comes from a wheel; a clean shell runs `celfoam test`.
- The bundle is about 80 MB plus about 60 MB of wheels per Python version (gmsh is the
  largest; `--no-gmsh` leaves it out), 1.1 GB more with `--image`.
- gmsh from its wheel may need OpenGL libraries the cluster lacks; blockMesh meshes need
  nothing extra, and cases can be set up on the laptop and copied.
- Version 2.2.1.
