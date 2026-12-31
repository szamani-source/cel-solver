# 0221: The test suite in an installed celFoam, and packages made from one

Date: 2026-12-31. Status: accepted. Work package L.13 (follow-up of 0171, 0174 and 0197).

## Context

Sia ran the full test suite in the folder where 2.4.0 is installed on a cluster. Three tests failed:
`test_offline_install`, `test_package_text` and `test_python_version`. None of them says anything about the solver. They
were written for a clone or an unpacked package. `install.sh` puts more beside the source: Python packages in `python/`,
add-ons in `addons/`, `bin`, `etc`, `platforms`, and OpenFOAM if it builds one.

- `test_package_text` and `test_python_version` read numpy and matplotlib in `python/` as if they were files of celFoam. Those
  name their hosting service, and the numpy for Python 3.12 uses the language of 3.12.
- `test_offline_install` makes a package from the folder it runs in. `tools/make_offline_bundle.sh` copied everything there, so
  the package held the installed add-on although no `--addon` was given. That is a fault of the tool: an add-on may be
  private, and neither the name of the file nor `OFFLINE.txt` said that it was inside. It would also have packed 3 GB of OpenFOAM.

Before the release only the checks of `celfoam test --all` ran in an installed copy, the full suite ran in clones.

The same run in a copy of such a cluster showed a fourth one: `test_cluster_toolchain` checks what `install.sh` says about an
`mpicc` that does not link, but on a node without the zlib headers the installer stops earlier, at those headers.

## Decision

- A package made from an installed folder holds the source and nothing that `install.sh` put beside it. Only `--addon` packs an
  add-on.
- The two tests leave the same folders alone, with the list that `tools/author_stamp.py` already has.
- `test_cluster_toolchain` brings stand-ins for the zlib headers and flex to that one check.
- The job `rocky-cluster` runs the tests that read the source tree in its installed copy, without git.

## Consequences

- `test_offline_install` compares the package made from an installed folder with the one made from the source: the lists of files
  must be equal. It failed before. `test_python_version` plants a file in `python/` and one in `OpenFOAM-v2512/`.
- In an installation of 2.4.0 the three failures can be ignored. Do not make a package from an installed folder of 2.4.0 or
  older if it has a private add-on.
