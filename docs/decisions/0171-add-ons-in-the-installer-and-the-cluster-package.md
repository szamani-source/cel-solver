# 0171: Add-ons in the installer and in the package for clusters

Date: 2026-12-25. WP L.12.

## Context

A library outside this repository can add a model to celFoam (decision 0164: `libs` in
`controlDict`, a class registered at run time). Until now such an add-on had to be built by
hand after celFoam. The package for clusters without internet (decision 0150) did not know it,
and the container image, which a user cannot add files to, could not hold it. Sia's rule for
that package (2026-12-25): it must include everything.

## Decision

1. An add-on is a folder with an `Allwmake` that builds its libraries into
   `$FOAM_USER_LIBBIN` and finds celFoam's source in `$CEL_SOLVER`. Two more names are
   optional: `run_tests.sh` (its checks, exit code 0 when they pass) and `tutorials/` (its
   cases).
2. `install.sh --addon DIR` copies DIR to `<prefix>/addons/<folder name>` and builds it right
   after celFoam, in the same environment. Add-ons in `addons/` of the source tree are built
   without the option. A failed add-on build fails the installation.
3. `tools/make_offline_bundle.sh --addon DIR` packs DIR into `addons/` of the one-file bundle.
   With `--image` the image is then built on the machine that makes the bundle, from the packed
   tree, so the add-on is inside; it is never pulled.
4. One command per task covers celFoam and its add-ons on every route: `celfoam test` runs
   their checks and fails when one fails, `celfoam tutorials` copies their cases to
   `addons/<name>`, `celfoam version` names them.
5. An add-on may be private while this repository, its releases and its image are public. So a
   bundle with add-ons has another file name (`...-offline-with-addons.tar.gz`), its image
   another tag (`celfoam-with-addons`), `OFFLINE.txt` says not to publish it, and `/addons/` is
   in `.gitignore`.

## Alternatives not taken

- Building the add-on on the cluster beside the public image: no container engine needed for
  the bundle, but then the library path has to reach every MPI process on every node through
  the ssh launcher (0154), one more thing to go wrong.
- A separate file for the add-on: two files to keep in step, and not "everything".

## Consequences

- `tests/addon` is the smallest complete add-on, a stand-in for the tests and a template to
  copy. `tests/test_strength_variable.sh` checks the hook of decision 0164 with it (the strength
  of a uniformly sheared layer against theory), `tests/test_offline_install.sh` packs, installs
  and checks it.
- That test found that celFoam crashed when a `strengthVariable` was asked for and no library was
  named under `libs`. It now says which type is missing and where to look.
- `--addon` goes with the native route; the container routes take the add-ons that their image
  was built with, and `install.sh --apptainer` warns when the image lacks one of the bundle's.
