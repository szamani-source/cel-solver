# 0197: The package does not point to where the source is hosted

Date: 2026-12-26. Asked for by Sia before release 2.3.0.

## Context

The manual, the installation guides, `CITATION.cff`, `install.sh` and `tools/make_offline_bundle.sh`
named the web address of the source and of its container image in about 40 places. A user gets
celFoam as a file, often on a cluster without internet, where such a link leads nowhere.

## Decision

- What a user receives names no hosting service: guides start with "unpack the package", questions
  go to the author, `CITATION.cff` has no repository address.
- `install.sh --apptainer` no longer has a built-in address. The image comes from `--sif FILE`, from
  `thirdparty/` of an offline package, or from the registry named in `CELFOAM_IMAGE`.
- `tools/make_offline_bundle.sh --image` builds the image from the source tree, unless
  `CELFOAM_IMAGE` names one to pull.
- The folder of the automatic checks is not in the packages (`.gitattributes`).
- `docs/reuse-survey.md` keeps the names and licences of other people's projects, without links.
- `tests/test_package_text.sh` fails if a reference comes back.

## Consequences

- One command less: `./install.sh --apptainer` alone does not fetch an image any more. The
  message says what to give it.
- Making an offline package with the image needs docker or podman and 10 to 20 minutes, instead
  of a download.
- The earlier commits and releases are not changed.
