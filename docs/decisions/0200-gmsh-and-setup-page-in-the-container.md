# 0200: Gmsh and the setup page in the container

Date: 2026-12-28. Status: accepted. Work package L.13 (follow-up of 0174 and 0195).

## Context

`celfoam test --all` in the container image, without network, passed, but three checks of the setup tool said "SKIPPED:
Gmsh not available". The image had numpy and matplotlib only. An installation from source gets Gmsh from the wheels of the
offline package, so the setup tool could mesh with Gmsh there and not in the container. With Docker the page of
`celfoam setup --gui` could not be opened either: it is served on 127.0.0.1 inside the container.

## Decision

- The image installs `python3-gmsh` of its Ubuntu (4.12.1, the version the tutorials were made with). The image file grows
  by about 90 MB.
- The `celfoam` command of the Docker route starts `celfoam setup` with `--network=host`. Every other command keeps
  Docker's own network. Apptainer shares the network of the machine anyway.

## Consequences

- Every capability works in all three routes: from source, Docker or Podman, Apptainer.
- The workflow `install.yml` meshes with Gmsh in the container, fails when that check is skipped, and opens the page from
  outside. `tests/test_install.sh` checks which command shares the network.
