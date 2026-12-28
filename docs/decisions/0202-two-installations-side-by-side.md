# 0202: Two installations of celFoam side by side

Date: 2026-12-28. Status: accepted. Work package L.13 (follow-up of 0151 and 0154).

## Context

The cluster guide proposes to install the native route and the Apptainer route next to each other. Going through
the steps for a cluster that already has an older celFoam showed two faults of the installer:

- The native route links `~/.local/bin/celfoam` to the command of its prefix. The Apptainer and container routes wrote
  their own command with `cat > ~/.local/bin/celfoam`. That goes through the link: the command inside the other
  installation was overwritten, and that installation was then only reachable by hand. 2.2.3 does the same.
- `etc/celfoam.sh` put the programs of the prefix on the PATH, but not its `celfoam` command. A job script made by
  `celfoam slurm -- celfoam test --all` calls `celfoam`. On a node whose PATH lacks `~/.local/bin` it ended with
  "command not found"; with two installations it could test the other one.

## Decision

- The Apptainer and container routes remove `celfoam` and `celfoam-mpirun-ssh` in the target folder before they write
  them. A link disappears, what it pointed to stays.
- `etc/celfoam.sh` puts `<prefix>/bin` first on the PATH.
- The cluster guide gives the command for the second route: `--prefix ~/celfoam-<version>-apptainer --no-link`.

## Consequences

- Old and new versions, and both routes, can stay installed together. The last one installed without `--no-link` is the
  `celfoam` on the PATH.
- `tests/test_cluster_toolchain.sh` (part 5) installs over links into another installation, and
  `tests/test_cluster_install.sh` (part 3) checks which `celfoam` a job finds. Both failed before.
