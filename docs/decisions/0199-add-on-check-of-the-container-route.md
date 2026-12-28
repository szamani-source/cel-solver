# 0199: the container route checks its add-ons by name

Date: 2026-12-28. Status: accepted. Work package L.12 (follow-up of 0171).

## Context

`install.sh --apptainer` warns when the image lacks an add-on of the package it is installed from. The offline package
with the container image was installed in an account without network, and two things showed up:

- The check called `celfoam test -d DIR`. `celfoam test` is not the shell's `test`: it ran the short checks of celFoam
  and of every add-on, and did not look at the folder. An image without the add-on passed, so the warning never came,
  and when a check failed for another reason the installer said that the add-on was missing.
- The short checks therefore ran twice, once for the add-ons and once at the end.

## Decision

- The installer reads the names of the add-ons from the image's own `celfoam version` and compares them with the folder
  `addons/` of the package.
- `celfoam test` refuses a word it does not know, with a line on how to use it, instead of ignoring it.

## Consequences

- `tests/test_offline_install.sh`, part 6, installs with a stand-in for Apptainer: no warning and no check when the image
  has the add-on, a warning when it has not. It fails with the earlier installer.
