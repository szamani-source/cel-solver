# 0238: The long checks run on the server, all on one state of the code

Date: 2027-01-02. Status: accepted.

## Context

`tests/manual` holds 21 checks that take minutes to hours. The suite leaves them out because of their run time. They were started by hand, one at a time, mostly those that seemed to fit the change.
A patch of 2.4.0 went out while one of them was still running, and that one failed. In one place they take about a day, one after the other, so nobody ran them all on one state of the code.

## Decision

New workflow `long-checks` (`.github/workflows/long-checks.yml`), started by hand like `tutorials`. It runs the long checks on a dozen machines at once, in a few hours, and prints the verdict and the
time of each. The two parts of `test_wall_rules_plane_3d.sh` run twice, with the plain rules and with those of the silo cases (0226, 0232). Two are left out: `test_setup_time.sh` times an installation from nothing, and `test_gas_scaling.sh` needs four idle cores, so it runs on a machine of one's own.

A release or a patch needs, on exactly the same solver sources: the suite, `tutorials`, `long-checks` and `test_gas_scaling.sh` (`docs/MANAGEMENT.md`).

## Consequences

- Some of these checks measure and have no limit (`discharge_scatter`, `cohesion`, `lift_sensitivity`, `scaling`, `shear_band`): a pass says that the runs ended. Their numbers are read and compared
  with those in their headers.
- A check that is known to fail stays red, with its reason in its header. It is not taken off the list.
