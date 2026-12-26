# 0174: One command checks every capability of an installation

Date: 2026-12-25. WP L.13. Sia: "I would want the cluster version (which is cut off from the internet)
to be able to use all of the capabilities".

## Context

`celfoam test` runs a box of 1,000 cells for a second. It proves that the libraries load, not that gas,
temperature, MPI, restart, bodies, the setup tool or Gmsh work with the compiler, MPI, Python and
libraries of a cluster. Trouble in earlier releases was of that kind (0149, 0150, 0154). The full suite
(`tests/run_tests.sh`) takes hours, and holds studies of the method that say nothing about a machine.

## Decision

`celfoam test --all` runs one check of the suite for each capability, 33 in all, and then the checks of the
installed add-ons. It lists PASS or FAIL per capability in plain words, keeps the logs, and ends with
`ALL PASS` or the names of what failed. No check needs the internet. `-j N` runs several at a time;
words after it choose some of them.

The checks are the tests of the suite themselves, not copies, so they keep their limits.

## Consequences

- A new capability gets a line in `tools/celfoam-test-all`, next to its tutorial.
- `tests/test_capability_check.sh` checks the command. The CI job `rocky-cluster` runs all of it in an
  installation built from the bundled OpenFOAM on Rocky Linux.
- It needs a compiler, as the tests build their small drivers. The container image has one.
- 2026-12-26: in an installation the checks work in a copy of it (`celfoam-test-all/celfoam`, about 100 MB) and link with
  the libraries of that copy. The CI job on Rocky Linux had failed at the first line: the test driver was linked with the
  user's own, empty OpenFOAM folder, and a read-only installation would have failed next. Check 6 of the test covers both.
- 2026-12-26: `tests/test_python_version.sh` reads every Python file as Python 3.9 does. The setup tool of 2.2.3 needed 3.12
  because of one line. The workflow `tutorials` runs every tutorial in full on a clean machine; its first run showed that the
  setup tool's cases did not start where Open MPI counts fewer cores than processes, and a plot that needed numpy 2.
