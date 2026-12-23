# 0162 Each write ends with a marker file

Date: 2026-12-23. Status: accepted.

## Context

`tests/test_celsetup_run.sh` failed once in CI (PR #117, a notes-only change): the solver was
killed 0.026 s into the run, at its first write. celFoam writes the fields first and its restart
state after them (`uniform/heatTransfer`, `uniform/eulerianSolid`, `uniform/poreGas`). A kill in
between leaves a time directory that reads without error, so the restart went on without the
stored state and without a warning: heat, discharge and wall state start again from zero. The
watcher in `Allrun` only set a write aside after celFoam had failed on it twice.

## Decision

celFoam writes `<time>/uniform/celFoamWrite` as the last file of each write, on every processor,
and says so in its log. `Allrun` sets the newest time aside (`<time>.incomplete`) when the marker
is missing on any processor: after a crash, and when it is started again. Cases without any
marker (written by an older celFoam) keep their last write.

## Consequences

- `tests/test_celsetup_run.sh` waits for a finished write before it kills the solver (before, for
  the time directory), and has two new checks: a write without its marker, serial and with one of
  two processors cut short. With the rule off, the serial check fails.
- celFoam started by hand (without `Allrun`) does not check the marker.
