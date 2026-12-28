# 0201: A stop asked for while a run is still starting is kept

Date: 2026-12-28. Status: accepted. Work package UI.4 (follow-up of 0147), tutorial `clusterRun`.

## Context

The check "clusterRun: stop and go on" failed once on Rocky Linux after dozens of passes. Its job asks the run to stop
less than a second after the start. `Allstop` leaves the file `run.stop` and kills celFoam if `run.solverpid` names it.
`Allrun` removed `run.stop` only when its watcher began, after the mesh, the fill and the decomposition. A request made
before that was deleted, and the run went on to its end. With the time limit at zero this happens every time.

For a user this is more than a rare test failure: filling a large mesh takes minutes. A job whose time ends then was cut
off by the queue, and `Allstop` said "stop requested" for a run that did not stop.

A second fault showed on the way: a run counted as finished when the log ended with "End", also when that line came from
an earlier run in the same log. A solver that could not start after the end time was raised was reported as finished.

## Decision

- `Allrun` removes an old `run.stop` as its first step. From there on a request holds: the watcher looks for it before it
  starts celFoam, and once more after it has written the process number.
- Only what this start of celFoam added to the log can say "End".
- `job.sh` asks again while the run goes on and `run.stop` is missing, so a request made before `Allrun` began is not lost.
  The name of the case folder is one line at its top.

## Consequences

- `tests/celsetup/run_checks.py`, part 6: `Allstop` during the fill, in the foreground and in the background, and a
  solver that dies at once after an earlier run has ended. All three failed before.
- `tests/test_solid_tutorials.sh` stops `clusterRun` at once and after 3 s of a run of about 17 s, then goes on to the end.
- Cases written by an older setup tool keep the old `Allrun`.
- The pages of `clusterRun` named a script `Allstatus` that does not exist; the file is `case/run.status`.
