# WP UI.0 to UI.9: case-setup GUI for version 2

State: in progress
Branch: `claude/project-thread-vj6yoq` (thread "Build full case-setup GUI for v2")

## Goal

Any case of the three tutorial categories (solid only, solid-fluid, solid-fluid-
temperature) can be set up, checked, written and run from one GUI, or from the same
YAML file on the command line, without editing a dictionary by hand. Decision 0147.

## Read first

- `docs/decisions/0119-case-setup-tools.md`, `0120`, `0121`, `0122`
- `docs/manual/case-setup.html` (sections gas and thermal: every keyword the new
  sections write), `docs/manual/setup-tool.html`
- `tools/celsetup/schema.py`, `tools/celsetup/case.py`

## Build

- `tools/celsetup/schema.py`: shared sections `gas` and `thermal` beside `material`
  and `run`; `tools/celsetup/case.py` writes the dictionaries and start fields.
- New templates under `tools/celsetup/` (UI.3), run scripts (UI.4), GUI under
  `tools/celsetup/gui/` (UI.5-UI.7).

## Done when

- One test per package; see the UI table in `docs/work-packages.md`.

## Out of scope

- New physics, long runs. The release itself (cut after UI.9 by the coordinator).

## Log

- 2026-12-02: UI.9 done. Manual setup page rewritten for the wizard with three new
  screenshots taken from the running page (a real 0.1 s run for the run panel). Taking
  them showed four small GUI faults (box outlet/inlet missing from the boundaries step,
  default conditions drawn as 'no condition yet', the box borrowing the silo's walls
  text, plot labels overlapping), fixed. Series complete; hand over to the v2 release.

- 2026-12-02: UI.8 done. `celSetup.yaml` in 19 tutorial folders, round trip through the
  GUI server (`tests/test_celsetup_tutorials.sh`): dictionaries match the tutorials' own
  entry by entry, with the exceptions in decision 0147's addendum. The comparison found
  two example errors (damBreak wrote the recommended switches and auto mu2, the tutorial
  has neither; movingBed lacked the inlet endTime), now fixed. Next: UI.9 manual.

- 2026-12-02: UI.7 done. Run panel on the Review step: start or continue, stop,
  progress bar with the time left, a plot of mass in/out/fed per write and the log
  tail; the GUI server reads the log incrementally (restart offsets kept, so the rate
  and time left include restarts). `tests/test_celsetup_monitor.sh`. The run and
  monitor tests' cleanup traps no longer fail under `set -e` when nothing is left to
  kill. Next: UI.8 tutorials round trip.

- 2026-12-02: UI.6 done. `physicsRows()` in app.js edits the gas/thermal text entries
  per patch (parsePV/composePV, parseHeat/composeHeat); `patchList()` now gives every
  template's patches (silo: outlet, bottom, wall, top; hopper: outlet, top, the STL
  wall stays adiabatic and sealed). `openPatches: none` added (all sealed). Next: UI.7.

- 2026-12-02: UI.5 done. `gui/app.js`: STEPS, `visible()` and `requiredNow()` rules,
  physics categories set gas/thermal models; the server's `/api/yaml` gives the review
  file without building the case (a build during a mesh preview waited seconds on the
  GIL). Browser test in Node (`tests/celsetup/wizard_browser.js`, Playwright), skipped
  when Node/Playwright are missing (CI image). Screenshots in
  /mnt/project-files/setup-gui/. Next: UI.6 boundaries panel.

- 2026-12-02: UI.4 done. `case.ALLRUN`/`ALLSTOP` (POSIX sh): prepare (mesh, fill,
  decompose), then a watcher loop around celFoam (background with `--background`).
  A stop before the end time restarts from the latest write; a second failure at the
  same latest time moves that time aside (a write cut short by a kill). The watcher
  only stops on `run.stop` (Allstop) or "End" in the log. Mirroring copies with rsync
  (cp -a without it). mpirun as root needs OMPI_ALLOW_RUN_AS_ROOT (the test sets it;
  not needed on Sia's laptop). Next: UI.5 wizard GUI.

- 2026-12-02: UI.3 done. One new template, `box` (tools/celsetup/box.py), covers
  every box-shaped tutorial: sides take the userMesh conditions
  (`usermesh.parse_boundaries`, now shared), `splitX` splits the floor (dam break air
  under the reservoir), a strip footing is an STL body with a constant velocity. The
  silos and hoppers were already conicalHopper/flatBottom. Material models vonMises
  (sigmaY, H) and linearElastic; phi and d are checked in resolve (granular models;
  d with rules recommended) so the older tests' messages are unchanged; Tresca clay
  (phi 0) writes no sigmaT. blockMesh only for the box (Gmsh adds nothing for a
  rectangle). Next: UI.4 run scripts.

- 2026-12-02: UI.1 and UI.2 done. Shared sections `gas:` and `thermal:` in
  `schema.py` (GAS, THERMAL), written by `case.py` (gas_text, p_field, thermal_text,
  t_field); the fill copies every other 0.orig field and writes 0/T (zone box, voidT in
  empty cells). Patch lists are one text entry each (`top, outlet`, `left=1.7`,
  `wall: h=10 Tinf=350; heater: q=1000`) so the flat GUI form can hold them; UI.6 will
  give them a per-patch panel. Auto open patches skip a patch named as an inflow.
  Tests `test_celsetup_gas.sh`, `test_celsetup_thermal.sh`; older celSetup tests pass
  unchanged. Next: UI.3 case types.

- 2026-12-28: UI.4 follow-up (decision 0201). A stop asked for while `Allrun` still prepares the case is kept,
  and the "End" of an earlier run in the log no longer counts for this one. `run_checks.py` part 6.

- 2026-12-02: UI.0. Plan posted to Sia (table with ETAs), Sia: "proceed with all".
  Next: UI.1 gas section.
