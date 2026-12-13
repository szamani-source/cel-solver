# 0152: Isolated slivers that cannot move are inert (the glibc 2.34 cluster failures)

Date: 2026-12-13. Thread "Diagnose celFoam 2.2.3 cluster issue".

## Context

On Sia's Rocky 9.8 cluster (glibc 2.34) three tests failed natively and passed in the
Ubuntu image (glibc 2.39): `test_inlet` (largest speed at rest 7.08 m/s against
0.0102), `test_deformable_push` (steel footing density 1.0322 rho0, mean force -4.88 %)
and `test_mpi_bodies` (drop: 2 processors - serial 0.561 mm against 0.185).

Root cause, proven with this repository's Ubuntu 24.04 build by swapping maths functions
in with an `LD_PRELOAD` shim taken from glibc-2.34-283.el9_8, the cluster's exact
release (evidence in the project files, `cluster-2.2.3/root-cause-evidence.md`):

- Of all libm functions only `hypot` differs between the two releases in practice (12.6 %
  of 2 million inputs, by one unit in the last place; glibc 2.35 rewrote it). `atan`
  differs on 2 of 2 million inputs and changes no test.
- Every `hypot` call comes from OpenFOAM's `cubicEqn::roots()`, called by
  `principal()` (the principal stresses, every cell, every step).
- With only the 2.34 `hypot` swapped in, all three failures reproduce to every printed
  digit.

How the last bit became a failure differs per test:

1. `test_inlet`: a knife-edge in the remap. Face fluxes at or below 1e-9 of a cell are
   dropped (decision 0021: round-off velocities must not seed dust), but only cells
   below alpha 1e-9 become inert dust. A sliver between 1e-9 and about 1e-9/Courant
   could not leave its cell yet kept its velocity. One that was also alone (no material
   in any face neighbour) had no face forces, only gravity, and ran away in place: alpha
   7.2e-9 at 7.08 m/s. The last bit decided which sliver ended up there.
2. `test_deformable_push` and `test_mpi_bodies`: no single switch. The runs part at
   round-off level when the body meets the material and the difference grows
   exponentially (drop: 1e-12 at t = 0.040 s, about x1000 per 100 steps). With the
   same libm, nudging maxCo by 1e-12 gives (8 runs each, 2026-12-13): steel footing
   density 1.0073 to 1.0510 rho0 (2 of 8 above the 1.02 limit), rigid 1.0069 to
   1.0177, mean force -3.17 to +0.56 %; dropped block final height spread 0.50 mm
   (the check allows 0.2 mm between 2 processors and serial). The cluster drew another
   sample from the same spread.

## Decision

In the remap, a donor that has outflow through a face whose flux falls at or below the
floor, passes nothing on through any face, and has no material in any face neighbour
(alpha_L at most 1e-12, neighbours across processor faces included) is made inert like
dust: no velocity, no stress; its mass and fill are kept. Alone, it has no face forces
that could hold or move it, only gravity. The done-when test is
`tests/test_isolated_sliver.sh`: one cell at alpha 5e-9 in an empty box under gravity
stays at rest (before: 1.47 m/s by 0.15 s) with its mass kept exactly.

Tried and dropped (each broke `test_angled_free_surface`, lean left: front 0.42 to
0.44 m against 0.28 m, Cartesian 0.255 m):

- keeping fluxes that are more than 1e-4 of a small donor (the sliver moves on). It
  also made the footing and drop pass on both libms, but by luck of the draw;
- holding every stuck sliver, not only alone ones: slivers next to material take part
  in the collapse front on leaning cells.

The footing and drop checks are not changed here: how to judge them against the
measured spread is Sia's decision.

## Consequences

| Test | Before (2.39 / 2.34 hypot) | After (2.39 / 2.34 hypot) |
| --- | --- | --- |
| inlet, largest speed at 1.2 s | 0.0102 / 7.08 m/s | 0.0095 / 0.0116 m/s |
| inlet, deposit density | +0.82 / +0.84 % | +0.87 / +0.67 % (limit 1 %) |
| angled collapse lean left, front | 0.282 m | 0.282 m |
| footing, drop | fail on 2.34 | unchanged (no alone slivers) |

- Mass is untouched (mass balance 1e-14 in test_inlet).
- The inlet's deposit density moved within 0.46 to 0.94 % across the variants tried,
  against a 1 % limit: it is also a sensitive check.
