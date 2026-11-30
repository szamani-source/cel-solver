# 0144 Couto silo: nonlocal term off, constant friction as the reference setup

Date: 2026-11-29. Status: accepted (Sia, 2026-11-29).

## Context

The Couto silo runs of decision 0117 (mu(I), `flowImpedance`, nonlocal fluidity
`nonlocalA 0.48`) show a notch in the wall normal stress 50 to 80 mm above the
cylinder-hopper transition as the outlet opens: 3.5 to 3.7 kPa at 0.52 m, 0.05 s after
opening. Abaqus CEL (Ngo et al., CMAME 464, 2027, Fig. 42) gives about 7 kPa there with
no notch, local and nonlocal alike, and Couto's GA1 maxima in discharge (7.14 to
8.23 kPa at 0.575 m) do not fit a notch either. The STL wall corrections of decisions
0142 and 0143 did not move it (the Couto transition is rounded).

Tests on the standard tutorial mesh (7,584 cells, 12 mm rows in the hopper), all with
decisions 0142 and 0143 in:

1. Restarts from one 0.5 s state, wall stress at 0.505 / 0.535 m, 0.05 s after opening
   (kPa): mu(I) only 5.4 / 5.2; plus `flowImpedance` 5.7 / 4.8; plus `nonlocalA`
   3.9 / 3.6; plus both 3.7 / 3.5 (the full setup). The nonlocal term makes the notch.
   With it the mobilised friction angle of the cells entering the hopper is 34 to 38 deg,
   above the 30.2 deg static angle, so the active wall pressure there is lower.
2. Full runs to 1.5 s (pressures in kPa):

| | Couto | DP constant | MC constant | MC mu(I), no nonlocal | MC full (0117) |
| --- | --- | --- | --- | --- | --- |
| Discharge rate (kg/s) | Beverloo 110-131 | 113.0 | 111.8 | 123.2 | 119.3 |
| Wall at 0.52 m, 0.05 s after opening | about 7 (Abaqus) | 5.95 | 5.0 | 4.75 | 3.6 |
| GA0 at rest | 8.61-9.61 | 11.89 | 12.47 | 12.43 | 12.42 |
| GA0 discharge maximum | 18.65-24.77 | 24.33 | 25.88 | 25.20 | 30.21 |
| GA1 discharge maximum | 7.14-8.23 | 7.59 | 6.72 | 6.10 | 5.25 |
| GA2 discharge maximum | 5.81-6.45 | 5.94 | 4.97 | 5.06 | 5.18 |
| Checks failed | | 2 | 4 | 4 | 4 |

   "Constant" is the friction angle phi with no rate term (no `mu2`; `flowImpedance` and
   `nonlocalA` both need mu(I), so they are off too).

Whether the nonlocal overshoot is the law's own rate strengthening or the fluidity
field lagging on 12 mm cells (cooperative length about 12 mm, decision 0115) is not
settled.

## Decision

1. `tutorials/solid/coutoHopper/Allrun` takes a third argument: `constant` (default),
   `rate` (mu(I) and `flowImpedance`) or `nonlocal` (the setup of decision 0117, kept so
   the celFoam 1.0 numbers can be reproduced).
2. The manual's recommended settings for silos and hoppers no longer add `nonlocalA`;
   Drucker-Prager with constant friction is named as the reference for wall pressures.
3. The solver is unchanged: `nonlocalA` was and stays off unless a case sets it.
   The nonlocal law itself (decision 0111) and its tests are untouched.

## Consequences

- The fine-mesh numbers and figures of the tutorial and of the manual's Validation
  page are the `nonlocal` runs of 2026-11-23 and are labelled so.
- Fine mesh, Drucker-Prager, constant friction (2026-11-30, 7.8 h on 4 cores):
  119.8 kg/s; wall at 0.52 to 0.56 m at opening 6.3 to 6.8 kPa, no notch; discharge
  maxima GA0 22.16, GA1 7.45, GA2 5.85 kPa, all inside Couto's ranges; GA0 at rest
  12.52 (+30 %); 2 checks failed (GA0 at rest, GA2 discharge mean 4.93). The at-rest
  dip above the transition remains on the fine mesh (4.4 kPa at 0.54 m, 5.1 at 0.70 m).
- Still open with every option: GA0 at rest 24 to 30 % above the measured range
  (gravity-on start, decision 0117); the level at opening is 6 kPa against about 7 in
  Abaqus; Mohr-Coulomb is 1 to 2 kPa low at GA1 and GA2 in discharge; a shallow dip in
  the at-rest profile near 0.6 m follows the row height of the cylinder mesh (it is
  absent with 40 mm rows) and lies inside Couto's measured GA1 and GA2 ranges on the
  standard mesh.
- `tests/stlrest/flat_silo.py`, `tests/hopper/run_final_4mm.sh` and the restart test
  keep `nonlocalA`: their limits were measured with it.
