# 0192: The fluidised dam break runs on published values

Date: 2026-12-26. Status: accepted. Work package 3.7j (follow-up of 0191). Replaces the calibration in 0133 (F.8k).

## Context

The tutorial `fluidisedDamBreak` had a floor friction of 22 degrees and a pore pressure diffusivity of 0.11 m2/s, the value of
a rigid packing. The floor was not a measured one: Gueugneau et al. (2017) measured 19 degrees for these beads. With 19 degrees the
dry column ran 3.27 column heights on 5 mm cells, 26 % too far, so 22 degrees were chosen in WP F.8k, which gave 2.73.

Decision 0191 found why: a floor nearly as rough as the grains hardly slowed the layer that slides on it. With that cured the
22 degrees stop the flow too early, and the reason for them is gone.

## Decision

The tutorial, the setup tool's example and the manual test use what is published for these experiments:

| | Before | Now | Source |
| --- | --- | --- | --- |
| Floor friction | 22 deg (adjusted) | 19 deg | measured, Gueugneau et al. 2017 |
| Pore pressure diffusivity | 0.11 m2/s (rigid packing) | 0.015 m2/s | fitted to these experiments by Aravena et al. 2021 with their own solver; the measured value is of the order of 0.01 (Roche 2012, quoted by Gueugneau et al.) |

Neither was adjusted with celFoam. The limits of the test stay (20 % on run-out and front speed).

## Result

5 mm cells:

| | Before | Now | Reference |
| --- | --- | --- | --- |
| Run-out, fluidised | 6.24 h0 | 5.42 h0 | 5.5 to 6 (Roche et al. 2008) |
| Front speed | 2.26 m/s (-19.5 %) | 2.64 m/s (-5.8 %) | 2.80 m/s |
| Run-out, dry | 2.73 h0 | 2.77 h0 | 2.63 (Breard et al. 2019) |

A thin sheet, 7 % of the material and one or two cells thick, still runs past the measured run-out to the end wall of the
channel.

On 10 mm cells the thin sheet at the front breaks up early: run-out 3.9 h0 and front 17 % slow, while 95 % of the material lies
within 6.4 h0. So 10 mm cells are for a first look, 5 mm for a comparison.

## Consequences

- A parameter chosen to make one result fit can hide a fault of the solver. When a measured value gives a worse result than an
  adjusted one, look for the reason first (LESSONS.md).
- `tests/gas/collapse_cases.py` keeps 22 degrees and 0.11 m2/s for the tests that compare one run with another (turned mesh, restart,
  drainage, friction only, mesh convergence): their results do not depend on which floor is right.
