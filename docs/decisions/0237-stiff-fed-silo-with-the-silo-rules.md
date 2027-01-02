# 0237: The stiff fed silo runs with the rules of the silo cases, and its feed fits its depth

Date: 2027-01-02. Status: accepted (chosen by Sia). Follow-up of 0173, 0185 and 0226.

## Context

`test_fed_silo_stiff.sh` feeds a tank from above with its own outflow and asks that the sand in it stays within 3 %. At 10 MPa it gained 4 to 9 %, in 2.4.0 as in later versions.

## Findings

1. The feed was the outflow of a tank without a feed between 0.50 and 0.25 m of sand, and the fed tank is 0.6 m deep.
2. That would not matter if the outflow did not depend on the depth, as theory says (Beverloo). With the rules of this check it did. Outflow without a feed, kg/s per metre of depth:

| Depth of the sand | 0.60 m | 0.48 m | 0.36 m | 0.30 m |
| --- | --- | --- | --- | --- |
| Rules of the check (mean of 2 to 5 runs) | 74 | 78 | 94 | 96 |
| The same with `yieldShearJump no` alone | | 86 | 92 | 95 |
| The same with `slowFlowJump yes` alone | | 71 | 73 | 73 |
| All rules of the silo cases (the check run) | 85 | 83 | 83 | 84 |

   The formula for a slot, 1.03 rho sqrt(g) (D - 1.4 d)^1.5, gives 82.

The face solver damps every jump in speed with the elastic impedance, also where the sand flows. `slowFlowJump` scales the normal part of it with the speed of the flow (0138). Every silo case
that the setup tool writes has it (0185). The check is older than these rules.

## Decision

From 1 MPa on:

- the check runs with `fullBlend yes`, `fullBlendVoid (0.02 0.2)`, `yieldShearJump no` and `slowFlowJump yes` besides its own rules;
- the run without a feed starts 0.75 m deep. The feed is its mean outflow while it passes 0.63 to 0.57 m;
- a new check 6: in that run the outflow at 0.5 m and at 0.3 m differ by at most 10 %. With the old rules they differ by 23 %;
- one more run, with a feed, keeps the old rules. Mass balance, empty cells and bursts are checked there too, as before.

All earlier limits stay. The soft runs in CI (`test_fed_silo.sh`, 0.1 MPa) do not change.

## Results

`tests/manual/test_fed_silo_stiff.sh` at 10 MPa, all six checks pass, and the limits of the first five are as they were:

| Check | Result | Limit | Before |
| --- | --- | --- | --- |
| Outflow with half the feed and with the matched feed, against none | -2.5 %, +0.2 % | 10 % | |
| Largest change of the sand in the tank with the matched feed | 0.9 % | 3 % | 4 to 9 % |
| Outflow at 0.5 m and at 0.3 m of sand (new) | 83.3 and 84.0 kg/s per metre, +0.7 % | 10 % | +23 % |
| Largest stress, in weights of the column | 4.6; 5.5 in the run with the old rules | 6 | |
| Mass balance | 8e-14 | 1e-10 | |

The 0.9 % is sand that the tank gains in the first 0.2 s, while the flow builds up and the feed is already there in full. After that the sand stays the same to 0.1 %. The run that keeps the
old rules gets the same feed of 85 kg/s per metre, lets out 72 and gains 9 %.

## Consequences

- No change of the solver. Case files with the old rules keep their depth-dependent outflow; `tutorials/LESSONS.md` says which lines to add.
- With the old rules one run of this tank scatters by 8 %, with the silo rules by about 1 %. One run says more now.
