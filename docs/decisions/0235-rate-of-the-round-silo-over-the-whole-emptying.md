# 0235: The round silo is compared over most of its emptying

Date: 2027-01-01. Status: accepted (chosen by Sia). Follow-up of 0090 and 0223.

## Context

`test_wedge_silo.sh` compares the discharge of a round silo, run as a wedge on 5 mm cells, with its quarter in 3D. The rate was taken while the tank
went from 90 to 70 % of its sand. In just that stretch the flow channel narrows and the rate dips, in the wedge and in the quarter at slightly
different levels. So the number measured the moment of the dip as much as the silo.

An earlier form of the corrections for a bed at rest (0227, 0228) moved this moment: the wedge read 3.6 % below the quarter (limit 3 %). About 100 runs showed
that this was no chance:

| Wedge against the quarter | 90 to 70 % full | 98 to 64 % full | Scatter of one run, 98 to 64 % |
|---|---|---|---|
| Without the corrections, 20 runs | | +0.3 % | 0.8 % |
| With them (that form), 25 runs | -3.6 % | -0.8 % | 0.8 % |

With the final form (0233, 0234) the old stretch gives -2.3 % and passes again. The stretch is changed all the same: one run scatters by 1.2 % or more over the
short stretch, by 0.8 % over the long one.

## Decision

The rate of the 5 mm runs is the sand that leaves between 98 and 64 % of the mass at the opening, divided by the time it takes, in the wedge and in the quarter. Both
limits stay: 10 % by equal area, 3 % by the hydraulic diameter. The value over the old stretch is still printed, not checked. The sector check (1 %) does not change.

## Consequences

- No change of the solver.
- A fault that changes the rate only for a short time in the middle of the emptying shows less than before. The printed old value still shows it.
- Compare discharge rates over most of the emptying, not over a short stretch.
