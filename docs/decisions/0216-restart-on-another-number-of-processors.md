# 0216 A run continues on another number of processors

Date: 2026-12-31. Status: accepted. Completes 0081.

## Context

`tutorials/solid/clusterRun` says that a run can go on with another number of processors: `reconstructPar`, then one processor or a new
`decomposePar`. This was never tested. The silo of `test_restart.sh`, run on two processors to 0.4 s and continued on one, reported
40 % less discharged mass than the run without a stop, and on three processors 40 % more.

## Finding

Every processor writes its own `uniform/eulerianSolid`: its share of the discharged, fed and lost mass and the velocities of
its wall faces. `reconstructPar` keeps the file of processor 0, and `decomposePar` gives the same file to every
processor. So the shares of the others were lost, or one share was counted several times, and the wall velocities were those of other faces.
The material itself was right: only the counters, and the friction of the first step. The pore gas took the pressures of the step before the
last from other cells for its first guess, which the solver corrects.

## Decision

- The state says which part of how many it belongs to. If every processor reads its own, all is as before, digit for digit.
- Sums are written beside the shares (`dischargedSum` and so on). With other parts the first processor takes the sum and the
  others start from zero.
- The wall velocities are also written as a field, `wallVelocity`, which both tools cut and join like every other. Only with
  `flowImpedance`, which uses them.
- The gas leaves its list out with other parts. Bodies and the heat balance were right: every processor holds them whole.
- States of older versions are read as before.

`test_restart.sh` has the new case `parts`: from two processors to one and to three.

## Consequences

- After the change the continued runs agree with the run without a stop to 1e-15. With gas and with heat (checked by hand on
  `airImpededHopper` and `hotSiloDischarge`) to 1e-9.
- One more small file, `wallVelocity`, in each written time of a run with `flowImpedance`.
- A run of 2.3.0 that was continued on another number of processors has the right fields and a wrong discharged mass: take the
  mass from the tank, total before minus total after.
