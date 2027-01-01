# 0223 The wedge's rate is the mean of six runs

Date: 2027-01-01. Status: accepted. Follow-up of 0090, 0186 and 0193.

## Context

`tests/test_wedge_silo.sh` compares the discharge of a round silo on the wedge with a 3D quarter of the same tank on 5 mm cells:
Beverloo's C within 10 % by equal area and within 3 % by the hydraulic diameter of the square outlet. With the correction of 0222
the wedge came out 3.1 % low and the test failed. Before, it was 2.5 % low and passed.

## Finding

One run is not a measurement of C to 3 %. The flow out of the silo is chaotic: a small change of the time step gives another
sequence of slips and another mean rate over the 0.55 s of the window. The same wedge at six time steps:

| Courant number | 0.2 | 0.25 | 0.3 | 0.35 | 0.38 | 0.4 | mean | one run scatters by |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rate in 2.4.0 [kg/s] | 3.890 | 4.128 | 4.067 | 4.170 | 4.041 | 4.035 | 4.055 | 2.4 % |
| Rate with 0222 [kg/s] | 4.151 | 4.117 | 4.100 | 4.032 | 4.176 | 4.012 | 4.098 | 1.6 % |

- There is no trend with the time step, so this is scatter and not the error of a finite step that 0214 describes.
- Against the quarter (5.272 kg/s) the single runs lie between -6.0 % and +0.9 %. The test took one of them, at Courant number 0.4,
  and whether it passed was chance in both versions.
- The means are 2.1 % below the quarter in 2.4.0 and 1.0 % below with 0222. The difference of the two versions, 1.1 %, is about as
  large as its own uncertainty (1.2 %): no effect of 0222 on the rate is visible.
- The 3D quarter scatters less: 5.272, 5.274 and 5.321 kg/s at Courant numbers 0.4, 0.35 and 0.3, that is 0.5 %. A likely reason is that its slips
  at different angles average out, while a wedge has one slip for the whole circle. One run of it is enough for a limit of 3 %. Against the mean of the three the
  wedge with 0222 is 1.4 % low.

## Decision

The wedge on 5 mm cells runs at the six time steps of the table and the test compares the mean of their C with the quarter. Both limits stay: 10 % by equal area,
3 % by the hydraulic diameter. All six runs count, none is left out, and the scatter is printed. The check of the sector (1 %, 0214) is made on
10 mm cells at the same time step and does not change.

## Consequences

- No change of the solver.
- The check is sharper: the comparison has an uncertainty of 0.9 % (wedge 0.7 %, quarter 0.5 %), before it was 2 %. A fault that shifts the rate by 3 % can no longer
  hide behind a lucky run.
- The test takes about 3 minutes longer on 4 processors.
- When two discharge rates are compared, differences below 2 to 3 % between single runs mean nothing. Compare means over several time steps.
