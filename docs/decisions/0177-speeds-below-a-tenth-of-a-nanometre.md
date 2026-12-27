# 0177 Speeds that differ by less than 0.1 nm/s are equal in processor checks

2026-12-26, WP F.11. Chosen by Sia on a decision card (2026-12-26). Narrowed on the same day: decision 0182 removed the
cause, and only `test_fluidisation.sh` still uses the exception (its speeds agree within 0.002 nm/s, 3e-10 of the
largest).

## Context

Three gas checks run a sand bed that hardly moves on 1, 2 and 4 processors and compare the speeds: the venting column
of `test_gas_flow.sh`, the bed before its onset in `test_fluidisation.sh` and the bed before lift in
`test_gas_parallel.sh`. Their limits are shares of the largest speed, 1e-10, 1e-10 and 1e-8.

With decision 0176 they missed those limits, by up to five times. The gas pressure, the gas mass and the check that both
sides of every processor cut hold the same values all passed. The cause is rounding:

- One processor against itself, with only the cells in another order, differs as much: 1.6e-11 m/s, against 3.3e-11
  between 1 and 4 processors.
- The difference appears for a few milliseconds where the top row of the bed touches down (a rounding of the filled
  part by 1e-16 times a stiffness of 1e8 Pa) and falls back to 1e-13 m/s. It does not grow.
- Before 0176 the surface of the bed crept, which made the largest speed five times larger and the limit wider.

## Decision

In these three checks the runs also agree when all speeds agree within `SPEED_FLOOR` = 1e-10 m/s. The limits for pressure,
gas mass and the processor cuts stay. The checks print the difference in m/s.

## Consequences

- A real fault in the exchange between processors still fails: the values on the two sides of a cut are compared
  directly, to 1e-12 (`parallelCheck`).
- Do not use the floor for beds that flow. There the relative limits hold.

## Follow-up, 2026-12-27: validation pack test 2

`tests/validation/gas/fluidOnset` (run by hand) blows gas through the same kind of bed and compares the speeds with a limit of
1e-10 of the largest speed. With 2.3.0 the bed no longer creeps, the largest speed before the onset is 2.1e-4 m/s, and the
speeds on 2 and 4 processors differ by 5e-14 and 8e-14 m/s, 3 and 4e-10 of it. Pressure (1e-13) and gas speed (3e-11) agree.
This check was not part of Sia's choice, so its limit stays and `results.md` shows the miss.
