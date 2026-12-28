# 0189: Heat of plastic work where the material turns

Date: 2026-12-26. Status: accepted. Work package T.9.

## Context

`plasticHeating` turns a share beta of the plastic work into heat (decision 0136, T.7). The work of a step was taken as
`sigma : (epsP_new - epsP_old)`, with the stored plastic strain before and after the whole Lagrange step. In that step
the stored tensor changes for two reasons: the material yields, and the tensor is turned with the material. Turning does
no work, but it was counted, often with a negative sign. In plain shear or compression from a small strain nothing
showed, and the test of T.7 passed. Beside the edge of the punch in `tutorials/solidFluidThermal/heatedMetalPunch`,
where the metal turns while it carries a large plastic strain, the hottest cell warmed by 0.8 K instead of 34 K.

It was found by comparing the heat of each cell with `beta (sigma_y e + H e^2/2)`, the work that follows from its
equivalent plastic strain `e` alone, and not only the heat of the whole block.

## Decision

The stress update adds up the plastic work itself, `sigma : (e - e_start)` with `e_start` the turned strain just before
yielding (`plasticWork_`, eulerianSolidLagrange.C). Only cases with `plasticHeating` compute it. There is no setting.

In the same place the option `voidPlasticFlow` (off by default) turned the strain history of a cell whose mesh lines are
turned without halving its engineering shears. Corrected.

## Results

`tests/test_plastic_heat.sh`, the punch without hardening and without conduction, 0.4 ms:

| | Before | Now |
| --- | --- | --- |
| Heat of the whole block against the work by hand | -2.2 % | +0.2 % |
| Worst of 170 cells strained by more than 0.1 | -30 % | -0.4 % |
| Most strained cell (by hand 21.25 K) | 15.7 K | 21.2 K |

Cases without `plasticHeating` do not change by a single digit.
