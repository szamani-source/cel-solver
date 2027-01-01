# 0229: Gravity comes on over a period of the bed

Date: 2027-01-01. Status: accepted.

## Context

`test_corner_creep.sh` put gravity on a silo of 9.2 m in 0.1 s with a damping of 20 1/s. With 0228 the whole wall, 3 m above the corner too, read
10 % more than the finite elements.

## Finding

A bed of height H on a closed outlet swings with the period 4 H/c, here 0.39 s (c = 95 m/s). Gravity that comes on faster is a blow: the bed goes down too far, yields
sideways, and keeps part of the higher pressure. The damping stops that only above the critical value 2 omega = pi c/H, here 32 1/s. With 0.5 s
the same run lies within 1 to 4 % of the finite elements from the outlet to the top, but for the first row above the corner. In 2.4.0 the 10 %
did not show, because the smear of 0228 took as much away below the corner, where the test compared.

## Decision

- Rule: `gravityRamp` of at least 4 H/c, or a damping above pi c/H. Then `openTime` late enough for the bed to come to rest: about
  the ramp plus 5 times the larger of 2/damping and damping/omega^2.
- The test takes 0.5 s. Its limits are the same or tighter.
- The Couto silo (H 2.5 m, c 130 m/s, period 0.08 s) is not concerned: 0.1 s is enough there. Nor are the tutorials with their damping of 100 1/s.
