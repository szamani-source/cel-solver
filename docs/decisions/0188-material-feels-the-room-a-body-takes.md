# 0188: Material feels the room a moving body takes

Date: 2026-12-26. Status: accepted. Work package 3.7i.

## Context

A moving body takes room from the cells it cuts. The strain of the material uses the speed of the wall face at the
start of the step, `dt U.A` (0047, 0053). After the step the body is placed anew and the open volume of each cell is
computed from its shape. Where a flat side of the body crosses the whole cell the two agree. Where a corner of the body
enters or leaves a cell, or the body turns, they do not: the material then fills more than the open volume. The fill was
clipped to 1 and the mass kept, so the material was compressed without feeling it. Each time is small (up to `U dt/h`),
but nothing pushes the surplus out again, and it adds up: 2.6 % too dense after 0.2 s under the tilting block of
`tutorials/solid/fallingBlock`, 2.1 % in 0.2 s beside a box that rocks in sand.

## Decision

Material that would fill `a > 1` times the volume the body leaves it takes `ln a` as an elastic volume strain: its
pressure rises by `K ln a` (`squeeze`, eulerianSolidImmersed.C). The room was really taken, so the pressure is real. A
mixed small cell and its partner do it together. Only cases with moving bodies have it. There is no setting.

This is not `overfillStress` (0133). That one works on what the remap of flowing material overfills by chance, and
pumped pressure into a silo. Since 0181 and 0187 the remap and the strain keep to the volume of the cell, and that
option has nothing left to do.

## Results

| Case | Largest density error before | Now |
| --- | --- | --- |
| `fallingBlock`, under the block | +2.6 % | +0.1 % |
| Box that rocks in sand (`tests/test_gap.sh`, check 3) | 2.1 % | 0.13 % |

The force on the falling block keeps its noise and its mean: 7.384 N at rest (weight 7.393 N), 0.492 N s in the first
20 ms; before 7.375 N and 0.492 N s. The final tilt is 69.5 degrees, before 70.0.
