# 0211: The density of cut wall cells lies on the line of their stress

Date: 2026-12-30. Status: accepted. Completes 0167, as 0210 completes 0168.

## Context

With 0210 the density of the cells follows their pressure in tanks with upright walls. In `tutorials/solid/stlHopper` (STL walls at 60 degrees, soft material of 0.1 MPa)
`tools/density_check.py` still found cells beside the walls that were 1.6 % too dense and up to 2.9 % too light while the material flowed. Rate and stress were right.

## Finding

| stlHopper, mean over 16 writes to 1 s | largest surplus | largest lack |
| --- | --- | --- |
| all defaults of 0210 | 0.89 % | 1.50 % |
| `stressExchange 0` | 0.87 % | 1.41 % |
| `stressJumpVelocity 1` | 0.62 % | 1.50 % |
| `wallLines no` | 0.08 % | 0.17 % |
| version 2.3.0 (no `wallLines` on plane meshes) | 0.08 % | 0.19 % |

`wallLines` (0167) gives a small cut cell and the neighbour it is merged with a stress on a straight line, and the covered cell behind the wall the stress of that line.
The density stayed the same for all of them. The remap reconstructs stress and density in the wall cells from these values. It then took material with the pressure of
one place and the density of another out of the wall cells, and the cells beside them received it. It does not grow without an end, because the flow
carries the cells away. Axisymmetric silos have it since 2.3.0, plane and 3D meshes since 0203.

## Decision

Where a line gives the stress, the same line gives the density, rho = rho_mean exp((p - p_mean)/K):

- the members of a merged group. The mass of the group stays the same, and so does its mass-weighted stress: the denser end counts more, and the line is shifted
  by that second-order amount, else each step would raise the pressure a little;
- the covered cells behind the wall (serial and across processors). They hold no mass; only the reconstruction reads them.

Cases without STL walls or bodies stay the same to the last digit, and so do cases with `wallLines no`.

## Results

| stlHopper | before | now |
| --- | --- | --- |
| Mean of the largest surplus and lack to 1 s | 0.89 %, 1.50 % | 0.09 %, 0.17 % |
| Discharge rate from 0.2 to 0.7 s after the opening | 99.4 kg/s/m | 99.6 kg/s/m |

New test `tests/test_wall_density.sh`: the same hopper to 0.5 s on one and two processors, every full cell within 0.5 % (0.2 to 0.3 % found; before 1.0 % too dense and
1.8 % too light).

## What stays

The last part of the fill, from about 1.1 s after the opening, still has single cells in the moving bed that are up to 1 to 1.5 % too dense or too light. They
lie in the shear bands inside the bed, not at the walls, and only in very soft sand (0.1 MPa); the same hopper at 10 MPa stays at 0.27 %, the
discharging tanks below 0.7 % (0.41, 0.29 and 0.70 % at 0.1, 1 and 10 MPa). Four versions of the solver give the same
picture from 1.3 to 3 s, so neither this change nor 0206 to 0212 made it: largest surplus 1.56 % with the code of 2.3.0, 1.15 % with this note, 1.27 % with
0212 and 1.15 % with 0212 and `stressJumpVelocity 1`; mean over the writes 0.75, 0.66, 0.76 and 0.73 %. Mass is conserved and the rate does not depend on it.
The stress and the density of a cell are carried separately, and in a band where both change from cell to cell the two drift apart. The test
covers the first 0.5 s, where the wall fault showed.
