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
