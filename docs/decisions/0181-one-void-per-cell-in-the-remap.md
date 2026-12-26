# 0181: A cell has one void, not one per axis

Date: 2026-12-26. Status: accepted. Work package 3.7g.

## Context

The remap treats a partly filled cell as a slab (decision 0021): along each axis the material
lies at one end of the cell and the void at the other. A face the slab leans away from passes the
void first and material only when the swept region is deeper than the void.

A cell that leans along two axes used its void twice, once for each face it left through. With a
void of 1 % and an outflow of 5 % through each of two faces, each face held back 1 % of a cell: 2 %
of material stayed behind for 1 % of room. The remap clipped the fill to 1 and kept the mass, so
the cell became denser than its pressure says. This hit the cells above a coarse outlet, which are
fed from above and from the side and drained downwards and sideways:

- `tutorials/solid/siloDischarge` (10 mm cells, 60 mm outlet, E = 10 MPa): single cells up to 18 %
  too dense above the outlet edges. The surplus was stiff but carried no pressure, and it slowed the
  flow by a fifth.
- A cohesionless block of 10 x 10 cells that moves at an angle through empty cells: +4 % after
  15 cells of travel, +45 % in 2.2.3.

## Decision

After the outflow through each face is known, the void that all faces of a cell hold back together
is limited to the void of the cell. If it is more, every face gives up the same share of it. The new
fill is then at most 1 by construction, and the clip only removes round-off.

Cells mixed with a small cut cell beside an STL wall share one void: the limit applies to the group,
and faces inside the group do not count.

The faces may hold back 1e-9 of a cell more than the void. Voids that small come and go with round-off; moving them made a
run on two processors differ from one by 2e-9 (`tests/test_collapse.sh`, limit 1e-10). The limit sets in gradually from
there: a first form left an excess below 1e-9 and moved all of a larger one, which is a switch that rounding can set.

There is no setting. Code: `eulerianSolidRemap.C`, `remapFreeSurface`.

## Consequences

- `tests/test_void.sh` check 6: the block at an angle keeps its density to 1e-8 and stays free of
  stress, on one and on two processors.
- siloDischarge, flow rate in kg/s per m of depth:

| E | before | now |
| --- | --- | --- |
| 0.1 MPa | 72.2 | 71.7 |
| 1 MPa | 64.5 | 62.8 |
| 10 MPa | 56.0 | 69.2 |

  The largest density error above the outlet drops from 18 % to 0.1 %. The rate no longer falls with
  the stiffness, as it should for a material that hardly compresses.
- Flow rates of all silos change; every tutorial was run again.
- A travelling corner still changes shape in this unsplit slab remap: the block at an angle rounds its
  corners, and its centre is 0.44 cells ahead after 15 cells.
