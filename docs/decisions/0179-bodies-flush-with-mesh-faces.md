# 0179 Bodies whose surface lies in mesh faces are cut from inside the cells (WP 4.2b)

Date: 2026-12-26. Status: accepted.

## Context

The review of all tutorials before release 2.3.0 looked at the raw fields of every run.
In `deformablePad` (a soft pad pressed 35 mm into sand) the sand under the pad became up to
43 % too dense without any stress to match: 1.4 % of the sand's mass was squeezed away. The
same pad as a rigid STL body gave 0.000 %.

The difference was the depth of the body. The setup tool gives a deformable body exactly
the depth of the plane mesh, so its front and back lie in the front and back of the mesh. A
rigid body from the tool is deeper than the mesh. `bodyCells` measures the part of each
mesh face and cell that a body covers. For a face or an edge that lies in the body's own
surface it asked whether the edge's middle is inside the body, which has no answer there.
The covered area of the front and back came out as 0 or 1 instead of the true part, and
through the divergence sum one third of the cell volume was wrong. The pad moved, the volume
did not follow, and the sand paid for the difference.

It is not special to deformable bodies. A box STL with its sides on mesh faces, the most
natural first try, was wrong by up to a quarter of a cell in the cells along its sides:

| New cases in `tests/test_body_cells.sh` | Largest error of a cell's covered part, 2.2.3 | now |
| --- | --- | --- |
| `flush`: front and back in the mesh's front and back | 0.17 | 5e-6 |
| `flushIn`: front and back in mesh faces inside the mesh | 0.23 | 5e-6 |
| `flushNear`: as `flush`, off by the round-off of an STL file | 7e-7, but wall area along the depth | 5e-6 |
| `flushAll`: every side in mesh faces | 0.26 | 2e-16 |

## Decision

1. A triangle lies in the plane of a mesh face when its three corners are within 1e-5 cell
   sizes of it, or within 1e-7 of the body's largest coordinate (an STL file holds seven
   digits).
2. Such a face is measured twice, just inside each of its two cells (2e-5 cell sizes off the
   plane). Each cell uses the value of its own side for its volume. The face is closed where
   the body is on either side.
3. A face with an edge in the plane of the body's surface is measured on a slightly smaller
   outline (4e-5) and scaled up again. Fully covered and fully open faces stay exact.
4. The triangles that lie in a cell's face are left out of the cell's volume sum, because the
   covered area of that face holds them.
5. The end of a body at a cell face, with the body inside the cell, is no wall of that cell.
   It no longer counts as a second wall direction (decision 0143).

Faces and cells without such triangles take the same path as before, to the last digit:
`conicalSilo`, `coutoHopper`, `coutoHopperFed`, `stlSilo`, `stlHopper` and `stripFooting` have
identical cut cells.

## Results

`deformablePad`, to 35 mm:

| | before | now | rigid pad |
| --- | --- | --- | --- |
| Largest excess density under the pad | 43 % | @PADX@ | 0.0 % |
| Force, 2 ms means, at 20 to 30 mm | 22 to 64 N | 36 to 56 N | 44 to 57 N |
| Force, step to step scatter | 1.67 N | 0.20 N | 0.18 N |

Tried and not kept: the wall velocity as the exact volume rate of the surface pieces in each
cell, with the loads on the same pieces, instead of the four sample points of decision 0073.
The excess fell from 0.002 % to 0.000 % of the mass, but the force scattered six times more.

## Consequences

- Runs of 2.2.3 and older with a deformable body from the setup tool, or with an STL body whose
  sides lie in mesh faces, should be repeated.
- A body should still end a little off the mesh lines where it can: a side in a mesh face is
  exact now, but the cells next to a side that crosses mesh lines change size as it moves.
