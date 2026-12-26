# 0172: Filling a silo through an inlet

Date: 2026-12-25. WP 3.7c. Reported by Sia: a solid inlet added to the Couto silo gave trouble.

## Context

Decision 0060 added the solid inlet and checked it without settling damping, and in the tutorial
`siloFed`, where the feed starts after the outlet has opened. Both leave out the ordinary use: a
closed silo that is filled from above, with the damping of decision 0020 on. Repeated on a small
silo (diameter 0.4 m) and on the Couto silo, four things went wrong:

1. **The feed did not fall.** The damping divides every velocity by 1 + damping dt each step, so
   free material sinks at g/damping, 0.1 m/s with the usual 100 1/s. The inlet brought material
   at 0.4 m/s: it packed up in the air under the lid, swelled sideways like a mushroom, and
   reached 4.1 kPa there after 0.6 s, more than anywhere in the silo.
2. **A full silo was pressed on without limit.** The inlet face moves in at its speed whatever
   stands in the way. Once the heap reaches the lid the pressure rises by the bulk modulus times
   the volume pushed in: 67 kPa in 0.08 s in the test, where a full column weighs 1.8 kPa.
3. **Material behind the wall.** Our silo meshes reach past the STL wall (three buffer columns).
   With the whole top patch as the inlet the space behind the wall is fed too: 8 % of the feed
   on the Couto mesh, 20 % on the small silo.
4. The setup tool had no inlet for its silo templates, so the patch had to be cut by hand, and a
   patch that was also under `walls` stopped with a message that did not say what to do.

## Decision

1. **Fed material is not damped.** A new field `fed` (written; only with inlets) carries the
   share of a cell's material that came in through an inlet, moved with the mass in the remap.
   The settling damping acts on the rest: `U /= 1 + (1 - fed) damping dt`. Material placed at the
   start still settles quietly. With a `dampingStart` in `controlDict` all material is damped
   from that time on; it is the way to calm a silo after the fill.
2. **Choke feed.** `maxPressure` [Pa] of an inlet (default none): where the material pushes back
   with more than this, the face moves in only as fast as holds the pressure there (acoustic
   characteristic of the cell), down to standing still. The fed mass counts what came in.
3. **Two warnings.** An inlet without `maxPressure` on which the pressure passes the weight of a
   full column of the mesh's height says so once. An inlet whose open area belongs to spaces that
   the walls separate says which share feeds the smaller ones.
4. **Setup tool.** `inletDiameter`, `inletRate` or `inletSpeed`, `inletStart`, `inletEnd` and
   `inletMaxPressure` in the geometry of the templates `conicalHopper` and `flatBottom`. The
   inlet's edge moves to the nearest mesh line and the patch `inlet` is cut out of `top` with
   topoSet and createPatch; the mesh itself does not change.

## Alternatives not taken

- Damping off while an inlet is open: the material placed at the start then keeps its pressure
  waves. On the small silo at 0.2 s its floor stress read 2.6 instead of 2.2 kPa.
- No damping only in free fall (partly filled or stress-free cells): the stream falls, but the
  heap spreads at the damped speed, and a column stood under the inlet.
- Damping the fed material once the feed has ended: the heap stays steeper than without damping
  (10 against 7.8 cm in the middle of the box).
- `maxPressure` on by default: it changes the fed mass, which so far is exact; the warning tells
  the user instead.

## Consequences

- `tests/test_silo_inlet.sh`: 8 checks; the code before this change fails all but the sixth
  (inlet by diameter and kg/s, new in the setup tool). The heap with damping on equals the one without, digit for digit.
- Runs without inlets, and runs whose feed starts after the outlet has opened, do not change.
- New tutorial `solid/coutoHopperFed`.
- A fed heap keeps moving a little on its surface for as long as it is fed, so a silo that is
  filled and then opened should have some 0.2 s between the two, with `dampingStart` if the
  stresses at rest matter.
