# 0208: A choke feed can be pushed back

Date: 2026-12-30. Status: accepted. Changes item 2 of 0172.

## Context

An inlet with `maxPressure` (decision 0172) moves in only as fast as keeps the pressure at its limit, "down to standing still". With the
step of 0206 and 0207 check 4 of `tests/test_silo_inlet.sh` (a full, closed box under an inlet that pushes at 0.1 m/s, limit 1000 Pa)
read 1113 Pa under the inlet; allowed are 1100. Version 2.3.0 read 1064.

## Finding

The inlet was a one-way valve. A face that may move in but not out follows every small pressure wave: in the trough it lets material in, at
the crest it stands as a wall. So the pressure under it is pumped up, and nothing takes it away again. On 5 mm cells the first wave
alone left up to 1.3 times the limit on the middle of the inlet, in every version. Up to 2.3.0 the false drift of the stress
(0206) then leaked it away until the material pressed with exactly the limit. Without that drift it stays: 1.09 times the limit on
10 mm cells after 0.08 s and rising to 1.17, 1.25 times on 5 mm cells.

So the check was right, and the old result was right for a wrong reason.

## Decision

Where the material presses with more than `maxPressure`, the normal traction of the inlet face is the limit, whichever way the face then
moves. If the material presses harder it pushes the feed back: it leaves the domain through the inlet, as into a feed pipe in which a column
stands with that pressure. What goes back is taken off the fed mass (`charged`), it is not counted as discharged.

An inlet without `maxPressure` does not change. No tutorial uses the option.

## Results

Full box, limit 1000 Pa; a cell centre lies half a cell deeper than the inlet, so 1088 Pa is expected in the first 10 mm:

| | first 10 mm, 0.08 s | largest at a face of the inlet, 0.3 s |
| --- | --- | --- |
| 10 mm cells, before | 1113 Pa | 1160 Pa |
| 10 mm cells, now | 1072 Pa | 1034 Pa |
| 5 mm cells, before | 1234 Pa | 1274 Pa |
| 5 mm cells, now | 1069 Pa | 1044 Pa |

Mass in the box = mass at the start + fed mass to 1e-14. Check 4 now also runs on 5 mm cells, for 0.3 s, and looks at each face of the inlet.

## Alternatives not taken

- Keep the lasting part of the stress-jump velocity in the cells at an inlet: brings the false drift back just where it hides the fault.
- Limit the mean pressure of the patch instead of that of each face: the faces still ratchet against each other.
