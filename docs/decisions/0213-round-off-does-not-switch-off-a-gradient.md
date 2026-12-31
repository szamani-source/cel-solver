# 0213 Round-off does not switch off a gradient in the transport step

Date: 2026-12-30. Work package SC.20.

## Context

`test_surface_drainage` failed with the code of decision 0212: a still layer with pore gas differed between one and two processors by 1.7e-9 of its bottom
pressure, limit 1e-10. The test text explained such differences with the tip of the Mohr-Coulomb cone, "where the solid parts by round-off" (F.9).

Step by step that was not the cause. The two runs agreed to the last digit until one step, in which one cell of a row handed 1.6e-12 more of its mass to the cell above
than its neighbours in the row did. The transport step (remap, 0017) limits the gradient of a cell with one factor for all directions, from the range of all
neighbours. The density of a row was the same but for the last digit (2e-13 of 1450 kg/m3). If the two neighbours in the row are, say, equal and one digit lower, the
limiter sees a slope along the row that would leave the range, and it sets the factor to zero. The gradient along the row is noise, but the one along the height is
real and is lost with it: the cell passes on its mean value instead of the value at its edge. The guard against this compared the noise with the gradient of the cell
(1e-10), so it did not hold where the real gradient is small as well: stiff or lightly loaded material, whose density varies by 1e-6 and less.

Next, the stress did the same with a noise of 1e-10, and 5e-6 Pa came out of 1e-13.

It is older than 0212 (the 0211 code gives up to 9.4e-9 Pa, by the luck of the step sequence) and it was there from the first remap.

## Decision

An extrapolated change of less than 1e-12 of the value of the cell is round-off. It does not constrain the limiter, neither at the faces nor at the swept centroids.
Real differences are far larger: the density changes by 1e-12 for a pressure of a millionth of a pascal in sand of 1 MPa.

## Results

| Largest difference in pressure between 1 and 2 processors, still layer, five step sequences | before | now |
| --- | --- | --- |
| Up to half the drainage time | 1.5e-12 to 6.2e-7 Pa | 1.5e-12 to 2.0e-12 Pa |
| Test `test_surface_drainage`, all four writes | 3.6e-9 of the bottom pressure | 5e-15 |

- `test_surface_drainage` now compares every write with the same limit; it compared the first two and only printed the others.
- `test_remap`, new check H: fields that vary by 1e-7 along y and in the last digits along x, carried along y. The last digits change the result by 1.3e-15; before
  5.4e-9 (limit 1e-13).

## Consequences

- Results change where the noise had decided: by less than the scatter between two runs of a flowing case.
- This explains the still layer only. The collapsing column of the dam break (0133, 0141) parts between one and two processors as before, with gas and without, to the
  same digits up to 0.01 s: there yielding cells at the free face switch, as those notes say.
