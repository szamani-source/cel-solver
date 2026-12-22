# 0157: The wall-row stress layer comes with the rounded transition, not with the scheme

Date: 2026-12-22. Corrects the cause given in decision 0156. Work package SC.4.

## Context

Decision 0156 said that the layer of high stress in the cell row at the Couto cone wall is
built into the cell-centred scheme, and opened a second Lagrange step (SC.3) to remove it.
Control runs made after that note show that this cause is wrong.

## What was run

Couto silo, Drucker-Prager with constant friction, wedge, rest to 0.5 s then discharge.
Number = pressure of the wall cell over the next cell along the wall normal, 0.05 s after
the outlet opens, between 0.39 and 0.46 m height (just below the transition at 0.47 m).

| Mesh | Wall | Transition | Lagrange step | Layer |
| --- | --- | --- | --- | --- |
| fitted to the wall, 4 mm (saved fine run) | STL, cut cells | 50 mm rounding | cell-centred | +7 to +14 % |
| fitted to the wall, 12 mm (saved run) | STL, cut cells | 50 mm rounding | cell-centred | +7 to +22 % |
| same, block line on the wall | STL on a mesh line | 50 mm rounding | cell-centred | +12 to +20 % |
| same cells, buffer blocks removed | mesh patch | 50 mm rounding | cell-centred | +11 to +33 % |
| same | mesh patch | 50 mm rounding | staggered (SC.3a) | +5 to +11 %, growing to +19 % at 0.6 s |
| same | mesh patch | sharp (2 mm) | cell-centred | +2 to +3 % |
| fan mesh, 12 mm | mesh patch | sharp | cell-centred | +2 % |
| fan mesh, 12 mm | mesh patch | sharp | staggered | +2 % |

In the two sharp cases the +2 to 3 % is the smooth rise of the stress toward the wall that
all columns show; there is no step at the wall cell. The layer starts at the rounding and
fades down the cone in every rounded case; lower in the cone all cases are smooth. At rest
the rounded and the sharp case look alike. The discharged mass at 0.6 s is the same with
and without the rounding (21.122 and 21.124 kg left of 21.203).

The same by true distance from the wall (kPa, y = 0.44 m, 0.05 s after opening; `prof.py` in
the project files under `reports/wall-row-study/`), with a straight structured mesh cut by
the STL wall added (Sia, 2026-12-22). Start: "ramp" = the validated settling (gravity over
0.1 s, damping 100 1/s); "sudden" = gravity at once, no damping, left out by mistake in the
control runs, which makes the at-rest wall pressures about 45 % too high. Compare rows with
the same start only.

| Run | Transition | Start | 0 to 4 mm | 8 to 12 mm | 32 to 40 mm | First over last |
| --- | --- | --- | --- | --- | --- | --- |
| fitted, STL, 4 mm | rounded | ramp | 27.7 | 24.4 | 22.9 | +21 % |
| fitted, STL, 12 mm | rounded | ramp | 26.6 | 26.4 | 22.0 | +21 % |
| straight mesh, STL cuts the cells, 7 mm | rounded | sudden | 25.1 | 22.4 | 19.9 | +26 % |
| fitted, STL on a mesh line, 12 mm | rounded | sudden | 24.3 | 22.1 | 19.0 | +28 % |
| fitted, mesh patch, 12 mm | rounded | sudden | 23.5 | 22.1 | 18.9 | +24 % |
| fitted, mesh patch, 12 mm | sharp | sudden | 19.5 | 19.2 | 18.9 | +3 % |
| fitted, STL, 12 mm | sharp | sudden | 19.0 | 18.8 | 18.4 | +3 % |

The excess has the same size on every rounded mesh; the mesh sets how wide the band is.

## Decision

1. The cause given in 0156 (a row of a cell-centred scheme can hold a stretch of its own)
   is withdrawn. The layer needs neither the STL wall, nor cut cells, nor the cell-centred
   step. It appears when the wall is rounded with a 50 mm radius at the cylinder-hopper
   transition, on every wall treatment and with both Lagrange steps.
2. The rounding is ours (2026-11-20, decision 0107 setup). The Abaqus model of Ngo et al.
   (2027, Fig. 41) has a sharp junction and a fan mesh in the cone. That paper plots the
   wall-normal contact stress and section averages of the vertical stress, not the hoop or
   along-wall stress, so it neither shows nor excludes a layer in those components. The
   wall-normal stress is smooth in our results too.
3. Mechanism (12 mm, STL wall, ramp start, 0.2 s after opening; `why.py`). At the sharp
   corner the wall cells slow down from about 150 to 125 mm/s and then speed up down the
   cone: they stretch along the wall (+0.47 1/s at y = 0.457 m), which makes room for the
   hoop contraction (-0.15 1/s), and the stress stays moderate. On the rounding they keep
   their speed (149 to 145 mm/s), do not stretch below it (-0.08 1/s), are compacted
   (-0.21 1/s) and the hoop stress rises (38 against 22 kPa). The wall-normal stress is the
   same (21.5 kPa). Further down the rounded case stretches too and the layer fades. All
   cells are at yield, so nothing evens out the hoop stress between neighbours: the band is
   one to two cells wide on both meshes, and its width on a rounded wall is not a result.
4. Not confirmed yet: the sharp transition with the validated settling, and on the 4 mm
   mesh (SC.4).
5. The staggered step (SC.3a, `lagrangeScheme staggered`) stays as an option, off by default.
   It is no longer needed for this layer. SC.3b to SC.3d wait for a reason of their own.

## Consequences

- The in-scheme fixes of 0156 were aimed at the wrong cause; their results table stays valid
  as a record.
- The Couto cases should use the true, sharp transition. The validation numbers at the
  transition (peak 27.7 kPa against 27.5 in Abaqus) were made with the rounding and have to
  be made again before the default changes (SC.4).
