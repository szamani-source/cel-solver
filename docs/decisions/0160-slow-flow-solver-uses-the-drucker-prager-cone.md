# 0160 The slow-flow face solver checks the Drucker-Prager cone itself (WP SC.8)

Date: 2026-12-23. Status: accepted; the options stay opt-in.

## Context

The plane wedge hopper of Ngo et al. (2027, Fig. 34) discharges at 1.2 falling to 1.1 kg/s
in Abaqus CEL and at 0.45 kg/s in celFoam with the default face solver (780 cells). Only one
input was changed at a time: the rate falls with the elastic modulus (1.06, 0.82, 0.45 kg/s
at 0.1, 1, 10.674 MPa). Slow granular flow should hardly depend on it, but the damping of the
acoustic face solver grows with rho c, so the damping holds the flow back.

`yieldShearJump no` and `slowFlowJump yes` (decisions 0137, 0138) remove that damping between
yielding cells, but did nothing here (0.47 kg/s). They tested yielding against the
Mohr-Coulomb surface of the same phi. A Drucker-Prager material flows on its own cone, which
lies inside that surface for most stress states, so flowing cells were not recognised.

## Decision

`constitutiveModel::strengthRatio` gives the shear stress over the strength on the model's
own surface (Drucker-Prager: sqrt(J2)/(xi c - eta p), with the cohesion curve). A cell yields
when it is above 1 - 0.03. Models without it (Mohr-Coulomb) keep the check of 0137.

## Consequences

Steady rate of the hopper [kg/s], paper inputs, K = 1 instead of 0.95:

| Face solver | 1 MPa | 10.674 MPa |
| --- | --- | --- |
| Default | 0.82 | 0.45 |
| yieldShearJump no, slowFlowJump yes, this check | not run | 0.86 |
| The same with linearWalls yes (0158) | 1.11 | 1.00 |

- 10 % dependence on E is left on this mesh, 25 % on the coarse mesh of the test. It is not
  the stress caps, nor `slowFlowMin`. Its source is not known.
- `tests/test_flow_stiffness.sh`: rate at 10.674 over 1 MPa at least 0.70 with the options,
  and at most 0.50 with the default solver (control).
- Changes Drucker-Prager runs that use `yieldShearJump no`; defaults are unchanged.
- Conical silo of the same paper (12 mm mesh, sharp transition, restarted at the opening from a
  resting state without strength), mass flow in kg/s:

  | Dilation, strength | Time after opening | celFoam | Paper |
  | --- | --- | --- | --- |
  | 1 degree, 100 Pa | 0.4 s | 129 | 131 |
  | 1 degree, none (not the paper's input) | 0.4 s | 135 | 131 |
  | 5 degrees, 100 Pa | 0.5 s | 114 | about 126 |

  The default solver gives 116 at 1 degree without strength. Peak wall-normal stress 0.05 s after
  opening: 27.8 kPa (1 degree) and 28.0 (5 degrees) against 27.3 (5 degrees). Just above the
  corner, at 0.50 m, it is 5.2 and 6.0 against 9.9 kPa. The low flow at 5 degrees is open.

  Outlet speed and density at 5 degrees against Fig. 44a, b, 0.6 s after opening: 745 against
  728 kg/m3 and 1.54 against 1.75 m/s. In Abaqus the outlet is 9 % faster at 5 degrees than at 1
  degree; here it is 2 to 3 % slower and the material above is held back instead (volume flow in
  the cylinder 13 to 20 % lower). Not the cause: ten times softer grains (116 against 116 kg/s
  at 0.34 s, so no damping is left in this case), the 20 mm outlet spout (8 % lower without it,
  at 0.18 s), and counting cells at the tip of the cone as yielding (no change to 0.1 s; not
  kept).

  Two seconds of flow with E = 1 MPa (same mass flow within about 1 % as 10.674 MPa from 0.3 to
  0.4 s): outlet density 740, 709, 681 kg/m3 at 0.5, 1, 2 s against 737, 706, 676 in the paper;
  outlet speed steady at 1.57 m/s against 1.78; mass flow 104 against 115 kg/s at 2 s. Without
  strength 121 against 116 kg/s at 0.34 s (paper about 127), so the unpublished strength table
  can explain up to about half of the gap.
- The stress layer at a rounded transition (0157, 0158) stays: 12 mm, 0.1 s after opening, wall
  cell over next cell in pressure at y = 0.445 m +19 % (default solver +11 %).

## Flat-bottomed bin and the rows above the outlet (2026-12-23)

Bin of Fig. 35 (local model, 7 mm, 5 mm slice, rates scaled to 0.142 m): 2.5 kg/s with the
default solver, 7.3 falling to 4.6 with the options above. Changing one input at a time:

- No or little effect: no cohesion, no dilation (+9 %), a 3 times smaller step, the scaling on
  every face instead of only between yielding cells, the same scaling at walls and symmetry
  planes, `slowFlowMin` 0.001. The forces on the column above the outlet balance, so no
  hidden numerical force is left.
- Effect: ten times softer grains give 8.8 kg/s. The lowest five rows above the outlet run
  mostly at first order (the outlet row always, the others when dilation leaves a small void).
  There the pressure alternated from row to row; rows in tension dilated to 620 kg/m3.
- `fullBlendVoid (0.02 0.2)` instead of (1e-4 1e-2) keeps cells with up to 2 % void at second
  order: the alternation mostly goes, the density stays near 850 kg/m3 and the rate holds at
  7.3 to 7.8 kg/s for 0.8 s. Wedge hopper: 1.04 kg/s (1.00 before), 1.13 at 1 MPa.

Wedge hopper with K = 0.95 approximated by a 2.6 % lower strength (plane strain): 1.09 kg/s on
780 cells against 1.2 falling to 1.1. Without strength (K = 1) it is 1.20, so the unpublished
strength table of the paper matters for all these comparisons.

Use the four entries together for slow Drucker-Prager flow:
`yieldShearJump no; slowFlowJump yes; linearWalls yes; fullBlendVoid (0.02 0.2);`

Outlet mesh and Fig. 39 (local model). The profiles show the speed |v|, including its horizontal
part; with the downward share of our runs (0.77 to 0.85) they carry about 8 to 9.5 kg/s. Values
0.25 s after opening, four entries on, peak |v| at 80 and 120 mm above the outlet:

| Bin, 7 mm | kg/s | m/s |
| --- | --- | --- |
| Paper (later in the discharge) | about 8 to 9.5 | 0.56-0.61 / 0.36-0.41 |
| 5 mm outlet cells, E 10.674 MPa | 7.3 to 7.8 | 0.47 / 0.29 |
| 2.5 mm outlet cells, 3.5 mm high up to 0.147 m, E 10.674 MPa | 8.5 | 0.50 / 0.33 |
| The same mesh, E 1 MPa | 10.0 | 0.59 / 0.40 |
| 5 mm outlet cells, E 1 MPa | 8.9 | 0.46 / 0.34 |

Shape and width of the flowing zone match. About 15 % dependence on E is left: open. Just
above the outlet only 40 % of the cells count as yielding at 10.674 MPa (99 % at 1 MPa), but
widening the band from 0.03 to 0.15 raises the flow by only 1 % (not kept).
With E = 1 MPa the rate 0.45 s after opening is 9.5, 9.6 and 9.6 kg/s on 7, 6 and 5 mm. With wall
friction 0.35 at the paper's time (t = 3.85 s) the profiles follow Fig. 40, standing zones at the
walls included: peak 0.74 and 0.70 m/s at 80 mm on 7 and 5 mm (paper 0.76 and 0.64 at 4.95 s),
0.36 and 0.38 at 180 mm (paper 0.33 and 0.39). With friction 0.2 on 7 mm the peaks are 0.64 and
0.45 m/s at 80 and 120 mm (paper 0.61 and 0.41). At t = 2.5 s the material at the wall was still
sliding, so compare at the paper's time only.
At E = 10.674 MPa, friction 0.35 (7 mm, t = 3.85 s) flows at a steady 8.5 kg/s against 10.0 at
1 MPa; peak 0.66 and 0.31 m/s at 80 and 180 mm. The standing zones are incomplete there: 0.11 m/s
at 200 mm from the centre, 180 mm above the outlet, where the paper has zero. Open together
with the 15 % dependence on E.

Tension above the outlet is not the source of that dependence. With strength, the lowest 20 mm sit
at the tensile limit (-94 Pa) at 10.674 MPa and in compression at 1 MPa. Without strength, the gap
stays (friction 0.35, 0.25 s after opening): 10.1 against 12.1 kg/s (16 % lower), with strength
9.5 against 11.0 (14 % lower). The pressure scatters about twice as much from cell to cell there
in the stiff run; whether that slows the flow is not tested.

Fig. 36 (17 to 19 kg/s) is about twice what Fig. 39 carries and would empty the 60.8 kg bin by
4.5 s, while Fig. 39 shows flow at 4.95 s. It is not used as a reference.

## The entries belong together, with `fullBlend yes` (2026-12-25)

`fullBlendVoid` acts only with `fullBlend yes`, which all runs above had. So the full set is
`yieldShearJump no; slowFlowJump yes; linearWalls yes; fullBlend yes; fullBlendVoid (0.02 0.2);`

`tutorials/solid/stlSilo` (10 mm cells, Mohr-Coulomb, no `fullBlend` as shipped), mean rate from
0.6 to 1.2 s in kg/s per metre. Its STL walls cut the outlet cells; the outlet is 6 cells wide.

| Options | E = 0.1 MPa | E = 10 MPa |
| --- | --- | --- |
| None | 68 | 69 |
| `yieldShearJump no` | 72 | 68 |
| `linearWalls yes` | 65 | not run |
| `fullBlend yes; fullBlendVoid (0.02 0.2)` | 80 | not run |
| `yieldShearJump no; slowFlowJump yes` | 80 | 199, unstable |
| The full set | 88 | 50 |

- `slowFlowJump` without `fullBlend` is unstable at full stiffness: after opening, the walls carry
  up to 110 N each, with 41 N of material in the tank. The manual says so.
- With the full set the run is steady, but at full stiffness its rate is 28 % below the default.
  The body-fitted `siloDischarge` does not show this (73 for 60). As Beverloo constant
  C = rate/(rho sqrt(g) D^1.5): 0.60 against 0.83, and 0.88 for `siloDischarge`.
- Saved fields, mean of 0.6 to 1.2 s: by default the column above the outlet is loose (about
  1,000 kg/m3, uneven from row to row); with the full set it stays near 1,800 kg/m3 and narrows
  smoothly to 4 or 5 of the 6 outlet cells. The outlet edges cut their cells to 25 and 75 %, and
  these hardly move. Half a cell less on each side would explain the lower rate
  ((5/6)^1.5 = 0.76). This is a reading, not tested on a finer mesh.

**After decision 0191 (2026-12-26).** The dependence on E in the bin is nearly gone. The tutorial `flatBottomedBin` (7 mm
cells) gives 8.84 kg/s at 1 MPa and 8.34 at 10.674 MPa (-6 %, it was -17 %). Peak speeds 80 and 120 mm above the outlet:
0.610 / 0.415 m/s at 1 MPa and 0.582 / 0.427 at 10.674 MPa, against 0.613 / 0.406 in the paper. The cause was the predicted
stress of yielding cells, which ignored their strength and grew with E.

Update 2026-12-28, with the solver of 2.3.0 (decisions 0180 to 0191): the conical silo at 5 degrees
flows 3 to 5 % slower than in Abaqus up to 0.4 s after opening (122 against 128 kg/s), the wedge
hopper gives 0.60 kg/s without the slow-flow options and 1.10 with them (Abaqus 1.18 at the end).
