# 0203: The wall rules of 2.3.0 on plane and 3D meshes

Date: 2026-12-28. Status: accepted; Sia chose on for plane meshes too (2026-12-28,
card in the thread "Test new wall rules in 3D hoppers"), knowing four plane checks stay failed. Work package SC.18 (follow-up of 0167, 0168 and 0170).

## Context

In version 2.3.0 two of the wall rules were on by default only on second-order axisymmetric wedge meshes,
because no other case had been compared: `wallLines` (stress on straight lines in the cells at STL walls and
in merged groups of small cut cells, decision 0167) and `stressExchange 0.05` (exchange of the alternating
part of the stress along the faces, decision 0168). The third rule, one wall face at hopper corners under 60
degrees (decision 0170), was already on everywhere.

The test of 0167, `tests/manual/test_cut_wall_alignment.sh`, was repeated on a plane mesh and on a 3D
quarter of the round silo: `tests/manual/test_wall_rules_plane_3d.sh` (`tests/alignment/plane_3d_checks.py`).
Same small silo (half width or radius 0.2 m, outlet 0.08 m, Couto material, sharp corner), 0.1 s settling,
0.1 s discharge, stresses as single moments at 0.05 s and as means of 20 outputs from 0.081 to 0.1 s after
the opening (the stress waves move every stress by a third with a period of 15 ms).

The plane run brought out a third wedge-only rule: on a wedge the stress at mesh side walls (wall patches
across gravity) is extrapolated from the cell to the wall (decision 0061, item 2). On a plane mesh the wall
face took the cell value, and the first four columns at a mesh-boundary wall carried a smooth excess of
vertical stress, +7 % in the wall column 150 mm above the corner, while the same wall as an STL wall was flat.

## Decision

On every mesh with the second-order cell-centred step:

- `wallLines yes` (was: wedge meshes only);
- `stressExchange 0.05` (was: wedge meshes only; still 0 with `lagrangeScheme staggered`);
- new switch `wallPatchExtrapolation`, default yes: the stress at mesh side walls is extrapolated as on the
  wedge (was: wedge meshes only, not switchable). Symmetry planes are left alone off the wedge: they mirror
  the cell. On the wedge nothing changes, bit for bit.

Two cases the silo runs did not cover keep the 2.3.0 setting on plane and 3D meshes unless the switch is
given in `materialProperties` (found by the two-processor checks of the gas tests):

- without gravity, no stress extrapolation at mesh walls: no face is then a side wall, so every wall and
  load patch would be extrapolated. In the 1-cell consolidation column of `tests/test_consolidation.sh` that
  made the column move about five times slower (largest speed 8e-6 against 4e-5 m/s), a change of the
  physics nobody had checked; the gap from 1 to 2 processors stayed round-off (1.5e-15 m/s) but read
  1.6e-10 of the smaller speed against the 1e-10 limit.
- with pore gas, no stress exchange. At the top of the bed of `tests/test_fluidisation.sh` the cells of the
  first void row (open fraction 3e-4) carry about 9 Pa; at 0.093 s, below the onset, some of them drop to
  zero within one write. With the exchange the drop occurs, without it not by 0.15 s. Which cells drop
  depends on differences of 1e-9 (in serial the case loses its mirror symmetry), so 2 processors ended
  0.46 m/s apart from serial in those cells against 8e-9 without the exchange. Skipping the exchange at the
  edge of the bed did not prevent the drop. That threshold in near-empty cells is the fault; it is not
  fixed here.

Each can be switched off in `constant/materialProperties` (`wallLines no;`, `stressExchange 0;`,
`wallPatchExtrapolation no;`), which gives the plane and 3D scheme of 2.3.0.

## Evidence

Plane hopper, 4 mm cells at the wall, four walls (mesh boundary; STL on a mesh line; STL with the wall cells
48 % open, merged; STL 10 mm inside, wall cells 52 % open). Checks of `test_cut_wall_alignment.sh`, limits
unchanged: wall columns within 5 % of columns 3 to 5 at two heights, corner within 15 % of the mesh-boundary
wall, discharge within 1.5 % / 3 %.

| Plane hopper | checks failed | worst wall column (mean) | worst corner (mean) | discharge spread at 0.1 s |
|---|---|---|---|---|
| rules off (2.3.0) | 17 of 32 | +23 % (48 % open), +14 % (mesh wall) | +18 % | 0.5 % |
| `wallLines`, `stressExchange` | 3 of 32 | +7 % (mesh wall), STL walls within 3 % | +10 % | 0.3 % |
| all three rules | 4 of 32 | +5 % (48 % open, 74 mm above the corner) | -13 % | 0.6 % |
| wedge, 2.3.0 defaults (reference) | 0 of 32 | | | |

With all three rules the mesh-boundary wall reads 1.38 1.38 1.38 1.38 kPa in its first columns 150 mm above
the corner, as the STL walls (1.38, 1.38, 1.41). What fails with all three rules:

- two corner checks at the single moment 0.05 s (+42 % and +40 %). The corner ratio swings between 1.0 and
  1.9 from one output to the next in the plane runs (1.1 to 1.6 on the wedge), and two runs of the same
  mesh-boundary wall that differ only in the side-wall extrapolation differ by up to 40 % at one moment and
  by 3 % in the mean. A single moment cannot tell the wall positions apart in plane flow;
- the wall with 48 % open cells at 0.26 m (74 mm above the corner): +7 % at 0.05 s and +5 % in the mean,
  on a smooth profile (2.27 2.23 2.19 2.15 2.13 kPa from the wall inward), +3 % in the run without the
  side-wall extrapolation. It lies at the limit, not past a jump.

3D quarter on cubic cells of 9.76 mm (20.5 cells per radius), the STL cylinder cutting the wall cells at every
fraction round the circumference; reference: the axisymmetric wedge on the same cells in (r, y) with the same
STL. Wall cells less and more than half open against the cells 1.2 to 2.6 cell widths inside:

| 3D quarter | wall cells, 0.26 / 0.34 m, mean | scatter round the wall | corner against the wedge | discharge at 0.1 s |
|---|---|---|---|---|
| rules off | +10 to +13 % | 1.0 to 1.6 % | -28 % | 0.5582 kg |
| rules on | +2 to +3 % | 0.9 to 1.8 % | -15 % | 0.5573 kg (-0.2 %) |

The run with the defaults of this decision (all three rules) gives the same numbers: in the 3D quarter the side
walls are symmetry planes and the outer patch lies behind the STL wall. All 11 checks of the 3D quarter pass.

The rules leave the discharge alone in both meshes (plane within 0.6 % of the mesh-boundary wall, 3D within
0.2 % of the run without them).

Theory, printed by the test beside the results (`tools/conical_silo_theory.py`): in the plane hopper the
wall stress at rest is 7 to 12 % below plane Janssen in the straight part; 0.1 s after the opening it is 25
to 45 % below the static value while the flow still speeds up (the discharge of the half slot is still
rising, 116 kg/s per m between 0.05 and 0.1 s, against 249 by Beverloo for steady flow). In the 3D silo, 0.1 s
after the opening, the wall stress of the cylinder is 26 % above Janssen 10 mm above the corner, 13 % at
0.26 m, on it at 0.34 m and 11 % below at 0.42 m; the wedge on the same cells is 51 % above near the corner
and the same higher up (decision 0169: the cylinder leaves Janssen near the corner during discharge).

## Found on the way, not changed here

The 3D quarter discharges 26 % less mass than the wedge on the same cells by 0.1 s after the opening (rate
7.2 against 11.4 kg/s from 0.08 s, Beverloo about 14.5 kg/s), with and without the rules. The flux through
the cone is 7 kg/s while the stream below the outlet moves at the speed of 13.4 kg/s, so the 3D flow in the
cone is slower, not the outlet count. The test therefore compares the 3D discharge with the run without the
rules, not with the wedge, and prints the wedge for information. Work package SC.19. The cause is found in decision 0232:
the flow rules of this check; with those of the silo cases the gap is 4.5 %.

## Consequences

- Results of plane and 3D cases with the second-order step change: tutorials with STL walls or mesh side
  walls on plane meshes, and 3D cases. Case files run unchanged.
- T0 tank of `tests/test_stl_silo.sh` (10 mm, E = 0.1 MPa): with the recommended rules (decision 0185) the
  mesh-wall tank discharges 96.1 kg/s/m (94.2 with the 2.3.0 wall rules) and the STL tank 94.5 (94.4). With
  the mu(I) law alone and none of the flow rules, the stress exchange slows the mesh-wall tank by 7 % (69.6 to
  64.9 kg/s/m; STL tank 72.3 to 71.3), so case b, which tests the older rules, keeps the 2.3.0 wall rules.
  The tutorials use the recommended rules.
- `tests/gas/gas_flow_checks.py`: the outlet box whose time step must equal the dry run's step by step runs
  with `stressExchange 0`; with it the gas pressure changes the effective stress the exchange evens out, and
  one step differs by 0.4 % (as the column already did).
- `tests/test_gap.sh` check 3 (a box rocking in sand, density of every full cell against its pressure,
  0.5 %) runs with `wallLines no; stressExchange 0;`: the lines set the stress of the cut cells at the
  body and the exchange moves stress between columns, neither with a change of density, so the check
  read 1.7 % (lines, cut cells at the box) and 0.8 % (exchange, full cells under its corner) with them,
  0.13 % without. It tests decision 0188, the room the body takes.
- `tests/test_stress_exchange.sh` check 4: `stressExchange 0` leaves an alternation unchanged; without the
  setting the result is that of 0.05 (was: unchanged without the setting on a Cartesian mesh).
- Plane and 3D cases without gravity, and plane and 3D cases with pore gas, keep the 2.3.0 setting of the
  extrapolation and the exchange respectively (see Decision); `tests/test_consolidation.sh` and
  `tests/test_fluidisation.sh` pass unchanged.
- Fine meshes were not run: the plane coarse run did not pass every check, and a 3D quarter on 4.9 mm cells
  would take about 10 hours on four processors.
- `tests/manual/test_wall_rules_plane_3d.sh` (about 45 minutes for the plane, 1.5 hours for the 3D quarter on
  four processors) is the test of this package; it fails on the four plane checks above.
