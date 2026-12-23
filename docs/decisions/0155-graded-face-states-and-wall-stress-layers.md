# 0155: Face states on graded meshes; one-cell stress layers at walls and outlets

Date: 2026-12-21. WP SC.1. Thread "Fix smearing at silo corner".

## Context

Sia saw single-cell layers in sigma on refined silo meshes run on the cluster
(default settings, Couto hopper `dp` fine and cylindrical silo): the cells
touching the wall read a different stress from the cell next to them, and the
bottom row of the outlet spout reads 15 to 38 times the row above. The
cluster's tests showed that both go away with `secondOrder no` (which costs
18 % of the discharge rate) and that the remap limiters and the wall stress
extrapolation of decision 0142 are not the cause.

Findings (scratch runs, saved runs in `/mnt/project-files/reports/`):

1. **Graded cells at mesh-patch walls (cylindrical silo, at rest).** The
   face states assumed every face lies half way between the two cell
   centres. On the default silo meshes, graded 0.5 towards the wall, that
   is wrong by up to a few per cent of a cell, and the wall column of a
   column at rest carried a one-cell s_yy jump of 20 to 30 Pa (1 to 3 %).
2. **STL cone wall in the Couto hopper (discharge).** Split into components,
   the stress normal to the wall (what Couto's gauges measure and what the
   validation uses) is flat into the material: 17.9, 17.8, 17.3 kPa at 0.7 s
   in the wall row, 1 cm and 2 cm in. The layer is only in the hoop stress
   (31 against 24 kPa) and the stress along the wall (13.7 against 9.7 kPa)
   of the cut cell and the full cell it is mixed with. Every row near the
   wall is at yield in flow (q/p 0.83 on the Drucker-Prager cone), and the
   wall-normal and shear tractions are continuous across the jump: a stress
   discontinuity, which a rate-independent plastic material admits. The law
   has no length scale, so the jump is one cell wide at any resolution; first
   order smears it. None of it at rest. Restarts of the fine run from its
   0.5 s checkpoint to 0.55 s: unchanged with the wall-face normal velocity
   extrapolated to the wall, with `normalCap no` and with `shearCap no`.
3. **Outlet bottom row.** The row touching an open outlet is first order
   (the smooth flag counts the outlet as empty) under second-order rows, so
   in an accelerating outflow it stretches less than it should and the
   converging flow squeezes it. Keeping it second order with the velocity
   extrapolated to the outlet removed the layer for 0.15 s on the coarse
   cylindrical silo, then it returned (a partly emptied row above makes the
   row first order again), and the rate rose 6 to 16 % in three variants.
   Parked (Sia, 2026-12-21: wall row first).

## Decision

- Face states (`faceStates` in `eulerianSolidLagrange.C`) reconstruct to
  where the face lies between the two cell centres: fraction
  h_P/(h_P + h_N) from each cell's width along the face direction (extent
  of its face centres), on internal and processor faces. Where the two
  widths are equal (to 1e-9) the old half-way arithmetic is kept exactly, so
  uniform and Cartesian meshes are bit-for-bit unchanged. Option
  `faceStatePosition` in materialProperties, default no (changed from yes on
  2026-12-22: with yes the wedge silo's discharge coefficient is 10.4 % over the
  quarter model's, limit 10 %, and the dry rate of the air-impeded hopper moves by
  2.15 % with the grain size on glibc 2.34, limit 2 %).
- (Corrected by decision 0157: the layer comes with the rounded cylinder-hopper
  transition.) The STL wall-row layer is documented as a property of the plastic model
  (a stress discontinuity without a length scale), not changed in the
  scheme. A length scale (nonlocal law, parked by Sia on 2026-11-24) would
  spread it; that is Sia's call.
- No outlet change is merged.

## Consequences

- Graded meshes: the wall-column jump of the test column falls from 20 to
  22 Pa to 7 to 11 Pa (`tests/test_graded_wall.sh`). On the coarse
  cylindrical silo (cells change by 4.5 % per column near the wall) the
  change is small; the rest of that jump is not traced.
- Validated wall pressures are unaffected by the STL wall layer; hoop and
  along-wall stresses of the wall cell group stay one-cell sharp in plots.
- The open-outlet bottom row stays a known issue.
