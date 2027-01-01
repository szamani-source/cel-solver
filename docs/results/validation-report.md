# celFoam validation report (WP 6.3b)

Date: 2026-11-19 (updated the same day by the accuracy pass, decisions 0090 and 0091). Covers every benchmark run up to the end of phase 5 and the phase 6
checks. Each line names the test that reproduces it; "CI" tests run on every push,
"manual" ones are in `tests/manual/` (too long for CI, or not passing).

Reference data come from published sources (`docs/spec/silo-reference.md`,
`docs/spec/validation-references.md`, the decision notes). Material values are
placeholders unless stated (Sia, 2026-11-18). Sia accepted about 20 % uncertainty on
discharge rates for now; accuracy work comes after the solver is complete.

Material T0: cohesionless Mohr-Coulomb, rho 1800 kg/m^3, phi 35 deg, nu 0.3, E 0.1 to
10 MPa, with the T0 rule set (mu(I) friction, flow impedance, normal cap, decision 0050).
Cells are 10 mm unless stated.

## Summary

| # | Benchmark | Reference | Result | Tolerance | Status | Test |
|---|---|---|---|---|---|---|
| 1 | Silo discharge, T0 tank, rate across stiffness | Beverloo, C 1.0 to 1.9 for mu_s 0.32 to 0.38 (decision 0019) | 95.9 / 93.5 / 85.8 kg/s/m at E 0.1 / 1 / 10 MPa (C 1.16 / 1.13 / 1.04), means of three runs, recommended rules, 10 mm, 2.4.0 (decisions 0181, 0185, 0191); hour-glass theory 92 | E-independent within 10 % | Pass from 1 to 10 MPa (8 % lower); 0.1 to 10 MPa 11 %, just over, partly because the soft bed is denser (2.2.3: 20 %) | manual `test_discharge_stiffness.sh`, `test_discharge_scatter.sh`; CI `test_discharge.sh`, `test_outlet.sh` |
| 2 | Settled tank, wall stresses | Janssen, K 0.29 to 0.43; Jaky K0 | within 1.7 %, K 0.424 at the walls; K0 exact | 2 % | Pass | CI `test_silo_settle.sh` |
| 3 | Steady inclined layer (31 deg) | Bagnold profile, Jop mu(I) | profile error 3.6 / 0.9 / 0.8 % at E 0.1 / 1 / 10 MPa (5 mm) | 5 % | Pass | CI `test_inclined_layer.sh`, manual `test_inclined_layer.sh` |
| 4 | Sand column collapse, a = 0.5 and 2 | Lube et al. 2005, Lajeunesse et al. 2005 run-out bands | run-out 0.45 / 2.30 (1 MPa), 0.35 / 2.30 (10 MPa), recommended rules; Lube's 1.2 a: 0.6 / 2.4 | bands 0.30 to 0.90, 1.2 to 3.6 | Pass (a = 2: 4 % below Lube's 2.4; the older rules fall short at 10 MPa, decision 0050) | manual `test_collapse_mui.sh`; CI `test_collapse.sh` |
| 5 | Cohesion: arching above the outlet | Jenike critical width, 109 mm (c 500 Pa), 55 mm (c 250 Pa) | stops at 80 / 100 mm, flows at 120 / 140 mm; c 250 Pa switches between 40 and 60 mm | bracket | Pass | CI `test_cohesion.sh` |
| 6 | Tank with STL walls and floor | same tank with mesh walls | recommended rules 93.8 against 96.2 kg/s/m (-2.5 %); older rules on 5 mm cells 76.5 against 75.6 (+1.1 %); older rules with the step of 2.3.0, 10 mm, 72.3 against 69.6 (+3.8 %, outlet edges on mesh lines, decisions 0193, 0212); hopper 60 deg, older rules, 67.3 (Rose-Tanaka predicts 1.21 x flat, got 0.97) | 3 % / 5 % | Pass | CI `test_stl_silo.sh` |
| 7 | Strip footing on Tresca clay | Prandtl, Nc = 2 + pi = 5.14 | 4.97 (-3.4 %) at 10 mm, 5.22 (+1.5 %) at 5 mm | 10 % | Pass | CI `test_footing.sh` |
| 8 | Strip footing on sand (phi 30) | Martin 2005, N_gamma 7.653 | psi 30: 20 at 0.01 m/s, 11.9 at 0.00125 m/s (10 mm); psi 0 about 11 at 10 mm, 9.7 at 5 mm | 15 % | Known issue: numerical rate effect, rho c v (decision 0095) | manual `test_sand_footing.sh`; CI `test_body_above_surface.sh`, `test_sand_dilation.sh` |
| 9 | Pile section through clay, smooth | Randolph and Houlsby 1984, 9.14 | 9.44 (+3.2 %) | 10 % | Pass | CI `test_pile.sh` |
| 10 | Pile section, rough (adhesion) | Randolph and Houlsby, 11.94 | 11.57 (-3.1 %) at 10 mm (2.3.0: 10.47, -12 %) | 15 % | Pass | CI `test_rough_pile.sh` |
| 10b | Flat pile pushed into soft clay, sticky and smooth | Skempton 1951 and the weight; adhesion x sides | force within 2 %; adhesion 0.94 of the hand value | tutorial | Pass | `tutorials/solid/adhesivePile` |
| 11 | Taylor bar, Lagrangian hex8 (3D quarter) | Abaqus Benchmarks copper rod: shortening 13.10 mm, widening 5.528 mm (C3D8R) | 13.14 (+0.3 %), 5.76 (+4.2 %) | 5 % / 10 % | Pass | CI `test_taylor_bar.sh` |
| 12 | Taylor bar, Eulerian on the axisymmetric wedge | Abaqus axisymmetric CAX4R: 13.11 mm, 6.006 mm | 13.03 (-0.6 %), 5.23 (-13 %) at 0.2 mm cells; 6.08 (+1.3 %) extrapolated to h -> 0 (decisions 0098, 0194) | 5 % / 20 % (extrapolated 10 %) | Pass; lip is first-order smearing | CI `test_taylor_wedge.sh` |
| 13 | Silo fed from the top while it discharges | unfed rate; mass balance | outflow with half feed +1.5 % (means of four runs that differ in round-off; single runs 75 to 83 kg/s/m with and without feed), with matched feed -0.5 %; matched feed holds the tank within 1.4 %; balance 4e-14 | 10 % | Pass | CI `test_fed_silo.sh` |
| 14 | Cylindrical silo on the wedge against a 3D quarter model | 3D Beverloo; each other | recommended rules, 5 mm: C 0.878 (wedge, mean of six runs, one scatters by 2 %) and 0.887 (quarter, square outlet by its hydraulic diameter), 1.0 % apart (5.9 % by an equal-area circle); one wedge 0.793 against 0.790 for a 90 degree sector of the same cells at the same time step, 0.4 % (decisions 0193, 0214, 0223) | 10 % / 3 % / 1 % | Pass | CI `test_wedge_silo.sh` |
| 15 | Projectile: free steel slug into clay | same slug as a rigid body; Prandtl energy estimate 32.3 mm | 27.32 mm against rigid 27.26 (+0.2 %); both 16 % short of the estimate (26 % before A.3b, decision 0094) | 5 % / 30 % | Pass; 16 % short (known issue) | CI `test_projectile.sh` |
| 16 | Deformable footing push (steel hex8) | the same footing rigid | mean force -0.3 %, density 1.004 rho0 | 5 % / 2 % | Pass | CI `test_deformable_push.sh` |
| 17 | Free body dropped onto T0 | its weight at rest; momentum | force / weight 1.0000, momentum 1e-5 | 2 % | Pass | CI `test_free_body.sh` |
| 18 | MPI with bodies (1, 2, 4 processors) | serial run | first 100 steps 5e-15; outcomes within the round-off band | decision 0080 | Pass | CI `test_mpi_bodies.sh` |
| 19 | Restart | continuous run | identical bit for bit (serial and 2 processors, with bodies) | exact | Pass | CI `test_restart.sh` |
| 20 | Couto wheat silo, conical hopper, 4 mm wall-aligned mesh, MC and DP (decision 0117) | Couto et al. 2013 load cells GA0-GA7, Beverloo 110-131 kg/s, Zheng and Yu 2015 Abaqus peak 27.5 kPa | rate 118.1 / 118.2 kg/s; GA1-GA5 at rest inside or within 4 %; discharge maxima within 17 %; Abaqus peak 27.7 (MC) / 24.5 (DP) kPa; GA0 at rest +36 % | 15 % (Sia accepts about 20 %) | Pass except GA0 at rest (known gap) | `tutorials/coutoHopper`, `tests/hopper/run_final_4mm.sh` (8 h, not in CI) |
| 20b | The same silo with celFoam 2.3.0: sharp corner, Drucker-Prager, constant friction, 12 and 4 mm cells (decision 0165) | as 20, with Janssen and Walters | rate 115.1 / 121.7 kg/s; on 4 mm cells GA1-GA7 at rest inside or within 12 %, discharge maxima at GA0 to GA3 inside the ranges; Abaqus peak 23.9 kPa; Janssen at rest within 5 %; Walters in the upper half of the cone within 13 %; GA0 at rest +40 % | 15 % | Pass except GA0 at rest (known gap) | `tutorials/solid/coutoHopper`, manual page `validation-couto.html` |

## Verification checks underneath

These check the numerics against exact or independent answers and run in CI:

- Constitutive library (elastic, J2, Drucker-Prager, Mohr-Coulomb with tension cut-off,
  mu(I), dilatancy): C++ matches the Python reference to 1e-12 to 1e-15 on hundreds of
  strain paths; steady shear reaches mu(I) to 2e-14 (`test_constitutive_cpp.sh`,
  `test_mu_i.sh`, `test_dilatancy.sh`).
- Eulerian cycle: elastic P and S waves at 0 and 45 deg, order 1.8 to 2.1, speeds within
  0.2 %; rigid rotation 0.11 % per turn; plastic wave and elastic limit within 0.12 %
  (`test_lagrange_step.sh`, `test_remap.sh`, `test_eulerian_cycle.sh`).
- Free surface: lake at rest 2.5e-17 m/s, block translating 50 cells with exact edges,
  free fall at g, opening gap 2 v t exact (`test_void.sh`).
- Axisymmetric wedge: Lame cylinder 0.9 % beyond two wall cells, cylindrical Janssen
  2.0 % (`test_wedge.sh`, `test_wedge_void.sh`).
- Hex8 element: patch test 1e-15, bar wave 0.3 %, energy 1.4e-7 (`test_hex8.sh`).
- Cut cells from STL: volumes exact to 4e-16 (`test_body_cells.sh`, `test_stl_walls.sh`).

## Known issues

1. **Discharge rate depends a little on the stiffness (8 to 11 %).** The T0 tank discharges 3 % slower at 1 MPa than at
   0.1 MPa and 11 % slower at 10 MPa. Up to 2.2.3 it was 20 %, and single 10 MPa runs scattered by 18 %: a cell
   leaning two ways used its void twice in the remap, so cells above the outlet were too dense (cured by decision
   0181), and walls and yielding cells passed on too much shear stress (0185, 0191).
   **Round silos with a flat floor flow 25 to 50 % faster than Beverloo's formula** (decision 0185): the material law
   leaves no empty edge at the outlet, as real grains do.
   Accepted by Sia for now; mass flow is secondary until Sia's validation case (2026-11-19).
   A small dilation angle narrows the gap: 63.0 / 55.7 at psi 0.5 deg, 61.8 / 52.5 at
   psi 1 deg (0.1 / 1 MPa, decision 0091, measured with 2.2.3).
2. **Sand footing 27 % high or more** (decisions 0057, 0091). psi = 0 reads N_gamma
   about 9.7 at 5 mm against 7.653 (and a psi 0 answer should be lower still, about 4.4
   by the Davis reduction). Cause found in part: a rigid body within a cell of the free
   surface disturbs the material at rest (edge cells at 0.1 to 0.2 m/s and 20 kPa for
   psi 0; associated flow blows up before contact; cause: small-cell mixing into empty
   slivers, decision 0092). Fixing that leaves psi 0 unchanged, so the excess has
   another cause too. The hover effect is fixed (A.3b, decision 0094,
   `tests/test_body_above_surface.sh`). A.4 (decision 0095) found the rest: the reading
   scales with the push speed times rho c (numerical viscosity of the face Riemann
   solver and predictor, as decision 0040); psi 30 now runs (`voidPlasticFlow`) and
   reads 20 at 0.01 m/s, 11.9 at 0.00125 m/s, still falling. Treat bearing results on
   sand as upper estimates until A.5.
3. **Projectile 15 % short** (decisions 0074, 0094). The slug stops short of the
   quasi-static Prandtl estimate. It read 26 % short (more so at low speed: -33 % at
   0.5 m/s, -21 % at 2 m/s) until A.3b removed the early contact from small-cell
   mixing. Related to the clay footing reading 8 % low at 10 mm.
4. **Wedge Taylor bar widening short** (decisions 0063, 0194). 5.23 against 6.006 mm (-13 %) at
   0.2 mm cells: the thin lip at the impact face is smeared over a cell or two; first
   order in the cell size; the two sizes extrapolate to 6.08 mm (+1.3 %, decision 0098,
   checked in CI). Use the Lagrangian body for thin flanges and lips.
5. **Shear bands are mesh dependent** (decision 0038): collapse run-outs grow with
   refinement (0.30 / 0.33 / 0.43 at 10 / 5 / 2.5 mm). mu(I) does not regularise them.
6. **STL tank +4.4 %** against mesh walls (decision 0052), within its 5 % limit. The
   60 deg hopper speeds the flow by 1.01 at 10 mm and 1.07 at 5 mm against Rose-Tanaka's
   1.21 (decision 0091): it is resolution, so silo results need 5 mm cells or finer
   (no larger than half the shear band of 10 to 20 grain diameters).
7. **Soft deformable bodies** need hourglass 0.3 and loads spread over the wall face
   (decision 0073); a body finer than the cells packs the material.
8. **Creep**: a stopped cohesive tank of soft material (E 1 MPa) creeps out at about 1 % of the Beverloo
   rate (decision 0054; at 10 MPa it now holds, decision 0206); the inclined layer at 0.1 MPa speeds up 0.7 % per second.
9. **Parallel runs** agree with serial only to the round-off band once a switch flips
   (decision 0080); compare bands of runs.

## Cost

About 4 microseconds per cell per step on one core with the T0 rule set; 4 processors
give 2.6 (10 mm, 620 cells each) to 3.3 (5 mm) times serial
(`docs/results/scaling.md`). The 10 mm T0 tank discharge (2.3 s, E 10 MPa) takes about
11 minutes on one core.

## What is not validated

- Real material data: mu(I) constants, grain size and the tank are placeholders.
- 3D silos beyond the quarter model of item 14; non-central outlets.
- Rate and temperature effects in metals (no Johnson-Cook yet).
- Field data (velocity and pressure fields in silos, collapse profiles over time) from
  `docs/spec/validation-references.md`: kept for the accuracy work.
