# Small cylindrical silo in three modes

WP CS.1, decision 0146, runs of 2026-11-30 and 2026-12-01. Tutorials:
`tutorials/solid/cylindricalSilo`, `tutorials/solidFluid/cylindricalSilo`,
`tutorials/solidFluidThermal/cylindricalSilo`.

## Results with celFoam 2.4.0

Runs of 2026-12-31, as shipped. The rates are those of 2.3.0 within 2 %, the stresses at rest within 2 %.

| | Dry, coarse | Dry, fine | Air, 20 C | Air, 70 C |
| --- | --- | --- | --- | --- |
| Rate 0.70 to 1.40 s (kg/s) | 1.424 | 1.495 | 1.419 | 1.421 |
| Beverloo's C (1.054 kg/s at C 0.58) | 0.78 | 0.82 | 0.78 | 0.78 |
| Rate / dry | 1 | | 0.997 | 0.998 |
| Crewdson, rate / dry | | | 0.993 | 0.993 |
| Janssen K fitted at rest (nu/(1 - nu) = 0.429) | 0.431 | 0.432 | 0.431 | 0.431 |
| Wall stress at the floor at rest (Janssen 1.211 kPa) | 1.219 | 1.198 (1.207) | 1.219 | 1.219 |
| Largest over rest at the floor, discharge | 1.22 | 1.22 | 1.26 | 1.25 |
| Heat through the wall against the wall law | | | | 0.993 |
| Energy balance / thermal energy | | | | 3.7e-9 |

## Results with celFoam 2.3.0

Runs of 2026-12-26, as shipped (flow rules of decision 0185, final solver with 0191). **These replace everything
below**, which is the record of the runs of 2026-11-30 to 12-03 with celFoam 2.0. Those had two faults that nearly
cancelled in the rate: cells above the outlet too dense, material too slow (0181, 0185, 0191).

| | Dry, coarse | Dry, fine | Air, 20 C | Air, 70 C |
| --- | --- | --- | --- | --- |
| Rate 0.70 to 1.40 s (kg/s) | 1.429 | 1.470 | 1.423 | 1.415 |
| Beverloo's C (1.054 kg/s at C 0.58) | 0.79 | 0.81 | 0.78 | 0.78 |
| Rate / dry | 1 | | 0.996 | 0.990 |
| Crewdson, rate / dry | | | 0.993 | 0.993 |
| Janssen K fitted at rest (nu/(1 - nu) = 0.429) | 0.429 | 0.429 | 0.429 | 0.429 |
| Wall stress at the floor at rest (Janssen 1.211 kPa) | 1.220 | 1.218 (1.207) | 1.220 | 1.220 |
| Largest over rest at the floor, discharge | 1.25 | 1.15 | 1.28 | 1.29 |
| Heat through the wall against the wall law | | | | 0.993 |
| Energy balance / thermal energy | | | | 2.8e-9 |

A continuum has no empty edge at the outlet, the k d of Beverloo's formula. Without that term the formula gives 1.37 kg/s.

## Case

A flat-bottomed cylinder, 0.2 m across, filled to 0.5 m with the wheat of the validated
Couto silo (`coutoHopper`: bulk density 856 kg/m3, phi 30.17 deg, psi 1 deg, 4 mm
kernels of 1380 kg/m3, wall friction 0.20, mu(I) with `flowImpedance`), central outlet
60 mm across (15 grains). The wheat settles for 0.4 s with the outlet closed; the outlet
opens at 0.4 s and the run ends at 1.4 s. Three modes on the same mesh and material:

| Mode | Adds | Folder |
| --- | --- | --- |
| Dry | | `solid/cylindricalSilo` |
| Gas | air at 20 C in the pores, atmospheric at the top and the outlet | `solidFluid/cylindricalSilo` |
| Hot gas | wheat and air at 70 C, gas properties at the local temperature, wall cooled to 20 C (h 10) | `solidFluidThermal/cylindricalSilo` |

Axisymmetric wedge, body-fitted blockMesh. Coarse 1,958 cells (5 mm over the outlet,
columns narrowing to 3 mm at the wall); fine 7,876 cells (2.5 mm).

![Mesh](cylindrical-silo/mesh.png)

## Wall pressure (Janssen)

At rest every mode follows Janssen's circular-section solution
sigma_w = rho g D/(4 mu_w) (1 - exp(-4 mu_w K z/D)) (Nedderman 1992, eq. 3.13) with
K = nu/(1 - nu) = 0.43 to within 2 % from the floor to 0.30 m and 4 % to 0.35 m (fitted K 0.422 coarse,
0.423 fine); the top 0.15 m, under 0.5 kPa, reads 4 to 15 % low. The wall friction is
fully mobilised (0.200). At the floor: 1.22 kPa against Janssen's 1.21 kPa. In discharge
the wall stress rises to 1.3 times the at-rest value at the floor with a switch-like peak
near 0.14 m, where the stagnant corner zone meets the wall, and falls below the at-rest
curve higher up.

![Wall stress, dry](cylindrical-silo/wallStress-dry.png)

## Discharge rate (Beverloo)

Beverloo (C 0.58, k 1.5): 1.054 kg/s; usual band C 0.55 to 0.65: 1.00 to 1.18 kg/s.

| Friction | Coarse (6 cells across the outlet radius) | Fine (12 cells) | xfine (30 cells) |
| --- | --- | --- | --- |
| mu(I) with `flowImpedance` (shipped) | 0.867 kg/s (-18 %) | 1.217 kg/s (+16 %, C 0.67) | 1.276 kg/s (+21 %, C 0.70) |
| Constant | 1.601 kg/s (+52 %) | 1.435 kg/s (+36 %) | 1.202 kg/s (+14 %, C 0.66) |

**Verdict:** with mu(I) the rate converges with the outlet resolution (+40 % from 6 to
12 cells, +5 % from 12 to 30) to about 1.28 kg/s, 21 % above Beverloo with C 0.58: a
Beverloo coefficient of 0.70, just above the usual band. This is the model's answer, not
a resolution error. The flat-bottomed Couto silo with constant friction and 36 cells
across its outlet radius read 104 kg/s against Beverloo's 108; constant friction here
falls towards Beverloo with refinement (1.601, 1.435, 1.202 kg/s; -16 % from 12 to 30 cells, not
converged; 1.202 kg/s is +14 %, C 0.66), but its channel cells dilate without limit (a
constant psi has no critical state). The xfine rest state has fitted K 0.416 (2 to 7 %
under Janssen from 0.12 to 0.35 m).

![Discharge, dry coarse](cylindrical-silo/discharge-dry.png)
![Discharge, dry fine mu(I)](cylindrical-silo/discharge-dry-fine.png)
![Discharge, dry xfine mu(I)](cylindrical-silo/discharge-dry-xfine.png)
![Discharge, dry xfine constant friction](cylindrical-silo/discharge-dry-xfine-const.png)
![Grain speed, dry fine mu(I)](cylindrical-silo/snapshots-dry-fine.png)

## Air in the pores (Crewdson et al. 1977)

With 4 mm kernels the pores are wide and the air effect is small, as Crewdson, Ormond
and Nedderman predict for coarse grains; the case checks that the coupling stays out of
the way.

| Coarse, mu(I) | Dry | Gas, 20 C | Gas, 70 C |
| --- | --- | --- | --- |
| Rate 0.5 to 0.95 s (kg/s) | 0.869 | 0.892 | 0.883 |
| Rate 0.95 to 1.4 s (kg/s) | 0.862 | 1.067 | 0.866 |
| Air gradient at the outlet / rho_b g | | -0.014 | -0.009 |
| Crewdson: sqrt(1 + dp/dz/(rho_b g)) | | 0.993 | 0.996 |
| Computed rate / dry (0.70 to 1.40 s) | 1 | 1.18 | 1.005 |
| Lift check | | 0 % | 0 % |

(Runs of 2026-11-30 to 12-03; with 2.3.0 see the table at the top.) The hot run matches Crewdson
to 1 %. The cold gas run follows the dry one to 0.95 s
(+2.7 %), then the cells at the edge of the outlet begin to flow faster and the rate
rises by a fifth: a change of flow state in the coarse outlet, not an air effect (the
air gradient stays at 1.4 % of the bulk weight; coarse-mesh silo rates scatter by up to
15 % from round-off, decision 0045).

![Discharge, gas](cylindrical-silo/discharge-gas.png)
![Grain speed and gas pressure, gas](cylindrical-silo/snapshots-gas.png)

## Heat (hot mode)

- Wall loss: 0.998 of the convective wall law U dT A t, U = 1/(1/h + delta/k) = 0.91 h
  with the bulk conductivity 0.16 W/(m K) (Tavman and Tavman 1998).
- Discharged wheat: 69.95 C on average (charged at 70 C).
- Energy balance: 1.4e-5 of the thermal energy. Not round-off; known issue (decision
  0146).
- Found and fixed on the way: a continued temperature run restarted its energy
  bookkeeping (decision 0146, `tests/test_thermal_restart_balance.sh`).

![Discharge, hot](cylindrical-silo/discharge-hot.png)

## Mass

Total plus discharged mass equals the start to 1e-13 kg in all runs.
