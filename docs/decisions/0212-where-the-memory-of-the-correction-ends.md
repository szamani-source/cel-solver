# 0212: Where the memory of the stress-jump velocity ends

Date: 2026-12-31. Status: accepted. Completes 0206 and 0207, before their release.

## Context

Decision 0206 keeps the lasting part D of the stress-jump velocity out of the strain. D is a running mean over 100 wave crossings
of a cell. The first run of all tests with it failed eight of them. Two failed because their reference was wrong, one because it could no longer see
the old fault that it shows for comparison (last sections). The other five showed four places where the memory did harm.

| Test | Fault | Before 0206 | With 0206 to 0211 | Now | Limit |
| --- | --- | --- | --- | --- | --- |
| `test_gap.sh` | density of a cell beside a turning box | 0.13 % | 4.1 % | 0.13 % | 0.5 % |
| `test_gas_free_surface.sh` | stress of a bed with gas | 0.42 % | 0.85 % | 0.41 % | 0.6 % |
| `test_packing_pressure.sh` | 1 and 2 processors | 6e-12 | 2.4e-10 | 1e-11 | 1e-10 |
| `test_stl_silo.sh`, hopper | rate, plain flow rules, 0.1 MPa | 67.4 kg/s/m | 53, does not run empty | 67.3 kg/s/m | runs empty |
| `test_air_impeded.sh` | dry rate against grain size, Beverloo | 1.6 % | 2.5 % | 1.3 % | 2 % |

## Findings and decision

1. **A wall that turns.** Along a body's wall D lies in the plane of the wall. The body turned, or another side of it came to the cell, and D stayed as it was: a part of it
   then pointed through the wall. The strain counted it, the volume did not, and the cell lost 0.2 % of its density per millisecond at constant pressure. Now only what lies along
   the wall as it is now counts.
2. **Stress that is gone.** After a cell lost its load D lasted for its memory and strained material without stress. D is now at most what the stresses at the face can make, (|t_O| + |t_N|)/(z_O + z_N),
   or d itself if that is larger. In a steady state D = d, so nothing changes there.
3. **Material that flows through.** A lasting d moves stress for as long as it acts on the same material. At rest that is the length of the run, and 0206 limits it to 100 crossings. In a flow the material stays in the
   cell only for h/|U|. The memory now goes along with it: D is divided by 1 + |U| dt/h in every step, so a steady d gives D = d/(1 + 100 |U|/c). At rest and in creep that is
   d, as before. In stiff sand (10 MPa, c 86 m/s) that slides at 0.1 m/s it is 0.9 d. In very soft sand (0.1 MPa, c 8.6 m/s) that falls at 0.5 m/s it is 0.15 d, and the outlet keeps its damping.
4. **The row below a free surface.** The partly filled row at a surface pushes on the row below with its speed (0021). The step needs a lasting d there, and with that cut the stress of the rows below went up and down.
   In a cell with a partly filled or empty neighbour the whole d now stays. The stress is small there, so there is no peak to protect. Faces where nothing is cut still keep their running mean, because the faces beside them
   need it to see whether D alternates (0207).
5. **Gas in the half step.** The predicted half step (Hancock) had gravity but not the force of the pore gas. A bed whose weight the gas carries in part fell in it, and only a lasting d at every face held it: at rest the bed had a speed of
   6.8e-5 m/s that moved nothing. That is older than 0206, but 0206 took the d away that held it. The gas force is now in the predicted step, and the speed is below 1e-6 m/s inside the bed.

The silo of 0206 (`test_corner_creep.sh`) keeps its peak: 73.7 kPa below the corner at 0.5 s and 74.0 at 1.5 s (finite elements 73.8), above it 28.9 and 29.0.

No new setting. `stressJumpVelocity 1` still gives the step of version 2.3.0, but for point 5.

## The pressure just above the corner

`test_hopper_wedge.sh` and `test_angled_wedge.sh` compared the wall pressure 0.1 m above the corner of Couto's silo with Janssen's formula, 5.0 kPa. With 0206 celFoam gives 3.6 to 3.9 kPa there. Janssen's formula
knows no corner. So `tests/validation/silo/rest_fe.py`, which shares no code with celFoam, now has the Mohr-Coulomb law too (`--law mohrCoulomb`). Pressure on the wall at rest [kPa], mean over 25 mm of depth:

| Height above the corner | Finite elements | celFoam now, wall on the mesh | celFoam now, cone from STL | Version 2.3.0 |
| --- | --- | --- | --- | --- |
| 0.04 m | 3.24 | 4.56 | 5.07 | 5.77 |
| 0.06 m | 3.51 | 4.11 | 4.08 | 5.52 |
| 0.09 m | 3.88 | 3.92 | 3.81 | 5.13 |
| 0.11 m | 4.00 | 3.82 | 3.61 | 4.77 |
| 0.19 m | 4.46 | 4.60 | 4.42 | 4.43 |
| 0.34 m | 4.62 | 4.68 | 4.67 | 4.49 |

The bed sinks into the cone, yields just above the corner, and the wall there carries the least that sand at yield can press with. Version 2.3.0 agreed with Janssen's formula because it had
spread the dip away. Both tests now take the finite element value at that load cell, with the same limits (10 % and 5 %). Couto measured 4.0 to 4.5 kPa there.

With the Drucker-Prager fit in both codes the same: 4.63, 4.52, 4.53, 4.71, 5.03 kPa from 0.06 to 0.19 m in celFoam, 4.27, 4.66, 4.81, 4.91, 5.01 in the finite element model. The weight must come on slowly in that model (28000 steps for 20
columns): loaded four times as fast it gives 5 % more everywhere. With 40 columns the first table gets 2 % larger.

## What stays: slower on coarse cells with the older rules

With the older flow rules (mu(I) and the flow impedance alone, `rules` other than `recommended`) and soft sand of 0.1 MPa the cut still changes the rate of a tank on 10 mm cells. Mean of four runs
each, case b of `test_stl_silo.sh` [kg/s per metre]:

| | mesh walls | STL walls | STL against mesh |
| --- | --- | --- | --- |
| step of 2.3.0, 10 mm | 70.4 | 72.5 | +3.0 % |
| now, 10 mm | 69.5 | 73.1 | +5.3 % |
| step of 2.3.0, 5 mm (one run) | 76.8 | 76.6 | -0.2 % |
| now, 5 mm (one run) | 75.6 | 76.5 | +1.1 % |

So both steps tend to the same rate, and STL and mesh walls agree where the cells are fine enough. The limit of that test is 5 %. Case b compares the older rules, and now has the older step among them, as it has the older wall
rules since 0203; its limit is the same. A new case c holds the default step to 3 % on 5 mm cells. With the recommended rules it is -2.5 % on 10 mm cells (-1.7 % before), limit 3 %. The plain tank of `test_discharge.sh` gives 71.4, with 2.3.0 74, with 0206
to 0211 68.

`stressJumpShare 1` brings about 1 % back on the coarse cells, but a sharp wave already grows with 0.2 (0206), so the default stays 0.1.

## The comparison run of `test_stl_wall_rest.sh`

That test has a run with one slanted wall face in corner cells, to show the fault that 0143 cured. With 0206 that face does less harm (stress ratio in the floor row 0.50, with the step of 2.3.0 0.70, right is 0.43), so the comparison run takes the step of
2.3.0 as well. The limits are the same.

## Tried and left out

A second running mean that gives back, once the load is steady, what d moved while it came on. It should leave no spreading at all. In the silo it left a wavy stress above the corner and was further
from the finite element model than without it (vertical stress 9.3 kPa where the model has 10.4).
