# 0165 The stress layer on a rounded transition follows from the force balance

Date: 2026-12-24. Status: accepted. Corrects the last paragraph of 0163 and the reading of the
layer in 0156 to 0158.

## Context

On silo meshes with the 50 mm rounding between cylinder and cone, the cells at the wall carry a
strip of stress that their neighbours do not: low vertical stress just above the rounding, high
along-wall and hoop stress at its lower end (decisions 0155 to 0158, 0163). The strip is one cell
wide on 12 mm and on 4 mm cells. With a sharp transition it is absent. Several changes of the
scheme were tried to remove it. Sia asked for a systematic search for its cause.

## What was measured

Small test silo (radius 0.2 m, outlet radius 0.08 m, Couto material, STL wall, the same 50 mm
rounding), settled and then discharged for 0.05 s; `tests/rounding/`. All numbers in the frame of
the wall: t along the wall, n into the material, compression positive.

1. Inside the bend the material shears parallel to the wall at its own strength. The shear
   stress on planes parallel to the wall, 6 to 10 mm from it, is 0.45 to 0.7 of the normal
   stress along the whole rounding. Above and below the rounding it equals the wall friction,
   0.2. A stream that follows a wall of radius R with a nearly even speed v has the shear rate
   v/R, so this is expected.
2. The wall carries only its friction, 0.2 of the normal stress. The layer between the wall and
   the sheared material is pushed downstream on its inner side harder than the wall holds it
   back. Equilibrium along the wall, integrated over a layer of width W, with s down the wall and
   the centre of the rounding on the material side:

       dF/ds = (1 - W/R) tau(W) - tau(0) - (1/R) int tau dn + rho g_s W,

   F being the along-wall force of the layer. For W = 8 mm the right side sums to 15 N/m along
   the rounding. The force of the first 8 mm in the runs grows by 15 N/m on 2 mm cells (within
   4 % of the balance) and by 17 to 19 N/m on 4 mm cells, with the default scheme and with the
   option of 0163 alike.
3. Relative to the material beside it (8 to 12 mm from the wall), the layer carries 11 to 17 N/m
   less at the top of the rounding and 14 to 16 N/m more at its lower end. These are the dip
   above the rounding and the peak at its lower end. The four runs (two schemes, 4 and 2 mm
   cells) agree within 10 % on the rounding and below it. With the sharp transition the same
   measure stays within about 3 N/m of zero outside the two rows at the corner.
4. The stress ratio in the layer sits at the two limits of the yield condition: along-wall over
   normal stress 0.36 to 0.45 at the top, 2.3 at the lower end. The first cells turn with the
   wall like a rigid body (the wall cell is the fastest), the material further in shears.
5. Wall friction (changed at the opening, option of 0163, 4 mm cells): the span of the extra
   force is 31 N/m with friction 0.2, 8 with 0.33 and 5 with 0.45. The dip above the rounding is
   gone with 0.33. This outcome was predicted from point 2 before the runs.
6. Radius of the rounding (4 mm cells, option of 0163, extra force of the first 16 mm): span 21,
   40 and 64 N/m for 25, 50 and 100 mm. The low and the high end sit at the two ends of each
   rounding. With 100 mm the layer of low stress at the top is more than 12 mm wide, with 50 mm
   about 6 mm.
7. The same series with the default scheme, from the sharp corner up (Sia's proposal; 4 mm
   cells, extra force of the first 16 mm, lowest and highest value along the wall):

   | Radius [mm] | sharp | 5 | 10 | 25 | 50 | 75 | 100 |
   |---|---|---|---|---|---|---|---|
   | lowest [N/m] | -6 | -6 | -4 | 0 | -18 | -41 | -41 |
   | highest [N/m] | 14 | 14 | 16 | 19 | 21 | 20 | 20 |

   The vertical stress in the first 4 mm above the corner rises steadily to the corner up to a
   radius of 25 mm (2.6 to 3.0 kPa). With 50 mm it falls to 1.2 kPa, with 75 and 100 mm to
   0.5 kPa. Scheme and cell size are the same in all seven runs, so the change follows the
   geometry. Cells of 4 mm do not resolve a rounding of 5 or 10 mm; those two runs equal the
   sharp corner by construction. Picture: `radius-series-default-scheme.png` in the project
   files (`reports/wall-row-study/pictures`).
8. Finer cells (1 mm at the wall, 0.05 s after opening; runs with the wall position of
   decision 0166 corrected). The layer does not fade with refinement. Extra force of the first
   8 mm at the top of the rounding and at its lower end, on 4, 2 and 1 mm cells: default
   scheme -16.6 and +14.7, -11.1 and +15.4, -17.0 and +14.0 N/m; with the option of 0163
   -17.4 and +13.7, -14.5 and +16.1, -14.0 and +14.1 N/m. Vertical stress of the first 4 mm
   at the wall, peak at the lower end of the rounding: default 6.2, 6.9, 6.8 kPa; option 6.8,
   7.2, 6.8 kPa. At the lower end the layer has a width of its own, set by the rounding:
   along-wall stress in the first cells from the wall on 1 mm cells 6.6, 6.9, 6.3, 4.3, 3.1,
   2.6 kPa, then 2.5 (default) and 9.6, 6.7, 4.3, 2.7, then 2.5 (option); on 2 mm cells 6.5,
   6.4, 5.4, 3.1, then 2.5 and 10.7, 8.0, 3.2, then 2.6. So it is 3 to 4 mm wide and one row
   only on cells of 4 mm and more. At the top the stress is low over 3 to 4 mm and rises to
   the bulk value over the next 3 mm. Above the rounding the dip of the vertical wall stress
   narrows with every refinement (default scheme: it starts about 110 mm above the rounding
   on 4 mm cells and about 50 mm above it on 1 mm cells). Mass discharged in the 0.05 s:
   default 3.47, 3.49, 3.53 g; option 3.49, 3.53, 3.48 g; the cross-section averages of the
   three meshes coincide (peak of the vertical average 2.47, 2.40, 2.42 kPa, default).
   A first set of 1 mm runs started from a rest state that was unsound in the lowest 60 mm
   of the cone (decision 0166): it gave 5.5 % more discharge and a 10 to 15 % lower
   cross-section average than 2 mm, and its default-scheme run became unstable 0.027 s after
   opening. None of that is left with the corrected wall position.
9. Wall as a mesh boundary (Sia's question, after noticing that cells and STL wall do not line
   up in the stress maps). In the buffered mesh the wall does not sit at the same place of the
   cell column everywhere: it cuts the column in the middle along the cylinder (open fraction
   0.52), drifts outward over the rounding and crosses into the next column at the lower end of
   the rounding, where the cut cells are 9 to 13 % open on 1 mm cells and under 2 % on 4 mm
   cells. That is where the stress peak sits. The same silo was therefore run on 2 mm cells
   with the wall as a mesh patch: no STL, no cut cells, mesh lines along the wall. The layer is
   the same. Extra force of the first 8 mm, lowest and highest, 0.05 s after opening: default
   scheme -15.1 and +14.5 N/m (STL wall -11.1 and +15.4), option of 0163 -11.8 and +16.7 (STL
   wall -14.5 and +16.1). Vertical stress of the first 4 mm: peak 6.6 kPa (STL 6.9) at the same
   height, lowest value above it 0.8 kPa (STL 1.3). Discharged mass 3.53 g against 3.49 g. So
   neither the cut cells nor the drifting place of the wall make the layer; the STL treatment
   smears the dip a little.
   A first version of this mesh had its cylinder wall leaning outward by 10 mm over its height
   (the builder puts the top vertices at R + TS/2 whatever the wall offset is). It gave half the
   stresses below the cylinder and is not used. The Couto runs with a patch wall of decision
   0157 were built the same way: their cylinder wall leans outward by about 0.3 degrees (5 mm
   per metre, measured from the saved cells), rounded and sharp alike. Their comparison of
   rounded against sharp stands, their absolute stress levels are less certain.
10. Sharp corner, 4, 2 and 1 mm cells, 0.05 s after opening, vertical stress of the first 4 mm
   at the wall (runs sharpO4, sharpO2, sharpO1 and sharpA4, sharpA2, sharpA1). Default scheme:
   rises steadily to the corner on all three meshes (3.05, 3.11, 3.07 kPa at 6 to 10 mm above
   the corner; 2.11, 1.86, 2.09 kPa at 0.30 m), peak below the corner 4.75, 4.33, 4.54 kPa,
   without a trend. Option of 0163: a dip just above the corner, to 2.08, 2.75 and 2.71 kPa
   against 2.97, 3.07 and 2.94 kPa some 20 mm higher. The dip shrinks from 0.9 to 0.3 kPa from
   4 to 2 mm cells and is still 0.2 kPa on 1 mm cells: most of it is numerical, a tenth of the
   stress stays. Mass balance of the 1 mm runs closed to 4e-9 kg; discharged mass 3.45, 3.49,
   3.46 g (default) and 3.48, 3.52, 3.50 g (option).

## Decision

- The layer on the rounding is not removed. It is the answer of the model: a material without a
  length of its own, sliding on a wall whose friction is lower than its own. Its force follows
  from the balance above; its width is 3 to 4 mm for a 50 mm rounding (point 8), so cells of
  4 mm and more show it as one row.
- The Couto cases use the sharp transition of the experiment and of the Abaqus models, with the
  default scheme (decision 0157). On the 12 mm silo with the sharp transition the vertical stress
  of the wall cells rises steadily to the corner (11.6 to 15.3 kPa, 0.1 s after opening).
- `stressJumpTime` (0163) stays an option, off by default. On a rounded wall it is the better
  scheme: above the rounding the layer fades within 25 mm on 2 mm cells, where the default scheme
  still holds a third of it, and below the rounding it does not build up the excess that the
  default scheme carries down the cone (2.1 against 1.1 N/m after 0.15 s). At a sharp corner it
  adds a false dip of the vertical wall stress over about six cells above the corner (12 mm
  silo: 13.3 falling to 10.4 kPa; 25 mm long on 4 mm cells, 12 mm on 2 mm cells).

## Consequences

- To read the stress in the wall cells of a rounded wall, use cells of a third of the layer or
  finer, or read the wall-normal stress, which the layer does not change (0155).
- A wall with friction close to the material's own, or a sharp corner, has no such layer.
- Still numerical, and open: the layer above the rounding reaches too far up on coarse cells
  (default scheme: 10 N/m short 25 mm above the rounding on 4 mm cells, 5 on 2 mm; option: 6 and
  1.4), and the false dip of the option at sharp corners.
- `tests/manual/test_rounding_layer.sh` (WP SC.12) repeats points 1, 2 and 5 on 4 mm cells.
- An Abaqus run of a silo with a rounded transition would be an independent check; the Abaqus
  models at hand have a sharp one.
