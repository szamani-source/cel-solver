# directShear: virtual direct shear box and wall shear test

Two laboratory tests run as celFoam cases: a direct shear box at three normal loads and a wall
shear test (sample slid over a wall plate). They are the virtual tests of material calibration
(WP CAL.5a, decision 0220): run them with your material and compare with the lab, or check that a
set of material values gives the friction you mean. The setup tool writes both from short input
files, templates `shearBox` and `wallShear`.

## What this case teaches

- A lab test checks the material model, not the flow. The shear box gives the friction of the
  material, the wall shear test the friction of the wall. Each one is compared with its closed form.
- In plane strain a Mohr-Coulomb material with no dilation gives tau/sigma = sin(phi) on the split
  plane, not tan(phi) (Davis 1968). With psi = phi it is tan(phi). The tool prints the right one
  (`tools/virtual_shear.py`). A lab reports tan of a "friction angle" from the same line: for
  phi = 30 and psi = 0 that angle is 26.6 deg.
- Report the friction as the slope of the tau-sigma line through all loads, as a lab does. One load
  alone carries a small extra stress that does not grow with the load (0.5 to 0.6 kPa here).
- The normal load comes from a free rigid platen with a force (`force` in `constant/rigidBodies`)
  and guided sideways with the frame (`guide`). A surface load patch on a free surface is not a
  good platen: material can pass through it.
- Settle first, then shear: damping is on until the frame starts and off after
  (`dampingEnd`), so it does not add to the shear stress.
- Shear slowly. At 20 mm/s the box reads 5 to 7 % high, at 10 mm/s 2 %, at 5 mm/s 1.4 % (50 kPa).
  The extra is the damping of the stress waves in the material. Halving the cells changed less.
- Keep the material stiff beside the load (E / sigma above 500). A soft sample squeezes and
  the box reads low at the high load (-6 % at E/sigma 100).
- The platen face sits 52 % up a cell row, not on a mesh line (a wall face on a mesh line pumps
  stress, [walls](../../LESSONS.md#walls-corners-and-outlets)).

More: [material](../../LESSONS.md#material), [checks against theory](../../LESSONS.md#judging-a-result).

## Setup

| | |
| --- | --- |
| Box | 60 mm wide, 20 mm of sample, split 10.5 mm up; lower box fixed, upper frame moves at 10 mm/s after 0.02 s of settling, 1.6 mm in all |
| Load | rigid platen, a free body with the normal force: 25, 50 and 100 kPa (`sb25`, `sb50`, `sb100`) |
| Wall shear | the same frame on a plate with 15 deg wall friction, 50 kPa (`ws15`, from `wallShear.yaml`) |
| Material | Mohr-Coulomb, phi 30, psi 0, c 0, E 50 MPa, nu 0.3, rho 1600 kg/m^3; no gravity |
| Walls | box and frames smooth, platen rough (phi) |
| Mesh | 2 mm cells, 10 rows over the sample, one cell deep |

The inputs are `celSetup.yaml` (shear box) and `wallShear.yaml`, with a comment on every line.

## Numerics

- Frames and platen are rigid STL bodies that cut the cells. The shear force is the sum of the
  forces of the material on the bodies (`postProcessing/bodyForces.dat`), the normal stress the
  platen force plus its weight over the area.
- The time step is set by the stiffness: E 50 MPa and 2 mm cells give 4 microseconds, 45,000 steps.
- The curves step where a frame edge crosses a cell face (0.65 and 1.0 mm). The value at the end
  is the mean over the last third of the travel.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/directShear
./Allrun          # four runs side by side, about 3 minutes
python3 plot.py   # shear.png
./Allclean
```

## Expected results

![tau/sigma against travel, and the tau-sigma line of the three loads](shear.png)

Left: tau/sigma against travel for the three loads and the wall shear test; dotted the closed form.
Right: shear against normal stress at the end of the test, with the fitted line and Mohr-Coulomb.

| Quantity | celFoam | Theory |
| --- | --- | --- |
| Shear box, slope of the tau-sigma line | 0.513 (+2.6 %) | sin(phi) = 0.5 (Davis 1968; point driver the same) |
| Intercept of the line | 0.64 kPa (1.1 % of the mean load) | 0 (c = 0) |
| Shear box, tau/sigma at 25, 50, 100 kPa | 0.536, 0.528, 0.519 | 0.5 |
| Wall shear, tau/sigma | 0.270 (+0.8 %) | tan(15 deg) = 0.268 |

Run of 2027-01-01 with 2.4.0 and WP SC.21 to SC.24. `tests/test_virtual_shear.sh` runs these four cases and checks the
slope within 5 %, the wall friction within 2 %, every load within 8 % and the mass.

- The low load reads 7 % high: the extra 0.6 kPa does not grow with the load. Its source is not
  pinned down yet (frame edges sweeping the sample is the first suspect).
- The peak before the end is the frame accelerating the sample; a material with no softening has
  no real peak.
