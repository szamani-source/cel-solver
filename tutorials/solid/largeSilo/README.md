# largeSilo: a large silo that empties with calm stresses

A silo 4 m wide and 12 m high stands on a steep cone and empties through an opening of 0.4 m. In a silo of
this size the stress in the cone swings several times a second between almost nothing and twice its mean, unless one
setting calms it. This tutorial runs the silo twice, with it (`case`) and without it (`usual`), and
compares both with theory, and the silo at rest with a finite element model.

## What this case teaches

- [Why the stress swings in the cone of a large silo](#the-swings-and-the-cure), and the cure: `slowFlowMin 0.1`.
- What to change when a silo is some metres wide: cells, wall shell, ramp of gravity, damping.
- How to read a stress while a silo empties: a mean over a second or more, with its swing, never one moment.

More: [flow rules](../../LESSONS.md#flow-rules), [judging a result](../../LESSONS.md#judging-a-result).

## Setup

The silo starts full. Gravity comes on over 0.5 s with the outlet closed, and the sand comes to rest. The outlet
opens at 1.0 s, and the silo empties for 2 s.

| | |
| --- | --- |
| Geometry | template `conicalHopper` of `celfoam setup`: cylinder 4.0 m wide and 8.0 m high, cone 25 deg to the vertical, outlet 0.4 m, sharp corner |
| Material | dry sand of Ding et al. (2013): bulk density 1370 kg/m3, friction angle 36 deg; E 10 MPa, nu 0.3, dilation 1 deg, no cohesion; Drucker-Prager cone matched in plane strain |
| Walls | friction coefficient 0.40, measured by Ding et al. for this sand on stainless steel |
| Mesh | 1,952 cells on a 5 deg wedge: rows of 25 mm at the outlet, 80 mm at the top of the cone, 200 mm in the cylinder, 12 columns |
| Run | outlet opens at 1.0 s, end 3.0 s, writes every 0.05 s |

The silo itself is an example, not a built one. What differs from a small silo such as [conicalSilo](../conicalSilo/README.md):

| Setting | Here | Small silo | Why |
| --- | --- | --- | --- |
| Cells | 12 columns; rows of 25 mm at the outlet, 80 mm at the top of the cone, 200 mm in the cylinder | rows of 4, 12 and 25 mm | Cells of one grain are out of reach, so `celCheck` reports FAIL for the outlet and the walls. The flow is then an estimate, see [Expected results](#expected-results) |
| `gravityRamp` | 0.5 s | 0.1 s | At least 4 H/c, the time of one swing of the whole bed (H height, c wave speed). A shorter ramp hits the bed, and it keeps too much stress. `celCheck` prints the number |
| `damping` | 25 1/s | 100 1/s | The waves of a tall bed are slower |
| `slowFlowMin` | 0.1 | 0.01 | The cure below |

**Leave the wall shell thin.** `thickness` and `bufferCell` stay as in a small silo. A mesh line runs along the middle of the shell. In a thin shell
the wall stays beside that line from the outlet to the top. In a shell of 150 mm the wall crosses three columns of the cone at a slant, and
the wall stress at rest gets a dip of a tenth at each crossing. The thin cells outside the wall cost a quarter more steps.

## The swings and the cure

**What you see.** Without the cure the vertical stress in the cone jumps up and down, several times a second. At 1 m above
the outlet its mean is 6.6 kPa, and it goes from 0.9 to 12 kPa. A picture of one moment looks noisy, and the wall
load of one moment means nothing.

![Stress in the cone over time, with and without the cure](swings.png)

**It is not noise of the grid.** The whole width of the cone goes up and down together. These are pressure waves that start at
the outlet and run up through the bed. A finer mesh does not remove them.

**The cause.** Between flowing cells the silo rules take away nearly all of the elastic damping (`slowFlowJump`, down to a
hundredth), because in full it works at the speed of sound and holds slow sand back (decision 0138). A hundredth is too little for
a large bed: a pressure wave hardly fades on its way up. The waves pull the sand apart here and there. A cell of
cohesionless material that is stretched loses its stress and opens a gap. At any moment one cell in seven of the cone holds
such a gap, most of them less than a thousandth of the cell. It carries nothing until the gap has closed. So the sand above it falls and
hits, and the hit sends the next wave. Each hit also loads the sand more than its weight does, so the *mean* stress gets too high as well.

**The cure.** One line in `constant/materialProperties`, or in the `material` block of the setup file:

```
slowFlowMin     0.1;
```

At least a tenth of the elastic damping now stays between flowing cells, ten times as much as by default. The waves fade, and the
outflow stays the same. More is not better: in another large silo 0.3 calmed the cone little more and took a fifth of the outflow.

**When to use it.** For a silo some metres wide or high, or whenever the stress in a hopper swings so much that means over a second
differ. It is not part of `rules: recommended`, so write the line yourself. It works in every version since 2.0.

**What it does not do.** The swings get smaller, they do not vanish. Real silos pulsate too. Compare means over a second or more.
In a larger silo than this one the line calmed only the lowest part of the cone, and the mean above it stayed too high.

Full account, with what was tried and rejected: decision 0236.

## Numerics

- Explicit Lagrange step plus remap, `maxCo 0.4`.
- `rules: recommended`: mu(I) friction with `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`, `fullBlend`, and the
  slow-flow options `yieldShearJump no`, `slowFlowJump yes`, `fullBlendVoid (0.02 0.2)` (decision 0185).
- `slowFlowMin 0.1` in `case` only.
- Gravity ramps in over 0.5 s, and the velocity is damped until the outlet opens.

## How to run

```bash
celfoam tutorials ~/celfoam-cases && cd ~/celfoam-cases/solid/largeSilo
./Allrun          # both runs side by side, 2 processors each
./Allrun 0.002    # a short check
./Allrun 3 1      # on one processor each
python3 plot.py   # swings.png, wall-stress.png, snapshots.png and table.txt
./Allclean
```

In a source checkout run the same commands here after sourcing OpenFOAM and building
celFoam. A stopped run continues from its last write: run `./Allrun` again.

## Expected results

Means from 0.5 to 2 s after the opening, vertical stress of a whole row in kPa. Behind +- is the standard deviation over time, the
size of the swing. Two runs never swing alike. A second pair, on two processors each, gave median swings of 33 % and 13 %,
outflows of 299 and 300 kg/s, and means up to 1.3 kPa from these without the cure and up to 0.4 kPa with it.

| Height above the outlet | Without the cure | With the cure | Theory (Jenike) | Theory (Walters) |
| --- | --- | --- | --- | --- |
| 0.5 m | 3.4 +- 1.9 | 3.6 +- 0.8 | 4.2 | 2.6 |
| 1.0 m | 6.6 +- 2.8 | 6.3 +- 1.0 | 6.4 | 4.2 |
| 1.5 m | 10.2 +- 3.1 | 7.7 +- 1.3 | 8.6 | 6.0 |
| 2.0 m | 11.9 +- 3.4 | 10.3 +- 1.8 | 10.9 | 8.6 |
| 3.0 m | 23.8 +- 2.4 | 24.2 +- 2.1 | does not hold here | 21.0 |
| Swing, median of the cone | 31 % of the mean | 16 % | | |
| Outflow | 299 kg/s | 298 kg/s | | 252 (Beverloo, C 0.58) |

- **The cure halves the swings and leaves the outflow as it is.** Above 3 m both runs are equal: there the sand hardly swings.
- **At rest the wall stress is that of an independent finite element model**, within 3 % from the outlet to a height of 10 m. Half a metre
  on both sides of the corner it is up to 20 % off, because the jump there is spread over the cells beside it. In the top 1.5 m, where the stress is small,
  the two differ by less than 1 kPa (`finite-elements.txt`, made by `tests/validation/silo/rest_fe.py --silo large`).

![Stress on the wall at rest and while the silo empties](wall-stress.png)

- **While it empties** the wall stress follows Janssen in the cylinder and Walters in the cone. The mean vertical stress in the lower
  half of the cone is that of Jenike's radial stress field, within 14 % at 0.5 m and within 11 % above it. That theory solves the equilibrium of the
  flowing cone in full. Walters looks at whole slices and has to guess how the stress spreads over the width. Here that guess puts twice the mean stress at the wall, the full
  solution 1.5 times, so Walters gives too low a mean (decision 0240).
- **The outflow is 18 % above Beverloo.** The cells at the outlet cause it: the Couto silo also gives about 20 % too much with rows of
  25 mm ([LESSONS](../../LESSONS.md#mesh)). Use finer cells there when the rate counts.

Run time on four cores: about 25 minutes with 2 processors for each run, 35 minutes with one.

## Your own large silo

1. Copy this folder and change `geometry`, `walls` and `material` in `celSetup.yaml`.
2. Set the cells: 8 or more across the outlet radius, rows that grow slowly upwards. `celCheck case` names the cell that sets the
   time step.
3. Set `gravityRamp` to the value that `celCheck` prints or more, and open the outlet after about twice that.
4. Let it empty for 2 s or more, and take means. Compare the mean in the cylinder with Janssen, in the lower half of the cone with Jenike, above it with Walters, and the outflow with
   Beverloo (`tools/conical_silo_theory.py`). `plot.py` does all three: change the numbers at its head.
5. Repeat on finer cells before you use a number.

## References

- S. Ding, J.M. Rotter, J.Y. Ooi, G. Enstad, D. Xu (2013). Normal pressures and frictional tractions on shallow conical hopper walls
  after concentric filling: predictions and experiments. Chemical Engineering Science 89, 264-272,
  doi:10.1016/j.ces.2012.11.028. Values used: bulk density, friction angle, wall friction.
- A.W. Jenike (1964). Storage and Flow of Solids. Bulletin 123, Utah Engineering Experiment Station (radial stress field).
- R.M. Nedderman (1992). Statics and Kinematics of Granular Materials. Cambridge University Press (Janssen, Walters, Beverloo; radial stress field in chapter 7).
