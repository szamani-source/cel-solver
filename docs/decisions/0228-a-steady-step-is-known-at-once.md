# 0228: A steady stress step is known after a few crossings

Date: 2027-01-01. Status: accepted, completed by 0233 (only while the bed settles). Completes 0163 and 0206.

## Context

With 0206 the lasting part D of the stress-jump velocity d stays out of the strain. D is a running mean over T = 100 wave crossings of a
cell. Until it has caught up, the rest d - D moves stress: in total D times that time, however slowly the load comes on. That spread the
step at a hopper corner over two to three cells, above the corner 26 kPa where finite elements give 22 (`test_corner_creep.sh`, 150 mm cells). 0206
took this as the price of the damping of the waves: with T = 30 a wave along the diagonal of 3D cells grows, with T = 10 the order falls.

## Decision

The mean catches up faster where it is large beside the slip of the material, by the factor

    1 + k D^2/(D^2 + (0.3 v)^2),   k = `stressJumpCatchUp` = 30,

v the largest difference of the velocities of two neighbour cells within three cells. A steady stress step makes a D that no motion goes with; the
memory is then down to T/31. A wave has a mean far smaller than the differences of the speed that make it:
there the memory stays T and the waves keep their damping. Beside a sliding band D is an eighth of
the slip or less (0207), and the factor is at most 5.

Where material flows the long memory stays. There a step has stood long enough to be known, and the outlet keeps what 0206 and 0212 left it.
The speed V of the material adds V^4/w^2 to v^2, with w = 30 `quietSpeed` sqrt(g h), by default 0.3 sqrt(g h), the speed after a fall over 0.045 of a cell:
82 mm/s on 7.5 mm cells, 0.36 m/s on 150 mm cells. A bed that settles is far slower. V is the largest speed within three cells, as in 0227.

Once the bed stands the memory is long again (0233).

`stressJumpCatchUp 0` gives the step of 2.4.0. It is the default where `stressExchange` is 0, see below.

## Results

Silo of `test_corner_creep.sh` at rest, 150 mm cells, gravity in 0.5 s (0229), pressure on the wall [kPa], means over 1 to 3 cells:

| | below the corner | above it | 3 to 4 m above |
|---|---|---|---|
| finite elements | 73.8 | 22.4 | 14.4 |
| version 2.4.0 | 67.1 | 25.9 | 13.8 |
| this decision alone | 71.1 | 23.6 | 13.8 |
| now (with 0233) | 71.6 | 23.7 | 13.8 |

- All checks of `test_lagrange_step.sh` pass with the same limits: order 2.0 to 2.3, no growth along the diagonals in 2D and 3D, 1, 2 and 4 processors the same
  to 5e-15.
- The short memory needs 0227 beside it. While the memory was long, little of a steady step had turned into the lasting part. Now all of it has,
  and with it the alternating part of 0207 grows, which took a dip beside a peak for a zigzag and carried real stress away at rest: the
  stress at the floor beside an STL wall grew to 8 % above that at a mesh wall (`test_stl_wall_rest.sh`, limit 6 %). Without that part at rest it is 3 to 4 % and steady.
- What is left is the first row above the corner. The mean velocity of two cells at a face sees a step over two cells where a
  finite element sees it over one.

## Other forms

- The slip without the factor 0.3: two thirds of the gain. With 0.1 the blocks beside a thin sliding band (`test_slip_band.sh`) carry an uneven stress.
- |D|/(|D| + |d - D|) instead of the slip, so the sign of D alone: the largest gain at the corner, and all wave checks pass, but the blocks beside the
  band are uneven: long waves in the layer count as lasting, and their damping goes.
- The slip alone, without the speed of the material: 0.3 kPa closer at the corner. But in a hopper that flows the memory gets shorter too, and
  the slow cells at the edges of the outlet run faster. In `test_air_impeded.sh` (plane, 60 mm slot) the outflow of dry sand went up by 3 % for some grain
  sizes and not for others, so the rates no longer rose evenly with finer grains: 5.4 % off the trend of Beverloo, limit 2 %.
  Now they are those of 2.4.0 to 0.1 % for 1 and 0.5 mm.
- w a third of that, 0.1 sqrt(g h): the bed that settles in `test_corner_creep.sh` counts as flowing for a while, 70.4 kPa below the corner.
- The speed of the material instead of its slip: a bed that settles as a whole moves faster than its D, and most of the gain is lost.
- A shorter memory for all faces, T = 10: the same gain, but the order of the waves falls and a wave along the diagonal of 3D cells grows (0206).
- A switch with the fourth or eighth power of the ratio, so that flowing material is left alone: the eighth power loses the corner
  (68.8 below it), the fourth just keeps it (70.1, -5.0 %) and brings nothing for the tank below.

## Not without the exchange

The default is 30 only where `stressExchange` is on. With the older rules (`stressExchange 0`, wall rules and outlet rules from before 2.3.0)
it stays 0, the step of 2.4.0. `test_stl_silo.sh` part c has these rules in soft sand on 5 mm cells. With the faster memory the tank with STL
walls empties 79.4 kg/s per metre against 75.8 with mesh walls (limit of the difference 3 %), without it 76.5 against 77.1. Half of
it comes from the stress at rest when the outlet opens, half from the slow corners beside it, nothing from the sand that flows: with the speed of the
material added to its slip it stays, and so it does with the cut cells or the wall faces left out.

The exchange is what takes the error of the waves out of the stress along the faces (0168), and the shorter memory leaves more of it there.
With the exchange switched on in the same case the two tanks give 78.8 and 76.8 (2.5 %).
