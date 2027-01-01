# 0228: A steady stress step is known after a few crossings

Date: 2027-01-01. Status: accepted. Completes 0163 and 0206.

## Context

With 0206 the lasting part D of the stress-jump velocity d stays out of the strain. D is a running mean over T = 100 wave crossings of a
cell. Until it has caught up, the rest d - D moves stress: in total D times that time, however slowly the load comes on. That spread the
step at a hopper corner over two to three cells, above the corner 26 kPa where finite elements give 22 (`test_corner_creep.sh`, 150 mm cells). 0206
took this as the price of the damping of the waves: with T = 30 a wave along the diagonal of 3D cells grows, with T = 10 the order falls.

## Decision

The mean catches up faster where it is large beside the slip of the material, by the factor

    1 + k D^2/(D^2 + (0.3 v)^2),   k = `stressJumpCatchUp` = 30,

v the largest difference of the velocities of two neighbour cells within three cells. A steady stress step makes a D that no motion goes with; the
memory is then down to T/31. A wave has a mean far smaller than the differences of the speed that make it, a silo that flows too:
there the memory stays T, the waves keep their damping, and the outlet keeps what 0206 and 0212 left it. Beside a sliding band D is an eighth of
the slip or less (0207), and the factor is at most 5.

`stressJumpCatchUp 0` gives the step of 2.4.0. It is the default where `stressExchange` is 0, see below.

## Results

Silo of `test_corner_creep.sh` at rest, 150 mm cells, gravity in 0.5 s (0229), pressure on the wall [kPa], means over 1 to 3 cells:

| | below the corner | above it | 3 to 4 m above |
|---|---|---|---|
| finite elements | 73.8 | 22.4 | 14.4 |
| version 2.4.0 | 67.1 | 25.9 | 13.8 |
| now | 71.5 | 22.2 | 13.8 |

- All checks of `test_lagrange_step.sh` pass with the same limits: order 2.0 to 2.3, no growth along the diagonals in 2D and 3D, 1, 2 and 4 processors the same
  to 5e-15.
- What is left is the first row above the corner. The mean velocity of two cells at a face sees a step over two cells where a
  finite element sees it over one.

## Other forms

- The slip without the factor 0.3: two thirds of the gain. With 0.1 the blocks beside a thin sliding band (`test_slip_band.sh`) carry an uneven stress.
- |D|/(|D| + |d - D|) instead of the slip, so the sign of D alone: the largest gain at the corner, and all wave checks pass, but the blocks beside the
  band are uneven: long waves in the layer count as lasting, and their damping goes.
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
