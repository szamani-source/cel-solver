# compactionColumn: powder that packs under its own weight

Compaction: loose powder gets denser under load and stays dense. One metre of it settles by
75 mm under its own weight, denser at the bottom than at the top. Use it as the template for
powders whose bulk density depends on the load.

## What this case teaches

- Two numbers make the material compact: `capLambda`, the slope of the compression line, and
  `capP0`, the pressure where it starts. Both come from an oedometer or a shear cell test.
- `rho` is the density as poured, before the powder carries any weight.
- The cap remembers the highest pressure of its life. Apply gravity slowly (`gravityRamp:
  2.0`), or the bounce of the first moment packs the powder too much for good.
- Without wall friction the vertical stress is the full weight above, so the result can be
  checked by hand. With wall friction the stress levels off (Janssen) and so does the
  density.

More: [material](../../LESSONS.md#material), [the state before opening](../../LESSONS.md#the-state-before-opening).

## Setup

A column of loose powder, 1 m high and 600 kg/m^3, settles under its own weight between
smooth walls. Each layer packs along the compression line of the powder until it carries the
weight above it.

| | |
| --- | --- |
| Powder | 600 kg/m^3 as poured, E 2 MPa, nu 0.3, phi 30 deg, c 0 |
| Compaction | `capLambda` 0.03, `capP0` 100 Pa: volume strain 0.03 ln(p/100 Pa) |
| Walls | smooth, so that the stress is the full weight above |
| Gravity | comes on over 2 s, damping 100 1/s all the time |
| Mesh | 2 x 55 cells of 20 mm, one cell deep |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The yield surface of the friction law is closed by a cap on the pressure side. When the
  pressure passes the cap, the cap moves out and the volume shrinks for good (decision
  0113).
- The cap pressure is a field like the stress and is carried with the material (`pc`).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/compactionColumn
./Allrun          # 3 s simulated, about 11 s
python3 plot.py   # compaction.png
./Allclean
```

## Expected results

![Density and stress over the height of the column](compaction.png)

Density and stress over the height, against the compression line and the weight above.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Density, top to bottom | 600 to 668 kg/m^3 | within 0.2 % of the compression line |
| Settlement of the surface | 75.2 mm | 75.4 mm by hand |
| Sideways to vertical stress | 0.43 | nu/(1 - nu) = 0.43, uniaxial compression |

Run of 2026-12-30 with 2.4.0.

- If the density is too high near the bottom, gravity came on too fast.
- The top cells are only partly filled. `plot.py` leaves them out.
- The case check ends with `verdict: FAIL` because the 20 mm cells are too coarse for a shear
  band at a rough wall. The walls here are smooth and nothing shears along them, so no band
  forms. With wall friction, follow the check.

## Make it your own case

- In a silo, put `capLambda` and `capP0` into the `material` block of its `celSetup.yaml`.
  Nothing else changes.
- Do you need it? Only if the density changes by more than a few per cent between filling
  and full load. Grain and dry sand do not need it.
