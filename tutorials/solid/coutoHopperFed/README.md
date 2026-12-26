# coutoHopperFed: a silo filled and fed through an inlet

Material comes in through a round opening in the lid, falls, lands on the heap and spreads,
first into the closed silo, then while it discharges. Use it as the template for filling a
silo, for a silo that runs through, and for any stream that falls onto something.

## What this case teaches

- `inletDiameter` and `inletRate` cut the inlet out of the lid. It must end inside the silo
  wall: with the whole lid as the inlet a part of the feed falls behind the wall. The log
  warns of it.
- A stream gets faster as it falls, so it gets thinner: at depth h the speed is sqrt(v^2 + 2
  g h), and the filled share of a cell is v over that. Partly filled cells in the stream are
  right.
- `inletMaxPressure` lets the feed stop by itself when the heap reaches the lid. Without it
  the inlet goes on pushing, and the pressure rises without end.
- The settling damping acts on the material placed at the start, never on the feed. To calm
  the silo after a fill, set `dampingStart` to the time the feed ends.
- The rule `looseFall` makes the fall of a thin stream right. It is on by itself in a case
  with an inlet (decision 0173).

More: [the state before opening](../../LESSONS.md#the-state-before-opening), [symptom, cause, cure](../../LESSONS.md#symptom-cause-cure).

## Setup

The wheat silo of [coutoHopper](../coutoHopper/README.md): a cylinder of 1.0 m on a hopper
of 34.3 deg with an outlet of 0.35 m. It starts filled to 1.6 m. From the start 120 kg/s
fall in through a round inlet of 0.4 m, from 0.9 m above the fill. The outlet opens at 0.6
s; the silo then loses about as much as it gets.

| | |
| --- | --- |
| Silo | diameter 1.0 m, cylinder 2.0 m, hopper 34.3 deg from the vertical, outlet 0.35 m |
| Inlet | 0.4 m asked, 0.388 m on the nearest mesh line; 120 kg/s, which is 1.18 m/s; at most 1000 Pa |
| Material | wheat, Drucker-Prager with the plane-strain fit: rho 856 kg/m^3, E 1 MPa (ten times softer than the grain, for a shorter run), nu 0.3, phi 30.17 deg, psi 1 deg, c 0 |
| Walls | STL shell, friction coefficient 0.2 |
| Mesh | wedge of 5 deg, 2,848 cells: 12 mm rows at the outlet, 35 mm under the lid |
| Times | outlet opens at 0.6 s, end at 2.5 s |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The inlet face moves in at its speed, and the space it sweeps is filled with material at
  the density of the feed.
- A falling cell that is partly filled passes on its share times its speed. Where the stream
  lands, only the material enters the heap, not the air of the stream (`looseFall`).
- Falling material and the heap are in contact as soon as the gap between them closes, so
  the heap keeps the density of the feed. Up to version 2.2.3 a landing stream packed up to
  24 % too dense (decision 0180).
- The field `fed` tells which share of a cell came in through the inlet. It shows in
  ParaView how the feed spreads.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/coutoHopperFed
./Allrun          # 2.5 s simulated, 4 processors, about 20 minutes
python3 plot.py   # snapshots.png, stream.png, balance.png
./Allclean
```

## Expected results

![The stream falls and heaps up, then the silo discharges](snapshots.png)

How full the cells are. The stream gets thinner as it falls, heaps up in the middle, and
goes on while the silo discharges (from 0.6 s).

![Speed and filled share of the stream against free fall](stream.png)

The stream at 0.5 s against free fall.

![Mass fed, discharged and in the silo](balance.png)

Mass fed and discharged, and the mass in the silo.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Speed of the stream from 0.1 m below the inlet on | within 2.2 % | free fall, sqrt(v^2 + 2 g h) |
| Discharge with the feed on | 136 kg/s | 110 to 131 kg/s from Beverloo; at most 150 from the hour-glass theory |
| Density of the heap above the hopper | 773 to 862 kg/m^3 | 856, the feed |
| Mass fed, discharged and left | balance to 3e-13 |  |

Run of 2026-12-26 with 2.3.0.

- The first cell under the inlet is off by up to 8 %: the speed changes much within its 35
  mm.
- No cell is denser than the feed by more than 0.7 %. The looser part (773) is the flank of
  the heap, 0.25 to 0.3 m from the axis: the material sheared as it spread, and shear
  loosens it with a dilation angle above zero.
- The heap keeps moving a little for as long as it is fed. Judge stresses at rest only after
  the feed has ended and `dampingStart` has calmed it, some 0.2 s later.
- This mesh is coarse and the grain is soft. For wall stresses take the mesh and the
  stiffness of [coutoHopper](../coutoHopper/README.md).

## Make it your own case

- Fill an empty silo: a small `fillHeight`, `inletEnd` when enough has come in,
  `dampingStart` at the same time (in `run`), and `openTime` 0.2 s later.
- A feed in kg/s (`inletRate`) or as a speed (`inletSpeed`). The speed is the rate over
  density and area; keep it below about 1.5 m/s or make the inlet wider.
- With gas or temperature: add the sections `gas` and `thermal` of
  [cylindricalSilo](../../solidFluidThermal/cylindricalSilo/README.md). The feed enters at
  the start temperature `T0`; `fixedT: inlet=360` sets another. With gas the falling stream
  comes out too narrow, see the inlets section of the manual.
- Another shape: in a case with your own mesh give a side the role `inlet`
  ([importedMesh](../importedMesh/README.md)), or write `inlets` in
  `constant/materialProperties`.
- Rows of 10 to 20 cells along the fall are enough for the stream; finer ones matter only
  where it lands.
