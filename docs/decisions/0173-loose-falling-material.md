# 0173: Loose falling material and its landing

Date: 2026-12-25. WP 3.7d. Reported by Sia for a solid inlet on the Couto silo: "in a dilute phase it
becomes problematic and upon landing it became too dense".

## Context

A stream that falls from an inlet speeds up, so it thins out: at depth h below an inlet of speed v
the free fall speed is U = sqrt(v^2 + 2 g h) and the filled share of a cell alpha = v/U. In the
Couto silo that is 0.9 at the inlet and 0.3 after a fall of 0.6 m.

The rules for partly filled cells (0021) take the material of such a cell as one solid slab that
lies against the fuller neighbour (rule 2), and the remap passes on what of the slab lies in the
swept region (rule 6). This is exact for a block that moves through void. For a thin stream it is wrong
twice:

- Where the stream gets thinner downwards the slab leans up, away from the face it should fall
  through. Nothing leaves until the cell is full.
- Where the next cell down holds more, the slab lies on the lower face and is handed on as if the cell
  were full: 1/alpha times too fast, down to a trace.

Measured before the change: in a tall box (1 m, 10 mm cells, inlet 0.4 m/s) the stream was solid clumps with
gaps of 0.4 m between them, 30 % off in speed, centre of mass 29 % too low. On the Couto
silo it carried the right mass at 1.2 to 1.6 m/s where free fall has 1.8 to 3.7.

The landing has a fault of its own. Fast material can bring more volume into a cell than the cell
holds. The remap then sets alpha to 1 and keeps the mass (decision 0133, F.8c): a compaction without any
stress, so nothing pushes it out again. In version 2.2.3 a stream that fell 0.8 m (E 10 MPa, 10 mm
cells) packed up to 24 % too dense, 4 % on average, at zero pressure.

## Decision

With `looseFall` (materialProperties; default yes in a case with `inlets`, else no) a cell is loose if
it holds between a trace and 99 % and falls faster than half of sqrt(g h), h its own height. Along
gravity a loose cell is treated by what is above and below it (`looseSides`, eulerianSolidLagrange.C):

1. **In the stream it is spread**: the flux through the lower face is alpha U, as for any
   dispersed phase. Where the stream pulls apart, the face moves with the material that comes from
   above, not with the cell below.
2. **At the front** (less than a tenth of the fraction above) its slab stays up until enough has arrived, so
   the front stays within about two cells.
3. **Where it lands** (material below that does not fall, or a wall) its slab lies on the lower
   face, the face carries no stress, and it moves with the mixture alpha U + (1 - alpha) U_below. Then
   only the material enters the cell below and the stream's void stays outside.
4. Next to a full cell, for the last of a stream with nothing above it, and for traces below 1e-6, the old
   rules hold: they are right for solid blocks, and nothing is left hanging in the air.

`overfillStress` (0133, so far off by default) gets a third form, `landing`, the default in a case with
`inlets`. A cell that receives more than it holds (alpha > 1 before the clip) takes the excess as elastic
compression, so its pressure pushes it out,

- only where fast material hits: the two sides of a face close in faster than sqrt(g h), h the distance of
  the cell centres; those two cells and three more in every direction count (`hitCells`). Since decision
  0178 only faces across gravity count, with the upper side falling that fast;
- only the part that makes the cell denser than its stress explains:

      e = min( ln(alpha), ln( rho / ( rho0 (1 + p/K) max(1, exp(-tr(epsP))) ) ) ),  sigma -= K e I  for e > 0

`yes`, the form of 0133, takes all of ln(alpha) everywhere. In a dense flow cells are over- and underfilled
in turn by small amounts, and only the first add stress. That pumped pressure into the flowing silo: the
tutorial `siloFed` (E 10 MPa) gave 47 kg/s/m, against 62 before and 60.6 now (the unfed tank gives 60.2). With the second condition
alone the rate jumped between 47 and 65. The density that the stress explains is the one the nearly full
cells use already (0044, 0048). `max(1, ...)` lets loosened material pack again up to rho0 without stress and
keeps the compaction of the cap (0113).

Point 3 is needed. With point 1 alone the lower face moved at U and pushed (1 - alpha) U dt of
void into the landing cell in each step. That void closed, then the material was squeezed, then the
remap brought new void: 88 kPa in a cell that carries 200 Pa, and a heap 4 to 7 % too dense.

## Results

| Check | Before | Now | Exact |
| --- | --- | --- | --- |
| Tall box: speed over 0.05 to 0.6 m | 30 % off | 0.5 % | free fall |
| Tall box: mass flux in each row | 310 % off | 3.3 % | v |
| Tall box: fall of the centre of mass at 0.38 s | +29 % | +1.5 % | v t/2 + g t^2/6 |
| Box of 0060: density of the heap | +0.9 % | -0.5 % | the inlet's |
| Stream landing after 0.8 m, E 10 MPa: densest cell; mean | +24 %; 4 % | +0.3 %; 0.1 % | 0 |
| Couto silo: speed 0.6 m below the inlet | 1.57 m/s | 3.56 m/s | 3.56 m/s |

Each of the two alone is not enough for the landing: with `looseFall` alone the densest cell is 7 % off, with
`overfillStress` alone 14 %, because the old stream lands in clumps.

## Alternatives not taken

- Spreading every cell between two partly filled ones (the 0.5 rule of 0028 without its limit):
  it also acts on resting surfaces and in silos without a stream, whose results are validated.
- `overfillStress yes` with inlets: see above. It stays for the fluidised dam break, which was validated with it.
- `overfillStress landing` for all cases: nothing lands fast in the validated silos, and their results stay
  as they are.
- Marking only the cells below the impact: material thrown aside by the stream stayed 5 % too dense.
- `looseFall` on for all cases: material that has left an outlet inside the mesh would fall better too, but all silo
  results would have to be made again. `looseFall yes` switches it on there.

## Consequences

- `tests/test_silo_inlet.sh` checks the stream (6, 7) and the density where it lands (8); version 2.2.3 fails all
  three. `tests/test_inlet.sh` checks the density of the heap at rest,
  `tests/manual/test_fed_silo_stiff.sh` that a feed does not change the discharge at E 10 MPa.
- Cases without inlets do not change. Cases with inlets do: `siloFed` was run again.
- The front of a stream smears by the upwind flux: about 0.15 m after a fall of 0.8 m on 10 mm cells.
