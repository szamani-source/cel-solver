# 0236: Granular material loosens a little before it separates

Date: 2027-01-02. Status: accepted as a setting, off by default. Extends 0021 (rule 5) and 0138.

## Context

While a large silo empties, the stress in its hopper swings from one moment to the next by as much as its mean. Small silos do not show it. Abaqus runs of small silos do not either,
and a published Abaqus model of a silo 4 m wide does: its authors compare averages over the first 60 s (Wang et al., "A numerical study of wall pressure and granular flow in a
flat-bottomed silo"). Real silos pulsate too, but nothing says that they do it by this much.

## Finding

The swings are pressure, the whole width of the hopper together, 4 to 20 Hz. They start at the outlet. They are waves of the whole bed, not a pattern of the grid.

What feeds them: 20 to 30 % of the cells in the hopper hold a little void, most of them less than 0.1 % of the cell. By decision 0021 a cell that is stretched unloads to zero stress, then opens void, and a cell
that is pressed closes its void first. So a cell with a trace of void carries nothing, and the sand above it falls until the gap has closed, and hits. Every hit sends a wave up, and the wave opens the next gaps.
Dense sand does not do this. It dilates by a percent or two before the grains lose contact.

Tried and rejected: a bulk viscosity (calms, but slows a 0.4 m tank by 30 % and a conical silo by 19 %), the same from the true volume rate (does not calm), damping of the part of the velocity that
changes in time (slows the start), friction that depends on speed, other wall friction, stiffer sand.

## Decision

- New entry `loosening` in `constant/materialProperties`, default 0: nothing changes. With `loosening l` the remap counts a cell as full when its void is at most `l` and its density stays above
  (1 - l) of the packed density at its pressure. The void becomes lower density. The mass stays the same, and a cell with more void separates as before.
- For large silos: `loosening 0.01` together with `slowFlowMin 0.1` (least share of the normal damping between yielding cells, default 0.01). Each alone does not hold the swings down: with `loosening`
  alone they come back after about 0.6 s.
- Not part of `rules: recommended`. The setup tool offers it on its Numerics tab.

## Results

A round silo 4 m wide and 12 m high on a cone of 25 degrees, sand with a friction angle of 40 degrees, 984 cells, 0.5 to 1.2 s after the outlet has opened (`tests/manual/test_hopper_swings.sh`, two runs of each
kind that differ in the time step). Mean over the row and its standard deviation in time, vertical stress in kPa:

| height above the outlet | without | `loosening 0.01; slowFlowMin 0.1` | theory (Walters) |
|---|---|---|---|
| 0.5 m | 2.7 +- 2.9 | 3.3 +- 1.0 | 2.7 |
| 1.0 m | 7.6 +- 4.6 | 5.9 +- 2.1 | 4.2 |
| 1.5 m | 8.9 +- 5.7 | 8.0 +- 2.9 | 6.1 |
| 2.0 m | 12.0 +- 5.6 | 9.1 +- 3.6 | 8.8 |
| median swing of the hopper | 54 % | 28 % | |
| outflow | 318 kg/s | 318 kg/s | 276 (Beverloo, C 0.58) |

The mean gets closer to theory as well: each hit loads the sand more than its weight does. `loosening 0.02` gives 24 % in one run; more than 0.01 is not needed. In a larger silo the swings in the lowest
two metres fall to less than half as well.

The price elsewhere: the conical silo of the tutorial gives 2 % less outflow in the first 0.15 s after the opening, a plane tank with a feed
the same within its scatter, and a hopper with 0.2 mm powder and air 58.8 kg/s per metre with and without it (dry 69.9).

New test `test_loosening.sh` (seconds): a bed whose cells all hold 0.5 % of void carries its weight like a full bed (within 1.3 %) with the setting, and 2 % of it without; 3 % of void stay void;
mass to 1e-14; one and two processors agree.

## Consequences

- Long check `tests/manual/test_hopper_swings.sh`: the median swing falls to less than 0.7 of its value, the outflow stays within 5 %.
- The swings get smaller, they do not vanish. Compare averages over a second or more in a hopper, never single moments (`tutorials/LESSONS.md`).
- The density of full cells may lie up to `l` below the packed density. With gas in the pores the porosity follows the density, as for any loosened cell.
