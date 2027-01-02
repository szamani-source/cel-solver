# 0236: Calm stress in the hopper of a large silo

Date: 2027-01-02. Status: accepted as advice, no change of the solver. Uses `slowFlowMin` of 0138.

## Context

While a large silo empties, the stress in its hopper swings from one moment to the next by half its mean and more. Small silos show much less of it. Abaqus runs of small silos do not either,
and a published Abaqus model of a silo 4 m wide does: its authors compare averages over the first 60 s (Wang et al., "A numerical study of wall pressure and granular flow in a
flat-bottomed silo"). Real silos pulsate too, but nothing says that they do it by this much.

## Finding

The swings are pressure, the whole width of the hopper together, 4 to 20 Hz. They start at the outlet and are waves of the whole bed, not a pattern of the grid.

The rules of the silo cases (0185) scale the normal damping between two flowing cells with the speed of the flow, down to a hundredth (`slowFlowJump`, `slowFlowMin 0.01`). In full this damping holds slow
sand back. A hundredth is too little for a large bed: the waves hardly fade. They also pull the sand apart, and 14 to 30 % of the cells of the hopper hold a trace of void. By decision 0021 such a cell carries
nothing until the gap has closed, so the sand above it falls and hits, which starts the next wave and lifts the mean stress.

With `slowFlowMin 0.1` a tenth of the damping stays. Two runs of each kind in two round silos 4 m wide and 12 m high, median over the rows of the hopper of the swing in time (standard deviation over mean), and the outflow:

| | `tests/manual/test_hopper_swings.sh`, 984 cells | | tutorial `largeSilo`, 1,952 cells | |
|---|---|---|---|---|
| | swing | outflow | swing | outflow |
| default, `slowFlowMin 0.01` | 48 and 48 % | 318 kg/s | 31 and 33 % | 299 kg/s |
| `slowFlowMin 0.1` | 22 and 33 % | 318 kg/s | 16 and 13 % | 299 kg/s |
| Beverloo, C 0.58 | | 276 kg/s | | 252 kg/s |

The mean gets closer to theory as well: 1 m above the outlet of `test_hopper_swings` 6.9 kPa without and 5.7 kPa with it, Walters 4.2. In a still larger silo the swing falls in the same way, on two meshes.
`slowFlowMin 0.3` calms hardly more there and costs a fifth of the outflow.

## A cure that did not work, and how we were taken in

At first we gave the gaps the blame. A new setting, `loosening 0.01`, let the sand get up to 1 % less dense before a gap opens, as dense sand does. Together with `slowFlowMin 0.1` the swings fell to half, and the effect
was put down to the new setting. Each of the two had been run alone only once, and over a shorter time. Run alone like the others it does nothing, and with `slowFlowMin 0.1` it adds nothing:

| Swing | neither | `slowFlowMin 0.1` | `loosening 0.01` | both |
|---|---|---|---|---|
| `test_hopper_swings`, two runs each | 48, 48 % | 22, 33 % | 55, 50 % | 27, 29 % |
| `largeSilo`, two runs each | 31, 33 % | 16, 13 % | | 13, 13 % |

So the gaps follow from the waves, not the other way round. The setting was taken out again before any release.

Also tried and rejected: a bulk viscosity (calms, but slows a 0.4 m tank by 30 % and a conical silo by 19 %), the same from the true volume rate (does not calm), damping of the part of the velocity that
changes in time (slows the start), friction that depends on speed, other wall friction, stiffer sand, the full
elastic damping up to 5 % of the local pressure (changes nothing), a viscoelastic part of the stress (unstable beside gaps).

## Decision

- For a silo some metres wide or high: `slowFlowMin 0.1` in the case. The tutorial `largeSilo` shows it, the setup tool offers it on its Numerics tab.
- The default stays 0.01, and `rules: recommended` stays as it is.

## Consequences

- Long check `tests/manual/test_hopper_swings.sh`: the median swing falls to less than 0.7 of its value, the outflow stays within 5 %.
- The swings get smaller, they do not vanish. Compare averages over a second or more in a hopper, never single moments (`tutorials/LESSONS.md`).
