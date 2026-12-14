# 0153: Wedge hoop rate fixed; compression unloads leftover tension first

## Context

PR 114 (2.2.3, decision 0152) failed one check in CI: the elastic plug falling onto
the floor in `test_wedge_void` lost 5e-11 of its mass (limit 1e-12). Tracing it
showed a fault that main has too: after the landing, the partly filled cells beside
the axis run away inward at 200 to 3000 m/s. Main passed the mass check by luck;
0152 changed which cell ran away and the runaway cell's Lagrangian volume went
negative, so its mass was lost.

Two causes, both since WP 3.8b:

1. `hoopRate_` (decision 0061, item 2) summed v.S over a cell's two wedge sides. The
   sides carry the cell velocity rotated into their plane, so v.S is zero to
   round-off: the hoop rate was always zero. In partly filled cells the per-axis void
   closure therefore never saw hoop strain; the radial axis took all of it.
2. In a partly filled cell, compression closed void first even where the material
   was still in tension on that axis. Expansion first unloads the material to its
   tensile strength, but compression did not unload tension. Next to the axis the
   cell's radial stretch opened void, the hoop compression closed it, and the
   material kept its hoop tension, which pulled the cell inward without limit.

## Decision

1. The hoop rate is the hoop component of the sides' flux,
   sum of v_h S_h (= u/r V), as 0061 intended.
2. In a partly filled cell of a material without a strength limit (elastic, J2),
   compression on an axis first goes to the material while it is in tension on that
   axis, down to zero; the rest closes void. This mirrors the expansion rule. A
   material with a strength limit (Mohr-Coulomb, Drucker-Prager, sigmaT) is held at
   its limit by its yield surface; a first version applied the rule there too and it
   switched on round-off around zero stress in sand: the STL hopper's uniform
   temperature drifted 1.7e-12 (limit 1e-12) and a thermal restart differed from the
   continuous run by 3.1e-9 (limit 1e-9). Restricted, both are back to 2.3e-13 and
   7e-11, as with rule 1 alone.

`test_wedge_void` (falling plug) gains a check: the largest speed after landing is at
most 5 times the landing speed (now 4.0 m/s against 1.4 m/s; before 246 m/s, main
3210 m/s). Five plug runs with gravity nudged by 1e-12 give 4.02 m/s and a mass change
of 4e-13 to 5e-13 each.

## Consequences

- Wedge cases with a free surface change wherever cells are partly filled (surface,
  jets): rule 1 acts on every partly filled wedge cell. Rule 2 acts only for materials
  without a strength limit, so Cartesian and 3D cases of granular materials are
  unchanged.
- Results of the wedge validations (Couto silo, hopper tutorials) are checked again
  by the test suite before merging.
