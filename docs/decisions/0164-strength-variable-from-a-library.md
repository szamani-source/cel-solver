# 0164 A library can supply the plastic strain that sets the strength

Date: 2026-12-23. Status: accepted.

## Context

With `cohesionCurve` the strength of a cell follows its own equivalent plastic strain. Sia wants
to use another measure that is kept in a separate, private repository, without changing celFoam
for it.

## Decision

`strengthVariable` (`src/celEulerian/strengthVariable`) is an abstract, runtime-selectable class:
once per Lagrange step it receives the equivalent plastic strain and the material volume of all
cells and returns the strain that the strength curve is read at. It is chosen by a sub-dictionary
of the same name in `materialProperties`; its library is named under `libs` in `controlDict`.
celFoam itself has no such class, and without the entry nothing changes.

## Consequences

- Nothing of the separate model is in this repository.
- Only `druckerPrager` with a `cohesionCurve` reads the value; the entry is refused without a
  curve.
- The setup tool does not write the entry. It is added to `materialProperties` by hand.
