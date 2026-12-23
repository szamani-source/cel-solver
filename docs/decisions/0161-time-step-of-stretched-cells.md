# 0161 The stable time step looks at the shortest side of stretched cells (WP SC.9)

Date: 2026-12-23. Status: accepted.

## Context

On axis-aligned meshes the stable step used cbrt(V) as the cell size. The flat-bottomed bin
of Ngo et al. (2027) has 5 x 7 mm cells and a 142 mm thick slice: cbrt(V) is 17 mm, the step
was 3.4 times the intended one and the run blew up while settling, with every option.
The slice thickness is not a stability length at all, and a graded mesh has the same fault.

## Decision

Cell size = min(cbrt(V), 1.5 V/S_max), S_max the largest face that is not an empty side
(V/S_max is the shortest side). The factor 1.5 keeps maxCo 0.4 on cbrt(V) for cells of
ordinary shape (true Courant number up to 0.6), so those runs keep their time step.

## Consequences

- `tests/test_thick_slice.sh`: a column in a slice 20 cells thick settles without blowing up.
- Runs with stretched axis-aligned cells take smaller steps than before. Angled and wedge
  meshes already used the shortest side.
