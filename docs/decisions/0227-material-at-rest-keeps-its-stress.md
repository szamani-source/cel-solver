# 0227: Material at rest keeps its stress

Date: 2027-01-01. Status: accepted. Completes 0168 and 0207.

## Context

In a silo that stands with its outlet closed the wall pressure dips just above a sharp corner between cylinder and cone. The dip is real
(0224). In long runs of large silos it moved: the first two or three rows of cells above the corner filled up slowly, so the lowest pressure
sat several rows too high, and the more so the longer the silo stood. On coarse cells the first row gained 26 % between 1 and 4 s. In the
silo of `test_corner_creep.sh` it is 3 % a second; the test did not look at the first row.

## Finding

Restarts from the same state with one term of the scheme switched off at a time. Two terms feed the creep, three quarters of it together:

1. The exchange of the stress along the faces (0168). It is a linear filter and keeps three quarters of a peak of one cell, so the bend of
   a steady profile at the corner feeds it in every step.
2. The part of the lasting correction that alternates from face to face (0207). Beside a wall one face is enough to call it alternating.
   The cells answer with speeds of a few mm/s that alternate too; their mean at the faces is near zero, so nothing moves, but they
   keep the pattern alive.

Both cure an error that motion makes: the waves and the strain of the columns after the outlet opens (0168), a band that slides beside a
rigid block (0207). At rest nothing makes that error, and what they carry away is real stress.

## Decision

Both terms are multiplied by v^2/(v^2 + v0^2) with v0 = `quietSpeed` sqrt(g h), h the distance of the two cells, 0.01 by default. v is the
largest speed within three cells (beside a band the stress is even again after three cells), and it is taken from the mean velocities of the
faces, in which the alternating speeds of point 2 cancel. Without gravity there is no such v0 and both act as before.

On 4 mm cells v0 is 2 mm/s, on 100 mm cells 10 mm/s. The cylinder of a silo that empties moves ten times as fast.

`quietSpeed 0` gives the step of 2.4.0.

## Results

- `test_stress_exchange.sh`, new check 7: a box at rest under gravity keeps an alternating stress to 2e-9; with `quietSpeed 0` 4 % of it is left
  after 40 steps.
- A larger silo on coarse cells, this decision alone: the first row gains 8 % between 1 and 4 s, before 26 %.
- What is left is no drift without end. The mean stress of two cells at a face is balanced only after the cells have come to rest, and until then the
  first row above the corner still gains a few per cent in the first second.
- `test_slip_band.sh`, `test_stress_exchange.sh` and `test_axis.sh` as before.

## Other forms

- Only a stress that really alternates is exchanged (the smallest of three differences, as in 0207): worse, it carries the step of the
  corner to the third row, as 0168 had found for waves.
- No alternating part beside a wall: the first row stays lower, but the two above it fill up instead.
