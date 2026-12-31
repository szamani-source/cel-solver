# 0163 Cut only the lasting part of the stress-jump velocity

Date: 2026-12-23. Status: option, off by default; changed by 0206 (2026-12-30): it is on with the second-order
step, across the face too, and the dip above the corner that is called false below is real while the silo rests.

## Context

The face solver corrects the velocity of a face by the stress difference between its two cells
over the acoustic impedance. In slow flow this correction is as large as the real velocity
differences near a wall, and through the strain it builds a strip of false stress one or two
cells wide along a silo cone (decision 0158). `stressJumpVelocity 0.02` keeps the correction out
of the strain and removes the strip, but the correction is also the damping of elastic waves in
the velocity: with 0.02 the wave tests fail.

A wave crosses a cell in microseconds and its correction changes sign with it. The false
correction in slow flow has the same sign for milliseconds.

## Decision

`stressJumpTime` (default 0, off) gives each face a running mean of the part of its correction d
that lies along the face, d_t = d - (d.n) n:

    mean += dt/(dt + tau) (d_t - mean),    tau = stressJumpTime h rho c/M = stressJumpTime h/c,

with h the distance between the cell centres and rho c the mean impedance of both sides (one
value on both processors of a processor face). Only this mean is cut:

    v = v_mean + d - (1 - stressJumpVelocity) mean.

The part of d across the face stays whole. It ties the pressures of neighbouring cells together;
cutting it too made the result noisy (below). At walls the same is done with the sliding
velocity of the wall face. The force on the face keeps the whole correction, as before. The mean
starts again from zero where a face loses contact or a side is not full. It is written with the
fields (`jumpMean`, `wallJump`, `wallJump2`) for restarts.

The value 100 with `stressJumpVelocity 0.02` passes every check of `test_lagrange_step.sh`
(`tests/test_stress_jump_time.sh`); 30 lets a body-diagonal wave in 3D grow by 1e-5 per crossing.

## Consequences

Flow through the 10 mm tank of `test_discharge.sh` (E 0.1 MPa, kg/s per metre):

| Version | 1 processor | 2 processors |
|---|---|---|
| option off | 74.1 | 74.1 |
| whole mean cut | 61.8 | 63.2 |
| only the part across the face cut | 75.7 | 77.5 |
| only the part along the face cut (kept) | 68.3 to 70.1 | 68.3 to 69.0 |

- The option lowers the flow on this coarse tank by 5 to 8 %. The flow then also depends on
  rounding: two builds that differ only in the order of additions gave 68.3 and 70.1.
- `test_collapse.sh` run with the option on passes its physics but not its 1e-10 comparison of two
  processors with one (3e-8). This is rounding, not a processor error: changing the start stress
  by 1 part in 1e14 on one processor moves the result by 2e-7 with the option and by up to 5e-8
  without it.
- `test_inlet.sh` run with the option on: the deposit under the stream is 1.26 % too dense (limit
  1 %; 0.87 % with it off). The option is for slow flow, not for impact.
- For these reasons it stays off by default.

Couto silo with the 50 mm rounding, 4 mm mesh, STL wall, `linearWalls yes`, started from the
settled state of the old scheme, 0.1 s after opening. Hoop stress of the wall cells above that of
the third cell (4 mm bands from the wall):

| Height [m] | Option off | Whole mean cut | Along the face only (kept) |
|---|---|---|---|
| 0.44 | +35 % | +21 % | +18 % |
| 0.42 | +32 % | +9 % | +7 % |
| 0.40 | +23 % | +5 % | +6 % |
| 0.36 | +10 % | +3 % | +4 % |

The discharge rate changes by +1.5 %. The one-cell strip along the cone is gone.

At the lower end of the rounding (0.46 m) the wall cells stay high: +60 % against +26 % with the
option off. Averaged over 12 mm bands from the wall, the 12 mm and the 4 mm mesh give a hoop
stress in the first band of 37.3 and 42.8 kPa (option off) and 36.6 and 43.5 kPa (option on), and
in the second band 30.3 and 31.7, 27.2 and 33.8 kPa. The peak therefore has a width in
millimetres, not in cells, and is read as the stress peak expected at the transition. Its value
in single cells is not converged.

Just above the rounding (found by Sia on the same run) the vertical stress in the wall cell
rises to 14.2 kPa at 0.57 m and then falls to 7.3 kPa at 0.49 m; with the option off it stays at
11.5 kPa, and in the 12 mm silo with a sharp corner it rises to 14.3 kPa. The peak on the rounding
is also higher, 30 against 26 kPa. The volume average over the height is the same with the option
on and off.

Corrected 2026-12-24 (decision 0165): this paragraph first called the dip an error of the option.
The dip and the peak are the two ends of one wall layer that the force balance on a rounded wall
requires; both schemes carry the same force in it. On 4 mm cells the option overshoots the dip
and the default scheme spreads it up the wall, so neither wall-cell curve is converged there. The
option has an error of its own at a sharp corner: a false dip of the vertical wall stress over
about six cells above the corner (12 mm silo, 0.1 s after opening: 13.3 falling to 10.4 kPa where
the default scheme rises steadily to 15.3 kPa). Do not use the option on silos with a sharp
transition.

Tested again 2026-12-25 together with the wall treatment of decisions 0167, 0168 and 0170 (small silo
with a sharp corner, 4 mm cells, 0.05 s after the opening; vertical stress in the first 4 mm at the
wall, 6 mm above the corner; 1 mm cells give 2.99 kPa):

| Wall | Option off | Option on |
|---|---|---|
| mesh boundary | 3.00 | 3.24 |
| STL, wall cells 52 % open (usual) | 2.97 | 2.50 |
| STL, wall cells 48 % open | 3.45 | 3.00 |

With the usual wall position the false dip above a sharp corner is smaller than before but still
there, and `linearWalls yes` makes it deeper (2.15 kPa). Along the cone below a sharp corner the wall
cells carry no strip that the option would have to remove: 4 mm and 2 mm cells agree within 5 % from
30 mm below the corner down. The advice stays: do not use the option on silos with a sharp transition.
