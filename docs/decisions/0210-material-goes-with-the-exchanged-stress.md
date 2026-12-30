# 0210: Material goes with the exchanged stress

Date: 2026-12-30. Status: accepted. Completes 0168.

## Context

`tools/density_check.py` compares the density of every full cell with the density that its pressure says. After the tutorials ran with the code of 0206 to
0209, it reported a surplus of 1.3 % and a lack of 2 % in the tank with STL walls (`tutorials/solid/stlSilo`), in the two cell columns beside
the walls. Version 2.3.0 had 0.2 % there. Stresses, flow and total mass were right.

## Finding

The error is not new, and it does not come from 0206:

| Tank with STL walls, 1 s | largest surplus | largest lack |
| --- | --- | --- |
| all defaults of 0209 | 1.2 % | 2.1 % |
| with `stressJumpVelocity 1` (step of 2.3.0), 0.9 s | 0.9 % | 1.5 % |
| with `stressExchange 0`, 0.9 s | 0.0 % | 0.1 % |

The stress exchange of 0168 evens out stress that alternates from cell column to cell column. It takes pressure out of one cell and puts it into
the next, and the material stays where it was. The velocities then squeeze the first cell again, the exchange takes the new pressure out
again, and so the first cell gets denser in every step while its pressure stays the same. 0203 made the exchange the default on plane
and 3D meshes; that is why the tank showed it only now. Axisymmetric silos have it since 2.3.0: 1.1 % too dense and 2.5 % too light in
`tutorials/solid/conicalSilo` after 1 s, and 0.07 % per second, without an end, in the silo of `test_corner_creep.sh` at rest.

Nothing in the solver reads the pressure from the density, so the stress did not suffer. But the density field showed stripes that are not there, the weight of single
cells was off, and a long run would have made it worse.

## Decision

The mean stress that a cell gains or loses belongs to a volume of material, tr(q)/(3 K) for an exchanged amount q [Pa m3]. This volume goes
through the same face in the same step. It is a part of the face's volume flux, so the Lagrangian volume and the remap see it, and mass, momentum, heat and history go
with it. It does not enter the strain (the stress has been exchanged already) nor the closure of voids. Particle methods do the same when they smooth the
density and not only the stress.

The material takes the stress of the cell it enters. With the stress of the cell it comes from, both cells together would gain a second-order amount of pressure in
every step, and the exchange would act more in one direction than in the other. `test_stress_exchange.sh` forbids that (limit 1e-9), and it holds.
For the same reason the speed of the exchange now uses the reference density: the density of the cells follows the exchange, and with it the term would no longer
be linear.

Cases without the exchange stay the same to the last digit (`stressExchange 0`, first-order step, no gravity, pore gas on plane and 3D meshes).

## Results

| | before | now |
| --- | --- | --- |
| Tank with STL walls, 1 s, largest surplus and lack | 1.2 %, 2.1 % | 0.02 %, 0.09 % |
| Silo of `test_corner_creep.sh` at rest, largest difference after 1.5 s | 0.11 % | 0.016 % |
| the same after 4 s | 0.26 % and growing | 0.02 %, constant from 1.5 s on |

The wall stress at the corner of that silo is the same as before within 0.1 kPa.

New checks: number 6 in `tests/exchange/exchange_checks.py` (the density of every column changes as its pressure says, 0.01 % off; mass kept to
1e-15) and number 5 in `tests/alignment/corner_creep_checks.py` (every cell within 0.05 % after 1.5 s).
