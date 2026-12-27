# Gas validation pack test 4: fine-powder hopper, gas on and off

Plane-flow hopper, slot 60 mm, walls 30 deg from vertical, 544 body-fitted cells; quartz powder d 0.1 mm, gas fraction 0.4, plain Mohr-Coulomb phi 30, psi 1, E 1 MPa; drag ergunWenYu; outlet opens at 0.15 s, rate from 0.3 to 0.5 s. Written by `fine_hopper.py`.

Gas on against gas off (serial): **21.14 against 32.93 kg/(m s), -35.8 %** (limit: at least 20 % slower). Crewdson's sqrt(1 + G/(rho_b g)) from the run's outlet gradient: 0.539. Muite's N = U_t/U_out: 2.41 (the gas matters below about 10).

| run | processors | steps | wall [s] | rate [kg/(m s)] | vs serial | gas mass | solves per step |
| --- | --- | --- | --- | --- | --- | --- | --- |
| dry | 1 | 12229 | 22.4 | 32.932 | 0e+00 | 0e+00 | 0.00 |
| dry | 2 | 12229 | 19.0 | 32.932 | 1e-13 | 0e+00 | 0.00 |
| dry | 4 | 12229 | 23.1 | 32.932 | 6e-14 | 0e+00 | 0.00 |
| gas | 1 | 12214 | 68.6 | 21.143 | 0e+00 | 3e-15 | 8.17 |
| gas | 2 | 12214 | 75.3 | 21.143 | 4e-13 | 2e-15 | 8.17 |
| gas | 4 | 12214 | 71.9 | 21.143 | 4e-13 | 8e-16 | 8.17 |

Cost per step, gas on against off: 1 processor(s) 3.06x, 2 processor(s) 3.96x, 4 processor(s) 3.12x (F.9 target 1.5x).


All checks pass.
