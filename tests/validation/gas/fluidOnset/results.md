# Gas validation pack test 2: onset of fluidisation against Wen and Yu

Quartz sand d 0.2 mm, packed at gas fraction 0.38, bed 0.05 m deep (8 x 20 cells, 20 void rows above), air at 293.15 K ramped to 0.0482 m/s over 0.28 s; model gasFlow with the pore gas momentum, drag ergunWenYu. Drag law's own U_mf at this packing 0.03355 m/s. Written by `fluid_onset.py`.

| processors | steps | wall [s] | U_mf [m/s] | Wen-Yu [m/s] | error | lift from [m/s] | vs serial to the onset | after (report) | gas mass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 25424 | 54.1 | 0.03372 | 0.03446 | -2.15 % | 0.03417 | 0e+00 | 0e+00 | 1e-15 |
| 2 | 25424 | 57.2 | 0.03372 | 0.03446 | -2.15 % | 0.03417 | 3e-10 | 3e-10 | 6e-16 |
| 4 | 25424 | 53.3 | 0.03372 | 0.03446 | -2.15 % | 0.03417 | 4e-10 | 2e-10 | 1e-15 |

All checks FAIL: within 10 % of Wen and Yu, processor counts agree to 1e-10 of each field's largest value (p, Ug, U) up to the onset, gas mass to 1e-12. After the onset the lifting bed parts serial from parallel (round-off amplified; reported, F.9, decision 0132).

The only miss is the bed speed on 2 and 4 processors: it differs from serial by 8e-14 m/s at most, 4e-10 of the largest speed of
a bed that hardly moves. That is rounding (decision 0177). The limit is unchanged.
