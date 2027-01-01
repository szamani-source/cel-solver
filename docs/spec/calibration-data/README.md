# Calibration data: format and sources (decision 0217)

Measured curves used by the calibration tool (`tools/celcalib/`, CAL series) live here, one folder per
dataset. Values come from published sources only (Sia, 2026-11-18); each file says where.

## Layout

```
calibration-data/
  <dataset>/                 e.g. moya2024-wheat, wichtmann2016-karlsruhe, couto2013-wheat
    source.yaml              reference, DOI or URL, licence, figure or table per file, how digitised
    <test>_<label>.csv       one measured curve per file
    checks/<name>.csv        optional: a second, independent reading of a curve (from another figure)
```

Reader: `tools/celcalib/calibdata.py` (Python standard library; `python3 tools/celcalib/calibdata.py --list`
checks every dataset). The digitised files are written by `tools/celcalib/build_datasets.py` from the downloaded
figures (addresses in that file), so a second run writes the same numbers. Test: `tests/test_calib_data.sh`.

## source.yaml

A small part of YAML (nested mappings, lists, `>` folded text, `#` comments on their own line) so that no YAML
library is needed. Required keys: `dataset` (the folder name), `material`, `reference`, `doi` or `url`,
`licence`, `retrieved`, and `files`: a list of entries with `pattern` (shell pattern of the CSV files it
describes), `source` (figure or table) and `how` (transcribed, digitised and with what). Every CSV file must
match one entry and every entry one file. Optional: `tests` (the test conditions), `printed` (values the paper
prints, which `tests/calibdata/printed_values.py` compares the curves with) and `findings`.

## CSV format

- Line 1 to n: `# key: value` header lines, then one header row, then data. SI units (Pa, m, kg, s);
  strain as a fraction, compression negative in stress (celFoam convention: tension positive).
- Required header keys: `accuracy` (how exact the numbers are: printed digits, digitising error), `units`
  (unit of every column), `test` (one of `oedometer`, `isotropic`, `triaxialCompression`,
  `triaxialExtension`, `simpleShear`, `directShear`, `shearCell`, `wallShear`, `unconfined`, `heap`, `chute`,
  `discharge`, `pressureDrop`, `bedConductivity`), `source` (figure or table), `control` (column name of the
  control variable), and the test's conditions (for example `confining: -100e3`, `normal: -50e3`,
  `density: 780`, `moisture: 0.134`).
- Optional: `scatter` (a standard deviation per point, column `s_<name>`, or one value for the curve),
  `accuracy` (the paper's stated accuracy), `digitised: yes` with `checked: <second digitisation file>`.
- Columns: the control variable first, then each measured quantity, for example
  `axialStrain, deviator, volumeStrain` for a triaxial test. Signs as celFoam: `axialStress` and `deviator`
  (axial minus radial stress) negative in compression, `axialStrain` negative when shortening, `volumeStrain`
  positive in dilation; shear stress and displacements as measured, `verticalDisplacement` positive upward.
- Conditions that the reader requires: `normal` for shear tests and `confining` for triaxial tests, in Pa and
  negative. Other conditions (`moisture` as a fraction of dry mass, `voidRatio0`, `relativeDensity0`, `density`)
  are read where a test needs them.
- Angles, where a file holds one, in degrees with the unit in the column name.

## Sources (CAL.2, decision 0219)

| Dataset | Material | Curves | How | Reference |
| --- | --- | --- | --- | --- |
| moya2024-wheat | wheat, 7.5 to 15.5 % moisture | 24 direct shear (shear stress, 7.5 and 15.5 %, two replicates at 10 to 300 kPa), 12 vertical displacement (7.5 and 13.4 %), 5 oedometer (Table 5, all five moistures) | traced from the figure images; Table 5 copied | Moya et al., Agronomy 14 (2024) 347, CC BY |
| wichtmann2016-karlsruhe | Karlsruhe fine sand | 12 oedometer (OE1 to OE12), 8 drained triaxial (CD1 to CD5 loose, CD11, CD12, CD14 medium dense), 5 check copies | exact, from the vector plots of Mendez et al. 2023 (arXiv 2303.07234), 15 points a curve | Wichtmann and Triantafyllidis, Acta Geotech. 11 (2016) 739 |
| couto2013-wheat | wheat | wall friction and K of assays 1 to 7 at filling, rest, discharge | Table 1 transcription (`docs/spec/hopper-data/`) | Couto, Ruiz, Aguado, Powder Technol. 237 (2013) 450 |

What each reproduces (run `tests/test_calib_data.sh` for the numbers): Moya peaks 135.7 and 174.9 kPa at 300 kPa
(printed 136 and 175); Mohr-Coulomb fits of the digitised peaks 22.90 and 28.53 deg (Table 2: 22.9 and 28.6),
the low and high stress fits of Table 3 within the paper's scatter; the oedometer gains of Section 3.3.
Karlsruhe: the two readings of five oedometer tests agree to 1e-5 in void ratio; loose triaxial tests end within
1.1 deg of the critical friction 33.1 deg of Wichtmann and Triantafyllidis. Couto: wall friction 0.17 to 0.28.
