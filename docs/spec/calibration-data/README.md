# Calibration data: format and sources (decision 0217)

Measured curves used by the calibration tool (`tools/celcalib/`, CAL series) live here, one folder per
dataset. Values come from published sources only (Sia, 2026-11-18); each file says where.

## Layout

```
calibration-data/
  <dataset>/                 e.g. moya2024-wheat, wichtmann2016-karlsruhe, couto2013-wheat
    source.yaml              reference, DOI or URL, licence, figure or table per file, how digitised
    <test>_<label>.csv       one measured curve per file
```

## CSV format

- Line 1 to n: `# key: value` header lines, then one header row, then data. SI units (Pa, m, kg, s);
  strain as a fraction, compression negative in stress (celFoam convention: tension positive).
- Required header keys: `test` (one of `oedometer`, `isotropic`, `triaxialCompression`,
  `triaxialExtension`, `simpleShear`, `directShear`, `shearCell`, `wallShear`, `unconfined`, `heap`, `chute`,
  `discharge`, `pressureDrop`, `bedConductivity`), `source` (figure or table), `control` (column name of the
  control variable), and the test's conditions (for example `confining: -100e3`, `normal: -50e3`,
  `density: 780`, `moisture: 0.134`).
- Optional: `scatter` (a standard deviation per point, column `s_<name>`, or one value for the curve),
  `accuracy` (the paper's stated accuracy), `digitised: yes` with `checked: <second digitisation file>`.
- Columns: the control variable first, then each measured quantity, for example
  `axialStrain, deviator, volumeStrain` for a triaxial test.

## Sources (to be filled by CAL.2)

| Dataset | Material | Tests | Reference |
| --- | --- | --- | --- |
| moya2024-wheat | wheat, 5 moisture contents | direct shear, oedometer | Moya et al., Agronomy 14 (2024) 347, CC BY |
| couto2013-wheat | wheat | wall friction per test, wall pressures | Couto, Ruiz, Aguado, Powder Technol. 237 (2013) 450 |
| wichtmann2016-karlsruhe | Karlsruhe fine sand | oedometer, isotropic, drained triaxial | Wichtmann and Triantafyllidis, Acta Geotech. 11 (2016) 739 |
