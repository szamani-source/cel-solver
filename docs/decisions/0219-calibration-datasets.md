# 0219 Calibration datasets: what was taken from where, how it was read, and what it reproduces

Date: 2027-01-01. Status: accepted. WP CAL.2 of the calibration plan (decision 0217).

## Context

The calibration engine (CAL.3) needs measured curves in one format, each traceable to its paper, with an
honest statement of how exact it is. Sia's rule: values from published sources only.

## Decision

1. **Format** as in `docs/spec/calibration-data/README.md`: one CSV per curve with `# key: value` headers,
   celFoam signs (compression negative), SI units; `source.yaml` per dataset; `accuracy` and `units` are
   required in every file. The reader `tools/celcalib/calibdata.py` uses the standard library only (a cluster's
   Python 3.9 without packages); `source.yaml` is a small part of YAML read by that file, not by PyYAML.
2. **Moya et al. 2024 wheat** (CC BY): the shear curves of Figures 5 and 6 and the vertical curves of Figure 10 are
   traced by colour from the publisher's figure images (2448 to 4350 pixels wide), axes from grid lines and
   tick marks, sampled every 0.5 mm; Table 5 (oedometer) is copied from the PDF text. Curve colours are the
   cores of the plotted lines, not the legend pixels: the legend colour of "10 kPa-1" in Figure 6 was faded
   enough that the trace jumped to "20 kPa-2", which moved the low-stress cohesion of Table 3 by 2.2 kPa
   (outside the paper's scatter). Every trace was checked on an overlay of the samples on the figure.
3. **Karlsruhe fine sand**: the original files sit behind a login at soilmodels.com. Mendez et al. (2023,
   arXiv) plot the same experiments as vector graphics, so the marker centres are read exactly from the PDF
   (pdfplumber), axes from tick labels matched to grid lines (fit residual under 1e-5 of an axis). The subset is
   all 12 oedometer tests and 8 drained triaxial tests (loose CD1 to CD5, medium dense CD11, CD12, CD14);
   five oedometer tests plotted twice are kept as check copies. The cost: 15 points a curve (their sub-sampling).
4. **Couto 2013 wall friction** comes from the repository's existing Table 1 transcription; it is the friction
   the silo mobilised (back-calculated from wall loads), not a shear-tester value, and is for checking the wall
   friction stage, not fitting.
5. **The test compares with printed numbers**, 2 % on a printed value and the paper's standard deviation on a
   fitted one. What no printed number checks is printed as INFO, not asserted.

## Consequences

- Found for CAL.6: Moya's Table 4 dilatancy (up to 17 deg) is not what Figure 10 gives with
  tan(psi) = dv/dh (1 to 5 deg); the paper does not say how psi was taken. Fit psi to the curves.
- Found: Mendez Table 2 prints ID0 = 0.64 for CD14 while its e0 = 0.822 gives 0.615; the file keeps the printed
  value and the test names the discrepancy.
- Moya's shear box size and filling density are not stated, so the virtual shear box of CAL.6 needs a stated
  assumption (the oedometer's loose density, 749 to 751 kg/m3, is the nearest published value).
- The figures themselves are not in the repository; `tools/celcalib/build_datasets.py` names their addresses
  and holds every digitising setting, so the files can be written again.
