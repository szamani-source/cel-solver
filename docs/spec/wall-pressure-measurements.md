# Measured silo wall pressures: the reference set

Started 2026-11-28 at Sia's request ("we need to get experimental data from literature;
those will be our guidelines"). Measured values only; simulations by others are listed
separately at the end. Every number says where it came from and how it was read.

## 1. Couto, Ruiz and Aguado (2013): wheat, cylinder on a conical hopper

Powder Technology 237, 450-467. The validation case of celFoam (`tutorials/solid/coutoHopper`).

- Silo: cylinder diameter 1.0 m, height 2.0 m; conical hopper, wall 34.3 deg to the
  vertical, height 0.48 m, outlet 0.35 m. Smooth steel.
- Wheat: unit weight 8.392 kN/m3; per test the paper lists K 0.38 to 0.44 and wall
  friction 0.16 to 0.19 at the end of filling.
- Load cells (normal wall pressure): GA0 on the hopper wall just below the transition;
  GA1 to GA7 on the cylinder, 250 mm apart. Heights above the outlet: GA1 0.575 m
  (95 mm above the transition), GA2 0.825, GA3 1.075, GA4 1.325, GA5 1.575, GA6 1.825,
  GA7 2.075 m.

**End of filling**, type II assays (tests 8 to 20, 13 tests), row "Filling" of their
Table 2, kPa. Transcribed by eye from the table image in the PDF: check a value against
the paper before quoting it. Janssen: K 0.43, wall friction 0.2, 856 kg/m3, surface at
2.455 m (the celFoam case).

| Cell | Height (m) | Mean | Lowest | Highest | Janssen | Mean / Janssen |
| --- | --- | --- | --- | --- | --- | --- |
| GA7 | 2.075 | 1.55 | 1.50 | 1.63 | 1.29 | 1.20 |
| GA6 | 1.825 | 2.53 | 2.37 | 2.62 | 2.05 | 1.23 |
| GA5 | 1.575 | 3.02 | 2.94 | 3.14 | 2.74 | 1.10 |
| GA4 | 1.325 | 3.42 | 3.26 | 3.69 | 3.38 | 1.01 |
| GA3 | 1.075 | 4.05 | 3.87 | 4.40 | 3.97 | 1.02 |
| GA2 | 0.825 | 4.32 | 4.00 | 4.84 | 4.51 | 0.96 |
| GA1 | 0.575 | 4.24 | 4.05 | 4.73 | 5.00 | 0.85 |
| GA0 | hopper | 8.61 | 8.09 | 9.53 | | |

What the measurements say:

- The measured profile is flatter than Janssen with these parameters: above it in the
  top metre (10 to 23 %), on it at mid height, 15 % below it at GA1.
- From GA2 to GA1 the pressure does not rise: GA1 is below GA2 in 7 of the 13 tests,
  and the mean falls by 2 %.
- There is no cell between GA1 and the transition, so the 95 mm above the transition
  are not measured.
- The paper (p. 456): in the static state the cylinder walls shed load, which adds
  weight on the hopper, as the grain resettles.

**Full discharge** (row "Discharge 2", highest value in the discharge), same tests, kPa:

| Cell | Mean | Lowest | Highest |
| --- | --- | --- | --- |
| GA7 | 1.14 | 0.96 | 1.29 |
| GA6 | 3.52 | 3.41 | 3.65 |
| GA5 | 2.77 | 2.52 | 3.37 |
| GA4 | 2.34 | 1.67 | 3.70 |
| GA3 | 4.46 | 3.62 | 5.17 |
| GA2 | 5.56 | 5.20 | 6.00 |
| GA1 | 7.99 | 7.17 | 8.89 |
| GA0 | 23.86 | 20.19 | 26.62 |

## 2. Gandia, Oliveira Junior, Gomes, Paula and Dornelas (2021): maize, 0.69 m cylinder

Engenharia Agricola 41(6), 576-590 (open access, SciELO). Pilot silo of the Federal
University of Lavras: rings 495 mm high, internal diameter 688 mm, smooth galvanised
steel, filled to 1.5 m (H/D 2.18); a concentric 30 deg hopper and a flat bottom. Normal
pressure at each ring (ph1 the lowest ring, ph3 the top one), on the hopper at the
transition (pnt, right and left) and near the outlet (pno), vertical pressure at the
transition level (pvt) and on the flat floor (pv1 to pv4). Their Tables 4 and 5, means,
kPa, three repetitions. Read by a fetch tool from the full text, not by eye. Not
given in the paper: sensor heights in metres, outlet size, material properties.

| Cell | 30 deg hopper: filling | static | discharge (mean) | Flat bottom: filling | static | discharge (mean) |
| --- | --- | --- | --- | --- | --- | --- |
| ph3 | 0.78 | 0.91 | 1.55 | 0.91 | 0.90 | 1.55 |
| ph2 | 1.70 | 1.92 | 2.81 | 2.50 | 2.51 | 2.81 |
| ph1 | 2.95 | 3.32 | 3.43 | 3.82 | 3.82 | 4.34 |
| pnt right / left (hopper at the transition) | 1.17 / 1.71 | 1.27 / 1.21 | 11.16 / 10.88 | | | |
| pno right / left (hopper near the outlet) | 5.87 / 4.55 | 6.42 / 4.96 | 5.23 / 4.88 | | | |
| pv1 to pv4 (floor) | | | | 7.84, 7.30, 8.93, 5.68 | 7.93, 7.44, 9.04, 5.79 | 8.11, 8.43, 9.41, 6.71 |
| pvt (vertical, transition level) | 10.20 | 10.67 | 10.07 | 10.34 | 10.33 | 9.59 |

Discharge rate 12.8 kg/s (hopper) and 15.7 kg/s (flat bottom), with a scatter of 37 %.
Of interest for the transition: at rest the hopper wall cells at the transition read
1.2 to 1.3 kPa, far below the 3.3 kPa of the ring above, and jump to 11 kPa in discharge.

## 3. Ding, Rotter, Ooi, Enstad and Xu (2013): sand, shallow 45 deg hopper, filling

"Normal pressures and frictional tractions on shallow conical hopper walls after
concentric filling" (open copy at Agder University). Stainless steel conical hopper,
half angle 45 deg, height 1.21 m, top diameter 2.52 m, outlet 0.1 m, no cylinder. Dry
sand 1370 kg/m3, internal friction 36 deg, wall friction 21.8 deg (0.40). Four cells on
one generator at 0.43, 1.00, 1.36 and 1.57 m up the sloping wall from the outlet edge
(the order M1 to M4 is not stated in the text read). Normal pressure after filling,
their Table 2, kPa:

| Cell | Test 1 | Test 2 | Test 3 | Mean |
| --- | --- | --- | --- | --- |
| M1 | 9.83 | 11.0 | 11.3 | 10.7 |
| M2 | 8.73 | 8.63 | 8.93 | 8.76 |
| M3 | 4.59 | 5.82 | 5.51 | 5.31 |
| M4 | 1.74 | 3.06 | 2.70 | 2.50 |

Mobilised wall friction 0.25 to 0.30 over most of the hopper (below the full 0.40).
A clean case for an STL hopper wall at rest.

## 4. Wojcik, Sondej, Rejowski and Tejchman (2017): wheat, full-scale flat-bottom silo

Powder Technology 311, 537-555 (open copy at Gdansk University of Technology).
Corrugated steel, diameter 2.67 m, cylinder 7.52 m, flat bottom with outlets of 0.2 m.
Wheat 7.75 kN/m3, repose angle 24 deg, d50 1.9 mm; mobilised wall friction 0.50 after
filling, 0.37 in flow. Lower region of the wall (cells 1.2 m above the floor), mean of
4 tests with one central outlet: horizontal pressure 10.1 kPa after filling (std 0.87),
15.24 kPa in emptying (std 0.83); wall shear 4.73 and 6.19 kPa. Discharge 65 t/h
through one outlet. Profiles over the height are in figures only.

## 5. Wang, Lu and Ooi (2015) reporting the Edinburgh sand silo of Rotter et al.

Powder Technology 282, 43-54. Flat bottom, diameter 0.7 m, height 4.0 m, outlet 0.04 m,
dry sand 14.2 kN/m3, 35 deg, wall friction 0.6 in filling and 0.5 in discharge. Cells at
0.35, 0.70, 1.05, 1.40, 2.10, 2.80 and 3.50 m above the floor. In text: discharge
overpressure about 1 kPa (25 % above filling) at 1.4 and 2.1 m; over the first 4 minutes
of discharge the wall pressure peaks at about 4 kPa near 1.0 m and falls to about 3 kPa
at the bottom. The filling profile is in a figure only.

## 6. Other measured sets found, of less use here

- Nascimento, Lopes Neto and Montross (2013), wheat, corrugated flat-bottom silo 1.82 m:
  only overpressure factors are tabulated (1.2 to 1.3 at H/D 1.0; 1.5 to 2.0 at H/D 1.5,
  concentric outlet).
- Pinilla et al. (2026), square model silo with eccentric hoppers, wood pellets, Powder
  Technology 467: static pressures in figures only; overpressure 1.2 to 2.1.
- Gandia et al. (2022), Agronomy 12, 830: vertical pressure at the transition for five
  hopper angles (9.4 to 11.5 kPa after filling), same pilot silo.

## 7. Needed but not reachable online (paywalled, blocked or only partly served)

Most valuable first:

1. Couto, Ruiz and Aguado (2013), maize in the same silo as the wheat tests, Computers
   and Electronics in Agriculture 96, 40-56. Same geometry as our validation case with
   a second material.
2. Ramirez, Nielsen and Ayuga (2010), "Pressure measurements in steel silos with
   eccentric hoppers", Powder Technology 201, 7-20 (includes the centred hopper).
3. Ding (2004), PhD thesis, University of Edinburgh, "Investigations of flow and
   pressure in silos during filling and discharging in presence of inserts": chapters
   3 and 5 (full-scale silo with a 45 deg hopper, cells down a generator and just below
   the transition). Only the front matter was served.
4. Rotter, Ooi and co-workers, the Edinburgh sand silo tests that Wang, Lu and Ooi (2015)
   compare with (their reference 30).
5. Gandia et al. (2021), maize, Biosystems Engineering 209, 180-199, and Gandia et al.
   (2023), "The influence of flow pattern and hopper angle on static and dynamic
   pressures in slender silos", Powder Technology 427.
6. Ruiz, Couto and Aguado (2012), the test station, Computers and Electronics in
   Agriculture 85, 164-173 (sensor layout and calibration).
7. Wang Zhenqing et al. (2020), Transactions of the CSAE 36(7), wall pressure in grain
   silos in storage and discharge; and the 2018 static boundary pressure paper in the
   same journal, 34(13). Both Chinese sites refuse automated reading.
8. Chen (1996), PhD thesis, University of Edinburgh, chapters 11 and 12 (iron ore
   pellets, 4.2 m silo); Zhong, Ooi and Rotter (2001), filling method and wall stresses.
9. Haertl et al. (2008) and Wojcik et al. (2012), full-scale silos with inserts
   (reference cases without the insert).

## 8. Simulations by others of the Couto silo (not measurements)

- Zheng and Yu (2015), Chem. Eng. Sci. 129: Abaqus, transition peak 27.5 kPa 0.5 s
  after opening; they note an arch-shaped zone at 0.5 to 0.75 m where Janssen and
  Walker are inaccurate.
- Ngo, Kellogg, Zamani et al. (2027), CMAME 464, 119610, Fig. 42: Abaqus CEL, 25, 20
  and 10 mm elements, 0.05 s after the gate opens. The wall stress follows Janssen down
  the cylinder, is about 7 kPa at 0.55 m and peaks at 25 to 28 kPa at the transition.
  No notch above the transition on any mesh; local and nonlocal models coincide. No
  profile at rest is given.

## 9. How celFoam stands against the set (4 mm run of decision 0117)

| | Measured (Couto) | celFoam 4 mm |
| --- | --- | --- |
| GA3 at rest, kPa | 4.05 | 4.1 |
| GA2 at rest | 4.32 | 4.6 |
| GA1 at rest | 4.24 | 4.1 |
| GA7 to GA5 at rest | 10 to 23 % above Janssen | on Janssen |
| GA0 at rest | 8.61 | 13.05 |
| Between the transition and GA1 | not measured | notch: 4.05 at 0.56 m at rest, 3.7 at 0.52 m just after opening; Abaqus CEL shows none |
| Transition peak just after opening | GA0 20 to 27 over the discharge | 34.6 at 0.05 s; Abaqus CEL 25 to 28 |
