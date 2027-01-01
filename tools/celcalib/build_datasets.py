#!/usr/bin/env python3
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""build_datasets: write the calibration datasets of CAL.2 from the published figures (decision 0222).

    python3 tools/celcalib/build_datasets.py --papers DIR [--only moya|karlsruhe|couto]

DIR holds the downloaded sources (not in the repository, fetched again with the addresses below):

    moya2024/agronomy-14-00347-g005.png, -g006.png, -g010.png
        https://mdpi-res.com/agronomy/agronomy-14-00347/article_deploy/html/images/agronomy-14-00347-gNNN.png
    mendez2023.pdf   https://arxiv.org/pdf/2303.07234 (version 1)

The Couto files are copied from docs/spec/hopper-data/couto2013_table1.csv (transcribed from the paper's
Table 1 by hand, 2026-11). The writer overwrites the CSV files of docs/spec/calibration-data/ and leaves
source.yaml alone. Every number the digitiser reads is fixed by the settings in this file, so a second run
on the same figures writes the same files.
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import digitise as dg  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "docs", "spec", "calibration-data")
WHITE, BLACK, GRID = (255, 255, 255), (0, 0, 0), (217, 217, 217)


def write_csv(path, header, columns, rows, fmt):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        for k, v in header:
            f.write("# %s: %s\n" % (k, v))
        f.write(",".join(columns) + "\n")
        for r in rows:
            f.write(",".join(fm % v for fm, v in zip(fmt, r)) + "\n")


# ------------------------------------------------------------------------------------------ Moya 2024

# Shear stress against horizontal displacement, two replicates at six normal stresses. Figure 5 is 15.5 %
# moisture (dry basis), Figure 6 is 7.5 % (captions; the peaks 175 and 136 kPa at 300 kPa of Section 3.2.1
# confirm it). Axes from the grid lines and tick marks (pixel, value); curve colours from the legend;
# guess = ordinate near the right end, where the trace starts; opts = tracer settings where the default
# lost the curve under another one (checked by eye on an overlay of the samples on the figure).
MOYA_SHEAR = {
    "g005": dict(moisture=0.155, figure="Figure 5", axes=((343, 2404), (0, 20), (1476, 156), (0, 180)),
                 ymax=185, curves=[
                     ("300", 1, (29, 66, 109), 166, {}), ("300", 2, (164, 76, 25), 174, {}),
                     ("200", 1, (67, 114, 199), 101, {}), ("200", 2, (253, 130, 56), 107, {}),
                     ("100", 1, (99, 99, 99), 51, dict(maxjump=6, slope=1.5)),
                     ("100", 2, (156, 118, 7), 50, {}),
                     ("50", 1, (168, 168, 168), 34, {}), ("50", 2, (255, 193, 11), 29, {}),
                     ("20", 1, (0, 93, 142), 17, {}), ("20", 2, (60, 101, 52), 7, {}),
                     ("10", 1, (83, 154, 200), 12, {}), ("10", 2, (97, 171, 86), 11.5, {})]),
    "g006": dict(moisture=0.075, figure="Figure 6", axes=((348, 2374), (0, 20), (1522, 205), (0, 140)),
                 ymax=145, curves=[
                     ("300", 1, (27, 65, 111), 100, {}), ("300", 2, (165, 76, 27), 121, {}),
                     ("200", 1, (53, 114, 189), 88, {}), ("200", 2, (248, 131, 57), 86, {}),
                     ("100", 1, (101, 101, 101), 53, {}), ("100", 2, (163, 117, 0), 44, {}),
                     ("50", 1, (168, 168, 168), 33, {}), ("50", 2, (255, 197, 25), 28.5, {}),
                     ("20", 1, (13, 93, 136), 17, {}), ("20", 2, (90, 143, 204), 14.5, {}),
                     ("10", 1, (35, 155, 212), 9.5, {}), ("10", 2, (88, 174, 78), 12.5, {})]),
}
# Vertical displacement (positive = up, dilation) against horizontal displacement, one test per normal
# stress (the paper: "the different repetitions ... provided similar results"). Figure 10a 13.4 %, 10b 7.5 %.
MOYA_VERTICAL = dict(
    colours=[(70, 121, 185), (241, 141, 91), (168, 168, 168), (253, 196, 64), (238, 71, 81), (103, 171, 88)],
    normals=["10", "20", "50", "100", "200", "300"],
    panels=[dict(moisture=0.134, figure="Figure 10a", axes=((319, 1826), (0, 20), (929, 71), (0, 0.70)),
                 ylim=(-0.31, 0.71), guess=[0.645, 0.545, 0.09, 0.08, 0.025, -0.20]),
            dict(moisture=0.075, figure="Figure 10b", axes=((2500, 4007), (0, 20), (740.5, 71), (0, 0.60)),
                 ylim=(-0.51, 0.61), guess=[0.555, 0.415, 0.07, -0.35, -0.14, -0.41])])
MOYA_REF = "Moya et al. (2024) Agronomy 14, 347"
STEP = 0.5   # mm, sampling step of the traced curves


def moya(papers):
    out = os.path.join(OUT, "moya2024-wheat")
    for key, cfg in MOYA_SHEAR.items():
        img = dg.load_rgb(os.path.join(papers, "moya2024", "agronomy-14-00347-%s.png" % key))
        ax = dg.Axes(*cfg["axes"])
        pal = [c[2] for c in cfg["curves"]] + [WHITE, BLACK, GRID]
        lab = dg.classify(img, pal, 35.0)
        m = cfg["moisture"]
        for i, (n, r, _, guess, opts) in enumerate(cfg["curves"]):
            x, y = dg.trace(lab, i, ax, guess, (0.05, 20.0), (-1.0, cfg["ymax"]), minrun=3, **opts)
            s = dg.sample(x, y, STEP)
            header = [("test", "directShear"), ("source", "%s, %s, %s kPa-%d" % (MOYA_REF, cfg["figure"], n, r)),
                      ("control", "horizontalDisplacement"), ("normal", "%g" % (-1e3 * float(n))),
                      ("moisture", "%g" % m), ("replicate", r),
                      ("accuracy", "digitised: trace of the line, +-0.5 kPa and +-0.03 mm; the paper states no "
                                   "instrument accuracy"),
                      ("digitised", "yes"),
                      ("units", "horizontalDisplacement m, shearStress Pa")]
            if len(s) < 20:
                header.append(("note", "only %d points: the line is hidden under the other replicate over most "
                                       "of its length in the figure" % len(s)))
            write_csv(os.path.join(out, "directShear_m%g_n%03d_r%d.csv" % (100 * m, int(n), r)), header,
                      ["horizontalDisplacement", "shearStress"], [(1e-3 * a, 1e3 * b) for a, b in s],
                      ["%.4g", "%.5g"])
    img = dg.load_rgb(os.path.join(papers, "moya2024", "agronomy-14-00347-g010.png"))
    pal = MOYA_VERTICAL["colours"] + [WHITE, BLACK, GRID, (191, 191, 191)]
    lab = dg.classify(img, pal, 45.0)
    for p in MOYA_VERTICAL["panels"]:
        ax = dg.Axes(*p["axes"])
        m = p["moisture"]
        for i, n in enumerate(MOYA_VERTICAL["normals"]):
            x, y = dg.trace(lab, i, ax, p["guess"][i], (0.0, 20.0), p["ylim"], minrun=3, maxjump=20, slope=3)
            s = [(0.0, 0.0)] + dg.sample(x, y, STEP, start=STEP)
            header = [("test", "directShear"), ("source", "%s, %s, %s kPa" % (MOYA_REF, p["figure"], n)),
                      ("control", "horizontalDisplacement"), ("normal", "%g" % (-1e3 * float(n))),
                      ("moisture", "%g" % m),
                      ("accuracy", "digitised: trace of the line, +-0.005 mm; the paper states no instrument "
                                   "accuracy"),
                      ("digitised", "yes"),
                      ("units", "horizontalDisplacement m, verticalDisplacement m (positive up: dilation)"),
                      ("note", "first point (0, 0) is the origin of the plot, not a reading")]
            write_csv(os.path.join(out, "directShear_m%g_n%03d_vertical.csv" % (100 * m, int(n))), header,
                      ["horizontalDisplacement", "verticalDisplacement"], [(1e-3 * a, 1e-3 * b) for a, b in s],
                      ["%.4g", "%.4g"])
    # Table 5: apparent specific weight (kN/m3, mean +- standard deviation of three assays) in the 75 mm x
    # 20 mm oedometer ring; loading to 256 kPa, then unloading. Copied from the text of the PDF.
    stress = [0, 8, 16, 32, 64, 128, 256, 128, 64, 32, 16, 8]
    table5 = {
        0.075: "7.36 0.00 7.38 0.00 7.39 0.01 7.43 0.01 7.47 0.01 7.53 0.02 7.61 0.04 7.59 0.03 7.58 0.03 7.55 0.01 7.55 0.02 7.55 0.02",
        0.100: "7.37 0.00 7.41 0.02 7.45 0.02 7.51 0.03 7.58 0.04 7.66 0.04 7.75 0.06 7.75 0.06 7.74 0.06 7.72 0.07 7.71 0.07 7.70 0.07",
        0.105: "7.35 0.00 7.42 0.02 7.46 0.02 7.52 0.02 7.58 0.02 7.65 0.02 7.75 0.02 7.73 0.02 7.72 0.02 7.70 0.02 7.69 0.01 7.68 0.01",
        0.134: "7.35 0.00 7.50 0.01 7.59 0.02 7.70 0.02 7.78 0.02 7.88 0.02 8.02 0.04 8.01 0.03 8.00 0.02 7.99 0.02 7.98 0.01 7.98 0.01",
        0.155: "7.36 0.00 7.41 0.01 7.46 0.01 7.53 0.00 7.62 0.02 7.73 0.05 7.81 0.06 7.81 0.06 7.81 0.06 7.81 0.06 7.80 0.07 7.80 0.07",
    }
    for m, txt in table5.items():
        v = [float(t) for t in txt.split()]
        g, sg = v[0::2], v[1::2]
        rows = []
        for k, (p, a, b) in enumerate(zip(stress, g, sg)):
            rows.append((-1e3 * p + 0.0, k, 1e3 * a, 1e3 * b, g[0] / a - 1.0, 1e3 * a / 9.81))
        header = [("test", "oedometer"), ("source", "%s, Table 5 (mean of 3 assays)" % MOYA_REF),
                  ("control", "axialStress"), ("moisture", "%g" % m), ("density", "%.1f" % (1e3 * g[0] / 9.81)),
                  ("specimen", "ring 75 mm diameter, 20 mm high, filled without compaction"),
                  ("accuracy", "printed to 0.01 kN/m3; balance 0.1 kg (paper, Section 2.2)"),
                  ("scatter", "column s_specificWeight (standard deviation of 3 assays)"),
                  ("units", "axialStress Pa, specificWeight N/m3, axialStrain -, bulkDensity kg/m3 "
                            "(specificWeight / 9.81, g not stated in the paper)"),
                  ("note", "axialStrain = gamma0/gamma - 1 (constant mass and ring area); steps 0-6 load, "
                           "7-11 unload")]
        write_csv(os.path.join(out, "oedometer_m%g.csv" % (100 * m)), header,
                  ["axialStress", "step", "specificWeight", "s_specificWeight", "axialStrain", "bulkDensity"],
                  rows, ["%.6g", "%d", "%.6g", "%.3g", "%.5f", "%.1f"])


# ------------------------------------------------------------------------------- Karlsruhe fine sand

# Vector plots of Mendez et al. (2023), arXiv 2303.07234 v1: the markers are the experimental points of
# Wichtmann and Triantafyllidis (2016), sub-sampled by Mendez et al. to 15 points per curve. Page (from 1),
# a point inside the axes, and which tests to keep. TD in the legends = CD (drained triaxial) in the tables.
KA_PANELS = [
    dict(page=12, at=(170, 140), what="oedometer", figure="Figure 6a", keep=["OE1", "OE2", "OE3", "OE4", "OE5", "OE6"]),
    dict(page=12, at=(410, 140), what="oedometer", figure="Figure 6b",
         keep=["OE7", "OE8", "OE9", "OE10", "OE11", "OE12"]),
    dict(page=12, at=(170, 290), what="deviator", figure="Figure 6c", keep=["TD1", "TD2", "TD3", "TD4", "TD5"]),
    dict(page=12, at=(410, 610), what="volume", figure="Figure 6h", keep=["TD1", "TD2", "TD3", "TD4", "TD5"]),
    dict(page=7, at=(440, 300), what="deviator", figure="Figure 3b", keep=["TD11", "TD12", "TD14"]),
    dict(page=7, at=(440, 460), what="volume", figure="Figure 3c", keep=["TD11", "TD12", "TD14"]),
    dict(page=7, at=(440, 140), what="check", figure="Figure 3a", keep=["OE6", "OE8", "OE10", "OE11", "OE12"]),
]
# Tables 1 and 2 of Mendez et al.: initial void ratio, relative density, confining stress (kPa)
KA_OE = {1: (1.039, 0.04), 2: (1.029, 0.07), 3: (0.99, 0.17), 4: (0.971, 0.22), 5: (0.946, 0.28),
         6: (0.908, 0.39), 7: (0.846, 0.55), 8: (0.833, 0.59), 9: (0.808, 0.65), 10: (0.777, 0.73),
         11: (0.74, 0.83), 12: (0.721, 0.88)}
KA_CD = {1: (0.996, 0.15, 50), 2: (0.975, 0.21, 100), 3: (0.975, 0.21, 200), 4: (0.97, 0.22, 300),
         5: (0.96, 0.25, 400), 11: (0.84, 0.57, 50), 12: (0.819, 0.63, 100), 14: (0.822, 0.64, 300)}
KA_REF = "Wichtmann and Triantafyllidis (2016) Acta Geotech. 11, 739, as plotted by Mendez et al. (2023) arXiv 2303.07234"


def karlsruhe(papers):
    import pdfplumber
    out = os.path.join(OUT, "wichtmann2016-karlsruhe")
    pdf = pdfplumber.open(os.path.join(papers, "mendez2023.pdf"))
    got = {}
    for p in KA_PANELS:
        page = pdf.pages[p["page"] - 1]
        x, y = p["at"]
        frame = [r for r in page.rects if r["width"] > 60 and r["height"] > 60
                 and r["x0"] <= x <= r["x1"] and r["top"] <= y <= r["bottom"]][0]
        box = (frame["x0"] - 30, frame["top"] - 10, frame["x1"] + 5, frame["bottom"] + 14)
        f, fx, fy = dg.vector_axes(page, box)
        if max(fx[2], fy[2]) > 2e-3:
            raise RuntimeError("tick labels do not fit a straight line on %s" % p["figure"])
        marks, _ = dg.vector_markers(page, f, fx, fy, label=r"^(OE|TD)\d+$")
        for k in p["keep"]:
            if len(marks[k]) != 15:
                raise RuntimeError("%s %s: %d markers, 15 expected" % (p["figure"], k, len(marks[k])))
            got[(p["what"], k)] = (marks[k], p["figure"])
    for n, (e0, i0) in KA_OE.items():
        for what, sub in (("oedometer", ""), ("check", "checks")):
            if (what, "OE%d" % n) not in got:
                continue
            pts, fig = got[(what, "OE%d" % n)]
            header = [("test", "oedometer"), ("source", "%s, %s, OE%d" % (KA_REF, fig, n)),
                      ("control", "axialStress"), ("voidRatio0", "%g" % e0), ("relativeDensity0", "%g" % i0),
                      ("accuracy", "exact: read from the vector drawing of the markers (to 1e-5 of the axes); "
                                   "the original data are sub-sampled to 15 points"),
                      ("digitised", "yes"), ("units", "axialStress Pa, voidRatio -")]
            if what == "oedometer" and ("check", "OE%d" % n) in got:
                header.append(("checked", "checks/oedometer_OE%02d.csv" % n))
            write_csv(os.path.join(out, sub, "oedometer_OE%02d.csv" % n), header, ["axialStress", "voidRatio"],
                      [(-1e6 * a, b) for a, b in pts], ["%.6g", "%.5f"])
    for n, (e0, i0, p0) in KA_CD.items():
        q, fq = got[("deviator", "TD%d" % n)]
        v, fv = got[("volume", "TD%d" % n)]
        rows = []
        for (ea, qq), (eb, ev) in zip(q, v):
            if abs(ea - eb) > 0.02:
                raise RuntimeError("CD%d: deviator and volume points at different axial strains" % n)
            rows.append((-0.005 * (ea + eb), -1e6 * qq, 0.01 * ev))
        header = [("test", "triaxialCompression"), ("source", "%s, %s and %s, CD%d" % (KA_REF, fq, fv, n)),
                  ("control", "axialStrain"), ("confining", "%g" % (-1e3 * p0)), ("voidRatio0", "%g" % e0),
                  ("relativeDensity0", "%g" % i0), ("drained", "yes"),
                  ("accuracy", "exact: read from the vector drawing of the markers (to 1e-5 of the axes); "
                               "the original data are sub-sampled to 15 points"),
                  ("digitised", "yes"),
                  ("units", "axialStrain - (negative: shortening), deviator Pa (axial minus radial stress, "
                            "negative in compression), volumeStrain - (positive: dilation)")]
        write_csv(os.path.join(out, "triaxialCompression_CD%02d.csv" % n), header,
                  ["axialStrain", "deviator", "volumeStrain"], rows, ["%.5f", "%.6g", "%.5f"])


# ------------------------------------------------------------------------------------------ Couto 2013

def couto(_papers):
    out = os.path.join(OUT, "couto2013-wheat")
    src = os.path.join(ROOT, "docs", "spec", "hopper-data", "couto2013_table1.csv")
    rows = [r for r in csv.DictReader(line for line in open(src) if not line.startswith("#"))]
    tests = sorted({int(r["test"]) for r in rows})
    by = {(int(r["test"]), r["phase"], r["stat"]): r for r in rows}
    wall = []
    for t in tests:
        f, smax, smin, d = by[(t, "filling", "max")], by[(t, "static", "max")], by[(t, "static", "min")], \
            by[(t, "discharge", "max")]
        wall.append((t, float(f["mu_m"]), float(smax["mu_m"]), float(smin["mu_m"]), float(d["mu_m"]),
                     float(f["K"]), float(smax["K"]), float(smin["K"]), float(d["K"]), float(d["f_kgs"]), f["gate"]))
    header = [("test", "wallShear"),
              ("source", "Couto, Ruiz and Aguado (2013) Powder Technol. 237, 450, Table 1 (type I assays 1-7)"),
              ("control", "assay"), ("wall", "smooth steel, cylinder 1.0 m diameter"),
              ("unitWeight", "8392"),
              ("accuracy", "printed to 0.01; transcribed by hand from the table (docs/spec/hopper-data/"
                           "couto2013_table1.csv)"),
              ("units", "mu and K -, dischargeRate kg/s (screw conveyor, controlled)"),
              ("note", "back-calculated in the silo from the wall shear load and the normal pressures at the end "
                       "of filling, at rest (max and min) and at the highest discharge value; not a shear-tester "
                       "result")]
    write_csv(os.path.join(out, "wallShear_table1.csv"), header,
              ["assay", "muFilling", "muStaticMax", "muStaticMin", "muDischarge", "KFilling", "KStaticMax",
               "KStaticMin", "KDischarge", "dischargeRate", "gate"],
              wall, ["%d"] + ["%.2f"] * 8 + ["%.2f", "%s"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--papers", required=True)
    ap.add_argument("--only", choices=["moya", "karlsruhe", "couto"])
    a = ap.parse_args()
    for name, fn in (("moya", moya), ("karlsruhe", karlsruhe), ("couto", couto)):
        if a.only in (None, name):
            fn(a.papers)
            print("written:", name)


if __name__ == "__main__":
    main()
