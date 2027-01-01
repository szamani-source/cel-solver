#!/usr/bin/env python3
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""The calibration datasets reproduce the numbers their papers print (WP CAL.2, decision 0219).

Run by tests/test_calib_data.sh. One line per check, PASS or FAIL, then INFO lines that are reported but
not judged. Python standard library only. Tolerances: 2 % on a printed value (the "done when" of CAL.2),
or the paper's own standard deviation where it gives one for a fitted value.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools", "celcalib"))
import calibdata  # noqa: E402

fails = 0


def check(ok, text):
    global fails
    print("  %s  %s" % ("PASS" if ok else "FAIL", text))
    fails += 0 if ok else 1


def near(value, target, rel=0.02):
    return abs(value - target) <= rel * abs(target)


def linfit(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    return b, my - b * mx


ds = calibdata.load_all()
print("datasets: %s" % ", ".join("%s (%d curves)" % (k, len(v.curves)) for k, v in ds.items()))
for name in ("moya2024-wheat", "wichtmann2016-karlsruhe", "couto2013-wheat"):
    check(name in ds, "dataset %s is there, with source, figure or table and accuracy for every curve" % name)

# ------------------------------------------------------------------------------------------ Moya 2024
print("Moya et al. 2024 wheat")
mo = ds["moya2024-wheat"].curves
normals = (10, 20, 50, 100, 200, 300)


def peaks(m):
    """{normal kPa: [peak of replicate 1, peak of replicate 2]} in kPa."""
    return {n: [max(mo["directShear_m%s_n%03d_r%d" % (m, n, r)].column("shearStress")) / 1e3 for r in (1, 2)]
            for n in normals}


for m, printed in (("7.5", 136.0), ("15.5", 175.0)):
    p = max(peaks(m)[300])
    check(near(p, printed), "peak shear at 300 kPa, %s %%: %.1f kPa, printed %.0f (Section 3.2.1)" % (m, p, printed))

# Table 2 (all loads) and Table 3 (100-300 kPa): (phi deg, sd, c kPa, sd)
TABLE2 = {"7.5": (22.9, 0.6, 10.98, 1.82), "15.5": (28.6, 0.5, 6.47, 1.88)}
TABLE3_HIGH = {"7.5": (21.2, 1.1, 18.98, 4.88), "15.5": (29.3, 1.4, 2.74, 7.06)}
TABLE3_LOW = {"7.5": (28.2, 2.2, 6.81, 1.56), "15.5": (29.2, 1.7, 6.71, 1.20)}
for m in ("7.5", "15.5"):
    pk = peaks(m)
    for label, table, loads in (("Table 2, 10-300 kPa", TABLE2, normals), ("Table 3, 100-300 kPa", TABLE3_HIGH,
                                                                             (100, 200, 300))):
        x = [n for n in loads for _ in (1, 2)]
        y = [v for n in loads for v in pk[n]]
        b, a = linfit(x, y)
        phi = math.degrees(math.atan(b))
        t = table[m]
        check(near(phi, t[0]), "%s %s %%: phi %.2f deg, printed %.1f" % (label, m, phi, t[0]))
        check(abs(a - t[2]) <= t[3], "%s %s %%: c %.2f kPa, printed %.2f +- %.2f" % (label, m, a, t[2], t[3]))
    x = [n for n in (10, 20, 50) for _ in (1, 2)]
    y = [v for n in (10, 20, 50) for v in pk[n]]
    b, a = linfit(x, y)
    phi = math.degrees(math.atan(b)); t = TABLE3_LOW[m]
    check(abs(phi - t[0]) <= t[1], "Table 3, 10-50 kPa %s %%: phi %.2f deg, printed %.1f +- %.1f" % (m, phi, t[0], t[1]))
    check(abs(a - t[2]) <= t[3], "Table 3, 10-50 kPa %s %%: c %.2f kPa, printed %.2f +- %.2f" % (m, a, t[2], t[3]))

GAIN = {"7.5": 3, "10": 5, "10.5": 5, "13.4": 9, "15.5": 6}
for m, printed in GAIN.items():
    g = mo["oedometer_m%s" % m].column("specificWeight")
    gain = 100 * (max(g) / g[0] - 1)
    check(abs(gain - printed) <= 1.0, "oedometer %s %%: specific weight gain 0-256 kPa %.1f %%, printed about %d %% "
                                      "(Section 3.3)" % (m, gain, printed))

for m in ("7.5", "15.5"):
    pk = peaks(m)
    print("  INFO  %s %%: mean peaks (kPa) %s" % (m, ", ".join("%d: %.1f" % (n, sum(pk[n]) / 2) for n in normals)))
TABLE4 = {"13.4": (15.3, 13.2, 8.2, 3.6, 8.3, 0.8), "7.5": (14.2, 11.6, 6.5, 3.6, 7.0, 2.8)}
for m, t4 in TABLE4.items():
    out = []
    for n, psi4 in zip(normals, t4):
        c = mo["directShear_m%s_n%03d_vertical" % (m, n)]
        h, v = c.column("horizontalDisplacement"), c.column("verticalDisplacement")
        s = max((v[i + 1] - v[i - 1]) / (h[i + 1] - h[i - 1]) for i in range(1, len(h) - 1))
        out.append("%d: %.1f (%.1f)" % (n, math.degrees(math.atan(s)), psi4))
    print("  INFO  %s %%: steepest dilation angle of Figure 10 (Table 4): %s" % (m, ", ".join(out)))

# --------------------------------------------------------------------------------- Karlsruhe fine sand
print("Karlsruhe fine sand (Wichtmann and Triantafyllidis 2016, points of Mendez et al. 2023)")
ka = ds["wichtmann2016-karlsruhe"]
EMIN, EMAX, PHIC = 0.677, 1.054, 33.1
ID_ERRATA = {"triaxialCompression_CD14": 0.615}   # Table 2 prints ID0 0.64 for e0 0.822; eq. 4 gives 0.615
worst_id, first = 0.0, []
for c in ka.curves.values():
    e0, i0 = c.header["voidRatio0"], c.header["relativeDensity0"]
    if c.name in ID_ERRATA:
        print("  INFO  %s: Table 2 prints ID0 %.2f, its e0 gives %.3f (inconsistent in the paper; header keeps "
              "the printed value)" % (c.name, i0, (EMAX - e0) / (EMAX - EMIN)))
    else:
        worst_id = max(worst_id, abs((EMAX - e0) / (EMAX - EMIN) - i0))
    if c.header["test"] == "oedometer":
        e = c.column("voidRatio")
        first.append((e0, e[0]))
        check(e[0] <= e0 and all(b <= a + 1e-4 for a, b in zip(e, e[1:])),
              "%s: void ratio starts below e0 = %g and falls with load" % (c.name, e0))
first.sort()
check(all(b[1] > a[1] for a, b in zip(first, first[1:])), "oedometer void ratios at the first load keep the order "
      "of Table 1 e0")
print("  INFO  void ratio lost between e0 and the first load (10 kPa): %.1f %% (loosest) to %.1f %% (densest)"
      % (100 * (1 - first[-1][1] / first[-1][0]), 100 * (1 - first[0][1] / first[0][0])))
check(worst_id <= 0.011, "ID0 = (emax - e0)/(emax - emin) matches Tables 1 and 2 to rounding (worst %.3f)" % worst_id)
for name, chk in ka.checks.items():
    a, b = ka.curves[name], chk
    d = max(abs(x - y) for col in ("axialStress", "voidRatio") for x, y in zip(a.column(col), b.column(col))
            if col == "voidRatio") if len(a.rows) == len(b.rows) else 1.0
    ds_ = max(abs(x - y) for x, y in zip(a.column("axialStress"), b.column("axialStress"))) if len(a.rows) == len(b.rows) else 1e9
    check(d < 2e-4 and ds_ < 200, "%s: Figure 3a and Figure 6 readings agree (void ratio %.1e, stress %.0f Pa)" % (name, d, ds_))
for c in ka.curves.values():
    if c.header["test"] != "triaxialCompression":
        continue
    p0 = -c.header["confining"]
    q = -c.column("deviator")[-1]
    eta = q / (p0 + q / 3)
    phi = math.degrees(math.asin(3 * eta / (6 + eta)))
    if c.header["relativeDensity0"] < 0.3:
        check(abs(phi - PHIC) <= 1.5, "%s (loose, p0 %.0f kPa): friction at the end %.1f deg, phi_c %.1f deg (C01)"
              % (c.name, p0 / 1e3, phi, PHIC))
    else:
        print("  INFO  %s (medium dense): friction at the end %.1f deg (above phi_c, still dilating)" % (c.name, phi))

# ------------------------------------------------------------------------------------------ Couto 2013
print("Couto et al. 2013 wall friction")
cw = ds["couto2013-wheat"].curves["wallShear_table1"]
import csv  # noqa: E402
ref = os.path.join(HERE, "..", "..", "docs", "spec", "hopper-data", "couto2013_table1.csv")
rows = list(csv.DictReader(l for l in open(ref) if not l.startswith("#")))
src = {(int(r["test"]), r["phase"], r["stat"]): float(r["mu_m"]) for r in rows}
same = all(abs(row[1] - src[(row[0], "filling", "max")]) < 1e-9 and abs(row[4] - src[(row[0], "discharge", "max")]) < 1e-9
           for row in cw.rows)
check(same and len(cw.rows) == 7, "wall friction of the 7 assays equals the repository's Table 1 transcription")
mus = cw.column("muFilling") + cw.column("muDischarge")
check(min(mus) == 0.17 and max(mus) == 0.28, "wall friction range %.2f to %.2f, printed 0.17 to 0.28" % (min(mus), max(mus)))
mf = cw.column("muFilling")
print("  INFO  mean wall friction at the end of filling %.3f (celFoam Couto tutorials use 0.20)" % (sum(mf) / len(mf)))

print("printed values: %s" % ("PASS" if fails == 0 else "FAILED (%d)" % fails))
sys.exit(1 if fails else 0)
