#!/bin/bash
# Author: Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31
#
# WP CAL.1: the single-point material test driver (decision 0218).
#
# 1. Kernel (g++, no OpenFOAM): tests/constitutive/pointTestCheck.C drives the C++ kernel
#    through src/celConstitutive/kernel/celPointDriver and checks it against closed forms:
#    Mohr-Coulomb and Drucker-Prager (three fits) drained triaxial compression and
#    extension strengths at 50, 100 and 200 kPa, cohesive and cohesionless (1e-6); the
#    fitted cones meet Mohr-Coulomb where fitted; elastic K0 = nu/(1 - nu) (1e-12);
#    compaction cap loading on the lambda* line (isotropic and oedometer, 1e-9) and
#    elastic unloading; triaxial dilatancy from psi (1e-6); steady drained simple shear
#    tau/sigma_n (Davis 1968) and d(eps_yy)/d(gamma) = tan(psi) (1e-4); stage control
#    (held stresses, constant volume, mixed = triaxial bit for bit, refusals). Then the
#    same curves as prototype/constitutive/driver.py (tests/gen_point_test_reference.py,
#    11 curves, every model) to a relative 1e-9 (about 3e-12 seen).
# 2. celPointTest (needs OpenFOAM; required in CI): runs the documented example case
#    applications/utilities/celPointTest/example and checks the CSV curves against the
#    closed forms computed here in Python, independently of the C++ ones: triaxial peaks
#    at three confining stresses and in extension (1e-6), drained simple shear (1e-4),
#    the mixed stage equal to the drained triaxial, undrained volume zero, held radial
#    stress; elastic K0 with the material switched to linearElastic; cap slope with
#    capLambda added (and psi 0); bad input stops with an error.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
kernel="$root/src/celConstitutive/kernel"

echo "== 1. Point driver on the kernel (g++)"
g++ -std=c++17 -O2 -Wall -Wextra -Werror -I"$kernel" \
    "$root/tests/constitutive/pointTestCheck.C" "$kernel"/*.C -o "$work/pointTestCheck"
python3 "$root/tests/gen_point_test_reference.py" "$work/reference.txt"
"$work/pointTestCheck" "$work/reference.txt"

echo
echo "== 2. celPointTest"
if [ -z "${WM_PROJECT_DIR:-}" ]
then
    if [ -n "${CI:-}" ]
    then
        echo "FAIL: OpenFOAM environment not loaded in CI"
        exit 1
    fi
    echo "SKIPPED: OpenFOAM not loaded, celPointTest not checked here"
    exit 0
fi
command -v celPointTest > /dev/null || { echo "FAIL: celPointTest not built (run ./Allwmake)"; exit 1; }

cp -r "$root/applications/utilities/celPointTest/example" "$work/case"
cd "$work/case"
celPointTest > log.celPointTest 2>&1 || { tail -n 30 log.celPointTest; exit 1; }
grep -q '^End' log.celPointTest
grep 'closed form' log.celPointTest

# elastic K0: same tests with the material made linear elastic
cp constant/materialProperties constant/elastic
foamDictionary -entry type -set linearElastic constant/elastic > /dev/null
celPointTest -material constant/elastic -test oedometer -dict system/pointTestDict \
    -case . > log.elastic 2>&1 || { tail -n 30 log.elastic; exit 1; }
mv postProcessing/celPointTest/oedometer.csv elastic_oedometer.csv

# compaction cap
cp constant/materialProperties constant/cap
foamDictionary -entry capLambda -add 0.05 constant/cap > /dev/null
foamDictionary -entry capP0 -add 1e3 constant/cap > /dev/null
# psi 0: the friction return then keeps p, so loading on the cap stays on the line
# (with dilatancy the oedometer path reaches the friction cone and the return adds volume);
# capLambda 0.05: K capLambda = 833 kPa stays above the largest p (the cap acts below it)
foamDictionary -entry psi -set 0 constant/cap > /dev/null
celPointTest -material constant/cap -test oedometer > log.cap 2>&1 || { tail -n 30 log.cap; exit 1; }
grep 'capLambda' log.cap
mv postProcessing/celPointTest/oedometer.csv cap_oedometer.csv

# bad input stops
sed 's/type triaxial; axialStrain 0.05/type shearBox; axialStrain 0.05/' system/pointTestDict > system/bad
if celPointTest -dict system/bad -test extension100 > log.bad 2>&1
then
    echo "FAIL: an unknown stage type was accepted"; exit 1
fi
grep -q "unknown stage type 'shearBox'" log.bad
echo "  ok  : unknown stage type stops celPointTest"

python3 - <<'PY'
import csv, math, sys

def load(name):
    with open(name) as f:
        rows = [r for r in csv.reader(f) if not r[0].startswith("#")]
    head = rows[0]
    return [dict(zip(head, map(float, r))) for r in rows[1:]]

fails = 0
def check(ok, what):
    global fails
    print("  %s: %s" % ("ok  " if ok else "FAIL", what))
    fails += 0 if ok else 1

phi, psi, nu, lam = math.radians(33), math.radians(3), 0.3, 0.05
N = (1 + math.sin(phi)) / (1 - math.sin(phi))
d = "postProcessing/celPointTest/"
for name, sr in (("triaxial50", 50e3), ("triaxial100", 100e3), ("triaxial200", 200e3)):
    c = load(d + name + ".csv")
    q = max(abs(r["sigma_zz"] - r["sigma_xx"]) for r in c)
    qc = (N - 1) * sr
    held = max(abs(r["sigma_xx"] + sr) for r in c if r["stage"] == c[-1]["stage"])
    check(abs(q / qc - 1) < 1e-6 and held < 1e-6 * sr,
          "%s: peak q %.9g Pa, Mohr-Coulomb (N - 1) sigma_r %.9g Pa, radial held to %.1e Pa"
          % (name, q, qc, held))
c = load(d + "extension100.csv")
q = max(abs(r["sigma_zz"] - r["sigma_xx"]) for r in c)
qc = 100e3 - 100e3 / N
check(abs(q / qc - 1) < 1e-6, "extension100: q %.9g Pa, closed form %.9g Pa" % (q, qc))
c = load(d + "undrained100.csv")
check(max(abs(r["eps_v"]) for r in c) < 1e-15, "undrained100: volume constant")
m = load(d + "mixedExample.csv")
q = max(r["q"] for r in m)
check(abs(q / ((N - 1) * 100e3) - 1) < 1e-6, "mixedExample: peak q %.9g Pa = triaxial closed form" % q)
s = load(d + "simpleShear100.csv")
a, b = s[-2], s[-1]
ratio = b["sigma_xy"] / -b["sigma_yy"]
rc = math.sin(phi) * math.cos(psi) / (1 - math.sin(phi) * math.sin(psi))
dil = (b["eps_yy"] - a["eps_yy"]) / (b["gamma_xy"] - a["gamma_xy"])
check(abs(ratio / rc - 1) < 1e-4 and abs(dil - math.tan(psi)) < 1e-4
      and abs(b["sigma_yy"] + 100e3) < 1e-6,
      "simpleShear100: tau/sigma_n %.6f (Davis %.6f), dilatancy %.6f (tan psi %.6f)"
      % (ratio, rc, dil, math.tan(psi)))
e = load("elastic_oedometer.csv")
k0 = (e[150]["sigma_xx"] - e[50]["sigma_xx"]) / (e[150]["sigma_zz"] - e[50]["sigma_zz"])
check(abs(k0 / (nu / (1 - nu)) - 1) < 1e-12, "elastic oedometer: K0 %.15f, nu/(1 - nu) %.15f"
      % (k0, nu / (1 - nu)))
cp = load("cap_oedometer.csv")
load_stage = [r for r in cp if r["stage"] == 1][100:]
worst = 0
for r0, r1 in zip(load_stage, load_stage[1:]):
    sl = -(r1["eps_v"] - r0["eps_v"]) / math.log(r1["p"] / r0["p"])
    worst = max(worst, abs(sl / lam - 1))
unl = [r for r in cp if r["stage"] == 2]
check(worst < 1e-9 and unl[-1]["pc"] == unl[0]["pc"],
      "cap oedometer: loading slope d(eps_v)/d(ln p) = -lambda* to %.1e, cap pressure kept"
      " while unloading (%.6g kPa)" % (worst, unl[0]["pc"] / 1e3))
sys.exit(1 if fails else 0)
PY
echo
echo "PASS: test_point_test"
