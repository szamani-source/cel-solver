#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.4.0 of 2026-12-31
#
# WP L.13 (decision 0174): every Python file runs with Python 3.9, the oldest that INSTALL.md
# names, and the check finds what older versions refuse. No numpy.trapezoid without its older name.
# The packages that install.sh puts into python/ are not ours and are left alone (decision 0217).
# A second.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fail=0
python3 "$root/tools/check_python_version.py" || fail=1
mkdir -p "$work/tools" "$work/python/numpy" "$work/OpenFOAM-v2512/bin"
cat > "$work/a.py" <<'PY'
k = "a"
print(f"{k + " ":<4}")
PY
printf 'def f(x):\n    match x:\n        case 1:\n            return 2\n' > "$work/b.py"
cp "$work/b.py" "$work/python/numpy/n.py"; cp "$work/b.py" "$work/OpenFOAM-v2512/bin/o.py"
printf "k = 'a'\nprint(f\"{k + ' ':<4}\")\n" > "$work/c.py"
out="$(python3 "$root/tools/check_python_version.py" "$work")" && { echo "FAIL: planted errors not found"; fail=1; }
[ "$(echo "$out" | grep -c '^[ab]\.py')" = 2 ] && ! echo "$out" | grep -q '^c\.py\|^python\|^OpenFOAM' \
    || { echo "FAIL: wrong files named: $out"; fail=1; }
# numpy 2 renamed trapz to trapezoid; clusters have numpy 1
if grep -rn "np\.trapezoid(" --include=*.py "$root/tools" "$root/tutorials" "$root/tests"; then
    echo "FAIL: use getattr(np, 'trapezoid', None) or np.trapz"; fail=1
fi
[ "$fail" -eq 0 ] && echo "Python version check: PASS"
exit $fail
