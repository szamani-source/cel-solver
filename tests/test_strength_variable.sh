#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP L.12 (decisions 0164 and 0171): a library outside celFoam supplies the strain that the
# strength curve is read at.
# [1] without the library a uniformly sheared layer has the strength at its own plastic strain
# [2] with the stand-in add-on tests/addon it has the strength at twice that strain
# [3] when the library is not named under libs, celFoam says so (it used to crash)
# About 30 s, most of it for the compiler.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1

python3 "$root/tests/addon/hardening_check.py" "$work" own

# the add-on goes to its own folder, not beside celFoam's libraries
cp -r "$root/tests/addon" "$work/addon"
mkdir "$work/lib"
ln -s "$FOAM_USER_LIBBIN"/libcel*.so "$work/lib/"
CEL_SOLVER="$root" FOAM_USER_LIBBIN="$work/lib" bash "$work/addon/Allwmake" > "$work/log.wmake" 2>&1 \
    || { cat "$work/log.wmake"; exit 1; }
LD_LIBRARY_PATH="$work/lib:$LD_LIBRARY_PATH" python3 "$root/tests/addon/hardening_check.py" "$work" doubled

cp -r "$root/tests/addon/tutorials/hardeningLayer" "$work/nolib"
sed -i '/^libs /d' "$work/nolib/system/controlDict"
cd "$work/nolib"
blockMesh > log.blockMesh
if celFoam > log.celFoam 2>&1; then
    echo "celFoam ran without the library that supplies the strength strain"; exit 1
fi
if ! grep -q "Unknown strengthVariable type doubledStrain" log.celFoam \
    || ! grep -q "Is its library named under libs" log.celFoam; then
    tail -15 log.celFoam; echo "  without the library: FAIL (no clear message)"; exit 1
fi
echo "  without the library: PASS (celFoam names the missing type and where to look)"
echo "test_strength_variable: PASS"
