#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP TU.5: the tutorials explain themselves (for a new user or another Claude agent).
#
# [1] Every entry of every tutorial input file has a comment, every README says what the
#     case teaches, tutorials/LESSONS.md names every tutorial, and all links work.
# [2] The check notices an entry without a comment, a README without its lessons and a
#     broken link (otherwise [1] would prove nothing).
# [3] Cases written by the setup tool are explained in the same way.
# Under a minute.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rc=$?; set +e; rm -rf "$work"; exit $rc' EXIT
check="$root/tools/check_tutorial_comments.py"

echo "[1] tutorials as shipped"
python3 "$check" --list "$root/tutorials"

echo "[2] the check fails where it should"
cp -r "$root/tutorials" "$work/tutorials"
notices() {   # notices WHAT TEXT: the check fails and its output has TEXT
    if out="$(python3 "$check" --list "$work/tutorials")"; then
        echo "FAIL: $1 not noticed"; exit 1
    fi
    echo "$out" | grep -q "$2" || { echo "$out"; echo "FAIL: no '$2' for $1"; exit 1; }
    echo "  $1: noticed"
}
f="solid/siloDischarge/constant/materialProperties"
printf '\nnewSetting yes;\n' >> "$work/tutorials/$f"
notices "an entry without a comment" "newSetting"
cp "$root/tutorials/$f" "$work/tutorials/$f"
f="solid/smokeBox/README.md"
sed -i 's/^## What this case teaches/## Notes/' "$work/tutorials/$f"
notices "a README without lessons" "smokeBox/README.md: no section"
cp "$root/tutorials/$f" "$work/tutorials/$f"
echo "[gone](solid/noSuchCase/README.md)" >> "$work/tutorials/LESSONS.md"
notices "a broken link" "noSuchCase"

echo "[3] cases written by the setup tool"
for yaml in solid/setupPlaneTank/planeTank solid/conicalSilo/celSetup solid/siloFed/celSetup \
    solidFluid/consolidatingColumn/celSetup solidFluidThermal/hotSiloDischarge/celSetup \
    solidFluidThermal/cylindricalSilo/celSetup; do
    case="$work/$(basename "$(dirname "$yaml")")"
    python3 "$root/tools/celSetup" "$root/tutorials/$yaml.yaml" "$case" > "$case.log" 2>&1 \
        || { cat "$case.log"; exit 1; }
    python3 "$check" --case "$case"
done
echo "test_tutorial_comments: PASS"
