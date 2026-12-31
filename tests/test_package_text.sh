#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.4.0 of 2026-12-31
#
#
# Decision 0197: what a user receives does not depend on where the source is hosted.
# 1. No file of the package names the hosting service or its container registry (the folder of the
#    automatic checks stays out of the package; the formula library in docs/manual/assets/katex is
#    other people's file and is not changed). In a tree without git the logs that the test run itself
#    writes, tests/*.log, are left out too: they hold paths of the machine, not text of the package.
#    So is what install.sh puts beside the source, such as numpy in python/ (decision 0221).
# 2. install.sh --apptainer without an image says what to give it, and goes online for nothing.
# 3. In a clone: git archive, which makes the package, leaves the automatic checks out.
# A few seconds.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fail=0
ok() { if [ "$1" = 0 ]; then echo "  $2: PASS"; else echo "  $2: FAIL"; fail=1; fi; }

word='git''hub'; registry='gh''cr\.io'
cd "$root" || exit 1
if [ -d .git ]; then git ls-files; else find . -type f | sed 's#^\./##'; fi \
    | grep -v -E '^\.git|^docs/manual/assets/katex/|/lnInclude/|/linux64|^(platforms|thirdparty|addons|python|bin|etc|OpenFOAM-[^/]*)/|^tests/[^/]*\.log$' > "$work/files"
tr '\n' '\0' < "$work/files" | xargs -0 grep -n -i -I -E "$word|$registry" 2> /dev/null \
    | cut -c1-200 > "$work/found"
cat "$work/found"
[ "$(wc -l < "$work/files")" -gt 500 ] && [ ! -s "$work/found" ]
ok $? "1 no reference to the hosting service in $(wc -l < "$work/files") files"

mkdir "$work/bin"
printf '#!/bin/sh\necho called "$@" >> "%s/called"\nexit 1\n' "$work" > "$work/bin/apptainer"
chmod +x "$work/bin/apptainer"
if (unset CELFOAM_IMAGE; PATH="$work/bin:$PATH" "$root/install.sh" --apptainer --prefix "$work/p" --no-link --no-test) \
    > "$work/log" 2>&1; then code=0; else code=1; fi
if [ -d "$root/thirdparty" ]; then
    echo "  2 skipped: this is an offline package, it has the image"
else
    [ "$code" = 1 ] && grep -q -- "--sif FILE" "$work/log" && [ ! -e "$work/called" ]
    ok $? "2 --apptainer without an image names the ways to give one"
fi

if [ -d .git ]; then
    git archive HEAD | tar -tf - > "$work/list"
    grep -qx "install.sh" "$work/list" && ! grep -q "^\.git" "$work/list"
    ok $? "3 the package holds no files of the hosting service"
fi
[ "$fail" = 0 ] && echo "test_package_text: PASS" || { echo "test_package_text: FAIL"; exit 1; }
