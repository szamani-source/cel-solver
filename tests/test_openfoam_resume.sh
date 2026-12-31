#!/bin/bash
# Author: Sia Zamani, first version 2026-12-27, celFoam 2.4.0 of 2026-12-31
#
# Decision 0198: install.sh goes on with an OpenFOAM build that was killed (job time limit, restart).
# 1. A tree whose build log still ends in .part does not count as built, although its libraries and
# programs are there; one with the renamed log does, and one without decomposePar does not.
# 2. Before it goes on, empty objects and the files of the last five minutes are deleted, older ones
# stay; a finished build is left alone. No compiler, no network, one second.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"; trap 'rm -rf "$work"' EXIT
fail=0
ok() { if [ "$1" = 0 ]; then echo "  $2: PASS"; else echo "  $2: FAIL"; fail=1; fi; }
SUDO=""
eval "$(sed -n '/^foamBuilt()/,/^}/p; /^dropHalfWritten()/,/^}/p' "$root/install.sh")"

f="$work/foam"; p="$f/platforms/linux64GccDPInt32Opt"; o="$f/build/linux64GccDPInt32Opt/src"
mkdir -p "$p/lib" "$p/bin" "$o"
echo x > "$p/lib/libOpenFOAM.so"; echo x > "$p/bin/blockMesh"; echo x > "$p/bin/decomposePar"
echo x > "$o/old.o"; : > "$o/empty.o"
find "$f" -type f -exec touch -d "2026-12-25 10:00:00" {} +
echo x > "$o/late.o"; echo x > "$p/lib/libLate.so"
touch -d "2026-12-25 11:58:00" "$o/late.o"; touch -d "2026-12-25 12:00:30" "$p/lib/libLate.so"
echo log > "$f/log.Allwmake.part"; touch -d "2026-12-25 12:00:00" "$f/log.Allwmake.part"

! foamBuilt "$f"; ok $? "1 a killed build is not finished"
dropHalfWritten "$f"
[ ! -e "$o/empty.o" ] && [ ! -e "$o/late.o" ] && [ ! -e "$p/lib/libLate.so" ]; ok $? "2 half-written files are gone"
[ -s "$o/old.o" ] && [ -s "$p/lib/libOpenFOAM.so" ]; ok $? "2 older files stay"
mv "$f/log.Allwmake.part" "$f/log.Allwmake"
foamBuilt "$f"; ok $? "1 a finished build counts"
: > "$o/new.o"; dropHalfWritten "$f"; [ -e "$o/new.o" ]; ok $? "2 a finished build is left alone"
rm "$p/bin/decomposePar"; ! foamBuilt "$f"; ok $? "1 a missing program counts as not built"

if [ "$fail" -eq 0 ]; then echo "openfoam resume: PASS"; else echo "openfoam resume: FAILED"; fi
exit $fail
