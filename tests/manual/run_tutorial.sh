#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# Run one tutorial in full, as its page says, in a copy, and print what its plot script reports,
# and whether the density of its cells fits their pressure.
#
#   tests/manual/run_tutorial.sh solid/siloDischarge
#   tests/manual/run_tutorial.sh solid/coutoHopper dp standard slowflow
#   tests/manual/run_tutorial.sh solid/clusterRun 1.0 + 1.0 1 whole    # two runs, one after the other
#   CEL_WORK=/scratch/run tests/manual/run_tutorial.sh solidFluid/cylindricalSilo fine
#
# The copy is $CEL_WORK/<tutorial>_<arguments> (default ./tutorial-runs). A run that was stopped goes
# on where its Allrun can. Exit code 1 if the run or the plot failed. The workflow `tutorials` runs
# all tutorials like this, each on a machine of its own.
set -u
root="$(cd "$(dirname "$0")/../.." && pwd)"
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
t="$1"; shift
tag="$(echo "$t $*" | sed 's/ *$//' | tr '/ ' '__')"
mkdir -p "${CEL_WORK:-tutorial-runs}/$tag/tutorials/$(dirname "$t")"
top="$(cd "${CEL_WORK:-tutorial-runs}/$tag" && pwd)"
d="$top/tutorials/$t"
[ -d "$d" ] || cp -r "$root/tutorials/$t" "$d"
[ ! -d "$root/tutorials/common" ] || cp -r "$root/tutorials/common" "$top/tutorials/"
ln -sfn "$root/tools" "$top/tools"
export CELFOAM_DIR="${CELFOAM_DIR:-$root}" OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
cd "$d" || exit 1
t0=$SECONDS; rc=0
: > "$top/run.log"
call=()
for a in "$@" +; do
    if [ "$a" != + ]; then call+=("$a"); continue; fi
    ./Allrun ${call[@]+"${call[@]}"} >> "$top/run.log" 2>&1 || rc=1
    call=()
done
echo "== $t $*: Allrun exit $rc, $((SECONDS - t0)) s"
[ "$rc" = 0 ] || tail -n 15 "$top/run.log"
if [ -f plot.py ]; then
    python3 plot.py > "$top/plot.log" 2>&1 || { rc=1; echo "plot.py failed"; tail -n 15 "$top/run.log"; }
    cat "$top/plot.log"
else
    tail -n 40 "$top/run.log"         # its Allrun writes the report itself
fi
# Is every full cell as dense as its pressure says (tools/density_check.py)? Reported, not judged
find . -path "*/constant/materialProperties" | sort | while read -r m; do
    c="$(dirname "$(dirname "$m")")"
    ls "$c"/[0-9]*/epsP > /dev/null 2>&1 || continue
    echo "density, $c: $(python3 "$root/tools/density_check.py" "$c" 2>&1 | tail -n 1)"
done
exit $rc
