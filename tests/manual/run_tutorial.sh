#!/bin/bash
# Run one tutorial in full, as its page says, in a copy, and print what its plot script reports.
#
#   tests/manual/run_tutorial.sh solid/siloDischarge
#   tests/manual/run_tutorial.sh solid/coutoHopper dp standard slowflow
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
./Allrun "$@" > "$top/run.log" 2>&1 || rc=1
echo "== $t $*: Allrun exit $rc, $((SECONDS - t0)) s"
[ "$rc" = 0 ] || tail -n 15 "$top/run.log"
if [ -f plot.py ]; then
    python3 plot.py > "$top/plot.log" 2>&1 || { rc=1; echo "plot.py failed"; tail -n 15 "$top/run.log"; }
    cat "$top/plot.log"
fi
exit $rc
