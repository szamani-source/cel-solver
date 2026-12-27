#!/bin/bash
# Author: Sia Zamani, first version 2026-11-18, celFoam 2.3.0 of 2026-12-26
#
# WP 3.6e done-when (decision 0050): granular column collapse with mu(I)
# (decision 0037 placeholders) and the recommended flow rules (decision 0185),
# 10 mm cells, a = 0.5 and 2 at E = 1 MPa and T0's E = 10 MPa. Every case is
# checked against decision 0019: run-out 0.30 to 0.90 (a = 0.5) and 1.2 to
# 3.6 (a = 2), top kept within a cell at a = 0.5, fitted slope <= 37 deg,
# mass to 1e-10, no stress in empty cells. Four cases in parallel, about
# 4 minutes on 4 cores.
#
# --old-rules runs the set of 2.2.3 and older, flowImpedance and normalCap
# alone, with the same limits. Since the floor's friction is right (decision
# 0191) that set is too short at 10 MPa: 0.25 and 1.00 (decision 0050).
#
#   tests/manual/test_collapse_mui.sh                # all four cases
#   tests/manual/test_collapse_mui.sh 0.5:10         # a:E_MPa
#   tests/manual/test_collapse_mui.sh --old-rules    # fails at 10 MPa
set -eu
root="$(cd "$(dirname "$0")/../.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

rules="fullBlend yes;
fullBlendVoid (0.02 0.2);
yieldShearJump no;
slowFlowJump yes;"
if [ "${1:-}" = --old-rules ]; then rules=""; shift; fi
export CEL_EXTRA_MATERIAL="mu2 0.961813;
I0 0.279;
d 0.001;
rhoS 2650.0;
flowImpedance yes;
normalCap yes;
$rules
${CEL_EXTRA_MATERIAL:-}"
export CEL_COLLAPSE_CHECK_ALL=1

cases=("$@")
[ ${#cases[@]} -gt 0 ] || cases=(0.5:10 2:10 0.5:1 2:1)
pids=()
for c in "${cases[@]}"
do
    mkdir -p "$work/$c"
    python3 "$root/tests/collapse/collapse_checks.py" "$work/$c" "$c" \
        > "$work/$c.log" 2>&1 &
    pids+=($!)
done
fail=0
for i in "${!pids[@]}"
do
    wait "${pids[$i]}" || fail=1
    grep -E "a = |run-out|checked|recorded" "$work/${cases[$i]}.log"
done
if [ $fail -eq 0 ]; then echo "Collapse with mu(I): ALL PASS"; else echo "Collapse with mu(I): FAILED"; fi
exit $fail
