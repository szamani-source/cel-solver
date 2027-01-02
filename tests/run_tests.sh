#!/bin/bash
# Author: Sia Zamani, first version 2026-11-11, celFoam 2.4.0 of 2026-12-31
#
# Regression tests. Run from anywhere with an OpenFOAM v2512 environment loaded.
# Exit code is non-zero if any test fails.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
fail=0

# CELFOAM_TEST_SHARD=i/n runs every n-th test starting at the i-th (CI splits long runs)
shard="${CELFOAM_TEST_SHARD:-1/1}"; si="${shard%/*}"; sn="${shard#*/}"; k=0
# CELFOAM_TEST_RESULTS=N also prints the last N lines of every test that passes: the numbers
# behind docs/manual/validation.html
results="${CELFOAM_TEST_RESULTS:-0}"
# a test may start several parallel runs at a time: not all on the first cores (decision 0239)
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
for t in "$root"/tests/test_*.sh; do
    k=$((k + 1))
    [ $(( (k - si) % sn )) -eq 0 ] || continue
    name="$(basename "$t" .sh)"
    t0=$SECONDS
    if bash "$t" > "$root/tests/$name.log" 2>&1; then
        echo "PASS  $name  ($((SECONDS - t0)) s)"
        [ "$results" -eq 0 ] || tail -n "$results" "$root/tests/$name.log" | sed 's/^/        /'
    else
        echo "FAIL  $name  (see tests/$name.log)"
        echo "----- last 40 lines of $name.log -----"
        tail -n 40 "$root/tests/$name.log"
        echo "--------------------------------------"
        fail=1
    fi
done

exit $fail
