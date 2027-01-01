#!/bin/bash
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
#
# WP CAL.2 (decision 0219): the calibration datasets load, carry their source, figure or table and accuracy,
# and reproduce the numbers their papers print. 1. The reader accepts every dataset and 2. refuses broken
# files. 3. Moya 2024 wheat, the Karlsruhe subset and Couto wall friction against the printed values (2 %, or
# the paper's own standard deviation for a fitted value). Python standard library only; a few seconds.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
reader="$root/tools/celcalib/calibdata.py"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fail=0
ok() { if [ "$1" = 0 ]; then echo "  $2: PASS"; else echo "  $2: FAIL"; fail=1; fi; }

echo "1. every dataset loads"
python3 "$reader" --list > "$work/list.txt"; ok $? "reader accepts docs/spec/calibration-data"
grep "curves" "$work/list.txt" | sed 's/^/     /'

echo "2. broken files are refused"
good="$root/docs/spec/calibration-data/wichtmann2016-karlsruhe"
refuse() {  # $1 label, $2 sed expression applied to one curve file
    rm -rf "$work/d"; mkdir -p "$work/d"; cp -r "$good" "$work/d/"
    sed -i "$2" "$work/d/wichtmann2016-karlsruhe/triaxialCompression_CD01.csv"
    ! python3 "$reader" --data "$work/d" > /dev/null 2>&1; ok $? "$1"
}
refuse "no accuracy" '/^# accuracy:/d'
refuse "no source" '/^# source:/d'
refuse "unknown test" 's/^# test: .*/# test: tensileWhatever/'
refuse "confining stress not negative" 's/^# confining: -/# confining: /'
refuse "control not in the first column" 's/^# control: .*/# control: deviator/'
refuse "deviator of the wrong sign" 's/,-\([0-9.]*\),/,\1,/'
refuse "a value that is not a number" '$s/.*/-0.3,abc,0.01/'
rm -rf "$work/d"; mkdir -p "$work/d"; cp -r "$good" "$work/d/"
cp "$work/d/wichtmann2016-karlsruhe/triaxialCompression_CD01.csv" "$work/d/wichtmann2016-karlsruhe/unlisted_X.csv"
! python3 "$reader" --data "$work/d" > /dev/null 2>&1; ok $? "a file source.yaml does not describe"
rm -rf "$work/d"; mkdir -p "$work/d"; cp -r "$good" "$work/d/"; sed -i '/^licence:/,/^retrieved:/{/^retrieved:/!d}' \
    "$work/d/wichtmann2016-karlsruhe/source.yaml"
! python3 "$reader" --data "$work/d" > /dev/null 2>&1; ok $? "source.yaml without a licence"

echo "3. printed values"
python3 "$root/tests/calibdata/printed_values.py"; ok $? "datasets reproduce the papers' printed values"

[ "$fail" = 0 ] && echo "calib data: PASS" || echo "calib data: FAILED"
exit $fail
