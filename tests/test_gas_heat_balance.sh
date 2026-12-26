#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# WP F.11: the heat the pore gas carries (decision 0176). The hot silo tutorial on
# 20 mm cells and soft (0.1 MPa), with pore gas: hot sand under a sinking surface,
# gas moving with the grains, through the pores, across the surface and out of the
# outlet. The thermal energy must change by exactly what the walls, the outlet and
# the atmosphere bring: balance within 1e-12 of the energy, with one temperature,
# with two, with gas properties that follow the temperature, and with gas flow in
# the void. Up to 2.2.3 the balance was off by 3e-5 (gas carried through the outlet
# and across the surface was left out). About 10 s on 2 cores.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

# run NAME thermalModel gasModel variableGas
run()
{
    local c="$work/$1"
    mkdir -p "$work"
    cp -r "$root/tutorials/solidFluidThermal/hotSiloDischarge" "$c"
    rm -rf "$c"/0 "$c"/[0-9]*.[0-9]* "$c"/log.*
    cp -r "$root/tutorials/solidFluidThermal/hotSiloDischarge/0.orig" "$c/0"
    cat > "$c/constant/gasProperties" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object gasProperties; }
model $3; rhoP 2650; d 0.0002; T 293.15; p0 101325; coupled yes;
EOF
    sed -i "s/^model .*/model $2; variableGas $4;/" "$c/constant/thermalProperties"
    sed -i "s/^\(E  *\)[^;]*;/\10.1e6;/" "$c/constant/materialProperties"
    sed -i "s/^endTime .*/endTime 0.5;/; s/^writeInterval .*/writeInterval 0.25;/" "$c/system/controlDict"
    sed -i "s/(17 62 1)/(9 31 1)/; s/(6 62 1)/(3 31 1)/" "$c/system/blockMeshDict"
    (
        cd "$c"
        blockMesh > log.blockMesh 2>&1
        setFields > log.setFields 2>&1
        if [ "$2" = twoTemperature ]; then
            sed "s/\(object  *\)T;/\1Tg;/" 0/T > 0/Tg
        fi
        celFoam > log.celFoam 2>&1
    ) || { echo "FAIL: $1 did not run"; tail -n 5 "$c"/log.*; exit 1; }
}

run oneTemperature equilibrium poreGas no &
one=$!
run twoTemperatures twoTemperature poreGas no
wait $one
run variableGas equilibrium poreGas yes &
one=$!
run gasFlow twoTemperature gasFlow yes
wait $one

python3 - "$work" <<'E2'
import re
import sys

bad = 0
for name in ("oneTemperature", "twoTemperatures", "variableGas", "gasFlow"):
    log = open(f"{sys.argv[1]}/{name}/log.celFoam").read()
    num = r"([-+0-9.e]+)"
    energy = [float(x) for x in re.findall(r"Thermal energy  = " + num, log)]
    carried = [float(x) for x in re.findall(r"Heat carried in = " + num, log)]
    left = [float(x) for x in re.findall(r"Energy balance  = " + num, log)]
    out = float(re.findall(r"Discharged mass = " + num, log)[-1])
    rel = max(abs(x) for x in left)/energy[0]
    ok = rel < 1e-12 and out > 0.01 and carried[-1] < 0
    bad += not ok
    print(f"{name}: {out:.3f} kg out, heat carried {carried[-1]:.4g} J of "
          f"{energy[0]:.4g} J, balance {rel:.1e} (limit 1e-12): "
          f"{'PASS' if ok else 'FAIL'}")
print("ALL PASS" if not bad else f"{bad} FAILED")
sys.exit(bad > 0)
E2
