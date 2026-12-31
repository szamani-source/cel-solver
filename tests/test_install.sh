#!/bin/bash
# Author: Sia Zamani, first version 2026-11-23, celFoam 2.4.0 of 2026-12-31
#
# WP L.3 (decision 0118): install.sh installs a working copy. Installs this checkout to
# a temporary prefix against the loaded OpenFOAM v2512 (no link, no root), then runs
# from the installed copy: the smoke test, the tutorial copy, smokeBox's Allrun and the
# coutoHopper mesh check. The clean-system installs (fresh Ubuntu 24.04, container)
# run in the workflow install.yml. About 4 minutes.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
prefix="$work/celfoam"
foam="${WM_PROJECT_DIR:-/usr/lib/openfoam/openfoam2512}"

"$root/install.sh" --prefix "$prefix" --openfoam "$foam" --no-link
cf="$prefix/bin/celfoam"
"$cf" version | grep -q "celFoam $(cat "$root/VERSION")"
"$cf" which celFoam | grep -q "^$prefix/platforms/bin/celFoam$"
"$cf" which celVoidCheck | grep -q "^$prefix/platforms/bin/"
test -f "$("$cf" manual)"

cd "$work"
"$cf" tutorials cases > /dev/null
(cd cases/solid/smokeBox && "$cf" ./Allrun > /dev/null && grep -q '^End' log.celFoam)
(cd cases/solid/coutoHopper && "$cf" ./Allrun mc mesh > mesh.log 2>&1 \
    && grep -q "Mesh OK" mesh.log && grep -q "cells: *7584" mesh.log)
(cd cases/solid/setupPlaneTank && "$cf" setup planeTank.yaml case > setup.log 2>&1 \
    && { "$cf" check case > check.log 2>&1 || true; } && grep -q "PASS  time step" check.log)
"$cf" setup --describe flatBottom | grep -q outletDiameter

# the container route, with an engine that only writes down how it is called: the current folder is
# mounted, and MPI gets more shared memory than docker's 64 MB
mkdir -p "$work/fake"
printf '#!/bin/sh\necho "$*" >> "%s/calls"\n' "$work" > "$work/fake/docker"
chmod +x "$work/fake/docker"
PATH="$work/fake:$PATH" "$root/install.sh" --container --prefix "$work/image" --no-link > "$work/container.log"
PATH="$work/fake:$PATH" "$work/image/bin/celfoam" version
grep -q "^build -t celfoam:" "$work/calls"
grep -q "^run .*--shm-size=[1-9][0-9]*g .*:/work .*version$" "$work/calls"
# the setup tool's page is a local web page: only that command shares the machine's network
PATH="$work/fake:$PATH" "$work/image/bin/celfoam" setup --gui
grep -q "^run .*--network=host .*:/work .*setup --gui$" "$work/calls"
if grep "network.*version$" "$work/calls"; then exit 1; fi
echo "install test: PASS"
