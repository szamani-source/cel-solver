#!/bin/bash
# WP L.7 (decision 0150): install on a cluster without internet, from the one-file
# bundle of tools/make_offline_bundle.sh, with modules in odd paths.
#   1. the bundle is made (source only here: OpenFOAM's source and real wheels need
#      internet; a numpy wheel is made from the local numpy instead)
#   2. "modules" in /odd/... style paths: one that ONLY puts OpenFOAM's programs on the
#      PATH (no WM_* variables, behind a symbolic link), one whose python3 cannot see
#      the system numpy and has no pip
#   3. ./install.sh inside the unpacked bundle, with every proxy pointing nowhere: it
#      finds OpenFOAM from blockMesh on the PATH, installs numpy from thirdparty/wheels
#      into <prefix>/python without pip, records both modules
#   4. a clean shell (as in a batch job): celfoam test passes and numpy imports
#   5. an add-on packed with --addon (decision 0171; here a small stand-in library) is in
#      the file, is built and checked by the same commands, and its tutorials come along
# About 4 minutes.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
foam="${WM_PROJECT_DIR:-/usr/lib/openfoam/openfoam2512}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
sysPy="$(command -v python3)"

# a fresh shell; CEL_CLEAN_PATH and CEL_CLEAN_LD_LIBRARY_PATH add module-only compiler,
# MPI and Python folders on clusters (decision 0151). Not CEL_CLEAN_PYTHONPATH: this
# test needs a Python that cannot see numpy (python3 -S still reads PYTHONPATH) and
# brings its own numpy wheel
clean()
{
    env -i HOME="$work/home" PATH="${CEL_CLEAN_PATH:-/usr/local/bin:/usr/bin:/bin}" TMPDIR="${TMPDIR:-/tmp}" \
        ${CEL_CLEAN_LD_LIBRARY_PATH:+LD_LIBRARY_PATH="$CEL_CLEAN_LD_LIBRARY_PATH"} \
        http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 \
        HTTP_PROXY=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 \
        OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 "$@"
}
mkdir -p "$work/home" "$work/out"

# a stand-in add-on: one library that registers a strengthVariable, one check, one case
a="$work/demo-addon"
mkdir -p "$a/src/Make" "$a/tutorials/demoCase"
cat > "$a/src/doubledStrain.C" <<'EOF'
#include "strengthVariable.H"
#include "addToRunTimeSelectionTable.H"
namespace Foam
{
    class doubledStrain : public strengthVariable
    {
    public:
        TypeName("doubledStrain");
        doubledStrain(const fvMesh& mesh, const dictionary&)
        :
            strengthVariable(mesh)
        {}
        virtual tmp<scalarField> evaluate(const scalarField& eps, const scalarField&) const
        {
            return 2*eps;
        }
    };
    defineTypeNameAndDebug(doubledStrain, 0);
    addToRunTimeSelectionTable(strengthVariable, doubledStrain, dictionary);
}
EOF
echo 'doubledStrain.C
LIB = $(FOAM_USER_LIBBIN)/libdemoAddon' > "$a/src/Make/files"
echo 'EXE_INC = -I$(LIB_SRC)/finiteVolume/lnInclude -I$(LIB_SRC)/meshTools/lnInclude \
    -I$(CEL_SOLVER)/src/celEulerian/strengthVariable
LIB_LIBS = -lfiniteVolume -L$(FOAM_USER_LIBBIN) -lcelEulerian' > "$a/src/Make/options"
printf '#!/bin/bash\ncd "${0%%/*}" && wmake libso src\n' > "$a/Allwmake"
printf '#!/bin/bash\ncd "${0%%/*}" && test -f src/doubledStrain.C && echo "demo check done"\n' > "$a/run_tests.sh"
echo "demo" > "$a/tutorials/demoCase/README.md"

# 1. the bundle, then unpack it as on the cluster
"$root/tools/make_offline_bundle.sh" --no-openfoam --no-python --out "$work/out" \
    > "$work/bundle.log" 2>&1 || { cat "$work/bundle.log"; exit 1; }
v="$(cat "$root/VERSION")"
test -f "$work/out/celfoam-$v-offline.tar.gz"
(cd "$work/out" && sha256sum -c --quiet "celfoam-$v-offline.tar.gz.sha256")
# with the add-on: another file name, so that the two cannot be mixed up
"$root/tools/make_offline_bundle.sh" --no-openfoam --no-python --addon "$a" --out "$work/out" \
    > "$work/bundle.log" 2>&1 || { cat "$work/bundle.log"; exit 1; }
(cd "$work/out" && sha256sum -c --quiet "celfoam-$v-offline-with-addons.tar.gz.sha256")
if tar -tzf "$work/out/celfoam-$v-offline.tar.gz" | grep -q "/addons/"; then
    echo "the bundle without --addon holds an add-on"; exit 1
fi
mkdir -p "$work/cluster"
tar -xzf "$work/out/celfoam-$v-offline-with-addons.tar.gz" -C "$work/cluster"
b="$work/cluster/celfoam-$v"
test -x "$b/install.sh" && test -f "$b/OFFLINE.txt"
test -f "$b/addons/demo-addon/src/doubledStrain.C"
grep -q "add-ons: demo-addon" "$b/OFFLINE.txt"
# the working tree's installer and tools (the bundle holds the last commit)
cp "$root/install.sh" "$b/install.sh"
cp "$root/tools/celfoam" "$b/tools/celfoam"

# a numpy wheel made from the numpy this machine has
npDir="$("$sysPy" -c 'import numpy, os; print(os.path.dirname(numpy.__file__))')"
npVer="$("$sysPy" -c 'import numpy; print(numpy.__version__)')"
tag="$("$sysPy" -c 'import sys; print("cp%d%d" % sys.version_info[:2])')"
mkdir -p "$b/thirdparty/wheels" "$work/whl/numpy-$npVer.dist-info"
cp -r "$npDir" "$work/whl/numpy"
# pip-installed numpy keeps its OpenBLAS next to it
[ ! -d "$npDir.libs" ] || cp -r "$npDir.libs" "$work/whl/numpy.libs"
printf 'Metadata-Version: 2.1\nName: numpy\nVersion: %s\n' "$npVer" > "$work/whl/numpy-$npVer.dist-info/METADATA"
printf 'Wheel-Version: 1.0\nRoot-Is-Purelib: false\nTag: %s-%s-manylinux_2_17_x86_64\n' "$tag" "$tag" \
    > "$work/whl/numpy-$npVer.dist-info/WHEEL"
: > "$work/whl/numpy-$npVer.dist-info/RECORD"
(cd "$work/whl" && "$sysPy" -c 'import sys, zipfile, os
z = zipfile.ZipFile(sys.argv[1], "w")
for d, _, fs in os.walk("."):
    for f in fs:
        z.write(os.path.join(d, f))' "$b/thirdparty/wheels/numpy-$npVer-$tag-$tag-manylinux_2_17_x86_64.whl")

# 2. modules in odd paths
odd="$work/sw/x86_64/opt/7f3a"
mkdir -p "$odd/modules/init" "$odd/mf/OpenFOAM" "$odd/mf/Python" "$odd/py/bin"
ln -s "$foam" "$odd/of-2512"
ofBin="$(ls -d "$odd"/of-2512/platforms/*/bin | head -1)"
cat > "$odd/modules/init/bash" <<'EOF'
module()
{
    [ "$1" = load ] || return 0
    shift
    local m
    for m in "$@"; do
        case ":${LOADEDMODULES:-}:" in *":$m:"*) continue ;; esac
        . "$MODULEPATH/$m.sh" || return 1
        LOADEDMODULES="${LOADEDMODULES:+$LOADEDMODULES:}$m"
        export LOADEDMODULES
    done
}
EOF
echo "export PATH=\"$ofBin:\$PATH\"" > "$odd/mf/OpenFOAM/2512-odd.sh"
echo "export PATH=\"$odd/py/bin:\$PATH\"" > "$odd/mf/Python/3-odd.sh"
# python3 without site-packages: no system numpy, no pip
printf '#!/bin/sh\nexec %s -S "$@"\n' "$sysPy" > "$odd/py/bin/python3"
chmod +x "$odd/py/bin/python3"
loadMods="export MODULESHOME='$odd/modules' MODULEPATH='$odd/mf'; . \$MODULESHOME/init/bash; module load OpenFOAM/2512-odd Python/3-odd"
if clean bash -c "$loadMods; python3 -c 'import numpy'" 2> /dev/null; then
    echo "setup: the stand-in Python still sees numpy"; exit 1
fi
if clean bash -c "$loadMods; test -n \"\${WM_PROJECT_DIR:-}\""; then exit 1; fi

# 3. install from the bundle, offline
clean bash -c "set -e; $loadMods; cd '$b'; ./install.sh --prefix '$work/cf' --no-link --no-test" \
    > "$work/install.log" 2>&1 || { tail -40 "$work/install.log"; exit 1; }
grep -q "OpenFOAM v2512: $odd/of-2512" "$work/install.log" \
    || { grep "OpenFOAM v" "$work/install.log"; echo "OpenFOAM not found from the PATH"; exit 1; }
grep -q "installing Python packages from $b/thirdparty/wheels" "$work/install.log"
grep -q "numpy: ok" "$work/install.log"
test -f "$work/cf/python/numpy/__init__.py"
grep -q "^CELFOAM_MODULES='OpenFOAM/2512-odd Python/3-odd'" "$work/cf/etc/celfoam.sh"
grep -q "CELFOAM_DIR/python" "$work/cf/etc/celfoam.sh"

# 4. a clean shell: the recorded modules come back, numpy imports, celFoam runs
clean "$work/cf/bin/celfoam" bash -c 'command -v python3; python3 -c "import numpy; print(numpy.__file__)"' \
    > "$work/env.log"
grep -q "^$odd/py/bin/python3" "$work/env.log"
grep -q "^$work/cf/python/numpy/__init__.py" "$work/env.log"
clean "$work/cf/bin/celfoam" test > "$work/test.log" 2>&1 || { tail -20 "$work/test.log"; exit 1; }

# 5. the add-on: built, checked by `celfoam test`, named by `celfoam version`, tutorials
#    copied, and celFoam finds the new type through controlDict's libs
test -f "$work/cf/platforms/lib/libdemoAddon.so"
grep -q "demo check done" "$work/test.log"
grep -q "add-on demo-addon: PASS" "$work/test.log"
clean "$work/cf/bin/celfoam" version | grep -q "add-ons: demo-addon"
clean "$work/cf/bin/celfoam" tutorials "$work/cases" > /dev/null
test -f "$work/cases/addons/demo-addon/demoCase/README.md"
test -f "$work/cases/solid/smokeBox/Allrun"
# an add-on whose check fails makes `celfoam test` fail
printf '#!/bin/bash\nexit 3\n' > "$work/cf/addons/demo-addon/run_tests.sh"
if clean "$work/cf/bin/celfoam" test > "$work/test2.log" 2>&1; then
    echo "celfoam test passes although the add-on's check fails"; exit 1
fi
grep -q "add-on demo-addon: FAIL" "$work/test2.log"
echo "offline install test: PASS"
