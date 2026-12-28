#!/bin/bash
# Author: Sia Zamani, first version 2026-12-04, celFoam 2.3.0 of 2026-12-28
#
# WP L.6 (decision 0149): install.sh on an HPC-style system. OpenFOAM comes from a
# module (a minimal stand-in for Lmod / Environment Modules that names the bashrc in
# FOAM_BASH, like an EasyBuild module) in a non-standard path; the install records the
# loaded modules, and a clean shell (as in a batch job) gets them back through
# etc/celfoam.sh. Then `celfoam slurm` writes a job script that runs smokeBox on two
# MPI ranks outside SLURM, and the version checks refuse OpenFOAM v2312 and
# openfoam.org trees. The Rocky Linux 9 run with real Lmod and --build-openfoam is in
# the workflow install.yml (rocky-cluster). About 4 minutes.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
foam="${WM_PROJECT_DIR:-/usr/lib/openfoam/openfoam2512}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

# 1. a module system stand-in: `module load X` sources $MODULEPATH/X.sh once
mkdir -p "$work/apps/modules/init" "$work/apps/modulefiles/OpenFOAM" "$work/home"
ln -s "$foam" "$work/apps/OpenFOAM-v2512"
cat > "$work/apps/modules/init/bash" <<'EOF'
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
cat > "$work/apps/modulefiles/OpenFOAM/v2512.sh" <<EOF
export FOAM_BASH="$work/apps/OpenFOAM-v2512/etc/bashrc" SITE_OPENFOAM_MODULE=loaded
EOF

# a shell with no OpenFOAM loaded, only PATH basics, like a fresh login on a cluster.
# On clusters where the compiler, MPI and a Python with numpy exist only as modules,
# CEL_CLEAN_PATH, CEL_CLEAN_LD_LIBRARY_PATH and CEL_CLEAN_PYTHONPATH give their folders
# (no OpenFOAM or celFoam folders) for this shell (decision 0151)
clean()
{
    env -i HOME="$work/home" PATH="${CEL_CLEAN_PATH:-/usr/local/bin:/usr/bin:/bin}" TMPDIR="${TMPDIR:-/tmp}" \
        ${CEL_CLEAN_LD_LIBRARY_PATH:+LD_LIBRARY_PATH="$CEL_CLEAN_LD_LIBRARY_PATH"} \
        ${CEL_CLEAN_PYTHONPATH:+PYTHONPATH="$CEL_CLEAN_PYTHONPATH"} \
        OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 "$@"
}

# 2. install with the module loaded; no --openfoam
clean bash -c "
    set -e
    export MODULESHOME='$work/apps/modules' MODULEPATH='$work/apps/modulefiles'
    . \$MODULESHOME/init/bash
    module load OpenFOAM/v2512
    '$root/install.sh' --prefix '$work/cf' --no-link --no-test
" > "$work/install.log" 2>&1 || { tail -30 "$work/install.log"; exit 1; }
grep -q "modules recorded for celfoam and job scripts: OpenFOAM/v2512" "$work/install.log"
grep -q "^CELFOAM_MODULES='OpenFOAM/v2512'" "$work/cf/etc/celfoam.sh"
cf="$work/cf/bin/celfoam"

# 3. a clean shell without the module function: celfoam loads the module and OpenFOAM
clean "$cf" bash -c 'test "$SITE_OPENFOAM_MODULE" = loaded && command -v blockMesh && command -v celFoam' \
    > "$work/env.log"
grep -q "$work/cf/platforms/bin/celFoam" "$work/env.log"
# the command itself is found too, and it is the one of this installation: a job script made by
# `celfoam slurm -- celfoam test --all` calls it, on a node whose PATH may lack ~/.local/bin
[ "$(clean "$cf" bash -c 'command -v celfoam')" = "$work/cf/bin/celfoam" ]
clean "$cf" test > /dev/null

# 4. celfoam slurm: the job script runs smokeBox on 2 ranks (SLURM variables faked)
mkdir -p "$work/case" && cp -r "$root/tutorials/solid/smokeBox" "$work/case/"
cd "$work/case/smokeBox"
clean "$cf" blockMesh > /dev/null
clean "$cf" slurm -n 2 -t 00:10:00 -p short -A proj > slurm.log
grep -q "^#SBATCH --ntasks=2" job.slurm
grep -q "^#SBATCH --partition=short" job.slurm
grep -q "^#SBATCH --account=proj" job.slurm
clean bash -c "SLURM_SUBMIT_DIR=$PWD SLURM_NTASKS=2 SLURM_JOB_ID=1 SLURM_JOB_NODELIST=local bash ./job.slurm" \
    > job.out 2>&1 || { cat job.out; tail -20 log.celFoam; exit 1; }
grep -q '^End' log.celFoam
test -d processor1
grep -q "Finalising parallel run" log.celFoam
grep -q "n *( *2 1 1 *)" system/decomposeParDict
# the Allrun form passes the command through and sets CEL_NPROCS
clean "$cf" slurm -n 8 -o - -- ./Allrun 10 8 | grep -q "^\./Allrun 10 8"

# 5. version checks: v2312 is refused (does not build), openfoam.org is refused
mkdir -p "$work/of2312/etc" "$work/of2312/META-INFO" "$work/oforg/etc"
echo "export WM_PROJECT_VERSION=v2312" > "$work/of2312/etc/bashrc"
echo "api=2312" > "$work/of2312/META-INFO/api-info"
printf 'export WM_PROJECT=OpenFOAM\nexport WM_PROJECT_VERSION=12\n' > "$work/oforg/etc/bashrc"
if clean "$root/install.sh" --openfoam "$work/of2312" --prefix "$work/x" > "$work/v.log" 2>&1; then exit 1; fi
grep -q "v2312 and older do not build" "$work/v.log"
if clean "$root/install.sh" --openfoam "$work/oforg" --prefix "$work/x" > "$work/v.log" 2>&1; then exit 1; fi
grep -q "openfoam.org" "$work/v.log"
echo "cluster install test: PASS"
