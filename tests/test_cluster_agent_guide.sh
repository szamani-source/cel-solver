#!/bin/bash
# Author: Sia Zamani, first version 2026-12-11, celFoam 2.3.0 of 2026-12-26
#
# WP L.8: docs/CLUSTER_AGENT_INSTALL.md (the cluster install guide written for an AI
# assistant) stays in step with the tools. Every install.sh option, celfoam
# subcommand, celfoam slurm option, make_offline_bundle.sh option and tutorial folder
# the guide names must exist, and its statement on the bundled OpenFOAM (v2512 source
# in the bundles, v2512 built in the image) must match install.sh, release.yml and the
# Dockerfile. A few seconds, no OpenFOAM needed.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
guide="$root/docs/CLUSTER_AGENT_INSTALL.md"
fail=0
bad() { echo "FAIL: $*"; fail=1; }

[ -f "$guide" ] || { echo "FAIL: $guide missing"; exit 1; }

# install.sh options named in the guide
for opt in $(grep -o -E 'install\.sh( --[a-z-]+( [^ `"]+)?)+' "$guide" | grep -o -E -- '--[a-z-]+' | sort -u); do
    grep -q -E -- "^ +([a-z|-]+\|)?$opt(\|[a-z-]+)*\)" "$root/install.sh" || bad "install.sh has no option $opt"
done

# celfoam subcommands
for sub in $(grep -o -E 'celfoam (tutorials|manual|setup|check|slurm|test|version|help)\b' "$guide" | awk '{print $2}' | sort -u); do
    grep -q -E "^ +([a-z|-]+\|)?$sub(\|[a-z-]+)*\)" "$root/tools/celfoam" || bad "celfoam has no subcommand $sub"
done

# celfoam slurm options (what follows " -- " is the job's command, with options of its own)
for opt in $(grep -E 'celfoam slurm|`-N`|`--srun`|`--mem`|`--sbatch' "$guide" | sed 's/ -- .*//' | grep -o -E '(^| |`)(-N|-n|-t|-p|-A|--[a-z][a-z-]*[a-z])\b' | tr -d ' `' | sort -u); do
    case "$opt" in --python|--image|--gui|--no-browser|--mpi|--build-openfoam|--jobs) continue ;; esac
    grep -q -E -- "(^|[ |])$opt(\||\))" "$root/tools/celfoam-slurm" || bad "celfoam slurm has no option $opt"
done

# celfoam test options
for opt in $(grep -o -E 'celfoam test( -[a-z-]+( [0-9]+)?)+' "$guide" | grep -o -E -- ' --?[a-z-]+' | tr -d ' ' | sort -u); do
    grep -q -E -- "(= $opt \]|^ +$opt\))" "$root/tools/celfoam" "$root/tools/celfoam-test-all" \
        || bad "celfoam test has no option $opt"
done

# make_offline_bundle.sh options
for opt in $(grep -o -E 'make_offline_bundle\.sh( --[a-z-]+( "[^"]+"| [^ `-][^ `]*)?)+' "$guide" | grep -o -E -- '--[a-z][a-z-]*' | sort -u); do
    grep -q -E -- "$opt\)" "$root/tools/make_offline_bundle.sh" || bad "make_offline_bundle.sh has no option $opt"
done

# tutorial folders
for t in $(grep -o -E 'cases/solid/[A-Za-z]+' "$guide" | sort -u); do
    [ -x "$root/tutorials/solid/${t#cases/solid/}/Allrun" ] || bad "no tutorial $t with Allrun"
done

# the OpenFOAM statements
grep -q 'OpenFOAM-v2512.tgz' "$guide" || bad "guide does not name OpenFOAM-v2512.tgz"
grep -q '^foamTgzUrl=.*/v2512/OpenFOAM-v2512.tgz' "$root/install.sh" || bad "install.sh no longer builds v2512"
# (a released package leaves the folder of the automatic checks out)
release="$(ls "$root"/.git*/workflows/release.yml 2> /dev/null || true)"
[ -z "$release" ] && [ -d "$root/.git" ] && bad "no release workflow"
[ -z "$release" ] || grep -q 'thirdparty/OpenFOAM-v2512.tgz' "$release" || bad "release bundle no longer carries OpenFOAM-v2512.tgz"
grep -q 'thirdparty/OpenFOAM-v2512.tgz' "$root/tools/make_offline_bundle.sh" || bad "offline bundle no longer carries OpenFOAM-v2512.tgz"
grep -q '^FROM opencfd/openfoam-dev:2512@sha256:' "$root/Dockerfile" || bad "image no longer based on pinned openfoam-dev:2512"
supported="$(sed -n 's/^supported="\(.*\)"/\1/p' "$root/install.sh")"
[ "$supported" = "2512 2412 2406" ] || bad "install.sh supports '$supported'; update the guide's version list"

[ "$fail" -eq 0 ] && echo "test_cluster_agent_guide: PASS" || exit 1
