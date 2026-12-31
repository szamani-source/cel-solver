#!/bin/bash
# Author: Sia Zamani, first version 2026-12-08, celFoam 2.4.0 of 2026-12-31
#
# make_offline_bundle.sh: pack everything celFoam needs into ONE file for a machine
# without internet (an HPC cluster), on a machine that has internet (decision 0150).
#
#   tools/make_offline_bundle.sh                       # source + OpenFOAM source + wheels
#   tools/make_offline_bundle.sh --image               # also the container image (route 3)
#   tools/make_offline_bundle.sh --python "3.11"       # only these Python versions
#   tools/make_offline_bundle.sh --image --addon ../my-addon   # also an add-on library
#
# Wheels are fetched for Python 3.9 to 3.14 by default, so whatever Python module the
# cluster user loads later finds numpy (decision 0151). The result,
# celfoam-<version>-offline.tar.gz (about 80 MB plus about 50 MB per Python version;
# 1.1 GB more with --image), holds
#   celfoam-<version>/                     the source tree (git HEAD), with install.sh
#   celfoam-<version>/thirdparty/OpenFOAM-v2512.tgz   OpenFOAM's source, sha256 checked
#                                          (for install.sh --build-openfoam, route 2)
#   celfoam-<version>/thirdparty/wheels/   numpy (needed), matplotlib and gmsh (optional)
#                                          for Linux x86_64, each Python version, and pip
#                                          itself (for Pythons that come without pip)
#   celfoam-<version>/thirdparty/gl/       libGLU.so.1 and libOpenGL.so.0 for gmsh on
#                                          compute nodes that lack them
#   celfoam-<version>/thirdparty/celfoam-<version>.sif  or  ...-image.tar  (--image)
#   celfoam-<version>/addons/<name>/       each --addon; the file is then called
#                                          celfoam-<version>-offline-with-addons.tar.gz
#   celfoam-<version>/OFFLINE.txt          what to do on the cluster
# On the cluster: tar -xzf the file, cd into it, load modules, ./install.sh (with
# --build-openfoam or --apptainer as INSTALL.md says). install.sh uses thirdparty/ by
# itself and never goes online.
#
# Options:
#   --out DIR               where to write the file (default: the current folder)
#   --python "X.Y ..."      Python versions to fetch wheels for (default "3.9 3.10 3.11
#                           3.12 3.13 3.14"; keep the default unless space matters)
#   --openfoam-source FILE  use this OpenFOAM-v2512.tgz instead of downloading it
#   --no-openfoam           leave OpenFOAM's source out (route 1: the cluster has one)
#   --no-python             leave the wheels out (the cluster's Python has numpy)
#   --no-gmsh, --no-matplotlib   leave these optional packages out
#   --image                 add the container image, built here from the source tree (docker
#                           or podman). With CELFOAM_IMAGE=registry/name:tag it is pulled
#                           from there (apptainer, singularity, docker or podman), and built
#                           only if that fails
#   --build-image           always build the image here, never pull it
#   --addon DIR             also pack the add-on library in DIR (a folder with an Allwmake,
#                           git HEAD if it is a clone; repeatable). install.sh builds it
#                           with celFoam; with --image the image is built here, with the
#                           add-on inside (docker or podman). An add-on may be private:
#                           do not publish a file or image that holds one (decision 0171)
#   --source DIR            the source tree to pack (default: this repository)
set -euo pipefail

src="$(cd "$(dirname "$0")/.." && pwd)"
out="$PWD"
pythons="3.9 3.10 3.11 3.12 3.13 3.14"
pyUser=no
foamTgz=""
withFoam=yes
withPython=yes
withGmsh=yes
withMpl=yes
withImage=no
buildImage=no
addons=()

log() { echo "[celfoam-bundle] $*"; }
die() { echo "[celfoam-bundle] ERROR: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
    case "$1" in
        --out) out="$2"; shift 2 ;;
        --python) pythons="$2"; pyUser=yes; shift 2 ;;
        --openfoam-source) foamTgz="$2"; shift 2 ;;
        --no-openfoam) withFoam=no; shift ;;
        --no-python) withPython=no; shift ;;
        --no-gmsh) withGmsh=no; shift ;;
        --no-matplotlib) withMpl=no; shift ;;
        --image) withImage=yes; shift ;;
        --build-image) withImage=yes; buildImage=yes; shift ;;
        --addon)
            [ -f "$2/Allwmake" ] || die "--addon $2: no Allwmake in that folder"
            addons+=("$(cd "$2" && pwd)"); shift 2 ;;
        --source) src="$(cd "$2" && pwd)"; shift 2 ;;
        -h|--help) awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; exit 0 ;;
        *) die "unknown option $1 (see --help)" ;;
    esac
done

version="$(cat "$src/VERSION")"
name="celfoam-$version"
foamTgzSha="$(sed -n 's/^foamTgzSha=//p' "$src/install.sh")"
foamTgzUrl="$(sed -n 's/^foamTgzUrl=//p' "$src/install.sh")"
# an image in a registry can be named; without one the image is built here
image="${CELFOAM_IMAGE:-}"
[ -n "$image" ] || { image="celfoam:$version"; buildImage=yes; }
file="$name-offline"
if [ ${#addons[@]} -gt 0 ]; then
    # never the public image's name, and never pulled: the image must hold the add-ons
    file="$name-offline-with-addons"
    image="celfoam-with-addons:$version"
    buildImage=yes
fi
mkdir -p "$out"
out="$(cd "$out" && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/celfoam-bundle.XXXXXX")"
trap 'rm -rf "$work"' EXIT
tree="$work/$name"
mkdir -p "$tree"

# 1. the source tree and the add-ons: git HEAD if it is a clone's top folder (clean, no
#    build files), else a copy
packTree()
{
    # $1 = folder, $2 = where to, $3 = what it is
    if [ "$(git -C "$1" rev-parse --show-toplevel 2>/dev/null)" = "$(cd "$1" && pwd -P)" ]; then
        if [ -n "$(git -C "$1" status --porcelain --untracked-files=no 2>/dev/null)" ]; then
            log "WARNING: $1 has uncommitted changes; the bundle holds the last commit only"
        fi
        log "$3: git HEAD $(git -C "$1" rev-parse --short HEAD) of $1"
        git -C "$1" archive HEAD | tar -xf - -C "$2"
    else
        log "$3: copy of $1"
        # an installed celFoam: what install.sh put beside the source stays out, above all its
        # add-ons, which may be private; only --addon packs one (decision 0221)
        local installed=()
        [ "$1" != "$src" ] || installed=(--exclude=./addons --exclude=./python --exclude=./bin --exclude=./etc
            --exclude='./OpenFOAM-*' --exclude=./log.build --exclude='./tests/*.log')
        (cd "$1" && tar -cf - ${installed[@]+"${installed[@]}"} \
            --exclude='.git*' --exclude=platforms --exclude=lnInclude \
            --exclude='*/Make/linux64*' --exclude='*.o' --exclude='*.dep' --exclude=thirdparty \
            --exclude=__pycache__ .) | tar -xf - -C "$2"
    fi
}
packTree "$src" "$tree" "source (version $version)"
addonList=""
for a in ${addons[@]+"${addons[@]}"}; do
    mkdir -p "$tree/addons/$(basename "$a")"
    packTree "$a" "$tree/addons/$(basename "$a")" "add-on $(basename "$a")"
    addonList="$addonList $(basename "$a")"
done
mkdir -p "$tree/thirdparty"

# 2. OpenFOAM v2512 source, checked against the sha256 install.sh pins
if [ "$withFoam" = yes ]; then
    dest="$tree/thirdparty/OpenFOAM-v2512.tgz"
    if [ -z "$foamTgz" ] && [ -f "$src/thirdparty/OpenFOAM-v2512.tgz" ]; then
        foamTgz="$src/thirdparty/OpenFOAM-v2512.tgz"
    fi
    if [ -n "$foamTgz" ]; then
        cp "$foamTgz" "$dest"
    else
        log "downloading OpenFOAM-v2512.tgz (55 MB)"
        curl -fL --retry 3 -o "$dest" "$foamTgzUrl" || die "download of $foamTgzUrl failed"
    fi
    echo "$foamTgzSha  $dest" | sha256sum -c --quiet \
        || die "OpenFOAM-v2512.tgz has the wrong sha256 (not the release install.sh expects)"
    log "OpenFOAM-v2512.tgz: sha256 ok"
fi

# 3. Python wheels for Linux x86_64 (glibc 2.17 to 2.28: Rocky/RHEL 8 and newer)
fetchPip()
{
    # $1 = X.Y, $2 = package; pip resolves the dependencies (matplotlib needs some)
    python3 -m pip download -q --only-binary=:all: --implementation cp \
        --python-version "$1" --platform manylinux2014_x86_64 \
        --platform manylinux_2_17_x86_64 --platform manylinux_2_24_x86_64 \
        --platform manylinux_2_28_x86_64 -d "$tree/thirdparty/wheels" "$2" > /dev/null 2>&1
}
fetchJson()
{
    # without pip: newest wheel of $2 for Python $1 from PyPI's JSON (no dependencies;
    # enough for numpy and gmsh)
    python3 -I - "$1" "$2" "$tree/thirdparty/wheels" <<'EOF'
import json, re, sys, urllib.request
py, pkg, dest = sys.argv[1:]
tag = "cp" + py.replace(".", "")
data = json.load(urllib.request.urlopen("https://pypi.org/pypi/%s/json" % pkg))
def ok(fn):
    m = re.match(r".+-([^-]+)-([^-]+)-([^-]+)\.whl$", fn)
    if not m:
        return False
    pys, abi, plats = m.groups()
    if not (tag in pys.split(".") or "py3" in pys.split(".")):
        return False
    for p in plats.split("."):
        if p == "any":
            return True
        if p in ("manylinux1_x86_64", "manylinux2010_x86_64", "manylinux2014_x86_64"):
            return True
        g = re.match(r"manylinux_2_(\d+)_x86_64$", p)
        if g and int(g.group(1)) <= 28:
            return True
    return False
def key(v):
    return [int(x) if x.isdigit() else -1 for x in re.split(r"[.]", v)]
for v in sorted(data["releases"], key=key, reverse=True):
    if re.search(r"[a-z]", v):
        continue
    files = [f for f in data["releases"][v] if f["filename"].endswith(".whl") and ok(f["filename"])]
    if files:
        f = files[0]
        urllib.request.urlretrieve(f["url"], dest + "/" + f["filename"])
        sys.exit(0)
sys.exit(1)
EOF
}
if [ "$withPython" = yes ]; then
    mkdir -p "$tree/thirdparty/wheels"
    pkgs="numpy"
    [ "$withMpl" = yes ] && pkgs="$pkgs matplotlib"
    [ "$withGmsh" = yes ] && pkgs="$pkgs gmsh"
    havePip=no
    python3 -m pip --version > /dev/null 2>&1 && havePip=yes
    [ "$havePip" = yes ] || log "no pip here (sudo apt install python3-pip adds it); numpy and gmsh only"
    for py in $pythons; do
        for p in $pkgs; do
            if [ "$havePip" = yes ] && fetchPip "$py" "$p"; then got=yes
            elif [ "$p" != matplotlib ] && fetchJson "$py" "$p"; then got=yes
            else got=no
            fi
            if [ "$got" = no ] && [ "$p" = numpy ]; then
                # a version asked for must work; a default one may not exist yet
                [ "$pyUser" = no ] || die "could not fetch numpy for Python $py (internet? the version?)"
                log "  numpy for Python $py: not available, skipped"
                break
            fi
            [ "$got" = yes ] || log "  $p for Python $py: not fetched (optional)"
        done
        log "wheels for Python $py: done"
    done
    # pip itself (one py3 wheel): install.sh runs it from the wheel when the cluster's
    # Python has no pip, so matplotlib and its dependencies install too
    if [ "$havePip" = yes ]; then
        python3 -m pip download -q --only-binary=:all: --no-deps -d "$tree/thirdparty/wheels" pip \
            > /dev/null 2>&1 || log "  pip wheel: not fetched (optional)"
    else
        fetchJson 3.9 pip || log "  pip wheel: not fetched (optional)"
    fi
    log "wheels: $(ls "$tree/thirdparty/wheels" | wc -l) files, $(du -sh "$tree/thirdparty/wheels" | cut -f1)"
fi

# 3b. libGLU and libOpenGL for gmsh on nodes without them (decision 0154)
if [ "$withPython" = yes ] && [ "$withGmsh" = yes ]; then
    if bash "$src/tools/fetch_gl_libs.sh" "$tree/thirdparty/gl" > /dev/null; then
        log "gl: libGLU.so.1 and libOpenGL.so.0 for gmsh"
    else
        rm -rf "$tree/thirdparty/gl"
        log "  gl libraries: not fetched (optional; gmsh then needs them on the node)"
    fi
fi

# 4. the container image (route 3)
if [ "$withImage" = yes ]; then
    engine=""
    builder=""
    for e in apptainer singularity docker podman; do
        if command -v "$e" > /dev/null; then engine=$e; break; fi
    done
    for e in docker podman; do
        if command -v "$e" > /dev/null; then builder=$e; break; fi
    done
    # the image built here from the packed source tree (its Dockerfile), saved as a tar
    buildHere()
    {
        [ -n "$builder" ] || die "building the image needs docker or podman on this machine"
        log "building $image with $builder from the source tree (10 to 20 minutes, needs internet)"
        "$builder" build -t "$image" "$tree" || die "$builder build failed"
        "$builder" save -o "$tree/thirdparty/$name-image.tar" "$image"
    }
    if [ "$buildImage" = yes ]; then
        buildHere
    else
        case "$engine" in
            apptainer|singularity)
                log "pulling $image as a .sif with $engine (about 1 GB)"
                if ! "$engine" pull "$tree/thirdparty/$name.sif" "docker://$image"; then
                    rm -f "$tree/thirdparty/$name.sif"
                    log "pull failed (version $version not published yet?)"
                    buildHere
                fi ;;
            docker|podman)
                log "pulling $image with $engine and saving it (about 1 GB)"
                if "$engine" pull "$image"; then
                    "$engine" save -o "$tree/thirdparty/$name-image.tar" "$image"
                else
                    log "pull failed (version $version not published yet?)"
                    buildHere
                fi ;;
            *) die "--image needs apptainer, singularity, docker or podman on this machine" ;;
        esac
    fi
fi

# 5. instructions and the file
cat > "$tree/OFFLINE.txt" <<EOF
celFoam $version offline bundle, made $(date -u +%Y-%m-%d) by tools/make_offline_bundle.sh.
${addonList:+add-ons:$addonList (in addons/, built and checked by install.sh; may be private: do not publish this file)
}Contents of thirdparty/:
$(cd "$tree/thirdparty" && { ls -1 | sed 's/^/  /'; [ -d wheels ] && ls -1 wheels | sed 's/^/    wheels\//'; } )

On the cluster (full guide: INSTALL.md, "Clusters without internet"):
  tar -xzf $file.tar.gz && cd $name
  module reset (or purge); module load ...   # compiler + MPI + Python, or OpenFOAM, or apptainer
  ./install.sh --build-openfoam   # route 2: builds OpenFOAM v2512 here (1-2 h)
  ./install.sh                    # route 1: uses the loaded OpenFOAM module
  ./install.sh --apptainer        # route 3: the image in thirdparty/ (bundle made with --image)
  celfoam test                    # checks the install
  celfoam test --all              # checks every capability (in a job: 30 to 60 minutes on 4 processors)
EOF
log "packing $out/$file.tar.gz"
tar -czf "$out/$file.tar.gz" -C "$work" "$name"
(cd "$out" && sha256sum "$file.tar.gz" > "$file.tar.gz.sha256")
log "done: $out/$file.tar.gz ($(du -h "$out/$file.tar.gz" | cut -f1))"
log "copy it and its .sha256 to the cluster; check with: sha256sum -c $file.tar.gz.sha256"
