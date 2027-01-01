#!/bin/bash
# Author: Sia Zamani, first version 2026-11-23, celFoam 2.4.0 of 2026-12-31
#
# celFoam installer: an optional shortcut for the steps in INSTALL.md.
#
#   ./install.sh                      # find OpenFOAM, build, install to the prefix
#   ./install.sh --prefix ~/celfoam   # install somewhere else (no root needed)
#   ./install.sh --openfoam DIR       # use the OpenFOAM in DIR (holds etc/bashrc)
#   ./install.sh --build-openfoam     # bundled OpenFOAM: build OpenFOAM v2512 from source
#                                     #   into the prefix first (1 to 2 hours, no root;
#                                     #   needs g++ 9+, an MPI, make, flex, zlib headers)
#   ./install.sh --get-openfoam       # Ubuntu 24.04 family only: install OpenFOAM v2512 first
#                                     #   (tools/setup_openfoam.sh, needs root)
#   ./install.sh --container          # Docker or Podman: build the celfoam image and
#                                     #   install a `celfoam` command that runs it
#   ./install.sh --apptainer [--sif FILE]
#                                     # Apptainer/Singularity (HPC clusters): use the
#                                     #   image FILE, or the one in an offline package,
#                                     #   and install a `celfoam` command that runs it
#
# Clusters (INSTALL.md, "HPC clusters"): load the modules first (`module load ...`), then
# run ./install.sh. The modules loaded at install time are recorded in etc/celfoam.sh and
# loaded again by `celfoam` and by job scripts; --modules "A B" names them instead,
# --modules none records none.
#
# Other options: --jobs N (parallel build), --mpi WM_MPLIB (with --build-openfoam;
# default SYSTEMOPENMPI, SYSTEMMPI for MPICH or Intel MPI), --openfoam-source FILE (the
# OpenFOAM-v2512.tgz to build, for machines without internet), --any-version (try an
# untested openfoam.com release), --wheels DIR (Python packages from local wheel files,
# for machines without internet; thirdparty/wheels is used by itself), --addon DIR (also
# build the add-on library in DIR against this celFoam; repeatable; add-ons in addons/ of
# this source tree are built by themselves, decision 0171), --no-link (do not put
# `celfoam` on the PATH), --no-test (skip the smoke test), --help.
#
# No internet (INSTALL.md, "Clusters without internet"): on a connected machine,
# tools/make_offline_bundle.sh packs the source, OpenFOAM's source, Python wheels and
# optionally the image into one file; unpack it on the cluster and run ./install.sh
# there. --sif also takes the image as a docker-archive .tar (docker save).
#
# What it does (native route, decisions 0118, 0149):
#   1. finds OpenFOAM (openfoam.com v2512, v2412 or v2406): --openfoam, the loaded
#      environment (module or bashrc), the usual install paths, or builds v2512 into
#      the prefix (--build-openfoam); stops with a pointer to INSTALL.md otherwise
#   2. copies this source tree to the prefix (default /opt/celfoam-<version> as root,
#      ~/celfoam-<version> otherwise)
#   3. builds the libraries, celFoam, celBodyCells, celPointTest and celVoidCheck into <prefix>/platforms,
#      then the add-ons in <prefix>/addons
#   4. writes <prefix>/etc/celfoam.sh (the environment, with the modules to load) and
#      <prefix>/bin/celfoam (the command), links `celfoam` into /usr/local/bin (root) or
#      ~/.local/bin
#   5. runs the smoke test (tests/test_smokeBox.sh, under a second) and the add-ons' checks
set -euo pipefail

src="$(cd "$(dirname "$0")" && pwd)"
version="$(cat "$src/VERSION" 2>/dev/null || echo dev)"
prefix=""
foam=""
getFoam=no
buildFoam=no
foamSource=""
wheels=""
mplib="SYSTEMOPENMPI"
anyVersion=no
container=no
apptainer=no
sif=""
modules="auto"
addons=()
link=yes
smoke=yes
jobs="$(nproc 2>/dev/null || echo 2)"

# openfoam.com releases celFoam builds with and is tested on (decision 0149). v2312 and
# older lack an API celFoam uses; --build-openfoam gives v2512 where only those exist.
supported="2512 2412 2406"
image="${CELFOAM_IMAGE:-}"                          # an image in a registry, for --apptainer without a file
foamTgzSha=ae9a0a133a2e996b88bd1d0f3cc229e3c49968c368feae61bd3ec63deaf337aa
foamTgzUrl=https://sourceforge.net/projects/openfoam/files/v2512/OpenFOAM-v2512.tgz/download

usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; }
log() { echo "[celfoam-install] $*"; }
die() { echo "[celfoam-install] ERROR: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
    case "$1" in
        --prefix) prefix="$2"; shift 2 ;;
        --openfoam) foam="$2"; shift 2 ;;
        --get-openfoam) getFoam=yes; shift ;;
        --build-openfoam) buildFoam=yes; shift ;;
        --openfoam-source) foamSource="$2"; buildFoam=yes; shift 2 ;;
        --wheels) wheels="$2"; shift 2 ;;
        --mpi) mplib="$2"; shift 2 ;;
        --any-version) anyVersion=yes; shift ;;
        --modules) modules="$2"; shift 2 ;;
        --container) container=yes; shift ;;
        --apptainer|--singularity) apptainer=yes; shift ;;
        --sif) sif="$2"; apptainer=yes; shift 2 ;;
        --jobs) jobs="$2"; shift 2 ;;
        --addon)
            [ -f "$2/Allwmake" ] || die "--addon $2: no Allwmake in that folder"
            addons+=("$(cd "$2" && pwd)"); shift 2 ;;
        --no-link) link=no; shift ;;
        --no-test) smoke=no; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown option $1 (see --help)" ;;
    esac
done

# the container routes run an image, which holds the add-ons it was built with
if [ ${#addons[@]} -gt 0 ] && [ "$container$apptainer" != nono ]; then
    die "--addon goes with the native route. An image gets its add-ons when it is built:
    tools/make_offline_bundle.sh --addon DIR --image (decision 0171)"
fi

SUDO=""
isRoot=no
[ "$(id -u)" -eq 0 ] && isRoot=yes
if [ "$isRoot" = yes ]; then bindir=/usr/local/bin; else bindir="$HOME/.local/bin"; fi

onPath() { case ":$PATH:" in *":$1:"*) ;; *) log "add $1 to your PATH (in ~/.bashrc: export PATH=\"$1:\$PATH\")" ;; esac; }

# ---------------------------------------------------------------- container route
if [ "$container" = yes ]; then
    engine=""
    for e in docker podman; do
        if command -v "$e" > /dev/null; then engine=$e; break; fi
    done
    [ -n "$engine" ] || die "--container needs docker or podman (see INSTALL.md, route C)"
    [ "$link" = yes ] || bindir="${prefix:-$HOME/celfoam-$version}/bin"
    image="celfoam:$version"
    log "building image $image with $engine (downloads the OpenFOAM v2512 image, about 1 GB)"
    "$engine" build -t "$image" -t celfoam:latest "$src"
    mkdir -p "$bindir"
    # a link to another installation is replaced, not written through (decision 0202)
    rm -f "$bindir/celfoam"
    cat > "$bindir/celfoam" <<EOF
#!/bin/sh
# celfoam $version, container route (install.sh --container). Runs the celfoam command
# inside the image $image with the current folder mounted as /work. MPI passes its messages
# through /dev/shm, of which a container has 64 MB unless told otherwise (decision 0195).
# The page of "celfoam setup --gui" is served on 127.0.0.1, so setup, and only setup,
# shares the machine's network (decision 0200).
tty=""; [ -t 0 ] && [ -t 1 ] && tty="-t"
net=""; [ "\${1:-}" = setup ] && net="--network=host"
exec $engine run --rm -i --shm-size=2g \$net \$tty -u "\$(id -u):\$(id -g)" -e HOME=/tmp \\
    -v "\$PWD":/work -w /work $image "\$@"
EOF
    chmod +x "$bindir/celfoam"
    log "installed $bindir/celfoam (runs $image)"
    onPath "$bindir"
    if [ "$smoke" = yes ]; then
        "$bindir/celfoam" test
    fi
    exit 0
fi

# ---------------------------------------------------------------- apptainer route
# The image (built from Dockerfile, as a file or in an offline package) holds
# OpenFOAM v2512 and celFoam; Apptainer runs it without root. The wrapper runs the
# image's own celfoam command with the host's current folder, home and /tmp visible.
if [ "$apptainer" = yes ]; then
    engine=""
    for e in apptainer singularity; do
        if command -v "$e" > /dev/null; then engine=$e; break; fi
    done
    [ -n "$engine" ] || die "--apptainer needs apptainer or singularity on the PATH (on a
    cluster: module load apptainer, or module avail apptainer singularity)"
    # an offline bundle carries the image in thirdparty/ (tools/make_offline_bundle.sh)
    if [ -z "$sif" ]; then
        for f in "$src/thirdparty/celfoam-$version.sif" "$src/thirdparty/celfoam-$version-image.tar"; do
            if [ -f "$f" ]; then sif="$f"; break; fi
        done
    fi
    [ -n "$prefix" ] || prefix="$HOME/celfoam-$version"
    if [ "$sif" = "$src/thirdparty/celfoam-$version.sif" ]; then
        # keep the image with the install, so the unpacked bundle can be deleted
        mkdir -p "$prefix"
        cp "$sif" "$prefix/celfoam-$version.sif"
        sif="$prefix/celfoam-$version.sif"
    fi
    # a docker-archive (docker save) becomes a .sif first; apptainer needs no internet
    case "$sif" in
        *.tar|*.tar.gz)
            [ -f "$sif" ] || die "image $sif not found"
            mkdir -p "$prefix"
            log "building $prefix/celfoam-$version.sif from $sif (a few minutes)"
            "$engine" build --force "$prefix/celfoam-$version.sif" "docker-archive://$sif" \
                || die "$engine could not build an image from $sif"
            sif="$prefix/celfoam-$version.sif"
            ;;
    esac
    if [ -z "$sif" ]; then
        mkdir -p "$prefix"
        sif="$prefix/celfoam-$version.sif"
        if [ ! -f "$sif" ]; then
            [ -n "$image" ] || die "--apptainer needs the image: --sif FILE (celfoam-$version.sif, or the .tar of
    docker save), an offline package made with tools/make_offline_bundle.sh --image, or
    CELFOAM_IMAGE=registry/name:tag to pull it"
            log "pulling docker://$image with $engine (about 1 GB, a few minutes)"
            "$engine" pull "$sif" "docker://$image" \
                || die "pull failed. Without internet on this machine: pull on another one
    ($engine pull celfoam.sif docker://$image), copy the .sif here, then --sif FILE"
        fi
    fi
    [ -f "$sif" ] || die "image $sif not found"
    sif="$(cd "$(dirname "$sif")" && pwd)/$(basename "$sif")"
    # --no-link: the command stays in <prefix>/bin, off the PATH
    [ "$link" = yes ] || bindir="$prefix/bin"
    mkdir -p "$bindir"
    # a link to another installation is replaced, not written through (decision 0202)
    rm -f "$bindir/celfoam"
    cat > "$bindir/celfoam" <<EOF
#!/bin/sh
# celfoam $version, Apptainer route (install.sh --apptainer). Runs the celfoam command
# inside $sif. The current folder, home and /tmp are visible inside.
# MPI: mpirun inside the image on one node; across nodes celfoam-mpirun-ssh (next to
# this file; the image's mpirun over ssh, decision 0154) or, where SLURM's PMIx plugin
# works, srun --mpi=pmix celfoam celFoam -parallel (decision 0151).
# The host environment is not passed in (--cleanenv), except the CEL_* case settings
# and, in a task started by srun (PMIX_RANK or PMI_RANK set), the SLURM and PMI ones.
pat='CEL_'
if [ -n "\${PMIX_RANK:-}\${PMI_RANK:-}" ]; then pat='CEL_\\|SLURM_\\|PMIX_\\|PMI_'; fi
for v in \$(env | sed -n "s/^\\(\\(\$pat\\)[A-Za-z0-9_]*\\)=.*/\\1/p"); do
    eval "export APPTAINERENV_\$v=\\"\\\$\$v\\" SINGULARITYENV_\$v=\\"\\\$\$v\\""
done
export APPTAINERENV_CELFOAM_HOST_CMD="$bindir/celfoam" SINGULARITYENV_CELFOAM_HOST_CMD="$bindir/celfoam"
exec $engine exec --cleanenv "$sif" /opt/celfoam/bin/celfoam "\$@"
EOF
    chmod +x "$bindir/celfoam"
    log "installed $bindir/celfoam (runs $sif with $engine)"
    # launcher for several nodes without srun's PMIx plugin (decision 0154)
    rm -f "$bindir/celfoam-mpirun-ssh"
    sed -e "s|@SIF@|$sif|" -e "s|@ENGINE@|$engine|" -e "s|@WRAPPER@|$bindir/celfoam|" \
        "$src/tools/celfoam-mpirun-ssh" > "$bindir/celfoam-mpirun-ssh"
    chmod +x "$bindir/celfoam-mpirun-ssh"
    onPath "$bindir"
    # the add-ons of this bundle must be inside the image (decisions 0171, 0199); its own
    # celfoam names them (`celfoam test -d DIR` would run the checks, not the shell's test)
    inside=" $("$bindir/celfoam" version | sed -n 's/^add-ons: //p') "
    for a in "$src"/addons/*/; do
        [ -f "${a}Allwmake" ] || continue
        case "$inside" in
            *" $(basename "$a") "*) ;;
            *) log "WARNING: the image has no add-on $(basename "$a"): it was not built from this bundle" ;;
        esac
    done
    if [ "$smoke" = yes ]; then
        "$bindir/celfoam" test
    fi
    exit 0
fi

# ---------------------------------------------------------------- native route
# The prefix comes first: --build-openfoam puts OpenFOAM inside it.
if [ -z "$prefix" ]; then
    if [ "$isRoot" = yes ]; then prefix="/opt/celfoam-$version"; else prefix="$HOME/celfoam-$version"; fi
fi
prefix="$(mkdir -p "$prefix" 2>/dev/null && cd "$prefix" && pwd || echo "$prefix")"
if [ ! -w "$(dirname "$prefix")" ] && [ ! -w "$prefix" ]; then
    command -v sudo > /dev/null || die "cannot write $prefix; choose another --prefix"
    SUDO=sudo
fi

# 1. OpenFOAM
# The openfoam.com API number of the tree in $1 (2512, 2412, ...), or nothing.
foamApi()
{
    [ -f "$1/etc/bashrc" ] || return 1
    local api
    api="$(sed -n 's/^api=//p' "$1/META-INFO/api-info" 2>/dev/null | head -1)"
    [ -n "$api" ] || api="$(sed -n 's/^export WM_PROJECT_VERSION=v\([0-9]\{4\}\).*/\1/p' "$1/etc/bashrc" | head -1)"
    [ -n "$api" ] || return 1
    echo "$api"
}
isSupported() { case " $supported " in *" $1 "*) return 0 ;; esac; return 1; }
same() { [ -n "$1" ] && [ -n "$2" ] && [ "$(cd "$1" 2>/dev/null && pwd -P)" = "$(cd "$2" 2>/dev/null && pwd -P)" ]; }
# Is this OpenFOAM already loaded in the current environment (module or bashrc)?
loaded() { same "${WM_PROJECT_DIR:-}" "$1" && [ -n "${FOAM_LIBBIN:-}" ]; }

findFoam()
{
    local d v
    # the loaded environment first: a module or a sourced bashrc. EasyBuild modules set
    # FOAM_BASH (the bashrc) before it is sourced.
    for d in "${WM_PROJECT_DIR:-}" "$(dirname "$(dirname "${FOAM_BASH:-/x/x/x}")")" \
             "$(dirname "${FOAM_ETC:-/x/x}")" \
             "${WM_PROJECT_INST_DIR:-/none}/OpenFOAM-${WM_PROJECT_VERSION:-none}"; do
        if [ -n "$d" ] && foamApi "$d" > /dev/null; then echo "$d"; return 0; fi
    done
    # modules that only put OpenFOAM's programs on the PATH (any folder layout): walk up
    # from blockMesh or foamEtcFile, as found and with links resolved, to etc/bashrc
    local p
    for p in blockMesh foamEtcFile foamVersion; do
        p="$(command -v "$p" 2>/dev/null)" || continue
        for d in "$p" "$(readlink -f "$p" 2>/dev/null)"; do
            d="$(dirname "$d")"
            while [ "$d" != / ] && [ -n "$d" ] && [ "$d" != . ]; do
                if foamApi "$d" > /dev/null; then echo "$d"; return 0; fi
                d="$(dirname "$d")"
            done
        done
    done
    for v in $supported; do
        for d in "$prefix/OpenFOAM-v$v" \
                 /usr/lib/openfoam/openfoam$v /usr/lib64/openfoam/openfoam$v \
                 /opt/openfoam$v /opt/OpenFOAM/OpenFOAM-v$v /opt/OpenFOAM-v$v \
                 "$HOME/OpenFOAM/OpenFOAM-v$v" "$HOME/openfoam/OpenFOAM-v$v"; do
            if foamApi "$d" > /dev/null; then echo "$d"; return 0; fi
        done
    done
    return 1
}

# Is the OpenFOAM in folder $1 completely built? While it builds its log ends in .part, and a build
# that was killed keeps that name (decision 0198)
foamBuilt()
{
    [ ! -f "$1/log.Allwmake.part" ] || return 1
    local p="$1/platforms/linux64GccDPInt32Opt"
    [ -f "$p/lib/libOpenFOAM.so" ] && [ -f "$p/bin/blockMesh" ] && [ -f "$p/bin/decomposePar" ]
}

# Before a killed build goes on: delete what the compiler may have left half written, which make
# would take for finished: empty objects, and every file of the last five minutes before the end
dropHalfWritten()
{
    local part="$1/log.Allwmake.part" t
    [ -f "$part" ] || return 0
    t=$(($(stat -c %Y "$part") - 300))
    $SUDO find "$1/build" "$1/platforms" -type f \( -name '*.o' -size 0 -o -newermt "@$t" \) -delete 2>/dev/null || true
}

# Build OpenFOAM v2512 from the source tarball into <prefix>/OpenFOAM-v2512 (bundled
# OpenFOAM, decision 0149). Uses the compiler and MPI on the PATH (the loaded modules).
buildOpenFOAM()
{
    local ofDir="$prefix/OpenFOAM-v2512" tgz miss=""
    if foamBuilt "$ofDir"; then
        log "OpenFOAM v2512 already built in $ofDir"
        foam="$ofDir"
        return 0
    fi
    command -v g++ > /dev/null || miss="$miss g++(9+)"
    command -v make > /dev/null || miss="$miss make"
    command -v flex > /dev/null || miss="$miss flex"
    command -v mpicc > /dev/null || miss="$miss mpicc(an-MPI-module)"
    echo '#include <zlib.h>' | g++ -E -x c++ - > /dev/null 2>&1 || miss="$miss zlib-headers(zlib-devel)"
    if command -v g++ > /dev/null; then
        local gv
        gv="$(g++ -dumpversion | cut -d. -f1)"
        [ "$gv" -ge 9 ] 2>/dev/null || miss="$miss g++(9+,found-$gv)"
    fi
    [ -z "$miss" ] || die "--build-openfoam needs:$miss
    On a cluster load a compiler and an MPI built with it, for example
        module load GCC/12.3.0 OpenMPI/4.1.5     (names differ: module avail gcc openmpi)
    flex and zlib headers are Rocky packages (flex, zlib-devel); without them ask the
    admins, or load modules that provide them (module avail flex zlib)."
    # The MPI must build a program that can run: some clusters have a broken system
    # /usr/bin/mpicc (its Open MPI lacks libpmix); OpenFOAM's Pstream would fail the same
    # way, only much later (decision 0151)
    local mt
    mt="$(mktemp -d "${TMPDIR:-/tmp}/celfoam-mpi.XXXXXX")"
    printf '#include <mpi.h>\nint main(int c, char **v) { MPI_Init(&c, &v); MPI_Finalize(); return 0; }\n' > "$mt/t.c"
    if ! mpicc "$mt/t.c" -o "$mt/t" > "$mt/log" 2>&1 || ldd "$mt/t" 2>&1 | grep -q "not found"; then
        { grep -i -m 5 "error\|not found\|cannot" "$mt/log"; ldd "$mt/t" 2>/dev/null | grep "not found"; } >&2 || true
        rm -rf "$mt"
        die "$(command -v mpicc) does not build a working MPI program (above). Load an MPI
    module built with the loaded compiler, for example
        module load GCC/15.2.0 OpenMPI/5.0.10-GCC-15.2.0   (or a toolchain such as gompi/2026.1)
    (names differ: module avail openmpi gompi). Do not use a broken system /usr/bin/mpicc."
    fi
    rm -rf "$mt"
    log "MPI: $(command -v mpicc) builds and links ($(mpicc --version 2>/dev/null | head -1))"

    tgz="$foamSource"
    [ -n "$tgz" ] || [ ! -f "$src/thirdparty/OpenFOAM-v2512.tgz" ] || tgz="$src/thirdparty/OpenFOAM-v2512.tgz"
    if [ -z "$tgz" ]; then
        tgz="$prefix/OpenFOAM-v2512.tgz"
        if [ ! -f "$tgz" ]; then
            log "downloading OpenFOAM-v2512.tgz (55 MB) from SourceForge"
            curl -fL --retry 3 -o "$tgz.part" "$foamTgzUrl" && mv "$tgz.part" "$tgz" \
                || die "download failed. Without internet: use the release file
    celfoam-$version-with-openfoam.tar.gz, or --openfoam-source FILE"
        fi
    fi
    [ -f "$tgz" ] || die "$tgz not found"
    echo "$foamTgzSha  $tgz" | sha256sum -c --quiet \
        || die "$tgz is not the OpenFOAM-v2512.tgz celFoam is tested with (sha256 differs)"

    [ ! -f "$ofDir/log.Allwmake.part" ] || log "an earlier build was interrupted: going on with it"
    dropHalfWritten "$ofDir"
    log "unpacking OpenFOAM v2512 into $ofDir"
    $SUDO tar -xzf "$tgz" -C "$prefix"
    # WM_MPLIB for this tree; OpenFOAM's etc/bashrc reads etc/prefs.sh
    echo "export WM_MPLIB=$mplib" | $SUDO tee "$ofDir/etc/prefs.sh" > /dev/null
    log "building OpenFOAM v2512 with $jobs cores and $(command -v mpicc) ($mplib):"
    log "  1 to 2 hours on 8 cores; log in $ofDir/log.Allwmake.part while it runs"
    log "  (renamed log.Allwmake when done). Running it again resumes."
    log "  About 40 'cannot find *.o' link errors from OpenQBMM and runTimePostProcessing"
    log "  are expected: celFoam does not use those optional add-ons."
    $SUDO bash -c "
        set +eu
        cd '$ofDir'
        source etc/bashrc
        set -e
        ./Allwmake -j '$jobs' -s -q -k
    " > "$ofDir/log.Allwmake.part" 2>&1 || true
    $SUDO mv "$ofDir/log.Allwmake.part" "$ofDir/log.Allwmake"
    foamBuilt "$ofDir" \
        || { grep -n -m 20 -i " error" "$ofDir/log.Allwmake" || tail -30 "$ofDir/log.Allwmake"
             die "the OpenFOAM build did not finish (log $ofDir/log.Allwmake)"; }
    [ -n "$(ls "$ofDir"/platforms/linux64GccDPInt32Opt/lib/*/libPstream.so 2>/dev/null | grep -v /dummy/)" ] \
        || log "WARNING: OpenFOAM was built without MPI (only the dummy Pstream); parallel runs will not work. Check --mpi and the MPI module."
    foam="$ofDir"
}

if [ "$buildFoam" = yes ]; then
    [ -z "$foam" ] || die "--build-openfoam and --openfoam exclude each other"
    buildOpenFOAM
fi
if [ -z "$foam" ]; then
    foam="$(findFoam || true)"
fi
if [ -z "$foam" ] && [ "$getFoam" = yes ]; then
    . /etc/os-release 2>/dev/null || true
    if [ "${UBUNTU_CODENAME:-${VERSION_CODENAME:-}}" != noble ]; then
        die "--get-openfoam installs the Ubuntu 24.04 build and needs Ubuntu 24.04 (or a
    derivative such as Mint 22). On this system use --build-openfoam (any Linux, no
    root), install OpenFOAM as INSTALL.md describes, or use --container or --apptainer."
    fi
    log "installing OpenFOAM v2512 with tools/setup_openfoam.sh"
    "$src/tools/setup_openfoam.sh"
    foam=/usr/lib/openfoam/openfoam2512
fi
if [ -z "$foam" ]; then
    die "OpenFOAM (openfoam.com v${supported// /, v}) not found. Load it first (module load ...,
    or source .../etc/bashrc), or pass --openfoam DIR. Without a suitable OpenFOAM:
    --build-openfoam (builds v2512 into the prefix, no root), --get-openfoam (Ubuntu
    24.04), --apptainer (HPC clusters) or --container. See INSTALL.md."
fi
foam="$(cd "$foam" && pwd)"
api="$(foamApi "$foam" || true)"
if [ -z "$api" ]; then
    if [ -f "$foam/etc/bashrc" ] && grep -q "openfoam.org\|WM_PROJECT_VERSION=[0-9]\{1,2\}$" "$foam/etc/bashrc" 2>/dev/null; then
        die "$foam is OpenFOAM from openfoam.org (versions 8 to 13), a different code line
    that celFoam does not build with. Use openfoam.com v${supported// /, v} or --build-openfoam."
    fi
    die "$foam does not look like OpenFOAM from openfoam.com (no etc/bashrc with a vNNNN version)"
fi
if ! isSupported "$api"; then
    [ "$anyVersion" = yes ] || die "$foam is OpenFOAM v$api; celFoam is tested with v${supported// /, v}.
    v2312 and older do not build. Use --build-openfoam (v2512 in the prefix), --apptainer,
    or --any-version to try v$api anyway."
    log "WARNING: OpenFOAM v$api is not tested with celFoam (--any-version)"
fi
log "OpenFOAM v$api: $foam"

# Modules to load again at run time: the ones loaded now (Lmod or Environment Modules
# set LOADEDMODULES), unless --modules names them or is none.
modhome="${MODULESHOME:-}"
case "$modules" in
    auto) modules="$(echo "${LOADEDMODULES:-}" | tr ':' ' ' | sed 's/^ *//;s/ *$//')" ;;
    none) modules="" ;;
esac
if [ -n "$modules" ]; then
    log "modules recorded for celfoam and job scripts: $modules"
    log "  (change with --modules \"A B\" or --modules none, or edit $prefix/etc/celfoam.sh)"
fi

# 2. prerequisites that the build and the scripts need
# Python packages without internet (decision 0150): numpy (needed), matplotlib and gmsh
# (optional) from the wheels in thirdparty/wheels (tools/make_offline_bundle.sh) or
# --wheels DIR, installed into <prefix>/python only when the loaded Python lacks them.
[ -n "$wheels" ] || [ ! -d "$src/thirdparty/wheels" ] || wheels="$src/thirdparty/wheels"
pyDir="$prefix/python"
if [ -d "$pyDir" ]; then export PYTHONPATH="$pyDir${PYTHONPATH:+:$PYTHONPATH}"; fi
if [ -n "$wheels" ] && command -v python3 > /dev/null; then
    [ -d "$wheels" ] || die "--wheels $wheels: no such folder"
    wheels="$(cd "$wheels" && pwd)"
    pyTag="cp$(python3 -c 'import sys; print("%d%d" % sys.version_info[:2])')"
    want=""
    for m in numpy matplotlib gmsh; do
        python3 -c "import $m" 2>/dev/null || want="$want $m"
    done
    if [ -n "$want" ]; then
        log "installing Python packages from $wheels into $pyDir:$want"
        $SUDO mkdir -p "$pyDir"
        # pip: the Python's own, else pip run from its wheel in the bundle (decision 0151)
        pipCmd=()
        if python3 -m pip --version > /dev/null 2>&1; then
            pipCmd=(python3 -m pip)
        else
            pw="$(ls "$wheels"/pip-*-py3-none-any.whl 2>/dev/null | sort -V | tail -1 || true)"
            if [ -n "$pw" ] && python3 "$pw/pip" --version > /dev/null 2>&1; then
                pipCmd=(python3 "$pw/pip")
                log "  this Python has no pip; using $(basename "$pw") from the bundle"
            fi
        fi
        for m in $want; do
            if [ ${#pipCmd[@]} -gt 0 ]; then
                $SUDO "${pipCmd[@]}" install -q --no-index --find-links "$wheels" \
                    --target "$pyDir" --upgrade "$m" > /dev/null 2>&1 && continue
            fi
            # no pip (or pip failed): unpack the wheel itself; enough for numpy and gmsh,
            # which need no other package
            w="$(ls "$wheels"/"$m"-*-"$pyTag"-*.whl "$wheels"/"$m"-*-py2.py3-*.whl \
                    "$wheels"/"$m"-*-py3-*.whl 2>/dev/null | head -1 || true)"
            if [ -n "$w" ] && [ "$m" != matplotlib ]; then
                $SUDO python3 -c 'import sys, zipfile; zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])' "$w" "$pyDir"
            fi
        done
        # gmsh: its library sits in the wheel's data/lib, which pip --target leaves out
        # and a plain unpack puts in gmsh-<v>.data; gmsh.py looks for it in <dir>/lib
        if [ -f "$pyDir/gmsh.py" ]; then
            gw="$(ls "$wheels"/gmsh-*.whl 2>/dev/null | sort -V | tail -1 || true)"
            if [ -n "$gw" ]; then
                $SUDO python3 -c 'import os, sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
os.makedirs(sys.argv[2], exist_ok=True)
for n in z.namelist():
    if "/data/lib/libgmsh" in n:
        with open(os.path.join(sys.argv[2], os.path.basename(n)), "wb") as f:
            f.write(z.read(n))' "$gw" "$pyDir/lib"
            fi
            $SUDO rm -rf "$pyDir"/gmsh-*.data
            # libGLU and libOpenGL beside libgmsh (its RUNPATH has $ORIGIN/../lib): compute
            # nodes often lack them (decision 0154). From the bundle's thirdparty/gl, else
            # fetched when online; never over a library the node has
            glDir="${CEL_GL_DIR:-$src/thirdparty/gl}"
            if [ ! -f "$glDir/libGLU.so.1" ] && [ ! -d "$src/thirdparty" ]; then
                glDir="$(mktemp -d)"
                bash "$src/tools/fetch_gl_libs.sh" "$glDir" > /dev/null 2>&1 || true
            fi
            for l in libGLU.so.1 libOpenGL.so.0 README; do
                if [ -f "$glDir/$l" ]; then $SUDO cp "$glDir/$l" "$pyDir/lib/${l/README/README.gl}"; fi
            done
        fi
        export PYTHONPATH="$pyDir${PYTHONPATH:+:$PYTHONPATH}"
        for m in $want; do
            if python3 -c "import $m" 2>/dev/null; then log "  $m: ok"
            elif [ "$m" = numpy ]; then
                die "numpy for Python $(python3 -V 2>&1 | cut -d' ' -f2) ($pyTag) is not in $wheels.
    Make the bundle again with the default Python list (3.9 to 3.14):
    tools/make_offline_bundle.sh (without --python), or add this version: --python X.Y"
            elif [ "$m" = gmsh ] && ls "$pyDir"/lib/libgmsh.so* > /dev/null 2>&1; then
                why="$(python3 -c 'import gmsh' 2>&1 || true)"
                why="$(echo "$why" | grep -o 'lib[A-Za-z0-9_.+-]*\.so[0-9.]*: [a-z ]*' | head -1 || true)"
                log "  gmsh: installed, but its library does not load on this node (${why:-see python3 -c \"import gmsh\"})."
                log "    gmsh needs X11 libraries besides the libGLU and libOpenGL shipped with it: mesh on a"
                log "    login/visualisation node that has them, or use blockMesh"
            else log "  $m: not installed (optional; ${m} wheels for $pyTag missing or need more packages)"
            fi
        done
    fi
fi
missing=""
command -v python3 > /dev/null || missing="$missing python3"
python3 -c 'import numpy' 2>/dev/null || missing="$missing python3-numpy"
for t in g++ make; do command -v "$t" > /dev/null || missing="$missing $t"; done
[ -z "$missing" ] || die "missing:$missing. INSTALL.md, step 1 lists the packages per distribution.
    On a cluster: load a Python module that has numpy (module avail python scipy), or
    python3 -m pip install --user numpy; g++ comes with the compiler module."
command -v mpirun > /dev/null || log "note: mpirun not on the PATH yet; OpenFOAM's environment may add it. Parallel runs need MPI."

# 3. copy the source tree to the prefix. What install.sh itself makes in a prefix
# (python/, OpenFOAM-v2512/, bin/, etc/, the image, logs) is never copied: installing
# from an installed prefix (its tests do) must not carry those over a fresh one
log "installing celFoam $version to $prefix"
$SUDO mkdir -p "$prefix"
if [ "$src" != "$prefix" ]; then
    (cd "$src" && tar -cf - \
        --exclude=.git --exclude='*/Make/linux64*' --exclude=lnInclude --exclude='*.o' \
        --exclude='*.dep' --exclude='tests/*.log' --exclude=__pycache__ --exclude=platforms \
        --exclude=thirdparty \
        --exclude=./python --exclude=./OpenFOAM-v2512 --exclude=./OpenFOAM-v2512.tgz \
        --exclude=./bin --exclude=./etc --exclude=./log.build --exclude='./celfoam-*.sif' \
        --exclude='tutorials/*/log.*' --exclude='tutorials/*/processor*' --exclude='tutorials/*/run' \
        --exclude='tutorials/*/*/log.*' --exclude='tutorials/*/*/processor*' --exclude='tutorials/*/*/run' \
        .) | $SUDO tar -xf - -C "$prefix"
fi

# add-ons given with --addon go to <prefix>/addons/<folder name>, where those of a bundle
# (addons/ of the source tree) are already (decision 0171)
for a in ${addons[@]+"${addons[@]}"}; do
    $SUDO mkdir -p "$prefix/addons/$(basename "$a")"
    (cd "$a" && tar -cf - --exclude=.git --exclude='*/Make/linux64*' --exclude=lnInclude \
        --exclude='*.o' --exclude='*.dep' --exclude=__pycache__ .) \
        | $SUDO tar -xf - -C "$prefix/addons/$(basename "$a")"
done

# 4. build into <prefix>/platforms. An OpenFOAM that is already loaded (a module) is
# used as it is; otherwise its etc/bashrc is sourced.
if loaded "$foam"; then loadFoam=":"; else loadFoam="source '$foam/etc/bashrc'"; fi
log "building (about 2 to 4 minutes; log in $prefix/log.build)"
buildLog="$(mktemp "${TMPDIR:-/tmp}/celfoam-build.XXXXXX")"
$SUDO bash -c "
    set +eu
    $loadFoam
    set -e
    export FOAM_USER_APPBIN='$prefix/platforms/bin' FOAM_USER_LIBBIN='$prefix/platforms/lib'
    export WM_NCOMPPROCS='$jobs'
    export LD_LIBRARY_PATH=\"\$FOAM_USER_LIBBIN:\$LD_LIBRARY_PATH\"
    mkdir -p \"\$FOAM_USER_APPBIN\" \"\$FOAM_USER_LIBBIN\"
    cd '$prefix'
    ./Allwmake
    wmake tests/void/voidCheck
    export CEL_SOLVER='$prefix'
    for a in addons/*/Allwmake; do
        [ -f \"\$a\" ] || continue
        echo \"building the add-on \${a%/Allwmake}\"
        bash \"\$a\"
    done
" > "$buildLog" 2>&1 || { tail -40 "$buildLog"; die "build failed (full log $buildLog)"; }
$SUDO cp "$buildLog" "$prefix/log.build"
rm -f "$buildLog"
for b in celFoam celBodyCells celVoidCheck celPointTest; do
    [ -x "$prefix/platforms/bin/$b" ] || die "build did not produce $b (see $prefix/log.build)"
done
for a in "$prefix"/addons/*/Allwmake; do
    [ ! -f "$a" ] || log "add-on $(basename "$(dirname "$a")"): built"
done

# 5. environment file and command
tmp="$(mktemp -d)"
cat > "$tmp/celfoam.sh" <<EOF
# celFoam $version environment (written by install.sh). Load it with
#     source $prefix/etc/celfoam.sh
# It loads the modules recorded at install time (CELFOAM_MODULES; edit to change),
# then OpenFOAM v$api if those did not load it, and puts the celFoam programs and
# libraries first.
CELFOAM_DIR='$prefix'
CELFOAM_VERSION='$version'
CELFOAM_OPENFOAM='$foam'
CELFOAM_MODULES='$modules'
CELFOAM_MODULESHOME='$modhome'
CELFOAM_MODULEPATH='${MODULEPATH:-}'
export CELFOAM_DIR CELFOAM_VERSION CELFOAM_OPENFOAM CELFOAM_MODULES
if [ -n "\$CELFOAM_MODULES" ]; then
    if ! type module > /dev/null 2>&1; then
        # job scripts and non-interactive shells may not have the module command yet
        for f in "\${MODULESHOME:-\$CELFOAM_MODULESHOME}/init/bash" "\${LMOD_PKG:-/none}/init/bash" \\
                 /usr/share/lmod/lmod/init/bash /etc/profile.d/lmod.sh \\
                 /usr/share/Modules/init/bash /etc/profile.d/modules.sh; do
            if [ -f "\$f" ]; then . "\$f"; break; fi
        done
    fi
    [ -n "\${MODULEPATH:-}" ] || export MODULEPATH="\$CELFOAM_MODULEPATH"
    if type module > /dev/null 2>&1; then
        module load \$CELFOAM_MODULES
    else
        echo "celfoam: no module command; load these yourself: \$CELFOAM_MODULES" >&2
    fi
fi
if [ "\$(cd "\${WM_PROJECT_DIR:-/none}" 2>/dev/null && pwd -P)" != "\$(cd "\$CELFOAM_OPENFOAM" && pwd -P)" ] \\
   || [ -z "\${FOAM_LIBBIN:-}" ]; then
    . "\$CELFOAM_OPENFOAM/etc/bashrc" || true
fi
export PATH="\$CELFOAM_DIR/bin:\$CELFOAM_DIR/platforms/bin:\$PATH"
if [ -d "\$CELFOAM_DIR/python" ]; then
    export PYTHONPATH="\$CELFOAM_DIR/python\${PYTHONPATH:+:\$PYTHONPATH}"
fi
export LD_LIBRARY_PATH="\$CELFOAM_DIR/platforms/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
EOF
$SUDO mkdir -p "$prefix/etc" "$prefix/bin"
$SUDO cp "$tmp/celfoam.sh" "$prefix/etc/celfoam.sh"
$SUDO cp "$src/tools/celfoam" "$prefix/bin/celfoam"
$SUDO chmod 755 "$prefix/bin/celfoam"
rm -rf "$tmp"

if [ "$link" = yes ]; then
    if [ -w /usr/local/bin ] || [ "$SUDO" = sudo ]; then
        $SUDO ln -sf "$prefix/bin/celfoam" /usr/local/bin/celfoam && bindir=/usr/local/bin
    else
        mkdir -p "$HOME/.local/bin"
        ln -sf "$prefix/bin/celfoam" "$HOME/.local/bin/celfoam"
        bindir="$HOME/.local/bin"
    fi
    log "linked $bindir/celfoam"
    onPath "$bindir"
fi

# 6. smoke test
if [ "$smoke" = yes ]; then
    "$prefix/bin/celfoam" test
fi

cat <<EOF

celFoam $version is installed in $prefix (OpenFOAM v$api: $foam).

  celfoam                      a shell with OpenFOAM and celFoam loaded
  celfoam tutorials [DIR]      copy the tutorials to DIR (default ./celfoam-tutorials)
  celfoam slurm -n N -- CMD    write a SLURM job script that runs CMD on N MPI ranks
  celfoam manual               where the HTML manual is
  source $prefix/etc/celfoam.sh   the same environment in the current shell

Next: INSTALL.md, step 5 (run a tutorial).
EOF
