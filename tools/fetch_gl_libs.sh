#!/bin/bash
# Author: Sia Zamani, first version 2026-12-14, celFoam 2.3.0 of 2026-12-26
#
# fetch_gl_libs.sh DEST: the two OpenGL libraries gmsh's library needs that compute
# nodes often lack, for <prefix>/python/lib next to libgmsh (decision 0154).
#   libGLU.so.1     Mesa GLU 9.0.3 (SGI Free Software License B)
#   libOpenGL.so.0  libglvnd 1.7.1 (MIT-style licence)
# From conda-forge builds for glibc 2.17 and newer (Rocky/RHEL 8 and 9), sha256 pinned.
# libgmsh finds them through its RUNPATH ($ORIGIN/../lib), so nothing is patched. Both
# need only libc, libm, libstdc++, libgcc_s and libGLdispatch (glvnd's, which comes with
# the system's libGL). Used by tools/make_offline_bundle.sh (thirdparty/gl) and by
# install.sh when online.
set -eo pipefail
dest="${1:?usage: fetch_gl_libs.sh DEST}"
base=https://conda.anaconda.org/conda-forge/linux-64
pkgs=(
    "libglu-9.0.3-h5888daf_1.conda a0105eb88f76073bbb30169312e797ed5449ebb4e964a756104d6e54633d17ef lib/libGLU.so.1.3.1 libGLU.so.1"
    "libopengl-1.7.1-ha4b6fd6_0.conda dd7669a538309ba454d273b78985c9646ae2822f8e595f47cab68b5f7d6a3be0 lib/libOpenGL.so.0.0.0 libOpenGL.so.0"
)
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$dest"

# a .conda file is a zip holding pkg-*.tar.zst
untar_zst() {   # file.tar.zst member outdir
    if tar --zstd -xf "$1" -C "$3" "$2" 2>/dev/null; then return 0; fi
    if command -v zstd > /dev/null; then zstd -dc "$1" | tar -xf - -C "$3" "$2"; return; fi
    python3 - "$1" "$2" "$3" <<'EOF'
import io, sys, tarfile
try:
    import zstandard
except ImportError:
    sys.exit("fetch_gl_libs.sh: needs zstd, tar --zstd or python3 zstandard to unpack")
data = zstandard.ZstdDecompressor().stream_reader(open(sys.argv[1], "rb")).read()
tarfile.open(fileobj=io.BytesIO(data)).extract(sys.argv[2], sys.argv[3])
EOF
}

for p in "${pkgs[@]}"; do
    set -- $p
    file=$1 sha=$2 member=$3 soname=$4
    curl -fsSL --retry 3 -o "$tmp/$file" "$base/$file" || { echo "fetch_gl_libs.sh: download of $file failed" >&2; exit 1; }
    echo "$sha  $tmp/$file" | sha256sum -c --quiet || { echo "fetch_gl_libs.sh: $file sha256 differs" >&2; exit 1; }
    python3 -c 'import sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
n = [m for m in z.namelist() if m.startswith("pkg-")][0]
z.extract(n, sys.argv[2]); print(n)' "$tmp/$file" "$tmp" > "$tmp/name"
    untar_zst "$tmp/$(cat "$tmp/name")" "$member" "$tmp"
    cp "$tmp/$member" "$dest/$soname"
    chmod 755 "$dest/$soname"
done
cat > "$dest/README" <<'EOF'
libGLU.so.1 (Mesa GLU 9.0.3, SGI Free Software License B, version 2.0) and
libOpenGL.so.0 (libglvnd 1.7.1, MIT-style licence), from conda-forge's linux-64 builds
(libglu-9.0.3-h5888daf_1, libopengl-1.7.1-ha4b6fd6_0). install.sh copies them next to
gmsh's library so `import gmsh` works on nodes without them (decision 0154).
EOF
echo "fetch_gl_libs.sh: libGLU.so.1 and libOpenGL.so.0 in $dest"
