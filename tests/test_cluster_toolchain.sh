#!/bin/bash
# Author: Sia Zamani, first version 2026-12-12, celFoam 2.4.0 of 2026-12-31
#
# WP L.9 (decision 0151): the fixes from the first real offline cluster install
# (Rocky 9, EasyBuild toolchains as modules, Python modules without numpy or pip).
#   1. the offline bundle fetches wheels for Python 3.9 to 3.14 by default, and pip's
#      own wheel; --build-image needs docker or podman
#   2. install.sh with a Python that has no pip: pip runs from the bundled wheel and
#      installs a package with a dependency (a stand-in for matplotlib); gmsh's library
#      from the wheel's data/lib lands in <prefix>/python/lib, where gmsh.py looks
#   3. --build-openfoam refuses an mpicc whose programs do not build or link (a broken
#      system /usr/bin/mpicc), before unpacking anything
#   4. celfoam slurm: login-shell job scripts, `module reset` before the recorded
#      modules (--no-reset), srun with --mpi=pmix (--srun-mpi), Apptainer route on
#      several nodes with the ssh launcher (default) or --launch srun
#   6. celfoam-mpirun-ssh: installed with the image filled in, hostfiles, mpirun line
#   5. the Apptainer wrapper passes SLURM and PMIx variables into the image only in a
#      task started by srun
# About 3 minutes (one native install).
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
sysPy="$(command -v python3)"
mkdir -p "$work/home"
fail() { echo "FAIL: $*"; exit 1; }

# a fresh shell; not CEL_CLEAN_PYTHONPATH: the stand-in Python below must not see numpy
# (python3 -S still reads PYTHONPATH), the test brings its own wheels
clean()
{
    env -i HOME="$work/home" PATH="${CEL_CLEAN_PATH:-/usr/local/bin:/usr/bin:/bin}" TMPDIR="${TMPDIR:-/tmp}" \
        ${CEL_CLEAN_LD_LIBRARY_PATH:+LD_LIBRARY_PATH="$CEL_CLEAN_LD_LIBRARY_PATH"} \
        http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 \
        HTTP_PROXY=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 \
        OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 "$@"
}

# 1. bundle defaults
grep -q '^pythons="3.9 3.10 3.11 3.12 3.13 3.14"$' "$root/tools/make_offline_bundle.sh" \
    || fail "offline bundle no longer defaults to Python 3.9 to 3.14"
grep -q 'download .*-d "$tree/thirdparty/wheels" pip' "$root/tools/make_offline_bundle.sh" \
    || fail "offline bundle no longer fetches the pip wheel"
if ! command -v docker > /dev/null && ! command -v podman > /dev/null; then
    if "$root/tools/make_offline_bundle.sh" --no-openfoam --no-python --build-image \
        --out "$work/b" > "$work/b.log" 2>&1; then fail "--build-image without docker succeeded"; fi
    grep -q "needs docker or podman" "$work/b.log" || { cat "$work/b.log"; fail "--build-image message"; }
fi

# 2. wheels: pip (from the installed one), numpy (from the local one), a package with a
# dependency, and a gmsh stand-in whose library is in data/lib as in the real wheel
W="$work/wheels"
mkdir -p "$W"
# the pip wheel is made from this machine's pip; without one, that part is skipped
havePip=yes
"$sysPy" -c 'import pip' 2> /dev/null || { havePip=no; echo "note: no pip here; the pip-from-wheel check is skipped"; }
# -s, not -I: numpy may come from PYTHONPATH (a SciPy-bundle module, or <prefix>/python
# for a Python module without numpy)
"$sysPy" -s - "$W" <<'EOF'
import os, sys, zipfile
import numpy
W = sys.argv[1]
tag = "cp%d%d" % sys.version_info[:2]

def wheel(name, ver, files, tag="py3-none-any", requires=(), data=None, tree=None):
    fn = "%s/%s-%s-%s.whl" % (W, name, ver, tag)
    di = "%s-%s.dist-info" % (name, ver)
    z = zipfile.ZipFile(fn, "w")
    for path, text in files.items():
        z.writestr(path, text)
    if tree:
        top = os.path.dirname(tree)
        for d, _, fs in os.walk(tree):
            if "__pycache__" in d:
                continue
            for f in fs:
                p = os.path.join(d, f)
                z.write(p, os.path.relpath(p, top))
    for path, text in (data or {}).items():
        z.writestr("%s-%s.data/data/%s" % (name, ver, path), text)
    meta = "Metadata-Version: 2.1\nName: %s\nVersion: %s\n" % (name, ver)
    meta += "".join("Requires-Dist: %s\n" % r for r in requires)
    py, abi, plat = tag.split("-")
    z.writestr(di + "/METADATA", meta)
    z.writestr(di + "/WHEEL", "Wheel-Version: 1.0\nRoot-Is-Purelib: %s\nTag: %s\n"
               % ("true" if plat == "any" else "false", tag))
    z.writestr(di + "/RECORD", "")
    z.close()

try:
    import pip
    wheel("pip", pip.__version__, {}, tree=os.path.dirname(pip.__file__))
except ImportError:
    pass
npdir = os.path.dirname(numpy.__file__)
extra = npdir + ".libs"
wheel("numpy", numpy.__version__, {}, tag="%s-%s-manylinux_2_17_x86_64" % (tag, tag), tree=npdir)
if os.path.isdir(extra):
    z = zipfile.ZipFile("%s/numpy-%s-%s-%s-manylinux_2_17_x86_64.whl" % (W, numpy.__version__, tag, tag), "a")
    for d, _, fs in os.walk(extra):
        for f in fs:
            p = os.path.join(d, f)
            z.write(p, os.path.relpath(p, os.path.dirname(extra)))
    z.close()
wheel("celfakedep", "1.0", {"celfakedep.py": "OK = 1\n"})
wheel("matplotlib", "0.0.1", {"matplotlib/__init__.py": "import celfakedep\n"},
      requires=["celfakedep"])
gmshPy = '''import os
moduledir = os.path.dirname(os.path.realpath(__file__))
libpath = os.path.join(moduledir, "lib", "libgmsh.so.4.15")
if not os.path.exists(libpath):
    raise ImportError("libgmsh.so.4.15: cannot open shared object file")
'''
wheel("gmsh", "4.15.0", {"gmsh.py": gmshPy}, tag="py2.py3-none-manylinux_2_24_x86_64",
      data={"lib/libgmsh.so.4.15": "stand-in", "share/doc/gmsh/README": "doc"})
EOF

# a Python module without pip or numpy (python3 -S: no site-packages)
mkdir -p "$work/py/bin"
printf '#!/bin/sh\nexec %s -S "$@"\n' "$sysPy" > "$work/py/bin/python3"
chmod +x "$work/py/bin/python3"
if clean env PATH="$work/py/bin:/usr/bin:/bin" python3 -c 'import numpy' 2> /dev/null; then
    fail "setup: the stand-in Python still sees numpy"
fi
if clean env PATH="$work/py/bin:/usr/bin:/bin" python3 -m pip --version > /dev/null 2>&1; then
    fail "setup: the stand-in Python still has pip"
fi

foam="${WM_PROJECT_DIR:-/usr/lib/openfoam/openfoam2512}"
# stand-ins for the bundle's thirdparty/gl (decision 0154)
mkdir -p "$work/gl"
for l in libGLU.so.1 libOpenGL.so.0 README; do echo "stand-in $l" > "$work/gl/$l"; done
clean bash -c "set -e; export PATH='$work/py/bin':\$PATH CEL_GL_DIR='$work/gl'; source '$foam/etc/bashrc' || true; set -e
    '$root/install.sh' --prefix '$work/cf' --wheels '$W' --modules none --no-link --no-test" \
    > "$work/install.log" 2>&1 || { tail -40 "$work/install.log"; fail "install"; }
mods="numpy gmsh"
if [ "$havePip" = yes ]; then
    grep -q "this Python has no pip; using pip-" "$work/install.log" || fail "pip wheel not used"
    test -f "$work/cf/python/celfakedep.py" || fail "dependency of the matplotlib stand-in not installed"
    mods="numpy matplotlib gmsh"
fi
for m in $mods; do
    grep -q "  $m: ok" "$work/install.log" || { grep "celfoam-install" "$work/install.log"; fail "$m not installed"; }
done
test -f "$work/cf/python/lib/libgmsh.so.4.15" || fail "libgmsh not in <prefix>/python/lib"
if ls -d "$work/cf/python"/gmsh-*.data > /dev/null 2>&1; then fail "gmsh-*.data left behind"; fi
for l in libGLU.so.1 libOpenGL.so.0 README.gl; do
    test -f "$work/cf/python/lib/$l" || fail "$l not next to libgmsh in <prefix>/python/lib"
done
imports="$(echo $mods | tr ' ' ',')"
clean "$work/cf/bin/celfoam" bash -c "PATH='$work/py/bin':\$PATH python3 -c 'import $imports'" \
    || fail "packages do not import in the celfoam environment"

# 3. a broken mpicc
mkdir -p "$work/badmpi"
cat > "$work/badmpi/mpicc" <<'EOF'
#!/bin/sh
echo "/usr/bin/ld: warning: libpmix.so.2, needed by libmpi.so, not found" >&2
echo "collect2: error: ld returned 1 exit status" >&2
exit 1
EOF
# stand-ins for what install.sh asks for before it tries mpicc (absent on a node without zlib-devel or flex)
: > "$work/badmpi/zlib.h"
command -v flex > /dev/null || printf '#!/bin/sh\n' > "$work/badmpi/flex"
chmod +x "$work/badmpi/"*
if clean bash -c "export PATH='$work/badmpi':\$PATH CPATH='$work/badmpi'; '$root/install.sh' --build-openfoam \
        --openfoam-source /nonexistent.tgz --prefix '$work/bad' --no-link --no-test" \
        > "$work/bad.log" 2>&1; then fail "a broken mpicc was accepted"; fi
grep -q "does not build a working MPI program" "$work/bad.log" || { cat "$work/bad.log"; fail "broken mpicc message"; }
grep -q "libpmix.so.2" "$work/bad.log" || fail "the linker error is not shown"
if [ -e "$work/bad/OpenFOAM-v2512" ]; then fail "OpenFOAM unpacked despite the broken MPI"; fi

# 4. job scripts
slurm="$root/tools/celfoam-slurm"
# the native route: inside the image the wrapper sets CELFOAM_HOST_CMD, which selects
# the Apptainer route; the Apptainer checks below set it themselves
unset CELFOAM_HOST_CMD
mkdir -p "$work/case" && cd "$work/case"
mkdir -p system && : > system/decomposeParDict
bash "$slurm" "$work/cf" -n 4 -o a.slurm > /dev/null
head -1 a.slurm | grep -qx '#!/bin/bash -l' || fail "job script is not a login shell"
grep -q "module reset" a.slurm || fail "no module reset"
[ "$(grep -n 'module reset' a.slurm | cut -d: -f1)" -lt "$(grep -n 'etc/celfoam.sh' a.slurm | cut -d: -f1)" ] \
    || fail "module reset comes after celfoam.sh"
grep -q '^mpirun -np "$SLURM_NTASKS" celFoam -parallel' a.slurm || fail "default launcher"
bash "$slurm" "$work/cf" -n 4 --no-reset -o b.slurm > /dev/null
if grep -q "module reset" b.slurm; then fail "--no-reset ignored"; fi
bash "$slurm" "$work/cf" -n 80 -N 2 --srun -o c.slurm > /dev/null
grep -q '^srun --mpi=pmix celFoam -parallel' c.slurm || fail "--srun is not srun --mpi=pmix"
bash "$slurm" "$work/cf" -n 4 --srun-mpi none -o d.slurm > /dev/null
grep -q '^srun celFoam -parallel' d.slurm || fail "--srun-mpi none"
# the reset really runs before the recorded modules are loaded. BASH_ENV cleared: Lmod
# sets it to its init script, which would replace this stand-in module function
eval "module() { echo \"module \$*\" >> '$work/case/calls'; }"
export -f module
SLURM_SUBMIT_DIR="$work/case" SLURM_NTASKS=1 SLURM_JOB_ID=1 SLURM_JOB_NODELIST=local \
    bash "$slurm" "$work/cf" -n 1 -o e.slurm -- true > /dev/null
SLURM_SUBMIT_DIR="$work/case" SLURM_NTASKS=1 SLURM_JOB_ID=1 SLURM_JOB_NODELIST=local BASH_ENV= \
    bash ./e.slurm > e.out 2>&1 || { cat e.out; fail "job script with module reset"; }
unset -f module
grep -qx "module reset" calls || fail "module reset not called in the job"
# submitted from inside another job: that job's sizes do not reach the command, those asked for do
inner() { SLURM_CPUS_PER_TASK=7 SLURM_TRES_PER_TASK=cpu:7 SLURM_MEM_PER_NODE=7 SLURM_SUBMIT_DIR="$work/case" \
    SLURM_NTASKS=1 SLURM_JOB_ID=1 SLURM_JOB_NODELIST=local bash ./h.slurm | grep -c "^SLURM_.*7$" || true; }
bash "$slurm" "$work/cf" -n 80 -N 2 --no-reset -o h.slurm -- env > /dev/null
[ "$(inner)" = 0 ] || fail "the job keeps SLURM_CPUS_PER_TASK, SLURM_TRES_PER_TASK or SLURM_MEM_PER_NODE of another job"
bash "$slurm" "$work/cf" -n 80 --no-reset --mem 7 --sbatch "--cpus-per-task=7" -o h.slurm -- env > /dev/null
[ "$(inner)" = 2 ] || fail "the job drops the sizes that it asks for itself"
# Apptainer route
# several nodes: the ssh launcher by default (decision 0154), srun on request, never
# a bare mpirun; --launch ssh is refused on the native route
CELFOAM_HOST_CMD=/x/celfoam bash "$slurm" "$work/cf" -n 80 -N 2 -o f.slurm > /dev/null
grep -q "^'/x/celfoam-mpirun-ssh' celFoam -parallel" f.slurm || fail "Apptainer 2-node default is not the ssh launcher"
grep -q "^'/x/celfoam' decomposePar" f.slurm || fail "Apptainer decomposePar line"
CELFOAM_HOST_CMD=/x/celfoam bash "$slurm" "$work/cf" -n 4 -o f1.slurm > /dev/null
grep -q "^'/x/celfoam' mpirun -np \"\$SLURM_NTASKS\" celFoam -parallel" f1.slurm || fail "Apptainer 1-node mpirun line"
if CELFOAM_HOST_CMD=/x/celfoam bash "$slurm" "$work/cf" -n 80 -N 2 --launch mpirun -o f2.slurm > f2.log 2>&1; then
    fail "Apptainer route on 2 nodes with a bare mpirun accepted"
fi
grep -q "needs --launch ssh" f2.log || fail "Apptainer multi-node message"
if bash "$slurm" "$work/cf" -n 80 -N 2 --launch ssh -o f3.slurm > f3.log 2>&1; then
    fail "--launch ssh accepted on the native route"
fi
CELFOAM_HOST_CMD=/x/celfoam bash "$slurm" "$work/cf" -n 80 -N 2 --launch srun -o f4.slurm > /dev/null
grep -q "^srun --mpi=pmix '/x/celfoam' celFoam -parallel" f4.slurm || fail "--launch srun line"
CELFOAM_HOST_CMD=/x/celfoam bash "$slurm" "$work/cf" -n 80 -N 2 --srun -o g.slurm > /dev/null
grep -q "^srun --mpi=pmix '/x/celfoam' celFoam -parallel" g.slurm || fail "Apptainer srun line"
if grep -q "module reset" g.slurm; then fail "module reset in the Apptainer route"; fi

# 5. the Apptainer wrapper and the srun variables (a stand-in apptainer prints them)
mkdir -p "$work/fakeapp"
cat > "$work/fakeapp/apptainer" <<'EOF'
#!/bin/sh
env | grep '^APPTAINERENV_' | sort
echo "args: $*"
EOF
chmod +x "$work/fakeapp/apptainer"
: > "$work/x.sif"
clean bash -c "export PATH='$work/fakeapp':\$PATH; '$root/install.sh' --apptainer --sif '$work/x.sif' \
    --prefix '$work/app' --no-link --no-test" > "$work/app.log" 2>&1 || { cat "$work/app.log"; fail "apptainer install"; }
wrap="$work/app/bin/celfoam"
test -x "$wrap" || fail "no wrapper"
clean env PATH="$work/fakeapp:/usr/bin:/bin" CEL_X=1 SLURM_JOB_ID=7 "$wrap" version > w1.log
grep -q "^APPTAINERENV_CEL_X=1" w1.log || fail "CEL_ variable not passed"
if grep -q "SLURM_JOB_ID" w1.log; then fail "SLURM variables passed outside an srun task"; fi
# a `celfoam` that is a link to another installation (the native route makes such a link)
# is replaced; the other installation keeps its own command and launcher
mkdir -p "$work/other/bin" "$work/both/bin"
for f in celfoam celfoam-mpirun-ssh; do
    echo "the other $f" > "$work/other/bin/$f"
    ln -s "$work/other/bin/$f" "$work/both/bin/$f"
done
clean bash -c "export PATH='$work/fakeapp':\$PATH; '$root/install.sh' --apptainer --sif '$work/x.sif' \
    --prefix '$work/both' --no-link --no-test" > "$work/both.log" 2>&1 || { cat "$work/both.log"; fail "second route"; }
for f in celfoam celfoam-mpirun-ssh; do
    grep -qx "the other $f" "$work/other/bin/$f" || fail "the Apptainer route wrote through a link into another installation ($f)"
    if [ -L "$work/both/bin/$f" ] || [ ! -x "$work/both/bin/$f" ]; then fail "$f of the Apptainer route is not a file of its own"; fi
done
clean env PATH="$work/fakeapp:/usr/bin:/bin" PMIX_RANK=3 PMIX_NAMESPACE=ns SLURM_JOB_ID=7 \
    "$wrap" celFoam -parallel > w2.log
grep -q "^APPTAINERENV_PMIX_RANK=3" w2.log || fail "PMIX_RANK not passed in an srun task"
grep -q "^APPTAINERENV_PMIX_NAMESPACE=ns" w2.log || fail "PMIX_NAMESPACE not passed"
grep -q "^APPTAINERENV_SLURM_JOB_ID=7" w2.log || fail "SLURM_JOB_ID not passed in an srun task"
grep -q "args: exec --cleanenv $work/x.sif /opt/celfoam/bin/celfoam celFoam -parallel" w2.log \
    || { cat w2.log; fail "wrapper command line"; }

# 6. the ssh launcher (decision 0154): installed next to the wrapper with the image
# filled in; its hostfile for the SLURM_TASKS_PER_NODE forms; its mpirun line (a
# stand-in wrapper prints it; no nodes are started here)
ssh_l="$work/app/bin/celfoam-mpirun-ssh"
test -x "$ssh_l" || fail "no celfoam-mpirun-ssh next to the wrapper"
grep -qF "sif=\"\${CELFOAM_SIF:-$work/x.sif}\"" "$ssh_l" || fail "launcher image path not filled in"
grep -qF "wrapper=\"\${CELFOAM_WRAPPER:-$wrap}\"" "$ssh_l" || fail "launcher wrapper path not filled in"
mkdir -p "$work/fakeslurm"
printf '#!/bin/sh\n# scontrol show hostnames LIST: a plain comma list here\necho "$3" | tr , "\\n"\n' \
    > "$work/fakeslurm/scontrol"
chmod +x "$work/fakeslurm/scontrol"
hf() { env PATH="$work/fakeslurm:$PATH" SLURM_JOB_NODELIST="$1" SLURM_TASKS_PER_NODE="$2" \
    "$ssh_l" --hostfile | tr '\n' ';'; }
[ "$(hf n1 4)" = "n1 slots=4;" ] || fail "hostfile for 4: $(hf n1 4)"
[ "$(hf n1,n2 '2(x2)')" = "n1 slots=2;n2 slots=2;" ] || fail "hostfile for 2(x2): $(hf n1,n2 '2(x2)')"
[ "$(hf n1,n2 5,1)" = "n1 slots=5;n2 slots=1;" ] || fail "hostfile for 5,1: $(hf n1,n2 5,1)"
[ "$(hf n1,n2,n3 '3(x2),2')" = "n1 slots=3;n2 slots=3;n3 slots=2;" ] \
    || fail "hostfile for 3(x2),2: $(hf n1,n2,n3 '3(x2),2')"
if env PATH="$work/fakeslurm:$PATH" SLURM_JOB_NODELIST=n1,n2 SLURM_TASKS_PER_NODE=4 \
    "$ssh_l" --hostfile > /dev/null 2>&1; then fail "mismatched node and task lists accepted"; fi
printf '#!/bin/sh\necho "wrap: $*"\ncat "$5"\n' > "$work/fakewrap"
chmod +x "$work/fakewrap"
env PATH="$work/fakeslurm:$PATH" SLURM_JOB_NODELIST=n1,n2 SLURM_TASKS_PER_NODE='2(x2)' SLURM_NTASKS=4 \
    CELFOAM_WRAPPER="$work/fakewrap" CELFOAM_SSH_CHECK=no CEL_NPROCS=4 CELFOAM_MPIRUN_ARGS="--mca x 1" \
    "$ssh_l" celFoam -parallel > l.out 2>&1 || { cat l.out; fail "launcher run"; }
grep -q "^wrap: mpirun -np 4 --hostfile /tmp/celfoam-hosts\.[A-Za-z0-9]* --map-by slot --mca plm rsh" l.out \
    || { cat l.out; fail "launcher mpirun line"; }
# other CEL_* variables of the calling shell may come between (also passed)
grep -q -- "--mca orte_launch_agent .* exec --cleanenv $work/x.sif orted --mca pml ucx -x " l.out \
    || { cat l.out; fail "launcher agent or pml"; }
grep -q -- " -x CEL_NPROCS .*--mca x 1 /opt/celfoam/bin/celfoam celFoam -parallel$" l.out \
    || { cat l.out; fail "launcher CEL_ variables or extra arguments"; }
grep -q "^n2 slots=2" l.out || { cat l.out; fail "launcher hostfile"; }
hostsUsed="$(sed -n 's/.*--hostfile \([^ ]*\).*/\1/p' l.out)"
[ -n "$hostsUsed" ] && [ ! -e "$hostsUsed" ] || fail "launcher left its hostfile $hostsUsed behind"
echo "cluster toolchain test: PASS"

