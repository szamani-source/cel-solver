#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-28
#
# WP L.13 (decision 0174): `celfoam test --all` checks every capability of an installation.
# 1. Every check it lists is a script of this suite. 2. It runs a check and ends with ALL PASS.
# 3. A check that fails is named with its log, and the exit code is 1; an MPI bus error is explained, a
# part left out is shown. 4. No check of the
# list is left out. 5. An unknown word is refused. 6. In an installation (its programs and libraries
# in platforms/, none in the user's OpenFOAM folder, no write permission) a check that builds and links
# its own program works, and nothing in the installation changes. The checks themselves are part of
# this suite. About a minute.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
tool="$root/tools/celfoam-test-all"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fail=0
ok() { if [ "$1" = 0 ]; then echo "  $2: PASS"; else echo "  $2: FAIL"; fail=1; fi; }

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

missing=0; n=0
while read -r script; do
    n=$((n + 1))
    [ -f "$root/$script" ] || { echo "  missing: $script"; missing=1; }
done < <("$tool" "$root" -l | sed 's/.* \(tests\/.*\)/\1/')
[ "$n" -ge 25 ] || missing=1
ok $missing "1 the $n checks exist"

"$tool" "$root" -j 1 -o "$work/a" drag_laws > "$work/a.out" 2>&1 \
    && grep -q "^PASS  gas: drag laws" "$work/a.out" && grep -q "ALL PASS (1 " "$work/a.out" \
    && [ -s "$work/a/drag_laws.log" ]
ok $? "2 one check runs"

# an installation with a broken check
mkdir -p "$work/p/tests" "$work/p/addons"
cp "$root/VERSION" "$work/p/"
ln -s "$root/tests/void" "$work/p/tests/void"
printf 'echo "the reason"\nexit 1\n' > "$work/p/tests/test_drag_laws.sh"
"$tool" "$work/p" -j 1 -o "$work/b" drag_laws > "$work/b.out" 2>&1
[ $? = 1 ] && grep -q "^FAIL  gas: drag laws" "$work/b.out" && grep -q "the reason" "$work/b.out" \
    && grep -q "1 of 1 FAILED" "$work/b.out" && grep -q "$work/b/drag_laws.log" "$work/b.out"
ok $? "3 a failing check is named"

# MPI without room for its messages dies of a bus error, which names no cause (docker gives 64 MB)
printf 'echo "mpirun noticed that process rank 1 exited on signal 7 (Bus error)."\nexit 1\n' \
    > "$work/p/tests/test_drag_laws.sh"
"$tool" "$work/p" -j 1 -o "$work/f" drag_laws > "$work/f.out" 2>&1
[ $? = 1 ] && grep -q "/dev/shm" "$work/f.out" && ! grep -q "/dev/shm" "$work/b.out"
ok $? "3 a bus error is explained"

# a part that a check leaves out on this machine is shown, although the check passes
printf 'echo "SKIPPED: no Gmsh here"\n' > "$work/p/tests/test_drag_laws.sh"
"$tool" "$work/p" -j 1 -o "$work/g" drag_laws > "$work/g.out" 2>&1
[ $? = 0 ] && grep -q "^ *SKIPPED: no Gmsh here" "$work/g.out" && grep -q "ALL PASS (1 " "$work/g.out"
ok $? "3 a part left out is shown"

# a check that reads its input (mpirun does) must not swallow the rest of the list
gas=0
while read -r script; do
    printf 'cat > /dev/null\n' > "$work/p/$script"
    gas=$((gas + 1))
done < <("$tool" "$root" -l | sed -n '/^gas:/s/.* \(tests\/.*\)/\1/p')
"$tool" "$work/p" -j 1 -o "$work/d" gas: > "$work/d.out" 2>&1
[ $? = 0 ] && [ "$gas" -ge 5 ] && [ "$(grep -c "^PASS  gas:" "$work/d.out")" = "$gas" ] \
    && grep -q "ALL PASS ($gas " "$work/d.out"
ok $? "4 every check of the list runs"

"$tool" "$root" -o "$work/c" nosuchword > "$work/c.out" 2>&1
[ $? = 2 ] && grep -q "no check holds" "$work/c.out"
ok $? "5 an unknown word is refused"

mkdir -p "$work/i/platforms"
(cd "$root" && tar -cf - --exclude=.git --exclude='*/Make/linux64*' --exclude=docs .) | tar -xf - -C "$work/i"
cp -r "$FOAM_USER_APPBIN" "$work/i/platforms/bin"
cp -r "$FOAM_USER_LIBBIN" "$work/i/platforms/lib"
chmod -R a-w "$work/i"
(cd "$work/i" && find . -type f -exec cksum {} + | sort) > "$work/before"
run="env FOAM_USER_APPBIN=$work/none/bin FOAM_USER_LIBBIN=$work/none/lib"
PATH="$work/i/platforms/bin:$(echo "$PATH" | tr ':' '\n' | grep -vxF "$FOAM_USER_APPBIN" | paste -sd:)" \
LD_LIBRARY_PATH="$work/i/platforms/lib:$(echo "$LD_LIBRARY_PATH" | tr ':' '\n' | grep -vxF "$FOAM_USER_LIBBIN" | paste -sd:)" \
    $run "$work/i/tools/celfoam-test-all" "$work/i" -j 1 -o "$work/e" "through an outlet" > "$work/e.out" 2>&1 \
    && grep -q "ALL PASS (1 " "$work/e.out" || { tail -5 "$work/e.out"; false; }
ok $? "6 a check of an installation that is read-only"
(cd "$work/i" && find . -type f -exec cksum {} + | sort) | cmp -s - "$work/before"
ok $? "6 the installation is unchanged"
chmod -R u+w "$work/i"

if [ "$fail" -eq 0 ]; then echo "capability check: PASS"; else echo "capability check: FAILED"; fi
exit $fail
