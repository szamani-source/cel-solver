#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.4.0 of 2026-12-31
#
# Decision 0196: every code file names its author and carries its dates, and so does the log of a run.
# 1. The line stands at the head of every code file, with the version and date of CITATION.cff.
# 2. CITATION.cff and VERSION agree. 3. In a small repository: the line goes behind the #! of a script
# and into the header of a C++ file, a renamed file keeps its first date, a second pass changes
# nothing, a new version changes the version only, and a file without the line is found.
# 4. celFoam prints version, date and author. A few seconds. Only part 3 needs git.
# 5. In an installed celFoam the packages, the add-ons and the OpenFOAM beside the source are left alone.
set -u
haveGit=yes; command -v git > /dev/null || haveGit=no
# an installed celFoam may stand on a machine without git: part 3, which dates files by their history, is
# then left out. The automatic tests must have git, so there its absence is a failure.
[ "$haveGit" = yes ] || [ -z "${CI:-}" ] || { echo "author stamp: FAILED, the automatic tests need git (part 3)"; exit 1; }
root="$(cd "$(dirname "$0")/.." && pwd)"
stamp="$root/tools/author_stamp.py"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fail=0
ok() { if [ "$1" = 0 ]; then echo "  $2: PASS"; else echo "  $2: FAIL"; fail=1; fi; }

python3 "$stamp" --check | tail -n 20; ok "${PIPESTATUS[0]}" "1 every code file"
grep -qx "version: $(cat "$root/VERSION")" "$root/CITATION.cff"; ok $? "2 CITATION.cff has the version of VERSION"

i="$work/i"; mkdir -p "$i"/{src/python,python/PIL,addons/x/src,OpenFOAM-v2512/src,bin,etc,platforms}
cp "$root/CITATION.cff" "$i"
head -2 "$root/tests/run_tests.sh" > "$i/src/python/ours.sh"
for f in python/PIL/a.py addons/x/src/b.C OpenFOAM-v2512/src/c.H bin/celfoam etc/celfoam.sh platforms/d.sh; do
    printf '#!/bin/bash\n' > "$i/$f"
done
python3 "$stamp" --root "$i" --check | grep -q "in 1 of 1 code files"; ok $? "5 an installed celFoam"
printf 'echo no line\n' > "$i/src/python/ours.sh"
! python3 "$stamp" --root "$i" --check > /dev/null; ok $? "5 its own files are still checked"

if [ "$haveGit" = yes ]; then
r="$work/r"; mkdir -p "$r/sub"; cd "$r" || exit 1
git init -q . && git config user.name t && git config user.email t@example.org && git config commit.gpgsign false
sed "s/^version:.*/version: 9.1.0/; s/^date-released:.*/date-released: 2030-01-02/" "$root/CITATION.cff" > CITATION.cff
printf '#!/bin/bash\n# what it does\necho hello\n' > old.sh; chmod +x old.sh
printf '"""A module"""\nprint(__doc__)\n' > sub/a.py
printf '/*-----*\\\nClass\n    x\n\\*-----*/\n' > x.H
git add -A
GIT_AUTHOR_DATE="2029-05-06T12:00:00" GIT_COMMITTER_DATE="2029-05-06T12:00:00" git commit -qm one
git mv old.sh sub/new
GIT_AUTHOR_DATE="2029-07-08T12:00:00" GIT_COMMITTER_DATE="2029-07-08T12:00:00" git commit -qm two
python3 "$stamp" --root "$r" > /dev/null
line="Sia Zamani, first version 2029-05-06, celFoam 9.1.0 of 2030-01-02"
[ "$(sed -n 1p sub/new)" = '#!/bin/bash' ] && [ "$(sed -n 2p sub/new)" = "# Author: $line" ] && [ -x sub/new ] \
    && [ "$(./sub/new)" = hello ]; ok $? "3 a renamed script"
[ "$(python3 sub/a.py)" = "A module" ] && grep -qx "# Author: $line" sub/a.py; ok $? "3 a Python file"
[ "$(sed -n 2,3p x.H | tr -d '\n')" = "Author    $line" ]; ok $? "3 a C++ header"
git add -A; git commit -qm three
python3 "$stamp" --root "$r" > /dev/null; git diff --quiet; ok $? "3 a second pass changes nothing"
python3 "$stamp" --root "$r" --date 2030-03-04 > /dev/null
grep -q "first version 2029-05-06, celFoam 9.1.0 of 2030-03-04" x.H && python3 "$stamp" --root "$r" --check > /dev/null
ok $? "3 a new date"
printf 'echo no line\n' > sub/b.sh
python3 "$stamp" --root "$r" --check > out; [ $? = 1 ] && grep -q "sub/b.sh: no author line" out
ok $? "3 a file without the line is found"
else
    echo "  SKIPPED: no git on this machine, part 3 (dates from the history of a repository) is not checked here"
fi

if command -v celFoam > /dev/null; then
    cp -r "$root/tutorials/solid/smokeBox" "$work/smokeBox"; cd "$work/smokeBox" || exit 1
    blockMesh > log.blockMesh 2>&1; celFoam > log.celFoam 2>&1
    want="$(awk '/^version:/ {v = $2} /^date-released:/ {print "celFoam " v " (" $2 "), author: Sia Zamani"}' "$root/CITATION.cff")"
    grep -qxF "$want" log.celFoam; ok $? "4 the log names version, date and author"
fi

if [ "$fail" -eq 0 ]; then echo "author stamp: PASS"; else echo "author stamp: FAILED"; fi
exit $fail
