#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.4.0 of 2026-12-31
"""author_stamp: the author and the dates at the head of every code file (decision 0196).

    tools/author_stamp.py            write or renew the line in every code file
    tools/author_stamp.py --check    change nothing; list the files where it is missing or old

    options: --date YYYY-MM-DD   the date of this version (goes into CITATION.cff as well)
             --root DIR          another repository with a CITATION.cff (an add-on)

The line reads

    Author: NAME, first version 2026-11-19, celFoam 2.3.0 of 2026-12-29

Name, version and date of the version come from CITATION.cff. The first date is the day the file was
added to git; a renamed file keeps it. A file git does not know yet gets today's date. Code files are
C++ (.C, .H), Python, shell, JavaScript and CSS, with or without an ending; third-party files are
left alone, and so are the input files of the tutorials.
"""
import argparse
import datetime
import os
import re
import subprocess
import sys

THIRD_PARTY = ("docs/manual/assets/katex/",)
# what install.sh puts beside the source in an installed celFoam: other people's packages, add-ons (they have
# a line and a version of their own) and generated files
INSTALLED = ("python", "addons", "bin", "etc", "platforms", "thirdparty")
C, HASH, SLASH, CSS = "c", "#", "//", "css"
KIND = {".C": C, ".H": C, ".py": HASH, ".sh": HASH, ".js": SLASH, ".css": CSS}
# pages that name the author with "NAME, version 2.3.0 of 2026-12-29"
PAGES = ("README.md", "docs/manual/index.html", "docs/release-notes/v{version}.md")
HEAD = 1200                                        # characters in which the line of a code file must stand
VERSION_HEADER = "src/celEulerian/eulerianSolid/celVersion.H"


def git(root, *args):
    # a container often runs as another user than the one who owns the checkout: git asks to be told
    return subprocess.run(["git", "-c", "safe.directory=*", "-C", root, *args],
                          check=True, capture_output=True, text=True).stdout


def citation(root):
    s = open(f"{root}/CITATION.cff").read()

    def entry(key):
        return re.search(rf"^[\s-]*{key}:\s*\"?([^\"\n]+)\"?\s*$", s, re.M)[1]
    return dict(name=f"{entry('given-names')} {entry('family-names')}", version=entry("version"),
                date=entry("date-released"), code=entry("title").split(":")[0])


def all_files(root):
    if os.path.exists(f"{root}/.git"):
        return git(root, "ls-files", "--cached", "--others", "--exclude-standard").splitlines()
    out = []                                       # an unpacked release, perhaps built or installed
    for d, folders, names in os.walk(root):
        if d == root:
            folders[:] = [x for x in folders if x not in INSTALLED and not x.startswith("OpenFOAM-")]
        folders[:] = [x for x in folders if x not in ("lnInclude", "__pycache__")
                      and not x.startswith("linux64")]
        out += [os.path.relpath(f"{d}/{n}", root) for n in names]
    return sorted(out)


def code_files(root):
    out = []
    for f in all_files(root):
        path = f"{root}/{f}"
        if f.startswith(THIRD_PARTY) or os.path.islink(path) or not os.path.isfile(path):
            continue
        kind = KIND.get(os.path.splitext(f)[1])
        if kind is None and "." not in os.path.basename(f):
            with open(path, "rb") as h:
                kind = HASH if h.read(2) == b"#!" else None
        if kind and os.path.getsize(path):
            out.append((f, kind))
    return out


def first_dates(root):
    """Day on which each file, under whatever name, was added"""
    born, day = {}, None
    log = git(root, "log", "--reverse", "-M", "--name-status", "--format=@%as")
    for line in log.splitlines():
        if line.startswith("@"):
            day = line[1:]
        elif line:
            what, *names = line.split("\t")
            if what[0] == "R":
                born[names[1]] = min(born.get(names[0], day), born.get(names[1], day))
            else:
                born.setdefault(names[0], day)
    return born


def stamped(text, kind, line, pattern):
    """The text with the line in its place"""
    if pattern.search(text[:HEAD]):
        return pattern.sub(line, text, count=1)
    if kind == C and text.startswith("/*-"):
        first, rest = text.split("\n", 1)
        return f"{first}\nAuthor\n    {line}\n\n{rest}"
    if kind == HASH:
        first, rest = text.split("\n", 1) if text.startswith("#!") else ("", text)
        gap = "#\n" if rest.startswith("#") else ""
        return (first + "\n" if first else "") + f"# Author: {line}\n{gap}{rest}"
    start, end = ("/* ", " */") if kind == CSS else ("// ", "")
    return f"{start}Author: {line}{end}\n{text}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--check", action="store_true")
    p.add_argument("--date")
    p.add_argument("--root", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    a = p.parse_args()
    if a.date and not a.check:
        datetime.date.fromisoformat(a.date)
        s = open(f"{a.root}/CITATION.cff").read()
        open(f"{a.root}/CITATION.cff", "w").write(re.sub(r"(?m)^(date-released:).*", rf"\1 {a.date}", s))
    c = citation(a.root)
    pattern = re.compile(rf"{re.escape(c['name'])}, first version (\d{{4}}-\d\d-\d\d), "
                         rf"{re.escape(c['code'])} (\S+) of (\d{{4}}-\d\d-\d\d)")
    page = re.compile(rf"{re.escape(c['name'])}, version (\S+) of (\d{{4}}-\d\d-\d\d)")
    pages = [f for f in (x.format(**c) for x in PAGES) if os.path.isfile(f"{a.root}/{f}")]
    files, bad = code_files(a.root), []
    log = f"{a.root}/CHANGELOG.md"                 # its heading "## 2.3.0 (2026-12-29)"
    heading = re.compile(rf"(?m)^## {re.escape(c['version'])} \((\S+)\)")
    if a.check:
        for f, _ in files:
            m = pattern.search(open(f"{a.root}/{f}", errors="replace").read(HEAD))
            if not m:
                bad.append(f"{f}: no author line")
            elif m.groups()[1:] != (c["version"], c["date"]):
                bad.append(f"{f}: of {m[2]}, {m[3]}")
        missing = len(bad)
        for f in pages:
            if page.findall(open(f"{a.root}/{f}").read()) != [(c["version"], c["date"])]:
                bad.append(f"{f}: not the author with this version and date, once")
        if os.path.isfile(log) and heading.findall(open(log).read()) != [c["date"]]:
            bad.append(f"CHANGELOG.md: no heading '## {c['version']} ({c['date']})'")
        for b in bad:
            print(b)
        if not bad and pages:
            print("same version and date in", ", ".join(pages))
        print(f"author line in {len(files) - missing} of {len(files)} code files "
              f"({c['name']}, {c['code']} {c['version']} of {c['date']}): {'FAIL' if bad else 'PASS'}")
        sys.exit(bool(bad))

    header = f"{a.root}/{VERSION_HEADER}"
    if os.path.isfile(header):
        s = open(header).read()
        for key in ("version", "date", "name"):
            s = re.sub(rf'(celFoam{key.capitalize()} *=\s*)"[^"]*"', rf'\1"{c[key]}"', s)
        open(header, "w").write(s)
    born, today, n = first_dates(a.root), datetime.date.today().isoformat(), 0
    for f, kind in files:
        path = f"{a.root}/{f}"
        text = open(path).read()
        m = pattern.search(text[:HEAD])
        first = m[1] if m else born.get(f, today)
        new = stamped(text, kind, f"{c['name']}, first version {first}, {c['code']} {c['version']} of {c['date']}",
                      pattern)
        if new != text:
            with open(path, "w") as h:             # keeps the permissions
                h.write(new)
            n += 1
    for f in pages:
        text = open(f"{a.root}/{f}").read()
        open(f"{a.root}/{f}", "w").write(
            page.sub(f"{c['name']}, version {c['version']} of {c['date']}", text))
    if os.path.isfile(log):
        text = open(log).read()
        open(log, "w").write(heading.sub(f"## {c['version']} ({c['date']})", text))
    print(f"{n} of {len(files)} files written")


if __name__ == "__main__":
    main()
