#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Check that every tutorial explains itself (WP TU.5).

The tutorials are the place where a new user, or another Claude agent, learns what
celFoam's settings do. This check keeps them readable:

1. Every entry of every tutorial input file is explained: a comment on its line, a
   comment on the line above it, or an explained block around it.
2. Every README has a section "What this case teaches" that links to
   tutorials/LESSONS.md, and every link of LESSONS.md and of the READMEs to a file
   or to a heading of LESSONS.md exists.
3. LESSONS.md names every tutorial.

Usage: tools/check_tutorial_comments.py [--list] [TUTORIALS_DIR]
       tools/check_tutorial_comments.py --case CASE_DIR ...
  --list   print every entry without an explanation, not only the count per file
  --case   check only the input files of these cases (written by the setup tool, say)
"""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OPEN, CLOSE = "({", ")}"


def dict_entries(text):
    """(line number, entry, explained) for every entry of an OpenFOAM dictionary.

    An entry is a keyword with a value or a block. Lines inside a list "( .. )" are the
    value of the entry that opens the list; blocks "{ .. }" hold entries of their own."""
    lines = text.split("\n")
    out = []
    stack = []            # (bracket, explained) of the open blocks and lists
    above = False         # the line above is a comment
    in_comment = False
    pending = None        # explained state of a keyword whose bracket comes on the next line
    for number, raw in enumerate(lines, 1):
        line = raw
        comment = False
        if in_comment:
            end = line.find("*/")
            if end < 0:
                above = True
                continue
            line, in_comment, comment = line[end + 2:], False, True
        line = re.sub(r"/\*.*?\*/", "", line)
        if "/*" in line:
            line, in_comment = line[:line.index("/*")], True
        if "//" in line:
            line, comment = line[:line.index("//")], True
        code = line.strip()
        if not code:
            above = comment or (above and in_comment)
            if comment:
                above = True
            continue
        if code.startswith("#include") or code.startswith("#calc"):
            above = False
            continue
        in_list = any(bracket == "(" for bracket, _ in stack)
        inherited = bool(stack) and stack[-1][1]
        explained = comment or above or inherited
        if code[0] in OPEN + CLOSE + ";":
            explained = pending if pending is not None else explained
        elif not in_list:
            out.append((number, code, explained))
        pending = None
        for char in code:
            if char in OPEN:
                stack.append((char, explained))
            elif char in CLOSE and stack:
                stack.pop()
        if not re.search(r"[;{}()]", code):
            pending = explained
        above = False
    return [(n, c, e) for n, c, e in out if not in_header(n, lines)]


def in_header(number, lines):
    """True inside the FoamFile { } block, which says nothing about the case."""
    start = next((i for i, l in enumerate(lines, 1) if l.strip().startswith("FoamFile")), 0)
    if not start:
        return False
    end = next((i for i, l in enumerate(lines, 1) if i > start and l.strip() == "}"), start)
    return start <= number <= end


def yaml_entries(text):
    """(line number, entry, explained) for every key of a setup tool input file."""
    out = []
    above = False
    blocks = []           # (indent, explained) of the open sections
    for number, raw in enumerate(text.split("\n"), 1):
        code = re.sub(r"(^|\s)#.*$", "", raw).rstrip()
        comment = re.search(r"(^|\s)#", raw) is not None
        if not code.strip():
            above = comment
            continue
        indent = len(code) - len(code.lstrip())
        while blocks and blocks[-1][0] >= indent:
            blocks.pop()
        explained = comment or above or (bool(blocks) and blocks[-1][1])
        body = code.strip()
        out.append((number, body, explained or (body.endswith(":") and not comment)))
        if body.endswith(":"):
            blocks.append((indent, comment or above))
        above = False
    return out


def input_files(case):
    """The input files of a tutorial, as committed (run results left out)."""
    found = []
    for pattern in ("constant/*", "system/*", "0.orig/*", "*.yaml"):
        for path in sorted(glob.glob(os.path.join(case, pattern))):
            if os.path.isfile(path) and not path.endswith(".json"):   # notes of the setup tool
                found.append(path)
    return found


def missing(path):
    text = open(path, encoding="utf-8").read()
    if os.path.basename(path) in ("fvSchemes", "fvSolution"):
        # OpenFOAM asks for these files; the solid step does not read them: one comment is enough
        body = text.partition("}")[2]
        return [] if re.search(r"(?m)^\s*//\s*\w", body) else [(1, "no comment")]
    rows = yaml_entries(text) if path.endswith(".yaml") else dict_entries(text)
    return [(n, code) for n, code, explained in rows if not explained]


def headings(path):
    """GitHub anchors of the headings of a Markdown file."""
    out = set()
    fence = False
    for line in open(path, encoding="utf-8"):
        if line.startswith("```"):
            fence = not fence
        if fence or not line.startswith("#"):
            continue
        text = re.sub(r"[`*]", "", line.lstrip("#").strip()).lower()
        out.add(re.sub(r"[^\w\- ]", "", text).replace(" ", "-"))
    return out


def bad_links(path):
    out = []
    text = re.sub(r"(?s)```.*?```", "", open(path, encoding="utf-8").read())
    for target in re.findall(r"\]\(([^)\s]+)\)", text):
        if re.match(r"[a-z]+:", target):
            continue
        name, _, anchor = target.partition("#")
        full = os.path.normpath(os.path.join(os.path.dirname(path), name)) if name else path
        if not os.path.exists(full):
            out.append(f"{target}: no such file")
        elif anchor and full.endswith(".md") and anchor not in headings(full):
            out.append(f"{target}: no such heading")
    return out


def check_files(case, root, verbose):
    """(files read, files with an entry without an explanation) of one case"""
    read = bad = 0
    for path in input_files(case):
        rows = missing(path)
        read += 1
        if rows:
            bad += 1
            print(f"FAIL  {os.path.relpath(path, root)}: {len(rows)} entries without an explanation")
            if verbose:
                for number, code in rows:
                    print(f"      {number}: {code}")
    return read, bad


def check_cases(cases):
    failures = 0
    for case in cases:
        read, bad = check_files(case, os.path.dirname(os.path.abspath(case)), True)
        if not read:
            sys.exit(f"no input files in {case}")
        failures += bad
        print(f"{os.path.basename(os.path.abspath(case))}: {read} input files, {bad} with problems")
    sys.exit(1 if failures else 0)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    verbose = "--list" in sys.argv
    if "--case" in sys.argv:
        check_cases(args)
    root = os.path.abspath(args[0]) if args else os.path.join(os.path.dirname(HERE), "tutorials")
    cases = sorted(os.path.dirname(p) for p in glob.glob(os.path.join(root, "*", "*", "Allrun")))
    if not cases:
        sys.exit(f"no tutorials in {root}")
    failures = 0
    entries = 0
    for case in cases:
        read, bad = check_files(case, root, verbose)
        entries += read
        failures += bad
    lessons = os.path.join(root, "LESSONS.md")
    if not os.path.exists(lessons):
        sys.exit("FAIL  tutorials/LESSONS.md is missing")
    text = open(lessons, encoding="utf-8").read()
    pages = [lessons, os.path.join(root, "README.md"), os.path.join(root, "CLAUDE.md")]
    for case in cases:
        name = os.path.relpath(case, root)
        readme = os.path.join(case, "README.md")
        pages.append(readme)
        section = re.search(r"(?ms)^## What this case teaches\n(.*?)(^## |\Z)",
                            open(readme, encoding="utf-8").read())
        if not section or "LESSONS.md" not in section.group(1):
            failures += 1
            print(f"FAIL  {name}/README.md: no section 'What this case teaches' with a link to LESSONS.md")
        if os.path.basename(case) not in text:
            failures += 1
            print(f"FAIL  LESSONS.md does not name {name}")
    for page in pages:
        for problem in bad_links(page):
            failures += 1
            print(f"FAIL  {os.path.relpath(page, root)}: link {problem}")
    print(f"{len(cases)} tutorials, {entries} input files: "
          + ("ALL PASS" if not failures else f"{failures} problems"))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
