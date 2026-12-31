# Author: Sia Zamani, first version 2026-12-26, celFoam 2.4.0 of 2026-12-31
"""Every Python file of celFoam must run with Python 3.9, the python3 of Rocky and RHEL 9 clusters.

    python3 tools/check_python_version.py            # exit code 1 and a list if one does not

The files are parsed as Python 3.9. A newer Python still accepts one thing that 3.9 to 3.11 refuse:
inside the braces of an f-string, the quote of the string itself, a backslash or a comment (PEP 701).
Those are looked for in the tokens. celFoam 2.2.3 had such a line in the setup tool, which then did
not start with these versions.

In an installed celFoam the folders that install.sh puts beside the source are left alone: numpy and the
other packages there are the ones made for the Python of that machine (decision 0217).
"""
import ast
import glob
import io
import os
import sys
import tokenize

from author_stamp import INSTALLED

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def quote(text):
    t = text.lstrip("rRbBfFuU")
    return t[:3] if t[:3] in ('"""', "'''") else t[:1]


def new_fstrings(src):
    """Lines with an f-string that Python before 3.12 cannot read (empty when run with those)."""
    if not hasattr(tokenize, "FSTRING_START"):
        return []
    bad, stack = [], []
    for t in tokenize.generate_tokens(io.StringIO(src).readline):
        if t.type == tokenize.FSTRING_START:
            if quote(t.string) in stack:
                bad.append(t.start[0])
            stack.append(quote(t.string))
        elif t.type == tokenize.FSTRING_END:
            stack.pop()
        elif stack and t.type == tokenize.COMMENT:
            bad.append(t.start[0])
        elif stack and t.type == tokenize.STRING and (quote(t.string) in stack or "\\" in t.string):
            bad.append(t.start[0])
    return sorted(set(bad))


def problems(path):
    src = open(path, encoding="utf-8").read()
    try:
        ast.parse(src, feature_version=(3, 9))
    except SyntaxError as e:
        return [f"line {e.lineno}: {e.msg}"]
    return [f"line {n}: f-string that needs Python 3.12" for n in new_fstrings(src)]


def main(root=ROOT):
    files = glob.glob(f"{root}/**/*.py", recursive=True)
    top = [os.path.relpath(f, root).split(os.sep)[0] for f in files]
    files = [f for f, t in zip(files, top) if t not in INSTALLED and not t.startswith("OpenFOAM-")]
    files += [f"{root}/tools/{n}" for n in ("celSetup", "celCheck") if os.path.exists(f"{root}/tools/{n}")]
    bad = 0
    for f in sorted(files):
        for p in problems(f):
            print(f"{os.path.relpath(f, root)}: {p}")
            bad += 1
    print(f"{len(files)} Python files: " + (f"{bad} lines FAIL" if bad else "all run with Python 3.9"))
    return 1 if bad or not files else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
