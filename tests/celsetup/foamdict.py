# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""A small reader for OpenFOAM dictionaries (tests only): nested dicts of
'key value;' entries, comments and the FoamFile header dropped. Values are
strings with single spaces; numbers compare as floats in same()."""
import re

TOKEN = re.compile(r'"[^"]*"|[{};]|[^\s{};]+')


def parse(text):
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    text = re.sub(r"//[^\n]*", " ", text)
    toks = TOKEN.findall(text)
    pos = 0

    def block():
        nonlocal pos
        d = {}
        while pos < len(toks):
            t = toks[pos]
            if t == "}":
                pos += 1
                return d
            if t == ";":
                pos += 1
                continue
            key = t
            pos += 1
            if pos < len(toks) and toks[pos] == "{":
                pos += 1
                d[key] = block()
                continue
            vals = []
            depth = 0
            while pos < len(toks) and not (toks[pos] == ";" and depth == 0):
                depth += toks[pos].count("(") - toks[pos].count(")")
                vals.append(toks[pos])
                pos += 1
            pos += 1
            d[key] = " ".join(vals)
        return d
    d = block()
    d.pop("FoamFile", None)
    return d


def read(path):
    with open(path) as f:
        return parse(f.read())


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def same(a, b, rtol=1e-6):
    x, y = num(a), num(b)
    if x is not None and y is not None:
        return abs(x - y) <= rtol * max(abs(x), abs(y), 1e-30)
    norm = lambda s: re.sub(r"\s+", " ", re.sub(r"\(\s*", "(", re.sub(r"\s*\)", ")", str(s))))  # noqa: E731
    if norm(a) == norm(b):
        return True
    # lists of numbers, e.g. table ((0 0) (0.28 0.048))
    na = re.findall(r"[-+0-9.eE]+|[A-Za-z]+", str(a))
    nb = re.findall(r"[-+0-9.eE]+|[A-Za-z]+", str(b))
    return len(na) == len(nb) and all(same(p, q) if num(p) is not None else p == q
                                      for p, q in zip(na, nb))


def diff(ref, got, prefix=""):
    """Entries of ref missing or different in got: list of (path, ref, got)."""
    out = []
    for k, v in ref.items():
        p = prefix + k
        if isinstance(v, dict):
            g = got.get(k) if isinstance(got, dict) else None
            if not isinstance(g, dict):
                out.append((p, "{...}", g))
            else:
                out += diff(v, g, p + ".")
        elif not isinstance(got, dict) or k not in got:
            out.append((p, v, None))
        elif not same(v, got[k]):
            out.append((p, v, got[k]))
    return out
