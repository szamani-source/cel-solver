#!/usr/bin/env python3
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""calibdata: read and check the measured curves of docs/spec/calibration-data (CAL.2, decision 0222).

    python3 tools/celcalib/calibdata.py            check every dataset, print one line per dataset
    python3 tools/celcalib/calibdata.py --list     also list every curve

In Python:

    import calibdata
    ds = calibdata.load_all()                      # {name: Dataset}
    c = ds["moya2024-wheat"].curves["directShear_m7.5_n300_r2"]
    c.header["normal"], c.column("shearStress")

Python standard library only (the calibration engine and the tests must run on a bare cluster Python 3.9).
The format is in docs/spec/calibration-data/README.md; this file is its reference reader.
"""
import argparse
import csv
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "docs", "spec", "calibration-data")

TESTS = ("oedometer", "isotropic", "triaxialCompression", "triaxialExtension", "simpleShear", "directShear",
         "shearCell", "wallShear", "unconfined", "heap", "chute", "discharge", "pressureDrop", "bedConductivity")
REQUIRED = ("test", "source", "control", "accuracy", "units")
SOURCE_KEYS = ("dataset", "material", "reference", "licence", "retrieved", "files")
# conditions a test cannot be read without (stress in Pa, compression negative)
CONDITIONS = {"oedometer": (), "triaxialCompression": ("confining",), "triaxialExtension": ("confining",),
              "directShear": ("normal",), "simpleShear": ("normal",), "shearCell": ("normal",)}
# columns that hold a stress: compression is negative in these (celFoam convention)
COMPRESSIVE = {"axialStress": "oedometer", "deviator": "triaxialCompression"}


class FormatError(Exception):
    pass


# ------------------------------------------------------------------------------------------ source.yaml

def _scalar(text):
    t = text.strip()
    if len(t) >= 2 and t[0] == t[-1] and t[0] in "\"'":
        return t[1:-1]
    try:
        return float(t) if any(ch in t for ch in ".eE") else int(t)
    except ValueError:
        return t


def read_yaml(path):
    """The small part of YAML that source.yaml uses: nested mappings by indent, lists of mappings or
    scalars ("- "), scalars, '#' comments on their own line, and folded scalars ('>' then indented lines)."""
    lines = []
    for raw in open(path):
        s = raw.rstrip("\n")
        if not s.strip() or s.lstrip().startswith("#"):
            continue
        if "\t" in s[:len(s) - len(s.lstrip())]:
            raise FormatError("%s: tab in indentation" % path)
        lines.append((len(s) - len(s.lstrip(" ")), s.strip()))
    pos = [0]

    def block(indent):
        if pos[0] >= len(lines):
            return None
        if lines[pos[0]][1].startswith("- "):
            return seq(lines[pos[0]][0])
        return mapping(indent)

    def folded(indent):
        parts = []
        while pos[0] < len(lines) and lines[pos[0]][0] > indent:
            parts.append(lines[pos[0]][1]); pos[0] += 1
        return " ".join(parts)

    def entry(text, indent, out):
        if ":" not in text:
            raise FormatError("%s: expected 'key: value', got %r" % (path, text))
        k, v = text.split(":", 1)
        k, v = k.strip(), v.strip()
        if v == ">":
            out[k] = folded(indent)
        elif v == "":
            nxt = lines[pos[0]][0] if pos[0] < len(lines) else -1
            out[k] = block(nxt) if nxt > indent else None
        else:
            out[k] = _scalar(v)

    def mapping(indent):
        out = {}
        while pos[0] < len(lines) and lines[pos[0]][0] == indent and not lines[pos[0]][1].startswith("- "):
            text = lines[pos[0]][1]; pos[0] += 1
            entry(text, indent, out)
        return out

    def seq(indent):
        out = []
        while pos[0] < len(lines) and lines[pos[0]][0] == indent and lines[pos[0]][1].startswith("- "):
            text = lines[pos[0]][1][2:].strip(); pos[0] += 1
            if text == ">":
                out.append(folded(indent))
            elif ":" in text and not text.startswith(("'", '"')):
                item = {}
                entry(text, indent + 2, item)
                while pos[0] < len(lines) and lines[pos[0]][0] == indent + 2 \
                        and not lines[pos[0]][1].startswith("- "):
                    t2 = lines[pos[0]][1]; pos[0] += 1
                    entry(t2, indent + 2, item)
                out.append(item)
            else:
                out.append(_scalar(text))
        return out

    result = mapping(0)
    if pos[0] != len(lines):
        raise FormatError("%s: cannot read line %r" % (path, lines[pos[0]][1]))
    return result


# ------------------------------------------------------------------------------------------ curves

class Curve:
    def __init__(self, path):
        self.path = path
        self.name = os.path.splitext(os.path.basename(path))[0]
        self.header, body = {}, []
        for line in open(path):
            if line.startswith("#"):
                if ":" not in line:
                    raise FormatError("%s: header line without ':': %r" % (path, line))
                k, v = line[1:].split(":", 1)
                self.header[k.strip()] = _scalar(v)
            elif line.strip():
                body.append(line)
        rows = list(csv.reader(body))
        if not rows:
            raise FormatError("%s: no column row" % path)
        self.columns = [c.strip() for c in rows[0]]
        self.rows = []
        for r in rows[1:]:
            if len(r) != len(self.columns):
                raise FormatError("%s: row %r has %d values for %d columns" % (path, r, len(r), len(self.columns)))
            self.rows.append([_scalar(x) for x in r])

    def column(self, name):
        i = self.columns.index(name)
        return [r[i] for r in self.rows]

    def check(self):
        h = self.header
        for k in REQUIRED:
            if k not in h or h[k] in ("", None):
                raise FormatError("%s: header key '%s' missing" % (self.path, k))
        if h["test"] not in TESTS:
            raise FormatError("%s: unknown test '%s'" % (self.path, h["test"]))
        for k in CONDITIONS.get(h["test"], ()):
            if not isinstance(h.get(k), (int, float)) or h[k] >= 0:
                raise FormatError("%s: condition '%s' must be a negative stress in Pa" % (self.path, k))
        if self.columns[0] != h["control"]:
            raise FormatError("%s: first column must be the control '%s'" % (self.path, h["control"]))
        if len(self.rows) < 2:
            raise FormatError("%s: fewer than 2 points" % self.path)
        for j, c in enumerate(self.columns):
            vals = [r[j] for r in self.rows]
            if c in ("gate",):
                continue
            if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in vals):
                raise FormatError("%s: column %s has a value that is not a number" % (self.path, c))
            if c in COMPRESSIVE and COMPRESSIVE[c] == h["test"] and max(vals) > 0:
                raise FormatError("%s: %s must be negative or zero (compression negative)" % (self.path, c))
            if c.startswith("s_") and (c[2:] not in self.columns or min(vals) < 0):
                raise FormatError("%s: scatter column %s needs column %s and values >= 0" % (self.path, c, c[2:]))
        if h.get("digitised") == "yes" and "accuracy" not in h:
            raise FormatError("%s: a digitised curve must state its accuracy" % self.path)
        return self


class Dataset:
    def __init__(self, folder):
        self.folder = folder
        self.name = os.path.basename(folder.rstrip("/"))
        path = os.path.join(folder, "source.yaml")
        if not os.path.isfile(path):
            raise FormatError("%s: no source.yaml" % folder)
        self.source = read_yaml(path)
        self.curves, self.checks = {}, {}
        for f in sorted(os.listdir(folder)):
            if f.endswith(".csv"):
                c = Curve(os.path.join(folder, f)).check()
                self.curves[c.name] = c
        sub = os.path.join(folder, "checks")
        if os.path.isdir(sub):
            for f in sorted(os.listdir(sub)):
                if f.endswith(".csv"):
                    c = Curve(os.path.join(sub, f)).check()
                    self.checks[c.name] = c

    def check(self):
        s = self.source
        for k in SOURCE_KEYS:
            if not s.get(k):
                raise FormatError("%s/source.yaml: key '%s' missing" % (self.name, k))
        if s["dataset"] != self.name:
            raise FormatError("%s/source.yaml: dataset '%s' is not the folder name" % (self.name, s["dataset"]))
        if not (s.get("doi") or s.get("url")):
            raise FormatError("%s/source.yaml: give a doi or a url" % self.name)
        listed = {}
        for item in s["files"]:
            if not isinstance(item, dict) or not all(item.get(k) for k in ("pattern", "source", "how")):
                raise FormatError("%s/source.yaml: every files entry needs pattern, source and how" % self.name)
            listed[item["pattern"]] = 0
        import fnmatch
        for c in list(self.curves.values()) + list(self.checks.values()):
            rel = os.path.relpath(c.path, self.folder)
            hits = [p for p in listed if fnmatch.fnmatch(rel, p)]
            if not hits:
                raise FormatError("%s: %s is not described in source.yaml files" % (self.name, rel))
            listed[hits[0]] += 1
            chk = c.header.get("checked")
            if chk and not os.path.isfile(os.path.join(self.folder, chk)):
                raise FormatError("%s: checked file %s of %s is missing" % (self.name, chk, rel))
        empty = [p for p, n in listed.items() if n == 0]
        if empty:
            raise FormatError("%s/source.yaml: no file matches %s" % (self.name, ", ".join(empty)))
        return self


def load(name, data=DATA):
    return Dataset(os.path.join(data, name)).check()


def load_all(data=DATA):
    return {d: load(d, data) for d in sorted(os.listdir(data)) if os.path.isdir(os.path.join(data, d))}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--data", default=DATA)
    a = ap.parse_args()
    for name, ds in load_all(a.data).items():
        tests = sorted({c.header["test"] for c in ds.curves.values()})
        print("%-26s %3d curves (%s)%s" % (name, len(ds.curves), ", ".join(tests),
                                           ", %d check copies" % len(ds.checks) if ds.checks else ""))
        if a.list:
            for c in ds.curves.values():
                print("    %-36s %3d points  %s" % (c.name, len(c.rows), c.header["source"]))


if __name__ == "__main__":
    main()
