# Author: Sia Zamani, first version 2026-12-28, celFoam 2.4.0 of 2026-12-31
"""The wall rules of decisions 0167 and 0168 (stress lines at STL walls,
stress exchange along the faces), on by default on axisymmetric wedge
meshes since version 2.3.0, in flowing plane and 3D hoppers (WP SC.18,
decision 0203).

The silo is the small one of cut_wall_checks.py (half width or radius 0.2 m,
outlet 0.08 m, Couto material, sharp corner), settled for 0.1 s with the
outlet closed and discharged for 0.1 s. Stresses after the opening are the
mean of 20 outputs over the last 20 ms, as in cut_wall_checks.py, and one
moment at 0.05 s.

`plane`: the same four walls as cut_wall_checks.py (mesh boundary, STL on a
mesh line, wall cells 48 % and 52 % open) on a plane mesh, same checks and
limits:

1. the vertical stress of the first and second column at the wall within 5 %
   of the mean of the third to fifth, at two heights of the straight part;
2. 4 to 20 mm above the corner, the first 6 mm at the wall within 15 % of the
   mesh-boundary wall, relative to the straight part above;
3. discharged mass within 1.5 % of the mesh-boundary wall at 0.05 s, 3 % at
   0.1 s;
4. mass conserved.

`quarter`: a 3D quarter of the round silo on cubic cells, the STL cylinder
cutting the wall cells at every open fraction round the circumference, the
same quarter with the rules off, and the axisymmetric wedge on the same cells
in (r, y) with the same STL as the reference (where the rules are validated):

1. at two heights of the cylinder, the wall cells that are less and more than
   half open each carry, on average, the vertical stress of the cells 1.2 to
   2.6 cell widths inside the wall within 5 %;
2. above the corner, as point 2 of `plane`, against the wedge;
3. discharged mass of the full silo within 1.5 % of the quarter without the
   rules at 0.05 s and 3 % at 0.1 s (the 3D quarter discharges 26 % less than
   the wedge with and without the rules, decision 0203; printed, not checked);
4. mass conserved.

The theory (Janssen and Walters by tools/conical_silo_theory.py, Beverloo and
the hour-glass theory by tools/silo_reference.py) is printed beside the
results; it is not a check: the straight part leaves Janssen near the corner
(decision 0169).

    plane_3d_checks.py WORK plane|quarter [cell size, default 0.004 (plane),
                                           0.2/20.5 (quarter)]

CEL_WALL_RULES (materialProperties lines) is added to every case, for
studies, e.g. "wallLines no; stressExchange 0; wallPatchExtrapolation no;"
for the scheme of 2.3.0 on plane and 3D meshes. The quarter with the wall rules off takes them too: the two
runs differ by the wall rules alone. Cases that ran to the end are read again, not run again;
cases cut off resume from their last checkpoint.
"""
import glob
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "../../tools")]
import cut_wall_checks as cw  # noqa: E402  (sets material fit, rules, sharp corner)
from conical_silo_theory import ConicalSilo  # noqa: E402
import silo_reference as sref  # noqa: E402

bc, vc = cw.bc, cw.vc
hc, cs = bc.hc, bc.cs
RULES = os.environ.get("CEL_WALL_RULES", "").replace("; ", ";\n").strip()
# the wall rules off, for the discharge reference of the 3D quarter
OFF = "wallLines no;\nstressExchange 0;\nwallPatchExtrapolation no;"
C = dict(hc.COUTO, **cw.SIZE)
Y_CORNER = hc.hopper_geometry(C)[1]
DW = math.degrees(math.atan(C["mu"]))
G = 9.81
X, Y, ALPHA, SYY, OPEN = cw.X, cw.Y, cw.ALPHA, cw.SYY, cw.OPEN


def add_rules(path, walls="", rules=None):
    """CEL_WALL_RULES (or `rules`) before the walls dictionary, `walls` into it."""
    rules = RULES if rules is None else rules
    m = f"{path}/constant/materialProperties"
    s = open(m).read()
    assert "walls\n{" in s
    s = s.replace("walls\n{", (rules + "\n" if rules else "") + "walls\n{\n" + walls, 1)
    open(m, "w").write(s)


def run_or_resume(path, nprocs=1):
    """Run a case, resume it from its last checkpoint, or leave it if done."""
    done = os.path.isfile(f"{path}/log.driver") and "End" in open(f"{path}/log.driver").read()[-2000:]
    if done:
        return 0.0
    if os.path.isfile(f"{path}/log.driver") and vc.latest_time(path) > 0:
        return vc.resume(path, nprocs)
    return vc.run(path, nprocs)


# ---------------------------------------------------------------- plane ---
Z = 0.002          # half thickness of the plane mesh [m]


def plane_mesh(path, c, ncols=44, wall_ratio=0.6, h_out=0.004, h_hop=0.012, h_top=0.025, y_t=0.55,
               n_buf=4, head_rows=3, outlet_wall_ratio=None, wall_offset=None, patch_wall=False):
    """buffered_case.aligned_buffered_mesh on a plane: the same blocks and
    grading, with x the distance from the centre plane (no wedge)."""
    b, ht = hc.hopper_geometry(c)
    R, Htop = c["R"], ht + c["Hc"]
    Hm = Htop + head_rows * h_top
    D = bc.TS + 3 * 0.007
    off = 0.0 if patch_wall else 0.5 * bc.TS if wall_offset is None else wall_offset
    W = bc.wall_path(c, y_t)
    M = bc.offset_path(W, off)
    M[0, 1], M[-1, 1] = bc.Y0, y_t
    O = bc.outer_path(c, D, y_t)
    sec = [(0.0, bc.Y0), (0.0, y_t), (0.0, Hm), tuple(M[0]), tuple(M[-1]), (R + off, Hm),
           tuple(O[0]), tuple(O[-1]), (R + D, Hm)]
    if patch_wall:
        sec = sec[:6]
    n = len(sec)
    v = [(float(x), float(y), s * Z) for s in (-1, 1) for x, y in sec]
    n1, g1 = bc.graded(y_t - bc.Y0, [bc.seg(y_t - bc.Y0, h_out, h_hop)])
    n2, g2 = bc.graded(Hm - y_t, [bc.seg(0.5, h_hop, h_top), bc.seg(Hm - y_t - 0.5, h_top, h_top)])

    def hx(q, nc, nr, gx, gy):
        return "    hex (%s %s) (%d %d 1) simpleGrading (%s %s 1)\n" % (
            " ".join(map(str, q)), " ".join(str(i + n) for i in q), nc, nr, gx, gy)
    wr = repr(wall_ratio)
    bl = hx((0, 3, 4, 1), ncols, n1, wr, g1) + hx((1, 4, 5, 2), ncols, n2, wr, g2)

    def pl(i, j, pts):
        return "".join("    polyLine %d %d (%s)\n" % (
            i + k * n, j + k * n, " ".join("(%r %r %r)" % (float(x), float(y), s * Z) for x, y in pts[1:-1]))
            for k, s in ((0, -1), (1, 1)))
    ed = pl(3, 4, M)

    def f(i, j):
        return "(%d %d %d %d)" % (i, j, j + n, i + n)
    pa = {"outlet": ("patch", f(0, 3)), "centre": ("patch", f(0, 1) + f(1, 2))}
    fr = [(0, 1, 4, 3), (1, 2, 5, 4)]
    if patch_wall:
        pa.update(hopperWall=("patch", f(3, 4)), cylinderWall=("patch", f(4, 5)), top=("patch", f(2, 5)))
    else:
        bl += hx((3, 6, 7, 4), n_buf, n1, "1", g1) + hx((4, 7, 8, 5), n_buf, n2, "1", g2)
        ed += pl(6, 7, O)
        fr += [(3, 4, 7, 6), (4, 5, 8, 7)]
        pa.update(bottom=("patch", f(3, 6)), outer=("patch", f(6, 7) + f(7, 8)),
                  top=("patch", f(2, 5) + f(5, 8)))
    pa["frontAndBack"] = ("empty", " ".join("(%d %d %d %d)" % tuple(i + k * n for i in q)
                                            for q in fr for k in (0, 1)))
    cs.write(f"{path}/system/blockMeshDict",
             cs.HEADER.format(cls="dictionary", obj="blockMeshDict") + "scale 1;\nvertices\n(\n"
             + "\n".join("    (%r %r %r)" % p for p in v) + "\n);\nblocks\n(\n" + bl + ");\nedges\n(\n"
             + ed + ");\nboundary\n(\n"
             + "\n".join("    %s\n    {\n        type %s;\n        faces (%s);\n    }" % (k, t, q)
                         for k, (t, q) in pa.items()) + "\n);\n")
    return Hm


WEDGE_STL = bc.shell_stl


def plane_stl(c, ext=6.0, seg_len=0.005, y_top=None):
    """The builder's STL shell with its points moved onto two planes beyond
    the front and back of the plane mesh."""
    txt = WEDGE_STL(c, ext, seg_len, y_top)
    t = math.radians(hc.THETA)

    def fix(m):
        x, y, z = map(float, m[1].split())
        return "vertex %.12e %.12e %.12e" % (x / math.cos(t), y, math.copysign(5 * Z, z))
    txt = re.sub(r"vertex ([^\n]+)", fix, txt)
    out = []
    for f in txt.split("facet normal")[1:]:
        p = np.array([q.split() for q in re.findall(r"vertex ([^\n]+)", f)], float)
        q = np.cross(p[1] - p[0], p[2] - p[0])
        q /= np.linalg.norm(q)
        out.append("facet normal %.9e %.9e %.9e\nouter loop\n" % tuple(q)
                   + "".join("vertex %.12e %.12e %.12e\n" % tuple(x) for x in p) + "endloop\nendfacet")
    return "solid shell\n" + "\n".join(out) + "\nendsolid shell\n"


def plane_open_cells(path, times):
    a = []
    for t in times:
        files = sorted(glob.glob(f"{path}/cells_{cw.T_OPEN + t:g}.dat*"))
        if not files:
            raise RuntimeError(f"no cells_{cw.T_OPEN + t:g}.dat in {path}")
        a.append(np.vstack([np.loadtxt(f, ndmin=2) for f in files]))
    a = np.mean(a, axis=0)
    a = a[(a[:, ALPHA] > 0.5) & (a[:, OPEN] > 1e-3)]
    return a, a[:, X]          # plane: x is the distance from the centre plane


def plane_theory(paths):
    S = ConicalSilo(C["R"], C["Rout"], C["beta"], C["Hc"], C["rho"], C["mu"], C["phi"], plane=True)
    y, _, sv, _ = S.stresses()
    print("theory, plane: vertical stress at the wall (Janssen in the straight part, Walters below)"
          " against the wall cell, mean of 0.081 to 0.1 s [kPa]")
    times = cw.T_CHECK["mean of 0.081 to 0.1 s"]
    for y0 in (Y_CORNER + 0.01, Y_CORNER + 0.03, 0.26, 0.34, 0.42):
        print("  y %.3f m: theory %.2f | " % (y0, np.interp(y0, y, sv) / 1e3)
              + " ".join("%s %.2f" % (n, cw.columns(p, times, y0)[0]) for n, p in paths.items()))
    D = 2 * C["Rout"]
    for n, p in paths.items():
        h = np.loadtxt(f"{p}/history.dat", ndmin=2)
        m = [np.interp(cw.T_OPEN + t, h[:, cw.H_T], h[:, cw.H_OUT]) for t in (0.05, 0.1)]
        rate = 2 * (m[1] - m[0]) / 0.05 / (2 * Z)
        print("  %s: discharge 0.05 to 0.1 s %.1f kg/s per m of slot" % (n, rate))
    print("  Beverloo C 1.45 (T0 reference): %.1f; hour-glass theory (upper limit): %.1f kg/s per m"
          % (sref.beverloo(1.45, C["rho"], G, D),
             sref.hour_glass(C["rho"], G, D, math.radians(C["beta"]), math.radians(C["phi"]), C["mu"])))


def plane(work, h):
    bc.aligned_buffered_mesh, bc.shell_stl = plane_mesh, plane_stl
    cw.open_cells = plane_open_cells
    paths = {}
    for name, off in cw.CASES.items():
        p = f"{work}/{name}"
        if not os.path.isfile(f"{p}/log.driver"):
            p = cw.build(work, name, h, off)
            add_rules(p, "    centre { friction 0; }\n")
        paths[name] = p
    with ThreadPoolExecutor(len(paths)) as ex:
        secs = list(ex.map(run_or_resume, paths.values()))
    print("runs: " + ", ".join("%s %.0f s" % (n, t) for n, t in zip(paths, secs)), flush=True)
    ok = True
    out = {}
    for name, p in paths.items():
        m0, m1, out[name] = cw.history(p)
        ok &= vc.report(f"{name}: mass conserved", abs(m1 + out[name][cw.T_FLOW] - m0) < 1e-6 * m0,
                        "balance %+.1e kg of %.3f kg" % (m1 + out[name][cw.T_FLOW] - m0, m0))
        for when, times in cw.T_CHECK.items():
            for y in cw.HEIGHTS:
                c = cw.columns(p, times, y)
                ref = c[2:5].mean()
                d1, d2 = c[0] / ref - 1, c[1] / ref - 1
                ok &= vc.report(f"{name}: wall columns as the interior",
                                max(abs(d1), abs(d2)) < cw.LIM_COLUMNS,
                                "%s %s and %.2f m: columns 1 and 2 %.2f and %.2f kPa against %.2f "
                                "(%+.0f %% and %+.0f %%, limit %.0f %%)"
                                % (name, when, y, c[0], c[1], ref, 100 * d1, 100 * d2, 100 * cw.LIM_COLUMNS))
    for name in list(cw.CASES)[1:]:
        for when, times in cw.T_CHECK.items():
            c, c0 = (cw.corner(paths[n], times) for n in (name, "patch"))
            ok &= vc.report(f"{name}: wall above the corner as the reference", abs(c / c0 - 1) < cw.LIM_CORNER,
                            "%s %s: stress above the corner over that of the straight part %.3f against "
                            "%.3f (%+.0f %%, limit %.0f %%)"
                            % (name, when, c, c0, 100 * (c / c0 - 1), 100 * cw.LIM_CORNER))
        for t, limit in cw.LIM_OUT.items():
            m, m0 = out[name][t], out["patch"][t]
            ok &= vc.report(f"{name}: discharge as the mesh-boundary wall", abs(m / m0 - 1) < limit,
                            "%s discharged %.3f g against %.3f g at %.2f s (%+.1f %%, limit %.1f %%)"
                            % (name, 1e3 * m, 1e3 * m0, t, 100 * (m / m0 - 1), 100 * limit))
    plane_theory(paths)
    return ok


# -------------------------------------------------------------- quarter ---
def quarter_case(work, name, which, h, nprocs, rules=None):
    """3D quarter (which = quarter) or wedge on cubic cells of size h, the
    wall an STL body of revolution reaching past the mesh (no buffer cells)."""
    import revolved_silo as m
    m.setup(C, h, bc.Y0)
    times = [cw.T_OPEN] + [round(cw.T_OPEN + t, 6) for ts in cw.T_CHECK.values() for t in ts]
    check = dict(fill=[-10.0, bc.Y0, 10.0, m.HTOP], U0=[0.0, 0.0, 0.0], tEnd=cw.T_OPEN + cw.T_FLOW,
                 maxCo=0.4, tOpen=cw.T_OPEN, writeTimes=times, checkpointEvery=0.02)
    p = vc.make_case(f"{work}/{name}", 1, 1, hc.material(C, "dp"), check, nProcs=nprocs)
    stl, _, extra = (m.wedge_mesh if which == "wedge" else m.quarter_mesh)(p)
    bd = f"{p}/system/blockMeshDict"
    s = open(bd).read()
    open(bd, "w").write(s.replace("    bottom\n", "    outlet\n"))
    cs.write(f"{p}/constant/triSurface/wall.stl", stl)
    cs.write(f"{p}/constant/rigidBodies", cs.HEADER.format(cls="dictionary", obj="rigidBodies")
             + "bodies\n{\n    wall\n    {\n        surface wall.stl;\n        friction %r;\n    }\n}\n" % DW)
    mp = f"{p}/constant/materialProperties"
    t = open(mp).read()
    t = t[:t.index("walls\n{")] + "walls\n{\n    top { friction 0; }\n" \
        + "".join("    %s { friction 0; }\n" % k for k in extra) \
        + "}\noutlets\n{\n    outlet { friction %r; openTime %r; }\n}\n" % (DW, cw.T_OPEN)
    open(mp, "w").write(t.replace(f"rho {vc.RHO};", f"rho {C['rho']!r};"))
    add_rules(p, rules=rules)
    dp = f"{p}/system/decomposeParDict"
    if os.path.exists(dp):
        t = open(dp).read()
        open(dp, "w").write(t.replace(f"n ({nprocs} 1 1)", f"n (1 {nprocs} 1)"))
    open(f"{p}/system/controlDict", "a").write("gravityRamp 0.05;\ndamping 100;\n")
    return p


def cell_z(path, nprocs):
    """z of the cells in the order of cells_*.dat(.procN): cell centres
    written by OpenFOAM, per processor."""
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
    roots = [f"{path}/processor{i}" for i in range(nprocs)] if nprocs > 1 else [path]
    def written():
        return sorted(glob.glob(f"{roots[0]}/[0-9]*/C"))
    if not written():
        cmd = ["postProcess", "-func", "writeCellCentres", "-latestTime"]
        if nprocs > 1:
            cmd = ["mpirun", "-np", str(nprocs), "--oversubscribe"] + cmd + ["-parallel"]
        with open(f"{path}/log.cellCentres", "w") as f:
            subprocess.run(cmd, cwd=path, stdout=f, stderr=subprocess.STDOUT, env=env, check=True)
    t = os.path.basename(os.path.dirname(written()[0]))
    z = []
    for r in roots:
        s = open(f"{r}/{t}/C").read()
        body = s[s.index("internalField"):]
        n = int(re.search(r"List<vector>\s*(\d+)", body)[1])
        v = re.findall(r"\(([^()]+)\)", body[body.index("(", body.index("List<vector>")) + 1:])[:n]
        z.append(np.array([float(q.split()[2]) for q in v]))
    return z


def quarter_cells(path, times, nprocs, z=None):
    """Cells with material (mean over `times` after the opening) and their
    radius; z from cell_z for the quarter, None for the wedge."""
    a = []
    for t in times:
        if nprocs > 1:
            a.append(np.vstack([np.loadtxt(f"{path}/cells_{cw.T_OPEN + t:g}.dat.proc{i}", ndmin=2)
                                for i in range(nprocs)]))
        else:
            a.append(np.loadtxt(f"{path}/cells_{cw.T_OPEN + t:g}.dat", ndmin=2))
    a = np.mean(a, axis=0)
    r = np.hypot(a[:, X], np.concatenate(z)) if z is not None else a[:, X] / math.cos(math.radians(hc.THETA))
    k = (a[:, ALPHA] > 0.5) & (a[:, OPEN] > 1e-3)
    return a[k], r[k]


def wall_groups(a, r, y, h):
    """Mean vertical stress [kPa] of the row nearest y: wall cells less and
    more than half open, the cells 1.2 to 2.6 h inside the wall, rms of the
    wall cells round the circumference [%]."""
    rows = np.unique(np.round(a[r > C["R"] - 3 * h, Y], 5))
    y0 = rows[np.argmin(abs(rows - y))]
    k = abs(a[:, Y] - y0) < 2e-5
    s = -a[:, SYY] / 1e3
    w = k & (a[:, OPEN] < 0.999) & (r > C["R"] - 1.5 * h)
    lo, hi = w & (a[:, OPEN] < 0.5), w & (a[:, OPEN] >= 0.5)
    i = k & (a[:, OPEN] > 0.999) & (r > C["R"] - 2.6 * h) & (r < C["R"] - 1.2 * h)
    mean = lambda q: s[q].mean() if q.any() else float("nan")  # noqa: E731
    return mean(lo), mean(hi), mean(i), 100 * s[w].std() / s[w].mean(), int(lo.sum()), int(hi.sum())


def corner3(a, r, ref, h, solid):
    """cut_wall_checks.corner on cubic cells of size h: each cell counts with its part of the
    strip, 4 to 20 mm above the corner and 6 mm wide. `solid`: cells of the quarter, else the
    wedge, whose cells lie along the radius (decision 0226)."""
    k = (abs(a[:, Y] - Y_CORNER - 0.012) < 0.03) & (r > C["R"] - 0.006 - h)
    a, r = a[k], r[k]
    rows, row = np.unique(np.round(a[:, Y], 5), return_inverse=True)
    part = cw.overlap(rows, Y_CORNER + 0.004, Y_CORNER + 0.020)[row]
    o = ((np.arange(40) + 0.5) / 40 - 0.5) * h          # points across a cell
    if solid:
        z = np.sqrt(np.maximum(r**2 - a[:, X]**2, 0))
        points = np.hypot(a[:, X, None, None] + o[:, None], z[:, None, None] + o).reshape(len(r), -1)
    else:
        points = r[:, None] + o
    part = part * ((points > C["R"] - 0.006) & (points < C["R"])).mean(1)
    return -(part * a[:, SYY]).sum() / part.sum() / 1e3 / ref


def quarter(work, h, nprocs=4):
    paths = {n: f"{work}/{n}" for n in ("quarter", "wedge", "quarterOff")}
    for name in paths:
        if not os.path.isfile(f"{paths[name]}/log.driver"):
            paths[name] = quarter_case(work, name, name.replace("Off", ""), h,
                                       1 if name == "wedge" else nprocs,
                                       f"{RULES}\n{OFF}".strip() if name == "quarterOff" else None)
    with ThreadPoolExecutor(2) as ex:
        secs = list(ex.map(lambda q: run_or_resume(*q),
                           ((paths["quarter"], nprocs), (paths["wedge"], 1))))
    secs.append(run_or_resume(paths["quarterOff"], nprocs))
    print("runs: quarter %.0f s, wedge %.0f s, quarter without the rules %.0f s" % tuple(secs), flush=True)
    z = cell_z(paths["quarter"], nprocs)
    ok = True
    out = {}
    share = {"quarter": 4.0, "quarterOff": 4.0, "wedge": 180.0 / hc.THETA}
    for name, p in paths.items():
        m0, m1, o = cw.history(p)
        out[name] = {t: share[name] * v for t, v in o.items()}
        ok &= vc.report(f"{name}: mass conserved", abs(m1 + o[cw.T_FLOW] - m0) < 1e-6 * m0,
                        "balance %+.1e kg of %.3f kg" % (m1 + o[cw.T_FLOW] - m0, m0))
    for when, times in cw.T_CHECK.items():
        aq, rq = quarter_cells(paths["quarter"], times, nprocs, z)
        aw, rw = quarter_cells(paths["wedge"], times, 1)
        for y in cw.HEIGHTS:
            lo, hi, ref, rms, nlo, nhi = wall_groups(aq, rq, y, h)
            wlo, whi, wref, _, _, _ = wall_groups(aw, rw, y, h)
            d = [q / ref - 1 for q in (lo, hi) if not math.isnan(q)]
            ok &= vc.report("quarter: wall cells as the cells inside", max(map(abs, d)) < cw.LIM_COLUMNS,
                            "%s and %.2f m: wall cells under half open (%d) %.2f, over (%d) %.2f kPa against "
                            "%.2f inside (%s, limit %.0f %%); rms round the wall %.1f %%; wedge: wall cell "
                            "%.2f, inside %.2f"
                            % (when, y, nlo, lo, nhi, hi, ref, " and ".join("%+.0f %%" % (100 * q) for q in d),
                               100 * cw.LIM_COLUMNS, rms, whi if not math.isnan(whi) else wlo, wref))
        cq = corner3(aq, rq, wall_groups(aq, rq, cw.HEIGHTS[0], h)[2], h, True)
        cwd = corner3(aw, rw, wall_groups(aw, rw, cw.HEIGHTS[0], h)[2], h, False)
        ok &= vc.report("quarter: wall above the corner as the wedge", abs(cq / cwd - 1) < cw.LIM_CORNER,
                        "%s: stress above the corner over that of the cylinder %.3f against %.3f "
                        "(%+.0f %%, limit %.0f %%)" % (when, cq, cwd, 100 * (cq / cwd - 1), 100 * cw.LIM_CORNER))
    for t, limit in cw.LIM_OUT.items():
        m, m0, mw = out["quarter"][t], out["quarterOff"][t], out["wedge"][t]
        ok &= vc.report("quarter: discharge as without the rules", abs(m / m0 - 1) < limit,
                        "full silo discharged %.4f kg against %.4f kg at %.2f s (%+.1f %%, limit %.1f %%); "
                        "wedge %.4f kg (%+.0f %%, not a check: decision 0203)"
                        % (m, m0, t, 100 * (m / m0 - 1), 100 * limit, mw, 100 * (m / mw - 1)))
    S = ConicalSilo(C["R"], C["Rout"], C["beta"], C["Hc"], C["rho"], C["mu"], C["phi"])
    yt, _, sv, _ = S.stresses()
    aq, rq = quarter_cells(paths["quarter"], cw.T_CHECK["mean of 0.081 to 0.1 s"], nprocs, z)
    aw, rw = quarter_cells(paths["wedge"], cw.T_CHECK["mean of 0.081 to 0.1 s"], 1)
    print("theory, cone: vertical stress at the wall (Janssen, Walters) against the wall cells (mean of both "
          "groups), mean of 0.081 to 0.1 s [kPa]")
    for y0 in (Y_CORNER + 0.01, Y_CORNER + 0.03, 0.26, 0.34, 0.42):
        q, w = wall_groups(aq, rq, y0, h), wall_groups(aw, rw, y0, h)
        print("  y %.3f m: theory %.2f | quarter %.2f | wedge %.2f" % (
            y0, np.interp(y0, yt, sv) / 1e3, np.nanmean(q[:2]), np.nanmean(w[:2])))
    rates = {n: (out[n][0.1] - out[n][0.05]) / 0.05 for n in out}
    D = 2 * C["Rout"]
    print("  discharge 0.05 to 0.1 s: quarter %.2f, wedge %.2f kg/s; Beverloo (C 0.58, k 1.5, d 4 mm) %.2f, "
          "hour-glass theory (upper limit) %.2f kg/s"
          % (rates["quarter"], rates["wedge"], 0.58 * C["rho"] * math.sqrt(G) * (D - 1.5 * 0.004) ** 2.5,
             sref.hour_glass(C["rho"], G, D, math.radians(C["beta"]), math.radians(C["phi"]), C["mu"], cone=True)))
    return ok


def main():
    work, which = sys.argv[1:3]
    os.makedirs(work, exist_ok=True)
    if which == "plane":
        ok = plane(work, float(sys.argv[3]) if len(sys.argv) > 3 else 0.004)
    else:
        ok = quarter(work, float(sys.argv[3]) if len(sys.argv) > 3 else 0.2 / 20.5,
                     int(os.environ.get("CEL_NPROCS", 4)))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
