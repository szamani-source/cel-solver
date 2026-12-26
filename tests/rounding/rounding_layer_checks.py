# Author: Sia Zamani, first version 2026-12-24, celFoam 2.3.0 of 2026-12-26
"""Wall layer at a rounded cylinder-hopper transition (decision 0165).

A small silo (radius 0.2 m, outlet radius 0.08 m) with the Couto material
and the 50 mm rounding of the transition, 4 mm cells at the wall and at the
rounding, STL wall. It settles with the outlet closed and then discharges
for 0.03 s, once with the wall friction 0.2 of the Couto silo and once with
0.45.

Material that follows the rounding shears parallel to the wall at its own
strength (shear stress about 0.55 of the normal stress), while the wall
carries only its friction. The layer between must take the difference as
stress along the wall. The checks:

1. the shear ratio a few millimetres inside the bend is well above the wall
   friction;
2. the change of the along-wall force of the first 8 mm from the top to the
   lower end of the rounding equals the shear on the inner side of the layer
   minus the wall friction, summed along the wall (force balance);
3. with wall friction 0.45 the extra force of the layer is less than half.

About 25 minutes on two processors.

So the strip of high and low stress in the wall cells on a rounding is what
the equations ask for, and its size follows from the wall friction.

    rounding_layer_checks.py WORK [cell size at the wall, default 0.004]
"""
import math
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "../hopper"), os.path.join(here, "../void")]
os.environ["CEL_DP_FIT"] = "plane_strain"
os.environ["CEL_HOPPER_RULES"] = ("shearCap yes;\nspreadLayers yes;\nnormalCap yes;\n"
                                  "fullBlend yes;\n")
import buffered_case as bc  # noqa: E402
import void_checks as vc  # noqa: E402
import layer_force as lf  # noqa: E402

SIZE = dict(R=0.2, Rout=0.08, Hc=0.45)
T_OPEN = 0.1          # settling time [s]
T_FLOW = 0.03         # discharge time [s]
MU = 0.2              # wall friction of the Couto silo
MU_HIGH = 0.45


def geometry():
    return dict(bc.hc.COUTO, **SIZE)


def build(work, name, h, radius=0.05):
    """Case with cells of size h along the wall and around the transition,
    10 mm elsewhere, and the settling settings of the Couto checks."""
    old_r, old_g, bc.R_TRANS = bc.R_TRANS, bc.graded, radius
    calls = []

    def graded(length, segs):
        calls.append(length)
        if len(calls) == 1:      # rows of the cone: fine towards the transition
            s = [bc.seg(0.13, 0.006, h), bc.seg(length - 0.13, h, h)]
        else:                    # rows of the cylinder: fine near the transition
            s = [bc.seg(0.10, h, 0.010), bc.seg(length - 0.10, 0.010, 0.010)]
        return old_g(length, s)

    width = 0.21
    a, c = bc.seg(0.75 * width, 0.010, h), bc.seg(0.25 * width, h, h)
    n = a[1] + c[1]

    class Columns(float):        # blockMesh grading of the columns, fine at the wall
        def __repr__(self):
            return f"((0.75 {a[1] / n!r} {a[2]!r}) (0.25 {c[1] / n!r} 1))"

    check = dict(tEnd=T_OPEN, maxCo=0.4, writeTimes=[T_OPEN], tOpen=T_OPEN,
                 checkpointEvery=0.02)
    try:
        bc.graded = graded
        p, _ = bc.aligned_buffered_case(work, name, "dp", check, c=SIZE, ncols=n,
                                        wall_ratio=Columns(1), y_t=0.25, h_top=0.010,
                                        n_buf=max(4, int(round(0.031 / h / 1.5))))
    finally:
        bc.R_TRANS, bc.graded = old_r, old_g
    with open(f"{p}/system/controlDict", "a") as f:
        f.write("gravityRamp 0.05;\ndamping 100;\n")
    return p


def discharge(settled, path, mu):
    """Copy of the settled case that flows for T_FLOW with wall friction mu."""
    shutil.rmtree(path, ignore_errors=True)
    os.makedirs(path)
    for d in ("constant", "system", "history.dat", f"{T_OPEN:g}"):
        src = f"{settled}/{d}"
        (shutil.copytree if os.path.isdir(src) else shutil.copy)(src, f"{path}/{d}")
    t_end = T_OPEN + T_FLOW
    f = f"{path}/system/voidCheckDict"
    txt = open(f).read()
    txt = txt.replace(f"tEnd {T_OPEN!r};", f"tEnd {t_end!r};")
    txt = txt.replace(f"writeTimes ({T_OPEN!r});", f"writeTimes ({t_end!r});")
    open(f, "w").write(txt)
    f = f"{path}/constant/rigidBodies"
    txt = open(f).read()
    old = f"friction {math.degrees(math.atan(MU))!r};"
    assert old in txt, "wall friction of the shell not found"
    open(f, "w").write(txt.replace(old, f"friction {math.degrees(math.atan(mu))!r};"))
    vc.resume(path)
    return path


def rounding(radius=0.05):
    """Heights of the lower and upper end of the transition rounding and the
    hopper half angle."""
    b, ht = bc.hc.hopper_geometry(geometry())
    tangent = radius * math.tan(0.5 * b)
    return ht - tangent * math.cos(b), ht + tangent, b


def measures(path, mu, radius=0.05):
    """Extra force of the wall layer along the rounding, and the balance of
    the layer of width W = lf.W between the heights where it is lowest
    (`top`) and highest (`low`). With s down the wall, n into the material,
    stresses positive in compression and the centre of the rounding (radius
    R) on the material side, equilibrium along the wall integrated over the
    layer reads

        dF/ds = (1 - W/R) tau(W) - tau(0) - (1/R) int tau dn + rho g_s W,

    with F the along-wall force of the layer and tau(0) the wall friction;
    1/R is zero on the straight parts. The acceleration (about 0.15 g in the
    first 0.05 s) is left out."""
    geo = geometry()
    lay = lf.Layer(path, f"{T_OPEN + T_FLOW:g}", geo, radius)
    y0, y1, b = rounding(radius)
    ys = np.arange(y1 + 0.008, y0 - 0.008, -0.002)
    extra = np.array([lay.extra_force(y) for y in ys])
    top, low = ys[np.nanargmin(extra)], ys[np.nanargmax(extra)]
    W = lf.W
    dy = 0.001
    yb = np.arange(top - 0.5 * dy, low, -dy)
    on = (yb > y0) & (yb < y1)
    # wall angle from the vertical: 0 above the rounding, b below it
    ang = np.where(yb >= y1, 0.0, np.where(yb <= y0, b, np.arcsin(np.clip((y1 - yb) / radius, 0, 1))))
    ds = dy / np.cos(ang)
    kappa = np.where(on, 1.0 / radius, 0.0)
    tau_w = np.array([lay.band(lay.tau, y, 0.75 * W, 1.25 * W) for y in yb])
    tau_0 = mu * np.array([lay.band(lay.snn, y, 0, 0.5 * W) for y in yb])
    tau_m = np.array([lay.band(lay.tau, y, 0, W) for y in yb])
    weight = geo["rho"] * 9.81 * np.cos(ang) * W / 1e3
    balance = 1e3 * np.nansum(((1 - kappa * W) * tau_w - tau_0 - kappa * W * tau_m + weight) * ds)
    ratio = [lay.band(lay.tau, y, 0.75 * W, 1.25 * W) / lay.band(lay.snn, y, 0.75 * W, 1.25 * W)
             for y in np.arange(y1 - 0.002, y0 + 0.002, -0.002)]
    return dict(swing=np.nanmax(extra) - np.nanmin(extra), top=top, low=low,
                change=lay.force(low) - lay.force(top), balance=balance,
                shear=float(np.nanmedian(ratio)), arc=(y0, y1))


def main():
    work = sys.argv[1]
    h = float(sys.argv[2]) if len(sys.argv) > 2 else 0.004
    settled = build(work, "settled", h)
    print("settling %.0f s" % vc.run(settled), flush=True)
    with ThreadPoolExecutor(2) as ex:
        runs = list(ex.map(lambda m: discharge(settled, f"{work}/mu{m:g}", m),
                           (MU, MU_HIGH)))
    base, high = measures(runs[0], MU), measures(runs[1], MU_HIGH)
    print("rounding from %.3f to %.3f m" % base["arc"])
    for mu, m in ((MU, base), (MU_HIGH, high)):
        print("wall friction %.2f: shear ratio inside the bend %.2f; extra force of the "
              "layer spans %.1f N/m (lowest at %.3f m, highest at %.3f m); its force "
              "changes by %.1f N/m, the balance gives %.1f"
              % (mu, m["shear"], m["swing"], m["top"], m["low"], m["change"], m["balance"]))
    ok = True
    ok &= vc.report("shear inside the bend above the wall friction",
                    base["shear"] > 0.35,
                    "%.2f of the normal stress, wall %.2f (limit 0.35)" % (base["shear"], MU))
    err = abs(base["change"] / base["balance"] - 1.0)
    ok &= vc.report("force balance of the wall layer", err < 0.35,
                    "change %.1f N/m, shear difference %.1f N/m (%.0f %%, limit 35 %%)"
                    % (base["change"], base["balance"], 100 * err))
    ok &= vc.report("smaller with higher wall friction",
                    high["swing"] < 0.5 * base["swing"],
                    "%.1f against %.1f N/m (limit half)" % (high["swing"], base["swing"]))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
