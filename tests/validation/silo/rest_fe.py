#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""Vertical wall stress of a conical silo at rest from a small finite element model.

An independent check of celFoam's state before the outlet opens: it shares no code with the
solver. Used for the page "Couto silo" of the manual (docs/manual/validation-couto.html).

    python3 tests/validation/silo/rest_fe.py                            50 columns, about 60 s
    python3 tests/validation/silo/rest_fe.py --columns 25 --steps 2500 --layers 20
    python3 tests/validation/silo/rest_fe.py --columns 25 --steps 7000 --friction 0.28
    python3 tests/validation/silo/rest_fe.py --columns 20 --steps 28000 --law mohrCoulomb
    python3 tests/validation/silo/rest_fe.py --silo small --columns 25 --steps 7000 --emptying 0.75

`--layers` fills the silo from the outlet up in layers of equal height: a layer has neither weight
nor stiffness before its turn, and the bed comes to rest before the next one (`--steps` is per
layer). With 1 the weight comes on in the full silo, as in the tutorial. `--friction` is that of
the wall. Decision 0204 has the results. `--law mohrCoulomb` takes the exact law instead of the
Drucker-Prager fit: the two differ where the bed yields just above the corner (decision 0212).

`--emptying MM` then lowers the floor of the outlet by MM millimetres, slowly and on the mesh of
the start: the stress of a bed that begins to flow, without its waves. It prints the pressure on
the wall just above the corner for both states. `--silo small` is the silo of 0.2 m radius that
celFoam empties in a minute (tests/alignment/cut_wall_checks.py). Decision 0224 has the results.

`--silo large` is the silo of tutorials/solid/largeSilo with its sand and wall. It writes the stress of
every row at rest to the file given with `--write`; the tutorial's finite-elements.txt is made by

    python3 tests/validation/silo/rest_fe.py --silo large --columns 16 --steps 16000 --write FILE     12 s

Axisymmetric 4-node elements with one integration point and stiffness hourglass control, small
strain. The weight is raised slowly and the bed is brought to rest by explicit relaxation (scaled
masses, local damping). Material as in tutorials/solid/coutoHopper: Drucker-Prager with the
plane-strain fit, no cohesion, no tension. The wall is frictional and the bed may leave it. The
outlet floor holds the vertical motion only. Pressures are printed compression positive.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

R, R_OUT, ANGLE, H_CYL = 0.5, 0.175, math.radians(34.3), 2.0
RHO, G, E, NU = 856.0, 9.81, 10.674e6, 0.3
PHI, PSI = math.radians(30.17), math.radians(1.0)
Y_CORNER = (R - R_OUT) / math.tan(ANGLE)
DAMPING, HOURGLASS = 0.4, 0.05

# Couto's load cells: height [m], pressure normal to the wall before discharge [kPa], seven tests
CELLS = (("GA0", 0.41, "8.61 to 9.61"), ("GA1", 0.575, "4.0 to 4.5"), ("GA2", 0.825, "4.1 to 4.5"),
         ("GA3", 1.075, "3.7 to 4.2"), ("GA4", 1.325, "3.2 to 3.6"), ("GA5", 1.575, "2.8 to 3.2"),
         ("GA6", 1.825, "2.5 to 2.7"), ("GA7", 2.075, "1.4 to 1.7"))


def plane_strain_slope(angle):
    """sqrt(J2) / mean pressure on the Drucker-Prager cone fitted in plane strain."""
    t = math.tan(angle)
    return 3 * t / math.sqrt(9 + 12 * t * t)


def to_cone(s, lam, mu):
    """Drucker-Prager: return to the cone, or to zero stress beyond its tip."""
    bulk = lam + 2 * mu / 3
    a_phi, a_psi = plane_strain_slope(PHI), plane_strain_slope(PSI)
    p = -s[:, :3].sum(1) / 3
    dev = s.copy()
    dev[:, :3] += p[:, None]
    q = np.sqrt(0.5 * (dev[:, :3]**2).sum(1) + dev[:, 3]**2) + 1e-9
    out = q > a_phi * p
    if out.any():
        dl = (q - a_phi * p)[out] / (mu + bulk * a_phi * a_psi)
        q_new, p_new = q[out] - mu * dl, p[out] + bulk * a_psi * dl
        tip = (q_new < 0) | (p_new < 0)
        back = dev[out] * np.where(tip, 0, q_new / q[out])[:, None]
        back[:, :3] -= np.where(tip, 0, p_new)[:, None]
        s[out] = back


def to_hexagon(s, lam, mu):
    """Mohr-Coulomb without cohesion: return to a side of the hexagon, to one of its two edges, or
    to zero stress (de Souza Neto, Peric and Owen 2008, box 8.4 to 8.7)."""
    sf, sp, bulk = math.sin(PHI), math.sin(PSI), lam + 2 * mu / 3
    # principal stresses: two in the plane at the angle a, and the hoop stress
    mean, half = (s[:, 0] + s[:, 1]) / 2, (s[:, 0] - s[:, 1]) / 2
    radius = np.hypot(half, s[:, 3])
    trial = np.stack([mean + radius, mean - radius, s[:, 2]], 1)
    out = trial.max(1) - trial.min(1) + (trial.max(1) + trial.min(1)) * sf > 1e-9
    if not out.any():
        return
    order = np.argsort(-trial[out], axis=1)
    t1, t2, t3 = np.take_along_axis(trial[out], order, 1).T
    a = 2 * mu * (1 + sp / 3) + 2 * bulk * sp
    b = (4 * mu / 3 - 2 * bulk) * sp
    c = 2 * mu * (1 - sp / 3) - 2 * bulk * sp
    h = 4 * mu * (1 + sf * sp / 3) + 4 * bulk * sf * sp
    f13 = t1 - t3 + (t1 + t3) * sf
    d = f13 / h
    side = np.stack([t1 - a * d, t2 + b * d, t3 + c * d], 1)
    # edges: the second plane is 1-2 (right) or 2-3 (left)
    right = (1 - sp) * t1 - 2 * t2 + (1 + sp) * t3 > 0
    k = np.where(right, 2 * mu * (1 + sf + sp - sf * sp / 3), 2 * mu * (1 - sf - sp - sf * sp / 3)) \
        + 4 * bulk * sf * sp
    f2 = np.where(right, t1 - t2 + (t1 + t2) * sf, t2 - t3 + (t2 + t3) * sf)
    da, db = (h * f13 - k * f2) / (h * h - k * k), (h * f2 - k * f13) / (h * h - k * k)
    edge = np.where(right[:, None],
                    np.stack([t1 - a * (da + db), t2 + b * da + c * db, t3 + c * da + b * db], 1),
                    np.stack([t1 - a * da + b * db, t2 + b * da - a * db, t3 + c * (da + db)], 1))
    tol = 1e-9 * (abs(t1) + abs(t3)) + 1e-9
    ordered = (side[:, 0] >= side[:, 1] - tol) & (side[:, 1] >= side[:, 2] - tol)
    new = np.where(ordered[:, None], side, edge)
    new[new.max(1) > 1e-9] = 0           # beyond the tip
    back = np.empty_like(new)
    np.put_along_axis(back, order, new, 1)
    mean_new, r_new = (back[:, 0] + back[:, 1]) / 2, (back[:, 0] - back[:, 1]) / 2
    turn = r_new / np.maximum(radius[out], 1e-30)
    s[out] = np.stack([mean_new + turn * half[out], mean_new - turn * half[out], back[:, 2],
                       turn * s[out, 3]], 1)


LAWS = {"druckerPrager": to_cone, "mohrCoulomb": to_hexagon}


def mesh(columns):
    h = R / columns
    y = np.r_[np.linspace(0, Y_CORNER, round(Y_CORNER / h) + 1),
              np.linspace(Y_CORNER, Y_CORNER + H_CYL, round(H_CYL / h) + 1)[1:]]
    wall = np.where(y < Y_CORNER, R_OUT + y * math.tan(ANGLE), R)
    nodes = np.arange(len(y) * (columns + 1)).reshape(len(y), columns + 1)
    x = np.stack([np.outer(wall, np.linspace(0, 1, columns + 1)).ravel(),
                  np.repeat(y, columns + 1)], 1)
    quads = np.stack([nodes[:-1, :-1], nodes[:-1, 1:], nodes[1:, 1:], nodes[1:, :-1]], -1)
    return x, quads.reshape(-1, 4), nodes, y, wall


def solve(columns, steps, layers, friction, law="druckerPrager", emptying=0.0, at_rest=None):
    """Distance to the wall, height, volume and stress of the elements. `emptying` [m] lowers the
    floor of the outlet in another `steps` steps; `at_rest` then receives the stress before that."""
    x, quads, nodes, y, wall = mesh(columns)
    n = len(x)
    r, z = x[quads, 0], x[quads, 1]
    area = ((r[:, 2] - r[:, 0]) * (z[:, 3] - z[:, 1]) - (r[:, 3] - r[:, 1]) * (z[:, 2] - z[:, 0])) / 2
    rc, zc = r.mean(1), z.mean(1)
    vol = area * rc
    br = np.stack([z[:, 1] - z[:, 3], z[:, 2] - z[:, 0], z[:, 3] - z[:, 1], z[:, 0] - z[:, 2]], 1) / (2 * area)[:, None]
    bz = np.stack([r[:, 3] - r[:, 1], r[:, 0] - r[:, 2], r[:, 1] - r[:, 3], r[:, 2] - r[:, 0]], 1) / (2 * area)[:, None]
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    size = (br**2).sum(1) + (bz**2).sum(1)
    pattern = np.array([1.0, -1.0, 1.0, -1.0])
    gamma = pattern - (r @ pattern)[:, None] * br - (z @ pattern)[:, None] * bz
    k_hour = HOURGLASS * mu * vol * size

    def gather(e):
        return np.bincount(quads.ravel(), e.ravel(), n)

    # nodal masses that make a step of 1 stable
    mass = 1.6 * gather(np.repeat(((lam + 2 * mu) * vol * size)[:, None], 4, 1))
    # layer of each element, and the weight on the nodes once each layer is in
    layer = np.minimum((zc / y[-1] * layers).astype(int), layers - 1)
    parts = [gather(np.repeat((np.where(layer == k, RHO * G * vol, 0) / 4)[:, None], 4, 1)) for k in range(layers)]
    filled = np.vstack([np.zeros(n), np.cumsum(parts, 0)])
    axis, floor, w = nodes[:, 0], nodes[0], nodes[:, -1]
    # inward normal of the wall; the mean of both walls at the corner
    nr = np.where(y < Y_CORNER - 1e-9, -math.cos(ANGLE), -1.0)
    nz = np.where(y < Y_CORNER - 1e-9, math.sin(ANGLE), 0.0)
    corner = int(np.argmin(abs(y - Y_CORNER)))
    mean = np.array([-1 - math.cos(ANGLE), math.sin(ANGLE)])
    nr[corner], nz[corner] = mean / np.hypot(*mean)
    tr, tz = nz, -nr

    s = np.zeros((len(quads), 4))            # rr, zz, hoop, rz (tension positive)
    hour = np.zeros((len(quads), 2))
    u, v = np.zeros((n, 2)), np.zeros((n, 2))
    rest = steps * layers
    for step in range(rest + (steps if emptying else 0)):
        k = min(step // steps, layers - 1)
        if step == rest and at_rest is not None:
            at_rest.append(s.copy())
        load = min(1.0, (step - k * steps + 1) / (0.6 * steps))
        weight = filled[k] + load * parts[k]
        there = layer <= k
        vr, vz = v[quads, 0], v[quads, 1]
        err, ezz, ehh = (br * vr).sum(1), (bz * vz).sum(1), vr.mean(1) / rc
        for i, e in enumerate((err, ezz, ehh)):
            s[:, i] += there * (lam * (err + ezz + ehh) + 2 * mu * e)
        s[:, 3] += there * mu * (bz * vr + br * vz).sum(1)
        LAWS[law](s, lam, mu)
        hour[:, 0] += there * (gamma * vr).sum(1)
        hour[:, 1] += there * (gamma * vz).sum(1)
        fr = -(br * s[:, 0:1] + bz * s[:, 3:4]) * vol[:, None] - (s[:, 2] * area / 4)[:, None] \
            - gamma * (k_hour * hour[:, 0])[:, None]
        fz = -(bz * s[:, 1:2] + br * s[:, 3:4]) * vol[:, None] - gamma * (k_hour * hour[:, 1])[:, None]
        f = np.stack([gather(fr), gather(fz) - weight], 1)
        f[axis, 0] = 0
        f[floor, 1] = 0
        # wall: no motion into it, friction against sliding, free to separate
        push = np.maximum(0, -((f[w, 0] + mass[w] * v[w, 0]) * nr + (f[w, 1] + mass[w] * v[w, 1]) * nz))
        push[u[w, 0] * nr + u[w, 1] * nz > 1e-9] = 0
        stick = -((f[w, 0] + mass[w] * v[w, 0]) * tr + (f[w, 1] + mass[w] * v[w, 1]) * tz)
        drag = np.clip(stick, -friction * push, friction * push)
        f[w, 0] += push * nr + drag * tr
        f[w, 1] += push * nz + drag * tz
        f[floor[-1]] = 0
        v += (f - DAMPING * abs(f) * np.sign(v)) / mass[:, None]
        v[axis, 0] = 0
        v[floor, 1] = -emptying / steps if step >= rest else 0
        v[floor[-1]] = 0
        u += v
    print(f"out of balance / weight: {abs(f).sum() / weight.sum():.1e}")
    return zc, np.interp(zc, y, wall) - rc, vol, s


def above_corner(z, dist, states, h, friction):
    """Pressure on the wall in the column of elements beside it, from the corner to 25 % of the radius."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
    from conical_silo_theory import k_cylinder
    k = (dist < 1.05 * h) & (z > Y_CORNER) & (z < Y_CORNER + 0.25 * R)
    order = np.argsort(z[k])
    pressure = [-s[k][order][:, 0] / 1e3 for s in states]
    vertical = -states[-1][k][order][:, 1] / 1e3
    print("pressure on the wall above the corner [kPa]\n  mm    at rest   emptying   emptying / vertical stress")
    for row in zip((z[k][order] - Y_CORNER) * 1e3, *pressure, pressure[-1] / vertical):
        print("%4.0f   %7.2f   %8.2f   %6.2f" % row)
    height, p = (z[k][order] - Y_CORNER) * 1e3, pressure[-1]
    low = int(np.argmin(p))
    top = low + int(np.argmax(p[low:]))
    back = np.interp(0.9 * p[top], p[low:top + 1], height[low:top + 1])
    print(f"emptying: lowest {p[low]:.2f} kPa at {height[low]:.0f} mm, {p[top]:.2f} kPa above it; "
          f"90 % of that at {back:.0f} mm above the corner")
    print(f"least ratio of pressure to vertical stress in yielding sand that slides down the wall: {k_cylinder(PHI, friction):.2f}")


def profile(z, dist, vol, s, path):
    """Every row: height, pressure normal to the wall in the element beside it, mean vertical stress."""
    level, row = np.unique(z.round(6), return_inverse=True)
    vertical = -np.bincount(row, vol * s[:, 1]) / np.bincount(row, vol) / 1e3
    order = np.lexsort((dist, row))
    k = order[np.r_[True, np.diff(row[order]) > 0]]
    cone = level < Y_CORNER
    c, t = np.where(cone, math.cos(ANGLE), 1.0), np.where(cone, math.sin(ANGLE), 0.0)
    normal = -(s[k, 0] * c * c + s[k, 1] * t * t - 2 * s[k, 3] * c * t) / 1e3
    np.savetxt(path, np.c_[level, normal, vertical], fmt="%8.4f %8.3f %8.3f", header="Silo of tutorials/solid/largeSilo at "
               "rest, finite elements (tests/validation/silo/rest_fe.py --silo large)\nheight [m], stress normal to the "
               "wall beside it [kPa], vertical stress, mean of the section [kPa]")


def main():
    global R, R_OUT, H_CYL, Y_CORNER, ANGLE, RHO, E, PHI
    parser = argparse.ArgumentParser(description="Couto's silo at rest, finite elements")
    parser.add_argument("--columns", type=int, default=50, help="elements across the radius")
    parser.add_argument("--steps", type=int, default=14000, help="relaxation steps per layer")
    parser.add_argument("--layers", type=int, default=1, help="layers the silo is filled in")
    parser.add_argument("--friction", type=float, default=0.2, help="friction of the wall")
    parser.add_argument("--law", choices=LAWS, default="druckerPrager", help="strength of the bed")
    parser.add_argument("--silo", choices=("couto", "small", "large"), default="couto",
                        help="small: radius 0.2 m, outlet radius 0.08 m; large: tutorials/solid/largeSilo")
    parser.add_argument("--write", default="finite-elements.txt", help="file for the rows of the large silo")
    parser.add_argument("--emptying", type=float, default=0.0, help="lower the outlet floor by this much after the rest [mm]")
    a = parser.parse_args()
    if a.silo == "small":
        R, R_OUT, H_CYL = 0.2, 0.08, 0.45
        Y_CORNER = (R - R_OUT) / math.tan(ANGLE)
    if a.silo == "large":
        R, R_OUT, H_CYL, ANGLE, a.friction = 2.0, 0.2, 8.0, math.radians(25), 0.40
        RHO, E, PHI = 1370.0, 10e6, math.radians(36)
        Y_CORNER = (R - R_OUT) / math.tan(ANGLE)
    at_rest = []
    z, dist, vol, s = solve(a.columns, a.steps, a.layers, a.friction, a.law, a.emptying / 1e3, at_rest)
    h = R / a.columns
    if a.silo == "large":
        profile(z, dist, vol, s, a.write)
        return
    if a.emptying:
        above_corner(z, dist, at_rest + [s], h, a.friction)
    if a.emptying or a.silo == "small":
        return
    print(f"corner at {Y_CORNER:.3f} m; vertical stress [kPa]\nheight   next to the wall   section")
    for at in (2.0, 1.5, 1.0, 0.8, 0.7, 0.6, 0.55, 0.52, 0.5, 0.485, 0.465, 0.45, 0.4, 0.3, 0.2):
        row = abs(z - at) < max(0.013, 0.6 * h)
        near = row & (dist < max(0.0125, h))
        wall, section = (-(vol * s[:, 1])[k].sum() / vol[k].sum() / 1e3 for k in (near, row))
        print(f"{at:5.3f}   {wall:12.2f}   {section:12.2f}")
    print("pressure normal to the wall at Couto's load cells [kPa]\ncell  height   here   measured at rest")
    for name, at, measured in CELLS:
        k = (abs(z - at) < max(0.025, 0.6 * h)) & (dist < max(0.0125, h))
        rr, zz, _, rz = (-(vol[k, None] * s[k]).sum(0) / vol[k].sum() / 1e3)
        if at < Y_CORNER:
            c, t = math.cos(ANGLE), math.sin(ANGLE)
            rr = rr * c * c + zz * t * t - 2 * rz * c * t
        print(f"{name}   {at:5.3f}   {rr:5.2f}   {measured}")


if __name__ == "__main__":
    main()
