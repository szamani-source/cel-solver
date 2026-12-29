#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-28
"""Vertical wall stress of a conical silo at rest from a small finite element model.

An independent check of celFoam's state before the outlet opens: it shares no code with the
solver. Used for the page "Couto silo" of the manual (docs/manual/validation-couto.html).

    python3 tests/validation/silo/rest_fe.py                            50 columns, about 60 s
    python3 tests/validation/silo/rest_fe.py --columns 25 --steps 2500 --layers 20
    python3 tests/validation/silo/rest_fe.py --columns 25 --steps 7000 --friction 0.28

`--layers` fills the silo from the outlet up in layers of equal height: a layer has neither weight
nor stiffness before its turn, and the bed comes to rest before the next one (`--steps` is per
layer). With 1 the weight comes on in the full silo, as in the tutorial. `--friction` is that of
the wall. Decision 0204 has the results.

Axisymmetric 4-node elements with one integration point and stiffness hourglass control, small
strain. The weight is raised slowly and the bed is brought to rest by explicit relaxation (scaled
masses, local damping). Material as in tutorials/solid/coutoHopper: Drucker-Prager with the
plane-strain fit, no cohesion, no tension. The wall is frictional and the bed may leave it. The
outlet floor holds the vertical motion only. Pressures are printed compression positive.
"""
import argparse
import math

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


def solve(columns, steps, layers, friction):
    x, quads, nodes, y, wall = mesh(columns)
    n = len(x)
    r, z = x[quads, 0], x[quads, 1]
    area = ((r[:, 2] - r[:, 0]) * (z[:, 3] - z[:, 1]) - (r[:, 3] - r[:, 1]) * (z[:, 2] - z[:, 0])) / 2
    rc, zc = r.mean(1), z.mean(1)
    vol = area * rc
    br = np.stack([z[:, 1] - z[:, 3], z[:, 2] - z[:, 0], z[:, 3] - z[:, 1], z[:, 0] - z[:, 2]], 1) / (2 * area)[:, None]
    bz = np.stack([r[:, 3] - r[:, 1], r[:, 0] - r[:, 2], r[:, 1] - r[:, 3], r[:, 2] - r[:, 0]], 1) / (2 * area)[:, None]
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    bulk = lam + 2 * mu / 3
    size = (br**2).sum(1) + (bz**2).sum(1)
    pattern = np.array([1.0, -1.0, 1.0, -1.0])
    gamma = pattern - (r @ pattern)[:, None] * br - (z @ pattern)[:, None] * bz
    k_hour = HOURGLASS * mu * vol * size
    a_phi, a_psi = plane_strain_slope(PHI), plane_strain_slope(PSI)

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
    for step in range(steps * layers):
        k = step // steps
        load = min(1.0, (step - k * steps + 1) / (0.6 * steps))
        weight = filled[k] + load * parts[k]
        there = layer <= k
        vr, vz = v[quads, 0], v[quads, 1]
        err, ezz, ehh = (br * vr).sum(1), (bz * vz).sum(1), vr.mean(1) / rc
        for i, e in enumerate((err, ezz, ehh)):
            s[:, i] += there * (lam * (err + ezz + ehh) + 2 * mu * e)
        s[:, 3] += there * mu * (bz * vr + br * vz).sum(1)
        # return to the cone, or to zero stress beyond its tip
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
        v[floor, 1] = 0
        v[floor[-1]] = 0
        u += v
    print(f"out of balance / weight: {abs(f).sum() / weight.sum():.1e}")
    return zc, np.interp(zc, y, wall) - rc, vol, s


def main():
    parser = argparse.ArgumentParser(description="Couto's silo at rest, finite elements")
    parser.add_argument("--columns", type=int, default=50, help="elements across the radius")
    parser.add_argument("--steps", type=int, default=14000, help="relaxation steps per layer")
    parser.add_argument("--layers", type=int, default=1, help="layers the silo is filled in")
    parser.add_argument("--friction", type=float, default=0.2, help="friction of the wall")
    a = parser.parse_args()
    z, dist, vol, s = solve(a.columns, a.steps, a.layers, a.friction)
    h = R / a.columns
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
