#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""Wall and section stresses of a conical silo after Janssen, Walters and Nedderman.

The reference curves for a cylinder of radius R on a cone that ends in an outlet of radius
Rout at y = 0 (y up). Pressures are COMPRESSION POSITIVE (the solver is tension positive).

Usage:
    python3 tools/conical_silo_theory.py                       # Couto silo, table over height
    python3 tools/conical_silo_theory.py --model dp            # friction of the solver's Drucker-Prager cone
    python3 tools/conical_silo_theory.py --rounding 0.05       # transition rounded with this radius
    python3 tools/conical_silo_theory.py --rate 118 --rise 0   # inertia of a discharge, kg/s and kg/s2
    python3 tools/conical_silo_theory.py --plane               # slot on a wedge hopper, half widths, rate per metre
    python3 tools/conical_silo_theory.py --radial              # also the radial stress field of the flowing cone
    python3 tools/conical_silo_theory.py --check               # published values and internal checks

Method (Nedderman 1992, Statics and Kinematics of Granular Materials, ch. 5 and 8; decision 0169):
horizontal slices, s = mean vertical stress of the slice.

    cylinder, active state     ds/dz = rho (g - a) - (2 mu K / R) s          (z down)
    cone, passive state        ds/dz = rho (g - a) - (2 / r) (tan(al) (D - 1) + B D) s

    K   wall normal / vertical stress in the cylinder (material and wall slip)
    B   shear on a horizontal plane / vertical stress, both at the cone wall
    F   wall normal / vertical stress at the cone wall
    D   vertical stress at the wall / mean of the slice (Walters: horizontal stress uniform,
        shear linear in r, material yielding everywhere)
    al  local wall angle from the vertical, r local radius
    a   downward acceleration of the slice, from the discharge rate

A plane silo (--plane: slot of half width R on a wedge hopper) has the same balance with 1 for the
2 in front of the wall terms (perimeter over area 1/r, not 2/r), and D from the mean over a flat slice.

A rounded transition uses the local wall angle. Without inertia and rounding the cone has the
closed form s = s0 (h/h0)^m + rho g h/(m - 1) (1 - (h/h0)^(m-1)), m = 2 B D/tan(al) + 2 (D - 1),
h the height above the apex.

Slices do not know how the stress varies across the cone, so Walters' D is an estimate. The radial
stress field (Jenike 1964; Nedderman 1992, ch. 7) solves both equations of equilibrium with yielding
everywhere and the wall slipping: every stress is proportional to the distance from the apex,
sigma = rho g r f(theta). It holds for mass flow, from the outlet to about half the height of the
cone, where nothing of the load from above is left (`radial_field`, decision 0240). It needs no D.

Limits: every slice moves as one piece, and the state changes at the transition at once. The
theory therefore says nothing about how the stress spreads over the last centimetres above and
below the corner.
"""

import argparse
import math
import sys

import numpy as np

G = 9.81


def friction(phi, model="mc", state="cylinder"):
    """Friction angle in the plane of the wall (rad). For the solver's Drucker-Prager cone
    (fit plane_strain) it depends on the state: triaxial compression in the cylinder (one major
    stress), extension in the converging cone (two major stresses)."""
    if model == "mc":
        return phi
    t = math.tan(phi)
    M = 3.0 * math.sqrt(3.0) * t / math.sqrt(9.0 + 12.0 * t * t)
    return math.asin(3.0 * M / (6.0 + M if state == "cylinder" else 6.0 - M))


def k_cylinder(phi, mu):
    """Wall normal / vertical stress, active state with the wall slipping."""
    s, c2 = math.sin(phi), math.cos(phi) ** 2
    return (1.0 + s * s - 2.0 * math.sqrt(s * s - mu * mu * c2)) / (4.0 * mu * mu + c2)


def cone_factors(al, phi, mu, n=4000, plane=False):
    """B, F, D of the passive state at a wall inclined by al to the vertical."""
    s = math.sin(phi)
    d = math.atan(mu)
    b = d + math.asin(math.sin(d) / s)
    c = math.cos(2.0 * al + b)
    B = s * math.sin(2.0 * al + b) / (1.0 - s * c)
    F = (1.0 + s * math.cos(b)) / (1.0 - s * c)
    ratio = (1.0 + s * c) / (1.0 - s * c)      # horizontal / vertical stress at the wall
    x = (np.arange(n) + 0.5) / n               # radius of the slice / r
    t = x * B / ratio                          # shear for a unit horizontal stress
    q, c2 = 1.0 + s * s, 1.0 - s * s
    sv = (q - np.sqrt(np.maximum(q * q - c2 * (c2 + 4.0 * t * t), 0.0))) / c2
    return B, F, (1.0 / ratio) / float(((1.0 if plane else 2.0 * x) * sv).mean())


def radial_field(al, phi, mu, plane=False, n=400):
    """Stress of the cone in mass flow over rho g: section mean of the vertical stress per metre of
    height above the apex, and vertical stress and normal stress at the wall per metre of distance
    from the apex. None where no such field exists (the wall is too flat or too rough: funnel flow).

    p = rho g r s(theta) is half the sum of the two stresses in the plane, a(theta) the angle of the
    larger one from the perpendicular of the ray: a = 0 on the axis and a_w at the wall. In the
    cone the hoop stress equals the larger stress, as material converges to the axis."""
    S = math.sin(phi)
    d = math.atan(mu)
    if math.sin(d) >= S:
        return None
    a_w = 0.5 * (d + math.asin(math.sin(d) / S))
    hoop = 0.0 if plane else 1.0

    def slope(t, s, a):
        c, q = math.cos(2 * a), math.sin(2 * a)
        srr, stt, tau = s * (1 - S * c), s * (1 + S * c), -s * S * q
        # along the ray and across it; s' and a' follow from the two
        r1 = -((2 + hoop) * srr - stt - hoop * s * (1 + S) + hoop * tau / math.tan(t) + math.cos(t))
        r2 = -((3 + hoop) * tau + hoop * (stt - s * (1 + S)) / math.tan(t) - math.sin(t))
        m11, m12, m21, m22 = -S * q, -2 * s * S * c, 1 + S * c, -2 * s * S * q
        det = m11 * m22 - m12 * m21
        return (r1 * m22 - m12 * r2) / det, (m11 * r2 - m21 * r1) / det

    def shoot(s0):
        """Integrate from the axis with the stress s0 there; a at the wall is too small or too large"""
        e = 2 + 3 * hoop
        a1 = (1 + s0 * (1 - (3 + 2 * hoop) * S)) / ((2 + 2 * hoop) * S * s0) if e else 0.0
        h = al / n
        t, s, a = 1e-6 * al, s0, a1 * 1e-6 * al
        out = [(0.0, s0, 0.0)]
        for i in range(n):
            k = (i + 1) * h - t
            f1 = slope(t, s, a)
            f2 = slope(t + k / 2, s + k / 2 * f1[0], a + k / 2 * f1[1])
            f3 = slope(t + k / 2, s + k / 2 * f2[0], a + k / 2 * f2[1])
            f4 = slope(t + k, s + k * f3[0], a + k * f3[1])
            s += k / 6 * (f1[0] + 2 * f2[0] + 2 * f3[0] + f4[0])
            a += k / 6 * (f1[1] + 2 * f2[1] + 2 * f3[1] + f4[1])
            t += k
            if not (s > 0 and abs(a) < math.pi / 4):
                return None
            out.append((t, s, a))
        return np.array(out)

    # from the largest stress the axis can have (a = 0 there) downwards, until the wall slips
    top = 1.0 / ((3 + 2 * hoop) * S - 1)
    hi, lo = None, None
    for s0 in top * np.linspace(1.0, 0.0, 400)[:-1]:
        f = shoot(s0)
        if f is None or f[-1, 2] >= a_w:
            lo = s0
            break
        hi = s0
    if hi is None or lo is None:
        return None
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        f = shoot(mid)
        lo, hi = (mid, hi) if f is None or f[-1, 2] >= a_w else (lo, mid)
    f = shoot(hi)
    if f is None or abs(f[-1, 2] - a_w) > 1e-4:
        return None
    t, s, a = f.T
    c, q = np.cos(2 * a), np.sin(2 * a)
    srr, stt, tau = s * (1 - S * c), s * (1 + S * c), -s * S * q
    vert = srr * np.cos(t) ** 2 + stt * np.sin(t) ** 2 - 2 * tau * np.sin(t) * np.cos(t)
    x = np.tan(t)
    w = np.ones_like(x) if plane else x
    trap = lambda g: float((0.5 * (g[1:] + g[:-1]) * np.diff(x)).sum())
    return trap(w * vert / np.cos(t)) / trap(w), float(vert[-1]), float(stt[-1])


class ConicalSilo:
    def __init__(self, R=0.5, Rout=0.175, angle=34.3, Hcyl=2.0, rho=856.0, mu=0.2, phi=30.17,
                 model="mc", rounding=0.0, plane=False):
        self.plane, self.p = plane, 1.0 if plane else 2.0    # perimeter / area = p / r
        self.R, self.Rout, self.rho, self.mu, self.rounding = R, Rout, rho, mu, rounding
        self.al = math.radians(angle)
        ta = math.tan(self.al)
        self.y_corner = (R - Rout) / ta
        self.y_top = self.y_corner + Hcyl
        phi = math.radians(phi)
        self.K = k_cylinder(friction(phi, model), mu)
        self.phi_cone = friction(phi, model, "cone")
        self.lam = R / (self.p * self.K * mu)
        self.B, self.F, self.D = cone_factors(self.al, self.phi_cone, mu, plane=plane)
        self.m = self.p * (self.B * self.D / ta + self.D - 1.0)
        self.y_round = (R - rounding - Rout + rounding * math.hypot(1.0, ta)) / ta
        self.y_cone = self.y_round - rounding * math.sin(self.al)
        a = np.linspace(1e-4, self.al, 60)
        self._table = np.array([(x,) + cone_factors(x, self.phi_cone, mu, plane=plane) for x in a])

    def wall(self, y):
        """Radius and angle of the wall at the height y."""
        if y >= self.y_round:
            return self.R, 0.0
        if y >= self.y_cone:
            a = math.asin((self.y_round - y) / self.rounding)
            return self.R - self.rounding * (1.0 - math.cos(a)), a
        return self.Rout + y * math.tan(self.al), self.al

    def factors(self, a):
        return [float(np.interp(a, self._table[:, 0], self._table[:, j])) for j in (1, 2, 3)]

    def stresses(self, rate=0.0, rise=0.0, n=8000):
        """y (up), section mean, vertical stress at the wall, stress normal to the wall (Pa).
        rate is the discharge in kg/s (plane: kg/s per metre), rise its change (inertia of the flow)."""
        Q, dQ = rate / self.rho, rise / self.rho
        y = np.linspace(self.y_top, 0.0, n)
        d = y[0] - y[1]
        out = np.zeros((n, 3))
        s = 0.0
        for i in range(n):
            ym = y[i] if i == 0 else 0.5 * (y[i] + y[i - 1])
            r, a = self.wall(ym)
            A = 2.0 * r if self.plane else math.pi * r * r
            q = self.rho * (G - dQ / A - self.p * (Q / A) ** 2 * math.tan(a) / r)
            if a > 0.0:
                B, F, D = self.factors(a)
                k, vert, norm = self.p * (math.tan(a) * (D - 1.0) + B * D) / r, D, F * D
            else:
                k, vert, norm = 1.0 / self.lam, 1.0, self.K
            if i:
                s = (s * (1.0 - 0.5 * k * d) + q * d) / (1.0 + 0.5 * k * d)
            out[i] = s, vert * s, norm * s
        return y[::-1], out[::-1, 0], out[::-1, 1], out[::-1, 2]

    def closed_form(self, y):
        """Section mean without inertia and rounding."""
        g = self.rho * G
        s0 = g * self.lam * (1.0 - math.exp(-(self.y_top - max(y, self.y_corner)) / self.lam))
        if y >= self.y_corner:
            return s0
        apex = -self.Rout / math.tan(self.al)
        h, h0, m = y - apex, self.y_corner - apex, self.m
        return s0 * (h / h0) ** m + g * h / (m - 1.0) * (1.0 - (h / h0) ** (m - 1.0))

    def radial(self, y):
        """The radial stress field at the heights y of the cone: section mean, vertical stress at the
        wall, stress normal to the wall (Pa); None without mass flow. See `radial_field` for where it holds."""
        f = radial_field(self.al, self.phi_cone, self.mu, self.plane)
        if f is None:
            return None
        z = np.asarray(y, float) + self.Rout / math.tan(self.al)
        g = self.rho * G
        return g * z * f[0], g * z / math.cos(self.al) * f[1], g * z / math.cos(self.al) * f[2]

    def beverloo(self):
        """Beverloo without grain size: C 0.58 (circle), 1.03 (slot, per metre)."""
        c, n = (1.03, 1.5) if self.plane else (0.58, 2.5)
        return c * self.rho * math.sqrt(G) * (2.0 * self.Rout) ** n


def check():
    bad = 0

    def test(name, ok, text):
        nonlocal bad
        bad += not ok
        print(("PASS  " if ok else "FAIL  ") + name + ": " + text)

    # Zheng and Yu 2015, Eqs. 9-10 (Nedderman's closed form) for the Couto silo, docs/spec/conical-hopper.md
    S = ConicalSilo()
    q0 = S.closed_form(S.y_corner)
    for name, v, ref in (("K_A", S.K, 0.338), ("C_p", S.F * S.D, 2.23), ("m", S.m, 3.73),
                         ("Q0 (kPa)", q0 / 1e3, 13.0), ("bottom of the cylinder (kPa)", S.K * q0 / 1e3, 4.4),
                         ("top of the cone (kPa)", S.F * S.D * q0 / 1e3, 29.0)):
        test("published " + name, abs(v / ref - 1.0) < 0.02, "%.3f against %.3f (2 %%)" % (v, ref))
    y, s, _, _ = S.stresses()
    e = max(abs(np.interp(q, y, s) / S.closed_form(q) - 1.0) for q in np.linspace(0.02, 2.2, 60))
    test("slices against the closed form", e < 2e-3, "largest difference %.1e (2e-3)" % e)
    # weight = wall + outlet, for the rounded silo with the tractions of the wall itself
    S = ConicalSilo(model="dp", rounding=0.05)
    y, s, _, n = S.stresses()
    ra = np.array([S.wall(q) for q in y])
    lift = 2 * math.pi * ra[:, 0] * n * (np.tan(ra[:, 1]) + S.mu)
    vol = math.pi * ra[:, 0] ** 2
    trap = lambda f: float((0.5 * (f[1:] + f[:-1]) * np.diff(y)).sum())
    w, c = S.rho * G * trap(vol), trap(lift) + s[0] * vol[0]
    test("weight carried by wall and outlet", abs(c / w - 1.0) < 3e-3, "%.1f N of %.1f N (0.3 %%)" % (c, w))
    a = ConicalSilo(rounding=1e-6).stresses()[1]
    b = ConicalSilo().stresses()[1]
    P = ConicalSilo(model="mc", plane=True)
    y, s, _, n = P.stresses()
    e = max(abs(np.interp(q, y, s) / P.closed_form(q) - 1.0) for q in np.linspace(0.02, 2.2, 60))
    test("plane silo, slices against the closed form", e < 2e-3, "largest difference %.1e (2e-3)" % e)
    P = ConicalSilo(model="mc", plane=True, rounding=0.05)
    y, s, _, n = P.stresses()
    ra = np.array([P.wall(q) for q in y])
    w = P.rho * G * trap(2.0 * ra[:, 0])
    c = trap(2.0 * n * (np.tan(ra[:, 1]) + P.mu)) + s[0] * 2.0 * ra[0, 0]
    test("plane silo, weight carried by walls and outlet", abs(c / w - 1.0) < 3e-3, "%.1f N/m of %.1f N/m (0.3 %%)" % (c, w))
    # the radial stress field carries the weight, and it ends where published charts end mass flow
    for what, al, phi, mu, plane in (("cone", 25.0, 35.1, 0.4, False), ("wedge", 20.0, 35.0, 0.3, True)):
        al = math.radians(al)
        f = radial_field(al, math.radians(phi), mu, plane)
        # slice at the height z: d(mean area)/dz + weight = wall, stresses proportional to z
        p, t = (1.0 if plane else 2.0), math.tan(al)
        wall = p * f[2] / math.cos(al) * (t + mu) / t
        test("radial stress field, balance of a slice of a " + what, abs(((p + 1.0) * f[0] + 1.0) / wall - 1.0) < 1e-4,
             "%.6f (1 to 1e-4)" % (((p + 1.0) * f[0] + 1.0) / wall))
    for phi, wall, ref in ((30.0, 10.0, 44.8), (40.0, 20.0, 27.0), (50.0, 15.0, 32.0)):
        f, w = math.radians(phi), math.radians(wall)
        lim = 90.0 - 0.5 * math.degrees(math.acos((1 - math.sin(f)) / (2 * math.sin(f))) + w
                                        + math.asin(math.sin(w) / math.sin(f)))
        has = [radial_field(math.radians(lim + d), f, math.tan(w)) is not None for d in (-1.5, 1.5)]
        test("limit of mass flow, friction %.0f and wall %.0f deg" % (phi, wall), abs(lim - ref) < 0.1 and has == [True, False],
             "the field ends within 1.5 deg of Jenike's %.1f deg" % lim)
    test("vanishing rounding", np.abs(a - b).max() < 2e-3 * b.max(), "%.1e of the peak (2e-3)" % (np.abs(a - b).max() / b.max()))
    print("ALL PASS" if not bad else "%d FAILED" % bad)
    return bad


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name, v in (("R", 0.5), ("Rout", 0.175), ("angle", 34.3), ("Hcyl", 2.0), ("rho", 856.0),
                    ("mu", 0.2), ("phi", 30.17), ("rounding", 0.0), ("rate", 0.0), ("rise", 0.0)):
        p.add_argument("--" + name, type=float, default=v)
    p.add_argument("--model", choices=("mc", "dp"), default="mc")
    p.add_argument("--plane", action="store_true", help="slot on a wedge hopper; R and Rout are half widths")
    p.add_argument("--radial", action="store_true", help="also the radial stress field of the flowing cone (Jenike)")
    p.add_argument("--check", action="store_true")
    a = p.parse_args(argv)
    if a.check:
        return 1 if check() else 0
    S = ConicalSilo(a.R, a.Rout, a.angle, a.Hcyl, a.rho, a.mu, a.phi, a.model, a.rounding, a.plane)
    y, s, v, n = S.stresses(a.rate, a.rise)
    print("K %.3f, cone: normal/vertical at the wall %.3f, wall/mean %.3f, exponent m %.3f" % (S.K, S.F, S.D, S.m))
    print("Beverloo without grain size, C %s" % ("1.03: %.1f kg/s per metre" if a.plane else "0.58: %.1f kg/s") % S.beverloo())
    f = S.radial(np.linspace(S.y_corner, 0.0, 14)) if a.radial else None
    if a.radial:
        print("\nRadial stress field in the cone (Jenike), valid while it flows, up to about half its height:")
        if f is None:
            print("none: the cone is too flat or its wall too rough for mass flow")
        else:
            print("\n| y (m) | section mean (kPa) | vertical at the wall (kPa) | normal to the wall (kPa) |")
            print("| --- | --- | --- | --- |")
            for q, *v3 in zip(np.linspace(S.y_corner, 0.0, 14), *f):
                print("| %.3f | %.2f | %.2f | %.2f |" % ((q,) + tuple(x / 1e3 for x in v3)))
        print("\nSlices (Janssen, Walters):")
    print("\n| y (m) | section mean (kPa) | vertical at the wall (kPa) | normal to the wall (kPa) |")
    print("| --- | --- | --- | --- |")
    for q in np.linspace(S.y_top, 0.0, 26):
        print("| %.3f | %.2f | %.2f | %.2f |" % ((q,) + tuple(np.interp(q, y, x) / 1e3 for x in (s, v, n))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
