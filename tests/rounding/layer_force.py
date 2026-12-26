# Author: Sia Zamani, first version 2026-12-24, celFoam 2.3.0 of 2026-12-26
"""Along-wall force in the wall layer of a silo with a rounded transition
(decision 0165).

Reads the cell table of a celVoidCheck case built by rounding_layer_checks.py
and works in the frame of the wall: t along the wall, downward, n into the
material. Stresses are positive in compression here, in kPa.

    layer_force.py CASE TIME [RADIUS]

prints, for heights along the wall, the stresses in bands of distance from
the wall and the extra along-wall force of the first 8 mm over the band from
8 to 12 mm.
"""
import glob
import math
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "../hopper"), os.path.join(here, "../void")]
import buffered_case as bc  # noqa: E402

# columns of cells.dat: x y alpha rho Ux Uy sxx syy sxy szz open
X, Y, ALPHA, SXX, SYY, SXY, SZZ, OPEN = 0, 1, 2, 6, 7, 8, 9, 10
W = 0.008        # width of the wall layer the force is taken over [m]


class Layer:
    def __init__(self, case, time, geometry, radius=0.05):
        """Cells of `case` at `time` with their distance from the wall
        profile of `geometry` (a rounding of `radius` at the transition)."""
        old, bc.R_TRANS = bc.R_TRANS, radius
        try:
            prof = bc.inner_profile(geometry)
        finally:
            bc.R_TRANS = old
        files = sorted(glob.glob(f"{case}/cells_{time}.dat*"))
        if not files:
            raise RuntimeError(f"no cells_{time}.dat in {case}")
        a = np.vstack([np.loadtxt(f) for f in files])
        a[:, X] /= math.cos(math.radians(bc.hc.THETA))
        a = a[(a[:, OPEN] > 1e-3) & (a[:, ALPHA] > 0.5)]
        # nearest point of the profile and its tangent, in chunks to bound memory
        p0, d = prof[:-1][None], (prof[1:] - prof[:-1])[None]
        dist = np.empty(len(a))
        tg = np.empty((len(a), 2))
        for s in range(0, len(a), 4000):
            x = a[s:s + 4000, :2]
            u = np.clip(((x[:, None] - p0) * d).sum(2) / (d ** 2).sum(2), 0, 1)
            r = np.sqrt(((p0 + u[..., None] * d - x[:, None]) ** 2).sum(2))
            i = r.argmin(1)
            dist[s:s + 4000] = r[np.arange(len(x)), i]
            tg[s:s + 4000] = d[0][i] / np.linalg.norm(d[0][i], axis=1)[:, None]
        tg = np.where(tg[:, 1:2] > 0, -tg, tg)                 # down the wall
        nn = np.column_stack([-tg[:, 1], tg[:, 0]])
        nn = np.where(nn[:, 0:1] > 0, -nn, nn)                 # into the material

        def comp(u, v):
            return (a[:, SXX] * u[:, 0] * v[:, 0] + a[:, SYY] * u[:, 1] * v[:, 1]
                    + a[:, SXY] * (u[:, 0] * v[:, 1] + u[:, 1] * v[:, 0]))
        self.y, self.w, self.dist = a[:, Y], a[:, OPEN], dist
        self.stt = -comp(tg, tg) / 1e3
        self.snn = -comp(nn, nn) / 1e3
        self.tau = comp(tg, nn) / 1e3
        self.arc = (prof[:, 1].min(), prof[:, 1].max(), prof)

    def band(self, q, y, lo, hi, hy=0.004):
        """Mean of q over the cells within hy of height y whose distance from
        the wall lies in [lo, hi), weighted by the open fraction."""
        m = (abs(self.y - y) < hy) & (self.dist >= lo) & (self.dist < hi)
        return (q[m] * self.w[m]).sum() / self.w[m].sum() if m.any() else float("nan")

    def extra_force(self, y):
        """Along-wall force [N/m] the first W carry above the band W to 1.5 W."""
        b = self.band(self.stt, y, W, 1.5 * W)
        return 1e3 * sum(0.5 * W * (self.band(self.stt, y, lo, lo + 0.5 * W) - b)
                         for lo in (0.0, 0.5 * W))

    def force(self, y):
        """Along-wall force [N/m] of the first W."""
        return 1e3 * sum(0.5 * W * self.band(self.stt, y, lo, lo + 0.5 * W)
                         for lo in (0.0, 0.5 * W))


def table(layer, ys):
    print("height | extra force N/m | s_tt 0-4, 8-12 mm | s_nn 0-4 mm | "
          "tau/s_nn at 0-2 mm, at 6-10 mm")
    for y in ys:
        sn = layer.band(layer.snn, y, 0, 0.004)
        print("%.3f | %6.1f | %5.2f %5.2f | %5.2f | %5.2f %5.2f"
              % (y, layer.extra_force(y), layer.band(layer.stt, y, 0, 0.004),
                 layer.band(layer.stt, y, 0.008, 0.012), sn,
                 layer.band(layer.tau, y, 0, 0.002) / sn,
                 layer.band(layer.tau, y, 0.006, 0.010) / sn))


if __name__ == "__main__":
    import rounding_layer_checks as rc
    radius = float(sys.argv[3]) if len(sys.argv) > 3 else 0.05
    table(Layer(sys.argv[1], sys.argv[2], rc.geometry(), radius),
          np.arange(0.216, 0.118, -0.004))
