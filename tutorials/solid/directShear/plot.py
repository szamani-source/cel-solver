# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""directShear: plot tau/sigma against travel for the shear box and the wall shear test, and the
tau-sigma line of the three shear box loads against the Mohr-Coulomb strength.

    python3 plot.py      # after ./Allrun; writes shear.png
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "..", "tools")
if not os.path.isdir(TOOLS):
    TOOLS = os.path.join(os.environ.get("CELFOAM_DIR", ""), "tools")
sys.path.insert(0, TOOLS)
import virtual_shear  # noqa: E402

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4))
sig, tau = [], []
for c, colour in (("sb25", "C0"), ("sb50", "C1"), ("sb100", "C2"), ("ws15", "C3")):
    lt, data = virtual_shear.read(os.path.join(HERE, c))
    s = virtual_shear.summarise(lt, data)
    d = [r for r in data if r[1] > 0]
    label = ("wall shear, 50 kPa" if c == "ws15"
             else "shear box, %.0f kPa" % (s["normalStress"] / 1e3))
    a.plot([r[1] * 1e3 for r in d], [r[3] for r in d], colour, lw=1, label=label)
    a.axhline(s["expected"], color=colour, ls=":", lw=0.8)
    if c != "ws15":
        sig.append(s["normalStress"] / 1e3)
        tau.append(s["residual"] * s["normalStress"] / 1e3)
        print("%s: tau/sigma %.4f, closed form %.4f (%+.2f %%)"
              % (c, s["residual"], s["expected"], 100 * s["error"]))
    else:
        print("%s: tau/sigma %.4f, tan(wall friction) %.4f (%+.2f %%)"
              % (c, s["residual"], s["expected"], 100 * s["error"]))
a.set_xlabel("travel of the upper frame (mm)")
a.set_ylabel("tau / sigma_n")
a.set_ylim(0, 0.7)
a.legend(fontsize=8, loc="lower right")
a.set_title("dotted: closed form (sin phi, tan wall friction)", fontsize=9)

n = len(sig)
ms, mt = sum(sig) / n, sum(tau) / n
k = sum((x - ms) * (y - mt) for x, y in zip(sig, tau)) / sum((x - ms) ** 2 for x in sig)
c0 = mt - k * ms
x = [0, 110]
b.plot(sig, tau, "ko", label="celFoam, end of the test")
b.plot(x, [c0 + k * v for v in x], "k-", lw=0.8,
       label="fit: tau/sigma %.3f, intercept %.2f kPa" % (k, c0))
b.plot(x, [0.5 * v for v in x], "C1--", lw=1, label="Mohr-Coulomb, phi 30, psi 0: 0.5")
b.set_xlabel("normal stress (kPa)")
b.set_ylabel("shear stress (kPa)")
b.set_xlim(0, 110)
b.set_ylim(0, 60)
b.legend(fontsize=8, loc="upper left")
print("fit: tau/sigma %.4f (%+.2f %% against 0.5), intercept %.2f kPa" % (k, 200 * k - 100, c0))
fig.tight_layout()
fig.savefig(os.path.join(HERE, "shear.png"), dpi=120)
print("shear.png written")
