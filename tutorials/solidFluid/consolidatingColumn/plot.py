# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""Plots for the consolidatingColumn tutorial (WP TU.2, gas pack test 3).

Run after ./Allrun (needs numpy and matplotlib):

    python3 plot.py

Writes profiles.png (pore pressure down the column at T = 0.05, 0.1, 0.2,
0.5 and 1 against Terzaghi's series), degree.png (degree of consolidation
U(T) = 1 - mean(p)/p_i against Terzaghi) and results.txt.
"""

import math
import os
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, SURFACE, SERIES, SERIES2 = "#1f1f1e", "#6b6b68", "#fcfcfb", "#c2410c", "#2a78d6"
R_AIR, P0, T_GAS = 287.05, 101325.0, 293.15
MU = 1.716e-5 * (T_GAS / 273.15) ** 1.5 * (273.15 + 110.4) / (T_GAS + 110.4)   # Sutherland
RHO_G = P0 / (R_AIR * T_GAS)


def read_internal(path, n):
    """Internal field of an ascii OpenFOAM field file (n values)."""
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        v = m.group(1).strip("() ").split()
        return np.tile(np.array(v, float), (n, 1)).squeeze()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", txt)
    body = txt[m.end():]
    rows = re.findall(r"\(([^()]*)\)|([-+0-9.eE]+)", body[:body.index("\n)")])
    if rows and rows[0][0]:
        return np.array([r[0].split() for r in rows[:n]], float)
    return np.array([r[1] for r in rows[:n]], float)


def patch_gradient(path, patch):
    """Mean gradient of a fixedGradient patch of a field file."""
    txt = open(path).read()
    blk = txt[txt.index(patch, txt.index("boundaryField")):]
    m = re.search(r"gradient\s+(?:uniform\s+([-+0-9.eE]+)|nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\))", blk)
    return float(m.group(1)) if m.group(1) else float(np.mean(np.array(m.group(2).split(), float)))


def times(case=HERE):
    """Write times of a case, sorted (as strings)."""
    out = []
    for d in os.listdir(case):
        try:
            if float(d) > 0 and os.path.isfile(f"{case}/{d}/p"):
                out.append(d)
        except ValueError:
            pass
    return sorted(out, key=float)


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.grid(color="#e4e4e0", lw=0.6)


# The case (as system/blockMeshDict, constant/materialProperties, gasProperties)
H, NY = 1.0, 80
D, E = 1.0e-4, 0.40
E_MOD, NU, Q = 1.0e6, 0.3, 2000.0
M = E_MOD * (1 - NU) / ((1 + NU) * (1 - 2 * NU))         # constrained modulus
K = E ** 3 * D ** 2 / (150 * (1 - E) ** 2)               # Ergun (Kozeny-Carman) permeability
C_V = K / (MU * (E / P0 + 1 / M))                        # consolidation coefficient [m^2/s]
P_I = Q * (1 / M) / (E / P0 + 1 / M)                     # undrained pore pressure [Pa]


def series_p(z, T, terms=200):
    """p / p_i at depth z/H below the drained top (Terzaghi 1943)."""
    s = 0.0
    for m in range(terms):
        a = (2 * m + 1) * math.pi / 2
        s = s + 2 / a * np.sin(a * z) * math.exp(-a * a * T)
    return s


def series_U(T, terms=200):
    return 1 - sum(2 / ((2 * m + 1) * math.pi / 2) ** 2
                   * math.exp(-((2 * m + 1) * math.pi / 2) ** 2 * T) for m in range(terms))


def main():
    y = (np.arange(NY) + 0.5) * H / NY
    z = (H - y) / H
    rows = []
    for t in times():
        p = read_internal(f"{HERE}/{t}/p", NY) / P_I
        T = C_V * float(t) / H ** 2
        rows.append((T, 1 - p.mean(), series_U(T), p))
    lines = [f"c = {C_V:.4f} m^2/s, p_i = {P_I:.2f} Pa (load {Q:g} Pa)"]

    fig, ax = plt.subplots(figsize=(6, 4.6), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    zz = np.linspace(0, 1, 200)
    cols = plt.cm.viridis(np.linspace(0.05, 0.85, 5))
    for k, Tw in enumerate((0.05, 0.1, 0.2, 0.5, 1.0)):
        T, U, Ut, p = min(rows, key=lambda r: abs(r[0] - Tw))
        ax.plot(series_p(zz, T), zz, color=cols[k], lw=1.2, ls="--")
        ax.plot(p[::2], z[::2], "o", ms=3.5, color=cols[k], label=f"T = {T:.3g}")
        err = np.abs(p - series_p(z, T)).max()
        lines.append(f"T = {T:.4f}: U {U:.4f}, Terzaghi {Ut:.4f} ({100 * (U / Ut - 1):+.2f} %), "
                     f"profile largest error {err:.4f} p_i")
    ax.invert_yaxis()
    ax.set_xlabel("pore pressure p / p_i")
    ax.set_ylabel("depth below the drained top z / H")
    ax.set_xlim(0, 1.05)
    ax.legend(frameon=False, fontsize=9, title="celFoam (dots), Terzaghi (dashed)",
              title_fontsize=9, loc="upper right")
    ax.set_title("Gas pressure leaving a loaded powder column", fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(f"{HERE}/profiles.png")

    fig, ax = plt.subplots(figsize=(6, 4), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    TT = np.logspace(-3, 0.05, 200)
    ax.semilogx(TT, [series_U(T) for T in TT], color=INK, lw=1.2, ls="--", label="Terzaghi (1943)")
    a = np.array([(r[0], r[1]) for r in rows])
    ax.semilogx(a[:, 0], a[:, 1], "o", ms=5, color=SERIES, label="celFoam")
    ax.set_xlabel(r"time factor $T = c\,t/H^2$")
    ax.set_ylabel("degree of consolidation U")
    ax.set_ylim(0, 1.02)
    ax.legend(frameon=False, fontsize=9)
    sel = [r for r in rows if r[0] >= 0.05 - 1e-6]
    worst = max(abs(r[1] / r[2] - 1) for r in sel)
    ax.set_title(f"From T = 0.05: within {100 * worst:.2f} % of Terzaghi",
                 fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(f"{HERE}/degree.png")
    lines.append(f"worst U error from T = 0.05: {100 * worst:.2f} %")
    msg = "\n".join(lines) + "\n"
    open(f"{HERE}/results.txt", "w").write(msg)
    print(msg, end="")


if __name__ == "__main__":
    main()
