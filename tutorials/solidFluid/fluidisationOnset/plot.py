# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""Plots for the fluidisationOnset tutorial (WP TU.2, gas pack test 2).

Run after ./Allrun (needs numpy and matplotlib):

    python3 plot.py

Writes pressure.png (pressure drop over the bed against the air speed, with
the bed's weight, the drag law's line and Wen and Yu's U_mf), bed.png (the
bed at the start and at the end of the ramp) and results.txt (U_mf from the
run: where the fitted pressure drop before the lift reaches the weight).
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


# The case (as system/blockMeshDict, initFields.py, constant/*)
NX, NY, DX, NB = 8, 40, 2.5e-3, 20
HB = NB * DX
D, E_MF, RHO_P, RHO_B, G = 2.0e-4, 0.38, 2650.0, 1643.0, 9.81
U_END, T_RAMP = 0.048249359136650245, 0.28
W_BED = RHO_B * G * HB                                   # weight per area [Pa]
AR = RHO_G * (RHO_P - RHO_G) * G * D ** 3 / MU ** 2
U_WY = (math.sqrt(33.7 ** 2 + 0.0408 * AR) - 33.7) * MU / (RHO_G * D)   # Wen and Yu (1966)
A = 150 * MU * (1 - E_MF) ** 2 / (E_MF ** 3 * D * D)
B = 1.75 * RHO_G * (1 - E_MF) / (E_MF ** 3 * D)


def state(t):
    n = NX * NY
    p = read_internal(f"{HERE}/{t}/p", n)
    pb = float(p[:NX].mean() + patch_gradient(f"{HERE}/{t}/p", "bottom") * DX / 2)
    U = read_internal(f"{HERE}/{t}/U", n)
    rho = read_internal(f"{HERE}/{t}/rho", n)
    y = (np.repeat(np.arange(NY), NX) + 0.5) * DX
    m = rho.sum()
    return pb, float((rho * U[:, 1]).sum() / m), float((rho * y).sum() / m)


def main():
    rows = []
    for t in times():
        u = U_END * min(float(t), T_RAMP) / T_RAMP
        rows.append((float(t), u) + state(t))
    a = np.array(rows)
    k = int(np.argmax(a[:, 2] >= 0.85 * W_BED)) if (a[:, 2] >= 0.85 * W_BED).any() else len(a)
    lo = a[:k]
    lo = lo[lo[:, 1] > 0]
    c1, c2 = np.linalg.lstsq(np.vstack([lo[:, 1], lo[:, 1] ** 2]).T, lo[:, 2], rcond=None)[0]
    u_mf = (-c1 + math.sqrt(c1 * c1 + 4 * c2 * W_BED)) / (2 * c2)
    u_law = (-A + math.sqrt(A * A + 4 * B * W_BED / HB)) / (2 * B)
    lines = [f"U_mf from the run {u_mf:.5f} m/s; Wen and Yu {U_WY:.5f} m/s ({100 * (u_mf / U_WY - 1):+.2f} %); "
             f"drag law (Ergun at e = {E_MF}) {u_law:.5f} m/s",
             f"bed weight {W_BED:.2f} Pa; centre of mass rose {1e3 * (a[-1, 4] - a[0, 4]):.2f} mm by {a[-1, 0]:g} s"]

    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    uu = np.linspace(0, U_END, 200)
    ax.plot(uu * 1e3, (A * uu + B * uu * uu) * HB, color=MUTED, lw=1.0, ls=":", label="Ergun, packed bed")
    ax.axhline(W_BED, color=INK, lw=1.0, ls="--", label="bed weight per area")
    ax.axvline(U_WY * 1e3, color=SERIES2, lw=1.0, label=f"Wen and Yu U_mf = {U_WY * 1e3:.1f} mm/s")
    ax.plot(a[:, 1] * 1e3, a[:, 2], "o", ms=3.5, color=SERIES, label="celFoam, floor pressure")
    ax.set_xlabel("superficial air speed U [mm/s]")
    ax.set_ylabel("pressure drop over the bed [Pa]")
    ax.set_ylim(0, 1.25 * W_BED)
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    ax.set_title(f"Onset of fluidisation: U_mf {u_mf * 1e3:.2f} mm/s, {100 * (u_mf / U_WY - 1):+.1f} % of Wen and Yu",
                 fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(f"{HERE}/pressure.png")

    ts = times()
    pick = [ts[0], min(ts, key=lambda t: abs(float(t) - U_WY / U_END * T_RAMP)), ts[-1]]
    fig, axs = plt.subplots(1, 3, figsize=(6.4, 4.2), dpi=150, sharey=True)
    fig.patch.set_facecolor(SURFACE)
    for ax, t in zip(axs, pick):
        r = read_internal(f"{HERE}/{t}/rho", NX * NY).reshape(NY, NX)
        im = ax.imshow(r, origin="lower", cmap="cividis", vmin=0, vmax=RHO_B * 1.05,
                       extent=(0, NX * DX * 1e3, 0, NY * DX * 1e3))
        u = U_END * min(float(t), T_RAMP) / T_RAMP
        ax.set_title(f"t = {float(t):.3g} s\nU = {u * 1e3:.1f} mm/s", fontsize=9, color=INK)
        ax.set_xlabel("x [mm]", color=INK)
        ax.tick_params(colors=MUTED, labelsize=8)
    axs[0].set_ylabel("height [mm]", color=INK)
    cb = fig.colorbar(im, ax=axs, pad=0.02, shrink=0.85)
    cb.set_label("bulk density [kg/m3]", color=INK)
    cb.ax.tick_params(colors=MUTED, labelsize=8)
    fig.savefig(f"{HERE}/bed.png", bbox_inches="tight")
    msg = "\n".join(lines) + "\n"
    open(f"{HERE}/results.txt", "w").write(msg)
    print(msg, end="")


if __name__ == "__main__":
    main()
