# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""Analysis of the cylindricalSilo tutorials (WP CS.1, decision 0146).

    python3 silo_analysis.py CASE [mesh]

CASE is one of tutorials/{solid,solidFluid,solidFluidThermal}/cylindricalSilo
after ./Allrun. Writes into CASE:

    mesh.png        the mesh (with "mesh": only this)
    wallStress.png  wall normal stress at rest and during discharge against
                    Janssen (Nedderman 1992, ch. 3)
    discharge.png   discharged mass against Beverloo (Nedderman 1992, ch. 10)
    snapshots.png   grain speed and, with gas, the pore pressure or, with
                    temperature, the temperature
    silo.txt        the numbers (also printed), read by test_cylindrical_silo.sh

References (decision 0146):
  Beverloo, Leniger and van de Velde (1961), Chem. Eng. Sci. 15, 260:
      W = C rho_b sqrt(g) (D0 - k d)^2.5, C = 0.58, k = 1.5 (Nedderman 1992,
      eq. 10.4; Barletta et al. 2003, eq. 1)
  Crewdson, Ormond and Nedderman (1977), Powder Technol. 16, 197: with an air
      pressure gradient at the outlet the rate scales as
      sqrt(g + (1/rho_b) dp/dz), i.e. W/W_dry = sqrt(1 + (dp/dz)/(rho_b g))
      (Barletta et al. 2003, eq. 3)
  Janssen (1895), circular section (Nedderman 1992, eq. 3.13):
      sigma_v = rho_b g D/(4 mu_w K) (1 - exp(-4 mu_w K z / D)), sigma_w = K sigma_v
"""
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_cases as mc  # noqa: E402  (geometry and material of the case)

G = 9.81
WEDGE = 360.0 / (2 * mc.THETA)            # wedge to full silo
WINDOW = (mc.T_OPEN + 0.3, mc.T_END)       # steady discharge window [s]
C_BEV, K_BEV = 0.58, 1.5
MU_W = math.tan(math.radians(mc.WALL_FRICTION))
K_ELASTIC = mc.NU / (1 - mc.NU)            # at rest, gravity switched on in an elastic column
K_JAKY = 1 - math.sin(math.radians(mc.PHI))
INK, MUTED, SURFACE = "#1f1f1e", "#6b6b68", "#fcfcfb"
BLUE, ORANGE, GREEN, GREY = "#2a78d6", "#c2410c", "#1f8a4c", "#8a94a1"


# ------------------------------------------------------------------ reading
def read_internal(path, n=None):
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        v = np.array(m.group(1).strip("() ").split(), float)
        return np.tile(v, (n, 1)).squeeze()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    kind, cnt = m.group(1), int(m.group(2))
    body = txt[m.end():]
    if kind == "scalar":
        return np.array(body[:body.index(")")].split(), float)[:cnt]
    w = {"vector": 3, "symmTensor": 6, "tensor": 9}[kind]
    end = body.index("\n)")
    nums = np.array(body[:end].replace("(", " ").replace(")", " ").split(), float)
    return nums.reshape(cnt, w)


def foam_list(path, kind):
    s = open(path).read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    s = re.sub(r"//.*", "", s)
    n = int(re.search(r"^\s*(\d+)\s*\(", s, re.M).group(1))
    body = s[s.index("(") + 1:]
    if kind == "label":
        return np.array(body.split(")")[0].split(), int)[:n]
    if kind == "point":
        return np.array([list(map(float, m.split())) for m in re.findall(r"\(([^()]*)\)", body)[:n]])
    return [list(map(int, m.split())) for m in re.findall(r"\d+\(([^()]*)\)", body)[:n]]


def centres(case):
    if not os.path.exists(f"{case}/0/C"):
        subprocess.run(["postProcess", "-func", "writeCellCentres", "-time", "0"],
                       cwd=case, check=True, stdout=subprocess.DEVNULL)
    C = read_internal(f"{case}/0/C")
    return np.hypot(C[:, 0], C[:, 2]), C[:, 1]


def times(case):
    out = {}
    for d in os.listdir(case):
        if re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{case}/{d}/alpha"):
            out[float(d)] = d
    return dict(sorted(out.items()))


def log_series(case, key):
    """{time: value} of a 'key = value' line in log.celFoam (later lines win)."""
    out = {}
    log = open(f"{case}/log.celFoam").read()
    for chunk in log.split("\nTime = ")[1:]:
        # a run killed and continued from its checkpoint: drop the new banner
        chunk = chunk.split("/*-----")[0]
        m = re.search(rf"^{re.escape(key)}\s*=\s*(\S+)", chunk, re.M)
        if m:
            out[float(chunk.split()[0])] = float(m.group(1))
    return dict(sorted(out.items()))


def mode_of(case):
    if os.path.exists(f"{case}/constant/thermalProperties"):
        return "thermal"
    return "gas" if os.path.exists(f"{case}/constant/gasProperties") else "solid"


# ------------------------------------------------------------------ references
def beverloo(d=mc.D_GRAIN, D0=2 * mc.R_OUT, C=C_BEV, k=K_BEV, rho=mc.RHO_B):
    return C * rho * math.sqrt(G) * (D0 - k * d) ** 2.5


def janssen_wall(depth, K, D=2 * mc.R, rho=mc.RHO_B, mu=MU_W):
    sv = rho * G * D / (4 * mu * K) * (1 - np.exp(-4 * mu * K * np.maximum(depth, 0) / D))
    return K * sv


def sutherland(T):
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


# ------------------------------------------------------------------ plotting helpers
def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)


def plt_():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def mesh_png(case):
    plt = plt_()
    from matplotlib.collections import LineCollection
    m = f"{case}/constant/polyMesh"
    pts = foam_list(f"{m}/points", "point")
    faces = foam_list(f"{m}/faces", "face")
    ncell = foam_list(f"{m}/owner", "label").max() + 1
    segs = []
    for f in faces:
        q = pts[f]
        if np.all(q[:, 2] <= 1e-12):           # the back wedge face
            r = np.hypot(q[:, 0], q[:, 2])
            for i in range(len(f)):
                j = (i + 1) % len(f)
                segs.append([(r[i], q[i, 1]), (r[j], q[j, 1])])
    level = open(f"{m}/level").read().strip() if os.path.exists(f"{m}/level") else ""
    fig, axs = plt.subplots(1, 2, figsize=(9, 7.5), dpi=160, gridspec_kw=dict(width_ratios=[0.55, 1]))
    fig.patch.set_facecolor(SURFACE)
    for ax, (xl, yl, title) in zip(axs, [((-0.005, 0.105), (-0.01, mc.H_MESH + 0.01), "Whole silo"),
                                         ((-0.002, 0.102), (-0.004, 0.09), "Floor, outlet and wall")]):
        ax.add_collection(LineCollection(segs, colors=GREY, linewidths=0.35))
        ax.fill([0, mc.R, mc.R, 0], [0, 0, mc.H_FILL, mc.H_FILL], color=BLUE, alpha=0.15, lw=0,
                label="material at the start")
        ax.plot([0, mc.R_OUT], [0, 0], color=GREEN, lw=3.5, label="outlet (opens at 0.4 s)")
        ax.plot([mc.R_OUT, mc.R, mc.R], [0, 0, mc.H_MESH], color=ORANGE, lw=1.6, label="floor and wall (mesh boundary)")
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10, color=INK)
        ax.set_xlabel("r (m)")
        style(ax)
    axs[0].set_ylabel("height (m)")
    axs[1].legend(loc="upper right", fontsize=8, frameon=True)
    fig.suptitle(f"cylindricalSilo, {level} mesh: D {2 * mc.R:g} m, outlet {2000 * mc.R_OUT:g} mm, {ncell:,} cells", fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(f"{case}/mesh.png", facecolor=SURFACE)
    plt.close(fig)
    return ncell


# ------------------------------------------------------------------ analysis
def wall_profile(case, t, r, y, n):
    """Wall normal stress (compression positive) and wall shear ratio by height,
    extrapolated to the wall from the last two columns; with gas, the gauge
    pore pressure is added (total stress on the wall)."""
    s = read_internal(f"{case}/{t}/sigma", n)
    a = read_internal(f"{case}/{t}/alpha", n)
    p = read_internal(f"{case}/{t}/p", n) if os.path.exists(f"{case}/{t}/p") else np.zeros(n)
    cols = np.unique(np.round(r, 7))
    r1, r2 = cols[-1], cols[-2]
    i1 = np.where(np.isclose(r, r1, atol=1e-7))[0]
    i2 = np.where(np.isclose(r, r2, atol=1e-7))[0]
    i1, i2 = i1[np.argsort(y[i1])], i2[np.argsort(y[i2])]
    w = (mc.R - r1) / (r1 - r2)
    sn = -((1 + w) * s[i1, 0] - w * s[i2, 0]) + p[i1]
    tau = (1 + w) * s[i1, 1] - w * s[i2, 1]
    full = a[i1] > 0.99
    return y[i1], np.where(full, sn, np.nan), np.where(full, tau, np.nan)


def fill_height(case, t, r, y, n, V=None):
    """Height of the material column next to the wall (alpha 0.5)."""
    a = read_internal(f"{case}/{t}/alpha", n)
    cols = np.unique(np.round(r, 7))
    i = np.where(np.isclose(r, cols[-1], atol=1e-7))[0]
    i = i[np.argsort(y[i])]
    yy, aa = y[i], a[i]
    k = np.where(aa < 0.5)[0]
    if len(k) == 0 or k[0] == 0:
        return yy[-1]
    k = k[0]
    return yy[k - 1] + (yy[k] - yy[k - 1]) * (aa[k - 1] - 0.5) / (aa[k - 1] - aa[k])


def fit_K(depth, sw):
    ok = np.isfinite(sw) & (depth > 0.02)
    Ks = np.linspace(0.2, 1.0, 801)
    err = [np.sum((janssen_wall(depth[ok], K) - sw[ok]) ** 2) for K in Ks]
    return float(Ks[int(np.argmin(err))])


def outlet_gradient(case, t, r, y, n):
    """Mean dp/dz over the outlet from the bottom row (p = 0 on the outlet)."""
    p = read_internal(f"{case}/{t}/p", n)
    ymin = y.min()
    row = np.where(np.isclose(y, ymin, atol=1e-7) & (r < mc.R_OUT))[0]
    # area weights ~ r on the wedge
    return float(np.sum(p[row] / y[row] * r[row]) / np.sum(r[row]))


def main(case, argv=()):
    case = os.path.abspath(case)
    if "mesh" in argv:
        print(f"mesh.png: {mesh_png(case)} cells")
        return
    plt = plt_()
    import matplotlib.tri as mtri
    mode = mode_of(case)
    r, y = centres(case)
    n = len(r)
    tt = times(case)
    out = []

    def say(s):
        print(s)
        out.append(s)

    # discharge
    dm = log_series(case, "Discharged mass")
    t = np.array([0.0] + list(dm))
    m = np.array([0.0] + list(dm.values())) * WEDGE
    s = (t >= WINDOW[0] - 1e-9) & (t <= WINDOW[1] + 1e-9)
    W = float(np.polyfit(t[s], m[s], 1)[0]) if s.sum() >= 2 else float("nan")
    Wb = beverloo()
    say(f"mode {mode}")
    say(f"discharge rate {W:.4f} kg/s ({WINDOW[0]:.2f}-{WINDOW[1]:.2f} s)")
    say(f"Beverloo C 0.58 k 1.5 {Wb:.4f} kg/s; ratio {W / Wb:.3f}")
    say(f"Beverloo band C 0.55-0.65: {beverloo(C=0.55):.4f}-{beverloo(C=0.65):.4f} kg/s; "
        f"C of the run {C_BEV * W / Wb:.3f}")
    tot = log_series(case, "Total mass")
    if tot:
        m0 = list(tot.values())[0]
        mlast = list(tot.values())[-1] + list(dm.values())[-1]
        say(f"mass balance (total + discharged - start) {(mlast - m0) * WEDGE:.3e} kg")

    # wall pressure at rest and during discharge
    rest = max(k for k in tt if k <= mc.T_OPEN + 1e-9)
    dis = [k for k in tt if WINDOW[0] - 1e-9 <= k <= WINDOW[1] + 1e-9]
    yr, swr, taur = wall_profile(case, tt[rest], r, y, n)
    hr = fill_height(case, tt[rest], r, y, n)
    prof = [wall_profile(case, tt[k], r, y, n) for k in dis]
    hd = np.mean([fill_height(case, tt[k], r, y, n) for k in dis]) if dis else hr
    swd = np.nanmean([p_[1] for p_ in prof], axis=0) if prof else swr * np.nan
    swmax = np.nanmax([p_[1] for p_ in prof], axis=0) if prof else swr * np.nan
    taud = np.nanmean([p_[2] for p_ in prof], axis=0) if prof else swr * np.nan
    Kr, Kd = fit_K(hr - yr, swr), fit_K(hd - yr, swd)
    band = (yr > 0.05) & (yr < hr - 0.05) & np.isfinite(swr)
    say(f"fill height at rest {hr:.4f} m, mean in discharge {hd:.4f} m")
    say(f"at rest (t = {rest:g} s): Janssen K fitted {Kr:.3f} (elastic {K_ELASTIC:.3f}, Jaky {K_JAKY:.3f})")
    dev = (swr[band] / janssen_wall(hr - yr[band], K_ELASTIC) - 1) * 100
    say(f"at rest: wall stress against Janssen K {K_ELASTIC:.3f} from {dev.min():+.1f} to {dev.max():+.1f} % "
        f"(0.05 m above the floor to 0.05 m below the surface)")
    sb = swr[np.isfinite(swr)][0]
    say(f"at rest: wall stress at the floor {sb / 1000:.3f} kPa, Janssen {janssen_wall(hr - yr[0], K_ELASTIC) / 1000:.3f} kPa, "
        f"hydrostatic K rho g H {K_ELASTIC * mc.RHO_B * G * hr / 1000:.3f} kPa")
    mob = taur[band] / swr[band]
    say(f"at rest: wall friction mobilised tau/sigma {np.nanmedian(mob):.3f} (median; mu_w {MU_W:.3f})")
    bd = (yr > 0.05) & (yr < hd - 0.05) & np.isfinite(swd)
    devd = (swd[bd] / janssen_wall(hd - yr[bd], Kd) - 1) * 100 if bd.any() else np.array([np.nan])
    say(f"discharge mean: Janssen K fitted {Kd:.3f}; within {np.nanmin(devd):+.1f} to {np.nanmax(devd):+.1f} % of it")
    say(f"discharge mean: wall friction mobilised {np.nanmedian(taud[bd] / swd[bd]):.3f} (median)")
    say(f"discharge max / rest at the floor row: {np.nanmax(swmax[:3]) / np.nanmax(swr[:3]):.3f}")

    # gas
    Wdry = None
    Wcold = None
    if mode in ("gas", "thermal"):
        g = [outlet_gradient(case, tt[k], r, y, n) for k in dis]
        dpdz = float(np.mean(g)) if g else float("nan")
        ratio = math.sqrt(max(0.0, 1 + dpdz / (mc.RHO_B * G)))
        say(f"gas: mean dp/dz at the outlet {dpdz:.1f} Pa/m ({dpdz / (mc.RHO_B * G):+.3f} of rho_b g)")
        say(f"gas: Crewdson et al. (1977) W/W_dry = sqrt(1 + dp/dz/(rho_b g)) = {ratio:.3f}")
        dry = os.path.join(os.path.dirname(os.path.dirname(case)), "solid", "cylindricalSilo", "silo.txt")
        if os.path.exists(dry):
            mm = re.search(r"discharge rate (\S+)", open(dry).read())
            Wdry = float(mm.group(1))
            say(f"gas: W/W_dry of the runs {W / Wdry:.3f} (dry run {Wdry:.4f} kg/s)")
        Wcold = None
        cold = os.path.join(os.path.dirname(os.path.dirname(case)), "solidFluid", "cylindricalSilo", "silo.txt")
        if mode == "thermal" and os.path.exists(cold):
            Wcold = float(re.search(r"discharge rate (\S+)", open(cold).read()).group(1))
            say(f"thermal: W hot / W cold gas {W / Wcold:.3f} (cold gas run {Wcold:.4f} kg/s)")
        lift = re.findall(r"Gas lift:.*", open(f"{case}/log.celFoam").read())
        say(f"gas: lift check warnings {sum('warn' in L.lower() for L in lift)} of {len(lift)} lines")
    if mode == "thermal":
        E = log_series(case, "Thermal energy")
        Q = log_series(case, "Heat in")
        Cin = log_series(case, "Heat carried in")
        bal = log_series(case, "Energy balance")
        if E:
            tl = max(E)
            mout = dm.get(tl, list(dm.values())[-1])
            Tout = -Cin[tl] / (mout * mc.C_WHEAT) if mout > 0 else float("nan")
            say(f"thermal: energy balance {bal[tl]:.3e} J of {E[tl]:.4e} J ({abs(bal[tl]) / E[tl]:.1e})")
            say(f"thermal: mean temperature of the discharged material {Tout:.3f} K (charged {mc.T_HOT} K)")
            # Wall loss against the convective wall law (WP T.3): film 1/h and the
            # half wall cell in series, U = 1/(1/h + delta/k), k the bed conductivity.
            # The wall cells stay within about 1 K of the charge over the run
            # (penetration depth sqrt(a t) under 1 mm), so the loss is U dT A t over
            # the wetted wall.
            log = open(f"{case}/log.celFoam").read()
            t0 = 0.0
            seg = log.split("Thermal energy at start")[-1]
            if "Temperature: restart state read" not in log.split("Thermal energy at start")[-2]:
                m0 = re.search(r"^Time = (\S+)", seg, re.M)   # counters restarted here (runs before the fix)
                t0 = float(m0.group(1)) if m0 and log.count("Thermal energy at start") > 1 else 0.0
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "tools"))
            import thermal_reference as tr
            k = mc.K_WHEAT
            dw = (mc.R - np.unique(np.round(r, 7))[-1])
            U = 1 / (1 / 10.0 + dw / k)
            hts = np.linspace(t0, tl, 200)
            hh = np.interp(hts, [0, mc.T_OPEN, mc.T_END], [mc.H_FILL, hr, hd])
            A = mc.R * math.radians(2 * mc.THETA) * hh
            qb = (getattr(np, "trapezoid", None) or np.trapz)(U * (mc.T_HOT - 293.15) * A, hts)
            say(f"thermal: heat through the wall {-Q[tl]:.3f} J (wedge, from {t0:g} s); wall law U dT A t "
                f"{qb:.3f} J ({-Q[tl] / qb:.3f}); U/h {U / 10:.3f}, k {k:.3f} W/(m K)")
        mu_h, mu_c = sutherland(mc.T_HOT), sutherland(293.15)
        say(f"thermal: air viscosity {mc.T_HOT} K / 293.15 K {mu_h / mu_c:.3f} (Sutherland)")
    open(f"{case}/silo.txt", "w").write("\n".join(out) + "\n")

    # --- discharge.png
    fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    ax.plot(t, m, color=ORANGE if mode != "solid" else BLUE, lw=2, label=f"celFoam, {W:.3f} kg/s")
    tb = np.linspace(mc.T_OPEN, mc.T_END, 20)
    m_open = np.interp(mc.T_OPEN, t, m)
    ax.fill_between(tb, m_open + beverloo(C=0.55) * (tb - mc.T_OPEN), m_open + beverloo(C=0.65) * (tb - mc.T_OPEN),
                    color=GREY, alpha=0.25, lw=0, label="Beverloo, C 0.55 to 0.65")
    ax.plot(tb, m_open + Wb * (tb - mc.T_OPEN), color=INK, lw=1, ls="--", label=f"Beverloo C 0.58, {Wb:.3f} kg/s")
    if Wdry:
        ax.plot(tb, m_open + Wdry * (tb - mc.T_OPEN), color=BLUE, lw=1, ls=":", label=f"dry run, {Wdry:.3f} kg/s")
    if mode == "thermal" and Wcold:
        ax.plot(tb, m_open + Wcold * (tb - mc.T_OPEN), color=GREEN, lw=1, ls="-.", label=f"gas at 20 C, {Wcold:.3f} kg/s")
    ax.axvline(mc.T_OPEN, color=MUTED, lw=0.8, ls=":")
    ax.set_xlabel("time [s]", color=INK)
    ax.set_ylabel("discharged mass [kg]", color=INK)
    ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(f"{case}/discharge.png", facecolor=SURFACE)
    plt.close(fig)

    # --- wallStress.png
    fig, ax = plt.subplots(figsize=(5.6, 5.4), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    zz = np.linspace(0, hr, 200)
    ax.plot(janssen_wall(hr - zz, K_ELASTIC) / 1000, zz, color=INK, lw=1.2, ls="--",
            label=f"Janssen K = nu/(1-nu) = {K_ELASTIC:.2f}")
    ax.plot(janssen_wall(hr - zz, K_JAKY) / 1000, zz, color=GREY, lw=1.2, ls=":",
            label=f"Janssen K = 1 - sin phi = {K_JAKY:.2f}")
    ax.plot(swr / 1000, yr, color=BLUE, lw=2, label=f"at rest, t = {rest:g} s (K fit {Kr:.2f})")
    ax.plot(swd / 1000, yr, color=ORANGE, lw=2, label=f"discharge mean (K fit {Kd:.2f})")
    ax.plot(swmax / 1000, yr, color=ORANGE, lw=0.8, alpha=0.6, label="discharge max")
    ax.set_xlabel("wall normal stress [kPa]", color=INK)
    ax.set_ylabel("height above the floor [m]", color=INK)
    ax.set_xlim(left=0)
    ax.set_ylim(0, mc.H_FILL + 0.02)
    ax.legend(frameon=False, fontsize=8, labelcolor=INK, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{case}/wallStress.png", facecolor=SURFACE)
    plt.close(fig)

    # --- snapshots.png (mirrored about the axis)
    snaps = [mc.T_OPEN, mc.T_OPEN + 0.2, mc.T_OPEN + 0.6, mc.T_END]
    snaps = [tt[min(tt, key=lambda k: abs(k - s_))] for s_ in snaps]
    rr, yy = np.concatenate([r, -r]), np.concatenate([y, y])
    tri = mtri.Triangulation(rr, yy)
    xm = rr[tri.triangles]
    tri.set_mask((xm.max(axis=1) > 0) & (xm.min(axis=1) < 0) & (np.abs(xm).min(axis=1) > 0.01))
    second = {"gas": "p", "thermal": "p"}.get(mode)   # T stays within 1 K of 150 C: p is the story
    nrow = 2 if second else 1
    fig, axs = plt.subplots(nrow, len(snaps), figsize=(10, 4.6 * nrow), dpi=150, squeeze=False)
    fig.patch.set_facecolor(SURFACE)
    umax = 0.0
    data = []
    for tn in snaps:
        a = read_internal(f"{case}/{tn}/alpha", n)
        u = np.linalg.norm(read_internal(f"{case}/{tn}/U", n), axis=1)
        u = np.where(a > 0.5, u, np.nan)
        umax = max(umax, np.nanpercentile(u, 99))
        f2 = read_internal(f"{case}/{tn}/{second}", n) if second else None
        if second:
            f2 = np.where(a > 0.5, f2 - (273.15 if second == "T" else 0), np.nan)
        data.append((u, f2))
    lim2 = max(np.nanmax(np.abs(d[1])) for d in data) if second else 1
    for k, (tn, (u, f2)) in enumerate(zip(snaps, data)):
        fields = [(u, "viridis", 0, umax)]
        if second == "p":
            fields.append((f2, "RdBu_r", -lim2, lim2))
        elif second == "T":
            fields.append((f2, "inferno", 20, mc.T_HOT - 273.15))
        for row, (f, cmap, lo, hi) in enumerate(fields):
            ax = axs[row, k]
            ff = np.concatenate([f, f])
            im = ax.tripcolor(tri, np.nan_to_num(ff, nan=lo - 1e9), cmap=cmap, vmin=lo, vmax=hi, shading="gouraud")
            im.cmap.set_under("white")
            ax.plot([-mc.R, -mc.R, -mc.R_OUT], [mc.H_MESH, 0, 0], color=INK, lw=1)
            ax.plot([mc.R, mc.R, mc.R_OUT], [mc.H_MESH, 0, 0], color=INK, lw=1)
            ax.set_aspect("equal")
            ax.axis("off")
            if row == 0:
                ax.set_title(f"t = {float(tn):.2f} s", color=INK, fontsize=10)
            if k == len(snaps) - 1:
                lab = {0: "grain speed |U| [m/s]"}.get(row) or ("gas pressure p - p0 [Pa]" if second == "p" else "temperature [C]")
                fig.colorbar(im, ax=axs[row, :], shrink=0.8, label=lab)
    fig.savefig(f"{case}/snapshots.png", facecolor=SURFACE)
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
