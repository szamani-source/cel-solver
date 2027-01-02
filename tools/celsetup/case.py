# Author: Sia Zamani, first version 2026-11-23, celFoam 2.4.0 of 2026-12-31
"""Write a complete celFoam case from a celSetup configuration, and fill
the material (0/alpha, 0/rho) once the mesh exists."""

import json
import math
import os
import re
import shutil
import subprocess

import numpy as np

from . import box, conical, explain, flat, foam, schema, shearbox, usermesh, wallshear

TEMPLATES = {"conicalHopper": conical, "flatBottom": flat, "box": box, "userMesh": usermesh,
             "shearBox": shearbox, "wallShear": wallshear}
TOOLS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def resolve(cfg):
    """Defaults, presets and derived values filled in; raises ValueError
    with a readable message on a missing or wrong entry."""
    t = cfg.get("template")
    if t not in TEMPLATES:
        raise ValueError(f"template must be one of {', '.join(TEMPLATES)} (got {t!r})")
    mod = TEMPLATES[t]
    given = {k: dict(v) if isinstance(v, dict) else v for k, v in cfg.items()}
    mesh = dict(given.get("mesh") or {})
    preset = mesh.get("preset", "standard")
    if preset not in mod.PRESETS:
        raise ValueError(f"mesh: preset must be one of {', '.join(mod.PRESETS)}")
    given["mesh"] = dict(mod.PRESETS[preset],
                         **{k: v for k, v in mesh.items() if v not in ("preset", None)})
    out = {"template": t, "case": cfg.get("case", "celCase")}
    for sec, entries in schema.sections(mod.SCHEMA).items():
        known = {e.key for e in entries}
        extra = set(given.get(sec) or {}) - known
        if extra and sec != "material":       # material passes others verbatim
            raise ValueError(f"{sec}: unknown entr{'y' if len(extra) == 1 else 'ies'} "
                             f"{', '.join(sorted(extra))} (celSetup --describe {t} lists them)")
        out[sec] = schema.apply_defaults(given, sec, entries)
    mat = out["material"]
    if mat["model"] in ("mohrCoulomb", "druckerPrager"):
        if mat.get("phi") is None:
            raise ValueError(f"material: 'phi' is required for {mat['model']} (internal "
                             "friction angle, deg)")
        if mat.get("d") is None and mat["rules"] == "recommended":
            raise ValueError("material: 'd' is required with rules: recommended (grain "
                             "diameter for the mu(I) law, m), or set rules: none")
    if getattr(mod, "BOUNDARIES", False):
        b = given.get("boundaries") or {}
        if not isinstance(b, dict):
            raise ValueError("boundaries: give one entry per patch (patch: {type: ...})")
        out["boundaries"] = {k: (dict(v) if isinstance(v, dict) else {"type": v})
                             for k, v in b.items()}
    w = out.get("walls", {})
    if "frictionCoefficient" in w and w.get("friction") is None:
        if w.get("frictionCoefficient") is None:
            raise ValueError("walls: give friction (deg) or frictionCoefficient")
        w["friction"] = math.degrees(math.atan(float(w["frictionCoefficient"])))
    return out


def material_text(mat):
    lines = [("type", mat["model"]), ("E", float(mat["E"])), ("nu", float(mat["nu"]))]
    granular = mat["model"] in ("mohrCoulomb", "druckerPrager")
    if granular:
        if mat.get("phi") is None:
            raise ValueError(f"material: 'phi' is required for {mat['model']} (internal "
                             "friction angle, deg)")
        phi = float(mat["phi"])
        lines += [("phi", phi), ("c", float(mat["c"])), ("psi", float(mat["psi"]))]
    elif mat["model"] == "vonMises":
        if mat.get("sigmaY") is None:
            raise ValueError("material: vonMises needs sigmaY, the yield stress (Pa)")
        lines += [("sigma_y", float(mat["sigmaY"])), ("H", float(mat["H"]))]
    if not granular:
        if mat.get("d") is not None or mat.get("nonlocalA") is not None:
            raise ValueError(f"material: d (mu(I)) and nonlocalA are for granular models, "
                             f"not {mat['model']}")
    elif mat["model"] == "mohrCoulomb":
        st = mat["sigmaT"]
        if st == "none":
            st = None
        elif st == "auto":
            c = float(mat["c"])
            # phi 0 (Tresca clay): no tension cut-off from the cone apex
            st = 0.0 if c == 0 else (None if phi == 0 else c / math.tan(math.radians(phi)))
        if st is not None:
            lines.append(("sigmaT", float(st)))
    else:
        lines.append(("fit", mat["fit"]))
        if mat.get("cohesionCurve") is not None:
            lines.append(("cohesionCurve", mat["cohesionCurve"]))
    if mat.get("d") is not None:            # mu(I) law
        mu2 = mat["mu2"]
        mu2 = math.tan(math.radians(phi)) + 0.26 if mu2 == "auto" else float(mu2)
        rhoS = mat["rhoS"]
        rhoS = float(mat["rho"]) / 0.62 if rhoS == "auto" else float(rhoS)
        lines += [("mu2", round(mu2, 6)), ("I0", float(mat["I0"])), ("d", float(mat["d"])),
                  ("rhoS", round(rhoS, 3))]
    for k in ("muIAlpha", "nonlocalA", "capLambda"):
        if mat.get(k) is not None:
            lines.append((k, float(mat[k])))
    if mat.get("capLambda") is not None:
        lines.append(("capP0", float(mat["capP0"])))
    known = {e.key for e in schema.MATERIAL}
    if not granular:
        known |= {"c", "psi", "sigmaT", "fit", "rhoS", "mu2", "I0"}
    for k, v in mat.items():                       # anything else, verbatim
        if k not in known:
            lines.append((k, v))
    on = mat["rules"] == "recommended"
    for k in schema.SWITCHES:
        v = mat[k]
        lines.append((k, on if v == "auto" else v in (True, "yes")))
    if dict(lines).get("flowImpedance") and mat.get("d") is None:
        raise ValueError("material: flowImpedance (part of rules: recommended) needs the mu(I) "
                         "law: give the grain diameter d, or set rules: none")
    if mat["voidPlasticFlow"] in (True, "yes"):
        lines.append(("voidPlasticFlow", True))
    defaults = {e.key: e.default for e in schema.MATERIAL}
    # the slow-flow face solver goes with the whole recommended set (decision 0185)
    slow = schema.SLOW_FLOW if on and dict(lines)["fullBlend"] else {}
    for k in schema.MATERIAL_NUMERICS:              # Numerics tab, only when changed
        v = mat.get(k, defaults[k])
        v = changed(slow[k] if k in slow and v == schema.AUTO else v, defaults[k])
        if v is not None:
            lines.append((k, v))
    dil = [k for k in schema.DILATANCY if mat.get(k) is not None]
    if dil:
        if len(dil) != len(schema.DILATANCY) or not granular:
            raise ValueError("material: mu(I) dilatancy needs all of phi0, phiC, bPhi and "
                             "KDil, with a granular model")
        lines += [(k, float(mat[k])) for k in schema.DILATANCY]
    txt = "".join(f"{k + ' ':<16}{foam.fmt(v)};\n" for k, v in lines)
    lim = {f: mat[k] for k, f in schema.REMAP_LIMITERS.items()
           if mat.get(k, defaults[k]) != defaults[k]}
    if lim:
        txt += "remapLimiters { " + " ".join(f"{f} {v};" for f, v in lim.items()) + " }\n"
    if mat.get("restRelaxTime") is not None:
        k0 = mat.get("restRelaxK0", schema.AUTO)
        txt += (f"restRelax {{ time {float(mat['restRelaxTime'])!r}; "
                f"speed {float(mat['restRelaxSpeed'])!r};"
                + ("" if k0 in (schema.AUTO, None) else f" K0 {float(k0)!r};") + " }\n")
    return txt


def yesno(v):
    return "yes" if schema._word(v) in ("yes", True) else "no"


def foam_dict(name, body):
    """name { entries } from 'a b; c d' (the ';' may be left off the last one)."""
    body = str(body).strip()
    if body.count("{") != body.count("}"):
        raise ValueError(f"schemes: {name}: unbalanced braces in {body!r}")
    if body and not body.endswith((";", "}")):
        body += ";"
    return f"{name}\n{{\n    {body}\n}}\n"


def changed(v, default):
    """v as written (bool, int, float or word) when it differs from the solver's
    default, else None. A default written as 0 takes whole numbers only, 0.0 any number."""
    v, default = schema._word(v), schema._word(default)
    if str(default) in ("yes", "no"):
        return None if str(v) == str(default) else v in (True, "yes")
    if isinstance(default, (int, float)) and not isinstance(default, bool):
        try:
            f = float(v)
        except (TypeError, ValueError):
            raise ValueError(f"{v!r} is not a number")
        if f == float(default):
            return None
        if not isinstance(default, int):
            return f
        if f != int(f):         # never cut a fraction off without a word
            raise ValueError(f"{v!r} is not a whole number")
        return int(f)
    return None if str(v).strip() == str(default) else str(v).strip()


def patch_values(text, default=0.0, what="patches"):
    """'top, outlet' or 'left=1.7 right' -> {patch: value}."""
    out = {}
    if text in (None, ""):
        return out
    if isinstance(text, (list, tuple)):
        text = ",".join(str(t) for t in text)
    for item in str(text).replace(",", " ").split():
        if "=" in item:
            k, v = item.split("=", 1)
            try:
                out[k.strip()] = float(v)
            except ValueError:
                raise ValueError(f"gas: {what}: '{item}' is not patch=number")
        else:
            out[item.strip()] = default
    return out


def gas_patches(gas, b):
    """(open {patch: gauge p}, inflow {patch: speed}) for a case."""
    op = gas["openPatches"]
    inflow = patch_values(gas.get("inflow"), what="inflow")
    if op in (schema.AUTO, None, ""):
        opened = {p: 0.0 for p in list(b["outlets"]) + list(b.get("openPatches", []))
                  if p not in inflow}
    elif str(op) == "none":
        opened = {}
    else:
        opened = patch_values(op, what="openPatches")
    both = set(opened) & set(inflow)
    if both:
        raise ValueError(f"gas: {', '.join(sorted(both))} cannot be open and an inflow")
    return opened, inflow


def gas_text(gas, mat, b):
    """Body of constant/gasProperties (keywords as docs/manual/case-setup.html)."""
    def auto(v, fallback, what):
        if v != schema.AUTO:
            return float(v)
        if fallback is None:
            raise ValueError(f"gas: give {what} (no material value to take it from)")
        return float(fallback)
    rhoS = mat.get("rhoS")
    rhoS = float(mat["rho"]) / 0.62 if rhoS in (schema.AUTO, None) else float(rhoS)
    lines = [("model", gas["model"]), ("rhoP", round(auto(gas["rhoP"], rhoS, "rhoP"), 6)),
             ("d", auto(gas["d"], mat.get("d"), "the grain diameter d")),
             ("T", float(gas["T"])), ("p0", float(gas["p0"])), ("drag", gas["drag"]),
             ("coupled", gas["coupled"] in (True, "yes"))]
    defaults = {e.key: e.default for e in schema.GAS}
    for k in ("alphaVoid", "pTolerance", "nOuter", "nAnderson", "eMin", "liftWarn", "liftTime"):
        if gas[k] != defaults[k]:
            lines.append((k, int(gas[k]) if k in ("nOuter", "nAnderson") else float(gas[k])))
    for k in ("poreInertia", "surfaceCarry", "frictionOnly", "liftCheck"):
        if str(schema._word(gas[k])) != defaults[k]:
            lines.append((k, gas[k] in (True, "yes")))
    for k in ("liftRatio", "nCorr", "inertiaForce", "laplacian", "divUg", "parallelCheck",
              "parallelCheckEvery"):
        v = changed(gas.get(k, defaults[k]), defaults[k])
        if v is not None:
            lines.append((k, f'"{v}"' if k in ("laplacian", "divUg") else v))
    subs = {}
    for k, (sub, kw) in schema.GAS_SOLVERS.items():
        v = changed(gas.get(k, defaults[k]), defaults[k])
        if v is not None:
            subs.setdefault(sub, []).append((kw, v))
    if gas.get("diffusivity") is not None:
        if gas["model"] != "poreGas":
            raise ValueError("gas: diffusivity (route B) works with model poreGas only")
        lines.append(("diffusivity", float(gas["diffusivity"])))
    elif gas["frictionOnly"] in (True, "yes"):
        raise ValueError("gas: frictionOnly needs a diffusivity")
    txt = "".join(f"{k + ' ':<16}{foam.fmt(v)};\n" for k, v in lines)
    for sub, kv in subs.items():                # linear solvers, only what changed
        txt += f"{sub:<16}{{ " + " ".join(f"{kw} {foam.fmt(v)};" for kw, v in kv) + " }\n"
    _, inflow = gas_patches(gas, b)
    if inflow:
        ramp = float(gas["inflowRamp"])
        txt += "\n// air blown in, superficial speed (m/s)\ninflow\n{\n"
        for p, v in inflow.items():
            val = f"table ((0 0) ({ramp!r} {v!r}))" if ramp > 0 else repr(v)
            txt += f"    {p + ' ':<10}{val};\n"
        txt += "}\n"
    return txt


def p_field(gas, b, H):
    """0.orig/p: open patches fixedValue, inflow patches fixedGradient, the
    rest sealed."""
    opened, inflow = gas_patches(gas, b)
    ent = "".join(f"    {p} {{ type fixedValue; value uniform {v!r}; }}\n" for p, v in opened.items())
    ent += "".join(f"    {p} {{ type fixedGradient; gradient uniform 0; }}\n" for p in inflow)
    return (H("volScalarField", "p") + "dimensions      [1 -1 -2 0 0 0 0];\n"
            "internalField   uniform 0;\nboundaryField\n{\n"
            "    #includeEtc \"caseDicts/setConstraintTypes\"\n"
            "    \".*\" { type zeroGradient; }\n" + ent + "}\n")


def wall_heat(text):
    """'wall: h=10 Tinf=350; heater: q=1000' -> {patch: {h:, Tinf:} or {q:}}."""
    out = {}
    if text in (None, ""):
        return out
    for part in filter(None, (x.strip() for x in str(text).split(";"))):
        if ":" not in part:
            raise ValueError(f"thermal: wallHeat: '{part}' should be 'patch: h=.. Tinf=..' "
                             "or 'patch: q=..'")
        p, rest = part.split(":", 1)
        d = patch_values(rest, what="wallHeat")
        if set(d) not in ({"h", "Tinf"}, {"q"}):
            raise ValueError(f"thermal: wallHeat: {p.strip()} needs h and Tinf, or q "
                             f"(got {', '.join(d) or 'nothing'})")
        out[p.strip()] = d
    return out


def thermal_text(th, gas, mat):
    """Body of constant/thermalProperties (keywords as docs/manual/case-setup.html)."""
    if th.get("c") is None:
        raise ValueError("thermal: give c, the specific heat of the grains (J/(kg K))")
    gas_on = gas["model"] != "none"
    if th["model"] == "twoTemperature" and not gas_on:
        raise ValueError("thermal: twoTemperature needs the gas (gas: model poreGas or gasFlow)")
    if th["variableGas"] in (True, "yes") and not gas_on:
        raise ValueError("thermal: variableGas needs the gas (gas: model poreGas or gasFlow)")
    lines = [("model", th["model"]), ("c", float(th["c"])), ("conductivity", th["conductivity"])]
    if th["conductivity"] == "constant":
        if th.get("k") is None:
            raise ValueError("thermal: give k, the bed conductivity (W/(m K)), or "
                             "conductivity zehnerSchlunder")
        lines.append(("k", float(th["k"])))
    else:
        if th.get("kParticle") is None:
            raise ValueError("thermal: zehnerSchlunder needs kParticle (W/(m K))")
        rp = th["rhoP"]
        if rp == schema.AUTO:
            rp = gas.get("rhoP", schema.AUTO) if gas_on else schema.AUTO
        if rp == schema.AUTO:
            rp = mat.get("rhoS")
            rp = float(mat["rho"]) / 0.62 if rp in (schema.AUTO, None) else rp
        lines += [("kParticle", float(th["kParticle"])), ("rhoP", float(rp))]
    if th["conductivity"] != "constant" or gas_on or float(th["kGas"]) != 0.02569:
        lines.append(("kGas", float(th["kGas"])))
    if gas_on:
        lines.append(("cGas", float(th["cGas"])))
    lines.append(("limiter", th["limiter"]))
    T0 = float(th["T0"])
    voidT = T0 if th["voidT"] == schema.AUTO else float(th["voidT"])
    lines.append(("voidT", voidT))
    if gas_on and th["TgVoid"] != schema.AUTO:
        lines.append(("TgVoid", float(th["TgVoid"])))
    if th["variableGas"] in (True, "yes"):
        lines.append(("variableGas", True))
    if float(th["plasticHeating"]) != 0:
        b = float(th["plasticHeating"])
        if not 0 <= b <= 1:
            raise ValueError("thermal: plasticHeating is a share, 0 to 1")
        lines.append(("plasticHeating", b))
    txt = "".join(f"{k + ' ':<16}{foam.fmt(v)};\n" for k, v in lines)
    wh = wall_heat(th.get("wallHeat"))
    if wh:
        txt += "\nwalls\n{\n" + "".join(
            f"    {p + ' ':<10}{{ " + " ".join(f"{k} {v!r};" for k, v in d.items()) + " }\n"
            for p, d in wh.items()) + "}\n"
    return txt


def fixed_temperatures(text, what, T0, b):
    """{patch: K}: what the entry gives; an inlet it leaves out feeds at T0
    (zeroGradient there would feed at the temperature of the empty cell below)."""
    out = {p: T0 for p in b.get("inlets", {})}
    out.update(patch_values(text, what=what))
    check_patches(out, what, b)
    return out


def check_patches(names, what, b):
    """Refuse thermal boundary conditions on sides the mesh does not have."""
    known = set(b["walls"]) | set(b["outlets"]) | set(b.get("patchTypes", {}))
    for k in ("inlets", "loads", "openPatches"):
        known |= set(b.get(k) or ())
    wrong = sorted(set(names) - known)
    if wrong:
        raise ValueError(f"thermal: {what}: {', '.join(wrong)} is not a side of the mesh "
                         f"({', '.join(sorted(known))})"
                         + ("; STL walls and bodies are adiabatic" if b["bodies"] else ""))


def t_field(name, internal, fixed, H):
    ent = "".join(f"    {p} {{ type fixedValue; value uniform {v!r}; }}\n" for p, v in fixed.items())
    return (H("volScalarField", name) + "dimensions      [0 0 0 1 0 0 0];\n"
            f"internalField   uniform {internal!r};\nboundaryField\n{{\n"
            "    #includeEtc \"caseDicts/setConstraintTypes\"\n"
            "    \".*\" { type zeroGradient; }\n" + ent + "}\n")


def thermal_meta(th):
    """What the fill needs to write 0/T."""
    if th["model"] == "none":
        return None
    T0 = float(th["T0"])
    zone = None
    if th.get("zoneT") is not None:
        big = 1e6
        lim = [th.get(k) for k in ("zoneXMin", "zoneYMin", "zoneXMax", "zoneYMax")]
        lim = [(-big if i < 2 else big) if v is None else float(v) for i, v in enumerate(lim)]
        zone = dict(T=float(th["zoneT"]), box=lim)
    return dict(T0=T0, voidT=T0 if th["voidT"] == schema.AUTO else float(th["voidT"]), zone=zone)


# an inlet in the lid (feed.py): its faces become the patch inlet
SPLIT_STEP = ('\n    { topoSet && createPatch -overwrite; } > log.inlet 2>&1 || '
              '{ echo "making the inlet patch failed, see log.inlet"; exit 1; }')
MESH_STEP = {
    "blockMesh": '    blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed, see log.blockMesh"; '
                 'exit 1; }',
    # Gmsh on system/mesh.geo, gmshToFoam, then the patch types
    "gmsh": '    python3 "$CELSETUP" --mesh . || exit 1',
    # the user's mesh: copied or converted, patch types set
    "import": '    python3 "$CELSETUP" --mesh . || exit 1',
}


def damping_end(run, b):
    """controlDict dampingEnd (decision 0220): given, else the template's
    (lab tests: when shearing starts), else not written (never)."""
    v = run.get("dampingEnd", schema.AUTO)
    if v in (schema.AUTO, None, ""):
        v = b.get("dampingEnd")
    return "" if v is None else f"dampingEnd      {float(v)!r};\n"


def write_case(cfg, out_dir, src="celSetup"):
    """Write every file of the case. Returns the template's build result."""
    t = TEMPLATES[cfg["template"]]
    b = t.build(cfg, src)
    run, mat = cfg["run"], cfg["material"]
    os.makedirs(out_dir, exist_ok=True)
    for rel, txt in b["files"].items():
        foam.write(os.path.join(out_dir, rel), txt)
    H = lambda cls, obj: foam.header(cls, obj, src)  # noqa: E731
    walls = "".join(f"    {p + ' ':<10}{{ friction {f!r}; }}\n" for p, f in b["walls"].items())
    def outlet(p, f):
        d = f if isinstance(f, dict) else dict(friction=f, openTime=float(run["openTime"]))
        return f"    {p} {{ friction {float(d['friction'])!r}; openTime {float(d['openTime'])!r}; }}\n"
    outlets = "".join(outlet(p, f) for p, f in b["outlets"].items())
    inlets = "".join(f"    {p}\n    {{\n" + "".join(f"        {k:<12}{v!r};\n" for k, v in d.items())
                     + "    }\n" for p, d in b.get("inlets", {}).items())
    loads = "".join(f"    {p + ' ':<10}{{ pressure {d['pressure']!r}; startTime {d['startTime']!r}; }}\n"
                    for p, d in b.get("loads", {}).items())
    foam.write(f"{out_dir}/constant/materialProperties",
               H("dictionary", "materialProperties")
               + f"rho             {float(mat['rho'])!r};\n"
               + ("freeSurface     yes;\n\n" if mat.get("freeSurface", "yes") in ("yes", True)
                  else "\n")
               + material_text(mat)
               + f"\n// {b.get('wallsNote', 'walls: mesh patches with their friction (deg)')}\n"
               + "walls\n{\n" + walls + "}\n"
               + ("outlets\n{\n" + outlets + "}\n" if outlets else "")
               + ("inlets\n{\n" + inlets + "}\n" if inlets else "")
               + ("// loads: surface pressure (Pa) on open patches from startTime (s)\n"
                  "loads\n{\n" + loads + "}\n" if loads else ""))
    gas = cfg.get("gas") or {"model": "none"}
    if gas["model"] != "none":
        foam.write(f"{out_dir}/constant/gasProperties", H("dictionary", "gasProperties")
                   + "// Gas in the pores and the void; keywords: manual, case setup, gas\n"
                   + gas_text(gas, mat, b))
        foam.write(f"{out_dir}/0.orig/p", p_field(gas, b, H))
    th = cfg.get("thermal") or {"model": "none"}
    if th["model"] != "none":
        foam.write(f"{out_dir}/constant/thermalProperties", H("dictionary", "thermalProperties")
                   + "// Temperature; keywords: manual, case setup, thermal\n"
                   + thermal_text(th, gas, mat))
        T0 = float(th["T0"])
        check_patches(wall_heat(th.get("wallHeat")), "wallHeat", b)
        foam.write(f"{out_dir}/0.orig/T",
                   t_field("T", T0, fixed_temperatures(th.get("fixedT"), "fixedT", T0, b), H))
        if th["model"] == "twoTemperature":
            foam.write(f"{out_dir}/0.orig/Tg",
                       t_field("Tg", T0, fixed_temperatures(th.get("gasFixedT"), "gasFixedT", T0, b), H))
        elif patch_values(th.get("gasFixedT")):
            raise ValueError("thermal: gasFixedT needs model twoTemperature")
    if b["bodies"]:
        bodies = "".join(f"    {n}\n    {{\n" + "".join(
            f"        {k + ' ':<12}{v}" + ("\n" if str(v).startswith("{") else ";\n")
            for k, v in d.items())
                         + "    }\n" for n, d in b["bodies"].items())
        foam.write(f"{out_dir}/constant/rigidBodies",
                   H("dictionary", "rigidBodies") + "bodies\n{\n" + bodies + "}\n")
    foam.write(f"{out_dir}/constant/g", H("uniformDimensionedVectorField", "g")
               + f"dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 {-float(run['gravity'])!r} 0);\n")
    rdef = {e.key: e.default for e in schema.RUN}

    def rv(k, conv=str):
        v = run.get(k)
        v = rdef[k] if v is None else schema._word(v)
        try:
            return conv(float(v)) if conv is int else conv(v)
        except ValueError:
            raise ValueError(f"run: {k}: {v!r} is not a number")
    foam.write(f"{out_dir}/system/controlDict", H("dictionary", "controlDict") + f"""
application     celFoam;
startFrom       {rv('startFrom')};
startTime       {rv('startTime', float)!r};
stopAt          {rv('stopAt')};
endTime         {float(run['endTime'])!r};
deltaT          {rv('deltaT', float)!r};
writeControl    adjustableRunTime;
writeInterval   {float(run['writeInterval'])!r};
purgeWrite      {int(run['keepWrites'])};
writeFormat     {rv('writeFormat')};
writePrecision  {rv('writePrecision', int)};
writeCompression {rv('writeCompression')};
timeFormat      {rv('timeFormat')};
timePrecision   {rv('timePrecision', int)};
runTimeModifiable {rv('runTimeModifiable')};
maxCo           {float(run['maxCo'])!r};
gravityRamp     {float(run['gravityRamp'])!r};
damping         {float(run['damping'])!r};
dampingStart    {float(run['dampingStart'])!r};
{damping_end(run, b)}secondOrder     {yesno(run.get('secondOrder', 'yes'))};
solveMomentum   {yesno(run.get('solveMomentum', 'yes'))};
""" + b.get("controlExtra", ""))
    sch = cfg.get("schemes") or schema.apply_defaults({}, "schemes", schema.SCHEMES)
    foam.write(f"{out_dir}/system/fvSchemes", H("dictionary", "fvSchemes")
               + "".join(foam_dict(e.key, sch.get(e.key) or e.default) for e in schema.SCHEMES
                         if e.key != "solvers"))
    foam.write(f"{out_dir}/system/fvSolution", H("dictionary", "fvSolution")
               + (foam_dict("solvers", sch["solvers"]) if sch.get("solvers") else ""))
    n = int(run["nProcs"])
    foam.write(f"{out_dir}/system/decomposeParDict", H("dictionary", "decomposeParDict")
               + f"numberOfSubdomains {n};\nmethod {rv('decomposeMethod')};\n"
               + ("" if rv('decomposeMethod') == "scotch"
                  else f"coeffs {{ n {b['decompose'].format(n=n)};"
                  + (" order xyz;" if rv('decomposeMethod') == "hierarchical" else "") + " }\n"))
    for f in ("alpha", "rho"):
        foam.write(f"{out_dir}/0.orig/{f}", H("volScalarField", f)
                   + "dimensions      " + ("[0 0 0 0 0 0 0]" if f == "alpha" else "[1 -3 0 0 0 0 0]")
                   + ";\ninternalField   uniform 0;\nboundaryField\n{\n"
                   "    #includeEtc \"caseDicts/setConstraintTypes\"\n"
                   "    \".*\" { type zeroGradient; }\n}\n")
    meta = dict(b["notes"], wedge=b["wedge"], theta=b["theta"], fill=b["fill"],
                solids=b["solids"], volume=b["volume"], rho=float(mat["rho"]),
                mass=None if b["volume"] is None else b["volume"] * float(mat["rho"]), massUnit=b.get("massUnit", "kg"),
                plane=b.get("plane"), mesher=b.get("mesher", "blockMesh"),
                patchTypes=b.get("patchTypes", {}), splitTop=b.get("splitTop", False),
                importSpec=b.get("importSpec"),
                d=None if mat.get("d") is None else float(mat["d"]),
                nonlocalA=mat.get("nonlocalA"), E=float(mat["E"]), nu=float(mat["nu"]),
                maxCo=float(run["maxCo"]), endTime=float(run["endTime"]), nProcs=n,
                thermal=thermal_meta(cfg.get("thermal") or {"model": "none"}),
                summary=b["summary"])
    foam.write(f"{out_dir}/system/celSetup.json", json.dumps(meta, indent=1))
    setup = os.path.join(TOOLS, "celSetup")
    foam.write(f"{out_dir}/Allrun", ALLRUN.replace("@SETUP@", setup).replace("@NP@", str(n))
               .replace("@ATTEMPTS@", str(int(run["restartAttempts"])))
               .replace("@MIRROR@", "" if run.get("mirrorTo") in (None, "") else str(run["mirrorTo"]))
               .replace("@MIRROREVERY@", str(int(float(run["mirrorEvery"]))))
               .replace("@MESH_STEP@", MESH_STEP[meta["mesher"]]
                        + (SPLIT_STEP if meta["splitTop"] and meta["mesher"] == "blockMesh" else "")),
               0o755)
    foam.write(f"{out_dir}/Allstop", ALLSTOP, 0o755)
    explain.case(out_dir)
    foam.write(f"{out_dir}/Allclean", """#!/bin/sh
# Removes the mesh, results and logs; keeps the setup.
cd "${0%/*}" || exit
. ${WM_PROJECT_DIR:?}/bin/tools/CleanFunctions
cleanCase
rm -rf 0 run.status run.pid run.solverpid run.stop log.Allrun
""", 0o755)
    return b


# The run scripts every case gets (WP UI.4, decision 0147). Allrun prepares
# the case (mesh, fill, decomposition), then runs celFoam under a watcher:
# a run that stops before its end time (a crash, a killed process, a
# container restart followed by ./Allrun) continues from its last write,
# up to ATTEMPTS times. run.status says where the run stands.
ALLRUN = """#!/bin/sh
# Written by celSetup (WP UI.4). Runs the case; resumes from the last write
# (a checkpoint every writeInterval; startFrom latestTime).
#   ./Allrun               run here, restarting after a crash
#   ./Allrun --background  the same, detached: log.Allrun, run.status
#   ./Allstop              stop; ./Allrun again continues from the last write
cd "${0%/*}" || exit
CELSETUP="${CELSETUP:-@SETUP@}"
command -v celSetup >/dev/null 2>&1 && [ ! -x "$CELSETUP" ] && CELSETUP=celSetup
NP=@NP@
ATTEMPTS=@ATTEMPTS@          # restarts after a stop before the end time
MIRROR="@MIRROR@"            # copy the case here while it runs (empty: off)
MIRROR_EVERY=@MIRROREVERY@   # s between copies

status() { echo "$*" > run.status; echo "Allrun: $*"; }

prepare() {
    if [ ! -f constant/polyMesh/faces ]; then
@MESH_STEP@
    fi
    if [ ! -f 0/alpha ]; then
        python3 "$CELSETUP" --fill . || exit 1
    fi
    if [ "$NP" -gt 1 ]; then
        [ -d processor0 ] || decomposePar -force > log.decomposePar 2>&1 || exit 1
    fi
}

latest() {
    d=.
    [ "$NP" -gt 1 ] && d=processor0
    ls -1 "$d" 2>/dev/null | grep -E '^[0-9.eE+-]+$' | sort -g | tail -n 1
}

mirror() {
    [ -n "$MIRROR" ] || return 0
    mkdir -p "$MIRROR" || return 0
    if command -v rsync >/dev/null 2>&1; then
        rsync -a --exclude 'run.*' ./ "$MIRROR/" 2>/dev/null
    else
        cp -a . "$MIRROR/" 2>/dev/null
    fi
}

# A laptop with 2 cores and 4 threads: Open MPI 4 and 5 count the cores and refuse a third
# process. Allowed here, as OpenFOAM's own scripts do; not inside a cluster job, where a
# refusal shows that the job asked for too few tasks. Open MPI also ties each process to one core and
# starts at the first core for every run: two runs at a time share the same cores and are
# twenty times slower. So the system places the processes here.
if [ -z "$SLURM_JOB_ID$PBS_JOBID$LSB_JOBID" ]; then
    export OMPI_MCA_rmaps_base_oversubscribe=1
    export PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
    export OMPI_MCA_hwloc_base_binding_policy=none
    export PRTE_MCA_hwloc_default_binding_policy=none
fi

solve() {
    logged=$(cat log.celFoam 2>/dev/null | wc -l)      # lines of the runs before this one
    if [ "$NP" -gt 1 ]; then
        mpirun -np "$NP" celFoam -parallel >> log.celFoam 2>&1 &
    else
        celFoam >> log.celFoam 2>&1 &
    fi
    spid=$!
    echo "$spid" > run.solverpid
    # asked to stop just before Allstop could read that number
    [ -f run.stop ] && kill "$spid" 2>/dev/null
    if [ -n "$MIRROR" ]; then
        ( while kill -0 "$spid" 2>/dev/null; do sleep "$MIRROR_EVERY"; mirror; done ) &
    fi
    wait "$spid"
    rc=$?
    rm -f run.solverpid
    return $rc
}

# Time $1 was cut short: celFoam writes uniform/celFoamWrite last, on every
# processor (decision 0162)
cut_short() {
    [ -n "$1" ] && [ "$1" != 0 ] || return 1
    grep -q 'marker uniform/celFoamWrite' log.celFoam 2>/dev/null || return 1
    if [ "$NP" -gt 1 ]; then
        for p in processor*; do
            [ -f "$p/$1/uniform/celFoamWrite" ] || return 0
        done
        return 1
    fi
    [ ! -f "$1/uniform/celFoamWrite" ]
}

set_aside() {
    for d in "$1" processor*/"$1"; do
        [ -d "$d" ] && mv "$d" "$d.incomplete"
    done
    echo "Allrun: time $1 set aside as $1.incomplete" >> log.Allrun
}

# this run, not an earlier one in the same log
finished() { tail -n "+$((logged + 1))" log.celFoam 2>/dev/null | tail -n 3 | grep -q '^End'; }

watch() {
    echo $$ > run.pid
    n=0
    failedAt=none
    first=$(latest)
    if cut_short "$first" && { ls ./*/uniform/celFoamWrite || \
        ls processor0/*/uniform/celFoamWrite; } >/dev/null 2>&1; then
        # the whole watcher was killed during a write (a case without any
        # marker was written by an older celFoam: keep its last write)
        set_aside "$first"
        first=$(latest)
    fi
    while :; do
        if [ -f run.stop ]; then       # also one asked for during the preparation (decision 0201)
            rm -f run.stop
            status "stopped at time $(latest); ./Allrun continues"
            rm -f run.pid
            return 0
        fi
        status "running from time $(latest) (attempt $((n + 1)))"
        solve
        rc=$?
        mirror
        if finished; then
            status "finished at time $(latest)"
            break
        fi
        [ -f run.stop ] && continue
        n=$((n + 1))
        t=$(latest)
        if [ "$t" != "$first" ] && cut_short "$t"; then
            set_aside "$t"
            t=$(latest)
        elif [ "$t" = "$failedAt" ] && [ "$t" != 0 ]; then
            # stopped twice without a new write: a file of the last write may
            # be damaged; set it aside and use the one before
            set_aside "$t"
        fi
        failedAt=$t
        if [ "$n" -gt "$ATTEMPTS" ]; then
            status "failed: celFoam stopped $n times (exit $rc), last write $(latest); see log.celFoam"
            rm -f run.pid
            return 1
        fi
        echo "Allrun: celFoam stopped (exit $rc) before the end time; restart $n of $ATTEMPTS" >> log.Allrun
        sleep 2
    done
    if [ "$NP" -gt 1 ]; then
        reconstructPar -newTimes > log.reconstructPar 2>&1
    fi
    rm -f run.pid
}

case "$1" in
    --background)
        rm -f run.stop       # of an earlier run; from here on a stop holds
        prepare
        nohup "$0" --watch >> log.Allrun 2>&1 &
        echo "Allrun: running in the background (process $!): log.celFoam, run.status; ./Allstop stops"
        ;;
    --watch)
        watch
        ;;
    *)
        rm -f run.stop
        prepare
        watch
        ;;
esac
"""

ALLSTOP = """#!/bin/sh
# Written by celSetup (WP UI.4). Stops a run started by Allrun; the last
# write is kept and ./Allrun continues from it.
cd "${0%/*}" || exit
touch run.stop
if [ -f run.solverpid ]; then
    kill "$(cat run.solverpid)" 2>/dev/null
fi
echo "Allstop: stop requested; run.status shows when it has stopped"
"""


# --- material fill ----------------------------------------------------------

def _inside(pts, poly):
    """Even-odd point in polygon, vectorised: pts (n, 2), poly (m, 2)."""
    if len(pts) > 20000:
        return np.concatenate([_inside(pts[i:i + 20000], poly)
                               for i in range(0, len(pts), 20000)])
    x, y = pts[:, 0][:, None], pts[:, 1][:, None]
    a = poly
    b = np.roll(poly, -1, axis=0)
    ay, by = a[:, 1][None, :], b[:, 1][None, :]
    ax, bx = a[:, 0][None, :], b[:, 0][None, :]
    cond = (ay > y) != (by > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = ax + (y - ay) * (bx - ax) / (by - ay)
    return (cond & (x < xi)).sum(1) % 2 == 1


def fill(case, nsub=8):
    """Write 0/alpha and 0/rho: alpha is the material fraction of the open
    part of each cell (the part outside the STL bodies), from nsub x nsub
    sample points per cell (weighted by radius on a wedge)."""
    meta = json.load(open(os.path.join(case, "system", "celSetup.json")))
    mesh = foam.PolyMesh(case)
    cells, polys, wedge = mesh.front_polygons()
    fillp = np.array(meta["fill"])
    solids = [np.array(s) for s in meta["solids"]]
    u = (np.arange(nsub) + 0.5) / nsub
    U, Vv = np.meshgrid(u, u)
    U, Vv = U.ravel(), Vv.ravel()
    alpha = np.zeros(mesh.nCells)
    openf = np.ones(mesh.nCells)
    Q = np.array([q if len(q) == 4 else np.vstack([q, q[-1:]]) for q in polys])   # (n, 4, 2)
    lo, hi = Q.min(1), Q.max(1)

    def near(poly):
        return ~((hi[:, 0] < poly[:, 0].min()) | (lo[:, 0] > poly[:, 0].max())
                 | (hi[:, 1] < poly[:, 1].min()) | (lo[:, 1] > poly[:, 1].max()))
    todo = near(fillp)
    for sp in solids:
        todo |= near(sp)
    idx = np.nonzero(todo)[0]
    ns = len(U)
    for k0 in range(0, len(idx), 2000):
        kk = idx[k0:k0 + 2000]
        q = Q[kk]                                              # (m, 4, 2)
        # bilinear map of each quad (corner order as in the face)
        p = (((1 - U) * (1 - Vv))[None, :, None] * q[:, None, 0]
             + (U * (1 - Vv))[None, :, None] * q[:, None, 1]
             + (U * Vv)[None, :, None] * q[:, None, 2]
             + ((1 - U) * Vv)[None, :, None] * q[:, None, 3])  # (m, ns, 2)
        p = p.reshape(-1, 2)
        w = np.maximum(p[:, 0], 0) if wedge else np.ones(len(p))
        w = w.reshape(-1, ns)
        w = np.where(w.sum(1, keepdims=True) > 0, w, 1.0)
        solid = np.zeros(len(p), bool)
        for sp in solids:
            solid |= _inside(p, sp)
        mat = _inside(p, fillp) & ~solid
        solid, mat = solid.reshape(-1, ns), mat.reshape(-1, ns)
        wo = (w * ~solid).sum(1)
        of = wo / w.sum(1)
        c = cells[kk]
        openf[c] = of
        alpha[c] = np.where(wo > 0, (w * mat).sum(1) / np.where(wo > 0, wo, 1), 0.0)
    alpha = np.where(alpha > 1 - 1e-9, 1.0, np.where(alpha < 1e-9, 0.0, alpha))
    rho = meta["rho"] * alpha
    os.makedirs(os.path.join(case, "0"), exist_ok=True)
    tm = meta.get("thermal")
    for name in os.listdir(os.path.join(case, "0.orig")):     # p, T, ...: as written
        if name not in ("alpha", "rho") and not (name == "T" and tm):
            shutil.copy(os.path.join(case, "0.orig", name), os.path.join(case, "0", name))
    fields = [("alpha", alpha), ("rho", rho)]
    if tm:
        T = np.where(alpha > 0, tm["T0"], tm["voidT"])
        if tm["zone"]:
            cen = np.zeros((mesh.nCells, 2))
            cen[cells] = np.array([np.mean(q, axis=0) for q in polys])
            x0, y0, x1, y1 = tm["zone"]["box"]
            inz = (cen[:, 0] >= x0) & (cen[:, 0] <= x1) & (cen[:, 1] >= y0) & (cen[:, 1] <= y1)
            T = np.where(inz & (alpha > 0), tm["zone"]["T"], T)
        fields.append(("T", T))
    for name, val in fields:
        src = open(os.path.join(case, "0.orig", name)).read()
        body = "nonuniform List<scalar>\n%d\n(\n%s\n)" % (len(val), "\n".join(f"{v:.10g}" for v in val))
        open(os.path.join(case, "0", name), "w").write(
            re.sub(r"internalField   uniform \S+;", lambda _: "internalField   " + body + ";", src, count=1))
    # full-geometry mass placed (wedge: scale by 2 pi / wedge angle)
    vol = (alpha * openf * np.abs(mesh.V)).sum()
    if wedge:
        # flat-faced wedge cell: r dr dy 2 sin(t) cos(t)
        vol *= math.pi / (math.sin(meta["theta"]) * math.cos(meta["theta"]))
    elif meta.get("plane"):
        # per metre of depth, both halves when the mesh is half (symmetry plane)
        vol *= meta["plane"]["mirror"] / meta["plane"]["depth"]
    return dict(mass=vol * meta["rho"], target=meta["mass"], cells=int((alpha > 0).sum()),
                unit=meta.get("massUnit", "kg"))


def mesh(case):
    """Mesh a written case with its mesher (system/celSetup.json).
    Returns (ok, message)."""
    meta = json.load(open(os.path.join(case, "system", "celSetup.json")))
    if meta.get("mesher") == "import":
        try:
            usermesh.import_mesh(case, meta["importSpec"])
            return True, usermesh.finish_import(case)
        except ValueError as e:
            return False, str(e)
    if meta.get("mesher", "blockMesh") == "gmsh":
        from . import gmsh_mesh
        ok, msg = gmsh_mesh.mesh_case(case, meta.get("patchTypes", {}))
        return split_top(case, msg) if ok and meta.get("splitTop") else (ok, msg)
    if shutil.which("blockMesh") is None:
        return False, "blockMesh not found: source OpenFOAM's bashrc, then run ./Allrun"
    with open(os.path.join(case, "log.blockMesh"), "w") as f:
        r = subprocess.run(["blockMesh"], cwd=case, stdout=f, stderr=subprocess.STDOUT,
                           env=dict(os.environ, PWD=os.path.abspath(case)))
    if r.returncode != 0:
        return False, "blockMesh failed, see " + os.path.join(case, "log.blockMesh")
    msg = "blockMesh mesh written"
    return split_top(case, msg) if meta.get("splitTop") else (True, msg)


def split_top(case, msg):
    """Cut the inlet out of the patch top (feed.py). Returns (ok, message)."""
    with open(os.path.join(case, "log.inlet"), "w") as f:
        for cmd in (["topoSet"], ["createPatch", "-overwrite"]):
            r = subprocess.run(cmd, cwd=case, stdout=f, stderr=subprocess.STDOUT,
                               env=dict(os.environ, PWD=os.path.abspath(case)))
            if r.returncode != 0:
                return False, "making the inlet patch failed, see " + f.name
    return True, msg + ", with the patch inlet"


def run_mesh_and_fill(case):
    """Mesh (blockMesh or Gmsh), then the fill. Returns (ok, message)."""
    ok, msg = mesh(case)
    if not ok:
        return False, msg
    res = fill(case)
    return True, fill_message(res)


def fill_message(res):
    geo = "" if res["target"] is None else f" (geometry {res['target']:.1f} {res['unit']})"
    return f"filled {res['cells']} cells: {res['mass']:.1f} {res['unit']} placed{geo}"
