# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""Writes 0/alpha, 0/rho and 0/sigma of fluidisationOnset: the bed fills the
lowest HB of the column at rest under gravity (vertical stress -rho g depth,
horizontal K0 = nu/(1 - nu) of it); void above. Edit the numbers below if
you change system/blockMeshDict. Called by Allrun after blockMesh.
"""
NX, NY = 8, 40              # cells (as system/blockMeshDict)
DX = 2.5e-3                 # cell size [m]
NB = 20                     # rows of bed: HB = NB DX = 0.05 m
RHO = 1643.0                # bulk density [kg/m^3] (constant/materialProperties)
G = 9.81
K0 = 0.3 / 0.7
HB = NB * DX

alpha, rho, sig = [], [], []
for j in range(NY):
    y = (j + 0.5) * DX
    bed = j < NB
    s = -RHO * G * (HB - y) if bed else 0.0
    for i in range(NX):
        alpha.append(1.0 if bed else 0.0)
        rho.append(RHO if bed else 0.0)
        sig.append(f"({K0 * s!r} 0 0 {s!r} 0 {K0 * s!r})")


def replace(name, cls, vals):
    txt = open(f"0/{name}").read()
    a = txt.index("internalField")
    b = txt.index("boundaryField")
    new = f"internalField nonuniform List<{cls}> {len(vals)}\n(\n" + "\n".join(vals) + "\n);\n"
    open(f"0/{name}", "w").write(txt[:a] + new + txt[b:])


replace("alpha", "scalar", [repr(a) for a in alpha])
replace("rho", "scalar", [repr(r) for r in rho])
replace("sigma", "symmTensor", sig)
print(f"bed {HB} m deep, {NB * NX} of {NX * NY} cells, weight {RHO * G * HB:.2f} Pa")
