# cylindricalSilo: wheat in a small flat-bottomed silo

A cylindrical silo, 0.2 m across, filled with wheat to 0.5 m. The wheat settles under
gravity for 0.4 s with the central outlet closed, then the outlet opens and it
discharges until 1.4 s. Computed on the axisymmetric wedge and compared with Janssen's
wall pressure and Beverloo's discharge rate (WP CS.1, decision 0146). The wheat is the
material of the validated Couto silo (`coutoHopper`), as Sia asked (2026-11-30).

The same silo, with the same mesh and material, is in the two other categories:
`solidFluid/cylindricalSilo` adds the air in the pores, `solidFluidThermal/cylindricalSilo`
makes the wheat and its air hot. Each adds one dictionary to this case.

## What this case teaches

- The dry member of three cases with the same silo: dry, with air
  ([solidFluid](../../solidFluid/cylindricalSilo/README.md)) and hot
  ([solidFluidThermal](../../solidFluidThermal/cylindricalSilo/README.md)). Compare them to see
  what each addition changes.
- At rest the wall stress follows Janssen with K = nu/(1 - nu). This is the check to make before
  opening any silo.
- A round silo with a flat floor flows faster in celFoam than Beverloo's formula says, on every mesh. The page says by
  how much and what to do about it.
- Wall and floor are sides of the mesh here. Where the shape allows it this is the simplest
  choice, and it has no cut cells.

More: [mesh](../../LESSONS.md#mesh), [judging a result](../../LESSONS.md#judging-a-result).

## Setup

| | |
| --- | --- |
| Silo | radius 0.10 m, flat floor, central outlet 60 mm across (15 grains), open top at 0.6 m |
| Fill | 0.50 m of wheat (H/D 2.5), void above (`system/setFieldsDict`) |
| Material | wheat of `coutoHopper` (Couto et al. 2013; decisions 0100, 0102): bulk density 856 kg/m3, Mohr-Coulomb phi 30.17 deg, c 0, dilation psi 1 deg, E 10.674 MPa, nu 0.3; mu(I) with mu2 0.8412, I0 0.279, grains 4 mm, kernels 1380 kg/m3, `flowImpedance` |
| Walls | wall and floor friction coefficient 0.20 (11.3 deg); outlet a wall with the same friction until 0.4 s |
| Mesh | body-fitted blockMesh on a 5 deg wedge: the wall, the floor and the outlet are mesh boundaries. Coarse (default): 1,958 cells, 6 columns of 5 mm over the outlet, 16 columns narrowing from 6 to 3 mm at the wall, rows 5 mm up to 0.1 m growing to 10 mm at the top. Fine (`./Allrun fine`): 7,876 cells, 2.5 mm over the outlet |

![Mesh](mesh.png)

The case files are written by `tests/cylsilo/make_cases.py` in the source tree; edit that
script and rerun it rather than the files, so the three silos stay the same.

## Numerics

- Explicit Lagrange step plus remap onto the fixed mesh (decision 0013): MUSCL-Hancock
  face states with an acoustic Riemann solver, Jaumann stress rate, time step from the
  CFL limit with `maxCo 0.4` (about 1e-5 s here).
- Axisymmetric wedge (decision 0061): OpenFOAM `wedge` patches `front` and `back`, prisms
  at the axis from blockMesh; the wall stress is extrapolated to the wall.
- Mohr-Coulomb with the mu(I) rate law (Jop et al. 2006, the form Staron et al. 2013 used
  for silo discharge) and `flowImpedance`, `shearCap`, `spreadLayers`, `normalCap`,
  `fullBlend` and the slow-flow options (decision 0185); no nonlocal term (decision 0144).
  For constant friction delete `mu2`, `I0`, `d`, `rhoS` and `flowImpedance`.
- Settling: gravity ramps in over 0.1 s (`gravityRamp`), velocity damped at 100 1/s
  (`damping`) until the outlet opens at 0.4 s. The outlet is a wall with friction until
  `openTime`, then an outflow face (decisions 0026, 0027).
- Restart: `startFrom latestTime`; `./Allrun` again with the same arguments continues a
  stopped run from its last write (every 0.05 s).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # tools/setup_openfoam.sh installs it
./Allwmake                                          # from the repository root, once
cd tutorials/solid/cylindricalSilo
./Allrun mesh     # mesh only: checkMesh and mesh.png (seconds)
./Allrun          # coarse mesh on 4 processors, about 22 minutes
./Allrun coarse 1 # on one processor
./Allrun fine     # fine mesh, about 3 hours on 4 processors
./Allrun xfine    # 30 cells across the outlet radius, about 14 hours
python3 plot.py   # wallStress.png, discharge.png, snapshots.png and silo.txt
./Allclean
```

`plot.py` needs numpy and matplotlib and the source tree (`tests/cylsilo`); set
`CELFOAM_DIR` if the tutorial is not inside it. `silo.txt` holds every number below.

## Expected results

Coarse mesh, run of 2026-12-31 with celFoam 2.4.0 (figures).

**At rest (0.4 s, outlet closed).** The wall normal stress follows Janssen's circular-section solution
(Nedderman 1992, eq. 3.13) with K = nu/(1 - nu) = 0.43, the ratio an elastic column takes when gravity is
switched on: fitted K 0.431, from -8 to +3 % of the curve between 0.05 m above the floor and 0.05 m below the
surface. The wall friction is fully mobilised (tau/sigma = 0.200) and the wall stress at the floor is 1.22 kPa
against Janssen's 1.21 kPa.

![Wall normal stress](wallStress.png)

**Discharge.** The column moves down (figure below): a flowing core over the outlet fed from above, with
stagnant wheat in the floor corners. The wall stress rises: K fitted to its mean is 0.68, and at the floor it
reaches 1.2 to 1.3 times its value at rest. It is highest where the stagnant corner meets the wall: the switch peak at the top of a hopper, here the effective hopper formed by the dead zone (Nedderman 1992, ch. 6, qualitative).

![Grain speed](snapshots.png)

![Discharge](discharge.png)

**Rate against Beverloo** (C 0.58, k 1.5: 1.054 kg/s; usual band C 0.55 to 0.65, 1.00 to 1.18 kg/s):

| Mesh | Rate, 0.7 to 1.4 s | Beverloo's C |
| --- | --- | --- |
| Coarse, 6 cells across the outlet radius | 1.424 kg/s (+35 %) | 0.78 |
| Fine, 12 cells | 1.495 kg/s (+42 %) | 0.82 |

**The silo flows faster than Beverloo's formula, a known limit.** Round silos with a flat floor flow 25 to 50 %
faster than the formula says, sand tanks with a slot lie within 12 % of silo theory. The material law has no grain size
in it other than in mu(I): real grains leave the edge of the outlet empty (the k d in Beverloo's formula, here 6 of 60
mm), and a continuum does not. Without that term the formula gives 1.37 kg/s; the coarse run is 4 % above it, the fine one 9 %. The wedge mesh is not the cause: a 90 degree sector in 3D made of the same cells
gives the same rate within 0.4 % at the same time step (`tests/test_wedge_silo.sh`).

**What to do.** Draw the outlet 1.5 grain diameters smaller. With 54 instead of 60 mm (the same number of cells) the coarse mesh gives
1.12 kg/s, 6 % above the formula and inside its band. This helps where the outlet is up to about 50 grains wide. With finer
grains the thin shear bands matter more: calibrate on one measured outlet, with the same number of cells across it in all
runs (decision 0205).

celFoam 2.2 and older gave 0.87 kg/s on the coarse mesh, 18 % too little, which looked closer. That was a
fault: the cells above the outlet were too dense and the material too slow (decisions 0181, 0185, 0191).

Mass is conserved to 1e-14 kg.
