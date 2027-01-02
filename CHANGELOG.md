# Changelog

All notable changes to celFoam. Versions follow semantic versioning: the major number
changes when case files stop working unchanged.

## Not released yet

- In the hopper of a large silo the stress swings by half its mean and more while it empties: the silo rules leave only a hundredth of the normal damping between flowing cells, and
  pressure waves hardly fade. `slowFlowMin 0.1` in the case halves the swings with the same outflow. The setting is there since 2.0, its default stays 0.01 (decision 0236, long
  check `tests/manual/test_hopper_swings.sh`). No change of the solver.
- The setup tool refuses a fraction where a setting takes whole numbers (`nCorr 2.5`). It used to cut the fraction off without a word.
- New tutorial `solid/largeSilo`: a silo 4 m wide and 12 m high, with the cells and the start that a large silo needs, run with and without the cure for swinging stress.
- Two parallel runs at a time on one workstation no longer share the same two cores. Open MPI put both on the first cores, and they went about
  twenty times slower. `Allrun` of the setup tool and of the tutorials lets the system place the processes, except in a cluster job (decision 0239).
- The long check `test_fed_silo_stiff.sh` runs with the rules that the setup tool writes into every silo case, and the feed is the outflow at the depth of the fed tank. With the
  old rules the outflow of a stiff tank rises by a quarter as it empties; with those of the silo cases it stays the same (decision 0237). No change of the solver.
- The long check `test_cut_wall_alignment.sh` runs with those rules too (decision 0241, chosen by Sia). Without them an STL wall let out 3 to 4 % less sand than a mesh wall in the
  first 0.1 s. Same limits, no change of the solver.
- `tools/conical_silo_theory.py --radial`: Jenike's radial stress field, the full solution for the lower half of a cone in mass flow. Walters' slices read up to 40 % low there. The
  tutorial `solid/largeSilo` compares with both (decision 0240).
- All long checks of `tests/manual` run on the server on one state of the code, in a few hours (workflow `long-checks`, decision 0238).
- `test_wedge_silo` compares the round silo with its 3D quarter over most of the emptying, 98 to 64 % full, instead of 90 to 70 % (decision 0235). Same limits; one run
  scatters less over the longer part. No change of the solver.
- In axisymmetric cases the vertical stress of the cells on the axis drifted away from the next column during discharge (1.4 times as high
  in `conicalSilo` at 1 s). The term that holds neighbouring columns together left out the first two; now it reaches the axis (decision 0222).
  `celfoam test --all` checks it too (word `axis`).
- Job scripts of `celfoam slurm` drop `SLURM_CPUS_PER_TASK`, `SLURM_TRES_PER_TASK`, `SLURM_MEM_PER_NODE` and `SLURM_MEM_PER_CPU` unless they ask for them. A job submitted
  from inside another job inherited them, and on two nodes it failed.
- `tools/make_offline_bundle.sh`, run in an installed celFoam, packed the add-ons of that installation without saying so, and an
  add-on may be private. Now a package made there is the package of the source; only `--addon` packs an add-on (decision 0221).
- `test_package_text`, `test_python_version` and `test_offline_install` pass in an installed celFoam too. They read the Python
  packages and the add-ons beside the source as if they were files of celFoam. The solver was not concerned (decision 0221).
- `test_wedge_silo` compares the 3D quarter with the mean of six wedge runs instead of one. A single run scatters by 2 % in the
  rate, and the limit is 3 % as before (decision 0223).
- `shearCap` no longer stops a run with a division of zero by zero. It happened on a face that yields and whose shear has faded to
  next to nothing (below 1e-320 Pa), seen in `coutoHopper` with Drucker-Prager and `flowImpedance`. No result changes (decision 0225).
- The dip of the wall pressure just above a sharp corner is real while a silo empties too, and not only at rest: an independent finite
  element model has it. `tests/validation/silo/rest_fe.py` has the options `--emptying` and `--silo small` for the comparison (decision 0224).
- At a sharp corner of a silo at rest the wall pressure is now close to an independent finite element model. In `test_corner_creep.sh` (150 mm
  cells) that model gives 73.8 and 22.4 kPa below and above the corner, version 2.4.0 gave 67.1 and 25.9, now 71.6 and 23.7. Two causes: the scheme needed
  100 wave crossings to learn that a stress step is there to stay and smeared it meanwhile (`stressJumpCatchUp 30` where `stressExchange` is on: a few while the bed settles, decisions 0228 and 0233), and
  two terms that cure what motion makes (`stressExchange` and the alternating part of the correction) also acted in material at rest, so the rows above the corner filled up slowly.
  Now the exchange smooths only a true zigzag there and anything else a tenth as fast (`quietSpeed 0.01`, decision 0227). 0 for both settings gives the step of 2.4.0.
  What stays: a step of the stress is spread over the one or two rows on each side of it,
  since a face takes the mean stress of its two cells. That shrinks with the cells.
- The mesh check of the setup tool warns when gravity comes on too fast for the height of the bed, which locks in up to 10 % too much wall
  pressure, and when an outlet opens before the bed is at rest (decision 0229).
- The manual checks `test_cut_wall_alignment.sh`, `test_wall_rules_plane_3d.sh` and `test_fed_silo_stiff.sh` compared unequal widths at the wall
  and a mean over one swing of the outflow; now equal widths and a longer time, with the same limits (decision 0226).
- Rounding no longer decides whether a face in a falling stream passes shear on, nor about a millionth of the jump at a face on its yield limit:
  a silo with STL walls gives the same stresses on one and two processors to 2e-12 instead of 1e-6 after 83 steps. 3D runs take 8 % less time (decision 0230).
- The transport step keeps the gradient across a wall, a floor or a surface where the cells along it differ by a millionth. Such a difference had decided whether the row next to
  the wall was carried with its gradient or without it, and made runs on one and two processors drift apart (decision 0231).
- `test_cluster_toolchain` no longer needs the zlib headers for its check of a broken `mpicc` (decision 0221).

## 2.4.0 (2026-12-31)

- The stress peak at the corner between cylinder and cone of a silo no longer spreads along the wall
  with time ("fish hooks" in the wall stress, longest in large silos and long runs; 2.2.3 and 2.3.0
  have the fault). The lasting part of the face solver's velocity correction stays out of the strain
  where the material rests or creeps: `stressJumpVelocity 0; stressJumpTime 100;` and the new
  `stressJumpAcross yes; stressJumpShare 0.1;` are the defaults with the second-order step (decision
  0206). The part that alternates from cell to cell keeps its damping, else such a stress grows beside thin
  sliding bands (decision 0207). The memory of that part moves on with flowing material, turns with a wall that turns
  and ends at a free surface (decision 0212). `stressJumpVelocity 1;` gives the step of 2.3.0. Repeat runs of large silos whose stress near
  the corner matters.
- The same change corrects slow motion of cohesive material: the force on a pile pushed slowly into clay was up to 40 %
  too high on coarse cells, and a tank just below its critical outlet width crept until it broke through. The tutorial
  `adhesivePile` has a new setup at real size and agrees with Skempton's bearing capacity within 2 %; the rough pile
  section of `test_rough_pile.sh` is 3 % below the exact solution, 12 % before.
- An inlet with `maxPressure` keeps the pressure at that limit: material that presses harder goes back into the feed, off the fed
  mass, where the inlet used to stand still like a wall (decision 0208).
- The lowest layer of a bed that the gas lifts leaves the floor with the bed. A cell on the floor with a gap over it was taken as
  lying on the floor: it gained speed and stayed where it was (decision 0209).
- `stressExchange` moves the material that belongs to the pressure it exchanges. Before, the density of single cells drifted away
  from what their pressure says, by 1 to 2 % beside the walls of a tank and by 0.07 % per second in a silo at rest (decision 0210).
- The density of cut cells at STL walls lies on the straight line of their stress (`wallLines`). Before, cells beside sloping walls
  were up to 1.6 % too dense and 2.9 % too light in soft flowing material; rate and stress were right (decision 0211).
- The predicted half step of each cycle has the force of the pore gas, as it always had gravity: a bed at rest that gas carries in part
  no longer shows a speed of 0.07 mm/s that moves nothing (decision 0212).
- A difference in the last digit between two equal cells no longer switches off the gradient in the other directions in the
  transport step. A still layer with pore gas agrees to 5e-15 on one and two processors, before to 4e-9 (decision 0213).
- Three-dimensional meshes with curved lines keep their mass on several processors. A 90 degree sector of a silo lost 8e-5 of it in a
  second, because the two sides of a processor boundary read the directions of the giving cell differently (decision 0215).
- A run can go on with another number of processors (`reconstructPar`, `decomposePar`): the discharged, fed and lost mass
  go on too, and the walls keep their velocity. Before, the discharged mass was up to 40 % wrong (decision 0216).
- `celSetup` writes the STL shell of a large silo in seconds instead of minutes.
- The wall rules `wallLines` and `stressExchange` (decisions 0167, 0168) and the stress
  extrapolation at mesh side walls (decision 0061; new switch `wallPatchExtrapolation`) are on by
  default with the second-order step on plane and 3D meshes too, not only on axisymmetric
  wedges (decision 0203); off those wedges the extrapolation stays off without gravity and the
  exchange stays off with pore gas. Results of plane and 3D cases change; `wallLines no;
  stressExchange 0; wallPatchExtrapolation no;` gives the scheme of 2.3.0.
- `tests/test_author_stamp.sh` failed in an installed celFoam: without git, and over the Python
  packages and add-ons beside the source. It now leaves these alone and says SKIPPED for the one part
  that needs git. No solver change.
- The texts on Couto's silo at rest said that the load cell in the cone reads 30 to 40 % high because
  gravity comes on in a full silo. An independent finite element model gives the same pressure, and filling
  in layers explains only about a quarter of the difference; the rest is open (decision 0204).
- Why a flat floor empties too fast, and what to do: draw the outlet 1.5 grain diameters smaller for coarse
  grains, calibrate for fine ones (decision 0205).

## 2.3.0 (2026-12-28)

Wall stress and discharge of silos and hoppers, faults found by running every tutorial again
and comparing it with theory, a tutorial for every capability, and a package for clusters
with everything in it (decisions 0155 to 0202). Case files from 2.x run unchanged; results
change. `docs/release-notes/v2.3.0.md` says which runs of older versions to repeat.

Faults corrected, all of them also in 2.2.3 and older:

- Contact: a cell with a hair of void touches a neighbour that closes in on it (pressure
  bursts in flowing silos, heaps that ran flat; decision 0180). A cell has one void, not one
  per axis (stiff sand flowed too slowly, dense spots at free surfaces; 0181, 0187).
  Material is not sheared across a gap (0187).
- Friction of a rough floor or wall under flowing material with `flowImpedance` (0191).
- Principal stresses at cell faces by celFoam's own formula (0183). Thin layers (0182, 0184).
- Gas: cells beside STL walls (0175), a free surface that sinks, and the heat the gas
  carries (0176).
- Heat of plastic work where material turns (0189). STL walls on turned meshes (0190).
- Bodies whose sides lie on mesh faces (0179), and the room a turning body takes (0188).
- Inlets: fed material falls freely and lands at the density of the feed; `maxPressure`
  (0172, 0173, 0178).

Walls, flow and theory:


- STL walls: the stress of the cells at the wall lies on a straight line through the cells
  beside them, so the wall stress in the cylinder no longer depends on where the wall cuts
  the mesh (`wallLines`, decision 0167). Before, wall cells less than half open and an STL
  wall exactly on a mesh line carried 7 to 15 % too much vertical stress in flow.
- The stress no longer alternates from cell column to cell column above a hopper corner:
  neighbouring cells exchange the alternating part (`stressExchange`, default 0.05,
  decision 0168).
- A cell at the corner of an STL surface gets two wall faces only at corners of more than 60
  degrees, not at a cylinder-cone corner (decision 0170; all meshes).
- STL walls: the wall stress extrapolation took a wrong width in cut cells that lean with a
  cone wall and are much taller than wide; such cells drained at rest and could become
  unstable (decision 0166).
- The stable time step looks at the shortest side of stretched cells; before, it could be up
  to 3.4 times too large and runs blew up while settling (decision 0161).
- A run killed while it writes restarts from the last complete write with all its stored
  state (decision 0162).
- Slow flow, off by default: `yieldShearJump no; slowFlowJump yes; linearWalls yes; fullBlend
  yes; fullBlendVoid (0.02 0.2);` removes the face damping that holds slow flow back, also for
  Drucker-Prager. Use the entries together: without `fullBlend yes` a run can become unstable,
  and the solver warns at start-up (decision 0160).
- Drucker-Prager: cohesion that follows the plastic strain (`cohesionCurve`, decision 0159);
  a library outside celFoam can supply that strain (`strengthVariable`, decision 0164).
- Options for study, off by default: `stressJumpVelocity` and `stressJumpTime` (decision
  0163), `linearWalls` (0158), `faceStatePosition` (0155), a staggered Lagrange step (0156).
- New tutorials `conicalSilo`, `flatBottomedBin` and `wedgeHopper`, set up as in Ngo et al.
  (2027); `coutoHopper` has the sharp corner of the real silo.
- Every entry of every tutorial input file has a comment, every tutorial page says what the case
  teaches, and `tutorials/LESSONS.md` collects what we learned, for an AI agent or an engineer
  without our history. The setup tool writes the same comments into its cases.
- `tools/conical_silo_theory.py`: Janssen, Walters and Nedderman curves for conical silos,
  with a rounded transition and the inertia of the flow (decision 0169). `tools/silo_reference.py`:
  hour-glass theory and Beverloo. `tools/density_check.py CASE`: is every full cell as dense as its
  pressure says?
- Nine tutorials for capabilities that had none (`coutoHopperFed`, `squareSilo3D`,
  `deformablePad`, `fallingBlock`, `adhesivePile`, `compactionColumn`, `importedMesh`,
  `clusterRun`, `heatedMetalPunch`). Silo tutorials and the setup tool use the slow-flow rules
  (decision 0185); the fluidised dam break runs on published values (0192).
- `celfoam check` also looks at the long side of the cells at an outlet and so sees rows that are
  too tall (0105, follow-up). With the recommended rules the Couto silo flows at the same rate
  with rows of one and two grains; six grains give 22 % too much.

Installation:

- `install.sh --addon DIR` and `tools/make_offline_bundle.sh --addon DIR` (decision 0171);
  `celfoam test --all` checks every capability without the internet (0174).
- The container route gives MPI 2 GB of shared memory (0195). `--apptainer` takes the image from
  a file, an offline package or `CELFOAM_IMAGE` (0197). An OpenFOAM build that was killed, for
  example by a job time limit, goes on correctly when `install.sh` runs again (0198). The container route names an
  add-on that the image lacks (0199), meshes with Gmsh and opens the setup page (0200).
- `./Allstop` and `job.sh` also stop a run that is still meshing or filling its case (0201).
- `--apptainer` and `--container` no longer overwrite the `celfoam` of another installation, and a job always
  finds the `celfoam` of its own installation (0202).
- Every code file names the author, Sia Zamani, and its dates; the log of a run starts with
  version, date and author (0196, `CITATION.cff`).

Known issues: round silos with a flat floor flow 25 to 50 % faster than Beverloo's formula. Above a sharp hopper corner the wall cells of the last five rows read up to 25 %
too high unless the STL wall lies where the tutorials and the setup tool put it (wall cells just
over half open); the excess halves with the cell size.

## 2.2.3 (2026-12-14)

Same test results on glibc 2.34 clusters (Rocky/RHEL 9) as on Ubuntu, and the packaging
fixes from the first cluster's report (decisions 0152 to 0154).


- Remap: an isolated sliver that cannot move (its fluxes below the 1e-9 floor, no
  material around it) is inert like dust, instead of being accelerated in place by
  gravity (decision 0152). Root cause of the glibc 2.34 cluster failures: glibc 2.35
  changed `hypot`, which OpenFOAM's cubic eigenvalue solver calls for the principal
  stresses. Case files unchanged.
- Axisymmetric wedge with a free surface: the hoop strain rate of partly filled cells
  was always zero (the wedge sides' flux v.S vanishes; its hoop part is used now), and
  compression in a partly filled cell of an elastic material closed void before
  unloading tension left in it. Together they let cells beside the axis run away (200 to 3000 m/s)
  after an impact; now the falling plug peaks at 4 m/s (decision 0153).
- Apptainer route on several nodes: `celfoam-mpirun-ssh`, installed next to the
  `celfoam` command, runs the image's `mpirun`, which starts the other nodes' ranks over
  passwordless ssh (no SLURM MPI plugin needed). `celfoam slurm --launch mpirun|srun|ssh`;
  ssh is the default for the Apptainer route with `-N` above 1 (decision 0154).
- gmsh on compute nodes: libGLU.so.1 and libOpenGL.so.0 (conda-forge builds, sha256
  pinned) go next to gmsh's library; the offline bundle carries them in thirdparty/gl.
- `install.sh`: the copy into the prefix skips what install.sh makes there (python/,
  OpenFOAM-v2512/, bin/, etc/, the image, logs), so installing from an installed
  prefix (its tests do) no longer copies the real gmsh over a test's stand-in; the
  OpenFOAM build log name while it runs, and a note that about 40 OpenQBMM link errors
  are expected.
- Tests: the cluster report's four test fixes (`-S` and `-I` Pythons, Lmod's
  `BASH_ENV`, `CELFOAM_HOST_CMD` inside the image); `test_cluster_toolchain` checks the
  ssh launcher, its hostfiles and the GL libraries.
- `test_angled_free_surface`: run-out front interpolated where alpha falls through 0.5
  (the last half-full cell jumped a cell with round-off); limit 4 cells (Sia's choice;
  cells leaning left run out 3.5 cells further, a known issue).
- CI: a second job runs the whole suite with every libm double function from glibc 2.34
  (AlmaLinux 9.8, as the cluster; `tests/libm/shim.c` by LD_PRELOAD).

## 2.2.2 (2026-12-12)

Installs and runs on module-based HPC clusters such as Rocky 9 with EasyBuild toolchains
(decision 0151), from a cluster report. The solver is unchanged.

- `tools/make_offline_bundle.sh`: wheels for Python 3.9 to 3.14 by default and pip's own
  wheel; `--image` builds the image locally when the version is not published yet;
  `--build-image`.
- `install.sh`: pip run from the bundled wheel when the Python has none; gmsh's library
  put where `gmsh.py` looks; `--build-openfoam` refuses an MPI whose programs do not link
  (broken system `/usr/bin/mpicc`); the Apptainer wrapper passes SLURM and PMIx variables
  to tasks started by `srun`.
- `celfoam slurm`: `#!/bin/bash -l`, `module reset` before the recorded modules
  (`--no-reset`), `--srun` uses `--mpi=pmix` (`--srun-mpi`), Apptainer route on several
  nodes with `--srun`.
- Image: InfiniBand, UCX and PMIx libraries named in the Dockerfile.
- Tests: `tests/test_cluster_toolchain.sh`; `CEL_CLEAN_PATH` and friends in the cluster
  tests. Release notes: `docs/release-notes/v2.2.2.md`.

## 2.2.1 (2026-12-08)

Installs on clusters without internet (decision 0150). The solver is unchanged.

- `tools/make_offline_bundle.sh`: one file with the source, OpenFOAM v2512's source,
  Python wheels and optionally the image, made on a machine with internet.
- `install.sh` uses the bundle's `thirdparty/` (wheels into `<prefix>/python`, no pip
  needed; the image for `--apptainer`); `--wheels DIR`; `--sif` takes a docker-archive.
- OpenFOAM found from `FOAM_ETC` or from `blockMesh` on the PATH (odd module paths).
- Tests: `tests/test_offline_install.sh`. Release notes: `docs/release-notes/v2.2.1.md`.

## 2.2.0 (2026-12-04)

Installs on HPC clusters (decision 0149). The solver is unchanged.

- `install.sh` uses an OpenFOAM loaded from a module (WM_PROJECT_DIR or FOAM_BASH) and
  records the loaded modules in `etc/celfoam.sh`; `--modules` chooses them.
- OpenFOAM v2412 and v2406 accepted besides v2512; v2312 and openfoam.org refused with a
  clear message (`--any-version` to try another openfoam.com release).
- `--build-openfoam`: OpenFOAM v2512 built from source into the prefix, no root
  (`--mpi`, `--openfoam-source`); release asset `celfoam-<v>-with-openfoam.tar.gz`.
- `--apptainer` / `--sif`: the released image, now
  pushed by the release workflow.
- `celfoam slurm`: SLURM job scripts (`tools/celfoam-slurm`).
- Tests: `tests/test_cluster_install.sh`; Rocky Linux 9 and Apptainer jobs in
  `install.yml`.
- Release notes: `docs/release-notes/v2.2.0.md`.

## 2.1.0 (2026-12-04)

The setup GUI in tabs, with every setting editable (decision 0148). Input files from 2.0
open unchanged; a case left at the defaults writes the same dictionaries.

- Nine tabs (case type, geometry and mesh, solid, gas and thermal models, boundaries,
  numerics, run and output, review) and a navigator to jump to any group of entries.
- Numerics tab: solid face-solver switches and remap limiters, gas schemes, linear
  solvers and PISO corrections, `secondOrder`, `solveMomentum`, and a `schemes:` section
  for fvSchemes and fvSolution.
- Run and output: the rest of the controlDict and the decomposition method.
- Footing body: adhesion, free (mass, inertia, omega) or deformable (hex8); hopper wall
  adhesion.
- `tests/test_celsetup_coverage.sh`: every key celFoam reads, and OpenFOAM's own case
  entries, can be set from the setup tool (146 of 146).
- Look: each entry in its own card with a larger name, a soft red theme, errors in amber
  with a warning sign; light and dark.
- 3D view on every tab but Geometry & mesh and Boundaries: the meshed cells (a wedge at
  its own angle, a one-cell plane slab) inside the whole device drawn see-through; drag,
  zoom, move. `tests/test_celsetup_view3d.sh` opens every tutorial and checks it.
- Fixed: opening a case with its own mesh away from the Geometry tab stopped the page; a
  browser that drops its connection no longer prints a traceback in the terminal.
- Release notes: `docs/release-notes/v2.1.0.md`.

## 2.0.1 (2026-12-03)

Cylindrical silo validation completed; no change to the solver. Release notes:
`docs/release-notes/v2.0.1.md`. Case files from 2.0.0 run unchanged.

- Cylindrical silo (decision 0146): constant friction on the 30-cell outlet mesh gives
  1.202 kg/s, +14 % on Beverloo (C 0.66), still falling with refinement (not converged);
  mu(I) converged at 1.276 kg/s, +21 % (C 0.70), stays the shipped law. Manual,
  results page and tutorial README updated.
- `tests/cylsilo/silo_analysis.py`: a run continued from its checkpoint no longer adds a
  stale discharged-mass point (mu(I) 30-cell rate 1.278 -> 1.276 kg/s).

## 2.0.0 (2026-12-03)

Gas, temperature, a case-setup GUI, tutorials in three categories and a rebuilt manual.
Release notes: `docs/release-notes/v2.0.0.md`. Case files from 1.x run unchanged; the
tutorials moved to `tutorials/solid`, `solidFluid` and `solidFluidThermal`.

- Gas (`celFluid`, `constant/gasProperties`): pore pressure with effective stress, gas in
  the void (`model gasFlow`), six drag laws (`ergunWenYu` default), lift check, restart
  and MPI; validation pack of four tests (decisions 0125-0135, 0141). Packed,
  non-expanding beds only.
- Temperature (`celThermal`, `constant/thermalProperties`): equilibrium or two
  temperatures, Zehner-Schluender conduction, Gunn exchange, walls with h or q, gas
  properties with temperature, plastic heating; validation pack (decision 0136).
- `celfoam setup --gui` as a step-by-step wizard with gas and heat per patch, run
  scripts with a restart watcher and Allstop, a run monitor, and every setup-tool
  tutorial as an input (decision 0147).
- Tutorials in three categories (decision 0140), including the cylindrical silo in all
  three modes (decision 0146).
- Manual rebuilt: a chapter per tutorial, gas and temperature theory, assumptions,
  validation pages (decision 0145).
- STL walls on wedges take the wall stress, corner cells get one face per direction
  (decisions 0142, 0143); Couto tutorial runs constant friction by default (0144).

## 1.1.0 (2026-11-23)

Case setup tools; compaction cap with STL walls. Release notes:
`docs/release-notes/v1.1.0.md`. Case files from 1.0.0 run unchanged.

- `celfoam setup` (celSetup): a complete case from a short YAML file or from a setup page
  in the browser (`celfoam setup --gui`); templates conicalHopper (wedge or plane),
  flatBottom (silo or plane tank) and userMesh (your own mesh, a boundary condition per
  patch); meshing with blockMesh or Gmsh (decisions 0119-0121).
- `celfoam check` (celCheck): time step as celFoam computes it, outlet cells in grain
  diameters, walls, non-orthogonality, size jumps, run time.
- Optional faster-time-step mesh options, off and not validated (decision 0122).
- Manual page "Setup tool", tutorial `setupPlaneTank`.
- The compaction cap runs with STL walls (decision 0124).
- Fix: MPI_ERR_TRUNCATE in parallel free-surface runs with turned cells.

## 1.0.0 (2026-11-23)

First release. Release notes: `docs/release-notes/v1.0.0.md`.

- Eulerian solid with free surface, outlets and inlets; Lagrangian rigid and hex8
  bodies; penalty contact; STL walls; axisymmetric wedge; wall-aligned angled meshes;
  MPI; restart and checkpoints.
- Materials: linear elastic, von Mises, Mohr-Coulomb, Drucker-Prager, with cohesion,
  dilation, mu(I), nonlocal fluidity, compaction cap and K0 relaxation.
- Installation for any Linux (`INSTALL.md`, `install.sh`, `Dockerfile`, decision 0118),
  the `celfoam` command, install tests in CI, releases from `VERSION`.
- Tutorials, including the validated Couto silo (`tutorials/coutoHopper`).
- HTML user manual (`docs/manual/`).
