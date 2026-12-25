# Solid-only tutorials

Cases with the solid (granular) material, void, walls, outlets, inlets and rigid
bodies: no gas and no temperature. Each starts from a validated or regression-tested
case, so its numbers can be trusted as far as that test goes (column "Checked by").
Start with `smokeBox` (seconds), then `siloDischarge`.

| Tutorial | What it shows | Run time | Checked by |
| --- | --- | --- | --- |
| `smokeBox` | 10 x 10 x 10 elastic box with a velocity jump: checks the install | seconds | `tests/test_smokeBox.sh` |
| `siloDischarge` | Sia's target tank (T0): settle, open the floor outlet, discharge; Mohr-Coulomb with mu(I) | 11 min (`./Allrun 0.1`: 40 s) | `tests/test_discharge.sh`, Beverloo |
| `siloCohesion` | The T0 tank with cohesion: arching over a narrow outlet, flow through a wide one | 7 min | `tests/test_cohesion.sh`, Jenike critical width |
| `siloFed` | The T0 tank fed through a solid inlet in the lid while it discharges | 30-60 min (`./Allrun 0.1`: minutes) | `tests/test_fed_silo.sh` |
| `stlSilo` | The T0 tank with walls and floor from STL files (immersed cut cells) | 10 min | `tests/test_stl_silo.sh` |
| `stlHopper` | A 60 deg hopper from STL walls, mass flow to empty | 2 min | `tests/test_stl_silo.sh` |
| `coutoHopper` | The validated Couto wheat silo on the axisymmetric wedge, wall-aligned blockMesh mesh with an STL shell; Mohr-Coulomb or Drucker-Prager | 2 h (standard) or 8 h (fine) on 4 cores | Couto et al. 2013, Zheng and Yu 2015, Beverloo |
| `conicalSilo` | The conical wheat silo of Ngo et al. (2027), written by `celfoam setup`: sharp corner, Drucker-Prager with the slow-flow options, against the published Abaqus curves | 1 h on 4 cores | Ngo et al. 2027 (wall stress, outlet flow) |
| `flatBottomedBin` | Funnel flow in a flat-bottomed bin: standing zones beside a fast core, strength that softens with strain | 20 min on 4 cores | Ngo et al. 2027 (speed across the bin) |
| `wedgeHopper` | Mass flow in a steep plane hopper with wall-aligned cells | 10 min on 1 core | Ngo et al. 2027 (outlet speed and flow) |
| `cylindricalSilo` | A small flat-bottomed cylindrical silo of Couto wheat on the wedge; Janssen at rest, Beverloo on coarse and fine meshes (decision 0146); same silo in the other two categories | 22 min on 4 cores (fine 4.5 h) | `tests/test_cylindrical_silo.sh`, Janssen |
| `setupPlaneTank` | The same kind of tank written by `celfoam setup` from a short YAML file | about 1 h (`./Allrun 0.1`: minutes) | `tests/test_celsetup.sh` |
| `stripFooting` | Coupled Eulerian-Lagrangian: a rigid STL footing pushed into undrained clay | 1 min (`--fine`: 9 min) | `tests/test_footing.sh`, Prandtl 2 + pi |
| `rigidBodyMotion` | Prescribed rigid-body kinematics: a fixed wall, a pushed and a spinning cube | seconds | `tests/test_rigid_body.sh` |

From the setup GUI: every tutorial folder here except `smokeBox` (the install check) and `rigidBodyMotion` (a
`rigidBodies` demonstration) has `celSetup.yaml`,
the same case as a setup-tool input: open it in `celfoam setup --gui`, or write the case
with `celfoam setup celSetup.yaml case`. `tests/test_celsetup_tutorials.sh` checks that
it writes the tutorial's dictionaries (decision 0147, UI.8).

Features by tutorial: mesh walls and outlets (`siloDischarge`), cohesion and tensile
strength (`siloCohesion`), solid inlets (`siloFed`), STL walls (`stlSilo`, `stlHopper`,
`coutoHopper`), axisymmetric wedge and angled hex cells (`coutoHopper`, `conicalSilo`), Drucker-Prager
(`coutoHopper dp`, `conicalSilo`, `flatBottomedBin`, `wedgeHopper`), slow-flow options and
comparison with Abaqus CEL (the last three of these), moving bodies and the force on them (`stripFooting`,
`rigidBodyMotion`), the case generator (`setupPlaneTank`,
`conicalSilo`).

Not a tutorial yet: the compaction cap (decision 0113) is checked at one point and in a
box (`tests/test_cap.sh`, `tests/test_cap_stl.sh`) but did not close the at-rest gap in
the Couto silo, so no silo tutorial uses it.

Every README has the sections Setup, Numerics, How to run and Expected results. The
figures beside each README come from full runs of the tutorial as shipped (dates in
each README); `tests/test_solid_tutorials.sh` runs a short stretch of every case.
