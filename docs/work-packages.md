# Work packages

Each package fits in one to three working sessions and is done when its test passes.
Phases and gates are explained in the plan doc (link in `STATUS.md`).
Each package gets a brief in `docs/wp/` before work starts (see `docs/MANAGEMENT.md`).
Constitutive models for bulk solids are tracked in `docs/constitutive-models.md`.

| ID | Work package | Done when |
| --- | --- | --- |
| 0.1 | Repository, build against pinned OpenFOAM, CI | Empty solver builds and runs in CI |
| 0.2 | CLAUDE.md, STATUS.md, decisions folder | Files exist and describe the plan |
| 0.3 | Target problems, units, material data | Spec file agreed with Sia |
| 0.4 | Fast OpenFOAM setup for fresh cloud sessions | New session builds and tests in under 10 minutes |
| 1.1 | 1D elastic Lagrange-plus-remap prototype | Converges at second order on a smooth wave |
| 1.2 | 1D plasticity and history remap | Elastic-plastic wave matches analytic |
| 1.3a | 2D plane-strain prototype, elastic waves | P and S waves at 0 and 45 degrees converge; reduces to 1D |
| 1.3b | 2D rotation, plasticity and formulation decision | Rotating disc keeps its stress; decision note written |
| 1.4 | Single-point constitutive driver: elastic, J2, Drucker-Prager, Mohr-Coulomb | Triaxial strengths match closed form |
| 2.1 | Eulerian library skeleton and solver fields | Runs empty cycles serial and on 2 processors, fields written |
| 2.2 | Constitutive library interface, elastic and J2 | Single-point unit tests pass |
| 2.3 | Lagrange step in C++: face Riemann solver, objective stress update | Waves, rotation, shear, walls, parallel checks pass |
| 2.4 | Remap in C++, single material | Reduces to 1D; conservative, monotone, second order |
| 2.4b | Lagrange step plus remap, integration checks | 2D prototype checks reproduced by celFoam |
| 2.5a | Drucker-Prager in C++ | Matches the 1.4 reference on all paths |
| 2.5b | Mohr-Coulomb in C++ (corners, apex) | Matches the 1.4 reference on all paths |
| 2.5c | Mohr-Coulomb tension cut-off (Python reference, then C++); split from 2.5b, decision 0011 | Cut-off returns match the reference; uniaxial tension stops at the cut-off |
| 2.6 | Phase 2 benchmarks. Done 2026-11-18 on the wedge, decision 0063 (`tests/test_taylor_wedge.sh`) | Taylor bar within tolerance (shortening 5 %, widening 20 % against the axisymmetric Abaqus benchmark) |
| 3.0 | Silo benchmark definition and reference values | Janssen, Beverloo and column-collapse values sourced |
| 3.1p | Prototype gravity, walls and settling | Settled tank follows Janssen |
| 3.2p | Prototype free surface (material plus void) | Lake at rest, translating and falling blocks, separation |
| 3.2q | Prototype column collapse (split from 3.2p, decision 0021) | Column collapse run-out, top and deposit slope within decision 0019 |
| 3.2r | Prototype column collapse deposit slope (split from 3.2q, decision 0023) | Deposit body without whole-cell steps (done, decision 0024); toe split to 3.2s |
| 3.2s | Prototype collapse toe: stress in partly filled cells (split from 3.2r, decision 0024) | Same test as 3.2q: run-out, top and deposit slope within decision 0019 (slope as a fitted line, decision 0025; done) |
| 3.3p | Prototype silo discharge (target T0) | Outlet opens, no leak before, mass balance exact, rate independent of head (rate law split to 3.3q, decision 0026) |
| 3.3q | Prototype silo discharge rate (split from 3.3p, decision 0026) | Steady rate, D^1.5 law with C 1.0 to 1.9, independent of E and mesh |
| 3.3r | Prototype discharge rate at T0 stiffness (split from 3.3q, decision 0027) | Rate at E = 0.1, 1, 10 MPa within 10 percent, no noise in the dead zones |
| 3.2t | One rule set for collapse and discharge (split from 3.3r, decision 0028) | Collapse test passes with rules 12 and 13 on, run-out at 1 and 10 MPa within 0.1 |
| 3.1 | C++ gravity and wall boundaries (smooth, frictional) | celFoam settles a tank, matches the prototype |
| 3.2a | C++ void and free surface (split from 3.2) | celFoam passes the 3.2p checks (`tests/test_void.sh`) serial and on 2 processors |
| 3.2b | C++ column collapse: shear cap (rule 8), rule 9, neither rule 12 nor 13 (decision 0029; split from 3.2) | Column collapse run-out at E = 0.1, 1, 10 MPa recorded against decision 0019 |
| 3.3 | C++ outlet boundary that opens | Material leaves only after the opening time, mass balance exact |
| 3.4 | Silo discharge in celFoam (target T0), serial and parallel | Matches the prototype and the reference values; rate at E = 0.1, 1, 10 MPa within 10 % with the same code as the collapse (settles rules 12 and 13, decision 0029) |
| 3.4b | C++ discharge rate independent of E (split from 3.4, decision 0034) | `tests/manual/test_discharge_stiffness.sh` passes at 10 mm and at 5 mm (0.1, 1 MPa) while `tests/test_collapse.sh` still passes |
| 3.6a | mu(I) friction (Barker-Gray regularised where a well-posed range exists, decision 0037) in the constitutive library, Python then C++ (decision 0036) | Single-point simple shear at fixed pressure gives mu(I) to 1e-6 over I = 1e-4 to 1; mu_2 = mu_s reproduces the present MC/DP paths bit for bit; C++ matches Python |
| 3.6b | Steady inclined layer (Bagnold profile) in celFoam with mu(I), E = 0.1, 1, 10 MPa | Surface speed and profile within 5 % of the exact solution at 0.1 MPa; the error against E measures the numerical viscosity (recorded either way) |
| 3.6s | Mesh dependence of the collapse shear band (split from 3.6b, 2026-11-17) | `tests/manual/test_shear_band.sh` runs a = 0.5 at 10, 5, 2.5 mm with MC and mu(I), mass kept, widths and run-outs recorded (decision 0038) |
| 3.6c | Plastic-wave impedance at flowing faces in the Riemann solver (replaces rules 8 and 12 if it matches them). Closed 2026-11-17 without its done-when; rest split to 3.6c2 (decision 0040) | 3.6b profile within 5 % at all three E, `tests/test_collapse.sh` still passes |
| 3.6c2 | Inclined layer at 10 MPa and the top cell (split from 3.6c, decision 0040): floor cell stuck and slow body at 10 MPa; top cell next to void slides (stress-free at 10 MPa). Done 2026-11-17 (decision 0044) | 3.6b profile within 5 % at all three E, 5 mm, `tests/test_collapse.sh` still passes |
| 3.6d | Silo discharge with mu(I) and the new impedance. Closed 2026-11-17 without its done-when (1 MPa about 20 % slow; decision 0045) | `tests/manual/test_discharge_stiffness.sh` passes at 10 mm and 5 mm (the 3.4b done-when), C within decision 0019 |
| 3.6f | Why the silo drains about 20 % slower at 1 MPa (split from 3.6d). Closed 2026-11-18, finding recorded (decision 0046) | Each E as a band of three runs; the cause named with runs that switch it on and off |
| 3.6g | Dilatancy in the mu(I) law (compressible mu(I)/phi(I), decision 0046 proposal). Closed 2026-11-18 without its done-when (decision 0048) | Silo bands at 1 and 10 MPa within 10 % of 0.1 MPa at 10 mm, inclined layer still passes; kernel `tests/test_dilatancy.sh` |
| 3.6h | Smooth blend of the full and partly filled rules (proposed in decision 0048). Closed 2026-11-18 without its done-when (decision 0049) | Silo bands within 10 % at 10 mm, inclined layer still passes |
| 3.6e | Column collapse with mu(I) against experiments (Lube 2005, Lajeunesse 2005). Done 2026-11-18 at 10 mm (decision 0050: T0 rule set mu(I) + flowImpedance + normalCap) | Run-out and final height within the decision 0019 bands at a = 0.5 and 2, at T0's real E |
| 3.5 | Cohesion in the silo (arching, flow or no flow) | Flow stops below a critical outlet width |
| 3.7a | Solid inlet: a patch that feeds fresh material (speed over time, density, stress), decision 0060. Done 2026-11-18 | `tests/test_inlet.sh`: nothing in while closed, fed mass exact, mass balance 1e-12, the fed material lands and comes to rest, 2 processors match serial |
| 3.7b | Silo fed from the top while it discharges (tutorial `siloFed`, first with `inlets`). Done 2026-11-18 | `tests/test_fed_silo.sh`: outflow with a feed of R/2 and R within 10 % of the unfed R; matched feed holds the tank mass within 3 %; tank = initial + fed - discharged to 1e-10 |
| 3.7c | Filling a silo through an inlet while the outlet is closed: fed material is not damped, choke feed (`maxPressure`), warnings, inlet in the setup tool (decision 0172). Done 2026-12-25 | `tests/test_silo_inlet.sh`: heap with damping equal to the heap without; pressure under a choke feed below 1.1 `maxPressure`; the log warns of a full silo and of an inlet past the wall |
| 3.7d | Thin falling streams: free fall and landing at the density of the feed (`looseFall`, `overfillStress` with inlets, decision 0173). Done 2026-12-25 | `tests/test_silo_inlet.sh`: speed within 6 %, flux within 5 % and centre of mass within 3 % of free fall; where it lands within 1 % of the feed's density on average, no cell more than 3 % above |
| 3.7e | The landing rule acts only where material falls onto other material (decision 0178). Replaced by 3.7f | - |
| 3.7f | Contact across a gap that closes in the step (decision 0180). Done 2026-12-26 | `tests/test_silo_inlet.sh` check 8: density where a stream lands within 1 % without any landing rule; `tests/test_fed_silo.sh` check 5, also at 10 MPa (`tests/manual/test_fed_silo_stiff.sh`): no stress above 6 column weights and no speed above a free fall at any step |
| 3.7g | One void per cell in the remap (decision 0181). Done 2026-12-26 | `tests/test_void.sh` check 6: a cohesionless block that moves at an angle through empty cells keeps its density to 1e-8 and stays free of stress, on 1 and 2 processors |
| 3.7h | Loose surfaces and slow flow (decisions 0182 to 0186). Done 2026-12-26 | `tests/test_collapse.sh` (1 and 2 processors agree to 1e-10 with a loose toe), `tests/test_fluidisation.sh` (a lifted bed follows the gas speed), `tests/test_wedge_silo.sh` (wedge and 3D quarter within 3 %), `tests/test_celsetup_numerics.sh` (the recommended rules) |
| 3.7i | Dense spots at free surfaces, shear across gaps, room taken by moving bodies (decisions 0187, 0188). Done 2026-12-26 | `tests/test_gap.sh` (density of every full cell is the one its pressure explains; no stress across a gap) |
| 3.7j | Friction of a wall under flowing material (decision 0191). Done 2026-12-26 | `tests/test_sliding_layer.sh`: a flat layer slows at g tan(delta) within 1 % on a smoother floor and at g sin(phi_m) on a rougher one, 1 to 20 cells thick, 1 and 10 MPa, 3D, 2 processors |
| 3.8a | Axisymmetric wedge: wedge patches in the Lagrange step and remap, time step from the in-plane cell size (no free surface), decision 0061. Done 2026-11-18 | `tests/test_wedge.sh`: Lamé thick cylinder within 1 % at 2.5 mm beyond two wall cells (wall cells first order); lake at rest with axis cells; cylindrical Janssen tank within 5 % of Janssen for a circular bin (was 2 %; 5 % as the Cartesian check, measured 2.0 %); 2 processors match serial |
| 3.8b | Free surface on the wedge: hoop part of the radial flux in the void closure and slab lengths, decision 0061 addendum. Done 2026-11-18 | `tests/test_wedge_void.sh`: lake at rest, falling plug and T0 void-top tank (within 5 % of circular Janssen) on a wedge, mass 1e-12, 2 processors match serial (the done-when said "as `tests/test_void.sh`"; its translating and separating blocks are Cartesian-only motions) |
| 3.8c | Cylindrical silo discharge on the wedge, central circular outlet. Done 2026-11-18, decision 0062 (outlet D 0.06 m: the quarter needs 3 cells across) | Rate within the 3D Beverloo band (published C, k); same tank as a coarse 3D quarter model within 10 % |
| 3.8d | STL walls on a wedge (conical hopper), later | Conical hopper discharges; rate recorded against Rose-Tanaka |
| 3B.1 | N-material volume fractions with isoAdvector | Pure advection keeps interfaces sharp |
| 3B.2 | Mixed-cell closure | Two-material impact conserves mass and momentum |
| 3B.3 | Per-material history remap | Plastic strain stays with its material |
| 3B.4 | General meshes (polyhedral, snappyHexMesh): PLIC void on general cells, void closure along face normals, face extrapolation to the face centre, time step from cell inradius (not planned, decision 0041) | Silo settle and outlet tests pass on a polyhedral mesh |
| 4.0 | Investigate Lagrangian-Eulerian contact schemes (LS-DYNA constraint and penalty coupling, Abaqus CEL contact, cut-cell, immersed boundary) | Sourced comparison, prototype experiments, recommendation agreed with Sia |
| 4.1 | Rigid body: STL input and kinematics (decision 0041) | Body moves on prescribed path |
| 4.2 | Contact search near the body | Cut cells found, unit tested |
| 4.2b | Bodies whose sides lie on mesh faces (decision 0179). Done 2026-12-26 | `tests/test_body_cells.sh`: volumes, open areas and wall areas of cells cut by a body flush with mesh faces within 5e-5 of the exact value, on both sides of the faces |
| 4.3a | Fixed STL walls with Coulomb friction (cut-cell moving walls, decision 0042) | Janssen tank with STL walls, aligned and tilted 10 deg, within 2 / 5 % of mesh-boundary walls, no leakage |
| 4.3c | STL walls with the free surface and outlets (split from 4.3a) | Void and slab rules at cut cells; a block falling onto a tilted STL floor stops without leaking; silo settle with STL walls and void top |
| 4.3b | Moving bodies: coupling forces both ways and reaction output (decision 0042) | No leakage in a push test |
| 4.3d | Free bodies: motion from the material force and gravity (split from 4.3b) | Dropped block comes to rest carrying its weight, momentum kept |
| 4.3e | Rough walls: wall adhesion (split from 4.4b) | Rough pile within 15 % of 11.94 at 10 mm |
| 4.5 | Silo and hopper discharge with STL walls | Flat tank rate within 5 % of mesh-boundary walls; hopper runs and its rate is recorded |
| 4.4 | Strip footing benchmark (split 2026-11-18: pile to 4.4b) | Bearing capacity factor near 5.14 |
| 4.4b | Pile section moving sideways through clay (Randolph and Houlsby 1984) | Smooth limit 9.14 cu D within 10 % |
| 4.4c | Strip footing on sand (Martin 2005 N_gamma, phi 30) | Smooth N_gamma 7.653 within 15 % (closed without it, decision 0057) |
| 5.1 | Hex8 element with hourglass control | Patch test passes |
| 5.2 | Lagrangian-only Taylor bar | Matches published result |
| 5.3a | Two-way deformable coupling (split 2026-11-18) | Steel footing push follows the rigid one within 5 %, density within 2 % |
| 5.3b | Soft deformable bodies | Soft footing shortens as an elastic column within 20 %, density within 2 % |
| 5.4 | Projectile benchmark | Steel slug into clay within 5 % of the rigid reference run; both within 30 % of the Prandtl energy estimate |
| 6.1 | MPI with Lagrangian bodies | 1 and N cores agree (decision 0080: exact phase, then outcomes within the round-off band) |
| 6.2a | Restart (split 2026-11-18) | Restarted run matches continuous run, bit for bit |
| 6.2b | Mass scaling of deformable bodies (split from 6.2; later, on request) | Quasi-static push with scaled elements gives the unscaled force within 5 % |
| 6.3a | Parallel scaling (split 2026-11-18) | Speed-up on 1, 2, 4 processors recorded for the T0 tank at 10 and 5 mm |
| 6.3b | Validation report (split 2026-11-18) | Report published: every benchmark with reference, result, tolerance, test, known issues |

Note: the skeleton written in 0.1 already covers part of 2.1 (explicit loop and CFL step).

Note (2026-11-14): 1.3 split into 1.3a and 1.3b to keep each within three sessions.

Note (2026-11-14, WP 1.3b): decision 0013 fixes the C++ formulation for 2.3 and 2.4:
cell-centred, unsplit face Riemann solver, Jaumann rate by Hughes-Winget, one
constitutive call per cell per step, per-field remap limiters (MC; superbee for
history). 2.3's rigid-rotation test is the WP 1.3b disc check; 2.3 also re-runs the
simple-shear and 45 degree impact checks and measures its stable Courant number.

Note (2026-11-14, decision 0016): Sia's primary target is 2D silo discharge (T0 in
`docs/spec/target-problems.md`). Phase 3 is now the silo: packages ending in "p" are
Python prototypes that start at once; 3.1 to 3.4 are their C++ counterparts and follow
WP 2.3, 2.4 and 2.4b. The old 3.1, 3.3, 3.4 (several materials per cell) are now 3B;
the old 3.2 (void) is 3.2p and 3.2; the old 3.5 (column collapse) was inside 3.2p and
is 3.2q since 2026-11-14 (split: the run-out depends on the Riemann solver's dissipation,
decision 0021). 3.2q fixed the run-out (face shear cap, decision 0023); the deposit
slope is split to 3.2r (2026-11-14). 3.2r removed the whole-cell staircase (decision
0024); the toe, which needs partly filled cells to carry stress, is split to 3.2s
(2026-11-14).
3.3p ran T0 end to end with an outlet; its rate is set by the Riemann solver's
dissipation, so the rate law is split to 3.3q (2026-11-15, decision 0026).
3.3q found the low rate was an outlet bug (a partly filled outlet cell shut the face,
decision 0027); with it fixed the rate law holds at 5 mm and E = 0.1 MPa, but the rate
still falls with E (81 / 73 / 54 kg/s/m at 0.1 / 1 / 10 MPa, 10 mm), split to 3.3r
(2026-11-15).
3.3r made the rate independent of E (normal jump cap and dispersed void, rules 12 and
13, decision 0028), but the rules make the column collapse run too far, so they are on
only in the discharge; reconciling them is split to 3.2t (2026-11-15).
3.2t found no single rule set in the split prototype (decision 0029): every variant of
rule 12 that keeps the 10 MPa collapse stopping also slows the discharge. Closed without
its done-when; the C++ silo packages start with the full jump terms and measure both
cases with one code (2026-11-15).
3.4b (decision 0035) added rule 12 in C++ (`normalCap`): 10 mm met, 5 mm still -16 %, closed without its done-when; Sia to choose E = 0.1 MPa or mu(I). 3.4 found the C++ rate falls with E with the collapse code (10 mm: 74 / 66 / 71 kg/s/m
at 0.1 / 1 / 10 MPa; 5 mm: 78 / 55 at 0.1 / 1 MPa) and parallel matches serial; closed
without its done-when, the E independence split to 3.4b (2026-11-16, decision 0034).
Phases 4 to 6 (Lagrangian bodies, contact, FE, parallel scaling) are unchanged but come
after T0. 2.6 (Taylor bar) done on the wedge (decision 0063).

Note (2026-11-15): WP 4.0 added at Sia's request: a thorough comparison of contact
schemes before any coupling code is written. It is the first package of Phase 4 and
can be started earlier if wanted, since it needs only the 2D prototype. Tank walls are
mesh boundaries, not contact, so the silo track does not depend on it.

Note (2026-11-15): 3.2 split into 3.2a (void, decision 0031) and 3.2b (shear cap and
column collapse) to keep each within three sessions.

Note (2026-11-17): Sia asked for wall interactions from STL and about mesh types.
Decision 0041: the Eulerian mesh stays Cartesian hex and STL walls are immersed rigid
surfaces (as in Abaqus CEL); polyhedral or snappyHexMesh meshes would need a PLIC void
on general cells first (3 to 4 packages, not planned). 4.3 split into 4.3a (fixed STL
walls with friction, what Sia asked for) and 4.3b (moving bodies); 4.5 added (silo and
hopper with STL walls). Order: 4.1 (done), 4.0 and 4.2 (may run side by side), 4.3a,
4.5, 4.3b, 4.4.

Note (2026-11-18): WP 4.3a done without the free surface (decision 0047). 4.3c added:
STL walls with void and outlets, which 4.5 needs. Order: 4.3c, 4.5, 4.3b, 4.4.

Note (2026-11-18): WP 4.3c done (decision 0051, tutorial `stlSilo`). Its tank check
compares with the mesh-wall tank with void (not the lid version): the free-surface tank
itself is up to 17 % off the no-void one (STATUS known issues). Next: 4.5, 4.3b, 4.4.

Note (2026-11-18): WP 4.5 done (decision 0052, tutorial `stlHopper`): STL tank +4.4 % against
mesh walls (bands of three runs at 0.1 MPa); hopper rate recorded. Next: 4.3b, 4.4.

Note (2026-11-18): WP 4.3b done (decision 0053): prescribed-motion bodies push the material;
free bodies (motion from the force) are left for when a case needs them. Next: 4.4.

Note (2026-11-18): WP 4.4 split: the strip footing is 4.4 (done, decision 0055, Prandtl
within 8 % at 10 mm and 1.9 % at 5 mm); the pile is 4.4b: the lateral limit of Randolph and Houlsby (1984), done (decision 0056).

Note (2026-11-18): Sia asked for two things Abaqus CEL cannot do and asked for both
("Please make these two possible in the solver"): a solid inlet (3.7a, 3.7b) and
axisymmetric runs on a wedge so a cylindrical silo needs no quarter model (3.8a to 3.8d).
A wedge mesh keeps every internal face along r or z, so the Cartesian rule of decision
0031 holds inside the mesh; only the two wedge sides are tilted and no material crosses
them. The work is in the wedge faces (rotated cell state, hoop terms), the time step
(cbrt(V) collapses at the axis), the slab rules (cells widen with r, triangles at the
axis) and the outlet on the axis. Order: 3.7a, 3.7b, 3.8a, 3.8b, 3.8c; 3.8d later.


Note (2026-11-18, phase 6): 6.2 split into 6.2a (restart) and 6.2b (mass scaling, kept
for later: the material's step, not the elements', sets the cost of the coupled runs,
since deformable bodies are subcycled, decision 0072), and 6.3 into 6.3a (scaling) and
6.3b (validation report). Phase 6 decisions are numbered from 0080.

Note (2026-11-19, accuracy pass before packaging): Sia asked to fix accuracy issues
before the install package. A.1 (ranking and the first fixes, decisions 0090, 0091)
done; A.2 (body near a free surface) done when `tests/manual/test_body_above_surface.sh`
passes. A.3 split (decision 0093): A.3a the steel packing (a geometry bug) done; A.3b
robust free-surface small cells and the sliver fix merged (decision 0094); A.4 the
sand footing with psi 30 (decision 0095: surface cells dilate, excess is a rate effect);
A.5 split from A.4: rate-free Mohr-Coulomb flow impedance, done when the sand footing
reads within 15 % of N_gamma at two push speeds. Mass flow and mesh dependence wait for Sia's validation case. Decisions for
this pass are numbered from 0090.

Note (2026-11-19, conical hopper validation, Sia's validation case and the last item
before the Linux install package): Sia supplied two papers (Zheng and Yu 2015; Couto et
al. 2013). Case spec in `docs/spec/conical-hopper.md`, decision 0100; decisions for this
series are numbered from 0100. Packages:

| WP | Title | Done when |
| --- | --- | --- |
| H.1 | Case spec and reference data | `tests/test_hopper_spec.sh` passes (data consistent with the geometry and the papers' closed forms) |
| H.2 | Conical hopper walls on the wedge (was 3.8d) | Couto silo filled at rest on the wedge with a cut-cell hopper wall: mass held, cylinder pressure on Janssen (K = nu/(1-nu), decision 0101) within 10 %, closed outlet holds |
| H.3 | Couto silo wall pressure, MC and DP | Case A pass bands met by both models (at rest and at 0.5 s of discharge) |
| H.3b | Drucker-Prager robustness in discharge | Couto silo DP run to 1.5 s at maxCo 0.399, 0.4 and 0.401: largest speed below 5 m/s, stress below 100 kPa |
| H.4 | P1 basic hopper discharge, MC and DP | Case B: outlet-centre plateau within 20 % of 1.37 m/s, mass flow, both models, psi 1 deg; psi 5 deg reported |
| H.5 | Flat-bottomed silo Beverloo sweep | Case C: C within 20 % of 0.59 at D0 0.1, 0.2, 0.3 m |
| H.6 | Mesh and shear band check | Cases A and B at 5 mm cells: results within the bands and within 10 % of 10 mm; report added to `docs/results/validation-report.md` |

Note (2026-11-19, angled cells): Sia wants wall-aligned (body-fitted) hopper meshes and
said it is very important that the solver handles angled hex cells of varying shape.
Audit in `docs/spec/angled-cells-audit.md`, decision 0103. Every package keeps Cartesian
meshes bit-for-bit. Packages:

| WP | Title | Done when |
| --- | --- | --- |
| G.1 | Time step on angled cells, skewed-mesh CI test | `tests/test_angled_cells.sh` passes: sheared-mesh P-wave as accurate as Cartesian, leaning-cell column at the solver's own step on the closed-form stress |
| G.2 | Free surface, void closure and remap along mesh lines | `tests/test_angled_free_surface.sh` passes: lake at rest on leaning cells (mass exact, surface flat, stress within 5 % at most, 0.5 % on average) and column collapse on cells leaning both ways within 3 cells of Cartesian |
| G.3 | Walls, friction, outlet, inlet and surface layers on angled faces | Block sliding down a frictional angled wall at the closed-form speed; outlet discharge on an aligned hopper mesh |
| G.4 | Wedge with fanned trapezoid blocks | Couto silo at rest on the aligned wedge mesh with free surface: Janssen within 5 % |
| G.5 | STL walls on angled meshes | STL wall on a sheared mesh holds material like the Cartesian case, or a clear error |
| G.6 | MPI and restart on angled meshes | 4-processor and restarted runs of the G.2 case match serial to round-off |
| G.8 | The same case on a turned mesh gives the same result; STL walls on turned meshes (decision 0190). Done 2026-12-26 | `tests/test_turned_mesh.sh`: tank, STL walls, gas, moving body with heat, turned by 30 degrees, first order: same result within 1e-4 while rounding stays below that |
| H.7 | Couto comparison on the aligned mesh | `tests/manual/test_hopper_pressure.sh` on the aligned mesh, compared with the cut-cell results |


## Mesh dependence: nonlocal fluidity (N series, decision 0111)

Sia (2026-11-20): needed before the Linux install, with cohesion and compaction.

| WP | Title | Done when |
| --- | --- | --- |
| N.1 | Fluidity field and the point update | `tests/test_nonlocal.sh`: homogeneous simple shear gives the local law mu_s + b I to 1e-6; steady fluidity across a 1D layer with a stress gradient matches an independent Python solution to 1 % |
| N.2 | Coupled into the Eulerian step: sheared layer | A granular layer sheared between a moving lid and a rough base, under gravity, on 3 meshes (cells 2, 1, 0.5 d; the band is about 3 d, decision 0111): the shear band width converges (in d) and the velocity profile matches the 1D nonlocal solution within 5 % |
| N.3 | Mesh convergence of the column collapse | Collapse a = 0.5 on 10 / 5 / 2.5 mm with the T0 set plus nonlocal: band width and run-out converge (5 and 2.5 mm within 5 %; now 0.30 / 0.33 / 0.43, decision 0038) |
| C.1 | Cohesion in the nonlocal law | Homogeneous shear with c = 500 Pa: mu* = tau/(P + c cot phi) = mu_s + b I* (decision 0112) |
| C.2 | Vertical cut (cohesive column) | Critical c of the a = 0.5 column inside Terzaghi's limits (230 to 344 Pa) on 5 and 2.5 mm, MC and DP |
| C.3 | Cohesion in the sheared layer | N.2 with c: band and profile within 5 % of the 1D nonlocal solution with P* |
| K.1 | Compaction cap in the kernel | Isotropic and oedometer loading on eps_v = lambda* ln(P/P0), unloading elastic, MC and DP (decision 0113) |
| K.2 | Cap in the Eulerian solver: settling column | Every loaded cell on ln(rho/rho0) = P0/K + lambda* ln(P/P0) within 2 %, mass conserved, at rest |
| K.3 | Filling from the top with the cap | The decision 0108 top fill no longer doubles the wall pressures |
| K.3a | Rest relaxation (decision 0114) | Top-filled box K mid-deposit 0.35-0.50 (0.87 without); gravity-on box unchanged (`tests/test_rest_relax.sh`) |
| K.4 | Cap with STL walls (decision 0124) | The K.2 column between STL walls on the line within 2 %, settles as the mesh-wall column within 1 % (`tests/test_cap_stl.sh`) |
| K.5 | Wheat compaction values; Couto at rest with the cap, coarse mesh | Published lambda* for wheat; GA0-GA7 cap on and off against Couto |
| K.6 | Pressure-dependent stiffness (dropped 2026-11-24, decision 0124) | Kernel and settling-column checks |
| K.7 | 4 mm Couto with the cap, MC and DP (dropped 2026-11-24, decision 0124) | At rest GA0-GA5 against Couto; discharge inside 110-131 kg/s |


## Tutorials (TU series, decision 0140)

Sia, 2026-11-26: tutorial cases from the validated cases, in three categories (solid
only, solid-fluid, solid-fluid-temperature), then the manual rebuild. Brief:
`docs/wp/WP-TU.1.md`.

| WP | Title | Done when | ETA |
| --- | --- | --- | --- |
| TU.1 | Solid-only tutorials in `tutorials/solid/` | `tests/test_solid_tutorials.sh` passes (index, README sections, figures, short run of every case) | 3 h + runs |
| TU.2 | Solid-fluid tutorials in `tutorials/solidFluid/` | the same checks for that folder | Done 2026-11-30 (ergunPackedBed, consolidatingColumn, fluidisationOnset added) |
| TU.3 | Solid-fluid-temperature tutorials in `tutorials/solidFluidThermal/` | the same checks for that folder | Done 2026-11-28 (hotAirPackedBed, movingBedHeatedWall, heatedAirChannel, hotSiloDischarge) |
| TU.4 | Tutorials of version 2.3.0: new `conicalSilo`, `flatBottomedBin` and `wedgeHopper` (Ngo et al. 2027), `coutoHopper` with the sharp corner of the real silo, `cylindricalSilo` run again; theory curves beside the results | `tests/test_solid_tutorials.sh` and `tools/check_manual.py` pass with all results filled in | Done 2026-12-25 |
| TU.5 | The tutorials explain themselves (Sia, 2026-12-25): a comment on every entry of every input file, "What this case teaches" on every page, one guide for a new Claude agent (`tutorials/LESSONS.md`); all 25 tutorials run again in full with 2.3.0 | `tests/test_tutorial_comments.sh`; results on the pages from the new runs | Done 2026-12-25 |
| TU.6 | A tutorial for every capability (Sia, 2026-12-25: "each capability would need a tutorial, which will serve as a template for future users"): nine for those without one | `tests/test_solid_tutorials.sh` and `tests/test_thermal_tutorials.sh` pass with them (short run of each, figures, sections) | Done 2026-12-25 |

## User manual (M series, decision 0116)

Sia (2026-11-22): a comprehensive user manual as HTML pages: setup, theory with
citations, validation. No new runs. Pages in `docs/manual/`, checked by
`tests/test_manual.sh`. Brief and log: `docs/wp/WP-M.md`.

| WP | Title | Done when |
| --- | --- | --- |
| M.0 | Skeleton, home and reference pages, checker | `tests/test_manual.sh` passes: NAV, links, citations, equations, required terms |
| M.1 | Installation | `install.html` in NAV, test passes, covers cloud setup, laptop install, build, tests |
| M.2 | Quick start | `quickstart.html`: the siloDischarge tutorial run end to end, outputs explained |
| M.3 | Case setup reference | `case-setup.html`: every dictionary keyword the code reads is documented (checked) |
| M.4 | Meshing guide | `meshing.html`: wall-aligned blockMesh, STL shell, cell-size rules |
| M.5 | Theory I: equations and numerics | `theory-equations.html`: governing equations, Lagrange step, remap, void, time step |
| M.6 | Theory II: material models | `theory-materials.html`: elastic, J2, DP, MC, mu(I), nonlocal, cohesion, cap, walls |
| M.7 | Theory III: bodies and contact | `theory-bodies.html`: rigid bodies, hex8, cut-cell coupling |
| M.8 | Validation | `validation.html`: the benchmarks of the validation report and the Couto silo |
| M.9 | References with DOI check | every DOI on `references.html` verified against the publisher |
| M.10 | Final review, FAQ, preview | `faq.html`; every page checked at desktop and phone width, light and dark |
| M.11 | Version 2 structure: menu in three tutorial categories, checker (decision 0145) | `tests/test_manual.sh` fails for any tutorial folder without its chapter, shared sections and figure |
| M.12 | Theory: gas, temperature, assumptions and limits | `theory-gas.html`, `theory-thermal.html`, `assumptions.html` in NAV with their required terms |
| M.13 | Tutorial chapters, solid only (10) | checker passes for `tutorials/solid` |
| M.14 | Tutorial chapters, solid and gas (5) and solid, gas and temperature (4) | checker passes for `tutorials/solidFluid`, `tutorials/solidFluidThermal` |
| M.15 | Couto silo validation chapter (fine mesh, decision 0144) | `validation-couto.html` with the rate, the eight load cells and the open points |
| M.16 | Home page and stale version 1 text | home describes version 2; every page checked at 390 px and 1280 px, light and dark, no overflow, no broken image or equation |

## Version 1.0 Linux install (L series, decision 0118)

Sia, 2026-11-23: deploy the first version for Linux installation, for any Linux, with a
read-me listing what is needed and how to source OpenFOAM. One thread, one PR.

| WP | Title | Done when |
| --- | --- | --- |
| L.1 | INSTALL.md, install.sh, the celfoam command, Dockerfile | `INSTALL.md` covers each distribution family; `install.sh` installs as root and as a user |
| L.2 | coutoHopper tutorial; tutorials and manual installed | `./Allrun mc mesh` gives the 7,584-cell mesh from an installed copy |
| L.3 | Install tests | `tests/test_install.sh` passes; the workflow `install.yml` passes on a clean Ubuntu 24.04 and with Docker |
| L.4 | Version 1.0.0: VERSION, LICENSE, CHANGELOG, release notes, release workflow | merging to main publishes the v1.0.0 release |
| L.5 | Decision, STATUS, manual page | `tests/test_manual.sh` passes |
| L.6 | HPC clusters (decision 0149): OpenFOAM from modules, `--build-openfoam`, `--apptainer`, `celfoam slurm`, version 2.2.0 | `tests/test_cluster_install.sh` passes; `install.yml` passes the Rocky Linux 9 job and the Apptainer step |
| L.7 | Clusters without internet (decision 0150): `tools/make_offline_bundle.sh`, install from the bundle, Python wheels into the prefix, OpenFOAM found from the PATH, version 2.2.1 | `tests/test_offline_install.sh` passes |
| L.8 | Cluster install guide for an AI assistant: `docs/CLUSTER_AGENT_INSTALL.md` (checks, route, offline bundle, install, verify, SLURM, troubleshooting; which OpenFOAM each download carries) | `tests/test_cluster_agent_guide.sh` passes |
| L.9 | Module-toolchain cluster fixes from the first real offline install (decision 0151): wheels for Python 3.9 to 3.14 and pip, gmsh library, MPI link check, job scripts with `module reset` and `srun --mpi=pmix`, multi-node Apptainer, version 2.2.2 | `tests/test_cluster_toolchain.sh` passes |
| L.10 | Root cause of the glibc 2.34 cluster failures (decision 0152): only `hypot` differs, via `cubicEqn` in `principal()`; isolated stuck slivers made inert in the remap (test_inlet); footing and drop checks measured against round-off spread; wedge hoop rate and tension unload in partly filled cells (decision 0153) | `tests/test_isolated_sliver.sh` passes; `tests/test_inlet.sh` passes with glibc 2.39 and with glibc 2.34's `hypot` swapped in; `tests/test_wedge_void.sh` falling plug peak speed after landing within 5 times the landing speed |
| L.11 | Cluster packaging for 2.2.3 (decision 0154): the brief's four test fixes; install copy skips install-time folders; Apptainer route on several nodes through `celfoam-mpirun-ssh` (image's mpirun over ssh, `celfoam slurm --launch`, default for `-N` > 1); libGLU and libOpenGL shipped for gmsh; install log names; guide; CI job with glibc 2.34's libm; version 2.2.3 | `tests/test_cluster_toolchain.sh` passes (launcher, hostfiles, GL libraries); CI job `build-and-test-glibc234-libm` passes |
| L.12 | Add-ons in the installer and the package for clusters (decision 0171): `install.sh --addon`, `tools/make_offline_bundle.sh --addon` (image built with the add-on inside), `celfoam test`, `tutorials` and `version` cover them; clear message when the library is missing | `tests/test_strength_variable.sh` passes (strength at the strain a library supplies, against theory); `tests/test_offline_install.sh` packs, installs offline and checks the add-on `tests/addon`; `tests/test_cluster_agent_guide.sh` passes |
| L.13 | One command that checks every capability of an installation without the internet (decision 0174): `celfoam test --all`. Done 2026-12-25 | `tests/test_capability_check.sh`; the job `rocky-cluster` runs all of it in an installation on Rocky Linux |

## Case setup tools (S series, decision 0119)

Sia (2026-11-23): setting up cases, above all the mesh, is the hard part. A
parametric case generator, a pre-run mesh checker and a setup GUI, all before
the Linux installation package. Brief and log: `docs/wp/WP-S.md`.

| WP | Title | Done when |
| --- | --- | --- |
| S.1 | `celSetup case.yaml`, conical hopper template | `tests/test_celsetup.sh`: the Couto example gives the validated mesh and STL exactly, Mesh OK, 1503 kg placed, celFoam runs and resumes |
| S.2 | Every property with default, unit and description | `celSetup --template` writes a commented file with every entry; the GUI and manual read the same list |
| S.3 | `celCheck` mesh checker | Reports the time step to within 1 % of celFoam's first step, cell sizes against d and the nonlocal length, non-orthogonality, run time, picture |
| S.4 | Setup GUI (local browser page) | Forms from the schema, live geometry and mesh, checker verdict, save and run |
| S.5 | Templates: flat-bottom silo, plane hopper, plane tank, footing | Each writes a case that passes checkMesh and runs 50 steps |
| S.6 | Wider axis column near the outlet | Time step gain shown by celCheck, Couto at-rest pressures unchanged in a short check |
| S.7 | Manual pages and tutorial | `tests/test_manual.sh` passes with the setup pages |

G series (Sia 2026-11-23 18:08 UTC, after v1.0.0): the HTML setup GUI, meshing with
Gmsh or blockMesh, and user-provided meshes. Replaces S.5-S.7 above.

| WP | Title | Done when |
| --- | --- | --- |
| G.0 | Setup tools up to date with v1.0.0, merged | PR #77 merged on green CI |
| G.1 | Gmsh mesher for the conical hopper (decision 0120) | `tests/test_celsetup_gmsh.sh`: same cells and patches as blockMesh, Mesh OK, time step within 1 %, celFoam runs |
| G.2 | GUI: mesher choice and comparison | GUI test meshes with either and shows both |
| G.3 | GUI: load a user mesh, pick patches, assign boundary conditions | A polyMesh and a .msh load, patches listed, a case written that runs 50 steps |
| G.4 | Polish: load/save, examples, field errors | GUI test covers each |
| G.5 | More templates (flat-bottom silo, plane tank, plane hopper, footing), both meshers | Each passes checkMesh and runs 50 steps |
| G.6 | Optional faster-time-step mesh options (off by default) | Gain shown by celCheck; at-rest pressures unchanged in a short check |
| G.7 | Manual page and tutorial | `tests/test_manual.sh` passes with the setup pages |

## Version 2: gas in the pores and the void (F series, decision 0125)

Sia, 2026-11-24: version 2 couples a fluid (air) to the solver; Stage A then B,
gas only, no temperature. Several drag laws for users; every test uses
`ergunWenYu` (Sia, 2026-11-24). Fully parallel: every test from F.2 on also runs on 2 and
4 processors against serial; F.9 adds a speed test. One thread and one PR per package; Sia gets a report after
each. Briefs: `docs/wp/WP-F.x.md`. References: `docs/spec/gas-references.md`.

| WP | Title | Done when | ETA |
| --- | --- | --- | --- |
| F.0 | Plan in the repo, references, gas and grain data | `tests/test_gas_reference.sh` passes; decision 0125; briefs F.1-F.9 | 2 h |
| F.1 | Gas fractions and the `celFluid` skeleton | phi_s, phi_g, k written for a settled column; phi_s equals the set packing within 0.5 %; v1 unchanged bit for bit with gas off; 2 processors match serial | 2 h |
| F.2 | Pore pressure in a rigid bed; drag-law selector with `ergunWenYu` | Permeameter against Ergun within 1 %; step diffusion against erfc within 2 %; gas mass to 1e-12 | 3 h |
| F.3 | Effective stress and volume-change source | Gas-filled column against Terzaghi within 3 %; column at rest stays at p0; stable with 0.1 mm grains at the v1 step | 5 h |
| F.4 | Free surface, void and outlet for the pore gas | Venting through a free top within 3 % of the closed form; v1 void tests pass; outlet face carries the gas boundary | 3 h |
| F.5 | Air-impeded discharge (end of Stage A) | Coarse grains within 5 % of the dry rate; fine grains slow with the published trend within 20 %; checkpointed runs | 2 h + 3 h runs |
| F.6 | Gas momentum in the void | Channel flow against Poiseuille within 1 %; still air stays still to 1e-10 m/s; step set by the solid | 4 h |
| F.7 | Gas through and around grains; more drag laws (`ergun`, `wenYu`, `diFelice`, `syamlalOBrien`, `beetstra`) | Each law matches its closed form to 1e-10; with `ergunWenYu`, U_mf against Wen-Yu within 10 % and settling against Richardson-Zaki within 10 %; Stage A within 1 % | 6 h |
| F.8 | Collapse in gas (end of Stage B) | Fluidised dam break against Roche et al. (2008; cited as 2010 before F.8) within 20 % (fall-back Rondon et al. 2011); mesh shown to Sia first | 2 h + 2 h runs. 2026-11-24: case, test and `surfaceCarry` built, test fails (-66 % run-out, parallel parts), decision 0133; split: F.8b |
| F.8b | Fluidised dam break to the paper (split from F.8, decision 0133) | F.8's done-when test passes: read Roche (2008) in full and set the case to it (floor, gas supply, run table); void flow and pore drag robust near a thin front (no p below -p0); 2/4 processors match serial from a zero-effective-stress start; 5 mm mesh | 4 h + 2 h runs. 2026-11-25: crash and cap parallel issues fixed; run-out still -62 %, parallel 1e-10 to 0.36-0.46 s then 1e-8; paper unread. Split: F.8c |
| F.8c | Dam break run-out (split from F.8b, decision 0133) | F.8's done-when test passes | 2026-11-25: paper read, case set to it (h0 0.4, a = 2, 15 deg floor, air on), `overfillStress` fixes the remap densification crash; run-out 1.25 h0; v1 dry 0.85 h0 is short too; published models read. Split: F.8d-F.8f |
| F.8d | Dry dam break calibration (decision 0133) | The dry (gas off) a = 2 column of F.8c within 20 % of Roche's pressure-balanced run-out (1.05 m from the gate, Breard et al. 2019) with published angles (Gueugneau 24/19 deg, Breard 28/12, Aravena 15 deg floor) | Done 2026-11-25: mu(I) + flowImpedance + fullBlend, 24/19 deg, 2.375 h0 (-9 %); reference regenerated on main |
| F.8e | Pore pressure as an advected-diffused field (route B, decision 0133) | gasProperties option: p_f moves with the grains and diffuses with a given kappa (Iverson & Denlinger 2001, Gueugneau 2017, Aravena 2021), effective-stress friction; F.8's done-when test passes with the fitted kappa, reported also at the theoretical kappa | 2026-11-25: `diffusivity` option, test_pore_diffusion; kappa 0.015 run-out 4.45 h0 (-23 %), front -25 %; theoretical 0.11: 3.30 h0. 5 mm: 5.12 h0 (-11 %), deposit front 1.69 m/s (-40 %) |
| F.8f | Packing-dependent friction (route A, decision 0133) | Princeton (Srivastava-Sundaresan) frictional pressure as a material option; the compressible gas model reproduces Breard et al. (2019): fluidised run-out and Fr ~ 1.4 | In progress 2026-11-25: `princetonFr` option, test_packing_pressure; compressible dam break 3.50 h0 (-39 %), dry 2.47 h0 |
| F.8g | Route B as published (decision 0133) | gasProperties frictionOnly: the pore pressure only lowers internal and wall friction (Gueugneau 2017, Aravena 2021); F.8's done-when test with it | 2026-11-25: 10 mm run-out 5.67 h0, front -26 %; 5 mm: front -16 %, run-out > 7 h0 (kappa fit mesh dependent) |
| F.8h | Support ratio carried (decision 0133) | Route B carries p/P with a second-order bounded scheme; kappa refit once on 5 mm | 2026-11-25: theoretical kappa 10 mm run-out 5.02 h0, front -26 %; 5 mm theory front -16 %, run-out to channel end; 5 mm kappa 0.22 run-out 5.64 h0, front -21.5 % |
| F.8i | Drain over the flow depth (decision 0133) | frictionOnly: zero pressure on the material's surface; `tests/test_surface_drainage.sh` | 2026-11-25: drainage test 1.1 %; dam break 10 mm 5.17 h0, 5 mm to the channel end: mesh dependence remains (grain law) |
| F.8j | Grain-law mesh dependence (decision 0137) | Dry dam break run-out within 10 % on 10/5/2.5 mm | 2026-11-26: shear damping in yielding cells removed (`yieldShearJump`); not enough; research found the slow-flow normal damping. Split: F.8k |
| F.8k | Slow-flow face damping (decision 0138) | Plain MC dry collapse run-out on 10/5/2.5 mm within 5 % (front at 20 mm thickness, Sia) | Done 2026-11-27: 3.8 %; dam break recalibrated on 5 mm (floor 22 deg, theoretical kappa): run-out +8.5 %, front -19.5 % |
| F.9a | Parallel runs with gas: why they part from serial (Sia, 2026-11-26; split from F.9) | Processor-boundary values of every gas and solid field consistent to 1e-12 (`parallelCheck`); serial and parallel before lift within 1e-10 (p); the parting after lift explained; `tests/test_gas_parallel.sh`; decision 0134 | 3 h |
| F.9b | Range of validity of the gas coupling (Sia, 2026-11-26) | Lift check warns on the onset bed within 0.9-1.1 U_mf and not on the fine hopper; range table in the manual; `tests/test_gas_validity.sh`; decision 0135 | 2 h |
| F.10 | Pore gas beside STL walls and bodies (decision 0175): cells inside a wall mirror the pressure of the gas beside them. Done 2026-12-25 | `tests/test_gas_stl_walls.sh`: packed channel between STL walls against Ergun within 1.5 % on straight and leaning cells, serial and on 2 processors |
| F.11 | Pore gas at a free surface and the heat it carries (decision 0176). Done 2026-12-26 | `tests/test_gas_free_surface.sh`: floor pressure against Ergun over the depth of the material within 0.1 %, whatever the fill of the surface cell; fine sand falling freely keeps zero gas pressure; two packings on graded cells; 2 processors 1e-9. `tests/test_gas_heat_balance.sh`: energy balance 1e-12 in four modes |
| F.9 | Restart, MPI, tutorial, manual, v2.0.0 | Restart and 2/4 processors match serial to 1e-12 on F.5 and F.8; scaling: gas costs at most 1.5x per step, 4 processors at least 2.5x serial; `tutorials/gasHopper`; manual chapter; release | 4 h |
| F.9c | Gas restart state, parallel outcomes, cost, tutorials (split from F.9, 2026-11-27) | Restart bit for bit on F.5 and F.8 (`tests/test_gas_restart_mpi.sh`); hopper 2/4 processors 1e-10; scaling measured (`tests/manual/test_gas_scaling.sh`); `tutorials/solidFluid/airImpededHopper`, `fluidisedDamBreak` (`tests/test_gas_tutorials.sh`); decision 0141. Manual chapter, validation pack and release stay in F.9 | 4 h |

Validation pack (Sia, 2026-11-24: "Include all four in validation pack"). Each runs on 1,
2 and 4 processors; results must match and run times are recorded. F.9 runs all four
in one script and writes `docs/results/gas-validation.md`.

| Pack test | What | Reference | Built in | Run time |
| --- | --- | --- | --- | --- |
| 1 | Packed-bed pressure drop: air blown up through a fixed sand column | Ergun equation | F.2 | seconds |
| 2 | Onset of fluidisation: raise the airflow until the bed lifts | Minimum fluidisation velocity, Wen and Yu | F.7 | minutes |
| 3 | Pore-pressure decay in a suddenly loaded fine-powder column | Exact diffusion (Terzaghi) solution | F.3 | minutes |
| 4 | Fine-powder hopper discharge, gas on and off | Crewdson et al. (1977) | F.5 | hours (coarse mesh) |

## Temperature (T series, decision 0136)

Sia, 2026-11-26: temperature before the manual rebuild and the version 2 release; plan
approved ("Go: T.0 to T.8 as planned"). Every test from T.1 on also runs on 2 and 4
processors against serial (1e-10). Brief: `docs/wp/WP-T.md`. References:
`docs/spec/thermal-references.md`.

| WP | Title | Done when | ETA |
| --- | --- | --- | --- |
| T.0 | References, decision, `tools/thermal_reference.py` | `tests/test_thermal_reference.sh` passes; decision 0136 | 2 h |
| T.1 | Grain conduction in a fixed bed: `celThermal`, field T, fixed, adiabatic and flux walls | Suddenly heated face against erfc within 1 %; linear steady profile on a 27 deg non-orthogonal mesh to 1e-10; energy to 1e-12 with adiabatic walls; `model none` bit for bit; 2/4 processors 1e-10 | 3 h |
| T.2 | Temperature moves with the material: remap, free surface, outlet, inlet | Translating hot block keeps its energy to 1e-12, edges 2 cells or fewer; discharge energy balance (inside + out = start) 1e-12; uniform tank stays uniform exactly | 3 h |
| T.2b | Temperature with immersed STL walls and bodies (split from T.2) | The small-cell mixing and covered-cell fill carry T; energy to 1e-12 in an STL hopper with an outlet | 2 h |
| T.3 | Convective and heat-flux walls; Zehner-Schluender bed conductivity | Cooling slab at Bi 1 and 10 against the Carslaw-Jaeger series within 1 %; k_eff equals the closed form to 1e-12 | 2 h |
| T.4 | Gas temperature and grain-gas exchange (Gunn); `equilibrium` option | Hot gas through a cold packed bed against Schumann within 1 % (planned 3 %, tightened: 20 % in h moves theta 3 %); equilibrium front speed within 1 %; uniform temperature under flow to 1e-12 | 5 h |
| T.5 | Gas heat transport in the void | Flow between heated plates, Nu_Dh against 7.541 within 3 % | 3 h |
| T.6 | Moving bed past a heated wall (validation) | Plug flow between heated plates against the slug-flow solution with the wall gap within 5 %; against Adapa et al. (2024) measured h within 20 %; mesh shown to Sia first | 2 h + 2 h runs |
| T.7 | Gas density and viscosity with temperature; plastic heating (after the F.8 thread ends) | Sealed heated box keeps p/T to 1e-10; adiabatic shear rise beta W/(rho c) to 1e-10; T.4 and T.5 within 1 % (as built: a sealed cell keeps p/T, a heated sealed box keeps its gas mass; the plastic rise is checked on a von Mises box returning to the yield surface, sigma_y d(epsPEq); T.4 and T.5 within their limits with variableGas; `tests/test_thermal_gas_state.sh`) | 4 h, done 2026-11-27 |
| T.8 | Restart, MPI, tutorial `hotSiloDischarge` (planned as `hotBedCooling`), manual, thermal validation pack | Restart and 2/4 processors match serial to 1e-10 on T.4 and T.6; temperature costs at most 1.2x a gas-on step; `test_manual` passes | 3 h |
| T.9 | Heat of plastic work where the material turns (decision 0189). Done 2026-12-26 | `tests/test_plastic_heat.sh`: heat of every strained cell under a punch equals the work by hand within 1 % | 2 h |

## Cylindrical silo in three modes (CS series, decision 0146)

Sia (2026-11-27, go 2026-11-30): a small cylindrical silo discharging in all three modes,
against Janssen (Nedderman), Beverloo and other comparisons. Results:
`docs/results/cylindrical-silo.md`.

| WP | Title | Done when | ETA |
| --- | --- | --- | --- |
| CS.1 | Silo in three modes (Couto wheat): generator, tutorials, analysis, coarse and fine dry runs, temperature restart fix | `tests/test_cylindrical_silo.sh` (rest on Janssen within 5 % in each mode, no lift, balances) and `tests/test_thermal_restart_balance.sh` pass | Done 2026-12-01 |
| CS.2 | Beverloo-grade rate: outlet with 30 cells across its radius (`./Allrun xfine`) | Run with checkpoints, rest check, rate against Beverloo (as built: mu(I) 1.276 kg/s, +21 %, C 0.70; converged, +5 % from 12 cells; constant friction 1.202 kg/s, +14 %, not converged) | Done 2026-12-02 |
| SC.1 | One-cell stress layers at silo walls and outlets (Sia 2026-12-21): face states on graded meshes; STL wall layer explained; outlet row traced | `tests/test_graded_wall.sh` passes (graded wall-column jump at most 14 Pa and 0.7x of before; uniform mesh bit-identical) | Done 2026-12-21 (decision 0155); outlet row parked |
| SC.2 | Node velocities for the wall-row strain (Sia 2026-12-22: velocity at centres and at nodes). 2026-12-22 study on the fine Couto restart (0.5 to 0.55 s, wall row against the next row in pressure): no change 10 %; decision 0142 made active on tilted cone rows 17 %; straight-line U and sigma in the mixing group 17 % (rest test passes); wall-group strain from a least-squares fit of cell-centre velocities 0.4 % but `tests/test_stl_wall_rest.sh` fails (floor wall stress 2x: the fit drops the stress terms of the face velocities). Split below. Test code: `/mnt/project-files/reports/wall-row-study/` | see SC.2a to SC.2c | Closed 2026-12-22 without a fix (decision 0156): nine in-scheme variants tested, none removes the layer and keeps the wall-at-rest test; replaced by SC.3 |
| SC.2a | Nodal solver (Maire et al. 2007 EUCCLHYD; sub-cell force l sigma n + M (u_p - u_c), M = z sum(l n n)): node velocities from the predicted cell states each step, not stored; strain increment and Lagrangian volume flux of a cell from its node velocities; option `nodalStrain` (default no), interior cells and mesh-patch walls on wedge and planar meshes | `tests/test_nodal_strain.sh`: linear velocity field reproduced to round-off; patch-wall wedge silo at rest within the limits of `test_stl_wall_rest.sh`; option off bit-identical | Part done: option `nodalStrain` on mesh faces (commit 5bcd283); stopped (decision 0156) |
| SC.2b | The same at STL walls: nodes of cut cells behind the wall take the wall condition (no penetration, Coulomb slip), as the contact nodes of Abaqus CEL do; no change to the momentum mixing of decision 0047 | `tests/test_stl_wall_rest.sh` passes with `nodalStrain yes` | Dropped (decision 0156) |
| SC.2c | Couto fine restart with `nodalStrain yes` | wall row within 3 % of the next row at 0.55 s and at 0.7 s; rate within 2 % of the default; regression test on a short cone case; decision note; default decided with Sia | Dropped (decision 0156) |
| SC.3 | Staggered Lagrange step as in Abaqus/Explicit CEL, a second scheme chosen with `lagrangeScheme staggered;` (decision 0156): node velocities and lumped masses on the mesh points, one stress point per cell, hourglass control, bulk viscosity, penalty contact on nodes | see SC.3a to SC.3d | On hold 2026-12-22 (decision 0157: not needed for the wall layer) |
| SC.3a | Element step on the mesh: shared hex kernel taken out of `hex8Body`; velocities on mesh points, sums over processor-shared points; planar and wedge meshes (side nodes tied by the rotation, axis prisms); full cells, one material, patch walls as node conditions with Coulomb friction; linear and quadratic bulk viscosity | `tests/test_staggered_step.sh`: linear velocity field to round-off, elastic wave order 2, wedge column at rest on Janssen within the limits of `test_stl_wall_rest.sh`, 1 against 4 processors to round-off | First version in, off by default, mesh walls only (`eulerianSolidStaggered.C`); on hold. Open: rest part of the test through the script, stress zigzag above the outlet, faster early discharge than the default step |
| SC.3b | Void, partly filled cells and several materials (stress and mass weighted by volume fraction); remap of node momentum (half-index shift, Benson 1992) beside the existing cell remap | `tests/test_staggered_remap.sh`: mass and momentum conserved to round-off, block advection, the dam-break and wedge-void checks within their present limits | On hold |
| SC.3c | STL walls: penalty contact with Coulomb friction on the nodes at the wall, as the Eulerian-Lagrangian contact of Abaqus | `tests/test_stl_wall_rest.sh` limits with `lagrangeScheme staggered` | On hold |
| SC.3d | Couto fine restart and full run with the staggered step | wall row within 3 % of the next rows at 0.55 s and 0.7 s; rate and wall pressures against the present validation; default decided with Sia | On hold |
| SC.4 | Sharp cylinder-hopper transition in the Couto cases (decision 0157: the wall layer comes with the 50 mm rounding) | STL wall, standard mesh then 4 mm: wall cells within 5 % of the cells 32 to 40 mm away at 0.55 s; wall pressures against Couto redone with the sharp transition; then the default of `filletTransition` and the tutorial | In progress |
| SC.5 | Strain from the material velocity, straight lines in the cells at walls (decision 0158: the wall layer is mostly numerical) | `tests/test_wall_turning.sh` (false strain at a rounded wall below 2 to 10 % of the turning rate; 40 % before) and `tests/test_stl_wall_rest.sh` pass; Couto 4 mm with the rounding: wall cell within 5 % of the next one below the rounding at 0.2 s | Closed 2026-12-23 without a new default (turning and rest tests pass with the options on; the 4 mm silo and the wave tests do not pass together) |
| SC.6 | Conical silo of Ngo et al. (2027), CMAME 464, 119610, Figs. 42 to 44, sharp transition | Wall-normal and section-averaged vertical stress 0.05 s after opening within 10 % of the published curves away from the corner; steady mass flow within 5 % for 1 and 5 degrees dilation, or the difference explained | Done 2026-12-28 with the final solver: stresses met, flow 3 to 5 % above the paper at 1 degree and 3 to 5 % below it at 5 degrees (runs to 0.4 s after opening; the gap at 5 degrees was 9 % before decisions 0180 to 0191) |
| SC.7 | Drucker-Prager hardening and softening (`cohesionCurve`, decision 0159), for the flat-bottomed bin of Ngo et al. | `tests/test_cohesion_curve.sh` passes; setup tool and manual know the entry | Done 2026-12-23 (PR #116) |
| SC.8 | Wedge hopper (Fig. 34) and flat-bottomed bin, local model (Figs. 36 to 40), of Ngo et al. | Outlet speed and mass flow within 10 % of the published curves in steady flow, or the difference explained | Done 2026-12-26: hopper met; bin peak speeds within 5 % at 1 and at 10.674 MPa (0160, 0191) |
| SC.9 | Stable time step on stretched cells and thick plane slices (decision 0161) | `tests/test_thick_slice.sh` passes | Done 2026-12-23 |
| SC.10 | Stress strip on rounded corners: cut only the lasting stress-jump velocity along the face (`stressJumpTime`, decision 0163) | `tests/test_stress_jump_time.sh` passes; on the rounded Couto silo, 4 mm, 0.1 s after opening, the hoop stress of the wall cell on the cone is within 10 % of the third cell at 0.42 m and below, and the rate within 5 % of the default | Done 2026-12-23 at 0.1 s (+7 % at 0.42 m, rate +1.5 %), option off by default; the dip of the vertical wall stress just above the rounding is explained in 0165 |
| SC.11 | Strength variable from a separate library (`strengthVariable`, decision 0164), so that a nonlocal model can live outside this repository | `tests/test_celsetup_coverage.sh` passes; the add-on's own tests pass | Done 2026-12-23 |
| SC.12 | Cause of the stress strip in the wall cells on a rounded transition (decision 0165) | `tests/manual/test_rounding_layer.sh` passes: inside the bend the shear ratio is above 0.35 with wall friction 0.2, the force of the wall layer changes along the rounding by what the shear difference across it gives (within 35 %), and with wall friction 0.45 the extra force is less than half | Done 2026-12-24 (shear ratio 0.45; force change 13.9 against 13.3 N/m; friction 0.45 leaves 4.4 of 22.0 N/m) |
| SC.13 | Cut cells at an STL cone wall that are much taller than wide carry their load: the wall stress extrapolation takes the half width of the cell as volume over the area it shows towards the wall, not the largest face-centre offset, which put the wall up to 3.8 cell widths too far inward in cells that lean with the cone (decision 0166) | `tests/test_wall_cell_void.sh` passes: on the 1 mm silo mesh that failed, 6 ms into the loading no cell below the free surface holds a void above 1e-4 and every cut cell on the lower cone carries between 0.5 and 1.5 times the pressure of the full cell beside it | Done 2026-12-24 (void 1.1e-6, pressure ratio 1.00 to 1.23; before 2.6e-3 and 0.00 to 1.23; a first remedy, a slope rule for cells with void, gave 1.00 to 9.18 and was withdrawn). The other eight wall tests pass (`tests/test_stl_wall_rest.sh`: creep 0.0026 and 0.0023 mm/s, wall stress at the floor 1.2 and 1.7 % above the mesh-patch run, as before) |
| SC.14 | The wall stress of an STL wall does not depend on where the wall cuts the mesh: stress on straight lines at immersed walls and inside merged groups of small cut cells, every velocity as before (`wallLines`, default on wedge meshes; decision 0167) | `tests/manual/test_cut_wall_alignment.sh` passes: with the wall as a mesh boundary, as an STL wall on a mesh line, and as an STL wall that leaves the wall cells 48 % and 52 % open, the two columns at the wall carry the vertical stress of the interior within 5 %, the stress just above the corner agrees with the mesh-boundary wall within 15 % and the discharged mass within 1.5 % at 0.05 s and 3 % at 0.1 s | In progress 2026-12-24 |
| SC.15 | The vertical stress does not alternate from cell column to cell column: exchange of the stress along the faces between neighbour cells (`stressExchange`, default 0.05 on wedge meshes; decision 0168) | `tests/test_stress_exchange.sh` passes: a prescribed alternation of the stress along the faces decays at the rate of the formula, a linear profile and the stress that acts on the faces stay as they are, and momentum and the volume sum of the stress are kept | Done 2026-12-25 (PR 120) |
| SC.16 | Theory curves for conical silos: Janssen, Walters and Nedderman with a rounded transition and the inertia of the flow (`tools/conical_silo_theory.py`; decision 0169) | `tests/test_conical_silo_theory.sh` passes: the published values for the Couto silo within 2 %, the closed form and the force balance of the silo | Done 2026-12-25 |
| SC.17 | STL walls: no false stress above a hopper corner; two wall faces in a cell only at corners of more than 60 degrees (decision 0170) | `tests/test_hopper_corner.sh` passes: no cell gets two wall faces at a 34 degree hopper corner, with the wall on a mesh line and inside the cells, and the corner of a wall with a flat floor keeps them | Done 2026-12-25 (PR 120) |
| SC.18 | The wall rules of 2.3.0 (`wallLines`, `stressExchange`, and the stress extrapolation at mesh side walls, `wallPatchExtrapolation`) on by default on plane and 3D meshes with the second-order step (decision 0203) | `tests/manual/test_wall_rules_plane_3d.sh` passes: plane hopper with four wall positions, the checks of SC.14; 3D quarter on cubic cells, wall cells at every open fraction within 5 % of the cells inside, corner within 15 % of the wedge, discharge within 1.5 % / 3 % of the quarter without the rules | 3D passes (11 of 11); plane 28 of 32 (two single-moment corner checks, one wall position at the limit); rules off 17 of 32 fail; Sia chose on for plane too (2026-12-28) |
| SC.19 | 3D silo on cubic cells cut by an STL cone discharges as the axisymmetric wedge on the same cells (found in SC.18: 26 % less mass by 0.1 s after the opening, with and without the wall rules; flow in the cone slower, not the outlet count) | a 3D quarter and the wedge on the same cells discharge within 3 % of each other at 0.1 s after the opening, and the 3D rate is compared with Beverloo | Cause found (decision 0232, 2027-01-01): the elastic damping of flowing material, which the silo cases of the setup tool leave out. With their rules 4.5 % instead of 26 %; the last 1.5 % to the goal are open |
| SC.20 | The stress peak at a hopper corner stays where it is, and beside a thin sliding band the stress stays even (decision 0207): the lasting part of the stress-jump velocity no longer enters the strain, except for a small share where material flows (decisions 0206 and 0212) | `tests/test_corner_creep.sh` passes: at rest the wall stress at the corner drifts by less than 2 % in a second, agrees with a finite element model below the corner, and the case with the old step fails that. `tests/test_slip_band.sh` passes: a band one cell wide slides, the blocks beside it carry an even stress that does not grow |
| SC.21 | The column of cells on the axis carries the vertical stress of its neighbour in discharge (decision 0222) | `tests/test_axis.sh` passes: an excess in the axis column spreads to its neighbours as the exchange formula says, a parabola about the axis is left alone; `conicalSilo`, 0.1 to 0.5 m above the corner: axis column within 5 % of the next one at 1 s (1.42 before); `tests/test_wedge_silo.sh` compares means of six runs (decision 0223) |
| SC.22 | The dip above a sharp corner in discharge against an independent model (decision 0224), and no division of zero by zero behind `shearCap` (decision 0225) | `tests/test_shear_share.sh` passes: the share of a shear jump is the largest that keeps the limit, and zero where a face yields and carries next to no shear (stop with sigFpe before); `rest_fe.py --silo small --emptying 0.75` and celFoam on 2 mm cells have the 90 % height of the dip within 5 mm of each other |
| SC.23 | The stress at a sharp corner of a silo at rest: no creep (decision 0227), a steady step is known at once (0228), gravity over a period of the bed (0229); equal widths in the checks of STL walls (0226) | `tests/test_corner_creep.sh` passes with its new checks: below the corner within 5 % and above it within 10 % of the finite elements (31 % with 2.4.0), no change of more than 2 % from 0.75 to 1.5 s; `test_slip_band.sh`, `test_lagrange_step.sh`, `test_stl_wall_rest.sh`, `test_angled_wedge.sh`, `test_wedge_void.sh` and `test_air_impeded.sh` pass unchanged, `test_stress_exchange.sh` with a new check for material at rest; `tests/manual/test_cut_wall_alignment.sh` passes but for one of three walls (17 %, limit 15 %, see 0226) |
| SC.24 | Rounding does not decide about a face: the part of a jump at a face on its limit, and contact in a falling stream (decision 0230); nor about the gradient in the row at a wall (0231); nor about a cell that is nearly full (0234); the short memory of 0228 only while a bed settles (0233) | `tests/test_shear_share.sh` passes with its new checks: the share is that of 60 halvings in fewer calls than 20, and the last digit of the stress costs no part of the jump; `tests/test_remap.sh` with its new check I: differences of 1e-6 along a wall change the transport across it by no more than 3e-5; `tests/test_silo_inlet.sh`, `tests/test_corner_creep.sh`, `tests/test_angled_wedge.sh` and `tests/test_air_impeded.sh` pass together (0233); `tests/test_last_void.sh`: 1e-11 to 5e-10 of void in each cell changes the stress by no more than it asks for (0234) |
| SC.25 | The round silo is compared with its quarter over most of the emptying, 98 to 64 % full (decision 0235, chosen by Sia). The stiff fed silo: several runs of two versions (0226). Done 2027-01-01 | `tests/test_wedge_silo.sh` passes with both limits unchanged; the value over the old stretch is printed |
| SC.26 | Calm stress in the hopper of a large silo while it empties (`slowFlowMin 0.1`, decision 0236). Started 2027-01-01 | `tests/manual/test_hopper_swings.sh` passes: the median swing of the hopper falls to less than 0.7 of its value, the outflow stays within 5 % |
| SC.27 | The stiff fed silo: with the old rules the outflow rises as a tank empties, and the check fed a full tank with the outflow of a half empty one (decision 0237, chosen by Sia). Split from SC.26, 2027-01-02 | `tests/manual/test_fed_silo_stiff.sh` passes with its limits unchanged, with the rules of the silo cases, and the outflow at 0.5 and 0.3 m of sand differs by at most 10 % |
| SC.28 | The long checks of `tests/manual` run on the server, all on one state of the code (decision 0238). Added 2027-01-02 | The workflow `long-checks` runs on a pull request and prints the verdict and the time of every check |
| SC.29 | Tutorial for a large silo, `tutorials/solid/largeSilo`, with the cure for swinging stress explained in its README. Asked for by Sia, 2027-01-02 | `tests/test_solid_tutorials.sh` runs it; its README compares both runs with Walters and Beverloo |
| SC.30 | Two parallel runs at a time on one workstation keep their speed (decision 0239). Found by running the tutorial of SC.29 as a user does, 2027-01-02 | `tests/test_celsetup_run.sh` checks what `Allrun` tells `mpirun` on a workstation and in a job |
| SC.31 | STL walls against mesh walls with the rules of the silo cases (decision 0241, chosen by Sia). Split from SC.27, 2027-01-02 | `tests/manual/test_cut_wall_alignment.sh` passes, all limits as they were |
| SC.32 | Why the mean stress in the cone of a large silo lies above Walters: theory of the flowing cone after Jenike (decision 0240). Found in SC.29, 2027-01-02 | `tests/test_conical_silo_theory.sh` checks the field; the README of `largeSilo` compares with it |

## Case-setup GUI for version 2 (UI series, decision 0147)

Sia (2026-11-27, go 2026-12-02 "proceed with all"): a professional, user-friendly,
comprehensive GUI for case setup and run-script generation, part of the version 2
release (the release waits for it). Builds on the v1.1 setup tool (S and G series,
decisions 0119-0122): every GUI choice is also a YAML entry, so the command line and the
GUI stay one tool. Covers all three tutorial categories. Meshing stays open source
(blockMesh, Gmsh). Brief and log: `docs/wp/WP-UI.md`.

| WP | Title | Done when | ETA |
| --- | --- | --- | --- |
| UI.0 | Plan, brief, decision | This table, `docs/wp/WP-UI.md`, decision 0147 | Done 2026-12-02 |
| UI.1 | Gas section (`gas:`): model, drag law, gas properties, solver, lift check, inflow, open patches | `tests/test_celsetup_gas.sh`: gasProperties and 0/p written for each template, keywords as the manual, the airTank example (an air-impeded plane tank) runs 50 steps with the gas | Done 2026-12-02 |
| UI.2 | Temperature section (`thermal:`): model, conductivity, grain and gas properties, wall heat, start temperatures, variable gas, plastic heating | `tests/test_celsetup_thermal.sh`: thermalProperties, 0/T (and 0/Tg) written, hot layer placed, a case runs 50 steps with the energy balance printed | Done 2026-12-02 |
| UI.3 | Case types for every tutorial: packed bed or column, dam break, cylindrical silo, footing with a body | Each new template writes a case that passes checkMesh and runs 50 steps (`tests/test_celsetup_casetypes.sh`) | Done 2026-12-02 |
| UI.4 | Run scripts: cores, checkpoint/resume, background run with watcher and restart | `tests/test_celsetup_run.sh`: a run killed mid-way resumes from its last write | Done 2026-12-02 |
| UI.5 | GUI rebuilt as a step-by-step wizard (case type, geometry and mesh, material, gas, temperature, boundaries, run, review) | `tests/test_celsetup_gui.sh` drives every step in a headless browser | Done 2026-12-02 |
| UI.6 | Boundaries panel: walls (STL or body-fitted), outlets, inlets, wedge, gas and heat conditions per patch | GUI test sets each condition and the written case has it (`tests/test_celsetup_boundaries.sh`) | Done 2026-12-02 |
| UI.7 | Run monitor in the GUI: log, time step, discharge, ETA, stop and resume | GUI test starts, stops and resumes a run and reads its progress (`tests/test_celsetup_monitor.sh`) | Done 2026-12-02 |
| UI.8 | Round trip: every tutorial in the three categories rebuilt from the GUI | `tests/test_celsetup_tutorials.sh`: each rebuilt case runs a short check | Done 2026-12-02 (19 of 22; 3 are not setup-tool cases, decision 0147 addendum) |
| UI.9 | Manual page, screenshots, hand-over to the v2 release | `tests/test_manual.sh` passes with the new setup pages | Done 2026-12-02 |

## Setup GUI in tabs, every setting editable (GT series, decision 0148, version 2.1)

Sia (2026-12-03): tabs or pages per section, every OpenFOAM case setting editable with
defaults, a navigator map. Brief: `docs/wp/WP-GT.md`.

| WP | What | Done when | ETA |
| --- | --- | --- | --- |
| GT.0 | Inventory of every input key celFoam reads, coverage test | `tests/test_celsetup_coverage.sh` lists the gaps; keys still to come are in its PENDING list, empty at GT.4 | Done 2026-12-03 |
| GT.1 | Tab layout and navigator map | browser test: every tab reachable from the tab bar and the map, map marks errors | Done 2026-12-03 |
| GT.2 | Numerics tab: solid scheme, gas solver, thermal, fvSchemes, fvSolution | `tests/test_celsetup_numerics.sh`: written case carries each edited entry, defaults write nothing new, the edited case runs | Done 2026-12-03 |
| GT.3 | Run & output tab: full controlDict, decomposition | written controlDict and decomposeParDict carry each edited entry (in `tests/test_celsetup_numerics.sh`) | Done 2026-12-03 |
| GT.4 | Remaining keys: bodies, expert switches | `tests/test_celsetup_coverage.sh` passes (146 of 146); `tests/test_celsetup_bodies.sh` | Done 2026-12-03 |
| GT.5 | Manual, screenshots, merge, v2.1 | `tests/test_manual.sh` passes, PR merged | manual and screenshots done 2026-12-03; merge when CI is green |

## Material calibration from experiments (CAL series, decision 0217)

Sia (2026-12-31): give data from common characterisation experiments and run celFoam systematically until the
material entries reproduce them. Two layers of virtual test (point driver `celPointTest` for uniform tests,
coarse celFoam cases for tests with boundaries), stages of 1 to 3 entries, discharge as validation only.
Brief: `docs/wp/WP-CAL.md`. Plan doc: https://claude.ai/artifact/YRmQub5hKggLwodd9gkMmE

| WP | Title | Done when (test written first) | Depends on | Wave | ETA |
| --- | --- | --- | --- | --- | --- |
| CAL.0 | Plan into the repository | This table, `docs/wp/WP-CAL.md`, decision 0217, `docs/spec/calibration-data/README.md` | none | 0 | Done 2026-12-31 |
| CAL.1 | Point driver `celPointTest` | `tests/test_point_test.sh`: Mohr-Coulomb and Drucker-Prager triaxial peaks match closed form to 1e-6 at 3 confining stresses; elastic K0 = nu/(1 - nu); cap loading on the lambda* line; dilatancy slope from psi; same curves as `prototype/constitutive/driver.py` to round-off | none | 1 | Done 2026-12-31, decision 0218 |
| CAL.2 | Data format and reference datasets | `tests/test_calib_data.sh`: every dataset loads and carries source, figure and accuracy; digitised Moya 2024 wheat (shear, vertical, oedometer curves), a Karlsruhe subset and Couto wall friction reproduce the paper's printed values within 2 % | none | 1 | Done 2027-01-01 (decision 0219) |
| CAL.5a | celFoam shear box and wall-shear tests | `tests/test_virtual_shear.sh`: coarse shear box at 3 normal loads gives a friction within 5 % of the point driver's plane-strain prediction; wall shear returns the input wall friction within 2 %; setup-tool templates `shearBox`, `wallShear` | none | 1 | 2 sessions |
| CAL.3 | Calibration engine `celCalibrate` (`tools/celcalib/`, `celfoam calibrate`) | `tests/test_calibrate_twin.sh`: synthetic oedometer plus triaxial with 2 % noise; E, nu, phi, psi, capLambda recovered within 2 % and inside the reported bands; identifiability flags an entry the data cannot see; an interrupted study resumes to the same answer | CAL.1, CAL.2 format | 2 | 2 to 3 sessions |
| CAL.5b | Heap and shear-cell virtual tests | `tests/test_virtual_heap.sh`: lifted-cylinder repose angle and run-out on 2 coarse meshes, reported against phi and the collapse scaling; shear-cell yield locus within 5 % of the point driver | CAL.5a | 2 | 1 to 2 sessions |
| CAL.8 | Gas and heat calibration | Twin tests for particle size and drag law from pressure drop (Ergun) and bed conductivity (Zehner-Schluender); the correct drag law wins by J | CAL.3 | 3 | 1 session |
| CAL.4 | Sand calibration, stages 1 to 4 | Karlsruhe sand fitted with both models; held-out tests reported as validation; compared with Mendez et al. 2023; closed-form checks in the report | CAL.1 to CAL.3 | 3 | 1 to 2 sessions |
| CAL.6 | Wheat chain into the Couto silo | Moya wheat fitted (point driver, then celFoam shear box for psi); frozen set into the Couto silo on 12 mm, 4 mm only if 12 mm passes; wall pressures against Couto Table 1, Janssen and Beverloo, with band-corner runs | CAL.3, CAL.5a | 3 | 2 sessions |
| CAL.9 | GUI tab, command, cluster runs | `tests/test_celsetup_calibrate.sh`: Calibrate tab loads a CSV, runs a twin study, writes the material to a case; `celfoam calibrate` writes a SLURM job array; offline bundle includes it | CAL.3 | 3 | 1 to 2 sessions |
| CAL.7 | Flow entries (optional) | mu2 and I0 from published chute data on a coarse periodic chute; nonlocal entries only if Sia reopens that work | CAL.3 | 4 | 1 to 2 sessions |
| CAL.10 | Tutorials, manual chapter, release 2.5.0 | Seven tutorials in `tutorials/calibration/` run in `celfoam test --all`; a manual page per tutorial passes the checker; release notes | all above | 4 | 2 sessions |
