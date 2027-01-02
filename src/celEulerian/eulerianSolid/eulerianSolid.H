/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-14, celFoam 2.4.0 of 2026-12-31

Class
    Foam::eulerianSolid

Description
    Eulerian state of one solid material on the fixed cell-centred mesh
    (WP 2.1). Owns the fields and the constitutive model, and provides one
    method per step of the explicit cycle, so later work packages fill in a
    method rather than reshape the solver:

    - stableDeltaT()   implemented (WP 2.1)
    - lagrangeStep(dt) implemented (WP 2.3, eulerianSolidLagrange.C)
    - remap(dt)        implemented (WP 2.4, eulerianSolidRemap.C)

    Fields (cell-centred, read from the time directory if present, otherwise
    created with the default shown, written at output times):

    \verbatim
        rho     volScalarField      [kg/m^3]  default: rho in materialProperties
        U       volVectorField      [m/s]     default: 0
        sigma   volSymmTensorField  [Pa]      default: 0 (positive in tension)
        epsP    volSymmTensorField  [-]       default: 0 (plastic strain, tensor
                                              shear components)
        epsPEq  volScalarField      [-]       default: 0 (equivalent plastic strain)
    \endverbatim

    Fields created from defaults get zeroGradient patches.

    Dictionaries read:
    - constant/materialProperties: rho [kg/m^3] plus the constitutive model
      entries (type, E, nu, ...; see constitutiveModel.H).
      Optional subdictionary remapLimiters (WP 2.4), for example
      remapLimiters { rho MC; U MC; sigma MC; epsP superbee; epsPEq superbee; }
      (these are the defaults; also minmod and upwind).
    - system/controlDict:
        maxCo (default 0.4, decision 0018), the fraction of the CFL
        limit (stableDeltaT);
        solveMomentum (default yes): no holds U fixed (prescribed motion;
        face velocities are then the mean of the face states, decision 0022);
        secondOrder (default yes): no uses first-order (piecewise constant)
        face states in the Lagrange step;
        gravityRamp (default 0) [s]: gravity grows from 0 as (1 - cos) over
        this time (WP 3.1, decision 0030);
        damping (default 0) [1/s]: U <- U/(1 + damping dt) after each
        momentum update, for settling (setDamping() changes it).
    - constant/g (optional, standard OpenFOAM uniformDimensionedVectorField):
      gravity [m/s^2], default zero. Balanced in the face states by the
      hydrostatic stress jump of each cell (decision 0030).
    - constant/materialProperties, optional subdictionary walls (WP 3.1):
      patch name -> { friction <deg>; } makes that patch a rigid wall: no
      normal velocity, no tension (material separates), Coulomb shear
      traction at most tan(friction) times the wall pressure (0: smooth).
    - constant/materialProperties, optional freeSurface (default no; WP 3.2a,
      decision 0031): one material plus void. Field alpha (material volume
      fraction, read if present, default 1); rho is then the bulk density
      (cell mass over cell volume, 0 in empty cells) and U, sigma, epsP,
      epsPEq are per unit material mass. Cartesian hex meshes only.
      Material with c 0 or sigmaT 0 separates instead of carrying tension;
      a cohesive Mohr-Coulomb or Drucker-Prager material carries tension up
      to sigmaT (default c cot(phi)) and tears beyond it (WP 3.5, decision
      0054).
    - constant/materialProperties, optional subdictionary outlets (WP 3.3,
      decision 0033; needs freeSurface yes): patch name ->
      { friction <deg>; openTime <s>; } makes that patch a closed wall with
      that friction until the start of the first step at or after openTime
      (default: never; openOutlets() opens them at once), then a
      traction-free outflow face (prototype rules 10 and 10b): the material
      swept across it leaves the domain and is counted in discharged().
      Opening an outlet ends the settling stage: damping is set to 0.
    - constant/materialProperties, optional subdictionary inlets (WP 3.7a,
      decision 0060; needs freeSurface yes): patch name ->
      { speed <Function1 of t, m/s>; startTime <s>; endTime <s>;
        density <kg/m^3>; pressure <Pa>; maxPressure <Pa>; friction <deg>; }
      feeds fresh material into the domain through that patch: between
      startTime (default 0) and endTime (default never) the face moves into
      the domain at speed (normal to the patch) and the volume it sweeps is
      filled with material at density (default rho), stress -pressure I
      (default 0) and no plastic history, counted in charged(). Outside
      that time the patch is a closed wall with friction (default 0).
      maxPressure (default none; decision 0172) makes it a choke feed: where
      the material has backed up and pushes on the inlet with more than
      this, only as much enters as makes room; if it pushes harder still
      it goes back into the feed, off charged() (decision 0208).
      With inlets the field fed is the share of a cell's material that came
      in through one (written, for a look at where it goes). The settling
      damping acts on the material placed at the start only, unless a
      dampingStart is given (the end of a fill): from then on on all of it.
    - constant/materialProperties, optional subdictionary loads (WP F.3,
      decision 0128): patch name -> { pressure <Pa>; startTime <s>; }
      puts a uniform normal pressure (compression) on that traction patch
      from startTime (default 0) on; the patch moves with the material as
      a free surface does. With pore gas it acts on the effective stress
      where the gas is drained (p = 0 on that patch).
    - Immersed STL walls (WP 4.3a, decision 0047): setImmersedWalls() hands
      over the cut-cell geometry of fixed rigid bodies (constant/rigidBodies,
      friction <deg> per body; see celCoupling setImmersedWalls). Material
      then fills only the open volume of each cell (rho per open volume),
      crosses only open face areas, and rests on a wall face per cut cell.
      With freeSurface (WP 4.3c, decision 0051) alpha is the material
      fraction of the open volume.

SourceFiles
    eulerianSolid.C
    eulerianSolidLagrange.C
    eulerianSolidRemap.C
\*---------------------------------------------------------------------------*/

#ifndef Foam_eulerianSolid_H
#define Foam_eulerianSolid_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "IOdictionary.H"
#include "Switch.H"
#include "constitutiveModel.H"
#include "HashTable.H"
#include "Function1.H"
#include "PtrList.H"

#include "strengthVariable.H"

namespace Foam
{

class eulerianSolid
{
    // Private Data

        //- The fixed Eulerian mesh
        const fvMesh& mesh_;

        //- Material dictionary (constant/materialProperties)
        IOdictionary materialProperties_;

        //- Constitutive model, selected by keyword "type"
        autoPtr<constitutiveModel> material_;

        //- Nonlocal fluidity g [1/s] (WP N.1, decision 0111), solved at the
        //  start of each Lagrange step when the model has nonlocalA
        autoPtr<volScalarField> fluidity_;

        //- Supplies the plastic strain that sets the strength, or null (the
        //  cell's own, epsPEq); decision 0164
        autoPtr<strengthVariable> strengthVar_;

        //- Its value in this step
        scalarField epsStrength_;

        //- Plastic work of the last Lagrange step per material volume
        //  [J/m3], sigma : d(epsP) without the turning of epsP; empty unless
        //  trackPlasticWork() was called (decision 0189)
        scalarField plasticWork_;

        //- Compaction cap (WP K.2, decision 0113): preconsolidation
        //  pressure pc [Pa] per cell (0 = not yet loaded), mass-weighted
        //  in the remap; only with capLambda
        autoPtr<volScalarField> pc_;

        //- Mass-weighted scalars carried by the remap for other libraries
        //  (WP T.2: temperature) and their remap limiters; open inlets
        //  bring each field's patch value
        UPtrList<volScalarField> passengers_;
        wordList passengerLimiters_;

        //- Fraction of the CFL limit used for the time step
        scalar maxCo_;

        //- Update U in the Lagrange step (no: U held fixed, prescribed
        //  motion for kinematic tests)
        Switch solveMomentum_;

        //- Limited linear face states plus the half-step predictor
        //  (no: first order)
        Switch secondOrder_;

        //- Density [kg/m^3]
        volScalarField rho_;

        //- Velocity [m/s]
        volVectorField U_;

        //- Cauchy stress [Pa], positive in tension
        volSymmTensorField sigma_;

        //- Plastic strain (tensor shear components) [-]
        volSymmTensorField epsP_;

        //- Equivalent plastic strain [-]
        volScalarField epsPEq_;

        //- Face volume flux of the last Lagrange step [m^3/s]: face velocity
        //  dotted with the face area vector, positive out of the owner cell.
        //  This is the contract between lagrangeStep() and remap():
        //  after lagrangeStep(dt) the cell fields hold the values of the
        //  moved (Lagrangian) cells, whose volume is
        //      V_L = V + dt * (sum of phiL out of the cell),
        //  with rho the Lagrangian density (cell mass unchanged). remap(dt)
        //  moves the volume dt*phiL back across each face and returns all
        //  fields to the fixed mesh. Not read or written. Zero until
        //  WP 2.3 fills lagrangeStep().
        surfaceScalarField phiL_;

        //- Remap limiter per field (rho, U, sigma, epsP, epsPEq):
        //  upwind, minmod, MC or superbee. Optional subdictionary
        //  remapLimiters in materialProperties; defaults MC for rho, U and
        //  sigma, superbee for epsP and epsPEq (decision 0013 item 5).
        HashTable<word> remapLimiter_;

        //- Gravity [m/s^2] (constant/g, zero if absent)
        vector g_;

        //- Gravity ramp time [s] (controlDict gravityRamp)
        scalar gravityRamp_;

        //- Velocity damping [1/s] (controlDict damping)
        scalar damping_;

        //- Damping starts at this time [s] (controlDict dampingStart,
        //  default 0): lets material fall freely while a silo fills
        //  through an inlet, then settle under damping
        scalar dampingStart_;

        //- Damping ends at this time [s] (controlDict dampingEnd, default
        //  never; WP CAL.5a, decision 0220): a virtual lab test settles under
        //  its load, then shears without damping
        scalar dampingEnd_;

        //- Wall patches: name -> tan(friction angle) (materialProperties walls)
        HashTable<scalar> wallFriction_;

        //- Face velocity of the last Lagrange step [m/s] (diagnostics)
        surfaceVectorField vStar_;

        //- Face force of the last Lagrange step [N]: traction times area on
        //  the owner side; on boundary faces the force of the boundary on
        //  the cell (diagnostics: wall and bottom forces)
        surfaceVectorField Fstar_;

        //- Free surface (WP 3.2a, decision 0031): materialProperties
        //  freeSurface yes; one material plus void on a Cartesian hex mesh
        Switch freeSurface_;

        //- Material volume fraction [-] (1 full, 0 empty), freeSurface only
        volScalarField alpha_;

        //- Reference (material) density [kg/m^3], materialProperties rho
        scalar rho0_;

        //- Material without tensile strength (c 0 or sigmaT 0): separates
        bool noTension_;

        //- Tensile strength [Pa] at contact faces and for void opening
        //  (WP 3.5, decision 0054): 0 without tensile strength, sigmaT if
        //  given, else c cot(phi) for a cohesive material, GREAT for a
        //  material without a strength limit (elastic, J2)
        scalar tensileStrength_;

        //- Rule 8 (decision 0023; C++ WP 3.2b, decision 0032):
        //  materialProperties shearCap yes; at contact faces the shear jump
        //  term of the Riemann solution is scaled back so the face stress
        //  stays inside the Mohr-Coulomb surface (phi, c of the material);
        //  a capped face slips (each side sees its own tangential velocity)
        Switch shearCap_;

        //- Rule 12 (decision 0028; C++ WP 3.4b, decision 0035):
        //  materialProperties normalCap yes; at contact faces the normal
        //  jump term is capped at Mohr-Coulomb yield as rule 8 caps the
        //  shear jump; a full cell strains with its own characteristic
        //  velocity at capped faces (deviatoric part, volume kept)
        Switch normalCap_;

        //- sin(phi) and c cos(phi) of the shear cap
        scalar capSinPhi_;
        scalar capCCos_;

        //- WP 3.6c (decision 0040): materialProperties flowImpedance yes
        //  (Mohr-Coulomb with mu(I) only). In flowing cells (stress at the
        //  Mohr-Coulomb surface of phi_m >= phi) the face shear jump term
        //  uses the mu(I) tangent viscosity instead of the elastic S
        //  impedance, the Hancock predictor drops the elastic stress rate
        //  along the plastic flow direction, and the shear cap is skipped
        //  between two flowing cells and uses phi_m elsewhere
        Switch flowImpedance_;

        //- WP F.8j (decision 0137): materialProperties yieldShearJump no
        //  (Mohr-Coulomb or Drucker-Prager; default yes). At a face beside a
        //  yielding cell (stress within 3 % in sin(phi) of the static
        //  Mohr-Coulomb surface, partly filled cells too) the yielding side
        //  adds no elastic shear jump (zs) to the face traction: only its
        //  mu(I) viscosity with flowImpedance, else none. Elastic cells keep
        //  zs. The Riemann solver's shear damping, about rho c_s D, set the
        //  run-out of the dry dam break (it fell with E and grew 35-50 %
        //  from 10 to 5 mm cells)
        Switch yieldShearJump_;

        //- WP F.8k (decision 0138): materialProperties slowFlowJump yes
        //  (needs yieldShearJump no; default no). At a face between two
        //  yielding cells the normal jump coefficient zpL zpR/(zpL + zpR) of
        //  the Riemann solver is scaled by the Mach number max |v|/c_p of the
        //  faster side, kept between slowFlowMin (default 0.01) and 1: the
        //  low-Mach correction of Godunov schemes. Waves in elastic material
        //  and impacts (Mach near 1) keep the full jump
        Switch slowFlowJump_;
        scalar slowFlowMin_;

        //- Material that loosens (decision 0236): materialProperties loosening
        //  (default 0). A cell whose void is below this fraction is full, as
        //  long as its density stays above (1 - loosening) of the density of
        //  the packed material: granular material that gives way gets a
        //  little less dense before it separates. Without it every trace of
        //  void keeps all stress out of the cell until it has closed
        scalar loosening_;

        //- WP 3.6h (decision 0049): materialProperties fullBlend yes (with
        //  freeSurface). Instead of the nearly-full snap (decisions 0044,
        //  0045), cells with void between 1e-4 and 1e-2 blend the full and
        //  partly filled rules with a weight that falls from 1 to 0 in
        //  log(void): face states, stress predictor and flow viscosity
        Switch fullBlend_;

        //- WP F.8c (decision 0133): materialProperties overfillStress yes.
        //  A cell the remap overfills (alpha above 1 before the clip)
        //  takes the excess as an elastic volume strain ln(alpha) (mean
        //  stress -K ln(alpha)) instead of a stress-free densification.
        //  Not for a silo: it pumps pressure into a discharging one, as
        //  overfilled cells act and underfilled ones do not
        Switch overfillStress_;

        //- WP F.8f (decision 0133): packing-dependent frictional pressure
        //  (Princeton / Srivastava-Sundaresan, as Breard et al. 2019).
        //  materialProperties princetonFr > 0 turns it on: the effective
        //  mean stress of a cell is at most
        //      Pc = Fr (es - esMin)^r / (esMax - es)^s,  es = rho/(alpha rhoS)
        //  (0 below esMin); a stress above it is scaled towards the apex
        scalar princetonFr_;
        scalar princetonR_;
        scalar princetonS_;
        scalar princetonMin_;
        scalar princetonMax_;
        scalar princetonRhoS_;

        //- A.4 (decision 0095): materialProperties voidPlasticFlow; in a
        //  partly filled cell the plastic normal strain the material takes
        //  on an axis (dilation, or extension of the deviatoric flow) goes
        //  into the cell's void instead of compressing the material
        Switch voidPlasticFlow_;

        //- Void range of the blend, fullBlendVoid (v1 v2), default (1e-4 1e-2)
        FixedList<scalar, 2> blendVoid_;

        //- mu_s, mu_2, I0, d, rho_s of the flow impedance
        FixedList<scalar, 5> flowLaw_;

        //- Rule 9 (decision 0024; decision 0032): materialProperties
        //  spreadLayers yes (freeSurface only); a partly filled cell
        //  (alpha >= 0.1) whose alpha gradient points more along gravity
        //  than along a horizontal axis is spread along that axis
        Switch spreadLayers_;

        //- Loose falling material (decision 0173): materialProperties
        //  looseFall (freeSurface only), default yes in a case with inlets.
        //  A partly filled cell that falls and whose fuller neighbour along
        //  gravity is not full is spread along gravity, so that a thin
        //  stream falls and thins out instead of gathering in clumps
        Switch looseFall_;

        //- Top-fill fix, step 2 (decision 0114): materialProperties
        //  restRelax { time T; speed v; K0 k; }. In full cells slower than
        //  v the horizontal stress block relaxes towards K0 times the
        //  vertical (gravity-direction) stress with time constant T, which
        //  undoes lateral stress locked in by impacts. Off when T <= 0.
        //  K0 defaults to 1 - sin(phi) (Jaky).
        scalar restTime_ = 0;
        scalar restSpeed_ = 0;
        scalar restK0_ = 0;

        //- Number of faces capped by rule 8 in the last Lagrange step
        //  (this processor, owner side of coupled faces)
        label nCapped_;

        //- Number of faces capped by rule 12 in the last Lagrange step
        label nNormalCapped_;

        //- Outlet patches (WP 3.3): opening time [s]; a closed outlet is
        //  in wallFriction_, an open one is not
        HashTable<scalar> outletOpenTime_;

        //- Mass that left through non-coupled boundary faces (this
        //  processor) [kg]
        scalar discharged_;

        //- Surface loads (WP F.3, decision 0128): traction patch name ->
        //  normal pressure [Pa] and the time it is applied from [s]
        HashTable<scalar> loadPressure_;
        HashTable<scalar> loadStart_;

        //- Pore gas pressure (gauge) acting on the material (WP F.3,
        //  decision 0128): null without gas (v1). sigma is then the
        //  effective stress; the momentum gets minus the pressure on the
        //  faces of each cell, so sigma - p I acts in total.
        const volScalarField* poreP_ = nullptr;

        //- Its face values (WP F.4): the void pressure on faces between
        //  material and void; null: linear interpolation of poreP_ (F.3)
        const surfaceScalarField* porePf_ = nullptr;

        //- Extra force of the pore gas on each cell's grains [N] (WP F.7:
        //  the reaction of the pore gas inertia); null: none
        const volVectorField* gasForce_ = nullptr;

        //- WP F.8g (decision 0133): pore pressure that only lowers the
        //  friction (Gueugneau 2017, Aravena 2021). sigma stays the total
        //  stress; each step the constitutive update and the wall friction
        //  see sigma + s I, s = min(p, P) (P the total mean pressure), and
        //  no gas force acts. Null: off
        const volScalarField* supportP_ = nullptr;

        //- s of each cell this step [Pa] and the wall friction factor
        //  1 - s/P
        scalarField supportShift_;
        scalarField frictionScale_;

        //- Mass carried across each face by the last remap [kg], out of
        //  the owner (internal and coupled faces; WP F.3, for the gas
        //  carried with the grains). Only kept with gas.
        autoPtr<surfaceScalarField> remapMass_;

        //- Change of each cell's material volume by its own strain in the
        //  last step [m^3], kept with remapMass_ on free-surface meshes
        //  (WP F.11)
        scalarField strainVolume_;

        //- Inlets (WP 3.7a, decision 0060): name, patch, speed into the
        //  domain over time [m/s], start and end time [s], closed-wall
        //  friction coefficient, inlet density [kg/m^3], inlet pressure [Pa]
        wordList inletName_;
        labelList inletPatch_;
        PtrList<Function1<scalar>> inletSpeed_;
        scalarList inletStart_;
        scalarList inletEnd_;
        scalarList inletFriction_;
        scalarList inletRho_;
        scalarList inletP_;

        //- Normal pressure at which an inlet stops pushing [Pa] (0172)
        scalarList inletPMax_;

        //- Largest pressure on each inlet without a limit since the last
        //  look at it (steps between the looks counted in inletLook_)
        scalarList inletPush_;
        label inletLook_;

        //- Share of the material that was fed in, mass-weighted in the
        //  remap; only with inlets (0172)
        autoPtr<volScalarField> fed_;

        //- Inlet index per patch (-1: not an inlet)
        labelList inletOfPatch_;

        //- The check that no inlet feeds on both sides of a wall was done
        bool inletsChecked_;

        //- Inlet open in the current step, and its speed then [m/s]
        boolList inletOpen_;
        scalarList inletNow_;

        //- Mass fed in through inlets (this processor) [kg]
        scalar charged_;

        //- Axisymmetric wedge mesh: has wedge patches (WP 3.8a)
        bool wedge_;

        //- Immersed wall stress extrapolated to the wall (wedge meshes,
        //  second order; decision 0142)
        bool wallExtrap_;

        //- One immersed wall face per surface direction in a cell that
        //  holds a corner of the body surface (decision 0143)
        bool wallCorners_;

        //- Face states reconstructed to where the face lies between the
        //  two cell centres, not half way (graded meshes; decision 0155;
        //  materialProperties faceStatePosition, default no)
        bool facePosition_;

        //- Strain and Lagrangian volume flux from node velocities (WP SC.2a,
        //  decision 0156; nodalStrain, default no): each mesh point takes
        //  the straight-line fit of the face solutions around it, each
        //  internal face moves with the mean of its points
        bool nodalStrain_;

        //- Velocity and stress on straight lines in the cells at walls
        //  (decision 0158; materialProperties linearWalls, default no)
        bool linearWalls_;

        //- Stress on straight lines in the cells at immersed walls and
        //  inside the mixing groups of small cut cells; velocities are not
        //  changed (decision 0167; materialProperties
        //  wallLines, default yes with the second-order step, decision
        //  0203; always on with linearWalls)
        bool wallLines_;

        //- Exchange of the stress along a face between its two cells, as a
        //  fraction of the wave speed (materialProperties stressExchange,
        //  default 0.05 with the second-order cell-centred step, else 0:
        //  none; decisions 0168, 0203). By default not with pore gas on
        //  plane and 3D meshes (decision 0203)
        scalar stressExchange_;

        //- stressExchange given in materialProperties: applies everywhere
        bool exchangeGiven_;

        //- Stress at the side walls of the mesh (wall patches across
        //  gravity) extrapolated from the cell to the wall (decision 0061;
        //  materialProperties wallPatchExtrapolation, default yes with the
        //  second-order step, decision 0203). By default not without
        //  gravity on plane and 3D meshes (decision 0203)
        bool patchExtrap_;

        //- wallPatchExtrapolation given in materialProperties: applies
        //  everywhere
        bool patchExtrapGiven_;

        //- Part of the acoustic velocity correction (stress jump over
        //  impedance) that enters the strain and the volume change of the
        //  cells, 0 to 1; the face force keeps all of it (decision 0158;
        //  materialProperties stressJumpVelocity)
        scalar jumpVelocity_;

        //- Memory of that correction, in the time a pressure wave needs to
        //  cross one cell (decision 0163; materialProperties
        //  stressJumpTime, default 0: none). Then only the lasting part of
        //  the correction along the face is cut to stressJumpVelocity, and
        //  a wave keeps its full damping
        scalar jumpTime_;

        //- With stressJumpTime: cut the lasting part across the face too
        //  (materialProperties stressJumpAcross). Default of the second-order
        //  cell-centred step: velocity 0, time 100, across yes, share 0.1
        //  (decision 0206)
        bool jumpAcross_;

        //- With stressJumpTime: a lasting part D stays by the share
        //  a^2/(a^2 + D^2), a this times the speed difference of the two
        //  cells (materialProperties stressJumpShare, decision 0206)
        scalar jumpShare_;

        //- The running mean D catches up with the correction d faster where D
        //  is larger than 0.3 times the slip v between two cells, the
        //  largest within three cells, by the factor
        //  1 + this*D^2/(D^2 + (0.3 v)^2) (materialProperties
        //  stressJumpCatchUp, decision 0228). A steady step is then known
        //  after a few wave crossings instead of stressJumpTime, and moves
        //  little stress meanwhile. In waves, bands and flow D is the smaller.
        //  At rest the memory is the long one (decision 0233)
        scalar jumpCatchUp_;

        //- Material rests where no cell within three cells moves faster than
        //  this times sqrt(g h), h the cell width (materialProperties
        //  quietSpeed, decision 0227). There the alternating part of the lasting
        //  correction leaves the strain, and the exchange of the stress along
        //  the faces takes away a zigzag, anything else a tenth as fast: what
        //  they cure comes from motion, and at rest they carry a steady
        //  stress away. Faces beside the axis of a wedge mesh keep both.
        //  Faster than 30 times this speed it flows, and there the running
        //  mean D keeps its long memory (decision 0228). 0: no difference
        scalar quietSpeed_;

        //- The largest speed squared within three cells of each cell, from
        //  the mean velocities of its faces. The velocities that the
        //  correction itself leaves in resting material alternate from cell
        //  to cell and cancel in that mean. slip: from the differences of the
        //  velocities of two cells instead (for stressJumpCatchUp)
        tmp<volScalarField> nearMotion(const bool slip) const;

        //- stressJumpTime: running mean of the correction along the faces
        //  and along the immersed walls (one or two per cell)
        autoPtr<surfaceVectorField> jumpMean_;
        autoPtr<volVectorField> wallJump_;
        autoPtr<volVectorField> wallJump2_;

        //- Volume of material that goes with the stress exchanged along the
        //  faces, out of the owner, per time [m3/s]; part of phiL (decision
        //  0210). Not set without the exchange
        autoPtr<surfaceScalarField> exchangeV_;

        //- Wedge mesh: each cell's radius at the middle of its width, V/|S1 +
        //  S2| over its two wedge sides. The side areas grow with the
        //  radius; taken at this radius they compare like those of a plane
        //  mesh, also next to the axis, where the outer one is twice the
        //  inner one (decision 0222)
        autoPtr<volScalarField> midRadius_;

        //- Wedge mesh: the faces between the cells at the axis and the next
        //  column. They keep the exchange of the stress at rest too (decision
        //  0227): a cell at the axis has a face on one side only, and what
        //  its velocity keeps there goes into its hoop strain in every step
        boolList axisFace_;

        //- Find midRadius_ and axisFace_
        void markAxis();

        //- The correction d without the lasting part, which is updated in
        //  mean over the step dt; tau is the memory [s]. The mean gets no
        //  larger than what the stresses at the face can make (most), and the
        //  material takes it along: crossed is the number of cells that it
        //  passes in the step (decision 0212). near: slip squared of the
        //  material near the face (decision 0228). settles: share of the faster
        //  memory, 0 at rest (decision 0233)
        vector fastPart
        (
            const vector& d,
            vector& mean,
            const scalar most,
            const scalar crossed,
            const scalar near,
            const scalar settles,
            const scalar dt,
            const scalar tau
        ) const;

        //- stressJumpTime: the part of the lasting correction that
        //  alternates from face to face on a line of cells, on every face
        //  of the mesh (decision 0207). A stress that goes up and down from
        //  cell to cell exerts no net force on a cell: only the correction
        //  damps it, so this part stays. Sfo: open part of the face areas
        tmp<vectorField> alternatingJump(const surfaceVectorField& Sfo);

        //- For it: the face opposite to each face in its owner and in its
        //  neighbour cell, -1 without one
        labelList oppositeOwn_;
        labelList oppositeNei_;

        //- Find oppositeOwn_ and oppositeNei_
        void markOpposite();

        //- quietSpeed: how far each face belongs to a zigzag along its row, 0
        //  to 1: L, the second difference of the stress along the row, turns
        //  its sign at this face and at the next ones on both sides. A dip
        //  beside a peak turns it once and counts nothing (decision 0227).
        //  -1 where nothing can be said. area: open face area across gravity
        tmp<scalarField> zigzagShare
        (
            const volSymmTensorField& L,
            const scalarField& area,
            const surfaceVectorField& Sfo
        );

        //- linearWalls: gradients of the velocity and of the stress (two
        //  rows of three components) in the open cells at immersed walls,
        //  and where they exist
        List<tensorField> lineG_;
        boolList lineOk_;

        //- Staggered Lagrange step (WP SC.3, decision 0156;
        //  materialProperties lagrangeScheme staggered, default
        //  cellCentred): velocities and lumped masses on the mesh points,
        //  one stress point per cell, as the elements of Abaqus/Explicit
        //  and LS-DYNA. eulerianSolidStaggered.C
        bool staggered_;

        //- Viscous hourglass coefficient (hourglass, default 0.1) and the
        //  linear and quadratic bulk viscosity coefficients
        //  (bulkViscosityLinear 0.06, bulkViscosityQuadratic 1.2, the
        //  defaults of Abaqus/Explicit)
        scalar hourglass_;
        scalar bulkVisc1_;
        scalar bulkVisc2_;

        //- Node velocities
        vectorField Up_;

        //- Per cell and cell point: integral of the shape function times
        //  the outward normal over the cell surface (V times the mean
        //  gradient operator B)
        List<List<vector>> stagB_;

        //- Per face and face point: the point's share of the face area
        List<scalarList> stagFaceW_;

        //- Per point: projection onto the velocities the wedge, empty and
        //  symmetry planes allow
        tensorField stagProj_;

        //- Per point: outward unit normals and friction coefficients of the
        //  walls at the point; number of wall patches they were built for
        List<List<vector>> stagWallN_;
        List<scalarList> stagWallMu_;
        label stagNWalls_;

        //- Volume strain rate of the last step (bulk viscosity)
        scalarField stagDiv_;

        //- Cell mass and momentum before the remap
        scalarField stagM0_;
        vectorField stagMom0_;

        //- Mesh has angled cells: a face (other than empty and wedge
        //  sides) whose normal is not along x, y or z (WP G.1, decision 0103)
        bool angled_;

        //- Wedge mesh: radial and hoop axes (-1 otherwise), and each
        //  cell's hoop volume rate sum(v.S) over its two wedge sides from
        //  the last Lagrange step [m^3/s] (WP 3.8b, decision 0061): the
        //  radial faces' flux holds it too, the per-axis void closure and
        //  slab lengths move it to the hoop axis
        label wedgeR_;
        label wedgeH_;
        scalarField hoopRate_;

        //- Cell lengths along x, y, z (Cartesian hex cells, freeSurface);
        //  on angled meshes along each cell's mesh lines (WP G.2)
        vectorField hCell_;

        //- Angled meshes (WP G.2, decision 0104): each cell's mesh-line
        //  directions as the rows of a tensor, row a the line closest to
        //  axis a (pointing along +a). Empty on axis-aligned meshes
        List<tensor> lineDirs_;

        //- Angled meshes (WP G.3, decision 0106): the line frame where its
        //  lines are square to each other (rows = turned x, y, z), else I:
        //  the axes of the void closure's normal stress and strain
        List<tensor> lineRot_;

        //- Passed from lagrangeStep to remap (freeSurface): slab side per
        //  axis (+1, -1 or 0 spread), material fraction of the Lagrangian
        //  cell, and 1 where the cell and all its neighbours are full
        //  (second order allowed)
        vectorField lean_;
        scalarField alphaL_;
        scalarField smooth_;

        // Immersed walls (WP 4.3a, decision 0047): rigid STL bodies cut
        // the mesh; set by setImmersedWalls()

        //- Bodies present
        bool immersed_;

        //- Open volume fraction per cell (0: covered, no material)
        scalarField cellOpen_;

        //- Open area fraction per face (0 where either side is covered)
        autoPtr<surfaceScalarField> faceOpen_;

        //- Wall face of a wall cell: area times unit normal into the body
        //  (minus the sum of open face areas times outward normals)
        vectorField wallA_;

        //- Cells where the body surface has a corner (decision 0143): the
        //  part of wallA_ on the second surface direction (zero elsewhere;
        //  the first part is wallA_ - wallA2_), and the flux through it
        vectorField wallA2_;
        scalarField wallPhi2_;

        //- Surface directions per cell from bodyCells (setWallDirections)
        vectorField wallDir1_;
        vectorField wallDir2_;
        vectorField wallSep_;

        //- Body velocity at the cell centre
        vectorField wallU_;

        //- Body of the wall face of each cell (-1: no wall face)
        labelList wallBody_;

        //- Body names and tan(friction) per body
        wordList bodyNames_;
        scalarList bodyMu_;

        //- Wall adhesion per body [Pa] (WP 4.3e, decision 0059); empty: 0
        scalarList bodyAdhesion_;

        //- Small cut cell -> the cell it is mixed with (-1: none)
        labelList mixTo_;

        //- Small cut cells left unmixed (no neighbour on this processor)
        label nUnmixed_;

        //- Force of each body on the material, last step (this processor)
        List<vector> bodyForce_;

        //- Force of the body on the material through each cell's wall
        //  face, last step (WP 4.3d: moments on free bodies)
        vectorField wallForce_;

        //- Mass that entered through each body's wall faces, summed over
        //  the run (this processor) [kg]
        scalarList bodyMassIn_;

        //- Free surface with immersed walls (WP 4.3c, decision 0051):
        //  volume flux of each cell's wall face in the last Lagrange step
        //  (v.A, out of the cell), for the remap's Lagrangian volume
        scalarField wallPhi_;

        //- Free surface with immersed walls: open length of each cell
        //  along each axis, open volume over the larger open face area
        //  across that axis (hCell_ for uncut cells)
        vectorField openLen_;

        //- Moving bodies (WP 4.3b, decision 0053): the remap maps onto the
        //  open volume the bodies leave (vTarget_: old open volume plus the
        //  wall's swept volume dt wallU.A), then moveImmersedWalls() carries
        //  the material onto the cut cells at the new pose
        bool movingWalls_;
        scalarField vTarget_;

        //- Wall friction angles [deg] per body, as given
        scalarList bodyFrictionDeg_;

        //- Mass a covered cell could not hand to an open neighbour, summed
        //  over the run (this processor) [kg]; and hand-overs done
        scalar lostMass_;
        label nHandOver_;

        //- Restart state read at the start time (WP 6.2, decision 0081);
        //  empty when the run starts fresh
        dictionary restartState_;


    // Private Member Functions

        //- Cell size for the stable time step: cbrt(V), or on a wedge
        //  mesh the smallest in-plane length (WP 3.8a)
        tmp<scalarField> cellSize() const;

        //- True if any face (empty and wedge sides excepted) has a normal
        //  off the x, y and z axes, on any processor (WP G.1)
        bool meshHasAngledFaces() const;

        //- Hydrostatic stress jump over d of material of density rho in
        //  gravity g (equilibriumJump), taken in the frame of the mesh
        //  lines of a turned cell (lineRot_), so a turned mesh gives what a
        //  Cartesian one gives (decision 0190)
        symmTensor hydrostaticJump
        (
            const scalar rho,
            const vector& d,
            const vector& g,
            const label celli
        ) const;

        //- Angled meshes: V over the cell's largest face area (WP G.1)
        tmp<scalarField> angledCellSize() const;

        //- Read materialProperties inlets (WP 3.7a)
        void readInlets();

        //- Warn if an inlet feeds on both sides of an immersed wall (0172)
        void checkInlets() const;

        //- Warn once if an inlet without maxPressure presses on a full silo
        void checkInletPressure(const scalar t0);

        //- Open or close each inlet for the step starting at t0
        void updateInlets(const scalar t0, const scalar dt);

        //- Cell lengths, checking that every face is normal to an axis
        //  (angled meshes: along the mesh lines)
        void setCartesianGeometry();

        //- Angled meshes: each cell's mesh-line directions (WP G.2)
        void setLineDirections();

        //- A vector in a cell's mesh-line frame: its components along the
        //  cell's three mesh lines (the vector itself on axis-aligned meshes)
        inline vector inLines(const label celli, const vector& S) const
        {
            return lineDirs_.empty() ? S : (lineDirs_[celli] & S);
        }

        //- Nonlocal fluidity: k g - div(a_f grad g) = k g_loc from the
        //  stress at the start of the step (WP N.1, eulerianSolidNonlocal.C)
        void solveFluidity();

        //- Set epsStrength_ from epsPEq at the start of the step
        void updateStrengthVariable();

        //- Remap with void (freeSurface): slab volume fluxes, decision 0031
        void remapFreeSurface(const scalar dt);

        //- Limiters from materialProperties, with the defaults
        static HashTable<word> readRemapLimiters(const dictionary& dict);

        //- Immersed walls: ghost values in covered cells (velocity of the
        //  body, density and stress of the open face neighbours, stress
        //  with the hydrostatic jump), so reconstructions and limiters
        //  next to a wall see a mirror-like state, as at a mesh wall
        void fillCovered();

        //- linearWalls (eulerianSolidWallLines.C): the open cells at
        //  immersed walls
        void wallLineCells(boolList& use) const;

        //- Least-squares gradients of the fields q in the marked rows. A row
        //  is one cell or a mixing group (group: the row of each cell) with
        //  values q0 at x0; its open neighbours, with values q at xq, give
        //  the slopes.
        void wallGradients
        (
            const boolList& use,
            const labelUList& group,
            const vectorField& x0,
            const vectorField& xq,
            const List<const vectorField*>& q,
            const List<const vectorField*>& q0,
            List<tensorField>& G,
            boolList& ok
        ) const;

        //- A stress field as two vector fields
        static void splitStress
        (
            const symmTensorField& s,
            vectorField& a,
            vectorField& b
        );

        //- Work out lineG_ and lineOk_ from the present velocity and stress
        void updateWallLines();

        //- Change of the stress of cell k over the offset d on its line
        symmTensor lineStress(const label k, const vector& d) const;

        //- The members of each mixing group on the group's line
        void lineGroups();

        //- Offset from the centre of cell k to that of its wall face
        vector wallOffset(const label k) const;

        //- Faces cut by an immersed wall: velocity vS and flux phiL_ at the
        //  centre of the open part
        void openFaceVelocities(surfaceVectorField& vS);

        //- Staggered step: weights and constraints of the fixed mesh
        void staggeredSetup();

        //- Staggered step: wall normals at the points (walls change when
        //  outlets open)
        void staggeredWalls();

        //- Staggered step: node forces from the stresses at the start of
        //  the step, node velocities, wall conditions; face velocities vS
        //  and volume fluxes phiL_ from the nodes; m the cell masses
        void staggeredNodes
        (
            const scalar dt,
            const vector& g,
            const scalarField& m,
            surfaceVectorField& vS
        );

        //- Staggered step: the momentum change of the remap, from the
        //  cells to the nodes
        void staggeredRemap();

        //- Immersed walls on a wedge mesh (decision 0142): linear stress
        //  model s(x) = sg + G (x - xg) of wall cell k and its mixing
        //  group (sg, xg: open-volume mean stress and centre) along the horizontal unit vector dHat that points to the
        //  wall, one-sided from the first open cell inward. False where
        //  there is none (the cell value is then used).
        bool wallSlope
        (
            const symmTensorField& s,
            const label k,
            const vector& dHat,
            symmTensor& G,
            scalar& xg,
            symmTensor& sg
        ) const;

        //- Stress of wall cell k extrapolated to its wall face along the
        //  horizontal part of the wall normal: the increment over s[k]
        symmTensor wallExtrapolation
        (
            const symmTensorField& s,
            const label k
        ) const;

        //- Moving bodies (decision 0188): material that would fill a times
        //  the volume a body leaves it is compressed to fit, and its stress
        //  s feels it
        void squeeze(const scalar a, symmTensor& s) const;

        //- Immersed walls: mix each small cut cell with its neighbour
        //  (decision 0042 item 2): mass, momentum, mass-weighted stress
        //  (less the hydrostatic part) and history kept
        void mixSmallCells();


public:

    //- Open fraction below which a cut cell is mixed with a neighbour
    static constexpr scalar smallOpen = 0.5;

    //- Open fraction below which a cell counts as covered
    static constexpr scalar coveredOpen = 1e-6;


    // Constructors

        //- Read materialProperties and the fields of the current time
        explicit eulerianSolid(const fvMesh& mesh);

        //- No copy construct
        eulerianSolid(const eulerianSolid&) = delete;

        //- No copy assignment
        void operator=(const eulerianSolid&) = delete;


    //- Destructor
    ~eulerianSolid() = default;


    // Access

        const fvMesh& mesh() const { return mesh_; }
        const constitutiveModel& material() const { return *material_; }

        //- Nonlocal fluidity field, or null without the nonlocal law
        const volScalarField* fluidity() const
        {
            return fluidity_.valid() ? &fluidity_() : nullptr;
        }
        scalar maxCo() const { return maxCo_; }
        bool solveMomentum() const { return solveMomentum_; }
        bool secondOrder() const { return secondOrder_; }

        const volScalarField& rho() const { return rho_; }
        const volVectorField& U() const { return U_; }
        const volSymmTensorField& sigma() const { return sigma_; }
        const volSymmTensorField& epsP() const { return epsP_; }
        const volScalarField& epsPEq() const { return epsPEq_; }

        //- Keep the plastic work of each step (plastic heating)
        void trackPlasticWork()
        {
            plasticWork_.setSize(epsPEq_.primitiveField().size(), scalar(0));
        }
        const scalarField& plasticWork() const { return plasticWork_; }
        const surfaceScalarField& phiL() const { return phiL_; }
        const surfaceVectorField& vStar() const { return vStar_; }
        const surfaceVectorField& Fstar() const { return Fstar_; }
        const vector& g() const { return g_; }
        scalar damping() const { return damping_; }
        const HashTable<scalar>& wallFriction() const { return wallFriction_; }
        bool freeSurface() const { return freeSurface_; }
        const volScalarField& alpha() const { return alpha_; }
        scalar rho0() const { return rho0_; }
        bool noTension() const { return noTension_; }
        bool shearCap() const { return shearCap_; }

        //- Flow impedance on (WP 3.6c)
        bool flowImpedance() const { return flowImpedance_; }
        bool spreadLayers() const { return spreadLayers_; }
        label nCapped() const { return nCapped_; }
        label nNormalCapped() const { return nNormalCapped_; }

        //- Is the patch an outlet, and is it open (WP 3.3)?
        bool isOutlet(const word& patch) const
        {
            return outletOpenTime_.found(patch);
        }
        bool outletOpen(const word& patch) const
        {
            return isOutlet(patch) && !wallFriction_.found(patch);
        }

        //- Open every outlet now (damping off)
        void openOutlets();

        //- Mass fed in through inlets, all processors [kg] (WP 3.7a)
        scalar charged() const;

        //- Is the patch an inlet, and is it open in the current step?
        bool isInlet(const word& patch) const
        {
            const label patchi = mesh_.boundaryMesh().findPatchID(patch);
            return patchi >= 0 && inletOfPatch_[patchi] >= 0;
        }
        bool inletOpen(const word& patch) const
        {
            return isInlet(patch)
             && inletOpen_[inletOfPatch_[mesh_.boundaryMesh().findPatchID(patch)]];
        }

        //- Mass that left through non-coupled boundaries, all processors
        //  [kg]
        scalar discharged() const;

        //- Gravity at time t, with the ramp
        vector gravityAt(const scalar t) const;

        //- Change the velocity damping (for example off once settled)
        void setDamping(const scalar alpha) { damping_ = alpha; }

        //- Pore gas pressure on the material (WP F.3, decision 0128):
        //  from now on sigma is the effective stress and each cell's
        //  momentum also gets -sum(p_f S_f); the remap keeps its face
        //  masses (remapMass)
        void setPorePressure(const volScalarField& p);

        //- ... with its face values set by the gas (WP F.4: the void
        //  pressure on the free surface faces), used instead of the
        //  linear interpolation of p
        void setPorePressure
        (
            const volScalarField& p,
            const surfaceScalarField& pf
        );

        //- An extra force of the gas on the grains of each cell [N],
        //  added with the pore pressure's (WP F.7)
        void setGasForce(const volVectorField& f) { gasForce_ = &f; }

        //- Pore pressure that only lowers the friction (WP F.8g): sigma
        //  stays total, no gas force; the remap keeps its face masses
        void setSupportPressure(const volScalarField& p);

        //- Surface load on a traction patch at time t [Pa] (0 if none)
        scalar loadPressure(const word& patch, const scalar t) const;

        //- Mass carried across each face by the last remap [kg], out of
        //  the owner; valid after setPorePressure() or storeRemapMass().
        //  On non-coupled patches: mass out through open outlets
        //  (positive) and in through open inlets (negative)
        const surfaceScalarField& remapMass() const { return *remapMass_; }

        //- Keep the face masses of every remap from now on (remapMass)
        void storeRemapMass();

        //- Change of each cell's material volume by its own strain in the
        //  last step [m^3]; what is left of a cell's volume change is void
        //  (WP F.11). Kept with remapMass; empty without a free surface
        const scalarField& strainVolume() const { return strainVolume_; }

        //- Carry a mass-weighted scalar per cell through every remap
        //  (WP T.2, decision 0136): m q is conserved, emptied cells get 0,
        //  open inlets bring the field's patch value; limiter as in
        //  remapLimiters (MC, superbee, ...)
        void addPassenger(volScalarField& f, const word& limiter);


    // Immersed walls (WP 4.3a, decision 0047)

        //- Rigid bodies cutting the mesh at their current pose: body
        //  fraction per cell, open fraction per face, body velocity per
        //  cell and body per cell (from bodyCells), names and wall
        //  friction angles [deg] per body. Moving bodies: see
        //  moveImmersedWalls().
        void setImmersedWalls
        (
            const volScalarField& alphaBody,
            const surfaceScalarField& faceOpen,
            const volVectorField& wallVelocity,
            const labelList& cellBody,
            const wordList& bodyNames,
            const scalarList& frictionDeg,
            const bool report = true
        );

        //- Unit directions of the body surface in each cell (bodyCells:
        //  wallDir1, wallDir2; zero where none) and the vector from the
        //  first part's centre to the second's, for the corner wall faces
        //  of decision 0143. Call before setImmersedWalls() and before
        //  each moveImmersedWalls().
        void setWallDirections
        (
            const vectorField& d1,
            const vectorField& d2,
            const vectorField& sep
        )
        {
            wallDir1_ = d1;
            wallDir2_ = d2;
            wallSep_ = sep;
        }

        //- Second wall face of corner cells (empty or zero where none)
        const vectorField& wallArea2() const noexcept { return wallA2_; }

        //- Moving bodies (WP 4.3b, decision 0053, freeSurface only): mark
        //  the walls as moving, so remap() maps onto the open volume the
        //  bodies leave and leaves mixing to moveImmersedWalls()
        void setMovingWalls(const bool moving);

        bool movingWalls() const noexcept { return movingWalls_; }

        //- Write what a restart needs besides the fields (WP 6.2, decision
        //  0081) to <time>/uniform/eulerianSolid (each processor): mass
        //  counters (discharged, fed, per-body mass in, hand-over loss) and
        //  the wall face velocities of the last step (flow impedance)
        void writeState() const;

        //- After remap(), with the bodies at their new pose (bodyCells
        //  updated): new cut cells; per cell mass, material volume and
        //  momentum kept, a newly covered cell hands its content to an open
        //  neighbour, a newly uncovered cell starts empty; then small cells
        //  are mixed
        void moveImmersedWalls
        (
            const volScalarField& alphaBody,
            const surfaceScalarField& faceOpen,
            const volVectorField& wallVelocity,
            const labelList& cellBody
        );

        //- Mass that covered cells could not hand over, all processors [kg]
        scalar lostMass() const;

        //- Hand-overs from newly covered cells so far, all processors
        label nHandOver() const;

        bool immersed() const noexcept { return immersed_; }

        //- Open volume fraction per cell (1 without bodies)
        tmp<scalarField> cellOpen() const;

        //- Material volume of each cell: V times the open fraction
        tmp<scalarField> openVolume() const;

        //- Open area fraction per face, or null without bodies (WP F.2:
        //  the pore gas scales its face fluxes by it)
        const surfaceScalarField* faceOpenPtr() const noexcept
        {
            return immersed_ ? faceOpen_.get() : nullptr;
        }

        //- Wall face area vectors (into the body), wall cells only
        const vectorField& wallArea() const noexcept { return wallA_; }

        //- Body of each wall cell's wall face (-1 none)
        const labelList& wallBody() const noexcept { return wallBody_; }

        const wordList& bodyNames() const noexcept { return bodyNames_; }

        //- Set the wall adhesion of each body [Pa] (WP 4.3e, decision
        //  0059): the wall shear limit is adhesion + friction x pressure;
        //  the material still separates at zero normal stress
        void setBodyAdhesion(const scalarList& adhesion)
        {
            bodyAdhesion_ = adhesion;
        }

        //- Wall adhesion of body b [Pa]
        scalar bodyAdhesion(const label b) const
        {
            return b < bodyAdhesion_.size() ? bodyAdhesion_[b] : 0;
        }

        //- Force of body b on the material in the last step, all
        //  processors [N]
        vector bodyForce(const label b) const;

        //- Force of the body on the material through each wall cell's
        //  wall face, last step (zero elsewhere; WP 5.3)
        const vectorField& wallForce() const noexcept { return wallForce_; }

        //- Moment of body b on the material about the point c in the last
        //  step, all processors [N m] (WP 4.3d; forces act at the cut
        //  cells' centres)
        vector bodyMoment(const label b, const point& c) const;

        //- Mass that entered the domain through body b's wall faces since
        //  the start, all processors [kg] (leak report)
        scalar bodyMassIn(const label b) const;

        //- Number of small cut cells, and of those left unmixed, all
        //  processors
        label nSmallCells() const;
        label nUnmixed() const;

    // Non-const access for test programs that set a state by hand
    // (for example a prescribed phiL to test remap() alone)

        volScalarField& rhoRef() { return rho_; }
        volVectorField& URef() { return U_; }
        volSymmTensorField& sigmaRef() { return sigma_; }
        volSymmTensorField& epsPRef() { return epsP_; }
        volScalarField& epsPEqRef() { return epsPEq_; }
        surfaceScalarField& phiLRef() { return phiL_; }
        volScalarField& alphaRef() { return alpha_; }


    // Explicit cycle

        //- Stable explicit time step [s]:
        //  maxCo * min over cells of cbrt(V)/c, with c = sqrt(M/rho) the
        //  elastic P-wave speed in the cell and M the model's wave modulus.
        //  On a uniform mesh this is maxCo * min(cbrt(V)) / max(c).
        //  Parallel-safe.
        scalar stableDeltaT() const;

        //- Lagrange step over dt (WP 2.3, decision 0013, boundary
        //  conditions decision 0018): MUSCL-Hancock face states, acoustic
        //  Riemann solver per face, momentum, Hughes-Winget rotation and one
        //  constitutive call per cell. Fills phiL and leaves the Lagrangian
        //  state (decision 0014). Parallel-safe; coupled faces are solved on
        //  the owner side only, so both sides hold identical face values.
        void lagrangeStep(const scalar dt);

        //- Remap the Lagrange-step state back onto the fixed mesh (WP 2.4,
        //  eulerianSolidRemap.C): moves the volume dt*phiL back across each
        //  face (internal and coupled; across other boundary faces material
        //  leaves or enters with the boundary cell's own values).
        //  Density by volume flux, U, sigma, epsP and epsPEq mass-weighted,
        //  limited linear reconstruction at the swept-region centroid.
        //  Conserves mass and sum(m q) for every field; a cell with no flux
        //  through any face is left bit-identical (decision 0017).
        void remap(const scalar dt);


    // Diagnostics (parallel-safe)

        //- Total mass sum(rho V) [kg]
        scalar totalMass() const;

        //- Total momentum sum(rho U V) [kg m/s]
        vector totalMomentum() const;
};


} // End namespace Foam

#endif

// ************************************************************************* //
