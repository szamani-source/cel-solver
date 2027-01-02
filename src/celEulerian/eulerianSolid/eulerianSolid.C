/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-14, celFoam 2.4.0 of 2026-12-31

    eulerianSolid: see eulerianSolid.H
\*---------------------------------------------------------------------------*/

#include "eulerianSolid.H"
#include "restartParts.H"
#include "equilibriumJump.H"
#include "celNonlocal.H"
#include "celCap.H"
#include "unitConversion.H"
#include "surfaceFields.H"
#include "zeroGradientFvPatchFields.H"
#include "uniformDimensionedFields.H"
#include "mathematicalConstants.H"
#include "emptyFvPatch.H"
#include "IFstream.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "wedgeFvPatch.H"
#include "wedgePolyPatch.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace Foam
{

//- Largest component of a vector (a face's main axis)
static inline direction mainAxis(const vector& S)
{
    const vector a(cmptMag(S));
    return a.x() >= a.y() && a.x() >= a.z() ? 0 : (a.y() >= a.z() ? 1 : 2);
}

//- IOobject for a field read if present and written at output times
static IOobject fieldIO(const word& name, const fvMesh& mesh)
{
    return IOobject
    (
        name,
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    );
}

//- Gravity from constant/g if present, else zero
static vector readGravity(const fvMesh& mesh)
{
    IOobject io
    (
        "g",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );
    if (!io.typeHeaderOk<uniformDimensionedVectorField>(true))
    {
        return Zero;
    }
    return uniformDimensionedVectorField(io).value();
}


//- Wall patches and tan(friction) from materialProperties walls
static HashTable<scalar> readWalls(const fvMesh& mesh, const dictionary& dict)
{
    HashTable<scalar> walls;
    const dictionary* wd = dict.findDict("walls");
    if (!wd)
    {
        return walls;
    }
    for (const entry& e : *wd)
    {
        if (mesh.boundaryMesh().findPatchID(e.keyword()) < 0)
        {
            FatalIOErrorInFunction(*wd)
                << "walls: no patch " << e.keyword() << exit(FatalIOError);
        }
        const scalar deg = e.dict().get<scalar>("friction");
        if (deg < 0 || deg >= 90)
        {
            FatalIOErrorInFunction(*wd)
                << "walls: friction of " << e.keyword()
                << " must be in [0, 90) degrees, got " << deg
                << exit(FatalIOError);
        }
        walls.set(e.keyword(), Foam::tan(deg*constant::mathematical::pi/180));
    }
    return walls;
}


//- Outlet patches from materialProperties outlets (WP 3.3): opening time,
//  and their closed-wall friction added to walls
static HashTable<scalar> readOutlets
(
    const fvMesh& mesh,
    const dictionary& dict,
    HashTable<scalar>& walls
)
{
    HashTable<scalar> outlets;
    const dictionary* od = dict.findDict("outlets");
    if (!od)
    {
        return outlets;
    }
    for (const entry& e : *od)
    {
        const label patchi = mesh.boundaryMesh().findPatchID(e.keyword());
        if (patchi < 0)
        {
            FatalIOErrorInFunction(*od)
                << "outlets: no patch " << e.keyword() << exit(FatalIOError);
        }
        if (walls.found(e.keyword()))
        {
            FatalIOErrorInFunction(*od)
                << "outlets: " << e.keyword() << " is also in walls"
                << exit(FatalIOError);
        }
        const scalar deg = e.dict().get<scalar>("friction");
        if (deg < 0 || deg >= 90)
        {
            FatalIOErrorInFunction(*od)
                << "outlets: friction of " << e.keyword()
                << " must be in [0, 90) degrees, got " << deg
                << exit(FatalIOError);
        }
        walls.set(e.keyword(), Foam::tan(deg*constant::mathematical::pi/180));
        outlets.set
        (
            e.keyword(),
            e.dict().getOrDefault<scalar>("openTime", VGREAT)
        );
    }
    return outlets;
}

} // End namespace Foam


Foam::eulerianSolid::eulerianSolid(const fvMesh& mesh)
:
    mesh_(mesh),
    materialProperties_
    (
        IOobject
        (
            "materialProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    material_(constitutiveModel::New(materialProperties_)),
    maxCo_(mesh.time().controlDict().getOrDefault<scalar>("maxCo", 0.4)),
    solveMomentum_
    (
        mesh.time().controlDict().getOrDefault<Switch>("solveMomentum", true)
    ),
    secondOrder_
    (
        mesh.time().controlDict().getOrDefault<Switch>("secondOrder", true)
    ),
    rho_
    (
        fieldIO("rho", mesh),
        mesh,
        dimensionedScalar("rho", dimDensity, materialProperties_),
        fvPatchFieldBase::zeroGradientType()
    ),
    U_
    (
        fieldIO("U", mesh),
        mesh,
        dimensionedVector(dimVelocity, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    sigma_
    (
        fieldIO("sigma", mesh),
        mesh,
        dimensionedSymmTensor(dimPressure, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    epsP_
    (
        fieldIO("epsP", mesh),
        mesh,
        dimensionedSymmTensor(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    epsPEq_
    (
        fieldIO("epsPEq", mesh),
        mesh,
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    phiL_
    (
        IOobject
        (
            "phiL",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimVolume/dimTime, Zero)
    ),
    remapLimiter_(readRemapLimiters(materialProperties_)),
    g_(readGravity(mesh)),
    gravityRamp_
    (
        mesh.time().controlDict().getOrDefault<scalar>("gravityRamp", 0)
    ),
    damping_(mesh.time().controlDict().getOrDefault<scalar>("damping", 0)),
    dampingStart_
    (
        mesh.time().controlDict().getOrDefault<scalar>("dampingStart", 0)
    ),
    dampingEnd_
    (
        mesh.time().controlDict().getOrDefault<scalar>("dampingEnd", VGREAT)
    ),
    wallFriction_(readWalls(mesh, materialProperties_)),
    vStar_
    (
        IOobject
        (
            "vStar",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimVelocity, Zero)
    ),
    Fstar_
    (
        IOobject
        (
            "Fstar",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimForce, Zero)
    ),
    freeSurface_(materialProperties_.getOrDefault<Switch>("freeSurface", false)),
    alpha_
    (
        fieldIO("alpha", mesh),
        mesh,
        dimensionedScalar(dimless, 1),
        fvPatchFieldBase::zeroGradientType()
    ),
    rho0_(materialProperties_.get<scalar>("rho")),
    noTension_
    (
        (materialProperties_.found("c") && materialProperties_.get<scalar>("c") == 0)
     || (
            materialProperties_.found("sigmaT")
         && materialProperties_.get<scalar>("sigmaT") == 0
        )
    ),
    tensileStrength_(GREAT),
    shearCap_(materialProperties_.getOrDefault<Switch>("shearCap", false)),
    normalCap_(materialProperties_.getOrDefault<Switch>("normalCap", false)),
    capSinPhi_
    (
        (shearCap_ || normalCap_)
      ? Foam::sin(degToRad(materialProperties_.get<scalar>("phi")))
      : 0
    ),
    capCCos_
    (
        (shearCap_ || normalCap_)
      ? materialProperties_.getOrDefault<scalar>("c", 0)
       *Foam::cos(degToRad(materialProperties_.get<scalar>("phi")))
      : 0
    ),
    flowImpedance_
    (
        materialProperties_.getOrDefault<Switch>("flowImpedance", false)
    ),
    yieldShearJump_
    (
        materialProperties_.getOrDefault<Switch>("yieldShearJump", true)
    ),
    slowFlowJump_
    (
        materialProperties_.getOrDefault<Switch>("slowFlowJump", false)
    ),
    slowFlowMin_
    (
        materialProperties_.getOrDefault<scalar>("slowFlowMin", 0.01)
    ),
    loosening_
    (
        materialProperties_.getOrDefault<scalar>("loosening", 0)
    ),
    fullBlend_
    (
        materialProperties_.getOrDefault<Switch>("fullBlend", false)
    ),
    overfillStress_
    (
        materialProperties_.getOrDefault<Switch>("overfillStress", false)
    ),
    voidPlasticFlow_
    (
        materialProperties_.getOrDefault<Switch>("voidPlasticFlow", false)
    ),
    blendVoid_
    (
        materialProperties_.getOrDefault<FixedList<scalar, 2>>
        (
            "fullBlendVoid", FixedList<scalar, 2>({1e-4, 1e-2})
        )
    ),
    flowLaw_(Zero),
    spreadLayers_
    (
        materialProperties_.getOrDefault<Switch>("spreadLayers", false)
    ),
    looseFall_
    (
        materialProperties_.getOrDefault<Switch>
        (
            "looseFall", materialProperties_.found("inlets")
        )
    ),
    nCapped_(0),
    nNormalCapped_(0),
    outletOpenTime_(readOutlets(mesh, materialProperties_, wallFriction_)),
    discharged_(0),
    inletLook_(0),
    inletOfPatch_(mesh.boundary().size(), -1),
    inletsChecked_(false),
    charged_(0),
    wedge_(false),
    wallExtrap_(false),
    wallCorners_
    (
        materialProperties_.getOrDefault<Switch>("wallCornerFaces", true)
    ),
    facePosition_
    (
        materialProperties_.getOrDefault<Switch>("faceStatePosition", false)
    ),
    nodalStrain_
    (
        materialProperties_.getOrDefault<Switch>("nodalStrain", false)
    ),
    linearWalls_
    (
        secondOrder_
     && materialProperties_.getOrDefault<Switch>("linearWalls", false)
     && materialProperties_.getOrDefault<Switch>
        (
            "wallStressExtrapolation", true
        )
    ),
    wallLines_(linearWalls_),
    stressExchange_(0),
    exchangeGiven_(false),
    patchExtrap_(false),
    patchExtrapGiven_(false),
    jumpVelocity_
    (
        materialProperties_.getCheckOrDefault<scalar>
        (
            "stressJumpVelocity", 1, scalarMinMax::zero_one()
        )
    ),
    jumpTime_
    (
        materialProperties_.getCheckOrDefault<scalar>
        (
            "stressJumpTime", 0, scalarMinMax::ge(0)
        )
    ),
    jumpAcross_
    (
        materialProperties_.getOrDefault<Switch>("stressJumpAcross", false)
    ),
    jumpShare_
    (
        materialProperties_.getCheckOrDefault<scalar>
        (
            "stressJumpShare", 0, scalarMinMax::ge(0)
        )
    ),
    jumpCatchUp_
    (
        materialProperties_.getCheckOrDefault<scalar>
        (
            "stressJumpCatchUp", 0, scalarMinMax::ge(0)
        )
    ),
    quietSpeed_(0),
    staggered_
    (
        materialProperties_.getOrDefault<word>("lagrangeScheme", "cellCentred")
     == "staggered"
    ),
    hourglass_(materialProperties_.getOrDefault<scalar>("hourglass", 0.1)),
    bulkVisc1_
    (
        materialProperties_.getOrDefault<scalar>("bulkViscosityLinear", 0.06)
    ),
    bulkVisc2_
    (
        materialProperties_.getOrDefault<scalar>("bulkViscosityQuadratic", 1.2)
    ),
    stagNWalls_(-1),
    angled_(false),
    wedgeR_(-1),
    wedgeH_(-1),
    immersed_(false),
    nUnmixed_(0),
    movingWalls_(false),
    lostMass_(0),
    nHandOver_(0),
    restartState_()
{
    if (outletOpenTime_.size() && !freeSurface_)
    {
        FatalIOErrorInFunction(materialProperties_)
            << "outlets need freeSurface yes" << exit(FatalIOError);
    }
    forAllConstIters(outletOpenTime_, iter)
    {
        const label patchi = mesh.boundaryMesh().findPatchID(iter.key());
        const fvPatch& p = mesh.boundary()[patchi];
        if
        (
            p.coupled() || isA<emptyFvPatch>(p)
         || U_.boundaryField()[patchi].fixesValue()
        )
        {
            FatalErrorInFunction
                << "Outlet " << iter.key() << " must be a plain patch "
                << "without a fixed velocity" << exit(FatalError);
        }
        Info<< "Outlet " << iter.key() << ": closed (friction coefficient "
            << wallFriction_[iter.key()] << "), opens at t = "
            << iter.val() << " s" << nl;
    }
    readInlets();

    // Surface loads (WP F.3, decision 0128)
    if (const dictionary* ld = materialProperties_.findDict("loads"))
    {
        for (const entry& e : *ld)
        {
            const label patchi = mesh.boundaryMesh().findPatchID(e.keyword());
            if
            (
                patchi < 0
             || mesh.boundary()[patchi].coupled()
             || isA<emptyFvPatch>(mesh.boundary()[patchi])
             || wallFriction_.found(e.keyword())
             || outletOpenTime_.found(e.keyword())
             || inletOfPatch_[patchi] >= 0
             || U_.boundaryField()[patchi].fixesValue()
            )
            {
                FatalIOErrorInFunction(*ld)
                    << "loads: " << e.keyword() << " must be a plain patch "
                    << "(not a wall, outlet, inlet or fixed velocity)"
                    << exit(FatalIOError);
            }
            loadPressure_.set(e.keyword(), e.dict().get<scalar>("pressure"));
            loadStart_.set
            (
                e.keyword(), e.dict().getOrDefault<scalar>("startTime", 0)
            );
            Info<< "Load on " << e.keyword() << ": pressure "
                << loadPressure_[e.keyword()] << " Pa from t = "
                << loadStart_[e.keyword()] << " s" << nl;
        }
    }

    // Restart (WP 6.2, decision 0081): counters and wall face velocities
    // written with the fields of the start time
    {
        const fileName f(mesh.time().timePath()/"uniform"/"eulerianSolid");
        if (isFile(f))
        {
            IFstream is(f);
            restartState_ = dictionary(is);
            using restartParts::getShare;
            const bool same = restartParts::sameParts(restartState_);
            discharged_ = getShare<scalar>(restartState_, "discharged", same);
            charged_ = getShare<scalar>(restartState_, "charged", same);
            lostMass_ = getShare<scalar>(restartState_, "lostMass", same);
            nHandOver_ = getShare<label>(restartState_, "nHandOver", same);
            const dictionary& vd = restartState_.subDict("vStar");
            forAll(mesh.boundary(), patchi)
            {
                const word& pn = mesh.boundary()[patchi].name();
                if (same && vd.found(pn))
                {
                    vStar_.boundaryFieldRef()[patchi] ==
                        vd.get<vectorField>(pn);
                }
            }
            // Other parts of the mesh (decision 0216): the wall velocities
            // from the field, which reconstructPar and decomposePar cut
            // like every other
            IOobject io
            (
                "wallVelocity",
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            );
            if (!same && io.typeHeaderOk<surfaceVectorField>(true))
            {
                const surfaceVectorField w(io, mesh);
                forAll(mesh.boundary(), patchi)
                {
                    if (!mesh.boundary()[patchi].coupled())
                    {
                        vStar_.boundaryFieldRef()[patchi] ==
                            w.boundaryField()[patchi];
                    }
                }
            }
            Info<< "Eulerian solid: restart state read from "
                << mesh.time().timeName() << "/uniform/eulerianSolid"
                << (same ? "" : " (written by another number of processors)")
                << nl;
        }
    }
    forAll(mesh.boundary(), patchi)
    {
        if (isA<wedgeFvPatch>(mesh.boundary()[patchi]))
        {
            wedge_ = true;
            wallExtrap_ =
                secondOrder_
             && materialProperties_.getOrDefault<Switch>
                (
                    "wallStressExtrapolation", true
                );
            const wedgePolyPatch& wp =
                refCast<const wedgePolyPatch>(mesh.boundaryMesh()[patchi]);
            auto axisOf = [](const vector& v) -> label
            {
                const vector a(cmptMag(v));
                return a.x() >= a.y() && a.x() >= a.z()
                    ? 0 : (a.y() >= a.z() ? 1 : 2);
            };
            wedgeH_ = axisOf(wp.n());
            wedgeR_ = 3 - wedgeH_ - axisOf(wp.axis());
        }
    }
    if (wedge_)
    {
        hoopRate_.setSize(mesh.nCells(), Zero);
    }
    // Stress lines at immersed walls and in mixing groups (decision 0167),
    // on every mesh with the second-order step (decision 0203; until 2.3.0
    // on axisymmetric wedge meshes only)
    wallLines_ =
        linearWalls_
     || (
            secondOrder_
         && materialProperties_.getOrDefault<Switch>
            (
                "wallStressExtrapolation", true
            )
         && materialProperties_.getOrDefault<Switch>("wallLines", true)
        );
    // Without stressJumpVelocity, the lasting part of the stress-jump velocity
    // stays out of the strain, along and across the face, but for a tenth of
    // the speed difference of the two cells: it smears a steady stress peak,
    // as at a hopper corner, a little further in every step (decision 0206)
    if
    (
        secondOrder_ && !staggered_
     && !materialProperties_.found("stressJumpVelocity")
    )
    {
        jumpVelocity_ = 0;
        jumpTime_ =
            materialProperties_.getOrDefault<scalar>("stressJumpTime", 100);
        jumpAcross_ =
            materialProperties_.getOrDefault<Switch>("stressJumpAcross", true);
        jumpShare_ =
            materialProperties_.getOrDefault<scalar>("stressJumpShare", 0.1);
        // The faster memory leaves the error of the waves in the stress along
        // the faces to the exchange: without it the memory stays as it was
        // in version 2.4.0 (decision 0228)
        jumpCatchUp_ = materialProperties_.getOrDefault<scalar>
        (
            "stressJumpCatchUp",
            materialProperties_.getOrDefault<scalar>("stressExchange", 0.05) > 0
          ? 30 : 0
        );
    }
    // Material at rest keeps its stress (decision 0227)
    quietSpeed_ = materialProperties_.getCheckOrDefault<scalar>
    (
        "quietSpeed",
        secondOrder_ && !staggered_ ? 0.01 : 0,
        scalarMinMax::ge(0)
    );
    // Exchange of the stress along the faces (decision 0168), on every mesh
    // (decision 0203). Off by default in the staggered step, where it makes
    // a silo at rest creep, and with pore gas on plane and 3D meshes, where
    // it was not tested and tips the top of a bed at the onset of
    // fluidisation (decision 0203)
    exchangeGiven_ = materialProperties_.found("stressExchange");
    stressExchange_ = materialProperties_.getCheckOrDefault<scalar>
    (
        "stressExchange",
        secondOrder_ && !staggered_ ? 0.05 : 0,
        scalarMinMax::zero_one()
    );
    // Stress at the side walls of the mesh extrapolated to the wall
    // (decision 0061), on every mesh (decision 0203). Without gravity no
    // face is a side wall: on plane and 3D meshes then off by default
    patchExtrapGiven_ = materialProperties_.found("wallPatchExtrapolation");
    patchExtrap_ =
        secondOrder_
     && materialProperties_.getOrDefault<Switch>
        (
            "wallPatchExtrapolation", true
        );
    if (patchExtrap_ && !wedge_)
    {
        Info<< "Stress at the side walls of the mesh extrapolated to the "
            << "wall (wallPatchExtrapolation)" << nl;
    }
    if (stressExchange_ > 0)
    {
        Info<< "Stress along the faces exchanged between cells at "
            << stressExchange_ << " of the wave speed" << nl;
    }
    angled_ = meshHasAngledFaces();
    if (angled_)
    {
        Info<< "Angled cells (WP G.1): stable step from the height between "
            << "opposite faces, V over the largest face area" << nl;
    }
    if (wedge_)
    {
        Info<< "Axisymmetric wedge mesh (WP 3.8a): wedge sides carry the "
            << "rotated cell state; wall stresses extrapolated" << nl;
    }
    if (materialProperties_.found("restRelax"))
    {
        const dictionary& d = materialProperties_.subDict("restRelax");
        restTime_ = d.get<scalar>("time");
        restSpeed_ = d.get<scalar>("speed");
        restK0_ = d.getOrDefault<scalar>
        (
            "K0",
            1 - Foam::sin(degToRad(materialProperties_.get<scalar>("phi")))
        );
        if (restTime_ > 0)
        {
            if (mag(g_) <= 0)
            {
                FatalIOErrorInFunction(materialProperties_)
                    << "restRelax needs gravity" << exit(FatalIOError);
            }
            Info<< "Rest relaxation (decision 0114): time " << restTime_
                << " s below " << restSpeed_ << " m/s towards K0 "
                << restK0_ << nl;
        }
    }
    if (spreadLayers_ && !freeSurface_)
    {
        FatalIOErrorInFunction(materialProperties_)
            << "spreadLayers needs freeSurface yes" << exit(FatalIOError);
    }
    if (shearCap_)
    {
        Info<< "Shear cap at Mohr-Coulomb yield (rule 8): sin(phi) "
            << capSinPhi_ << ", c cos(phi) " << capCCos_ << " Pa" << nl;
    }
    if (normalCap_)
    {
        Info<< "Normal jump cap at Mohr-Coulomb yield (rule 12)" << nl;
    }
    princetonFr_ = materialProperties_.getOrDefault<scalar>("princetonFr", 0);
    princetonR_ = materialProperties_.getOrDefault<scalar>("princetonR", 2);
    princetonS_ = materialProperties_.getOrDefault<scalar>("princetonS", 5);
    princetonMin_ = materialProperties_.getOrDefault<scalar>("princetonMin", 0.49);
    princetonMax_ = materialProperties_.getOrDefault<scalar>("princetonMax", 0.64);
    princetonRhoS_ = 0;
    if (princetonFr_ < 0)
    {
        FatalIOErrorInFunction(materialProperties_)
            << "princetonFr must be positive (0 = off)" << exit(FatalIOError);
    }
    if (princetonFr_ > 0)
    {
        princetonRhoS_ = materialProperties_.get<scalar>("rhoS");
        if
        (
            !(princetonMin_ >= 0 && princetonMax_ > princetonMin_
           && princetonMax_ < 1 && princetonRhoS_ > 0 && princetonS_ >= 0
           && princetonR_ >= 0)
        )
        {
            FatalIOErrorInFunction(materialProperties_)
                << "princeton: needs 0 <= princetonMin < princetonMax < 1, "
                << "rhoS > 0, princetonR and princetonS >= 0"
                << exit(FatalIOError);
        }
        Info<< "Packing-dependent pressure (Princeton): Fr " << princetonFr_
            << " Pa, r " << princetonR_ << ", s " << princetonS_
            << ", solid fraction " << princetonMin_ << " to "
            << princetonMax_ << ", rhoS " << princetonRhoS_ << nl;
    }
    if (overfillStress_)
    {
        Info<< "Overfilled cells take the excess as elastic volume strain "
            << "(overfillStress)" << nl;
    }
    if (fullBlend_)
    {
        if (!(blendVoid_[0] > 0 && blendVoid_[1] > blendVoid_[0]))
        {
            FatalIOErrorInFunction(materialProperties_)
                << "fullBlendVoid needs 0 < v1 < v2" << exit(FatalIOError);
        }
        Info<< "Full / partly filled rules blended over void "
            << blendVoid_[0] << " to " << blendVoid_[1]
            << " (no nearly-full snap)" << nl;
    }
    if (flowImpedance_)
    {
        const dictionary& d = materialProperties_;
        // Mohr-Coulomb or Drucker-Prager (WP H.3, decision 0102): the face
        // rules cap jumps at the Mohr-Coulomb yield of phi for both
        const word type(d.get<word>("type"));
        if
        (
            (type != "mohrCoulomb" && type != "druckerPrager")
         || !d.found("mu2")
        )
        {
            FatalIOErrorInFunction(d)
                << "flowImpedance needs type mohrCoulomb or druckerPrager "
                << "with mu(I) (mu2)" << exit(FatalIOError);
        }
        flowLaw_[0] = Foam::tan(degToRad(d.get<scalar>("phi")));
        flowLaw_[1] = d.get<scalar>("mu2");
        flowLaw_[2] = d.get<scalar>("I0");
        flowLaw_[3] = d.get<scalar>("d");
        flowLaw_[4] = d.get<scalar>("rhoS");
        if (flowLaw_[1] <= flowLaw_[0])
        {
            FatalIOErrorInFunction(d)
                << "flowImpedance needs mu2 > tan(phi)" << exit(FatalIOError);
        }
        if (capSinPhi_ == 0)
        {
            capSinPhi_ = Foam::sin(degToRad(d.get<scalar>("phi")));
            capCCos_ =
                d.getOrDefault<scalar>("c", 0)
               *Foam::cos(degToRad(d.get<scalar>("phi")));
        }
        Info<< "Flow impedance (WP 3.6c): mu(I) tangent viscosity at faces "
            << "between flowing cells, plastic Hancock predictor" << nl;
    }
    if (!yieldShearJump_)
    {
        const dictionary& d = materialProperties_;
        const word type(d.get<word>("type"));
        if (type != "mohrCoulomb" && type != "druckerPrager")
        {
            FatalIOErrorInFunction(d)
                << "yieldShearJump no needs type mohrCoulomb or druckerPrager"
                << exit(FatalIOError);
        }
        if (capSinPhi_ == 0)
        {
            capSinPhi_ = Foam::sin(degToRad(d.get<scalar>("phi")));
            capCCos_ =
                d.getOrDefault<scalar>("c", 0)
               *Foam::cos(degToRad(d.get<scalar>("phi")));
        }
        Info<< "No elastic shear jump beside yielding cells "
            << "(yieldShearJump no, WP F.8j)" << nl;
    }
    if (loosening_ != 0)
    {
        if (loosening_ < 0 || loosening_ > 0.05)
        {
            FatalIOErrorInFunction(materialProperties_)
                << "loosening must lie between 0 and 0.05, not " << loosening_
                << exit(FatalIOError);
        }
        Info<< "Material gets looser by up to " << 100*loosening_
            << " % before it separates (loosening, decision 0236)" << nl;
    }
    if (slowFlowJump_)
    {
        if (yieldShearJump_)
        {
            FatalIOErrorInFunction(materialProperties_)
                << "slowFlowJump yes needs yieldShearJump no"
                << exit(FatalIOError);
        }
        if (slowFlowMin_ <= 0 || slowFlowMin_ > 1)
        {
            FatalIOErrorInFunction(materialProperties_)
                << "slowFlowMin must lie in (0, 1], not " << slowFlowMin_
                << exit(FatalIOError);
        }
        Info<< "Normal jump between yielding cells scaled by the Mach number, "
            << "at least " << slowFlowMin_ << " (slowFlowJump, WP F.8k)" << nl;
        if (!fullBlend_)
        {
            IOWarningInFunction(materialProperties_)
                << "slowFlowJump yes without fullBlend yes can become unstable "
                << "where cells are nearly full or cut by a wall "
                << "(decision 0160)" << endl;
        }
    }
    if (spreadLayers_)
    {
        Info<< "Top layers spread sideways (rule 9)" << nl;
    }
    if (looseFall_ && freeSurface_)
    {
        Info<< "Loose falling material spread along gravity (decision 0173)"
            << nl;
    }
    if (materialProperties_.found("strengthVariable"))
    {
        if (!materialProperties_.found("cohesionCurve"))
        {
            FatalIOErrorInFunction(materialProperties_)
                << "strengthVariable needs a cohesionCurve: it supplies the "
                << "plastic strain that sets the strength"
                << exit(FatalIOError);
        }
        strengthVar_ = strengthVariable::New
        (
            mesh,
            materialProperties_.subDict("strengthVariable")
        );
    }
    if (material_->nonlocal())
    {
        // Constraint patches (empty, wedge, cyclic, processor) keep their
        // type, the rest zero gradient
        wordList types(mesh.boundary().size(), "zeroGradient");
        forAll(mesh.boundary(), patchi)
        {
            if (polyPatch::constraintType(mesh.boundary()[patchi].type()))
            {
                types[patchi] = mesh.boundary()[patchi].type();
            }
        }
        fluidity_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "g",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,      // restart (0117)
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimless/dimTime, Zero),
                types
            )
        );
        const auto& law = *material_->nonlocal();
        Info<< "Nonlocal fluidity (WP N.1): A " << law.A() << ", d "
            << law.d() << " m, b " << law.b() << ", mu_s " << law.muS() << nl;
    }
    if (material_->cap())
    {
        wordList types(mesh.boundary().size(), "zeroGradient");
        forAll(mesh.boundary(), patchi)
        {
            if (polyPatch::constraintType(mesh.boundary()[patchi].type()))
            {
                types[patchi] = mesh.boundary()[patchi].type();
            }
        }
        pc_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "pc",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimPressure, Zero),
                types
            )
        );
        Info<< "Compaction cap (WP K.2): lambda* "
            << material_->cap()->lambda() << ", p0 "
            << material_->cap()->p0() << " Pa" << nl;
    }

    if (inletName_.size())
    {
        wordList types(mesh.boundary().size(), "zeroGradient");
        forAll(mesh.boundary(), patchi)
        {
            if (polyPatch::constraintType(mesh.boundary()[patchi].type()))
            {
                types[patchi] = mesh.boundary()[patchi].type();
            }
        }
        fed_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "fed",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimless, Zero),
                types
            )
        );
    }

    if (jumpVelocity_ < 1 && jumpTime_ > 0)
    {
        auto io = [&](const word& name)
        {
            return IOobject
            (
                name,
                mesh.time().timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,      // restart (0117)
                IOobject::AUTO_WRITE
            );
        };
        const dimensionedVector zero(dimVelocity, Zero);
        jumpMean_.reset(new surfaceVectorField(io("jumpMean"), mesh, zero));
        wallJump_.reset(new volVectorField(io("wallJump"), mesh, zero));
        wallJump2_.reset(new volVectorField(io("wallJump2"), mesh, zero));
        Info<< "Lasting stress-jump velocity cut to " << jumpVelocity_
            << " in the strain, memory " << jumpTime_
            << " wave crossings of a cell, "
            << (jumpAcross_ ? "along and across" : "along")
            << " the faces, " << jumpShare_
            << " of the speed difference of the cells stays"
            << " (decisions 0163, 0206)" << nl;
        if (jumpCatchUp_ > 0)
        {
            Info<< "    its mean catches up by a factor of up to "
                << 1 + jumpCatchUp_ << " (decision 0228)" << nl;
        }
    }

    if (maxCo_ <= 0)
    {
        FatalIOErrorInFunction(mesh.time().controlDict())
            << "maxCo must be positive, got " << maxCo_
            << exit(FatalIOError);
    }

    // Tensile strength (WP 3.5, decision 0054)
    if (noTension_)
    {
        tensileStrength_ = 0;
    }
    else if (materialProperties_.found("sigmaT"))
    {
        tensileStrength_ = materialProperties_.get<scalar>("sigmaT");
    }
    else if
    (
        materialProperties_.found("c") && materialProperties_.found("phi")
     && materialProperties_.get<scalar>("phi") > 0
    )
    {
        tensileStrength_ =
            materialProperties_.get<scalar>("c")
           /Foam::tan(degToRad(materialProperties_.get<scalar>("phi")));
    }

    if (freeSurface_)
    {
        setCartesianGeometry();
        lean_.setSize(mesh.nCells(), Zero);
        alphaL_ = alpha_.primitiveField();
        smooth_.setSize(mesh.nCells(), Zero);
        Info<< "Free surface: material plus void, alpha in ["
            << gMin(alpha_.primitiveField()) << ", "
            << gMax(alpha_.primitiveField()) << "], "
            << (
                   noTension_ ? "no tensile strength"
                 : tensileStrength_ < GREAT ? "tensile strength "
                 : "no tensile limit"
               );
        if (!noTension_ && tensileStrength_ < GREAT)
        {
            Info<< tensileStrength_ << " Pa";
        }
        Info<< nl;
    }
    else
    {
        alpha_.writeOpt(IOobject::NO_WRITE);
    }

    const scalar minRho = gMin(rho_.primitiveField());
    if (minRho < 0 || (minRho == 0 && !freeSurface_))
    {
        FatalErrorInFunction
            << "rho must be positive in every cell, smallest is " << minRho
            << exit(FatalError);
    }

    Info<< "Eulerian solid: rho in [" << minRho << ", "
        << gMax(rho_.primitiveField()) << "] kg/m^3, maxCo = " << maxCo_
        << ", solveMomentum " << solveMomentum_
        << ", secondOrder " << secondOrder_ << nl;
    if (mag(g_) > 0)
    {
        Info<< "Gravity " << g_ << " m/s^2, ramp " << gravityRamp_ << " s"
            << nl;
    }
    if (damping_ > 0)
    {
        Info<< "Velocity damping " << damping_ << " 1/s from t = "
            << dampingStart_ << " s";
        if (dampingEnd_ < VGREAT)
        {
            Info<< " to t = " << dampingEnd_ << " s";
        }
        Info<< nl;
    }
    forAllConstIters(wallFriction_, iter)
    {
        Info<< "Wall " << iter.key() << ": friction coefficient "
            << iter.val() << nl;
    }
    Info<< endl;
}


void Foam::eulerianSolid::openOutlets()
{
    forAllConstIters(outletOpenTime_, iter)
    {
        if (wallFriction_.erase(iter.key()))
        {
            Info<< "Outlet " << iter.key() << " opened at t = "
                << mesh_.time().value() << " s; damping off" << endl;
            damping_ = 0;
        }
    }
}


void Foam::eulerianSolid::writeState() const
{
    dictionary state;
    restartParts::setParts(state);
    restartParts::setShare(state, "discharged", discharged_);
    restartParts::setShare(state, "charged", charged_);
    restartParts::setShare(state, "lostMass", lostMass_);
    restartParts::setShare(state, "nHandOver", nHandOver_);
    scalarList bodySum(bodyMassIn_);
    for (scalar& m : bodySum)
    {
        reduce(m, sumOp<scalar>());
    }
    state.set("bodyMassIn", bodyMassIn_);
    state.set("bodyMassInSum", bodySum);
    dictionary vd;
    forAll(mesh_.boundary(), patchi)
    {
        const fvsPatchVectorField& pv = vStar_.boundaryField()[patchi];
        if (pv.size() && !isA<emptyFvPatch>(mesh_.boundary()[patchi]))
        {
            vd.set(mesh_.boundary()[patchi].name(), vectorField(pv));
        }
    }
    state.set("vStar", vd);

    const fileName dir(mesh_.time().timePath()/"uniform");
    mkDir(dir);
    OFstream os(dir/"eulerianSolid");
    os.precision(17);
    state.write(os, false);

    if (flowImpedance_)
    {
        // The wall velocities once more as a field, for a restart on
        // another number of processors (decision 0216)
        surfaceVectorField w
        (
            IOobject
            (
                "wallVelocity",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh_,
            dimensionedVector(dimVelocity, Zero)
        );
        forAll(mesh_.boundary(), patchi)
        {
            if (!mesh_.boundary()[patchi].coupled())
            {
                w.boundaryFieldRef()[patchi] == vStar_.boundaryField()[patchi];
            }
        }
        w.write();
    }
}


Foam::scalar Foam::eulerianSolid::discharged() const
{
    return returnReduce(discharged_, sumOp<scalar>());
}


Foam::scalar Foam::eulerianSolid::charged() const
{
    return returnReduce(charged_, sumOp<scalar>());
}


void Foam::eulerianSolid::readInlets()
{
    const dictionary* id = materialProperties_.findDict("inlets");
    if (!id)
    {
        return;
    }
    if (!freeSurface_)
    {
        FatalIOErrorInFunction(materialProperties_)
            << "inlets need freeSurface yes" << exit(FatalIOError);
    }
    for (const entry& e : *id)
    {
        const word& name = e.keyword();
        if (!e.isDict())
        {
            FatalIOErrorInFunction(*id)
                << "inlets: " << name << " must be a dictionary"
                << exit(FatalIOError);
        }
        const dictionary& d = e.dict();
        const label patchi = mesh_.boundaryMesh().findPatchID(name);
        if (patchi < 0)
        {
            FatalIOErrorInFunction(*id)
                << "inlets: no patch " << name << exit(FatalIOError);
        }
        const fvPatch& p = mesh_.boundary()[patchi];
        if
        (
            p.coupled() || isA<emptyFvPatch>(p)
         || U_.boundaryField()[patchi].fixesValue()
        )
        {
            FatalErrorInFunction
                << "Inlet " << name << " must be a plain patch without a "
                << "fixed velocity" << exit(FatalError);
        }
        if (wallFriction_.found(name) || outletOpenTime_.found(name))
        {
            FatalIOErrorInFunction(*id)
                << "inlets: " << name << " is also listed under walls or "
                << "outlets of this file: a patch can be only one of them, "
                << "so take it out there"
                << exit(FatalIOError);
        }
        const scalar deg = d.getOrDefault<scalar>("friction", 0);
        if (deg < 0 || deg >= 90)
        {
            FatalIOErrorInFunction(d)
                << "inlets: friction of " << name
                << " must be in [0, 90) degrees, got " << deg
                << exit(FatalIOError);
        }
        const scalar rhoIn = d.getOrDefault<scalar>("density", rho0_);
        if (rhoIn <= 0)
        {
            FatalIOErrorInFunction(d)
                << "inlets: density of " << name << " must be positive"
                << exit(FatalIOError);
        }
        const label k = inletName_.size();
        inletName_.append(name);
        inletPatch_.append(patchi);
        inletSpeed_.append(Function1<scalar>::New("speed", d, &mesh_));
        inletStart_.append(d.getOrDefault<scalar>("startTime", 0));
        inletEnd_.append(d.getOrDefault<scalar>("endTime", VGREAT));
        inletFriction_.append(Foam::tan(degToRad(deg)));
        inletRho_.append(rhoIn);
        inletP_.append(d.getOrDefault<scalar>("pressure", 0));
        inletPMax_.append(d.getOrDefault<scalar>("maxPressure", VGREAT));
        if (inletPMax_[k] <= inletP_[k])
        {
            FatalIOErrorInFunction(d)
                << "inlets: maxPressure of " << name
                << " must be above its pressure " << inletP_[k] << " Pa"
                << exit(FatalIOError);
        }
        inletPush_.append(0);
        inletOpen_.append(false);
        inletNow_.append(0);
        inletOfPatch_[patchi] = k;

        // Closed until its start time
        wallFriction_.set(name, inletFriction_[k]);
        Info<< "Inlet " << name << ": feeds material at " << rhoIn
            << " kg/m^3, pressure " << inletP_[k] << " Pa, from t = "
            << inletStart_[k] << " to " << inletEnd_[k]
            << " s; closed wall otherwise (friction coefficient "
            << inletFriction_[k] << ")" << nl;
        if (inletPMax_[k] < VGREAT)
        {
            Info<< "Inlet " << name << ": choke feed, takes in less where the "
                << "material pushes back with more than " << inletPMax_[k]
                << " Pa" << nl;
        }
    }
    if (inletName_.size() && damping_ > 0 && dampingStart_ <= 0)
    {
        Info<< "Inlets: the settling damping acts on the material placed at "
            << "the start; fed material moves freely (field fed, decision "
            << "0172)" << nl;
    }
}


void Foam::eulerianSolid::checkInletPressure(const scalar t0)
{
    // An inlet feeds at its speed whatever stands in its way. On a full
    // silo the pressure then rises without end (decision 0172)
    if (++inletLook_ % 200 || inletName_.empty())
    {
        return;
    }
    Pstream::listCombineReduce(inletPush_, maxEqOp<scalar>());
    const boundBox& bb = mesh_.bounds();
    forAll(inletName_, k)
    {
        // Weight of a column of the fed material as tall as the mesh
        const scalar column = inletRho_[k]
           *(
                mag(g_.x())*bb.span().x() + mag(g_.y())*bb.span().y()
              + mag(g_.z())*bb.span().z()
            );
        if (column > 0 && inletPush_[k] > column && inletPush_[k] < VGREAT)
        {
            WarningInFunction
                << "Inlet " << inletName_[k] << " presses on a full silo: at t = "
                << t0 << " s the material pushes back with "
                << inletPush_[k]/1000 << " kPa, more than a full column "
                << "weighs (" << column/1000 << " kPa). Set maxPressure in "
                << "constant/materialProperties inlets (a few hundred Pa), so "
                << "that it takes in only what leaves below, or lower the "
                << "speed" << nl << endl;
            // Once is enough
            inletPush_[k] = VGREAT;
        }
        else if (inletPush_[k] < VGREAT)
        {
            inletPush_[k] = 0;
        }
    }
}


void Foam::eulerianSolid::updateInlets(const scalar t0, const scalar dt)
{
    checkInletPressure(t0);

    // An inlet is open for the steps that start in [startTime, endTime)
    // (WP 3.7a, decision 0060); its speed is taken at mid-step
    forAll(inletName_, k)
    {
        const word& name = inletName_[k];
        const bool open =
            t0 >= inletStart_[k] - 1e-9*dt && t0 < inletEnd_[k] - 1e-9*dt;
        if (open)
        {
            const scalar s = inletSpeed_[k].value(t0 + 0.5*dt);
            if (s < 0)
            {
                FatalErrorInFunction
                    << "Inlet " << name << ": negative speed " << s
                    << " at t = " << t0 + 0.5*dt << " s (material only flows "
                    << "in; use an outlet to let it out)" << exit(FatalError);
            }
            inletNow_[k] = s;
            if (wallFriction_.erase(name))
            {
                Info<< "Inlet " << name << " opened at t = " << t0 << " s"
                    << endl;
            }
        }
        else
        {
            inletNow_[k] = 0;
            if (inletOpen_[k])
            {
                Info<< "Inlet " << name << " closed at t = " << t0 << " s"
                    << endl;
            }
            wallFriction_.set(name, inletFriction_[k]);
        }
        inletOpen_[k] = open;
    }
}


Foam::vector Foam::eulerianSolid::gravityAt(const scalar t) const
{
    if (gravityRamp_ <= 0 || t >= gravityRamp_)
    {
        return g_;
    }
    return
        0.5*(1 - Foam::cos(constant::mathematical::pi*max(t, 0)/gravityRamp_))
       *g_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::eulerianSolid::setCartesianGeometry()
{
    // h_a = V / A_a with A_a half the summed |S_a| of the cell's faces;
    // every face must be normal to an axis (decision 0031)
    const vectorField& Sf = mesh_.Sf().primitiveField();
    const scalarField& magSf = mesh_.magSf().primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    vectorField A(mesh_.nCells(), Zero);

    auto check = [&](const vector& S, const scalar mS)
    {
        if (cmptMax(cmptMag(S)) < (1 - 1e-6)*mS)
        {
            FatalErrorInFunction
                << "freeSurface needs a Cartesian hex mesh: face normal "
                << S/mS << " is not along an axis" << exit(FatalError);
        }
    };
    if (angled_)
    {
        // Angled cells (WP G.2, decision 0104): each face adds half its
        // area to the mesh line of the cell it crosses
        setLineDirections();
        auto add = [&](const label celli, const vector& S)
        {
            A[celli][mainAxis(inLines(celli, S))] += 0.5*mag(S);
        };
        forAll(own, facei)
        {
            add(own[facei], Sf[facei]);
            add(nei[facei], Sf[facei]);
        }
    }
    forAll(own, facei)
    {
        if (angled_) break;
        check(Sf[facei], magSf[facei]);
        A[own[facei]] += 0.5*cmptMag(Sf[facei]);
        A[nei[facei]] += 0.5*cmptMag(Sf[facei]);
    }
    // Poly patches: empty patches (2D front and back) count here too.
    // Wedge sides (WP 3.8b, decision 0061) are tilted by half the wedge
    // angle; they carry no flux, and only give the hoop length (the
    // geometric direction they face, V over half their summed area)
    forAll(mesh_.boundaryMesh(), patchi)
    {
        const polyPatch& p = mesh_.boundaryMesh()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField pS(p.faceAreas());
        const bool wedgeSide = isA<wedgePolyPatch>(p);
        forAll(fc, i)
        {
            if (wedgeSide)
            {
                const vector a(cmptMag(pS[i]));
                const direction d =
                    a.x() >= a.y() && a.x() >= a.z()
                  ? 0 : (a.y() >= a.z() ? 1 : 2);
                A[fc[i]][d] += 0.5*mag(pS[i]);
                continue;
            }
            if (angled_)
            {
                A[fc[i]][mainAxis(inLines(fc[i], pS[i]))] +=
                    0.5*mag(pS[i]);
                continue;
            }
            check(pS[i], mag(pS[i]));
            A[fc[i]] += 0.5*cmptMag(pS[i]);
        }
    }
    const scalarField& V = mesh_.V().field();
    hCell_.setSize(mesh_.nCells());
    forAll(hCell_, celli)
    {
        for (direction a = 0; a < vector::nComponents; ++a)
        {
            hCell_[celli][a] = V[celli]/A[celli][a];
        }
    }
}


void Foam::eulerianSolid::setLineDirections()
{
    // WP G.2, decision 0104. A cell's faces pair up by most nearly opposite
    // normals (mutual best, n_f.n_g < -0.5); a pair's line joins the two
    // face centres (exact mesh line of a parallelepiped: a face's area
    // vector then has no component along the other two lines). A face
    // left alone (the outer face of a wedge axis prism) gives the line from
    // the cell centre to it. The three lines are labelled by the axes they
    // lie closest to (the permutation with the largest sum of |t_a . e_a|)
    // and point along +axis, so neighbouring cells of a structured mesh
    // agree on the labels.
    const fvMesh& mesh = mesh_;
    const cellList& cells = mesh.cells();
    const vectorField& Sa = mesh.faceAreas();
    const vectorField& Cf = mesh.faceCentres();
    const vectorField& C = mesh.cellCentres();
    const labelUList& own = mesh.owner();
    lineDirs_.setSize(mesh.nCells());
    lineRot_.setSize(mesh.nCells());
    static const FixedList<FixedList<direction, 3>, 6> perms
    ({
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
    });
    forAll(cells, celli)
    {
        const cell& cf = cells[celli];
        DynamicList<vector> n(cf.size());
        forAll(cf, k)
        {
            const label f = cf[k];
            const vector S(own[f] == celli ? Sa[f] : -Sa[f]);
            n.append(S/max(mag(S), VSMALL));
        }
        auto best = [&](const label k) -> label
        {
            label b = -1;
            scalar m = -0.5;
            forAll(cf, j)
            {
                if (j != k && mag(Sa[cf[j]]) > VSMALL && (n[k] & n[j]) < m)
                {
                    m = n[k] & n[j];
                    b = j;
                }
            }
            return b;
        };
        DynamicList<vector> lines(3);
        boolList used(cf.size(), false);
        forAll(cf, k)
        {
            if (used[k] || mag(Sa[cf[k]]) <= VSMALL) continue;
            const label j = best(k);
            if (j >= 0 && best(j) == k)
            {
                used[k] = used[j] = true;
                lines.append(Cf[cf[j]] - Cf[cf[k]]);
            }
        }
        forAll(cf, k)
        {
            if (used[k] || mag(Sa[cf[k]]) <= VSMALL) continue;
            used[k] = true;
            lines.append(2*(Cf[cf[k]] - C[celli]));
        }
        if (lines.size() != 3)
        {
            FatalErrorInFunction
                << "Angled meshes need hex cells (or wedge axis prisms): cell "
                << celli << " at " << C[celli] << " has " << lines.size()
                << " mesh lines from its " << cf.size() << " faces"
                << exit(FatalError);
        }
        label pb = 0;
        scalar sb = -1;
        forAll(perms, p)
        {
            scalar s = 0;
            for (direction i = 0; i < 3; ++i)
            {
                const vector t(lines[i]/mag(lines[i]));
                s += mag(t[perms[p][i]]);
            }
            if (s > sb)
            {
                sb = s;
                pb = p;
            }
        }
        tensor T(Zero);
        for (direction i = 0; i < 3; ++i)
        {
            const direction a = perms[pb][i];
            vector t(lines[i]/mag(lines[i]));
            if (t[a] < 0)
            {
                t = -t;
            }
            T.row(a, t);
        }
        lineDirs_[celli] = T;

        // Lines square to each other (WP G.3): the frame is a rotation
        // (rows made exactly orthonormal); leaning lines keep x, y, z
        lineRot_[celli] = tensor::I;
        if (mag((T & T.T()) - tensor::I) < 1e-6)
        {
            tensor Q(T);
            for (label it = 0; it < 5; ++it)
            {
                Q = 0.5*(Q + inv(Q).T());
            }
            if (mag(Q - tensor::I) > 1e-12)
            {
                lineRot_[celli] = Q;
            }
        }
    }
}


Foam::symmTensor Foam::eulerianSolid::hydrostaticJump
(
    const scalar rho,
    const vector& d,
    const vector& g,
    const label celli
) const
{
    using eulerianDetail::equilibriumJump;
    if (lineRot_.empty() || lineRot_[celli] == tensor::I)
    {
        return equilibriumJump<symmTensor>(rho, d, g);
    }
    const tensor& R = lineRot_[celli];
    return transform(R.T(), equilibriumJump<symmTensor>(rho, R & d, R & g));
}


bool Foam::eulerianSolid::meshHasAngledFaces() const
{
    auto off = [](const vector& S)
    {
        return cmptMax(cmptMag(S)) < (1 - 1e-6)*mag(S);
    };
    bool angled = false;
    const vectorField& Sf = mesh_.Sf().primitiveField();
    forAll(Sf, facei)
    {
        if (off(Sf[facei]))
        {
            angled = true;
            break;
        }
    }
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];
        if (angled || isA<emptyFvPatch>(p) || isA<wedgeFvPatch>(p)) continue;
        for (const vector& S : p.Sf())
        {
            if (off(S))
            {
                angled = true;
                break;
            }
        }
    }
    return returnReduceOr(angled);
}


Foam::tmp<Foam::scalarField> Foam::eulerianSolid::angledCellSize() const
{
    // Angled cells (WP G.1, decision 0103): the stable length is the
    // perpendicular height between a cell's opposite faces. For a hex,
    // V/|S| of a face is that height for its face pair (exact for a
    // parallelepiped), so the smallest is V over the largest face area.
    // Empty sides (2D) and wedge sides (hoop) are left out. On an
    // axis-aligned mesh it only limits stretched cells (cellSize)
    const fvMesh& mesh = mesh_;
    const scalarField& magSf = mesh.magSf().primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    scalarField Smax(mesh.nCells(), Zero);
    forAll(own, facei)
    {
        Smax[own[facei]] = max(Smax[own[facei]], magSf[facei]);
        Smax[nei[facei]] = max(Smax[nei[facei]], magSf[facei]);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (isA<emptyFvPatch>(p) || isA<wedgeFvPatch>(p)) continue;
        const labelUList& fc = p.faceCells();
        const scalarField& pS = p.magSf();
        forAll(fc, i)
        {
            Smax[fc[i]] = max(Smax[fc[i]], pS[i]);
        }
    }
    return mesh.V().field()/max(Smax, VSMALL);
}


Foam::tmp<Foam::scalarField> Foam::eulerianSolid::cellSize() const
{
    if (angled_ && !wedge_)
    {
        return angledCellSize();
    }
    if (!wedge_)
    {
        // Stretched cells, or a thick plane slice (decision 0161): cbrt(V)
        // can be many times the shortest side, which sets the stable step
        return min(cbrt(mesh_.V().field()), 1.5*angledCellSize());
    }
    // Axisymmetric wedge (WP 3.8a, decision 0061): cbrt(V) goes to zero at
    // the axis (V ~ r); use the smallest in-plane length V/A_a, A_a half
    // the summed |S| of the cell's faces along each geometric axis a (the
    // axis cell's inner face has no area: h_r = its radial length),
    // combined with the radius for the hoop strain
    const fvMesh& mesh = mesh_;
    const vectorField& Sf = mesh.Sf().primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    vectorField A(mesh.nCells(), Zero);
    vectorField Sw(mesh.nCells(), Zero);
    forAll(own, facei)
    {
        A[own[facei]] += 0.5*cmptMag(Sf[facei]);
        A[nei[facei]] += 0.5*cmptMag(Sf[facei]);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (isA<emptyFvPatch>(p)) continue;
        const labelUList& fc = p.faceCells();
        const vectorField& pS = p.Sf();
        if (isA<wedgeFvPatch>(p))
        {
            forAll(fc, i)
            {
                Sw[fc[i]] += pS[i];
            }
            continue;
        }
        forAll(fc, i)
        {
            A[fc[i]] += 0.5*cmptMag(pS[i]);
        }
    }
    const Vector<label>& geomD = mesh.geometricD();
    const scalarField& V = mesh.V().field();
    auto td = tmp<scalarField>::New(mesh.nCells(), GREAT);
    scalarField& d = td.ref();
    if (angled_)
    {
        d = angledCellSize();
    }
    forAll(d, celli)
    {
        for (direction a = 0; a < vector::nComponents && !angled_; ++a)
        {
            if (geomD[a] >= 0 && A[celli][a] > VSMALL)
            {
                d[celli] = min(d[celli], V[celli]/A[celli][a]);
            }
        }
        // Hoop stiffness: the hoop strain u_r/r adds a spring of length r,
        // the cell's distance from the axis, V/|S1 + S2| over its two wedge
        // faces. An axis cell (r = 2h/3) is unstable at maxCo 0.4 on h
        // alone; combine the two lengths like frequencies
        const scalar sw = mag(Sw[celli]);
        if (sw > VSMALL)
        {
            const scalar r = V[celli]/sw;
            d[celli] = 1/sqrt(1/sqr(d[celli]) + 1/sqr(r));
        }
    }
    return td;
}


Foam::scalar Foam::eulerianSolid::stableDeltaT() const
{
    if (freeSurface_)
    {
        // Wave speed of the material (density rho/alpha, bounded as in the
        // Lagrange step); empty cells take the reference density
        const scalarField& r = rho_.primitiveField();
        const scalarField& a = alpha_.primitiveField();
        const scalarField delta(cellSize());
        scalar dt = GREAT;
        forAll(r, celli)
        {
            const scalar rm =
                a[celli] > 1e-12
              ? min(max(r[celli]/a[celli], 0.5*rho0_), 2*rho0_)
              : rho0_;
            dt = min(dt, delta[celli]/sqrt(material_->waveModulus()/rm));
        }
        return maxCo_*returnReduce(dt, minOp<scalar>());
    }

    // Cell size cbrt(V) over P-wave speed sqrt(M/rho), smallest over the mesh
    const scalarField delta(cellSize());
    const scalarField c(sqrt(material_->waveModulus()/rho_.primitiveField()));

    return maxCo_*gMin(delta/c);
}


// remap(dt): eulerianSolidRemap.C (WP 2.4)


void Foam::eulerianSolid::setPorePressure(const volScalarField& p)
{
    poreP_ = &p;
    storeRemapMass();
}


void Foam::eulerianSolid::addPassenger
(
    volScalarField& f,
    const word& limiter
)
{
    passengers_.push_back(&f);
    passengerLimiters_.push_back(limiter);
}


void Foam::eulerianSolid::storeRemapMass()
{
    if (!remapMass_)
    {
        remapMass_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    "remapMass",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                mesh_,
                dimensionedScalar(dimMass, Zero)
            )
        );
    }
}


void Foam::eulerianSolid::setSupportPressure(const volScalarField& p)
{
    // the face masses of the remap as with a pore pressure, but no force
    setPorePressure(p);
    poreP_ = nullptr;
    supportP_ = &p;
    supportShift_.setSize(mesh_.nCells(), 0);
    frictionScale_.setSize(mesh_.nCells(), 1);
    Info<< "Pore pressure lowers the friction only (frictionOnly, "
        << "WP F.8g): sigma is the total stress, no gas force" << nl;
}


void Foam::eulerianSolid::setPorePressure
(
    const volScalarField& p,
    const surfaceScalarField& pf
)
{
    setPorePressure(p);
    porePf_ = &pf;
}


Foam::scalar Foam::eulerianSolid::loadPressure
(
    const word& patch,
    const scalar t
) const
{
    const auto iter = loadPressure_.cfind(patch);
    if (!iter.good() || t < loadStart_[patch] - SMALL)
    {
        return 0;
    }
    return iter.val();
}


Foam::scalar Foam::eulerianSolid::totalMass() const
{
    return gSum(rho_.primitiveField()*openVolume());
}


Foam::vector Foam::eulerianSolid::totalMomentum() const
{
    return gSum
    (
        rho_.primitiveField()*openVolume()*U_.primitiveField()
    );
}


// ************************************************************************* //
