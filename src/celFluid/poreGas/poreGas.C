/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-24, celFoam 2.4.0 of 2026-12-31

    poreGas: gas fractions and permeability (WP F.1, decisions 0125, 0126)
\*---------------------------------------------------------------------------*/

#include "poreGas.H"
#include "restartParts.H"
#include "syncTools.H"
#include "Time.H"
#include "fvm.H"
#include "fvc.H"
#include "gaussGrad.H"
#include "laplacianScheme.H"
#include "fixedGradientFvPatchFields.H"
#include "Function1.H"
#include "IStringStream.H"
#include "scalarMatrices.H"
#include "DynamicList.H"
#include "IFstream.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * Local helpers * * * * * * * * * * * * * * //

namespace
{

Foam::IOobject gasPropertiesIO(const Foam::fvMesh& mesh)
{
    return Foam::IOobject
    (
        "gasProperties",
        mesh.time().constant(),
        mesh,
        Foam::IOobject::MUST_READ,
        Foam::IOobject::NO_WRITE
    );
}


Foam::IOobject fractionIO(const Foam::word& name, const Foam::fvMesh& mesh)
{
    // Computed from rho and alpha, never read (a restart recomputes them)
    return Foam::IOobject
    (
        name,
        mesh.time().timeName(),
        mesh,
        Foam::IOobject::NO_READ,
        Foam::IOobject::AUTO_WRITE
    );
}

Foam::autoPtr<Foam::volScalarField> makePressure
(
    const Foam::eulerianSolid& solid
)
{
    using namespace Foam;
    const fvMesh& mesh = solid.mesh();

    IOobject io
    (
        "p",
        mesh.time().timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    );
    if (io.typeHeaderOk<volScalarField>(true))
    {
        Info<< "Pore gas: reading p from " << mesh.time().timeName() << endl;
        return autoPtr<volScalarField>::New(io, mesh);
    }

    // No 0/p: p0 everywhere, every patch sealed but the outlets of the
    // solid, at the ambient pressure (WP F.4)
    io.readOpt(IOobject::NO_READ);
    Info<< "Pore gas: no p file, p = 0 (gauge) and every patch sealed"
        << " but outlets (p = 0)" << endl;
    wordList types
    (
        mesh.boundary().size(), fvPatchFieldBase::zeroGradientType()
    );
    forAll(types, patchi)
    {
        if (solid.isOutlet(mesh.boundary()[patchi].name()))
        {
            types[patchi] = "fixedValue";
        }
    }
    return autoPtr<volScalarField>::New
    (
        io,
        mesh,
        dimensionedScalar(dimPressure, Zero),
        types
    );
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * Static functions  * * * * * * * * * * * * * //

Foam::scalar Foam::poreGas::sutherland(const scalar T)
{
    // tools/gas_reference.py: mu0 1.716e-5 Pa s, T0 273.15 K, S 110.4 K
    const scalar mu0 = 1.716e-5, T0 = 273.15, S = 110.4;
    return mu0*Foam::pow(T/T0, 1.5)*(T0 + S)/(T + S);
}


Foam::scalar Foam::poreGas::permeability(const scalar e, const scalar d)
{
    if (e <= 0)
    {
        return 0;
    }
    if (e < eSwitch)
    {
        // Ergun's viscous term
        return e*e*e*d*d/(150*(1 - e)*(1 - e));
    }
    if (e >= 1)
    {
        return GREAT;
    }
    // Wen and Yu with Schiller-Naumann Cd at Re -> 0:
    // K = 18 mu (1-e) e^-2.65 / d^2, k = mu e^2 / K
    return d*d*Foam::pow(e, 4.65)/(18*(1 - e));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::poreGas::poreGas(const eulerianSolid& solid, const IOobject& io)
:
    solid_(solid),
    dict_(io),
    rhoP_(dict_.get<scalar>("rhoP")),
    d_(dict_.get<scalar>("d")),
    T_(dict_.getOrDefault<scalar>("T", 293.15)),
    p0_(dict_.getOrDefault<scalar>("p0", 101325)),
    drag_(dict_.getOrDefault<word>("drag", "ergunWenYu")),
    dragModel_
    (
        gasDragModel::New(drag_, dict_.optionalSubDict(drag_ + "Coeffs"))
    ),
    rhoG_(p0_/(Rair*T_)),
    mu_(sutherland(T_)),
    phiS_
    (
        fractionIO("phiS", solid.mesh()),
        solid.mesh(),
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    phiG_
    (
        fractionIO("phiG", solid.mesh()),
        solid.mesh(),
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    k_
    (
        fractionIO("k", solid.mesh()),
        solid.mesh(),
        dimensionedScalar(dimArea, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    eM_
    (
        IOobject
        (
            "gasFractionFilled",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        solid.mesh(),
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    pPtr_(makePressure(solid)),
    qGas_
    (
        fractionIO("qGas", solid.mesh()),
        solid.mesh(),
        dimensionedVector(dimVelocity, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    massFlux_
    (
        IOobject
        (
            "gasMassFlux",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        solid.mesh(),
        dimensionedScalar(dimMass/dimTime, Zero)
    ),
    carriedFlux_
    (
        IOobject
        (
            "gasCarriedFlux",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        solid.mesh(),
        dimensionedScalar(dimMass/dimTime, Zero)
    ),
    inflow_(),
    nOuter_(dict_.getOrDefault<label>("nOuter", 50)),
    nAnderson_(dict_.getOrDefault<label>("nAnderson", 5)),
    pTol_(dict_.getOrDefault<scalar>("pTolerance", 1e-4)),   // Pa (Sia, decision 0141)
    laplacian_
    (
        dict_.getOrDefault<string>("laplacian", "Gauss linear corrected")
    ),
    solverDict_(),
    netIn_(0),
    coupled_(dict_.getOrDefault<Switch>("coupled", true)),
    phiG0_(),
    pOldOld_(),
    dtOld_(-1),
    freeSurface_(solid.freeSurface()),
    alphaVoid_(dict_.getOrDefault<scalar>("alphaVoid", 1e-4)),
    void_
    (
        IOobject
        (
            "gasVoid",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        solid.mesh(),
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    pf_
    (
        IOobject
        (
            "pFace",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        solid.mesh(),
        dimensionedScalar(dimPressure, Zero)
    ),
    voidIn_(0),
    flow_(dict_.getOrDefault<word>("model", "poreGas") == "gasFlow"),
    nCorr_(dict_.getOrDefault<label>("nCorr", 1)),
    divUg_(dict_.getOrDefault<string>("divUg", "Gauss upwind")),
    USolverDict_(),
    poreInertia_(flow_ && dict_.getOrDefault<Switch>("poreInertia", true)),
    surfaceCarry_(dict_.getOrDefault<Switch>("surfaceCarry", true)),
    eMin_(dict_.getOrDefault<scalar>("eMin", 0.2)),
    kappa_(dict_.getOrDefault<scalar>("diffusivity", 0)),
    frictionOnly_(dict_.getOrDefault<Switch>("frictionOnly", false)),
    parallelCheck_(dict_.getOrDefault<Switch>("parallelCheck", false)),
    parallelCheckEvery_
    (
        max(dict_.getOrDefault<label>("parallelCheckEvery", 1), label(1))
    ),
    parallelWorst_(0),
    liftCheck_(dict_.getOrDefault<Switch>("liftCheck", true)),
    liftRatio_(dict_.getOrDefault<scalar>("liftRatio", 1)),
    liftWarn_(dict_.getOrDefault<scalar>("liftWarn", 0.01)),
    liftTime_(dict_.getOrDefault<scalar>("liftTime", 0.01)),
    liftSince_(-1),
    liftWarned_(false),
    liftShare_(0),
    RT_
    (
        IOobject
        (
            "gasRT",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        solid.mesh(),
        dimensionedScalar(dimPressure/dimDensity, Rair*T_),
        fvPatchFieldBase::calculatedType()
    ),
    muG_
    (
        IOobject
        (
            "gasMu",
            solid.mesh().time().timeName(),
            solid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        solid.mesh(),
        dimensionedScalar(dimDynamicViscosity, mu_),
        fvPatchFieldBase::calculatedType()
    ),
    varT_(false)
{
    if (rhoP_ <= 0 || d_ <= 0 || T_ <= 0 || p0_ <= 0)
    {
        FatalIOErrorInFunction(dict_)
            << "rhoP, d, T and p0 must be positive" << exit(FatalIOError);
    }
    if (solid.rho0() > rhoP_)
    {
        WarningInFunction
            << "materialProperties rho " << solid.rho0()
            << " is above the grain density rhoP " << rhoP_
            << ": the packing would exceed 1" << endl;
    }

    const label oldPrecision = Info().precision(8);
    Info<< "Pore gas (WP F.1, F.2): air at T = " << T_ << " K, p0 = " << p0_
        << " Pa: rho_g = " << rhoG_ << " kg/m^3, mu = " << mu_ << " Pa s;"
        << nl << "    grains rhoP = " << rhoP_ << " kg/m^3, d = " << d_
        << " m, drag " << drag_ << "; set packing rho/rhoP = "
        << solid.rho0()/rhoP_ << nl << endl;
    Info().precision(oldPrecision);

    // Linear solver controls for each Newton correction (defaults: PCG/DIC,
    // residual down by 1e-3: with 0.1 (F.2) each outer iteration gained
    // one digit and a step took 8 to 10 of them, each with the face
    // coefficients; 1e-3 needs 3 per step at a few more PCG sweeps, WP F.3)
    solverDict_.add("solver", "PCG");
    solverDict_.add("preconditioner", "DIC");
    solverDict_.add("tolerance", 1e-30);
    solverDict_.add("relTol", 1e-3);
    solverDict_.add("maxIter", 1000);
    solverDict_.add("log", 0);
    if (const dictionary* sd = dict_.findDict("solver"))
    {
        solverDict_.merge(*sd);
    }

    // The gas mass flux comes from the matrix
    const_cast<fvMesh&>(solid.mesh()).setFluxRequired(pPtr_->name());

    // Inflow patches: must be fixedGradient in p
    if (const dictionary* in = dict_.findDict("inflow"))
    {
        const volScalarField& p = *pPtr_;
        for (const entry& e : *in)
        {
            const label patchi =
                solid.mesh().boundaryMesh().findPatchID(e.keyword());
            if
            (
                patchi < 0
             || !isA<fixedGradientFvPatchScalarField>
                (
                    p.boundaryField()[patchi]
                )
            )
            {
                FatalIOErrorInFunction(dict_)
                    << "inflow patch " << e.keyword()
                    << " must exist and be fixedGradient in p"
                    << exit(FatalIOError);
            }
            // A number or, WP F.7, any Function1 of time (a ramp: table)
            inflow_.set(e.keyword(), Function1<scalar>::New(e.keyword(), *in));
            const scalar U0 = inflow_[e.keyword()]->value(0);
            Info<< "Pore gas inflow on " << e.keyword() << ": "
                << U0 << " m/s at p0 at t = 0 ("
                << U0*rhoG_ << " kg/(m^2 s))" << endl;
        }
    }

    // Outlets (WP F.4): at a fixed pressure once open (sealed until then)
    forAll(solid.mesh().boundary(), patchi)
    {
        const word& name = solid.mesh().boundary()[patchi].name();
        if
        (
            solid.isOutlet(name)
         && !pPtr_->boundaryField()[patchi].fixesValue()
        )
        {
            FatalIOErrorInFunction(dict_)
                << "outlet " << name << " must be fixedValue in 0/p "
                << "(the pressure outside, usually 0 gauge)"
                << exit(FatalIOError);
        }
    }
    if (alphaVoid_ <= 0 || alphaVoid_ >= 1)
    {
        FatalIOErrorInFunction(dict_)
            << "alphaVoid must be between 0 and 1" << exit(FatalIOError);
    }

    correctFractions();
    phiG0_ = phiG_.primitiveField();
    if (flow_)
    {
        initFlow();
    }
    if (freeSurface_ && !flow_)
    {
        // Void cells start at the void pressure
        scalarField& pc = pPtr_->primitiveFieldRef();
        forAll(pc, celli)
        {
            if (void_[celli] > 0.5)
            {
                pc[celli] = 0;
            }
        }
        pPtr_->correctBoundaryConditions();
        Info<< "Pore gas with a free surface (WP F.4): void below alpha "
            << alphaVoid_ << " at p0, " << gSum(void_.primitiveField())
            << " void cells" << endl;
    }
    mirrorCovered();
    correctFacePressure();
    readState();        // WP F.9: restart
    if (freeSurface_ && !surfaceCarry_)
    {
        Info<< "Pore gas: surfaceCarry no, a sinking surface draws its gas "
            << "through the grains (the rule up to 2.2.3, decision 0176)"
            << endl;
    }
    if (kappa_ < 0 || (kappa_ > 0 && flow_))
    {
        FatalIOErrorInFunction(dict_)
            << "diffusivity must be positive and needs model poreGas"
            << exit(FatalIOError);
    }
    if (kappa_ > 0)
    {
        Info<< "Pore gas (WP F.8e): pore pressure advected with the grains "
            << "and diffused with diffusivity " << kappa_ << " m^2/s "
            << "(no compression or suction by the grains; gas mass is not "
            << "conserved)" << endl;
    }
    if (frictionOnly_ && !(kappa_ > 0 && coupled_))
    {
        FatalIOErrorInFunction(dict_)
            << "frictionOnly needs diffusivity > 0 and coupled yes"
            << exit(FatalIOError);
    }
    if (eMin_ != 0.2)
    {
        Info<< "Pore gas (WP F.8c): gas fraction of the filled part at "
            << "least eMin = " << eMin_ << endl;
    }

    Info<< "Pore gas coupling (WP F.3): "
        << (coupled_ ? "two-way (effective stress, gas carried by the grains)"
                     : "none (solid frozen for the gas, F.2)")
        << nl << endl;
}


Foam::autoPtr<Foam::poreGas> Foam::poreGas::New(const eulerianSolid& solid)
{
    IOobject io(gasPropertiesIO(solid.mesh()));
    if (!io.typeHeaderOk<IOdictionary>(true))
    {
        return nullptr;
    }

    const word model = IOdictionary(io).getOrDefault<word>("model", "poreGas");
    if (model == "none")
    {
        Info<< "Pore gas: model none (as without gasProperties)" << nl << endl;
        return nullptr;
    }
    if (model != "poreGas" && model != "gasFlow")
    {
        FatalErrorInFunction
            << "gasProperties model " << model
            << " unknown; use none, poreGas or gasFlow" << exit(FatalError);
    }
    return autoPtr<poreGas>::New(solid, io);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::poreGas::correctFractions()
{
    const scalarField& rho = solid_.rho().primitiveField();
    const scalarField& alpha = solid_.alpha().primitiveField();
    const tmp<scalarField> tOpen(solid_.cellOpen());
    const scalarField& open = tOpen();

    // Gas fraction of the last solve (WP F.3): the old gas mass
    phiG0_ = phiG_.primitiveField();

    scalarField& phiS = phiS_.primitiveFieldRef();
    scalarField& phiG = phiG_.primitiveFieldRef();
    scalarField& k = k_.primitiveFieldRef();

    forAll(rho, celli)
    {
        if (open[celli] < eulerianSolid::coveredOpen)
        {
            // Inside a body: no grains and no gas
            phiS[celli] = 0;
            phiG[celli] = 0;
            k[celli] = 0;
            eM_[celli] = 0;
            continue;
        }

        // Fractions of the open volume: alpha rho_m / rhoP = rho / rhoP
        phiS[celli] = rho[celli]/rhoP_;
        phiG[celli] = 1 - phiS[celli];

        // Permeability of the filled part (decision 0125 item 4)
        if (alpha[celli] < alphaMin)
        {
            eM_[celli] = 0;
            k[celli] = 0;
        }
        else
        {
            // WP F.8 (decision 0133): at least eMin (default 0.2). The remap can
            // leave a nearly empty cell with more mass than alpha holds
            // (rho/alpha > rhoP); its gas fraction then went negative,
            // its permeability 0, and the gas in it was shut in (the
            // pressure diverged at a thin spreading front)
            eM_[celli] =
                max(1 - rho[celli]/(alpha[celli]*rhoP_), eMin_);
            k[celli] =
                dragModel_->permeability
                (
                    eM_[celli], d_, muG_[celli], p0_/RT_[celli]
                );
        }
    }

    // Void cells for the gas (WP F.4): free surface only
    if (freeSurface_)
    {
        scalarField& v = void_.primitiveFieldRef();
        forAll(v, celli)
        {
            v[celli] =
                (open[celli] >= eulerianSolid::coveredOpen
              && alpha[celli] < alphaVoid_) ? 1 : 0;
        }
        void_.correctBoundaryConditions();
    }

    eM_.correctBoundaryConditions();
    phiS_.correctBoundaryConditions();
    phiG_.correctBoundaryConditions();
    k_.correctBoundaryConditions();
}


Foam::scalar Foam::poreGas::gasMass() const
{
    const scalarField& p = pPtr_->primitiveField();
    const scalarField& phiG = phiG_.primitiveField();
    const tmp<scalarField> tVol(solid_.openVolume());
    // Reference and gauge parts summed apart: adding p0 cell by cell would
    // round each change in p to the last digit of p0
    const scalarField gasVol(tVol()*phiG);
    if (varT_)
    {
        // WP T.7: R T per cell
        const scalarField& RT = RT_.primitiveField();
        return p0_*gSum(gasVol/RT) + gSum(gasVol*p/RT);
    }
    return (p0_*gSum(gasVol) + gSum(gasVol*p))/(Rair*T_);
}


void Foam::poreGas::faceCoefficients
(
    const volVectorField& gradP,
    surfaceScalarField& DfS,
    surfaceScalarField& DfT
) const
{
    // rho_g at the face over the resistance between the two cell centres,
    // as a fraction of their distance: the thickness of each side's
    // material (bedPart, decision 0176) over its mobility (0 if either side
    // has none), each at the pressure gradient in the material: the
    // interpolated cell gradient with its normal part from the two cell
    // values (corrected snGrad); times the open face fraction
    const fvMesh& mesh = solid_.mesh();
    const volScalarField& p = *pPtr_;
    // WP T.7: R T and the viscosity per cell; a face takes the linear
    // mean of R T as linearInterpolate forms it (exactly the cells' value
    // when they agree)
    const scalarField& RTc = RT_.primitiveField();
    const scalarField& muc = muG_.primitiveField();
    auto mix = [](const scalar a, const scalar b, const scalar wf)
    {
        return wf*(a - b) + b;
    };
    // WP F.8 (decision 0133): the face gas density from at least 1e-3 p0,
    // so a diverging iterate (gauge p below -p0) cannot make it negative
    const scalar pFloor = 1e-3*p0_;
    const surfaceScalarField& w = mesh.weights();
    const surfaceVectorField nf(mesh.Sf()/mesh.magSf());
    const surfaceScalarField& dc = mesh.nonOrthDeltaCoeffs();
    const surfaceVectorField& corr = mesh.nonOrthCorrectionVectors();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& eM = eM_.primitiveField();
    const scalarField& k = k_.primitiveField();
    // WP F.7: with the pore gas inertia, the drag law K + e rhoG/dt and the
    // gradient less the old flux's part, rho_g q_o/(e dt), on the faces
    // between gas cells (and gas and void); plain on non-coupled boundaries
    const gasDragModel* lawPtr =
        inertialDrag_ ? inertialDrag_.get() : dragModel_.get();
    const bool inertia = bool(inertialDrag_);

    // The two sides in series at gradient magnitude G; hP and hN are the
    // thicknesses of their material over the centre distance
    auto face =
        [&]
        (
            const scalar eP, const scalar kP, const scalar muP,
            const scalar eN, const scalar kN, const scalar muN,
            const scalar hP, const scalar hN,
            const scalar rho, const scalar G,
            scalar& dS, scalar& dT
        )
    {
        if (kP <= 0 || kN <= 0)
        {
            dS = 0;
            dT = 0;
            return;
        }
        const gasDragModel& drag = *lawPtr;
        const scalar sP = drag.mobility(eP, G, d_, muP, rho);
        const scalar sN = drag.mobility(eN, G, d_, muN, rho);
        const scalar tP = drag.tangentMobility(eP, G, d_, muP, rho);
        const scalar tN = drag.tangentMobility(eN, G, d_, muN, rho);
        dS = rho/(hP/sP + hN/sN);
        dT = rho/(hP/tP + hN/tN);
    };

    // Face between a gas cell and a void cell (WP F.4): the gas cell's
    // mobility over the distance from its centre to the face, fP of the
    // centre distance (a pressure face at the void pressure, 0 gauge)
    // With gas flow in the void (WP F.6) the void side is the void cell's
    // pressure, and the gas density the face's (pV the void cell's p)
    auto faceVoid =
        [&]
        (
            const scalar eP, const scalar kP, const scalar muP,
            const scalar RTP, const scalar fP,
            const scalar G, scalar& dS, scalar& dT, const scalar pV = 0
        )
    {
        if (kP <= 0 || fP <= 0)
        {
            dS = 0;
            dT = 0;
            return;
        }
        const scalar rho = max(flow_ ? p0_ + pV : p0_, pFloor)/RTP;
        const gasDragModel& drag = *lawPtr;
        dS = rho*drag.mobility(eP, G, d_, muP, rho)/fP;
        dT = rho*drag.tangentMobility(eP, G, d_, muP, rho)/fP;
    };
    const scalarField& vd = void_.primitiveField();
    const bool fs = freeSurface_;

    // WP F.8i (decision 0133): with frictionOnly the gas drains over the
    // flow depth. Along gravity each cell's pressure sits at the centroid of
    // its material, taken as lying on the cell's lower face (alpha D/2 up),
    // and the zero pressure on the material's surface (alpha D up), not on
    // the cell's top face. So, as fractions of the centre distance |d| (D
    // across a vertical face): a vertical face between a lower cell L and an
    // upper cell U spans 1 - alpha_L/2 + alpha_U/2 (1 between full cells),
    // and a gas cell C under a void cell drains over alpha_C/2 (not 1/2).
    // Faces within 45 degrees of vertical only; bounded below by 0.1
    const bool atSurface = fs && drainAtSurface() && mag(solid_.g()) > 0;
    const vector gHat =
        atSurface ? vector(solid_.g()/mag(solid_.g())) : vector::zero;
    const scalarField& aF = solid_.alpha().primitiveField();
    const vectorField& Cc = mesh.C().primitiveField();
    // Centre distance vectors P to N of the internal faces
    vectorField dCN(own.size(), Zero);
    if (atSurface)
    {
        forAll(dCN, facei)
        {
            dCN[facei] = Cc[nei[facei]] - Cc[own[facei]];
        }
    }
    auto clip01 = [](const scalar a) { return min(max(a, scalar(0)), scalar(1)); };
    // Span of a gas face from P to N (d = C_N - C_P) over |d|
    auto layerDist =
        [&](const vector& d, const scalar aP, const scalar aN)
    {
        if (!atSurface)
        {
            return scalar(1);
        }
        const scalar c = (d & gHat)/max(mag(d), VSMALL);
        if (c > 0.7)            // N below P
        {
            return max(1 - 0.5*clip01(aN) + 0.5*clip01(aP), 0.1);
        }
        if (c < -0.7)           // N above P
        {
            return max(1 - 0.5*clip01(aP) + 0.5*clip01(aN), 0.1);
        }
        return scalar(1);
    };
    // Factor on the gas cell's distance to a void face (d from the gas cell
    // C towards the void cell): alpha_C when the void lies above
    auto voidDist =
        [&](const vector& d, const scalar aC)
    {
        if (atSurface && (d & gHat) < -0.7*mag(d))
        {
            return max(clip01(aC), 0.1);
        }
        return scalar(1);
    };

    // Face gradient magnitude from the interpolated gradient g and the
    // normal derivative gn
    auto mag3 =
        [](const vector& g, const vector& n, const scalar gn)
    {
        return mag(g + n*(gn - (n & g)));
    };

    const vectorField gI_
    (
        inertia ? vectorField(gInertia_->primitiveField()) : vectorField()
    );
    {
        scalarField& DS = DfS.primitiveFieldRef();
        scalarField& DT = DfT.primitiveFieldRef();
        forAll(DS, facei)
        {
            const label P = own[facei], N = nei[facei];
            const scalar wf = w[facei];
            if (fs && (vd[P] > 0.5 || vd[N] > 0.5))
            {
                if (vd[P] > 0.5 && vd[N] > 0.5)
                {
                    // Gas flow inside the void (WP F.6): rho_g 1/A of the
                    // momentum equation; none without (F.4)
                    DS[facei] =
                        flow_
                      ? max(p0_ + wf*p[P] + (1 - wf)*p[N], pFloor)
                       /mix(RTc[P], RTc[N], wf)
                       *rAUfPtr_()[facei]
                      : 0;
                    DT[facei] = DS[facei];
                    continue;
                }
                const bool ownGas = vd[P] < 0.5;
                const label C = ownGas ? P : N;
                const scalar fC =
                    (ownGas ? 1 - wf : wf)*bedPart(aF[C])
                   *voidDist(ownGas ? dCN[facei] : -dCN[facei], aF[C]);
                // The void side is at 0 without gas flow (F.4)
                const scalar gn = (p[N] - p[P])*dc[facei]/max(fC, SMALL);
                const vector gI = inertia ? gI_[facei] : Zero;
                faceVoid
                (
                    eM[C], k[C], muc[C], RTc[C], fC,
                    mag3(gradP[C] - gI, nf[facei], gn - (nf[facei] & gI)),
                    DS[facei], DT[facei], ownGas ? p[N] : p[P]
                );
                continue;
            }
            const vector gI = inertia ? gI_[facei] : Zero;
            const vector g = wf*gradP[P] + (1 - wf)*gradP[N] - gI;
            const scalar hP = (1 - wf)*bedPart(aF[P]);
            const scalar hN = wf*bedPart(aF[N]);
            const scalar gn =
                (dc[facei]*(p[N] - p[P]) + (corr[facei] & (g + gI)))/(hP + hN)
              - (nf[facei] & gI);
            face
            (
                eM[P], k[P], muc[P], eM[N], k[N], muc[N], hP, hN,
                max(p0_ + wf*p[P] + (1 - wf)*p[N], pFloor)
               /mix(RTc[P], RTc[N], wf),
                mag3(g, nf[facei], gn),
                DS[facei], DT[facei]
            );
            if (atSurface)
            {
                const scalar f = layerDist(dCN[facei], aF[P], aF[N]);
                DS[facei] /= f;
                DT[facei] /= f;
            }
        }
    }

    forAll(DfS.boundaryField(), patchi)
    {
        lawPtr = inertia ? inertialDrag_.get() : dragModel_.get();
        const fvPatchScalarField& pB = p.boundaryField()[patchi];
        const fvPatchVectorField& gB = gradP.boundaryField()[patchi];
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        const vectorField& n = nf.boundaryField()[patchi];
        scalarField& DS = DfS.boundaryFieldRef()[patchi];
        scalarField& DT = DfT.boundaryFieldRef()[patchi];

        if (pB.coupled())
        {
            const scalarField pN(pB.patchNeighbourField());
            const scalarField eN(eM_.boundaryField()[patchi].patchNeighbourField());
            const scalarField kN(k_.boundaryField()[patchi].patchNeighbourField());
            const scalarField RTN(RT_.boundaryField()[patchi].patchNeighbourField());
            const scalarField muN(muG_.boundaryField()[patchi].patchNeighbourField());
            const vectorField gN(gB.patchNeighbourField());
            const scalarField& wf = w.boundaryField()[patchi];
            const scalarField& dcB = dc.boundaryField()[patchi];
            const vectorField& cB = corr.boundaryField()[patchi];
            const scalarField vN
            (
                fs ? void_.boundaryField()[patchi].patchNeighbourField()
                   : tmp<scalarField>::New(DS.size(), Zero)
            );
            const scalarField aN
            (
                fs
              ? solid_.alpha().boundaryField()[patchi].patchNeighbourField()
              : tmp<scalarField>::New(DS.size(), scalar(1))
            );
            // Centre to neighbour centre across the cut
            const vectorField dB
            (
                atSurface
              ? vectorField(mesh.boundary()[patchi].delta())
              : vectorField(DS.size(), Zero)
            );
            const vectorField gIB
            (
                inertia
              ? vectorField(gInertia_->boundaryField()[patchi])
              : vectorField()
            );
            forAll(DS, i)
            {
                const label P = fc[i];
                if (fs && (vd[P] > 0.5 || vN[i] > 0.5))
                {
                    if (vd[P] > 0.5 && vN[i] > 0.5)
                    {
                        DS[i] =
                            flow_
                          ? max(p0_ + wf[i]*p[P] + (1 - wf[i])*pN[i], pFloor)
                           /mix(RTc[P], RTN[i], wf[i])
                           *rAUfPtr_().boundaryField()[patchi][i]
                          : 0;
                        DT[i] = DS[i];
                        continue;
                    }
                    const vector gI = inertia ? gIB[i] : Zero;
                    if (vd[P] > 0.5)
                    {
                        // The gas side is across the cut: the neighbour
                        // processor's face takes its mobility; this side
                        // must give the same coefficient
                        const scalar fC =
                            wf[i]*bedPart(aN[i])*voidDist(-dB[i], aN[i]);
                        const scalar gn = (pN[i] - p[P])*dcB[i]/max(fC, SMALL);
                        faceVoid
                        (
                            eN[i], kN[i], muN[i], RTN[i], fC,
                            mag3(gN[i] - gI, n[i], gn - (n[i] & gI)),
                            DS[i], DT[i], p[P]
                        );
                    }
                    else
                    {
                        const scalar fC =
                            (1 - wf[i])*bedPart(aF[P])*voidDist(dB[i], aF[P]);
                        const scalar gn = (pN[i] - p[P])*dcB[i]/max(fC, SMALL);
                        faceVoid
                        (
                            eM[P], k[P], muc[P], RTc[P], fC,
                            mag3(gradP[P] - gI, n[i], gn - (n[i] & gI)),
                            DS[i], DT[i], pN[i]
                        );
                    }
                    continue;
                }
                const vector gI = inertia ? gIB[i] : Zero;
                const vector g = wf[i]*gradP[P] + (1 - wf[i])*gN[i] - gI;
                const scalar hP = (1 - wf[i])*bedPart(aF[P]);
                const scalar hN = wf[i]*bedPart(aN[i]);
                const scalar gn =
                    (dcB[i]*(pN[i] - p[P]) + (cB[i] & (g + gI)))/(hP + hN)
                  - (n[i] & gI);
                face
                (
                    eM[P], k[P], muc[P], eN[i], kN[i], muN[i], hP, hN,
                    max(p0_ + wf[i]*p[P] + (1 - wf[i])*pN[i], pFloor)
                   /mix(RTc[P], RTN[i], wf[i]),
                    mag3(g, n[i], gn),
                    DS[i], DT[i]
                );
                if (atSurface)
                {
                    const scalar f = layerDist(dB[i], aF[P], aN[i]);
                    DS[i] /= f;
                    DT[i] /= f;
                }
            }
        }
        else
        {
            // Pore inertia (WP F.7) on fixed-pressure faces; an inflow
            // (fixed flux) or a wall keeps the Darcy-Ergun law
            const bool inertiaB = inertia && pB.fixesValue();
            if (!inertiaB)
            {
                lawPtr = dragModel_.get();
            }
            const vectorField gIB
            (
                inertiaB
              ? vectorField(gInertia_->boundaryField()[patchi])
              : vectorField(DS.size(), Zero)
            );
            const scalarField gn(pB.snGrad());
            const scalarField& RTB = RT_.boundaryField()[patchi];
            // Closed outlets are walls for the gas too (WP F.4)
            const word& pname = mesh.boundary()[patchi].name();
            const bool shut =
                solid_.isOutlet(pname) && !solid_.outletOpen(pname);
            forAll(DS, i)
            {
                const label P = fc[i];
                if (shut || (fs && vd[P] > 0.5))
                {
                    // Gas flow in the void (WP F.6): rho_g 1/A
                    DS[i] =
                        (!shut && flow_)
                      ? max(p0_ + pB[i], pFloor)/RTB[i]
                       *rAUfPtr_().boundaryField()[patchi][i]
                      : 0;
                    DT[i] = DS[i];
                    continue;
                }
                const scalar hP = bedPart(aF[P]);
                face
                (
                    eM[P], k[P], muc[P], eM[P], k[P], muc[P], hP, 0,
                    max(p0_ + pB[i], pFloor)/RTB[i],
                    mag3(gradP[P] - gIB[i], n[i], gn[i]/hP - (n[i] & gIB[i])),
                    DS[i], DT[i]
                );
            }
        }
    }

    if (const surfaceScalarField* faceOpen = solid_.faceOpenPtr())
    {
        DfS *= *faceOpen;
        DfT *= *faceOpen;
    }
}


void Foam::poreGas::solve(const scalar dt)
{
    checkParallel("before the gas solve");     // WP F.9 (debug)

    const fvMesh& mesh = solid_.mesh();
    volScalarField& p = *pPtr_;
    // R T per cell (WP T.7: from the gas temperature with variableGas)
    const scalarField& RT = RT_.primitiveField();
    const scalarField& muc = muG_.primitiveField();

    const scalarField& phiG = phiG_.primitiveField();
    const tmp<scalarField> tOpen(solid_.cellOpen());
    const scalarField& open = tOpen();

    // Gas storage per cell volume and pressure [kg/(m^3 Pa)]. Cells without
    // gas (inside a body) get 1/RT so the matrix stays regular; they have
    // no mobility, so their p never changes and they hold no mass.
    scalarField S(open*phiG/RT);
    if (kappa_ > 0)
    {
        // WP F.8e: storage that gives the Darcy term the diffusivity kappa
        // in the filled part of each cell
        const scalarField& alpha = solid_.alpha().primitiveField();
        const scalarField& kc = k_.primitiveField();
        forAll(S, celli)
        {
            S[celli] =
                open[celli]*alpha[celli]*(p0_/RT[celli])*kc[celli]
               /(muc[celli]*kappa_);
        }
    }
    forAll(S, celli)
    {
        if (S[celli] <= 0)
        {
            S[celli] = 1/RT[celli];
        }
    }
    const scalarField pOld(p.primitiveField());

    const bool fs = freeSurface_;
    const scalarField& vd = void_.primitiveField();
    // Void cells held at the void pressure (WP F.4); with gas flow in the
    // void (WP F.6) they solve for their own
    const bool fixVoid = fs && !flow_;

    // Gas carried and squeezed by the grains (WP F.3, decision 0128): per
    // cell the gas mass X [kg] that the solid's step would add to the gas
    // stored at the old pressure,
    //   X = (phiG - phiG0) Vo rho_g,P + sum_f rho_g,donor G_f,
    //   G_f = dt phiL_f - dm_f/rhoP (gas volume out across the face),
    // with rho_g at the start of the step. The p0 part and the gauge part
    // are summed apart (round-off of p0). The balance below is then
    //   S Vo/dt (p - pOld) + X/dt + sum(Darcy flux out) = 0.
    scalarField X(p.size(), Zero);
    // The same gas per face, for the heat it carries (WP F.11)
    carriedFlux_ = dimensionedScalar(carriedFlux_.dimensions(), Zero);
    scalarField& carried = carriedFlux_.primitiveFieldRef();
    // WP F.8h (decision 0133): with frictionOnly the grains carry the
    // support ratio lambda = p/P (P the total mean pressure), as Gueugneau
    // et al. (2017) carry p/(rho g h): a cell keeps its lambda when its
    // load changes (p follows P), and material crossing a face brings its
    // lambda, reconstructed to the face to second order and bounded by the
    // two cells' values. The target p = lambda P then diffuses (kappa).
    const bool carryRatio =
        kappa_ > 0 && coupled_ && frictionOnly_ && fs;
    scalarField Pnow;
    if (carryRatio)
    {
        Pnow = max(-tr(solid_.sigma().primitiveField())/3, scalar(0));
        if (Pprev_.size() != Pnow.size())
        {
            Pprev_ = Pnow;
        }
    }
    if (carryRatio && solid_.mesh().time().timeIndex() > 0)
    {
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& dm = solid_.remapMass().primitiveField();
        const scalarField& rhoC = solid_.rho().primitiveField();
        const scalarField& alpha = solid_.alpha().primitiveField();
        auto bulk = [&](const label c)
        {
            return alpha[c] > alphaMin ? rhoC[c]/alpha[c] : rhoP_;
        };
        volScalarField lam
        (
            IOobject
            (
                "supportRatio",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh,
            dimensionedScalar(dimless, Zero),
            fvPatchFieldBase::zeroGradientType()
        );
        scalarField& li = lam.primitiveFieldRef();
        forAll(li, c)
        {
            li[c] =
                Pprev_[c] > 0 ? min(max(pOld[c], scalar(0))/Pprev_[c], scalar(1))
              : (pOld[c] > 0 ? 1 : 0);
        }
        lam.correctBoundaryConditions();
        const volVectorField gLam(fvc::grad(lam));
        const vectorField& gl = gLam.primitiveField();
        const vectorField& C = mesh.C().primitiveField();
        const vectorField& Cf = mesh.Cf().primitiveField();
        // face value from the donor, second order, within the two cells
        auto faceLam = [](scalar ld, scalar lr, const vector& g, const vector& d)
        {
            const scalar lf = ld + (g & d);
            return min(max(lf, min(ld, lr)), max(ld, lr));
        };
        scalarField Fin(X.size(), Zero), FinL(X.size(), Zero);
        forAll(own, facei)
        {
            const scalar m = dm[facei];
            if (m == 0)
            {
                continue;
            }
            const label d = m > 0 ? own[facei] : nei[facei];
            const label r = m > 0 ? nei[facei] : own[facei];
            const scalar F = mag(m)/bulk(d);
            Fin[r] += F;
            FinL[r] += F*faceLam(li[d], li[r], gl[d], Cf[facei] - C[d]);
        }
        forAll(mesh.boundary(), patchi)
        {
            if (!mesh.boundary()[patchi].coupled())
            {
                continue;
            }
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const scalarField& pdm =
                solid_.remapMass().boundaryField()[patchi];
            const scalarField lN
            (
                lam.boundaryField()[patchi].patchNeighbourField()
            );
            const vectorField gN
            (
                gLam.boundaryField()[patchi].patchNeighbourField()
            );
            const vectorField CN
            (
                mesh.C().boundaryField()[patchi].patchNeighbourField()
            );
            const vectorField& Cfp = mesh.Cf().boundaryField()[patchi];
            const scalarField rN
            (
                solid_.rho().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField aN
            (
                solid_.alpha().boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                if (pdm[i] < 0)
                {
                    const label r = fc[i];
                    const scalar F =
                        -pdm[i]/(aN[i] > alphaMin ? rN[i]/aN[i] : rhoP_);
                    Fin[r] += F;
                    FinL[r] += F*faceLam(lN[i], li[r], gN[i], Cfp[i] - CN[i]);
                }
            }
        }
        const scalarField& Vc = mesh.V().field();
        forAll(X, r)
        {
            scalar l = li[r];
            if (Fin[r] > 0)
            {
                const scalar Vf = max(alpha[r], alphaMin)*Vc[r];
                const scalar w = min(Fin[r]/Vf, scalar(1));
                l = w*FinL[r]/Fin[r] + (1 - w)*li[r];
            }
            const scalar target = (vd[r] > 0.5 ? 0 : l*Pnow[r]);
            X[r] = -S[r]*Vc[r]*(target - pOld[r]);
        }
    }
    else if (kappa_ > 0 && coupled_ && solid_.mesh().time().timeIndex() > 0)
    {
        // WP F.8e: the material crossing a face (its bulk volume, mass over
        // the donor's bulk density) brings the donor's pressure into the
        // receiving cell; the cell it leaves keeps its own (upwind
        // advection, non-conservative as dp/dt + u.grad p)
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& dm = solid_.remapMass().primitiveField();
        const scalarField& rhoC = solid_.rho().primitiveField();
        const scalarField& alpha = solid_.alpha().primitiveField();
        auto bulk = [&](const label c)
        {
            return alpha[c] > alphaMin ? rhoC[c]/alpha[c] : rhoP_;
        };
        scalarField Fin(X.size(), Zero), FinP(X.size(), Zero);
        forAll(own, facei)
        {
            const scalar m = dm[facei];
            if (m == 0)
            {
                continue;
            }
            const label d = m > 0 ? own[facei] : nei[facei];
            const label r = m > 0 ? nei[facei] : own[facei];
            const scalar F = mag(m)/bulk(d);
            Fin[r] += F;
            FinP[r] += F*pOld[d];
        }
        forAll(mesh.boundary(), patchi)
        {
            if (!mesh.boundary()[patchi].coupled())
            {
                continue;
            }
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const scalarField& pdm =
                solid_.remapMass().boundaryField()[patchi];
            const scalarField pN
            (
                p.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField rN
            (
                solid_.rho().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField aN
            (
                solid_.alpha().boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                // Material coming in from the neighbour processor
                if (pdm[i] < 0)
                {
                    const label r = fc[i];
                    const scalar F =
                        -pdm[i]/(aN[i] > alphaMin ? rN[i]/aN[i] : rhoP_);
                    Fin[r] += F;
                    FinP[r] += F*pN[i];
                }
            }
        }
        // Convex mix of the cell's own pressure and the incoming ones by
        // volume, so that the advected p stays bounded however much comes
        // in (WP F.8g: fast flows into nearly empty cells)
        const scalarField& Vc = mesh.V().field();
        forAll(X, r)
        {
            if (Fin[r] > 0)
            {
                const scalar Vf = max(alpha[r], alphaMin)*Vc[r];
                const scalar w = min(Fin[r]/Vf, scalar(1));
                const scalar target = w*FinP[r]/Fin[r] + (1 - w)*pOld[r];
                X[r] = -S[r]*Vc[r]*(target - pOld[r]);
            }
        }
    }
    else if (coupled_ && solid_.mesh().time().timeIndex() > 0)
    {
        const scalarField Vo(open*mesh.V().field());
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& phiL = solid_.phiL().primitiveField();
        const scalarField& dm = solid_.remapMass().primitiveField();

        scalarField vol((phiG - phiG0_)*Vo);    // p0 part, volumes
        scalarField gauge(vol*pOld);            // gauge part, volume x Pa
        // A face between a gas cell and a void cell (WP F.4) is open to
        // the void: the surface moving does not squeeze the gas, only the
        // grains crossing it displace their volume of gas (out of the void
        // when they leave the cell, into it when they come in)
        // With gas flow in the void (WP F.6) the gas there moves by its
        // own velocity: on faces of void cells only the grains crossing
        // displace gas
        // With surfaceCarry (WP F.8, decision 0133) the surface's own
        // motion carries gas too (the default since WP F.11, decision
        // 0176): the part of a cell that the material
        // leaves fills with gas from the void across the surface face, and
        // material rising into a cell pushes the gas there into the void,
        // without a pressure drop through the grains. Only faces between
        // two void cells (gas flow there moves by its own velocity) keep
        // the grains-only rule.
        auto surfaceFace = [&](const bool vA, const bool vB)
        {
            if (surfaceCarry_)
            {
                return fs && flow_ && vA && vB;
            }
            return fs && (flow_ ? (vA || vB) : vA != vB);
        };
        forAll(own, facei)
        {
            const scalar G =
                surfaceFace(vd[own[facei]] > 0.5, vd[nei[facei]] > 0.5)
              ? -dm[facei]/rhoP_
              : dt*phiL[facei] - dm[facei]/rhoP_;
            const scalar pd = G > 0 ? pOld[own[facei]] : pOld[nei[facei]];
            // WP T.7: the gas crosses at the donor's density; each side's
            // share is divided by its own R T below, so scale by R T over
            // the donor's (exactly 1 at a uniform temperature)
            const label dn = G > 0 ? own[facei] : nei[facei];
            const scalar GO = G*(RT[own[facei]]/RT[dn]);
            const scalar GN = G*(RT[nei[facei]]/RT[dn]);
            vol[own[facei]] += GO;
            vol[nei[facei]] -= GN;
            gauge[own[facei]] += GO*pd;
            gauge[nei[facei]] -= GN*pd;
            carried[facei] = G*(p0_ + pd)/RT[dn]/dt;
        }
        forAll(mesh.boundary(), patchi)
        {
            if (!mesh.boundary()[patchi].coupled())
            {
                // Non-coupled boundaries: no mixture volume crosses them in
                // the remap of full cells. With a free surface (WP F.4) the
                // Lagrangian volume counts every face: gas leaves with the
                // material through outlets at the cell's pressure and comes
                // in through inlets (or open faces) at the boundary's
                if (!fs)
                {
                    continue;
                }
                // Only faces open to the gas outside carry it: open outlets
                // and inlets, and fixedValue patches of p. On the others
                // (walls) the material that pulls away opens void in the
                // cell, which the cell's gas fills: no gas crosses them.
                const word& pname = mesh.boundary()[patchi].name();
                const bool open =
                    solid_.isOutlet(pname)
                  ? solid_.outletOpen(pname)
                  : (
                        solid_.inletOpen(pname)
                     || p.boundaryField()[patchi].fixesValue()
                    );
                if (!open)
                {
                    continue;
                }
                const labelUList& fc = mesh.boundary()[patchi].faceCells();
                const scalarField& pPhi = solid_.phiL().boundaryField()[patchi];
                const scalarField& pdm =
                    solid_.remapMass().boundaryField()[patchi];
                const scalarField& pB = p.boundaryField()[patchi];
                scalarField& pCarried =
                    carriedFlux_.boundaryFieldRef()[patchi];
                forAll(fc, i)
                {
                    const scalar G =
                        (flow_ && vd[fc[i]] > 0.5)
                      ? -pdm[i]/rhoP_
                      : dt*pPhi[i] - pdm[i]/rhoP_;
                    if (G == 0)
                    {
                        continue;
                    }
                    const scalar pd = G > 0 ? pOld[fc[i]] : pB[i];
                    // Donor R T: the cell's out, the boundary's in (WP T.7)
                    const scalar RTd =
                        G > 0 ? RT[fc[i]] : RT_.boundaryField()[patchi][i];
                    const scalar GC = G*(RT[fc[i]]/RTd);
                    vol[fc[i]] += GC;
                    gauge[fc[i]] += GC*pd;
                    pCarried[i] = G*(p0_ + pd)/RTd/dt;
                }
                continue;
            }
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const scalarField& pPhi = solid_.phiL().boundaryField()[patchi];
            const scalarField& pdm =
                solid_.remapMass().boundaryField()[patchi];
            const scalarField pN
            (
                p.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField vN
            (
                fs ? void_.boundaryField()[patchi].patchNeighbourField()
                   : tmp<scalarField>::New(fc.size(), Zero)
            );
            const scalarField RTN
            (
                RT_.boundaryField()[patchi].patchNeighbourField()
            );
            scalarField& pCarried = carriedFlux_.boundaryFieldRef()[patchi];
            forAll(fc, i)
            {
                const scalar G =
                    surfaceFace(vd[fc[i]] > 0.5, vN[i] > 0.5)
                  ? -pdm[i]/rhoP_
                  : dt*pPhi[i] - pdm[i]/rhoP_;
                const scalar pd = G > 0 ? pOld[fc[i]] : pN[i];
                const scalar RTd = G > 0 ? RT[fc[i]] : RTN[i];
                const scalar GC = G*(RT[fc[i]]/RTd);
                vol[fc[i]] += GC;
                gauge[fc[i]] += GC*pd;
                pCarried[i] = G*(p0_ + pd)/RTd/dt;
            }
        }

        // WP F.11 (decision 0176): in a cell at the surface only the strain
        // of the material itself moves gas through the pores. The rest of
        // the cell's balance is void that opens or closes: it exchanges its
        // gas with the void cells beside it, whatever velocity the solid
        // gave the face between them (0 beside a trace of grains at rest)
        if (surfaceCarry_ && fs && solid_.strainVolume().size() == vol.size())
        {
            const scalarField& strain = solid_.strainVolume();
            const scalarField& aS = mesh.magSf().primitiveField();
            scalarField area(vol.size(), Zero);     // towards void cells
            forAll(own, facei)
            {
                const label P = own[facei], N = nei[facei];
                if (vd[P] < 0.5 && vd[N] > 0.5) area[P] += aS[facei];
                if (vd[N] < 0.5 && vd[P] > 0.5) area[N] += aS[facei];
            }
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& pp = mesh.boundary()[patchi];
                if (!pp.coupled())
                {
                    continue;
                }
                const scalarField vN
                (
                    void_.boundaryField()[patchi].patchNeighbourField()
                );
                forAll(pp, i)
                {
                    const label c = pp.faceCells()[i];
                    if (vd[c] < 0.5 && vN[i] > 0.5) area[c] += pp.magSf()[i];
                }
            }
            // Volume to take in per face area; 0 away from the surface
            volScalarField open
            (
                IOobject
                (
                    "voidGrowth",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                mesh,
                dimensionedScalar(dimLength, Zero),
                fvPatchFieldBase::calculatedType()
            );
            forAll(area, c)
            {
                if (area[c] > 0 && phiG[c] > 0)
                {
                    open[c] = (vol[c] - strain[c])/area[c];
                }
            }
            open.correctBoundaryConditions();
            // Volume G out of cell c, into c from a neighbour at pressure
            // pN and R T RTn (the donor's density, as above); returns the
            // mass flux out of c
            auto cross =
                [&]
                (
                    const label c, const scalar G,
                    const scalar pN, const scalar RTn
                )
            {
                const scalar RTd = G > 0 ? RT[c] : RTn;
                const scalar pd = G > 0 ? pOld[c] : pN;
                const scalar GC = G*(RT[c]/RTd);
                vol[c] += GC;
                gauge[c] += GC*pd;
                return G*(p0_ + pd)/RTd/dt;     // mass out of c [kg/s]
            };
            forAll(own, facei)
            {
                const label P = own[facei], N = nei[facei];
                if ((vd[P] > 0.5) == (vd[N] > 0.5))
                {
                    continue;
                }
                const scalar G =
                    aS[facei]*(vd[P] < 0.5 ? -open[P] : open[N]);
                carried[facei] += cross(P, G, pOld[N], RT[N]);
                cross(N, -G, pOld[P], RT[P]);
            }
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& pp = mesh.boundary()[patchi];
                if (!pp.coupled())
                {
                    continue;
                }
                const scalarField vN
                (
                    void_.boundaryField()[patchi].patchNeighbourField()
                );
                const scalarField oN
                (
                    open.boundaryField()[patchi].patchNeighbourField()
                );
                const scalarField pN
                (
                    p.boundaryField()[patchi].patchNeighbourField()
                );
                const scalarField RTN
                (
                    RT_.boundaryField()[patchi].patchNeighbourField()
                );
                scalarField& pCarried =
                    carriedFlux_.boundaryFieldRef()[patchi];
                forAll(pp, i)
                {
                    const label c = pp.faceCells()[i];
                    if ((vd[c] > 0.5) == (vN[i] > 0.5))
                    {
                        continue;
                    }
                    pCarried[i] += cross
                    (
                        c,
                        pp.magSf()[i]*(vd[c] < 0.5 ? -open[c] : oN[i]),
                        pN[i],
                        RTN[i]
                    );
                }
            }
        }

        forAll(X, celli)
        {
            X[celli] = (p0_*vol[celli] + gauge[celli])/RT[celli];
        }
    }
    if (kappa_ > 0 && coupled_ && mesh.time().timeIndex() > 0)
    {
        // The advected pressure of these options holds no gas balance; the
        // grains still carry the gas between them, and its heat with it
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& phiL = solid_.phiL().primitiveField();
        const scalarField& dm = solid_.remapMass().primitiveField();
        forAll(own, facei)
        {
            const scalar G = dt*phiL[facei] - dm[facei]/rhoP_;
            const label dn = G > 0 ? own[facei] : nei[facei];
            carried[facei] = G*(p0_ + pOld[dn])/RT[dn]/dt;
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled())
            {
                continue;
            }
            const scalarField& pPhi = solid_.phiL().boundaryField()[patchi];
            const scalarField& pdm =
                solid_.remapMass().boundaryField()[patchi];
            const scalarField pN
            (
                p.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField RTN
            (
                RT_.boundaryField()[patchi].patchNeighbourField()
            );
            scalarField& pCarried = carriedFlux_.boundaryFieldRef()[patchi];
            forAll(pp, i)
            {
                const label c = pp.faceCells()[i];
                const scalar G = dt*pPhi[i] - pdm[i]/rhoP_;
                pCarried[i] =
                    G > 0
                  ? G*(p0_ + pOld[c])/RT[c]/dt
                  : G*(p0_ + pN[i])/RTN[i]/dt;
            }
        }
    }

    // Void cells hold the void pressure (WP F.4); a cell that has just
    // become void gives its gas to the atmosphere (counted below). After
    // the carried gas, which takes the old pressure on both sides of every
    // face (processor faces too)
    if (fixVoid)
    {
        scalarField& pc = p.primitiveFieldRef();
        forAll(pc, celli)
        {
            if (vd[celli] > 0.5)
            {
                pc[celli] = 0;
            }
        }
        p.correctBoundaryConditions();
    }

    // Cells without open space (decision 0175): ghosts of the gas beside
    // them, not unknowns
    const bool covered = solid_.faceOpenPtr();

    // First guess (WP F.3): the pressure extrapolated linearly from the
    // last two steps, so a smooth evolution needs fewer iterations. The
    // converged result does not depend on it beyond pTolerance.
    if (dtOld_ > 0 && pOldOld_.size() == pOld.size())
    {
        p.primitiveFieldRef() += (pOld - pOldOld_)*(dt/dtOld_);
        if (fixVoid)
        {
            scalarField& pc = p.primitiveFieldRef();
            forAll(pc, celli)
            {
                if (vd[celli] > 0.5)
                {
                    pc[celli] = 0;
                }
            }
        }
        p.correctBoundaryConditions();
    }
    pOldOld_ = pOld;
    dtOld_ = dt;

    volScalarField::Internal SdtV
    (
        IOobject("gasStorage", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity/dimPressure/dimTime, Zero)
    );
    SdtV.field() = S/dt;

    const dimensionSet dimD(dimDensity*dimArea/dimPressure/dimTime);
    surfaceScalarField DfS
    (
        IOobject("gasDiffusivity", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimD, Zero)
    );
    surfaceScalarField DfT
    (
        IOobject("gasDiffusivityTangent", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimD, Zero)
    );

    tmp<fv::laplacianScheme<scalar, scalar>> tLap;
    {
        IStringStream is(laplacian_);
        tLap = fv::laplacianScheme<scalar, scalar>::New(mesh, is);
    }

    label outer = 0;
    scalar change = GREAT, prevChange = GREAT, errorEst = GREAT;
    label nNewton = 0;
    label nInner = 0;
    label nOuterAll = 0;

    // Gas flow in the void (WP F.6): momentum predictor, then nCorr
    // pressure solves (PISO), each with H/A of the latest velocity
    if (flow_)
    {
        predictMomentum(dt, pOld);
    }
    const label nCorr = flow_ ? max(nCorr_, label(1)) : 1;
    mirrorCovered();

    // Pore gas momentum (WP F.7): the old relative fluxes of this step
    startInertia(dt);

    for (label corr = 0; corr < nCorr; ++corr)
    {
    if (flow_)
    {
        flowFluxes();
    }
    outer = 0;
    change = GREAT;
    prevChange = GREAT;
    errorEst = GREAT;

    // Anderson history
    DynamicList<scalarField> dF, dG;
    scalarField fPrev, gPrev;
    bool lastNewton = false;
    scalarField delta(p.size(), Zero);

    for (outer = 0; outer < nOuter_; ++outer)
    {
        // Face coefficients at the current pressure gradient (Ergun's
        // inertial term through the slip) and gas density
        faceCoefficients
        (
            fv::gaussGrad<scalar>(mesh).calcGrad(p, "grad(p)"),
            DfS,
            DfT
        );

        // Inflow: the gradient that carries rho_g0 U in through the face
        // (a fixed mass flux, so it adds nothing to the Newton matrix)
        forAllConstIters(inflow_, iter)
        {
            const label patchi = mesh.boundaryMesh().findPatchID(iter.key());
            auto& pB = refCast<fixedGradientFvPatchScalarField>
            (
                p.boundaryFieldRef()[patchi]
            );
            const scalarField& D = DfS.boundaryField()[patchi];
            scalarField& g = pB.gradient();
            const scalar Uin = iter.val()->value(mesh.time().value());
            // WP T.7: U is the volume flux at p0 and the inflow's gas
            // temperature (rho_g0 = p0/(R T) of the patch)
            const scalarField& RTB = RT_.boundaryField()[patchi];
            // D holds the open part of a face that a wall cuts, so the
            // gradient needs it too: gas comes in through the open part only
            const surfaceScalarField* faceOpen = solid_.faceOpenPtr();
            forAll(g, i)
            {
                const scalar fo =
                    faceOpen ? faceOpen->boundaryField()[patchi][i] : 1;
                g[i] = D[i] > 0 ? fo*(p0_/RTB[i])*Uin/D[i] : 0;
            }
            pB.evaluate();
        }

        // Mass balance with the flux law at the current p: its residual
        fvScalarMatrix eqnS
        (
            fvm::Sp(SdtV, p)
          - tLap.ref().fvmLaplacian(DfS, p)
        );
        eqnS.source() += SdtV.field()*mesh.V().field()*pOld - X/dt;
        if (flow_)
        {
            // Gas carried by H/A through faces of void cells (WP F.6)
            eqnS.source() -=
                fvc::surfaceIntegrate(mHbyAPtr_())().primitiveField()
               *mesh.V().field();
        }
        if (poreInertia_)
        {
            // Gas carried by the old pore-gas momentum (WP F.7)
            inertiaFlux(DfS);
            eqnS.source() -=
                fvc::surfaceIntegrate(mInertia_())().primitiveField()
               *mesh.V().field();
        }

        if (outer > 0 && errorEst <= pTol_)
        {
            massFlux_ = eqnS.flux();
            break;
        }
        // Residual b - A p. (fvMatrix::residual() adds the processor-face
        // terms a second time on top of the interface update, so it is
        // assembled here as fvMatrix::solve does: boundary diagonal and
        // the sources of the non-coupled patches only.)
        scalarField r;
        {
            scalarField src(eqnS.source());
            scalarField bDiag(p.size(), Zero);
            forAll(eqnS.internalCoeffs(), patchi)
            {
                const labelUList& fc = eqnS.lduAddr().patchAddr(patchi);
                const scalarField& ic = eqnS.internalCoeffs()[patchi];
                forAll(fc, i)
                {
                    bDiag[fc[i]] += ic[i];
                }
                if (!p.boundaryField()[patchi].coupled())
                {
                    const scalarField& bc = eqnS.boundaryCoeffs()[patchi];
                    forAll(fc, i)
                    {
                        src[fc[i]] += bc[i];
                    }
                }
            }
            src -= bDiag*p.primitiveField();
            r = eqnS.lduMatrix::residual
            (
                p.primitiveField(),
                src,
                eqnS.boundaryCoeffs(),
                p.boundaryField().scalarInterfaces(),
                0
            );
        }
        if (covered)
        {
            forAll(r, celli)
            {
                if (open[celli] < eulerianSolid::coveredOpen)
                {
                    r[celli] = 0;
                }
            }
        }
        if (fixVoid)
        {
            // Void cells are fixed (WP F.4)
            forAll(r, celli)
            {
                if (vd[celli] > 0.5)
                {
                    r[celli] = 0;
                }
            }
        }

        // Matrix for the correction: Newton (tangent mobility) once the
        // corrections shrink; Picard (secant mobility, the flux law
        // itself) on the first iteration and whenever the last
        // correction grew. Newton alone can overshoot from a far start
        // (Ergun's q ~ sqrt(|grad p|)), Picard alone converges slowly.
        const bool newton = outer > 0 && change < prevChange;
        if (newton)
        {
            ++nNewton;
        }
        fvScalarMatrix eqnT
        (
            fvm::Sp(SdtV, p)
          - tLap.ref().fvmLaplacian(newton ? DfT : DfS, p)
        );
        if (fixVoid)
        {
            // Void cells are fixed (WP F.4): no coupling to them, so their
            // correction is zero and a gas cell beside one sees it as a
            // fixed pressure (its face coefficient stays on its diagonal);
            // the matrix stays symmetric, across processors too
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            scalarField& up = eqnT.upper();
            forAll(up, facei)
            {
                if (vd[own[facei]] > 0.5 || vd[nei[facei]] > 0.5)
                {
                    up[facei] = 0;
                }
            }
            forAll(mesh.boundary(), patchi)
            {
                if (!p.boundaryField()[patchi].coupled())
                {
                    continue;
                }
                const scalarField vN
                (
                    void_.boundaryField()[patchi].patchNeighbourField()
                );
                const labelUList& fc = mesh.boundary()[patchi].faceCells();
                scalarField& bc = eqnT.boundaryCoeffs()[patchi];
                forAll(fc, i)
                {
                    if (vd[fc[i]] > 0.5 || vN[i] > 0.5)
                    {
                        bc[i] = 0;
                    }
                }
            }
        }
        {
            scalarField saveDiag(eqnT.diag());
            // Boundary contributions to the diagonal, as fvMatrix::solve
            scalarField& diag = eqnT.diag();
            forAll(eqnT.internalCoeffs(), patchi)
            {
                const labelUList& fc = eqnT.lduAddr().patchAddr(patchi);
                const scalarField& ic = eqnT.internalCoeffs()[patchi];
                forAll(fc, i)
                {
                    diag[fc[i]] += ic[i];
                }
            }

            delta = Zero;
            const SolverPerformance<scalar> perf =
                lduMatrix::solver::New
                (
                    p.name() + "Correction",
                    eqnT,
                    eqnT.boundaryCoeffs(),
                    eqnT.internalCoeffs(),
                    p.boundaryField().scalarInterfaces(),
                    solverDict_
                )->solve(delta, r);
            nInner += perf.nIterations();

            eqnT.diag() = saveDiag;
        }

        prevChange = change;
        change = gMax(mag(delta)());

        // Error left after this correction (WP F.3): the next correction,
        // estimated from the contraction of the last two when they shrink
        // fast (linear convergence of the lagged gas density); without
        // that estimate, the correction itself
        {
            const scalar rate = outer > 0 ? change/prevChange : 1;
            errorEst = rate < 0.1 ? rate*change : change;
        }

        // Anderson acceleration (depth nAnderson) of the fixed-point map
        // p -> p + delta: p_new = g_k - dG gamma, gamma minimising
        // |f_k - dF gamma| with f = delta, g = p + delta. A combination
        // with weights summing to one keeps the gas mass of the iterates.
        // History restarts when the matrix changes kind (Picard/Newton).
        scalarField g(p.primitiveField() + delta);
        if (nAnderson_ > 0)
        {
            if (newton != lastNewton || outer == 0)
            {
                dF.clear();
                dG.clear();
            }
            else
            {
                dF.append(scalarField(delta - fPrev));
                dG.append(scalarField(g - gPrev));
                if (dF.size() > nAnderson_)
                {
                    dF.remove(0);
                    dG.remove(0);
                }
            }
            fPrev = delta;
            gPrev = g;
            lastNewton = newton;

            const label m = dF.size();
            if (m > 0)
            {
                // Normal equations H gamma = b, all processors
                scalarSquareMatrix H(m, Zero);
                scalarField b(m, Zero);
                for (label i = 0; i < m; ++i)
                {
                    for (label j = 0; j <= i; ++j)
                    {
                        H(i, j) = H(j, i) = sum(dF[i]*dF[j]);
                    }
                    b[i] = sum(dF[i]*delta);
                }
                {
                    scalarList flat(m*m);
                    for (label i = 0; i < m; ++i)
                    {
                        for (label j = 0; j < m; ++j) flat[i*m + j] = H(i, j);
                    }
                    Pstream::listCombineReduce(flat, plusEqOp<scalar>());
                    for (label i = 0; i < m; ++i)
                    {
                        for (label j = 0; j < m; ++j) H(i, j) = flat[i*m + j];
                    }
                }
                Pstream::listCombineReduce(b, plusEqOp<scalar>());
                for (label i = 0; i < m; ++i)
                {
                    H(i, i) *= 1 + 1e-10;
                }
                // Gaussian elimination with partial pivoting (m <= 10)
                scalarField gamma(b);
                bool ok = true;
                for (label c = 0; c < m && ok; ++c)
                {
                    label piv = c;
                    for (label r = c + 1; r < m; ++r)
                    {
                        if (mag(H(r, c)) > mag(H(piv, c))) piv = r;
                    }
                    if (mag(H(piv, c)) < VSMALL) { ok = false; break; }
                    if (piv != c)
                    {
                        for (label j = 0; j < m; ++j) std::swap(H(c, j), H(piv, j));
                        std::swap(gamma[c], gamma[piv]);
                    }
                    for (label r = c + 1; r < m; ++r)
                    {
                        const scalar f = H(r, c)/H(c, c);
                        for (label j = c; j < m; ++j) H(r, j) -= f*H(c, j);
                        gamma[r] -= f*gamma[c];
                    }
                }
                if (ok)
                {
                    for (label c = m - 1; c >= 0; --c)
                    {
                        for (label j = c + 1; j < m; ++j) gamma[c] -= H(c, j)*gamma[j];
                        gamma[c] /= H(c, c);
                    }
                    for (label i = 0; i < m; ++i)
                    {
                        g -= gamma[i]*dG[i];
                    }
                }
            }
        }

        p.primitiveFieldRef() = g;
        p.correctBoundaryConditions();
        mirrorCovered();
    }

    if (outer == nOuter_)
    {
        // Not converged: flux of the last state for the bookkeeping
        fvScalarMatrix eqnS
        (
            fvm::Sp(SdtV, p)
          - tLap.ref().fvmLaplacian(DfS, p)
        );
        massFlux_ = eqnS.flux();
    }
    nOuterAll += outer;

    if (poreInertia_)
    {
        // The old pore-gas momentum's part (WP F.7)
        massFlux_ += mInertia_();
    }
    if (flow_)
    {
        // Total gas mass flux: the pressure part and H/A (WP F.6)
        massFlux_ += mHbyAPtr_();
        if (corr < nCorr - 1)
        {
            correctVelocity();
        }
    }
    }   // pressure corrections (WP F.6)

    // Conservative finish: the new pressure from the old one and the face
    // fluxes of the converged state, so the gas mass changes by exactly
    // the boundary fluxes (to round-off) whatever is left of the
    // iteration (at most the residual, a fraction of pTolerance)
    {
        const scalarField netOut
        (
            fvc::surfaceIntegrate(massFlux_)().primitiveField()
        );
        scalarField& pc = p.primitiveFieldRef();
        scalar fromVoid = 0;
        forAll(pc, celli)
        {
            if (fixVoid && vd[celli] > 0.5)
            {
                // Void at the void pressure (WP F.4): the atmosphere gives
                // what its balance lacks
                pc[celli] = 0;
                fromVoid +=
                    dt*mesh.V()[celli]
                   *(SdtV[celli]*(0 - pOld[celli]) + netOut[celli])
                  + X[celli];
                continue;
            }
            pc[celli] =
                pOld[celli]
              - (netOut[celli] + X[celli]/(dt*mesh.V()[celli]))/SdtV[celli];
        }
        p.correctBoundaryConditions();
        mirrorCovered();
        if (fixVoid)
        {
            fromVoid = returnReduce(fromVoid, sumOp<scalar>());
            voidIn_ += fromVoid;
            netIn_ += fromVoid;
        }
    }

    // Gas that came in through the (non-coupled) boundaries
    scalar in = 0;
    forAll(massFlux_.boundaryField(), patchi)
    {
        if (!massFlux_.boundaryField()[patchi].coupled())
        {
            in -=
                sum(massFlux_.boundaryField()[patchi])
              + sum(carriedFlux_.boundaryField()[patchi]);
        }
    }
    netIn_ += returnReduce(in, sumOp<scalar>())*dt;
    if (carryRatio)
    {
        Pprev_ = Pnow;
    }
    correctFacePressure();

    // Superficial flux q = massFlux / (rho_g |Sf|), reconstructed to cells
    {
        const dimensionedScalar dp0(dimPressure, p0_);
        surfaceScalarField volFlux
        (
            massFlux_/((fvc::interpolate(p) + dp0)/faceMean(RT_))
        );
        qGas_ = fvc::reconstruct(volFlux);
        qGas_.correctBoundaryConditions();
    }
    endInertia(dt);     // WP F.7
    if (flow_)
    {
        correctVelocity();
    }
    checkParallel("after the gas solve");      // WP F.9 (debug)
    checkLift();                                // decision 0135

    const label oldPrecision = Info().precision(16);
    if (fixVoid)
    {
        Info<< "Pore gas void: " << gSum(vd) << " cells, from the void "
            << voidIn_ << " kg" << nl;
    }
    if (flow_)
    {
        const volVectorField& Ug = *UgPtr_;
        scalar uMax = 0;
        forAll(vd, celli)
        {
            if (vd[celli] > 0.5)
            {
                uMax = max(uMax, mag(Ug[celli]));
            }
        }
        Info<< "Gas flow: " << nCorr << " corrections, largest |Ug| in the "
            << "void " << returnReduce(uMax, maxOp<scalar>()) << " m/s" << nl;
    }
    Info<< "Pore gas: " << (flow_ ? nOuterAll : outer) << " solves (" << nNewton << " Newton, "
        << nInner << " iterations), change " << change
        << " Pa, mass " << gasMass() << " kg, net in " << netIn_ << " kg"
        << nl;
    Info().precision(oldPrecision);

    if (outer == nOuter_)
    {
        WarningInFunction
            << "pore pressure not converged in " << nOuter_
            << " iterations (last change " << change << " Pa)" << endl;
    }
}


void Foam::poreGas::mirrorCovered()
{
    if (!solid_.faceOpenPtr())
    {
        return;
    }
    const fvMesh& mesh = solid_.mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const tmp<scalarField> tOpen(solid_.cellOpen());
    const scalarField& open = tOpen();
    const scalarField& vd = void_.primitiveField();
    volScalarField& p = *pPtr_;
    scalarField& pc = p.primitiveFieldRef();

    auto covered = [&](const label c)
    {
        return open[c] < eulerianSolid::coveredOpen;
    };
    // Cells that give their pressure: open, and not held at the void
    // pressure (without gas flow the void has no gradient to feel, and a
    // thin wall between the bed and the void must mirror the bed)
    auto gives = [&](const label c)
    {
        return !covered(c) && !(freeSurface_ && !flow_ && vd[c] > 0.5);
    };

    scalarField sum(pc.size(), Zero), n(pc.size(), Zero);
    forAll(own, facei)
    {
        const label P = own[facei], N = nei[facei];
        if (covered(P) && gives(N))
        {
            sum[P] += pc[N];
            n[P] += 1;
        }
        else if (covered(N) && gives(P))
        {
            sum[N] += pc[P];
            n[N] += 1;
        }
    }

    // Neighbours on other processors; GREAT marks one that gives nothing
    scalarField give(pc.size());
    forAll(give, celli)
    {
        give[celli] = gives(celli) ? pc[celli] : GREAT;
    }
    scalarField giveN;
    syncTools::swapBoundaryCellList(mesh, give, giveN);
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled())
        {
            continue;
        }
        const labelUList& fc = pp.faceCells();
        const label start = pp.start() - mesh.nInternalFaces();
        forAll(fc, i)
        {
            const scalar g = giveN[start + i];
            if (covered(fc[i]) && g < 0.5*GREAT)
            {
                sum[fc[i]] += g;
                n[fc[i]] += 1;
            }
        }
    }

    forAll(pc, celli)
    {
        if (covered(celli))
        {
            pc[celli] = n[celli] > 0 ? sum[celli]/n[celli] : 0;
        }
    }
    p.correctBoundaryConditions();
}


void Foam::poreGas::correctFacePressure()
{
    // Linear between cells (F.3); the void pressure, 0 gauge, on faces
    // between material and void (WP F.4). At a partly filled cell the
    // pressure falls over its material only, not over its void: the face
    // takes the value that carries one flux through both sides (WP F.11)
    pf_ = fvc::interpolate(*pPtr_);
    if (!freeSurface_)
    {
        return;
    }
    const fvMesh& mesh = solid_.mesh();
    const surfaceScalarField& w = mesh.weights();
    const scalarField& aF = solid_.alpha().primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& vd = void_.primitiveField();
    scalarField& pfi = pf_.primitiveFieldRef();
    const scalarField& pc = pPtr_->primitiveField();
    forAll(pfi, facei)
    {
        const bool vO = vd[own[facei]] > 0.5, vN = vd[nei[facei]] > 0.5;
        if (vO || vN)
        {
            // With gas flow (WP F.6) the void cell's pressure
            pfi[facei] =
                !flow_ ? 0
              : (vO && vN) ? pfi[facei]
              : vO ? pc[own[facei]] : pc[nei[facei]];
            continue;
        }
        const scalar bP = bedPart(aF[own[facei]]);
        const scalar bN = bedPart(aF[nei[facei]]);
        if (bP != bN)
        {
            const scalar hP = (1 - w[facei])*bP, hN = w[facei]*bN;
            pfi[facei] =
                (hN*pc[own[facei]] + hP*pc[nei[facei]])/(hP + hN);
        }
    }
    forAll(mesh.boundary(), patchi)
    {
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        scalarField& pp = pf_.boundaryFieldRef()[patchi];
        if (mesh.boundary()[patchi].coupled())
        {
            const scalarField vN
            (
                void_.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField pN
            (
                pPtr_->boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField aN
            (
                solid_.alpha().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField& wb = w.boundaryField()[patchi];
            forAll(fc, i)
            {
                const bool vO = vd[fc[i]] > 0.5, vB = vN[i] > 0.5;
                if (vO || vB)
                {
                    pp[i] =
                        !flow_ ? 0
                      : (vO && vB) ? pp[i]
                      : vO ? pc[fc[i]] : pN[i];
                    continue;
                }
                const scalar bP = bedPart(aF[fc[i]]), bN = bedPart(aN[i]);
                if (bP != bN)
                {
                    const scalar hP = (1 - wb[i])*bP, hN = wb[i]*bN;
                    pp[i] = (hN*pc[fc[i]] + hP*pN[i])/(hP + hN);
                }
            }
        }
    }
}


void Foam::poreGas::writeState() const
{
    // WP F.9 (decision 0141): what a restart needs beyond the written fields
    dictionary state;
    restartParts::setParts(state);
    state.set("netIn", netIn_);
    state.set("voidIn", voidIn_);
    state.set("dtOld", dtOld_);
    state.set("pOldOld", pOldOld_);
    state.set("Pprev", Pprev_);
    state.set("liftSince", liftSince_);
    state.set("liftWarned", liftWarned_);

    const fileName dir(solid_.mesh().time().timePath()/"uniform");
    mkDir(dir);
    OFstream os(dir/"poreGas");
    os.precision(17);
    state.write(os, false);
}


void Foam::poreGas::readState()
{
    const Time& runTime = solid_.mesh().time();
    const fileName f(runTime.timePath()/"uniform"/"poreGas");
    if (!isFile(f))
    {
        return;
    }
    IFstream is(f);
    const dictionary state(is);
    netIn_ = state.get<scalar>("netIn");
    voidIn_ = state.get<scalar>("voidIn");
    if (restartParts::sameParts(state))
    {
        dtOld_ = state.get<scalar>("dtOld");
        pOldOld_ = state.get<scalarField>("pOldOld");
        Pprev_ = state.get<scalarField>("Pprev");
    }
    // else other parts of the mesh (decision 0216): the first step starts
    // without the pressure of the step before the last
    liftSince_ = state.get<scalar>("liftSince");
    liftWarned_ = state.get<bool>("liftWarned");
    Info<< "Pore gas: restart state read from " << runTime.timeName()
        << "/uniform/poreGas" << nl;
}



void Foam::poreGas::setGasTemperature
(
    const volScalarField& Tg,
    const bool rescale
)
{
    // WP T.7 (decision 0136): rho_g = (p0 + p)/(R Tg), mu = mu(Tg)
    varT_ = true;
    volScalarField& p = *pPtr_;
    scalarField& RT = RT_.primitiveFieldRef();
    scalarField& mu = muG_.primitiveFieldRef();
    const scalarField& T = Tg.primitiveField();
    scalarField& pc = p.primitiveFieldRef();
    const scalarField& vd = void_.primitiveField();
    const bool fixVoid = freeSurface_ && !flow_;
    const tmp<scalarField> tOpen(solid_.cellOpen());
    const scalarField& open = tOpen();
    bool changed = false;
    forAll(RT, celli)
    {
        const scalar RTnew = Rair*T[celli];
        if (RTnew == RT[celli])
        {
            continue;
        }
        changed = true;
        // Each cell keeps its gas: (p0 + p)/(R T) unchanged (void cells of
        // a poreGas case stay at the atmosphere's pressure, cells inside a
        // wall or body hold no gas)
        if
        (
            rescale && !(fixVoid && vd[celli] > 0.5)
         && open[celli] >= eulerianSolid::coveredOpen
        )
        {
            const scalar f = RTnew/RT[celli];
            pc[celli] = (p0_ + pc[celli])*f - p0_;
            // The last step's pressure too, so that the first guess of the
            // next solve (extrapolated from the two) holds no jump
            if (pOldOld_.size() == pc.size())
            {
                pOldOld_[celli] = (p0_ + pOldOld_[celli])*f - p0_;
            }
        }
        RT[celli] = RTnew;
        mu[celli] = sutherland(T[celli]);
    }
    forAll(RT_.boundaryField(), patchi)
    {
        fvPatchScalarField& RTB = RT_.boundaryFieldRef()[patchi];
        fvPatchScalarField& muB = muG_.boundaryFieldRef()[patchi];
        if (RTB.coupled())
        {
            continue;
        }
        const fvPatchScalarField& TB = Tg.boundaryField()[patchi];
        forAll(RTB, i)
        {
            RTB[i] = Rair*TB[i];
            muB[i] = sutherland(TB[i]);
        }
    }
    RT_.correctBoundaryConditions();
    muG_.correctBoundaryConditions();
    if (rescale && returnReduce(changed, orOp<bool>()))
    {
        p.correctBoundaryConditions();
        mirrorCovered();
        correctFacePressure();
    }
}

// ************************************************************************* //


Foam::tmp<Foam::surfaceScalarField>
Foam::poreGas::faceMean(const volScalarField& vf) const
{
    // WP T.7: linearInterpolate's internal form is already w (a_P - a_N) + a_N
    tmp<surfaceScalarField> tf(linearInterpolate(vf));
    surfaceScalarField& f = tf.ref();
    const fvMesh& mesh = solid_.mesh();
    const surfaceScalarField& w = mesh.weights();
    forAll(f.boundaryField(), patchi)
    {
        const fvPatchScalarField& pvf = vf.boundaryField()[patchi];
        if (!pvf.coupled())
        {
            continue;
        }
        const scalarField aP(pvf.patchInternalField());
        const scalarField aN(pvf.patchNeighbourField());
        const scalarField& wp = w.boundaryField()[patchi];
        fvsPatchScalarField& fp = f.boundaryFieldRef()[patchi];
        forAll(fp, i)
        {
            fp[i] = wp[i]*(aP[i] - aN[i]) + aN[i];
        }
    }
    return tf;
}
