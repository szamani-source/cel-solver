/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-24, celFoam 2.3.0 of 2026-12-26

    poreGas: gas momentum in the void (WP F.6, decisions 0125, 0131)

    With `model gasFlow;` in constant/gasProperties the void cells (alpha
    below alphaVoid of a freeSurface solid) carry a gas velocity Ug and
    their own pressure. Isothermal ideal gas, low Mach: per step

        rho_o (Ug - Ug_o)/dt + div(m Ug) - Ug div(m) - div(mu grad Ug)
            = -grad p

    (m the gas mass flux of the last step), solved once as a predictor;
    then nCorr pressure solves (PISO): the gas mass balance of poreGas with
    the face flux of the void faces m_f = rho_f (HbyA_f . S_f - rAU_f
    |S_f| snGrad p), so the pressure solve is the same Newton solve as the
    pore gas, with rho_f rAU_f as the face coefficient of the void faces and
    the H/A flux as a source. The time step stays the solid's (the
    pressure is implicit, so the gas sound speed sets no limit). Faces
    between the bed and the void keep the F.4 rule (the pore side's
    mobility over its half distance), now against the void cell's own
    pressure. Cells with grains are not solved for Ug: they hold the grain
    velocity plus the pore flux over phi_g (the void sees them as moving
    walls). The weight of the gas is left out, as in the pore gas (12 Pa/m
    against about 16 kPa/m for the grains). No drag on grains (F.7).
\*---------------------------------------------------------------------------*/

#include "poreGas.H"
#include "Time.H"
#include "fvm.H"
#include "fvc.H"
#include "gaussGrad.H"
#include "laplacianScheme.H"
#include "convectionScheme.H"
#include "constrainHbyA.H"
#include "fixedValueFvPatchFields.H"
#include "zeroGradientFvPatchFields.H"
#include "IStringStream.H"
#include "linear.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::poreGas::initFlow()
{
    const fvMesh& mesh = solid_.mesh();

    if (!freeSurface_)
    {
        FatalIOErrorInFunction(dict_)
            << "model gasFlow needs a freeSurface solid: the gas moves in "
            << "the void cells (alpha below alphaVoid)" << exit(FatalIOError);
    }

    IOobject io
    (
        "Ug",
        mesh.time().timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    );
    if (io.typeHeaderOk<volVectorField>(true))
    {
        UgPtr_.reset(new volVectorField(io, mesh));
    }
    else
    {
        // Default: no slip on walls, zeroGradient where p is fixed (open
        // to the outside), constraint patches as they are
        const volScalarField& p = *pPtr_;
        wordList types
        (
            mesh.boundary().size(),
            fixedValueFvPatchVectorField::typeName
        );
        forAll(types, patchi)
        {
            const word& pt = mesh.boundary()[patchi].type();
            if (polyPatch::constraintType(pt))
            {
                types[patchi] = pt;
            }
            else if (p.boundaryField()[patchi].fixesValue())
            {
                types[patchi] = zeroGradientFvPatchVectorField::typeName;
            }
        }
        io.readOpt(IOobject::NO_READ);
        UgPtr_.reset
        (
            new volVectorField
            (
                io,
                mesh,
                dimensionedVector(dimVelocity, Zero),
                types
            )
        );
    }

    USolverDict_.add("solver", "PBiCGStab");
    USolverDict_.add("preconditioner", "DILU");
    USolverDict_.add("tolerance", 1e-30);
    USolverDict_.add("relTol", 1e-10);
    USolverDict_.add("maxIter", 1000);
    USolverDict_.add("log", 0);
    if (const dictionary* sd = dict_.findDict("USolver"))
    {
        USolverDict_.merge(*sd);
    }

    // Mass flux of the starting velocity through the void faces, for the
    // convection of the first step (a restart starts from Ug)
    {
        const volScalarField& p = *pPtr_;
        const surfaceScalarField rhof
        (
            (linearInterpolate(p) + dimensionedScalar(dimPressure, p0_))
           /faceMean(RT_)
        );
        flowFaceOld_.reset(new surfaceScalarField("gasFlowFaceOld", voidFaces()));
        massFlux_ =
            flowFaceOld_()*rhof*(linearInterpolate(*UgPtr_) & mesh.Sf());
    }

    if (poreInertia_ && dict_.getOrDefault<Switch>("inertiaForce", false))
    {
        gasForce_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    "gasInertiaForce",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedVector(dimForce, Zero)
            )
        );
        Info<< "Gas momentum in the pores (WP F.7): inertia of the pore gas,"
            << " implicit drag " << drag_ << nl;
    }

    Info<< "Gas flow in the void (WP F.6): " << nCorr_
        << " pressure corrections per step, convection " << divUg_
        << ", Ug " << (io.readOpt() == IOobject::MUST_READ ? "read" : "0")
        << nl << endl;
}


Foam::tmp<Foam::surfaceScalarField> Foam::poreGas::voidFaces() const
{
    // 1 on faces of the void flow, else 0. Internal face: both cells void.
    // Coupled patch face: both sides void. Other patch face: the cell void
    // and, for an outlet, open
    const fvMesh& mesh = solid_.mesh();
    const scalarField& vd = void_.primitiveField();
    tmp<surfaceScalarField> tm
    (
        new surfaceScalarField
        (
            IOobject("gasVoidFaces", mesh.time().timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, Zero)
        )
    );
    surfaceScalarField& m = tm.ref();
    scalarField& mi = m.primitiveFieldRef();
    forAll(mi, facei)
    {
        mi[facei] =
            (vd[mesh.owner()[facei]] > 0.5 && vd[mesh.neighbour()[facei]] > 0.5)
          ? 1 : 0;
    }
    forAll(m.boundaryField(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        const labelUList& fc = pp.faceCells();
        scalarField& mb = m.boundaryFieldRef()[patchi];
        if (pp.coupled())
        {
            const scalarField vN
            (
                void_.boundaryField()[patchi].patchNeighbourField()
            );
            forAll(mb, i)
            {
                mb[i] = (vd[fc[i]] > 0.5 && vN[i] > 0.5) ? 1 : 0;
            }
        }
        else
        {
            const word& name = pp.name();
            const bool shut =
                solid_.isOutlet(name) && !solid_.outletOpen(name);
            forAll(mb, i)
            {
                mb[i] = (!shut && vd[fc[i]] > 0.5) ? 1 : 0;
            }
        }
    }
    return tm;
}


void Foam::poreGas::predictMomentum(const scalar dt, const scalarField& pOld)
{
    const fvMesh& mesh = solid_.mesh();
    volVectorField& U = *UgPtr_;
    const volScalarField& p = *pPtr_;
    const scalarField& RT = RT_.primitiveField();      // WP T.7
    const scalarField& vd = void_.primitiveField();

    // Velocities of the cells that are not solved: grain velocity plus
    // the pore flux over phi_g; none inside bodies
    {
        const tmp<scalarField> tOpen(solid_.cellOpen());
        const scalarField& open = tOpen();
        const vectorField& Us = solid_.U().primitiveField();
        const scalarField& phiG = phiG_.primitiveField();
        vectorField& Uc = U.primitiveFieldRef();
        forAll(Uc, celli)
        {
            if (vd[celli] < 0.5)
            {
                Uc[celli] =
                    open[celli] < eulerianSolid::coveredOpen
                  ? vector::zero
                  : Us[celli] + qGas_[celli]/max(phiG[celli], SMALL);
            }
        }
        U.correctBoundaryConditions();
    }
    const vectorField U0(U.primitiveField());

    // Old velocity and volume flux of the void faces, for the time
    // derivative's part of the face flux (ddtCorr, Rhie-Chow): without it
    // a pressure checkerboard in the void survives (seen in the venting
    // column, 3 Pa odd-even)
    Uold_.reset(new volVectorField("UgOld", U));
    {
        const surfaceScalarField rhof
        (
            (linearInterpolate(p) + dimensionedScalar(dimPressure, p0_))
           /faceMean(RT_)
        );
        // A face that has just joined the void flow (the surface sank past
        // it) held the flux through the grains only: it starts from the
        // gas velocity of its two cells. Started from rest, the air above
        // got a pressure blow each time the surface left a cell (WP F.11)
        const surfaceScalarField now(voidFaces());
        massFlux_ +=
            now*(1 - flowFaceOld_())
           *(rhof*(linearInterpolate(U) & mesh.Sf()) - massFlux_);
        flowFaceOld_() = now;
        phiOld_.reset(new surfaceScalarField("phiUgOld", massFlux_/rhof));
    }

    volScalarField::Internal rhoDt
    (
        IOobject("gasRhoByDt", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero)
    );
    rhoDt.field() = (p0_ + pOld)/(RT*dt);     // R T per cell (WP T.7)

    volScalarField::Internal divM
    (
        IOobject("gasDivMassFlux", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero)
    );
    divM.field() = fvc::surfaceIntegrate(massFlux_)().primitiveField();

    tmp<fv::convectionScheme<vector>> tConv;
    {
        IStringStream is(divUg_);
        tConv = fv::convectionScheme<vector>::New(mesh, massFlux_, is);
    }
    tmp<fv::laplacianScheme<vector, scalar>> tLap;
    {
        IStringStream is(laplacian_);
        tLap = fv::laplacianScheme<vector, scalar>::New(mesh, is);
    }
    // Viscosity per cell (WP T.7), linear to the faces
    const surfaceScalarField muf("gasMuf", faceMean(muG_));

    UEqnPtr_.reset
    (
        new fvVectorMatrix
        (
            fvm::Sp(rhoDt, U)
          + tConv.ref().fvmDiv(massFlux_, U)
          - fvm::Sp(divM, U)
          - tLap.ref().fvmLaplacian(muf, U)
        )
    );
    fvVectorMatrix& UEqn = UEqnPtr_();
    UEqn.source() += rhoDt.field()*mesh.V().field()*U0;

    // Cells with grains (or inside bodies) hold their velocity
    {
        DynamicList<label> cells(vd.size());
        forAll(vd, celli)
        {
            if (vd[celli] < 0.5)
            {
                cells.append(celli);
            }
        }
        UEqn.setValues(cells, vectorField(U0, cells));
    }

    // Predictor with the pressure gradient of the first guess
    fvVectorMatrix UPred(UEqn);
    {
        const tmp<vectorField> tgradP(flowGradP());
        const vectorField& gradP = tgradP();
        vectorField& src = UPred.source();
        forAll(vd, celli)
        {
            if (vd[celli] > 0.5)
            {
                src[celli] -= mesh.V()[celli]*gradP[celli];
            }
        }
    }
    UPred.solve(USolverDict_);
}


void Foam::poreGas::flowFluxes()
{
    const fvMesh& mesh = solid_.mesh();
    const volVectorField& U = *UgPtr_;
    const volScalarField& p = *pPtr_;
    const fvVectorMatrix& UEqn = UEqnPtr_();

    rAUPtr_.reset(new volScalarField("rAUg", 1/UEqn.A()));
    rAUPtr_->correctBoundaryConditions();
    HbyAPtr_.reset
    (
        new volVectorField(constrainHbyA(rAUPtr_()*UEqn.H(), U, p))
    );
    rAUfPtr_.reset(new surfaceScalarField("rAUgf", linearInterpolate(rAUPtr_())));

    const surfaceScalarField rhof
    (
        (linearInterpolate(p) + dimensionedScalar(dimPressure, p0_))
       /faceMean(RT_)
    );
    // Face flux of H/A with the time derivative's part from the old face
    // flux instead of the interpolated old velocity (ddtCorr): rho_f/dt
    // 1/A_f (phi_o - U_o,f . S_f)
    const scalar dt = mesh.time().deltaTValue();
    mHbyAPtr_.reset
    (
        new surfaceScalarField
        (
            "gasMassFluxHbyA",
            rhof
           *(
                (linearInterpolate(HbyAPtr_()) & mesh.Sf())
              + rhof*rAUfPtr_()/dimensionedScalar(dimTime, dt)
               *(phiOld_() - (linearInterpolate(Uold_()) & mesh.Sf()))
            )
        )
    );
    surfaceScalarField& m = mHbyAPtr_();
    m *= voidFaces();
    if (const surfaceScalarField* faceOpen = solid_.faceOpenPtr())
    {
        m *= *faceOpen;
    }
}


Foam::tmp<Foam::vectorField> Foam::poreGas::flowGradP()
{
    // Gauss gradient of the face pressures as the void sees them: linear
    // between cells, the void cell's own pressure on faces between the bed
    // and the void (pFace). With the linear face value there, the void
    // cell above a bed felt half the jump at the bed's surface as a
    // gradient no face flux balances, and its velocity grew without bound
    correctFacePressure();
    const fvMesh& mesh = solid_.mesh();
    auto tg = tmp<vectorField>::New
    (
        fvc::surfaceIntegrate(mesh.Sf()*pf_)().primitiveField()
    );
    vectorField& g = tg.ref();

    // With the cell's own pressure on the faces that touch the material the
    // gradient there is half of what speeds the gas up, and the void cell
    // above a moving surface lags behind its own face fluxes (WP F.11). Take
    // the pressure on those faces as pC + g.d instead, d from the centre to
    // the face: (I - sum S d/V) g = the gradient above. A void cell
    // between two surfaces has no such g and keeps the plain one
    const scalarField& vd = void_.primitiveField();
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V().field();
    tensorField M(g.size(), tensor::I);
    boolList beside(g.size(), false);
    auto touch = [&](const label c, const vector& S, const vector& Cf)
    {
        M[c] -= S*(Cf - C[c])/V[c];
        beside[c] = true;
    };
    forAll(mesh.owner(), facei)
    {
        const label P = mesh.owner()[facei], N = mesh.neighbour()[facei];
        if (vd[P] > 0.5 && vd[N] < 0.5)
        {
            touch(P, mesh.Sf()[facei], mesh.Cf()[facei]);
        }
        else if (vd[N] > 0.5 && vd[P] < 0.5)
        {
            touch(N, -mesh.Sf()[facei], mesh.Cf()[facei]);
        }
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
            if (vd[c] > 0.5 && vN[i] < 0.5)
            {
                touch(c, pp.Sf()[i], pp.Cf()[i]);
            }
        }
    }
    forAll(g, celli)
    {
        if (beside[celli] && det(M[celli]) > 0.2)
        {
            g[celli] = inv(M[celli]) & g[celli];
        }
    }
    return tg;
}


void Foam::poreGas::correctVelocity()
{
    volVectorField& U = *UgPtr_;
    const scalarField& vd = void_.primitiveField();
    const tmp<vectorField> tgradP(flowGradP());
    const vectorField& gradP = tgradP();
    const scalarField& rAU = rAUPtr_();
    const vectorField& HbyA = HbyAPtr_();
    const tmp<scalarField> tOpen(solid_.cellOpen());
    const scalarField& open = tOpen();
    const vectorField& Us = solid_.U().primitiveField();
    const scalarField& phiG = phiG_.primitiveField();

    vectorField& Uc = U.primitiveFieldRef();
    forAll(Uc, celli)
    {
        if (vd[celli] > 0.5)
        {
            Uc[celli] = HbyA[celli] - rAU[celli]*gradP[celli];
        }
        else
        {
            Uc[celli] =
                open[celli] < eulerianSolid::coveredOpen
              ? vector::zero
              : Us[celli] + qGas_[celli]/max(phiG[celli], SMALL);
        }
    }
    U.correctBoundaryConditions();
}


// * * * * * * * * * * * WP F.7: gas momentum in the pores * * * * * * * * * //

void Foam::poreGas::startInertia(const scalar dt)
{
    if (!poreInertia_)
    {
        return;
    }
    const fvMesh& mesh = solid_.mesh();
    const volScalarField& p = *pPtr_;

    inertialDrag_.reset(new inertialGasDrag(*dragModel_, dt));

    const tmp<surfaceScalarField> tVoidNow(voidFaces());
    if (!qnOld_)
    {
        // First step (or a restart, F.9): the pore gas starts at rest
        // relative to the grains
        qnOld_.reset
        (
            new surfaceScalarField
            (
                IOobject("gasQnOld", mesh.time().timeName(), mesh),
                mesh,
                dimensionedScalar(dimVelocity, Zero)
            )
        );
        voidFaceOld_.reset(new surfaceScalarField("gasVoidFaceOld", tVoidNow()));
    }

    // Gas fraction at the faces: the mean of the two sides, the gas side's
    // where one side is void
    const scalarField& vd = void_.primitiveField();
    const scalarField& eM = eM_.primitiveField();
    surfaceScalarField ef(linearInterpolate(eM_));
    {
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        scalarField& efi = ef.primitiveFieldRef();
        forAll(efi, facei)
        {
            const label P = own[facei], N = nei[facei];
            efi[facei] =
                vd[P] > 0.5 ? eM[N]
              : vd[N] > 0.5 ? eM[P]
              : 0.5*(eM[P] + eM[N]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            scalarField& eb = ef.boundaryFieldRef()[patchi];
            if (mesh.boundary()[patchi].coupled())
            {
                const scalarField eN
                (
                    eM_.boundaryField()[patchi].patchNeighbourField()
                );
                const scalarField vN
                (
                    void_.boundaryField()[patchi].patchNeighbourField()
                );
                forAll(fc, i)
                {
                    eb[i] =
                        vd[fc[i]] > 0.5 ? eN[i]
                      : vN[i] > 0.5 ? eM[fc[i]]
                      : 0.5*(eM[fc[i]] + eN[i]);
                }
            }
            else
            {
                forAll(fc, i)
                {
                    eb[i] = eM[fc[i]];
                }
            }
        }
    }

    // Old relative face flux: as stored, or, on a face that was in the
    // void flow (absolute gas velocity), e (u_g - u_s).n
    surfaceScalarField qn(qnOld_());
    {
        const surfaceScalarField usn
        (
            linearInterpolate(solid_.U()) & mesh.Sf()/mesh.magSf()
        );
        qn = qn
          + voidFaceOld_()*(1 - tVoidNow())
           *(ef*(qnOld_() - usn) - qnOld_());
    }

    const surfaceScalarField rhof
    (
        (linearInterpolate(p) + dimensionedScalar(dimPressure, p0_))
       /faceMean(RT_)
    );
    const surfaceVectorField nf(mesh.Sf()/mesh.magSf());
    const dimensionedScalar dtD(dimTime, dt);
    const dimensionedScalar eMin(dimless, 1e-12);
    const surfaceScalarField h(rhof/(max(ef, eMin)*dtD));

    // Faces with the inertia: between gas cells or a gas and a void cell,
    // and fixed-pressure boundaries of gas cells (not inside the void
    // flow, not on inflow patches or walls)
    surfaceScalarField on(1 - tVoidNow());
    forAll(on.boundaryField(), patchi)
    {
        if
        (
            !mesh.boundary()[patchi].coupled()
         && !p.boundaryField()[patchi].fixesValue()
        )
        {
            on.boundaryFieldRef()[patchi] = 0;
        }
    }

    {
        const surfaceVectorField qv(linearInterpolate(qGas_));
        gInertia_.reset
        (
            new surfaceVectorField
            (
                "gasInertiaG",
                on*h*(qv + nf*(qn - (nf & qv)))
            )
        );
    }

    // The face coefficient is the mobility over the thickness of material
    // between the two centres, as a fraction of their distance (WP F.11;
    // on a face between a gas and a void cell the gas side's alone, WP F.4):
    // the old flux's part takes that thickness back out
    {
        const surfaceScalarField& w = mesh.weights();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& aF = solid_.alpha().primitiveField();
        scalarField& oi = on.primitiveFieldRef();
        forAll(oi, facei)
        {
            const label P = own[facei], N = nei[facei];
            oi[facei] *=
                (vd[P] > 0.5 ? 0 : (1 - w[facei])*bedPart(aF[P]))
              + (vd[N] > 0.5 ? 0 : w[facei]*bedPart(aF[N]));
        }
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            scalarField& ob = on.boundaryFieldRef()[patchi];
            if (!mesh.boundary()[patchi].coupled())
            {
                forAll(fc, i)
                {
                    ob[i] *= bedPart(aF[fc[i]]);
                }
                continue;
            }
            const scalarField vN
            (
                void_.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField aN
            (
                solid_.alpha().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField& wb = w.boundaryField()[patchi];
            forAll(fc, i)
            {
                ob[i] *=
                    (vd[fc[i]] > 0.5 ? 0 : (1 - wb[i])*bedPart(aF[fc[i]]))
                  + (vN[i] > 0.5 ? 0 : wb[i]*bedPart(aN[i]));
            }
        }
    }
    sInertia_.reset(new surfaceScalarField("gasInertiaS", on*h*qn*mesh.magSf()));
    mInertia_.reset
    (
        new surfaceScalarField
        (
            IOobject("gasInertiaFlux", mesh.time().timeName(), mesh),
            mesh,
            dimensionedScalar(dimMass/dimTime, Zero)
        )
    );
    qCellOld_ = qGas_.primitiveField();
    voidOld_ = void_.primitiveField();
}


void Foam::poreGas::inertiaFlux(const surfaceScalarField& DfS)
{
    if (!poreInertia_)
    {
        return;
    }
    mInertia_() = DfS*sInertia_();
}


void Foam::poreGas::endInertia(const scalar dt)
{
    if (!poreInertia_)
    {
        return;
    }
    const fvMesh& mesh = solid_.mesh();
    const scalarField& RT = RT_.primitiveField();      // WP T.7
    const volScalarField& p = *pPtr_;
    const surfaceScalarField rhof
    (
        (linearInterpolate(p) + dimensionedScalar(dimPressure, p0_))
       /faceMean(RT_)
    );
    qnOld_() = massFlux_/(rhof*mesh.magSf());
    voidFaceOld_() = voidFaces();

    // Reaction on the grains: -V open (rho_g/dt) (q - q_o) in cells that
    // hold grains now and did at the start of the step
    const tmp<scalarField> tOpen(solid_.cellOpen());
    const scalarField& open = tOpen();
    const scalarField& vd = void_.primitiveField();
    const scalarField& pc = p.primitiveField();
    if (!gasForce_)
    {
        return;
    }
    vectorField& f = gasForce_->primitiveFieldRef();
    forAll(f, celli)
    {
        if (vd[celli] > 0.5 || voidOld_[celli] > 0.5)
        {
            f[celli] = Zero;
            continue;
        }
        f[celli] =
          - mesh.V()[celli]*open[celli]*(p0_ + pc[celli])/(RT[celli]*dt)
           *(qGas_[celli] - qCellOld_[celli]);
    }
}


// ************************************************************************* //
