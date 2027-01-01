/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-18, celFoam 2.4.0 of 2026-12-31

    eulerianSolid immersed walls (WP 4.3a, decision 0047): rigid STL bodies
    cut the fixed mesh (geometry from bodyCells, WP 4.2, decision 0043) and
    act on the material as cut-cell walls (decision 0042):

    - the material fills the open volume of each cell and crosses only the
      open part of each face;
    - a cell whose open faces do not close has one more face, the wall, with
      area vector minus the sum of the open face areas times their outward
      normals (so a uniform stress gives no force), solved in the Lagrange
      step as a one-sided Riemann problem against the body (no tension,
      Coulomb cap with the body's friction);
    - covered cells hold ghost values for the reconstructions;
    - small cut cells (open fraction below smallOpen) are mixed with their
      neighbour after each remap.

    This file: setting the geometry, ghost values, mixing, reports. The wall
    faces themselves are in eulerianSolidLagrange.C and the open volumes in
    eulerianSolidRemap.C.
\*---------------------------------------------------------------------------*/

#include "eulerianSolid.H"
#include "restartParts.H"
#include "mathematicalConstants.H"
#include "calculatedFvPatchFields.H"
#include "regionSplit.H"

// * * * * * * * * * * * * * * * Local Helpers * * * * * * * * * * * * * * //

namespace Foam
{
namespace immersedDetail
{

template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>> work
(
    const fvMesh& mesh,
    const word& name,
    const Field<Type>& values
)
{
    auto t = GeometricField<Type, fvPatchField, volMesh>::New
    (
        name,
        IOobject::NO_REGISTER,
        mesh,
        dimensioned<Type>(dimless, Zero),
        fvPatchFieldBase::calculatedType()
    );
    t.ref().primitiveFieldRef() = values;
    t.ref().correctBoundaryConditions();
    return t;
}

} // End namespace immersedDetail
} // End namespace Foam


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::eulerianSolid::checkInlets() const
{
    // An inlet patch that reaches past a wall feeds the space behind the
    // wall as well (decision 0172): split the mesh where the bodies close it
    // and see how many of the parts each inlet opens to
    const fvMesh& mesh = mesh_;
    const surfaceScalarField& fo = faceOpen_();
    boolList blocked(mesh.nFaces(), false);
    forAll(fo, facei)
    {
        blocked[facei] = fo[facei] <= 0;
    }
    forAll(mesh.boundary(), patchi)
    {
        const scalarField& pf = fo.boundaryField()[patchi];
        const label start = mesh.boundary()[patchi].start();
        if (mesh.boundary()[patchi].coupled())
        {
            forAll(pf, i)
            {
                blocked[start + i] = pf[i] <= 0;
            }
        }
    }
    const regionSplit region(mesh, blocked);

    forAll(inletPatch_, k)
    {
        const fvPatch& p = mesh.boundary()[inletPatch_[k]];
        const scalarField& pf = fo.boundaryField()[inletPatch_[k]];
        Map<scalar> area;
        forAll(pf, i)
        {
            if (pf[i] > 0)
            {
                area(region[p.faceCells()[i]]) += pf[i]*p.magSf()[i];
            }
        }
        Pstream::mapCombineReduce(area, plusEqOp<scalar>());
        if (area.size() < 2)
        {
            continue;
        }
        scalar total = 0, largest = 0;
        forAllConstIters(area, iter)
        {
            total += iter.val();
            largest = max(largest, iter.val());
        }
        WarningInFunction
            << "Inlet " << inletName_[k] << " reaches past a wall: "
            << 100*(1 - largest/total) << " % of its open area feeds "
            << "material behind the wall, where it leaves the silo. Make the "
            << "inlet patch end inside the wall (setup tool: inletDiameter)"
            << nl << endl;
    }
}


void Foam::eulerianSolid::setImmersedWalls
(
    const volScalarField& alphaBody,
    const surfaceScalarField& faceOpen,
    const volVectorField& wallVelocity,
    const labelList& cellBody,
    const wordList& bodyNames,
    const scalarList& frictionDeg,
    const bool report
)
{
    using namespace immersedDetail;

    if (bodyNames.size() != frictionDeg.size())
    {
        FatalErrorInFunction
            << "one friction angle per body" << exit(FatalError);
    }
    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const label nCells = mesh.nCells();

    immersed_ = bodyNames.size() > 0;
    bodyNames_ = bodyNames;
    bodyFrictionDeg_ = frictionDeg;
    bodyMu_.setSize(bodyNames.size());
    forAll(bodyMu_, b)
    {
        bodyMu_[b] = Foam::tan(frictionDeg[b]*constant::mathematical::pi/180);
    }
    if (bodyForce_.size() != bodyNames.size())
    {
        bodyForce_.setSize(bodyNames.size(), Zero);
        bodyMassIn_.setSize(bodyNames.size(), 0);
        // Restart (WP 6.2): the mass that went into each body so far
        if (restartState_.found("bodyMassIn"))
        {
            const bool same = restartParts::sameParts(restartState_);
            const scalarList mi
            (
                restartState_.get<scalarList>
                (
                    same ? "bodyMassIn" : "bodyMassInSum"
                )
            );
            if (mi.size() == bodyMassIn_.size() && (same || Pstream::master()))
            {
                bodyMassIn_ = mi;
            }
        }
    }

    // Cell open fractions; covered cells hold no material
    cellOpen_.setSize(nCells);
    forAll(cellOpen_, celli)
    {
        const scalar o = 1 - alphaBody[celli];
        cellOpen_[celli] = o < coveredOpen ? 0 : min(o, scalar(1));
    }
    tmp<volScalarField> topen(work<scalar>(mesh, "cellOpen", cellOpen_));

    // Face open fractions: closed where either side is covered
    faceOpen_.reset
    (
        new surfaceScalarField
        (
            IOobject
            (
                "faceOpenEff", mesh.time().timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
            ),
            faceOpen
        )
    );
    surfaceScalarField& fo = faceOpen_.ref();
    forAll(own, facei)
    {
        fo[facei] =
            (cellOpen_[own[facei]] > 0 && cellOpen_[nei[facei]] > 0)
          ? min(max(fo[facei], scalar(0)), scalar(1))
          : 0;
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        scalarField& pf = fo.boundaryFieldRef()[patchi];
        const scalarField on
        (
            p.coupled()
          ? topen().boundaryField()[patchi].patchNeighbourField()
          : tmp<scalarField>::New(p.size(), scalar(1))
        );
        forAll(fc, i)
        {
            pf[i] =
                (cellOpen_[fc[i]] > 0 && on[i] > 0)
              ? min(max(pf[i], scalar(0)), scalar(1))
              : 0;
        }
    }

    if (inletName_.size() && !inletsChecked_)
    {
        checkInlets();
        inletsChecked_ = true;
    }

    // Wall faces: minus the open face areas times outward normals
    wallA_.setSize(nCells);
    wallA_ = Zero;
    scalarField sumMag(nCells, Zero);
    forAll(own, facei)
    {
        const vector s(fo[facei]*Sf[facei]);
        wallA_[own[facei]] -= s;
        wallA_[nei[facei]] += s;
        sumMag[own[facei]] += magSf[facei];
        sumMag[nei[facei]] += magSf[facei];
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pS = p.Sf();
        const scalarField& pf = fo.boundaryField()[patchi];
        forAll(fc, i)
        {
            wallA_[fc[i]] -= pf[i]*pS[i];
            sumMag[fc[i]] += mag(pS[i]);
        }
    }

    // Directions without cells (2D) carry no wall
    vector mask(Zero);
    const Vector<label>& geomD = mesh.geometricD();
    for (direction d = 0; d < vector::nComponents; ++d)
    {
        mask[d] = geomD[d] < 0 ? 0 : 1;
    }

    wallU_ = wallVelocity.primitiveField();
    wallBody_.setSize(nCells);
    wallBody_ = -1;
    label nWall = 0, nCovered = 0, nOrphan = 0;
    forAll(wallA_, celli)
    {
        wallA_[celli] = cmptMultiply(mask, wallA_[celli]);
        if (cellOpen_[celli] <= 0)
        {
            wallA_[celli] = Zero;
            ++nCovered;
            continue;
        }
        if (mag(wallA_[celli]) <= 1e-8*sumMag[celli])
        {
            wallA_[celli] = Zero;
            continue;
        }
        ++nWall;
        label b = cellBody[celli];
        if (b < 0)
        {
            // Open cell whose face lies on a body: the neighbour's body
            scalar best = 0;
            for (const label facei : mesh.cells()[celli])
            {
                if (facei >= mesh.nInternalFaces()) continue;
                const label other =
                    own[facei] == celli ? nei[facei] : own[facei];
                const scalar closed = (1 - fo[facei])*magSf[facei];
                if (closed > best && cellBody[other] >= 0)
                {
                    best = closed;
                    b = cellBody[other];
                    // body velocity from that neighbour (WP 4.3b)
                    wallU_[celli] = wallVelocity[other];
                }
            }
        }
        if (b < 0)
        {
            ++nOrphan;
            b = 0;
        }
        wallBody_[celli] = b;
    }

    // Corner cells (decision 0143): the wall face in two parts, along the
    // two directions of the body surface in the cell. Both parts must hold
    // 5 % of the face and stand more than 60 deg apart (decision 0170): the
    // cell has one velocity, and in flow that cannot follow two walls. Where
    // a cylinder meets a cone the material slides past the corner, and two
    // faces there pump false stress into the wall cells above; a wall and a
    // floor hold it at rest, and need both
    const scalar cosCorner = 0.501;
    wallA2_.setSize(nCells);
    wallA2_ = Zero;
    wallPhi2_.setSize(nCells);
    wallPhi2_ = 0;
    label nCorner = 0;
    if (wallCorners_ && wallDir2_.size() == nCells)
    {
        forAll(wallA_, celli)
        {
            const vector& A = wallA_[celli];
            const scalar mA = mag(A);
            if (wallBody_[celli] < 0 || mA <= 0)
            {
                continue;
            }
            vector n1(cmptMultiply(mask, wallDir1_[celli]));
            vector n2(cmptMultiply(mask, wallDir2_[celli]));
            if (mag(n1) < 0.5 || mag(n2) < 0.5)
            {
                continue;
            }
            n1.normalise();
            n2.normalise();
            const scalar c = n1 & n2;
            if (mag(c) > cosCorner)
            {
                continue;
            }
            // A = a1 n1 + a2 n2 in the plane of the two directions
            const scalar b1 = A & n1, b2 = A & n2;
            const scalar a1 = (b1 - c*b2)/(1 - c*c);
            const scalar a2 = (b2 - c*b1)/(1 - c*c);
            if (mag(a1) < 0.05*mA || mag(a2) < 0.05*mA)
            {
                continue;
            }
            const vector A2(a2*n2);
            const vector A1(A - A2);
            if ((A1 & A2) > cosCorner*mag(A1)*mag(A2))
            {
                continue;
            }
            // Only where the two parts face each other (an inward
            // corner, material held between them as in a corner cell of
            // the mesh): each part's centre on the open side of the other.
            // At an outward edge of a body (an outlet lip, a block's corner)
            // the cell's one state cannot serve two faces that different
            // material touches; the one mean face stays
            const vector& sep = wallSep_[celli];
            if ((sep & A1) >= 0 || (sep & A2) <= 0)
            {
                continue;
            }
            wallA2_[celli] = A2;
            ++nCorner;
        }
    }
    if (report && wallCorners_ && wallDir2_.size() == nCells)
    {
        Info<< "    corner wall cells (two wall faces, decision 0143): "
            << returnReduce(nCorner, sumOp<label>()) << nl;
    }

    if (freeSurface_)
    {
        // WP 4.3c (decision 0051): alpha is the material fraction of the
        // open volume. Open length per axis for the remap's slab rule: open
        // volume over the larger open area of the two faces across the axis
        wallPhi_.setSize(nCells);
        wallPhi_ = 0;
        vectorField Amax(nCells, Zero);
        auto addA = [&](const label c, const vector& S, const scalar f)
        {
            if (angled_)
            {
                // angled cells (WP G.5, decision 0107): the face's area
                // goes to the mesh line it lies across
                const vector Sl(inLines(c, S));
                const vector m(cmptMag(Sl));
                const direction k =
                    m.x() >= m.y() && m.x() >= m.z()
                  ? 0 : (m.y() >= m.z() ? 1 : 2);
                Amax[c][k] = max(Amax[c][k], f*mag(S));
                return;
            }
            const vector a(f*cmptMag(S));
            Amax[c] = max(Amax[c], a);
        };
        forAll(own, facei)
        {
            addA(own[facei], Sf[facei], fo[facei]);
            addA(nei[facei], Sf[facei], fo[facei]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& fc = p.faceCells();
            const vectorField& pS = p.Sf();
            const scalarField& pf = fo.boundaryField()[patchi];
            forAll(fc, i)
            {
                addA(fc[i], pS[i], pf[i]);
            }
        }
        const scalarField& V = mesh.V().field();
        const Vector<label>& geomD = mesh.geometricD();
        openLen_ = hCell_;
        forAll(openLen_, celli)
        {
            const scalar o = cellOpen_[celli];
            if (o >= 1 || o <= 0)
            {
                continue;
            }
            for (direction d = 0; d < vector::nComponents; ++d)
            {
                if (geomD[d] < 0)
                {
                    continue;   // no cells along d (2D): the full length
                }
                openLen_[celli][d] =
                    Amax[celli][d] > 0
                  ? o*V[celli]/Amax[celli][d]
                  : o*hCell_[celli][d];
            }
        }

        // No material in covered cells (ghost values follow)
        scalarField& a = alpha_.primitiveFieldRef();
        scalarField& r = rho_.primitiveFieldRef();
        forAll(a, celli)
        {
            if (cellOpen_[celli] <= 0)
            {
                a[celli] = 0;
                r[celli] = 0;
            }
        }
        alphaL_ = a;
    }

    // Mixing partner of each small cut cell: the face neighbour on this
    // processor, not small itself, across the largest open area; if every
    // neighbour is small (a corner), step to the small neighbour across the
    // largest open area and look again (up to 3 steps)
    mixTo_.setSize(nCells);
    mixTo_ = -1;
    nUnmixed_ = 0;
    label nSmall = 0;
    forAll(cellOpen_, celli)
    {
        if (cellOpen_[celli] <= 0 || cellOpen_[celli] >= smallOpen)
        {
            continue;
        }
        ++nSmall;
        label cur = celli, prev = -1;
        for (label hop = 0; hop < 4 && mixTo_[celli] < 0; ++hop)
        {
            scalar bestBig = 0, bestSmall = 0;
            label big = -1, small = -1;
            for (const label facei : mesh.cells()[cur])
            {
                if (facei >= mesh.nInternalFaces()) continue;
                const label other =
                    own[facei] == cur ? nei[facei] : own[facei];
                const scalar a = fo[facei]*magSf[facei];
                if (a <= 0 || other == prev || other == celli) continue;
                if (cellOpen_[other] >= smallOpen)
                {
                    if (a > bestBig) { bestBig = a; big = other; }
                }
                else if (a > bestSmall)
                {
                    bestSmall = a;
                    small = other;
                }
            }
            if (big >= 0)
            {
                mixTo_[celli] = big;
            }
            else if (small >= 0)
            {
                prev = cur;
                cur = small;
            }
            else
            {
                break;
            }
        }
        if (mixTo_[celli] < 0)
        {
            ++nUnmixed_;
        }
    }

    reduce(nOrphan, sumOp<label>());
    if (!report)
    {
        fillCovered();
        return;
    }

    Info<< "Immersed walls: " << returnReduce(nCovered, sumOp<label>())
        << " covered cells, " << returnReduce(nWall, sumOp<label>())
        << " wall cells, " << returnReduce(nSmall, sumOp<label>())
        << " small cut cells (" << nUnmixed() << " unmixed)";
    if (nOrphan)
    {
        Info<< ", " << nOrphan << " wall cells without a body (body 0)";
    }
    Info<< nl;
    forAll(bodyNames_, b)
    {
        Info<< "    body " << bodyNames_[b] << ": friction "
            << frictionDeg[b] << " deg" << nl;
    }
    if (nUnmixed() > 0)
    {
        WarningInFunction
            << nUnmixed() << " small cut cells have no neighbour to mix with "
            << "on their processor (mixing across processors: not done)"
            << endl;
    }

    fillCovered();
}


Foam::tmp<Foam::scalarField> Foam::eulerianSolid::cellOpen() const
{
    if (!immersed_)
    {
        return tmp<scalarField>::New(mesh_.nCells(), scalar(1));
    }
    return tmp<scalarField>::New(cellOpen_);
}


Foam::tmp<Foam::scalarField> Foam::eulerianSolid::openVolume() const
{
    if (!immersed_)
    {
        return tmp<scalarField>::New(mesh_.V().field());
    }
    return tmp<scalarField>::New(mesh_.V().field()*cellOpen_);
}


bool Foam::eulerianSolid::wallSlope
(
    const symmTensorField& s,
    const label k,
    const vector& dHat,
    symmTensor& G,
    scalar& xg,
    symmTensor& sg
) const
{
    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V().field();
    const cellList& cells = mesh.cells();
    const bool fs = freeSurface_;

    if (fs && alpha_[k] < 0.5)
    {
        return false;
    }

    // The mixing group of k: its target and the small cells beside it
    const label T = mixTo_[k] >= 0 ? mixTo_[k] : k;
    DynamicList<label> grp(4);
    grp.append(T);
    for (const label facei : cells[T])
    {
        if (!mesh.isInternalFace(facei)) continue;
        const label nb = own[facei] == T ? nei[facei] : own[facei];
        if (mixTo_[nb] == T)
        {
            grp.append(nb);
        }
    }
    scalar sumV = 0, sumX = 0;
    symmTensor sumS(Zero);
    label inner = T;
    for (const label c : grp)
    {
        const scalar vo = cellOpen_[c]*V[c];
        sumV += vo;
        sumX += vo*(C[c] & dHat);
        sumS += vo*s[c];
        if ((C[c] & dHat) < (C[inner] & dHat))
        {
            inner = c;
        }
    }
    if (sumV <= 0)
    {
        return false;
    }
    xg = sumX/sumV;
    sg = sumS/sumV;

    // First open cell inward of the group
    label j = -1;
    scalar best = 0;
    for (const label facei : cells[inner])
    {
        if (!mesh.isInternalFace(facei)) continue;
        const label nb = own[facei] == inner ? nei[facei] : own[facei];
        if (cellOpen_[nb] <= coveredOpen || grp.found(nb)) continue;
        const vector dd(C[nb] - C[inner]);
        const scalar dn = dd & dHat;
        if (dn < -0.9*mag(dd) && dn < best)
        {
            best = dn;
            j = nb;
        }
    }
    if (j < 0 || (fs && alpha_[j] < 0.5))
    {
        return false;
    }
    const scalar dx = xg - (C[j] & dHat);
    if (dx <= 0)
    {
        return false;
    }
    G = (sg - s[j])/dx;
    return true;
}


Foam::symmTensor Foam::eulerianSolid::wallExtrapolation
(
    const symmTensorField& s,
    const label k
) const
{
    if (wallLines_)
    {
        return
            lineOk_[k] && magSqr(wallA2_[k]) <= 0
          ? lineStress(k, wallOffset(k))
          : symmTensor(Zero);
    }
    const fvMesh& mesh = mesh_;
    const vector g(gravityAt(mesh.time().value()));
    const scalar mg = mag(g);
    vector Ah(wallA_[k]);
    if (mg > 0)
    {
        Ah -= ((Ah & g)/sqr(mg))*g;
    }
    const scalar mAh = mag(Ah);
    if (mAh <= 0.1*mag(wallA_[k]))
    {
        return Zero;
    }
    const vector dHat(Ah/mAh);
    symmTensor G, sg;
    scalar xg;
    if (!wallSlope(s, k, dHat, G, xg, sg))
    {
        return Zero;
    }
    // Wall position along dHat: inner edge of the cell plus the open width.
    // Half the width of the cell along dHat = its volume over the area it
    // shows along dHat. (The largest offset of a face centre is not the half
    // width of a cell that leans with a cone wall and is taller than wide:
    // it put the wall several cell widths too far inward, decision 0166)
    const vector& Ck = mesh.C()[k];
    scalar shown = 0;
    for (const label facei : mesh.cells()[k])
    {
        shown += mag(mesh.faceAreas()[facei] & dHat);
    }
    const scalar hw = mesh.V()[k]/max(shown, VSMALL);
    const scalar xw =
        (Ck & dHat) - hw + min(cellOpen_[k]*mesh.V()[k]/mAh, 2*hw);
    return sg + G*(xw - xg) - s[k];
}


void Foam::eulerianSolid::fillCovered()
{
    if (wallLines_)
    {
        updateWallLines();
    }
    using namespace immersedDetail;

    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const label nCells = mesh.nCells();
    const vector g(gravityAt(mesh.time().value()));

    scalarField& rho = rho_.primitiveFieldRef();
    vectorField& U = U_.primitiveFieldRef();
    symmTensorField& sigma = sigma_.primitiveFieldRef();
    symmTensorField& epsP = epsP_.primitiveFieldRef();
    scalarField& epsPEq = epsPEq_.primitiveFieldRef();
    // compaction cap history (WP K.4): handled as epsPEq; a dummy without cap
    scalarField pcNone(pc_.valid() ? 0 : mesh.nCells(), Zero);
    scalarField& pcf = pc_.valid() ? pc_().primitiveFieldRef() : pcNone;

    const bool fs = freeSurface_;
    scalarField& alpha = alpha_.primitiveFieldRef();

    // A ghost on the line of its neighbour has the density of its pressure
    // there (decision 0211), else the remap takes stress without its
    // material from the wall cells
    const scalar Kb =
        material_->waveModulus() - 4.0*material_->shearModulus()/3.0;
    auto lineDensity = [&](const scalar r, const symmTensor& ds)
    {
        return r*Foam::exp(-tr(ds)/(3*Kb));
    };

    scalarField n(nCells, Zero), r(nCells, Zero), q(nCells, Zero);
    scalarField pq(nCells, Zero), npq(nCells, Zero);
    scalarField al(nCells, Zero);
    vectorField u(nCells, Zero);
    symmTensorField s(nCells, Zero), e(nCells, Zero);

    // Ghost of covered cell c from open neighbour k: the neighbour's state
    // with its hydrostatic jump over C_c - C_k (a mirror ghost at a mesh
    // wall, decision 0030)
    auto add = [&]
    (
        const label c,
        const scalar rk, const vector& uk, const symmTensor& sk,
        const symmTensor& ek, const scalar qk, const scalar pk,
        const vector& d,
        const scalar ak
    )
    {
        n[c] += 1;
        al[c] += ak;
        r[c] += rk;
        u[c] += uk;
        s[c] += sk + hydrostaticJump(rk, d, g, c);
        e[c] += ek;
        q[c] += qk;
        if (pk > 0)
        {
            pq[c] += pk;
            npq[c] += 1;
        }
    };

    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        const bool oP = cellOpen_[P] > 0, oN = cellOpen_[N] > 0;
        if (oP == oN) continue;
        const label k = oP ? P : N;
        const label c = oP ? N : P;
        vector d(C[c] - C[k]);
        symmTensor sk(sigma[k]);
        vector uk(U[k]);
        scalar rk = rho[k];
        if (wallLines_)
        {
            if (lineOk_[k])
            {
                // The stress always; the velocity only with linearWalls
                // (decision 0167)
                if (linearWalls_)
                {
                    uk += d & lineG_[0][k];
                }
                const symmTensor ds(lineStress(k, d));
                sk += ds;
                rk = lineDensity(rk, ds);
                d = Zero;
            }
        }
        else if (wallExtrap_ && mag(d & g) < 1e-6*mag(d)*mag(g))
        {
            // Ghost beside a wall cell, across the wall (decision 0142):
            // the cell's stress extrapolated linearly, so the
            // reconstruction in the wall cell keeps its slope
            const vector dHat(d/mag(d));
            symmTensor G, sg;
            scalar xg;
            if (wallSlope(sigma, k, dHat, G, xg, sg))
            {
                sk = sg + G*((C[c] & dHat) - xg);
                d = Zero;
            }
        }
        add
        (
            c, rk, uk, sk, epsP[k], epsPEq[k], pcf[k], d,
            fs ? alpha[k] : 1
        );
    }

    // Neighbours across processor (and cyclic) patches
    {
        tmp<volScalarField> to(work<scalar>(mesh, "o", cellOpen_));
        tmp<volScalarField> tr(work<scalar>(mesh, "r", rho));
        tmp<volSymmTensorField> ts(work<symmTensor>(mesh, "s", sigma));
        tmp<volSymmTensorField> te(work<symmTensor>(mesh, "e", epsP));
        tmp<volScalarField> tq(work<scalar>(mesh, "q", epsPEq));
        tmp<volScalarField> tpc(work<scalar>(mesh, "pc", pcf));
        tmp<volScalarField> ta(work<scalar>(mesh, "a", alpha));
        // Decision 0142 across a processor patch: the open side works out
        // the ghost's extrapolated stress and sends it (flag fx: 1 valid)
        // One cell can face several covered ones across processors only at
        // a corner; the last one counts there.
        symmTensorField sx(nCells, Zero);
        vectorField ux(U);
        scalarField fx(nCells, Zero);
        if (wallExtrap_ || wallLines_)
        {
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& p = mesh.boundary()[patchi];
                if (!p.coupled()) continue;
                const labelUList& fc = p.faceCells();
                const vectorField d(p.delta());
                const scalarField on
                (
                    to().boundaryField()[patchi].patchNeighbourField()
                );
                forAll(fc, i)
                {
                    const label k = fc[i];
                    if (wallLines_)
                    {
                        if (cellOpen_[k] > 0 && on[i] <= 0 && lineOk_[k])
                        {
                            if (linearWalls_)
                            {
                                ux[k] = U[k] + (d[i] & lineG_[0][k]);
                            }
                            sx[k] = sigma[k] + lineStress(k, d[i]);
                            fx[k] = 1;
                        }
                        continue;
                    }
                    if
                    (
                        cellOpen_[k] <= 0 || on[i] > 0
                     || mag(d[i] & g) >= 1e-6*mag(d[i])*mag(g)
                    )
                    {
                        continue;
                    }
                    const vector dHat(d[i]/mag(d[i]));
                    symmTensor G, sg;
                    scalar xg;
                    if (wallSlope(sigma, k, dHat, G, xg, sg))
                    {
                        sx[k] = sg + G*(((C[k] + d[i]) & dHat) - xg);
                        fx[k] = 1;
                    }
                }
            }
        }
        tmp<volVectorField> tu(work<vector>(mesh, "u", ux));
        tmp<volSymmTensorField> tsx(work<symmTensor>(mesh, "sx", sx));
        tmp<volScalarField> tfx(work<scalar>(mesh, "fx", fx));
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (!p.coupled()) continue;
            const labelUList& fc = p.faceCells();
            const vectorField d(p.delta());
            const scalarField on(to().boundaryField()[patchi].patchNeighbourField());
            const scalarField rn(tr().boundaryField()[patchi].patchNeighbourField());
            const vectorField un(tu().boundaryField()[patchi].patchNeighbourField());
            const symmTensorField sn(ts().boundaryField()[patchi].patchNeighbourField());
            const symmTensorField en(te().boundaryField()[patchi].patchNeighbourField());
            const scalarField qn(tq().boundaryField()[patchi].patchNeighbourField());
            const scalarField pn
            (
                tpc().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField an(ta().boundaryField()[patchi].patchNeighbourField());
            const symmTensorField sxn
            (
                tsx().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField fxn
            (
                tfx().boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                if (cellOpen_[fc[i]] <= 0 && on[i] > 0)
                {
                    const bool ex = fxn[i] > 0.5;
                    add
                    (
                        fc[i],
                        ex && wallLines_
                      ? lineDensity(rn[i], sxn[i] - sn[i])
                      : rn[i],
                        un[i], ex ? sxn[i] : sn[i], en[i],
                        qn[i], pn[i], ex ? vector(Zero) : vector(-d[i]),
                        fs ? an[i] : 1
                    );
                }
            }
        }
    }

    forAll(cellOpen_, celli)
    {
        if (cellOpen_[celli] > 0) continue;
        if (n[celli] > 0)
        {
            rho[celli] = r[celli]/n[celli];
            U[celli] = u[celli]/n[celli];
            sigma[celli] = s[celli]/n[celli];
            epsP[celli] = e[celli]/n[celli];
            epsPEq[celli] = q[celli]/n[celli];
            pcf[celli] = npq[celli] > 0 ? pq[celli]/npq[celli] : 0;
            if (fs)
            {
                alpha[celli] = al[celli]/n[celli];
            }
        }
        else if (fs)
        {
            // Away from the material: empty, at rest
            rho[celli] = 0;
            alpha[celli] = 0;
            U[celli] = wallU_[celli];
            sigma[celli] = Zero;
            epsP[celli] = Zero;
            epsPEq[celli] = 0;
            pcf[celli] = 0;
        }
        else
        {
            rho[celli] = rho0_;
            U[celli] = wallU_[celli];
            sigma[celli] = Zero;
            epsP[celli] = Zero;
            epsPEq[celli] = 0;
            pcf[celli] = 0;
        }
    }
    rho_.correctBoundaryConditions();
    U_.correctBoundaryConditions();
    sigma_.correctBoundaryConditions();
    epsP_.correctBoundaryConditions();
    epsPEq_.correctBoundaryConditions();
    if (pc_.valid())
    {
        pc_().correctBoundaryConditions();
    }
    if (fs)
    {
        alpha_.correctBoundaryConditions();
    }

    // Passengers (temperature, WP T.2b): the mean of the open neighbours
    // that hold material, so the remap's reconstruction next to a wall sees a
    // mirror-like value; covered cells hold no mass, so nothing is created.
    // An empty neighbour has no value of its own (0 here): a wall between the
    // bed and an empty cell would get half the bed's temperature.
    forAll(passengers_, k)
    {
        volScalarField& f = passengers_[k];
        f.correctBoundaryConditions();
        scalarField& fi = f.primitiveFieldRef();
        scalarField sum(nCells, Zero), cnt(nCells, Zero);
        forAll(own, facei)
        {
            const label P = own[facei];
            const label N = nei[facei];
            const bool oP = cellOpen_[P] > 0, oN = cellOpen_[N] > 0;
            if (oP == oN || rho[oP ? P : N] <= 0) continue;
            if (oP) { sum[N] += fi[P]; cnt[N] += 1; }
            else { sum[P] += fi[N]; cnt[P] += 1; }
        }
        tmp<volScalarField> to(work<scalar>(mesh, "o", cellOpen_));
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (!p.coupled()) continue;
            const labelUList& fc = p.faceCells();
            const scalarField on(to().boundaryField()[patchi].patchNeighbourField());
            const scalarField fn(f.boundaryField()[patchi].patchNeighbourField());
            const scalarField rn
            (
                rho_.boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                if (cellOpen_[fc[i]] <= 0 && on[i] > 0 && rn[i] > 0)
                {
                    sum[fc[i]] += fn[i];
                    cnt[fc[i]] += 1;
                }
            }
        }
        forAll(fi, celli)
        {
            if (cellOpen_[celli] <= 0 && cnt[celli] > 0)
            {
                fi[celli] = sum[celli]/cnt[celli];
            }
        }
        f.correctBoundaryConditions();
    }
}


void Foam::eulerianSolid::mixSmallCells()
{
    const fvMesh& mesh = mesh_;
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V().field();
    const label nCells = mesh.nCells();
    const vector g(gravityAt(mesh.time().value()));

    scalarField& rho = rho_.primitiveFieldRef();
    vectorField& U = U_.primitiveFieldRef();
    symmTensorField& sigma = sigma_.primitiveFieldRef();
    symmTensorField& epsP = epsP_.primitiveFieldRef();
    scalarField& epsPEq = epsPEq_.primitiveFieldRef();
    // compaction cap history (WP K.4): handled as epsPEq; a dummy without cap
    scalarField pcNone(pc_.valid() ? 0 : mesh.nCells(), Zero);
    scalarField& pcf = pc_.valid() ? pc_().primitiveFieldRef() : pcNone;

    // Group of each target: the target and the small cells mixed into it.
    // Stress is mixed less its hydrostatic part relative to the target's
    // centre, so a column at rest stays at rest.
    const bool fs = freeSurface_;
    scalarField& alpha = alpha_.primitiveFieldRef();
    scalarField gm(nCells, Zero), gV(nCells, Zero), gq(nCells, Zero);
    scalarField gpc(nCells, Zero), gpm(nCells, Zero);
    scalarField ga(nCells, Zero);       // material volume (freeSurface)
    scalarField gas(nCells, Zero);      // of it, in the small cells
    boolList full(nCells, false);       // target full before mixing
    vectorField gp(nCells, Zero);
    symmTensorField gs(nCells, Zero), ge(nCells, Zero);
    boolList isTarget(nCells, false);
    // passengers (temperature, WP T.2b): mass-weighted sums per group
    PtrList<scalarField> gf(passengers_.size());
    forAll(passengers_, j)
    {
        gf.set(j, new scalarField(nCells, Zero));
    }

    auto add = [&](const label k, const label t)
    {
        const scalar mk = rho[k]*V[k]*cellOpen_[k];
        forAll(passengers_, j)
        {
            gf[j][t] += mk*passengers_[j].primitiveField()[k];
        }
        gm[t] += mk;
        gV[t] += V[k]*cellOpen_[k];
        if (fs)
        {
            ga[t] += alpha[k]*V[k]*cellOpen_[k];
            if (k != t)
            {
                gas[t] += alpha[k]*V[k]*cellOpen_[k];
            }
            else
            {
                full[t] = alpha[k] >= 1 - 1e-9;
            }
        }
        gp[t] += mk*U[k];
        gs[t] += mk*(sigma[k] - hydrostaticJump(rho[k], C[k] - C[t], g, t));
        ge[t] += mk*epsP[k];
        gq[t] += mk*epsPEq[k];
        if (pcf[k] > 0)
        {
            // only loaded material (pc 0: not yet loaded)
            gpc[t] += mk*pcf[k];
            gpm[t] += mk;
        }
    };

    forAll(mixTo_, celli)
    {
        const label t = mixTo_[celli];
        if (t < 0) continue;
        if (!isTarget[t])
        {
            isTarget[t] = true;
            add(t, t);
        }
        add(celli, t);
    }

    auto set = [&](const label k, const label t)
    {
        if (fs && (gm[t] <= 0 || ga[t] <= 0))
        {
            // Empty group (free surface, WP 4.3c)
            rho[k] = 0;
            alpha[k] = 0;
            U[k] = Zero;
            sigma[k] = Zero;
            epsP[k] = Zero;
            epsPEq[k] = 0;
            pcf[k] = 0;
            return;
        }
        scalar r = gm[t]/gV[t];
        if
        (
            fs && full[t] && wallBody_[t] < 0 && gas[t] <= 1e-9*gV[t]
         && ga[t] < gV[t]*(1 - 1e-12)
        )
        {
            // Empty slivers (decisions 0092, 0094): small cells that hold
            // no material (a body just above the surface) stay empty and a
            // full target the body does not cut stays full, so a full cell
            // below a sliver does not turn partly filled and contact starts
            // when the body reaches the material, not a quarter cell early.
            // All the mass stays in the target (exact conservation).
            if (k != t)
            {
                rho[k] = 0;
                alpha[k] = 0;
                U[k] = gp[t]/gm[t];
                sigma[k] = Zero;
                epsP[k] = Zero;
                epsPEq[k] = 0;
                pcf[k] = 0;
                return;
            }
            r = gm[t]/(V[t]*cellOpen_[t]);
        }
        rho[k] = r;
        U[k] = gp[t]/gm[t];
        forAll(passengers_, j)
        {
            passengers_[j].primitiveFieldRef()[k] = gf[j][t]/gm[t];
        }
        sigma[k] =
            gs[t]/gm[t] + hydrostaticJump(r, C[k] - C[t], g, t);
        epsP[k] = ge[t]/gm[t];
        epsPEq[k] = gq[t]/gm[t];
        pcf[k] = gpm[t] > 0 ? gpc[t]/gpm[t] : 0;
        if (fs)
        {
            const scalar a = r*ga[t]/gm[t];
            // more material than open volume: clipped (its mass stays,
            // compressed)
            alpha[k] = a >= 1 - 1e-15 ? 1 : max(a, scalar(0));
            if (movingWalls_)
            {
                squeeze(a, sigma[k]);
            }
        }
    };
    forAll(mixTo_, celli)
    {
        const label t = mixTo_[celli];
        if (t >= 0 && (fs || gm[t] > 0))
        {
            set(celli, t);
        }
    }
    forAll(isTarget, t)
    {
        if (isTarget[t] && (fs || gm[t] > 0))
        {
            set(t, t);
        }
    }
    if (wallLines_)
    {
        lineGroups();
    }
    else if (wallExtrap_)
    {
        // Wall stress extrapolation (decision 0142): a target with one
        // small cell beside it across the wall direction keeps the group's
        // linear stress slope from the next cell inward (mean unchanged),
        // so the wall cell is not flattened by the mixing
        labelList nSmall(mesh.nCells(), 0);
        forAll(mixTo_, celli)
        {
            if (mixTo_[celli] >= 0) ++nSmall[mixTo_[celli]];
        }
        forAll(mixTo_, celli)
        {
            const label t = mixTo_[celli];
            if (t < 0 || nSmall[t] != 1 || mixTo_[t] >= 0) continue;
            if (!(fs || gm[t] > 0)) continue;
            const vector dd(C[celli] - C[t]);
            if (mag(dd & g) > 1e-6*mag(dd)*mag(g)) continue;
            const vector dHat(dd/mag(dd));
            symmTensor G, sg;
            scalar xg;
            if (wallSlope(sigma, celli, dHat, G, xg, sg))
            {
                sigma[t] = sg + G*((C[t] & dHat) - xg);
                sigma[celli] = sg + G*((C[celli] & dHat) - xg);
            }
        }
        // Groups of several small cells (a corner: decision 0143): the
        // same slope along the one horizontal direction in which small
        // cells sit beside the target; every member takes the line's value
        // at its own position (mean unchanged)
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        forAll(mixTo_, t)
        {
            if (nSmall[t] < 2 || mixTo_[t] >= 0) continue;
            if (!(fs || gm[t] > 0)) continue;
            vector dHat(Zero);
            bool ok = true;
            DynamicList<label> members(4);
            for (const label facei : mesh.cells()[t])
            {
                if (!mesh.isInternalFace(facei)) continue;
                const label nb = own[facei] == t ? nei[facei] : own[facei];
                if (mixTo_[nb] != t) continue;
                members.append(nb);
                const vector dd(C[nb] - C[t]);
                if (mag(dd & g) > 1e-6*mag(dd)*mag(g)) continue;
                const vector d(dd/mag(dd));
                if (magSqr(dHat) > 0 && (d & dHat) < 0.99)
                {
                    ok = false;     // small cells on two sides
                }
                dHat = d;
            }
            if (!ok || magSqr(dHat) == 0 || members.size() != nSmall[t])
            {
                continue;
            }
            symmTensor G, sg;
            scalar xg;
            if (wallSlope(sigma, t, dHat, G, xg, sg))
            {
                sigma[t] = sg + G*((C[t] & dHat) - xg);
                for (const label c : members)
                {
                    sigma[c] = sg + G*((C[c] & dHat) - xg);
                }
            }
        }
    }
    rho_.correctBoundaryConditions();
    U_.correctBoundaryConditions();
    sigma_.correctBoundaryConditions();
    epsP_.correctBoundaryConditions();
    epsPEq_.correctBoundaryConditions();
    if (pc_.valid())
    {
        pc_().correctBoundaryConditions();
    }
    if (fs)
    {
        alpha_.correctBoundaryConditions();
    }
    forAll(passengers_, j)
    {
        passengers_[j].correctBoundaryConditions();
    }
}


Foam::vector Foam::eulerianSolid::bodyForce(const label b) const
{
    return returnReduce(bodyForce_[b], sumOp<vector>());
}


Foam::vector Foam::eulerianSolid::bodyMoment
(
    const label b,
    const point& c
) const
{
    vector M(Zero);
    if (wallForce_.size() == wallBody_.size())
    {
        const vectorField& C = mesh_.C().primitiveField();
        forAll(wallForce_, celli)
        {
            if (wallBody_[celli] == b)
            {
                M += (C[celli] - c) ^ wallForce_[celli];
            }
        }
    }
    return returnReduce(M, sumOp<vector>());
}


Foam::scalar Foam::eulerianSolid::bodyMassIn(const label b) const
{
    return returnReduce(bodyMassIn_[b], sumOp<scalar>());
}


Foam::label Foam::eulerianSolid::nSmallCells() const
{
    label n = 0;
    if (immersed_)
    {
        forAll(cellOpen_, celli)
        {
            if (cellOpen_[celli] > 0 && cellOpen_[celli] < smallOpen) ++n;
        }
    }
    return returnReduce(n, sumOp<label>());
}


Foam::label Foam::eulerianSolid::nUnmixed() const
{
    return returnReduce(nUnmixed_, sumOp<label>());
}



void Foam::eulerianSolid::setMovingWalls(const bool moving)
{
    if (moving && !freeSurface_)
    {
        FatalErrorInFunction
            << "moving rigid bodies need freeSurface yes in "
            << "materialProperties: a cell a body uncovers starts empty "
            << "(WP 4.3b, decision 0053)" << exit(FatalError);
    }
    movingWalls_ = moving;
}


void Foam::eulerianSolid::squeeze(const scalar a, symmTensor& s) const
{
    if (a > 1)
    {
        const scalar K =
            material().waveModulus() - 4.0*material().shearModulus()/3.0;
        s -= K*Foam::log(a)*symmTensor::I;
    }
}


void Foam::eulerianSolid::moveImmersedWalls
(
    const volScalarField& alphaBody,
    const surfaceScalarField& faceOpen,
    const volVectorField& wallVelocity,
    const labelList& cellBody
)
{
    if (!movingWalls_ || !immersed_)
    {
        FatalErrorInFunction
            << "call setImmersedWalls and setMovingWalls(true) first"
            << exit(FatalError);
    }

    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const label nCells = mesh.nCells();

    // Content of each cell after the remap, which mapped onto the open
    // volume the bodies leave (vTarget_; the old open volume if no remap
    // ran since the last update)
    const scalarField Vold
    (
        vTarget_.size() == nCells ? vTarget_ : openVolume()()
    );
    const scalarField m(rho_.primitiveField()*Vold);
    const scalarField mV(alpha_.primitiveField()*Vold);
    const vectorField p(m*U_.primitiveField());
    const symmTensorField sig(sigma_.primitiveField());
    const symmTensorField eP(epsP_.primitiveField());
    const scalarField eQ(epsPEq_.primitiveField());
    const scalarField ePc
    (
        pc_.valid()
      ? scalarField(pc_().primitiveField())
      : scalarField(nCells, Zero)
    );
    const labelList oldMix(mixTo_);
    vTarget_.clear();

    // Cut cells at the new pose (covered cells: no material, ghosts)
    setImmersedWalls
    (
        alphaBody, faceOpen, wallVelocity, cellBody, bodyNames_,
        bodyFrictionDeg_, false
    );
    const scalarField Vo(openVolume());

    scalarField& rho = rho_.primitiveFieldRef();
    scalarField& alpha = alpha_.primitiveFieldRef();
    vectorField& U = U_.primitiveFieldRef();
    symmTensorField& sigma = sigma_.primitiveFieldRef();
    symmTensorField& epsP = epsP_.primitiveFieldRef();
    scalarField& epsPEq = epsPEq_.primitiveFieldRef();
    // compaction cap history (WP K.4): handled as epsPEq; a dummy without cap
    scalarField pcNone(pc_.valid() ? 0 : mesh.nCells(), Zero);
    scalarField& pcf = pc_.valid() ? pc_().primitiveFieldRef() : pcNone;

    // Open cells keep their content; a cell the body leaves starts empty
    scalarField gm(m), gmV(mV);
    vectorField gp(p);
    symmTensorField gs(m*sig), ge(m*eP);
    scalarField gq(m*eQ), gpc(m*ePc);
    scalarField gpm(m*pos(ePc - SMALL));   // mass of loaded material
    forAll(Vo, celli)
    {
        if (Vo[celli] > 0) continue;
        gm[celli] = 0;
        gmV[celli] = 0;
        gp[celli] = Zero;
        gs[celli] = Zero;
        ge[celli] = Zero;
        gq[celli] = 0;
        gpc[celli] = 0;
        gpm[celli] = 0;
    }

    // A cell the body now covers hands its content to an open neighbour:
    // the cell it was mixed with, else the face neighbour with the largest
    // open volume, stepping through covered cells (up to 3 steps)
    const cellList& cells = mesh.cells();
    forAll(Vo, celli)
    {
        // (a member of a mixing group may hold a small negative amount,
        // overdrawn in the remap: handed over all the same)
        if (Vo[celli] > 0 || m[celli] == 0) continue;
        label r = oldMix[celli] >= 0 && Vo[oldMix[celli]] > 0 ? oldMix[celli] : -1;
        label cur = celli, prev = -1;
        for (label hop = 0; hop < 4 && r < 0; ++hop)
        {
            scalar best = 0;
            label next = -1;
            for (const label facei : cells[cur])
            {
                if (facei >= mesh.nInternalFaces()) continue;
                const label other = own[facei] == cur ? nei[facei] : own[facei];
                if (other == prev || other == celli) continue;
                if (Vo[other] > best)
                {
                    best = Vo[other];
                    r = other;
                }
                else if (Vo[other] <= 0 && next < 0)
                {
                    next = other;
                }
            }
            if (r < 0)
            {
                if (next < 0) break;
                prev = cur;
                cur = next;
            }
        }
        if (r < 0)
        {
            lostMass_ += m[celli];
            continue;
        }
        ++nHandOver_;
        gm[r] += m[celli];
        gmV[r] += mV[celli];
        gp[r] += p[celli];
        gs[r] += m[celli]*sig[celli];
        ge[r] += m[celli]*eP[celli];
        gq[r] += m[celli]*eQ[celli];
        gpc[r] += m[celli]*ePc[celli];
        gpm[r] += ePc[celli] > 0 ? m[celli] : 0;
    }

    // Members of a mixing group are clipped only after mixing
    boolList grouped(Vo.size(), false);
    forAll(mixTo_, celli)
    {
        if (mixTo_[celli] >= 0)
        {
            grouped[celli] = grouped[mixTo_[celli]] = true;
        }
    }
    forAll(Vo, celli)
    {
        if (Vo[celli] <= 0) continue;    // covered: set by setImmersedWalls
        const scalar mk = gm[celli];
        if (grouped[celli])
        {
            // mixed next: kept as they are, overdrawn or overfilled
            rho[celli] = mk/Vo[celli];
            alpha[celli] = gmV[celli]/Vo[celli];
            if (mk != 0)
            {
                U[celli] = gp[celli]/mk;
                sigma[celli] = gs[celli]/mk;
                epsP[celli] = ge[celli]/mk;
                epsPEq[celli] = gq[celli]/mk;
                pcf[celli] = gpm[celli] > 0 ? gpc[celli]/gpm[celli] : 0;
            }
            else
            {
                U[celli] = wallU_[celli];
                sigma[celli] = Zero;
                epsP[celli] = Zero;
                epsPEq[celli] = 0;
                pcf[celli] = 0;
            }
            continue;
        }
        if (mk <= 0 || gmV[celli] <= 0)
        {
            rho[celli] = 0;
            alpha[celli] = 0;
            U[celli] = wallU_[celli];
            sigma[celli] = Zero;
            epsP[celli] = Zero;
            epsPEq[celli] = 0;
            pcf[celli] = 0;
            continue;
        }
        rho[celli] = mk/Vo[celli];
        // material volume kept; more than the open volume: clipped (its
        // mass stays, compressed, and feels it: decision 0188)
        const scalar a = gmV[celli]/Vo[celli];
        alpha[celli] = a >= 1 - 1e-15 ? 1 : a;
        U[celli] = gp[celli]/mk;
        sigma[celli] = gs[celli]/mk;
        epsP[celli] = ge[celli]/mk;
        epsPEq[celli] = gq[celli]/mk;
        pcf[celli] = gpm[celli] > 0 ? gpc[celli]/gpm[celli] : 0;
        squeeze(a, sigma[celli]);
    }
    alphaL_ = alpha;

    rho_.correctBoundaryConditions();
    alpha_.correctBoundaryConditions();
    U_.correctBoundaryConditions();
    sigma_.correctBoundaryConditions();
    epsP_.correctBoundaryConditions();
    epsPEq_.correctBoundaryConditions();
    if (pc_.valid())
    {
        pc_().correctBoundaryConditions();
    }

    mixSmallCells();
    fillCovered();
}


Foam::scalar Foam::eulerianSolid::lostMass() const
{
    return returnReduce(lostMass_, sumOp<scalar>());
}


Foam::label Foam::eulerianSolid::nHandOver() const
{
    return returnReduce(nHandOver_, sumOp<label>());
}


// ************************************************************************* //
