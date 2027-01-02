/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-14, celFoam 2.4.0 of 2026-12-31

    eulerianSolid::remap (WP 2.4): see eulerianSolid.H and
    docs/decisions/0014-lagrange-remap-contract.md (what remap receives) and
    docs/decisions/0017-remap-cpp.md (how it is done).

    One unsplit, face-based, second-order remap on any fvMesh:

    1. Cell "material velocity" uC: least-squares fit of the face fluxes,
       sum_f (uC.S_f - phiL_f)^2 -> min. Exact for a translation; in 1D it is
       the mean of the two face velocities, so the Lagrangian centroid
       C + dt*uC is the exact 1D centroid.
    2. Face displacement d_f = dt*(tangential part of the mean uC of the two
       cells + phiL/|S| along the normal). The swept region of face f has
       volume dt*phiL and centroid Cf + d_f/2 (exact for a translation).
    3. Per field component, a least-squares gradient g on the Lagrangian
       centroids, limited by one scalar factor beta per cell (Barth-Jespersen
       form): for each face, t_f = bound/(g.d_PN), with bound the largest
       (g.d > 0) or smallest (g.d < 0) neighbour difference max/min(0, q_N - q)
       over all the cell's neighbours, d_PN between Lagrangian centroids.
       MC: min(1, 2 t_min), superbee: max(min(2 t_min, t_max),
       min(t_min, 2 t_max)), minmod: min(1, t_min), upwind: 0. On a uniform
       1D mesh t is the one-sided over the central slope, t_l + t_r = 2, and
       these are exactly the 1D limiters of prototype/lr1d*.py. beta is also
       capped so the value at every swept centroid the cell donates to stays
       in the neighbour range (never active in 1D). A change at round-off
       level sets no bound (decision 0213), one below 1e-3 of the largest
       of the cell a wider one (decision 0231). Using the neighbour range
       rather than each face's own difference keeps round-off in one
       direction from switching off the gradient in another.
    4. Donor value at the swept centroid; mass flux dm = dt*phiL*rho_f;
       velocity, stress and history per unit mass fluxed with dm.
    5. New state written as increments of the Lagrangian state, so a cell
       with no flux through any face keeps every value bit for bit.

    Non-coupled boundary faces (wall, symmetry, free surface, prescribed
    velocity): the Lagrange step's V_L includes their phiL, and the remap
    leaves that volume outside the fixed mesh, so material crosses them with
    the boundary cell's own (Lagrangian) values: outflow removes rho_L dt phiL
    of mass, inflow brings in the cell's own state (first order, zero
    gradient). Walls and symmetry planes have phiL = 0. Coupled faces (processor, cyclic) are handled
    like internal faces with neighbour data exchanged through temporary
    volFields, so both sides compute the same flux (to round-off).
\*---------------------------------------------------------------------------*/

#include "eulerianSolid.H"
#include "calculatedFvPatchFields.H"
#include "celMuI.H"

// * * * * * * * * * * * * * * * Local helpers * * * * * * * * * * * * * * //

namespace Foam
{
namespace remapDetail
{

// Relative size below which g.d counts as zero (direction normal to the
// gradient): such faces do not constrain the limiter.
static const scalar perpTol = 1e-10;

// Extrapolated change, relative to the value, below which it is round-off and
// does not constrain the limiter either: two equal neighbours that differ in
// the last digits would switch off the gradient in the other directions,
// which are real (decision 0213)
static const scalar roundOff = 1e-12;

// An extrapolated change smaller than this part of the largest one of the cell
// may leave the range of the neighbours by what it falls short of that part. A
// row of cells at a floor or a surface is the end of the range: there a
// difference of 1e-6 along the row, towards a neighbour that is equal or
// beyond, took the real gradient across the row away (decision 0231)
static const scalar sideways = 1e-3;

// Keep the face masses of a remap (WP F.3, decision 0128): internal faces
// and coupled patches, out of the owner / local cell
static void keepRemapMass
(
    Foam::autoPtr<Foam::surfaceScalarField>& keep,
    const Foam::scalarField& dmInt,
    const Foam::List<Foam::scalarField>& dmPatch
)
{
    using namespace Foam;
    if (!keep)
    {
        return;
    }
    surfaceScalarField& m = keep.ref();
    m.primitiveFieldRef() = dmInt;
    forAll(m.boundaryField(), patchi)
    {
        scalarField& pm = m.boundaryFieldRef()[patchi];
        if (m.boundaryField()[patchi].coupled() && dmPatch[patchi].size())
        {
            pm = dmPatch[patchi];
        }
        else
        {
            pm = 0;
        }
    }
}

// Relative size below which a face flux counts as round-off noise
static const scalar fluxTol = 1e-10;

// With flowImpedance (WP 3.6c2, decision 0044): a cell whose void fraction
// is below this is full. In stiff material the top cell of a flowing layer
// opens 1e-9 to 1e-5 of void from round-off and wave noise; without the
// tolerance every such void switches it to the partly filled rules (first
// order, no flow viscosity, leaning slab) and back, which kicks its stress
static const scalar nearlyFull = 1e-4;

// ... but only while the snap keeps the material within this fraction of
// the density its stress implies, rho0 (1 + p/K) (WP 3.6d, decision 0045).
// Each snap adds up to nearlyFull of material volume. Above an open outlet
// the converging flow opens about 1e-6 of void per step; snapped every
// step, that material stayed full and stressed instead of loosening: the
// 1 MPa discharge slowed by a fifth and at 10 MPa the stream inflated to
// half its density
static const scalar nearlyFullRho = 1e-3;

//- Limiter types, see the file header
enum class limiterType { upwind, minmod, MC, superbee };

static limiterType limiterFromWord(const word& name, const dictionary& dict)
{
    if (name == "upwind") return limiterType::upwind;
    if (name == "minmod") return limiterType::minmod;
    if (name == "MC") return limiterType::MC;
    if (name == "superbee") return limiterType::superbee;

    FatalIOErrorInFunction(dict)
        << "Unknown remap limiter " << name
        << ". Valid: upwind minmod MC superbee" << exit(FatalIOError);
    return limiterType::upwind;
}


//- Limiter factor beta from the smallest and largest face ratio t (>= 0)
static inline scalar beta(limiterType lim, scalar tMin, scalar tMax)
{
    switch (lim)
    {
        case limiterType::upwind:
            return 0;
        case limiterType::minmod:
            return min(scalar(1), tMin);
        case limiterType::MC:
            return min(scalar(1), 2*tMin);
        case limiterType::superbee:
            return max(min(2*tMin, tMax), min(tMin, 2*tMax));
    }
    return 0;
}


//- Neighbour-cell values of a cell list across every coupled patch
//  (processor, cyclic). Empty fields for other patches.
template<class Type>
static List<Field<Type>> neighbourValues
(
    const fvMesh& mesh,
    const Field<Type>& cellValues
)
{
    GeometricField<Type, fvPatchField, volMesh> f
    (
        IOobject
        (
            "remapNeighbour",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh,
        dimensioned<Type>(dimless, Zero),
        fvPatchFieldBase::calculatedType()
    );
    f.primitiveFieldRef() = cellValues;
    f.correctBoundaryConditions();

    List<Field<Type>> nbr(mesh.boundary().size());
    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            nbr[patchi] = f.boundaryField()[patchi].patchNeighbourField();
        }
    }
    return nbr;
}


//- Geometry of one remap: everything that does not depend on the field
struct remapGeometry
{
    //- Lagrangian centroid differences P -> N, internal faces
    vectorField dInt;

    //- Same for each coupled patch (empty for others)
    List<vectorField> dPatch;

    //- Inverse least-squares matrix per cell
    symmTensorField DInv;

    //- Swept-region centroid minus the donor's Lagrangian centroid
    vectorField rInt;
    List<vectorField> rPatch;

    //- Faces whose flux is not round-off: |phiL| > fluxTol * sum|phiL| of
    //  the donor cell. Only these cap the donor's gradient (a face whose
    //  flux is round-off noise would switch the cap on and off at random)
    boolList fluxInt;
    List<boolList> fluxPatch;

    //- Directions without cells (2D): gradient component forced to 0
    vector emptyMask;
};


static remapGeometry makeGeometry
(
    const fvMesh& mesh,
    const surfaceScalarField& phi,
    const scalar dt
)
{
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const vectorField& Cf = mesh.Cf().primitiveField();
    const scalarField& phiI = phi.primitiveField();
    const label nCells = mesh.nCells();
    const fvBoundaryMesh& bm = mesh.boundary();

    // Directions without cells (empty in 2D): regularise and mask
    const Vector<label>& geomD = mesh.geometricD();
    vector mask(Zero);
    symmTensor emptyId(Zero);
    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        mask[cmpt] = (geomD[cmpt] < 0 ? 0 : 1);
    }
    if (geomD.x() < 0) emptyId.xx() = 1;
    if (geomD.y() < 0) emptyId.yy() = 1;
    if (geomD.z() < 0) emptyId.zz() = 1;

    // 1. Cell velocity from the face fluxes (least squares)
    symmTensorField M(nCells, emptyId);
    vectorField b(nCells, Zero);
    forAll(own, facei)
    {
        const symmTensor SS(sqr(Sf[facei]));
        M[own[facei]] += SS;
        M[nei[facei]] += SS;
        b[own[facei]] += Sf[facei]*phiI[facei];
        b[nei[facei]] += Sf[facei]*phiI[facei];  // (-S)(-phi) for the neighbour
    }
    forAll(bm, patchi)
    {
        const fvPatch& p = bm[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pSf = p.Sf();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        forAll(fc, i)
        {
            M[fc[i]] += sqr(pSf[i]);
            b[fc[i]] += pSf[i]*pPhi[i];
        }
    }
    vectorField uC(nCells);
    forAll(uC, celli)
    {
        uC[celli] = cmptMultiply(mask, inv(M[celli]) & b[celli]);
    }
    const List<vectorField> uNbr(neighbourValues(mesh, uC));

    remapGeometry geo;
    geo.emptyMask = mask;

    // 2. Lagrangian centroid differences and the least-squares matrices
    const vectorField deltaI(mesh.delta()().primitiveField());
    symmTensorField D(nCells, emptyId);

    geo.dInt.setSize(own.size());
    geo.rInt.setSize(own.size());
    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        const vector d(deltaI[facei] + dt*(uC[N] - uC[P]));
        geo.dInt[facei] = d;
        const symmTensor wdd(sqr(d)/magSqr(d));
        D[P] += wdd;
        D[N] += wdd;

        // Swept centroid relative to the donor's Lagrangian centroid
        const vector n(Sf[facei]/magSf[facei]);
        const vector uMean(0.5*(uC[P] + uC[N]));
        const vector disp
        (
            dt*((uMean - (uMean & n)*n) + (phiI[facei]/magSf[facei])*n)
        );
        const vector xs(Cf[facei] + 0.5*disp);
        geo.rInt[facei] =
        (
            phiI[facei] > 0
          ? xs - (C[P] + dt*uC[P])
          : xs - (C[N] + dt*uC[N])
        );
    }

    geo.dPatch.setSize(bm.size());
    geo.rPatch.setSize(bm.size());
    forAll(bm, patchi)
    {
        const fvPatch& p = bm[patchi];
        const labelUList& fc = p.faceCells();

        if (p.coupled())
        {
            const vectorField pDelta(p.delta());
            const vectorField& pSf = p.Sf();
            const scalarField& pMagSf = p.magSf();
            const vectorField& pCf = p.Cf();
            const scalarField& pPhi = phi.boundaryField()[patchi];
            const vectorField& uN = uNbr[patchi];

            vectorField& dp = geo.dPatch[patchi];
            vectorField& rp = geo.rPatch[patchi];
            dp.setSize(fc.size());
            rp.setSize(fc.size());
            forAll(fc, i)
            {
                const label P = fc[i];
                const vector d(pDelta[i] + dt*(uN[i] - uC[P]));
                dp[i] = d;
                D[P] += sqr(d)/magSqr(d);

                const vector n(pSf[i]/pMagSf[i]);
                const vector uMean(0.5*(uC[P] + uN[i]));
                const vector disp
                (
                    dt*((uMean - (uMean & n)*n) + (pPhi[i]/pMagSf[i])*n)
                );
                const vector xs(pCf[i] + 0.5*disp);
                rp[i] =
                (
                    pPhi[i] > 0
                  ? xs - (C[P] + dt*uC[P])
                  : xs - (C[P] + pDelta[i] + dt*uN[i])
                );
            }
        }
        else
        {
            // Mirror ghost cell across the face (zero-gradient side):
            // regularises the fit next to walls and symmetry planes.
            const vectorField nf(p.nf());
            const vectorField& pCf = p.Cf();
            forAll(fc, i)
            {
                const vector d(2*(nf[i] & (pCf[i] - C[fc[i]]))*nf[i]);
                if (magSqr(d) > VSMALL)
                {
                    D[fc[i]] += sqr(d)/magSqr(d);
                }
            }
        }
    }

    // Faces carrying more than round-off flux, relative to the donor cell
    scalarField sumAbs(nCells, Zero);
    forAll(own, facei)
    {
        sumAbs[own[facei]] += mag(phiI[facei]);
        sumAbs[nei[facei]] += mag(phiI[facei]);
    }
    forAll(bm, patchi)
    {
        const labelUList& fc = bm[patchi].faceCells();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        forAll(fc, i)
        {
            sumAbs[fc[i]] += mag(pPhi[i]);
        }
    }
    geo.fluxInt.setSize(own.size());
    forAll(own, facei)
    {
        const label donor = (phiI[facei] > 0 ? own[facei] : nei[facei]);
        geo.fluxInt[facei] = mag(phiI[facei]) > fluxTol*sumAbs[donor];
    }
    geo.fluxPatch.setSize(bm.size());
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        boolList& fp = geo.fluxPatch[patchi];
        fp.setSize(fc.size());
        forAll(fc, i)
        {
            fp[i] = pPhi[i] > fluxTol*sumAbs[fc[i]];
        }
    }

    geo.DInv.setSize(nCells);
    forAll(D, celli)
    {
        geo.DInv[celli] = inv(D[celli]);
    }

    return geo;
}


//- Limited gradient of one scalar component on the Lagrangian centroids
static vectorField limitedGradient
(
    const fvMesh& mesh,
    const remapGeometry& geo,
    const surfaceScalarField& phi,
    const scalarField& q,
    const List<scalarField>& qNbr,
    const limiterType lim
)
{
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const fvBoundaryMesh& bm = mesh.boundary();
    const label nCells = mesh.nCells();

    vectorField g(nCells, Zero);
    if (lim == limiterType::upwind)
    {
        return g;
    }

    // Least squares, weights 1/|d|^2 (ghost cells add nothing to b: dq = 0)
    vectorField b(nCells, Zero);
    forAll(own, facei)
    {
        const vector& d = geo.dInt[facei];
        const vector wdq(d*(q[nei[facei]] - q[own[facei]])/magSqr(d));
        b[own[facei]] += wdq;
        b[nei[facei]] += wdq;
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& dp = geo.dPatch[patchi];
        const scalarField& qn = qNbr[patchi];
        forAll(fc, i)
        {
            b[fc[i]] += dp[i]*(qn[i] - q[fc[i]])/magSqr(dp[i]);
        }
    }
    forAll(g, celli)
    {
        g[celli] = cmptMultiply(geo.emptyMask, geo.DInv[celli] & b[celli]);
    }

    // Range of the neighbours: dMax = max(0, q_N - q), dMin = min(0, q_N - q)
    scalarField dMax(nCells, Zero);
    scalarField dMin(nCells, Zero);
    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        const scalar dq = q[N] - q[P];
        dMax[P] = max(dMax[P], dq);
        dMin[P] = min(dMin[P], dq);
        dMax[N] = max(dMax[N], -dq);
        dMin[N] = min(dMin[N], -dq);
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const scalarField& qn = qNbr[patchi];
        forAll(fc, i)
        {
            const scalar dq = qn[i] - q[fc[i]];
            dMax[fc[i]] = max(dMax[fc[i]], dq);
            dMin[fc[i]] = min(dMin[fc[i]], dq);
        }
    }

    // Largest extrapolated change of each cell, to the midpoints below
    scalarField eMax(nCells, Zero);
    forAll(own, facei)
    {
        const vector& d = geo.dInt[facei];
        const label P = own[facei];
        const label N = nei[facei];
        eMax[P] = max(eMax[P], mag(0.5*(g[P] & d)));
        eMax[N] = max(eMax[N], mag(0.5*(g[N] & d)));
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& dp = geo.dPatch[patchi];
        forAll(fc, i)
        {
            eMax[fc[i]] = max(eMax[fc[i]], mag(0.5*(g[fc[i]] & dp[i])));
        }
    }

    // Allowed fraction r = (bound)/(g.x) of an extrapolation g.x, x the
    // offset from the cell's Lagrangian centroid
    auto ratio = [&](const label celli, const scalar e) -> scalar
    {
        const scalar slack = max(sideways*eMax[celli] - mag(e), scalar(0));
        return ((e > 0 ? dMax[celli] : -dMin[celli]) + slack)/mag(e);
    };

    // Face ratios at the midpoints between Lagrangian centroids (in 1D on a
    // uniform mesh r = 2 t with t the one-sided over the central slope)
    scalarField rMin(nCells, GREAT);
    scalarField rMax(nCells, -GREAT);
    auto addFace = [&](const label celli, const vector& d)
    {
        const scalar e = 0.5*(g[celli] & d);
        if
        (
            mag(e) <= 0.5*perpTol*mag(g[celli])*mag(d)
         || mag(e) <= roundOff*mag(q[celli])
         || mag(e) < ROOTVSMALL
        )
        {
            // Face (nearly) normal to the gradient, or a vanishing gradient.
            // The absolute test catches a subnormal g, whose relative
            // tolerance underflows to 0 (WP 2.4b: 0.5 g.d rounded to -0 and
            // the ratio divided by zero)
            return;
        }
        const scalar r = ratio(celli, e);
        rMin[celli] = min(rMin[celli], r);
        if (mag(e) > sideways*eMax[celli])
        {
            rMax[celli] = max(rMax[celli], r);
        }
    };

    // Extra cap: the value at each swept centroid this cell donates to stays
    // within the neighbour range (weaker than the midpoint bound in 1D)
    scalarField cap(nCells, GREAT);
    auto addSwept = [&](const label celli, const vector& x)
    {
        const scalar e = g[celli] & x;
        if
        (
            mag(e) <= perpTol*mag(g[celli])*mag(x)
         || mag(e) <= roundOff*mag(q[celli])
         || mag(e) < ROOTVSMALL
        )
        {
            return;
        }
        cap[celli] = min(cap[celli], ratio(celli, e));
    };

    const scalarField& phiI = phi.primitiveField();
    forAll(own, facei)
    {
        addFace(own[facei], geo.dInt[facei]);
        addFace(nei[facei], -geo.dInt[facei]);
        if (geo.fluxInt[facei])
        {
            addSwept
            (
                phiI[facei] > 0 ? own[facei] : nei[facei],
                geo.rInt[facei]
            );
        }
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& dp = geo.dPatch[patchi];
        forAll(fc, i)
        {
            addFace(fc[i], dp[i]);
            if (geo.fluxPatch[patchi][i])
            {
                addSwept(fc[i], geo.rPatch[patchi][i]);
            }
        }
    }

    forAll(g, celli)
    {
        if (rMax[celli] < 0)
        {
            g[celli] = Zero;    // no face along the gradient
        }
        else
        {
            g[celli] *= min
            (
                beta(lim, 0.5*rMin[celli], 0.5*rMax[celli]),
                cap[celli]
            );
        }
    }

    return g;
}


//- Material that goes with the stress exchanged along the faces (decision
//  0210). It takes the stress of the cell it enters: with its own it would
//  raise the pressure of the two cells together by a second-order amount in
//  every step, and the exchange would work more in one direction. So its part
//  of the stress flux is taken off again, with its own donor: the total flux
//  may go the other way
struct exchangedMaterial
{
    //- Volume rate, out of the owner / local cell
    const surfaceScalarField* v = nullptr;

    //- Mass per step
    scalarField dmInt;
    List<scalarField> dmPatch;

    //- Value of the field in hand at the swept centroid, from its donor
    scalarField qInt;
    List<scalarField> qPatch;

    //- With the density in hand: the masses
    void setMass(const scalar dt)
    {
        dmInt = dt*v->primitiveField()*qInt;
        dmPatch.setSize(qPatch.size());
        forAll(qPatch, patchi)
        {
            if (qPatch[patchi].size())
            {
                dmPatch[patchi] = dt*v->boundaryField()[patchi]*qPatch[patchi];
            }
        }
    }
};


//- Donor value of one component at the swept centroid of every face with
//  flux: internal faces and coupled patch faces
static void faceValues
(
    const fvMesh& mesh,
    const remapGeometry& geo,
    const surfaceScalarField& phi,
    const scalarField& q,
    const limiterType lim,
    scalarField& qfInt,
    List<scalarField>& qfPatch,
    const scalarField* smooth = nullptr,
    exchangedMaterial* exchanged = nullptr
)
{
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const fvBoundaryMesh& bm = mesh.boundary();
    const scalarField& phiI = phi.primitiveField();

    const List<scalarField> qNbr(neighbourValues(mesh, q));
    vectorField g(limitedGradient(mesh, geo, phi, q, qNbr, lim));
    if (smooth)
    {
        // Free surface: first order unless the cell and its neighbours
        // are full (decision 0021 rule 6)
        forAll(g, celli)
        {
            if ((*smooth)[celli] < 0.5)
            {
                g[celli] = Zero;
            }
        }
    }
    const List<vectorField> gNbr(neighbourValues(mesh, g));

    qfInt.setSize(own.size());
    forAll(own, facei)
    {
        const label donor = (phiI[facei] > 0 ? own[facei] : nei[facei]);
        qfInt[facei] = q[donor] + (g[donor] & geo.rInt[facei]);
    }

    qfPatch.setSize(bm.size());
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        const vectorField& rp = geo.rPatch[patchi];
        scalarField& qf = qfPatch[patchi];
        qf.setSize(fc.size());
        forAll(fc, i)
        {
            qf[i] =
            (
                pPhi[i] > 0
              ? q[fc[i]] + (g[fc[i]] & rp[i])
              : qNbr[patchi][i] + (gNbr[patchi][i] & rp[i])
            );
        }
    }

    if (!exchanged)
    {
        return;
    }
    // The same point of the face seen from the donor of the exchanged material
    const scalarField& xI = exchanged->v->primitiveField();
    exchanged->qInt.setSize(own.size());
    forAll(own, facei)
    {
        const bool fromP = xI[facei] > 0;
        const label donor = (fromP ? own[facei] : nei[facei]);
        vector rx(geo.rInt[facei]);
        if (fromP != (phiI[facei] > 0))
        {
            rx += (fromP ? geo.dInt[facei] : -geo.dInt[facei]);
        }
        exchanged->qInt[facei] = q[donor] + (g[donor] & rx);
    }
    exchanged->qPatch.setSize(bm.size());
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        const scalarField& pX = exchanged->v->boundaryField()[patchi];
        const vectorField& rp = geo.rPatch[patchi];
        const vectorField& dp = geo.dPatch[patchi];
        scalarField& qx = exchanged->qPatch[patchi];
        qx.setSize(fc.size());
        forAll(fc, i)
        {
            const bool fromP = pX[i] > 0;
            vector rx(rp[i]);
            if (fromP != (pPhi[i] > 0))
            {
                rx += (fromP ? dp[i] : -dp[i]);
            }
            qx[i] =
            (
                fromP
              ? q[fc[i]] + (g[fc[i]] & rx)
              : qNbr[patchi][i] + (gNbr[patchi][i] & rx)
            );
        }
    }
}


//- Remap one mass-weighted component: q <- (m q - sum dm q_f)/m_new
static void remapMassWeighted
(
    const fvMesh& mesh,
    const remapGeometry& geo,
    const surfaceScalarField& phi,
    const scalarField& dmInt,
    const List<scalarField>& dmPatch,
    const scalarField& mNew,
    const limiterType lim,
    scalarField& q,
    const scalarField* smooth = nullptr,
    const List<scalarField>* qIn = nullptr,
    exchangedMaterial* exchanged = nullptr
)
{
    scalarField qfInt;
    List<scalarField> qfPatch;
    faceValues(mesh, geo, phi, q, lim, qfInt, qfPatch, smooth, exchanged);

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const fvBoundaryMesh& bm = mesh.boundary();

    // sum over the cell's faces of dm_out*(q_f - q), from the old q
    scalarField sumF(q.size(), Zero);
    forAll(own, facei)
    {
        const scalar dm = dmInt[facei];
        if (dm == 0) continue;
        sumF[own[facei]] += dm*(qfInt[facei] - q[own[facei]]);
        sumF[nei[facei]] -= dm*(qfInt[facei] - q[nei[facei]]);
    }
    forAll(bm, patchi)
    {
        // Inflow through an open inlet brings the inlet's value (WP 3.7a)
        const bool inlet =
            !bm[patchi].coupled() && qIn && (*qIn)[patchi].size();
        if (!bm[patchi].coupled() && !inlet) continue;
        const scalarField& qf = inlet ? (*qIn)[patchi] : qfPatch[patchi];
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            const scalar dm = dmPatch[patchi][i];
            if (dm == 0) continue;
            sumF[fc[i]] += dm*(qf[i] - q[fc[i]]);
        }
    }
    if (exchanged)
    {
        const exchangedMaterial& x = *exchanged;
        forAll(own, facei)
        {
            const scalar dm = x.dmInt[facei];
            if (dm == 0) continue;
            sumF[own[facei]] -= dm*(x.qInt[facei] - q[own[facei]]);
            sumF[nei[facei]] += dm*(x.qInt[facei] - q[nei[facei]]);
        }
        forAll(x.dmPatch, patchi)
        {
            const labelUList& fc = bm[patchi].faceCells();
            forAll(x.dmPatch[patchi], i)
            {
                const scalar dm = x.dmPatch[patchi][i];
                if (dm == 0) continue;
                sumF[fc[i]] -= dm*(x.qPatch[patchi][i] - q[fc[i]]);
            }
        }
    }

    forAll(q, celli)
    {
        if (mNew[celli] <= 0)
        {
            q[celli] = 0;       // emptied (free surface only)
        }
        else if (sumF[celli] != 0)
        {
            q[celli] -= sumF[celli]/mNew[celli];
        }
    }
}


//- Remap every component of a volField, mass-weighted
template<class Type>
static void remapField
(
    const fvMesh& mesh,
    const remapGeometry& geo,
    const surfaceScalarField& phi,
    const scalarField& dmInt,
    const List<scalarField>& dmPatch,
    const scalarField& mNew,
    const limiterType lim,
    GeometricField<Type, fvPatchField, volMesh>& f,
    const scalarField* smooth = nullptr,
    const List<Field<Type>>* fIn = nullptr,
    exchangedMaterial* exchanged = nullptr
)
{
    Field<Type>& fi = f.primitiveFieldRef();
    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; ++cmpt)
    {
        scalarField q(fi.component(cmpt));
        List<scalarField> qIn;
        if (fIn)
        {
            qIn.setSize(fIn->size());
            forAll(qIn, patchi)
            {
                qIn[patchi] = (*fIn)[patchi].component(cmpt);
            }
        }
        remapMassWeighted
        (
            mesh, geo, phi, dmInt, dmPatch, mNew, lim, q, smooth,
            fIn ? &qIn : nullptr, exchanged
        );
        fi.replace(cmpt, q);
    }
    f.correctBoundaryConditions();
}


} // End namespace remapDetail
} // End namespace Foam


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::HashTable<Foam::word> Foam::eulerianSolid::readRemapLimiters
(
    const dictionary& materialProperties
)
{
    // Defaults: decision 0013 item 5
    HashTable<word> lim;
    lim.set("rho", "MC");
    lim.set("U", "MC");
    lim.set("sigma", "MC");
    lim.set("epsP", "superbee");
    lim.set("epsPEq", "superbee");

    const dictionary* dictPtr = materialProperties.findDict("remapLimiters");
    if (dictPtr)
    {
        for (const entry& e : *dictPtr)
        {
            if (!lim.found(e.keyword()))
            {
                FatalIOErrorInFunction(*dictPtr)
                    << "Unknown field " << e.keyword()
                    << " in remapLimiters. Valid: " << lim.sortedToc()
                    << exit(FatalIOError);
            }
            const word name(e.stream());
            remapDetail::limiterFromWord(name, *dictPtr);   // validate
            lim.set(e.keyword(), name);
        }
    }
    return lim;
}


void Foam::eulerianSolid::remap(const scalar dt)
{
    using namespace remapDetail;

    if (freeSurface_)
    {
        remapFreeSurface(dt);
        if (staggered_)
        {
            staggeredRemap();
        }
        return;
    }

    const fvMesh& mesh = mesh_;
    const surfaceScalarField& phi = phiL_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const fvBoundaryMesh& bm = mesh.boundary();
    const scalarField& phiI = phi.primitiveField();

    auto lim = [&](const word& field)
    {
        return limiterFromWord(remapLimiter_[field], materialProperties_);
    };

    // Immersed walls (WP 4.3a): phiL carries only the open part of each
    // face; the geometry (cell velocity fit, swept centroids) uses the face
    // velocity, phiL over the open fraction (0 on closed faces, as a wall)
    if (immersed_)
    {
        fillCovered();
    }
    const scalarField Vo(openVolume());
    tmp<surfaceScalarField> tphiV(phi);
    if (immersed_)
    {
        const surfaceScalarField& fo = faceOpen_();
        tphiV = surfaceScalarField::New
        (
            "phiVel", IOobject::NO_REGISTER, phi
        );
        surfaceScalarField& pv = tphiV.ref();
        forAll(pv, facei)
        {
            pv[facei] = fo[facei] > 0 ? phi[facei]/fo[facei] : 0;
        }
        forAll(pv.boundaryField(), patchi)
        {
            scalarField& pp = pv.boundaryFieldRef()[patchi];
            const scalarField& pf = fo.boundaryField()[patchi];
            const scalarField& p0 = phi.boundaryField()[patchi];
            forAll(pp, i)
            {
                pp[i] = pf[i] > 0 ? p0[i]/pf[i] : 0;
            }
        }
    }
    const remapGeometry geo(makeGeometry(mesh, tphiV(), dt));

    // Lagrangian volume change dt*sum(phiL out), internal and coupled faces
    scalarField dVL(mesh.nCells(), Zero);
    forAll(own, facei)
    {
        dVL[own[facei]] += dt*phiI[facei];
        dVL[nei[facei]] -= dt*phiI[facei];
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        forAll(fc, i)
        {
            dVL[fc[i]] += dt*pPhi[i];
        }
    }

    // Mass fluxes dm = dt*phiL*rho_f (positive out of the owner / local cell)
    scalarField& rho = rho_.primitiveFieldRef();
    scalarField rhofInt;
    List<scalarField> rhofPatch;
    exchangedMaterial exchanged;
    if (exchangeV_)
    {
        exchanged.v = &exchangeV_();
    }
    faceValues
    (
        mesh, geo, phi, rho, lim("rho"), rhofInt, rhofPatch, nullptr,
        exchangeV_ ? &exchanged : nullptr
    );
    if (exchangeV_)
    {
        exchanged.setMass(dt);
    }

    scalarField dmInt(dt*phiI*rhofInt);
    List<scalarField> dmPatch(bm.size());
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        dmPatch[patchi] = dt*phi.boundaryField()[patchi]*rhofPatch[patchi];
    }

    keepRemapMass(remapMass_, dmInt, dmPatch);

    scalarField dmOut(mesh.nCells(), Zero);
    forAll(own, facei)
    {
        dmOut[own[facei]] += dmInt[facei];
        dmOut[nei[facei]] -= dmInt[facei];
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            dmOut[fc[i]] += dmPatch[patchi][i];
        }
    }

    // New density, written as an increment of the Lagrangian density:
    // (rho_L V_L - dmOut)/V = rho_L + (rho_L (V_L - V) - dmOut)/V
    scalar minRho = GREAT;
    forAll(rho, celli)
    {
        if (Vo[celli] <= 0)
        {
            continue;       // covered by a body (no open face)
        }
        if (dVL[celli] != 0 || dmOut[celli] != 0)
        {
            rho[celli] += (rho[celli]*dVL[celli] - dmOut[celli])/Vo[celli];
        }
        if (!immersed_ || cellOpen_[celli] >= smallOpen)
        {
            // a small cut cell may be overdrawn: its mixing group is not
            minRho = min(minRho, rho[celli]);
        }
    }
    reduce(minRho, minOp<scalar>());
    if (minRho <= 0)
    {
        FatalErrorInFunction
            << "Remap gave a non-positive density " << minRho
            << ": the material Courant number is too large for dt = " << dt
            << exit(FatalError);
    }
    rho_.correctBoundaryConditions();

    const scalarField mNew(rho*Vo);

    remapField(mesh, geo, phi, dmInt, dmPatch, mNew, lim("U"), U_);
    remapField
    (
        mesh, geo, phi, dmInt, dmPatch, mNew, lim("sigma"), sigma_, nullptr,
        static_cast<const List<symmTensorField>*>(nullptr),
        exchangeV_ ? &exchanged : nullptr
    );
    remapField(mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsP"), epsP_);
    remapField(mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsPEq"), epsPEq_);
    if (pc_.valid())
    {
        remapField(mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsPEq"), pc_());
    }
    forAll(passengers_, k)
    {
        remapField
        (
            mesh, geo, phi, dmInt, dmPatch, mNew,
            limiterFromWord(passengerLimiters_[k], materialProperties_),
            passengers_[k]
        );
    }

    if (immersed_)
    {
        mixSmallCells();
        fillCovered();
    }
}


void Foam::eulerianSolid::remapFreeSurface(const scalar dt)
{
    // Decision 0031 (decision 0021 rule 6 face by face on a Cartesian mesh).
    // The Lagrange step left rho = m/V_L (bulk), alphaL_ (material fraction
    // of V_L), lean_ and smooth_ (from the alpha at the start of the step).
    using namespace remapDetail;

    const fvMesh& mesh = mesh_;
    const surfaceScalarField& phi = phiL_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const fvBoundaryMesh& bm = mesh.boundary();
    const scalarField& phiI = phi.primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& dc = mesh.deltaCoeffs().primitiveField();

    // Loaded patches (decision 0220): the load keeps the material against
    // the patch. Material it presses in comes with the state of the cell
    // beside the patch; without this the compression opened void under the
    // load, the void took the strain and the load never reached the sample
    boolList followLoad(bm.size(), false);
    forAll(bm, patchi)
    {
        followLoad[patchi] =
            !bm[patchi].coupled()
         && loadPressure(bm[patchi].name(), mesh.time().value()) != 0;
    }
    const label nCells = mesh.nCells();

    auto lim = [&](const word& field)
    {
        return limiterFromWord(remapLimiter_[field], materialProperties_);
    };
    auto axisOf = [](const vector& S) -> direction
    {
        const vector a(cmptMag(S));
        return a.x() >= a.y() && a.x() >= a.z() ? 0 : (a.y() >= a.z() ? 1 : 2);
    };

    // Immersed walls (WP 4.3c, decision 0051): alpha and rho per open
    // volume Vo; phiL carries only the open part of each face (open area
    // Ao); the slab rule works on the open area with the open length along
    // each axis; the wall face's volume flux counts in V_L along its main
    // axis. Without bodies Vo = V, Ao = |Sf|, open length = h (unchanged).
    const bool imm = immersed_;
    if (imm)
    {
        fillCovered();
    }
    const scalarField Vo(openVolume());
    tmp<surfaceScalarField> tAo(mesh.magSf());
    tmp<surfaceScalarField> tphiV(phi);
    if (imm)
    {
        const surfaceScalarField& fo = faceOpen_();
        tAo = mesh.magSf()*fo;
        tphiV = surfaceScalarField::New("phiVel", IOobject::NO_REGISTER, phi);
        surfaceScalarField& pv = tphiV.ref();
        forAll(pv, facei)
        {
            pv[facei] = fo[facei] > 0 ? phi[facei]/fo[facei] : 0;
        }
        forAll(pv.boundaryField(), patchi)
        {
            scalarField& pp = pv.boundaryFieldRef()[patchi];
            const scalarField& pf = fo.boundaryField()[patchi];
            const scalarField& p0 = phi.boundaryField()[patchi];
            forAll(pp, i)
            {
                pp[i] = pf[i] > 0 ? p0[i]/pf[i] : 0;
            }
        }
    }
    const scalarField& Ao = tAo().primitiveField();
    const vectorField& hOpen = imm ? openLen_ : hCell_;

    // Moving bodies (WP 4.3b, decision 0053): the cells' new content fills
    // the open volume the bodies leave, the old open volume plus the wall's
    // swept volume dt wallU.A (A into the body); moveImmersedWalls() then
    // carries it onto the cut cells at the bodies' new pose
    scalarField Vt(Vo);
    if (imm && movingWalls_)
    {
        forAll(Vt, celli)
        {
            if (Vo[celli] > 0 && wallA_[celli] != vector::zero)
            {
                Vt[celli] = max
                (
                    Vo[celli] + dt*(wallU_[celli] & wallA_[celli]),
                    1e-6*Vo[celli]
                );
            }
        }
        vTarget_ = Vt;
    }

    const remapGeometry geo(makeGeometry(mesh, tphiV(), dt));

    // Lagrangian volume and lengths H_a = h_a + dt sum_{faces along a} phi/A_a
    scalarField VL(Vo);
    vectorField dVa(nCells, Zero);
    forAll(own, facei)
    {
        VL[own[facei]] += dt*phiI[facei];
        VL[nei[facei]] -= dt*phiI[facei];
        dVa[own[facei]][axisOf(inLines(own[facei], Sf[facei]))] +=
            dt*phiI[facei];
        dVa[nei[facei]][axisOf(inLines(nei[facei], Sf[facei]))] -=
            dt*phiI[facei];
    }
    forAll(bm, patchi)
    {
        const labelUList& fc = bm[patchi].faceCells();
        const vectorField& pS = bm[patchi].Sf();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        forAll(fc, i)
        {
            VL[fc[i]] += dt*pPhi[i];
            dVa[fc[i]][axisOf(inLines(fc[i], pS[i]))] += dt*pPhi[i];
        }
    }
    if (wedge_)
    {
        // Wedge (decision 0061): the u/r part of the radial faces' flux is
        // hoop strain, the hoop axis gets it (Lagrange step's hoopRate_)
        forAll(dVa, celli)
        {
            dVa[celli][wedgeR_] -= dt*hoopRate_[celli];
            dVa[celli][wedgeH_] += dt*hoopRate_[celli];
        }
    }
    if (imm)
    {
        forAll(wallPhi_, celli)
        {
            if (wallPhi_[celli] != 0)
            {
                VL[celli] += dt*wallPhi_[celli];
                if (magSqr(wallA2_[celli]) > 0)
                {
                    // corner cell (decision 0143): each wall face's flux
                    // along its own axis
                    dVa[celli]
                    [
                        axisOf
                        (
                            inLines(celli, wallA_[celli] - wallA2_[celli])
                        )
                    ] += dt*(wallPhi_[celli] - wallPhi2_[celli]);
                    dVa[celli][axisOf(inLines(celli, wallA2_[celli]))] +=
                        dt*wallPhi2_[celli];
                }
                else
                {
                    dVa[celli][axisOf(inLines(celli, wallA_[celli]))] +=
                        dt*wallPhi_[celli];
                }
            }
        }
    }
    // Mixing groups (small cut cells and the cell they are mixed with):
    // each member takes the group's volume ratio, as in the Lagrange step
    boolList grouped(nCells, false);
    if (imm)
    {
        scalarField VoG(Vo), VLG(VL);
        vectorField dVaG(dVa);
        forAll(mixTo_, celli)
        {
            const label t = mixTo_[celli];
            if (t < 0) continue;
            grouped[celli] = grouped[t] = true;
            VoG[t] += Vo[celli];
            VLG[t] += VL[celli];
            dVaG[t] += dVa[celli];
        }
        forAll(mixTo_, celli)
        {
            const label t = mixTo_[celli];
            if (t < 0) continue;
            VoG[celli] = VoG[t];
            VLG[celli] = VLG[t];
            dVaG[celli] = dVaG[t];
        }
        forAll(grouped, celli)
        {
            if (grouped[celli])
            {
                VL[celli] = Vo[celli]*VLG[celli]/VoG[celli];
                dVa[celli] = dVaG[celli]*Vo[celli]/VoG[celli];
            }
        }
    }
    vectorField H(hOpen);
    forAll(H, celli)
    {
        if (Vo[celli] <= 0)
        {
            VL[celli] = 0;      // covered by a body
            continue;
        }
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            H[celli][d] += dVa[celli][d]*hOpen[celli][d]/Vo[celli];
        }
    }

    scalarField& rho = rho_.primitiveFieldRef();
    const scalarField mL(rho*VL);
    const scalarField AL(alphaL_*VL);
    if (remapMass_)
    {
        strainVolume_ = AL - alpha_.primitiveField()*Vo;    // WP F.11
    }
    scalarField rhoM(nCells, Zero);
    forAll(rhoM, celli)
    {
        if (AL[celli] > 0)
        {
            rhoM[celli] = mL[celli]/AL[celli];
        }
    }

    // Material volume in the swept region of length ad at the end of a
    // donor cell (fraction aL, length Hd) along its outward normal, slab
    // side la (+1 towards that end, -1 away, 0 spread)
    auto overlap = []
    (
        const scalar aL, const scalar Hd, const scalar ad, const scalar la
    ) -> scalar
    {
        const scalar A = aL*Hd;
        if (la > 0.5)
        {
            return min(ad, A);
        }
        if (la < -0.5)
        {
            return max(scalar(0), ad - (Hd - A));
        }
        return aL*ad;
    };
    // Sout in the donor cell's mesh-line frame (WP G.2), also where the donor
    // lies on another processor: around a cylinder the lines of two
    // neighbours can be numbered in another order, and with the local cell's
    // frame the two sides then moved different amounts (decision 0215)
    auto sideOf = [&](const vector& lean, const vector& Sout) -> scalar
    {
        const direction d = axisOf(Sout);
        return lean[d]*sign(Sout[d]);
    };

    const List<scalarField> aLNbr(neighbourValues(mesh, alphaL_));
    const List<vectorField> HNbr(neighbourValues(mesh, H));
    const List<vectorField> leanNbr(neighbourValues(mesh, lean_));
    const List<tensorField> dirsNbr
    (
        lineDirs_.empty()
      ? List<tensorField>(bm.size())
      : neighbourValues(mesh, tensorField(lineDirs_))
    );
    const List<scalarField> rhoMNbr(neighbourValues(mesh, rhoM));
    const List<scalarField> smoothNbr(neighbourValues(mesh, smooth_));

    // Raw material outflow per face, positive, from its donor; total per
    // local donor cell
    scalarField vfInt(own.size(), Zero);
    List<scalarField> vfPatch(bm.size());
    scalarField outTot(nCells, Zero);
    forAll(own, facei)
    {
        if (phiI[facei] == 0) continue;
        const bool fromP = phiI[facei] > 0;
        const label D = fromP ? own[facei] : nei[facei];
        const vector Sout(fromP ? Sf[facei] : -Sf[facei]);
        const scalar ad = dt*mag(phiI[facei])/Ao[facei];
        const scalar v =
            overlap
            (
                alphaL_[D], H[D][axisOf(inLines(D, Sout))], ad,
                sideOf(lean_[D], inLines(D, Sout))
            )*Ao[facei];
        vfInt[facei] = v;
        outTot[D] += v;
    }
    forAll(bm, patchi)
    {
        const fvPatch& p = bm[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pS = p.Sf();
        const scalarField& pmS = tAo().boundaryField()[patchi];
        const scalarField& pPhi = phi.boundaryField()[patchi];
        scalarField& vp = vfPatch[patchi];
        vp.setSize(fc.size(), Zero);
        forAll(fc, i)
        {
            if (pPhi[i] == 0) continue;
            const scalar ad = dt*mag(pPhi[i])/pmS[i];
            if (pPhi[i] > 0)
            {
                const label D = fc[i];
                vp[i] =
                    overlap
                    (
                        alphaL_[D], H[D][axisOf(inLines(D, pS[i]))], ad,
                        sideOf(lean_[D], inLines(D, pS[i]))
                    )*pmS[i];
                outTot[D] += vp[i];
            }
            else if (p.coupled())
            {
                const vector Sout
                (
                    dirsNbr[patchi].empty()
                  ? vector(-pS[i])
                  : vector(dirsNbr[patchi][i] & -pS[i])
                );
                vp[i] =
                    overlap
                    (
                        aLNbr[patchi][i],
                        HNbr[patchi][i][axisOf(Sout)], ad,
                        sideOf(leanNbr[patchi][i], Sout)
                    )*pmS[i];
            }
            else if
            (
                inletOfPatch_[patchi] >= 0
             && inletOpen_[inletOfPatch_[patchi]]
            )
            {
                // Open inlet (WP 3.7a, decision 0060): the swept volume is
                // all fresh material
                vp[i] = dt*mag(pPhi[i]);
            }
            else if (followLoad[patchi])
            {
                // Pressed in under a load (decision 0220): as much material
                // as the cell beside the patch holds
                vp[i] =
                    dt*mag(pPhi[i])
                   *min(max(alphaL_[fc[i]], scalar(0)), scalar(1));
            }
            // inflow through other boundary faces: nothing outside
        }
    }

    // A slab that leans along two axes has one void, not one per axis
    // (decision 0181). Each face above held back up to the whole void; all
    // faces together may hold back no more than there is, else the cell
    // keeps material without room for it. Mixed cells share one void, and
    // the faces between them do not count. An excess below 1e-9 of a cell
    // stays, like the fluxes dropped below: voids of that size come and go
    // with round-off, and moving them made one and two processors differ.
    {
        auto groupOf = [&](const label c) -> label
        {
            return grouped[c] && mixTo_[c] >= 0 ? mixTo_[c] : c;
        };
        scalarField share(nCells, scalar(1));
        {
            scalarField gap(nCells, Zero), held(nCells, Zero);
            forAll(gap, celli)
            {
                gap[groupOf(celli)] += VL[celli] - AL[celli];
            }
            forAll(own, facei)
            {
                const label g = groupOf(own[facei]), h = groupOf(nei[facei]);
                if (g != h)
                {
                    held[phiI[facei] > 0 ? g : h] +=
                        dt*mag(phiI[facei]) - vfInt[facei];
                }
            }
            forAll(bm, patchi)
            {
                const labelUList& fc = bm[patchi].faceCells();
                const scalarField& pPhi = phi.boundaryField()[patchi];
                forAll(fc, i)
                {
                    if (pPhi[i] > 0)
                    {
                        held[groupOf(fc[i])] +=
                            dt*pPhi[i] - vfPatch[patchi][i];
                    }
                }
            }
            forAll(share, celli)
            {
                const label g = groupOf(celli);
                const scalar room = max(gap[g], scalar(0));
                const scalar most = room + 1e-9*Vo[g];
                if (held[g] > most)
                {
                    share[celli] = most/held[g];
                }
            }
        }
        const List<scalarField> shareNbr(neighbourValues(mesh, share));
        forAll(own, facei)
        {
            const label D = phiI[facei] > 0 ? own[facei] : nei[facei];
            if (share[D] < 1 && groupOf(own[facei]) != groupOf(nei[facei]))
            {
                const scalar more =
                    (1 - share[D])*(dt*mag(phiI[facei]) - vfInt[facei]);
                vfInt[facei] += more;
                outTot[D] += more;
            }
        }
        forAll(bm, patchi)
        {
            const fvPatch& p = bm[patchi];
            const labelUList& fc = p.faceCells();
            const scalarField& pPhi = phi.boundaryField()[patchi];
            forAll(fc, i)
            {
                if (pPhi[i] <= 0 && !p.coupled()) continue;
                const scalar k =
                    pPhi[i] > 0 ? share[fc[i]] : shareNbr[patchi][i];
                if (k < 1)
                {
                    const scalar more =
                        (1 - k)*(dt*mag(pPhi[i]) - vfPatch[patchi][i]);
                    vfPatch[patchi][i] += more;
                    if (pPhi[i] > 0)
                    {
                        outTot[fc[i]] += more;
                    }
                }
            }
        }
    }

    // A donor that would keep less than 1e-9 of its volume gives all of it
    scalarField scale(nCells, scalar(1));
    forAll(scale, celli)
    {
        if
        (
            AL[celli] > 0 && outTot[celli] > 0
         && AL[celli] - outTot[celli] < 1e-9*Vo[celli]
        )
        {
            scale[celli] = AL[celli]/outTot[celli];
        }
    }
    const List<scalarField> scaleNbr(neighbourValues(mesh, scale));

    // Signed material volume and mass fluxes (out of the owner / local
    // cell); fluxes below 1e-9 of a cell are dropped. Mass: MUSCL density
    // where the donor is smooth, else the donor's Lagrangian material
    // density.
    scalarField rhofInt;
    List<scalarField> rhofPatch;
    exchangedMaterial exchanged;
    if (exchangeV_)
    {
        exchanged.v = &exchangeV_();
    }
    faceValues
    (
        mesh, geo, phi, rho, lim("rho"), rhofInt, rhofPatch, nullptr,
        exchangeV_ ? &exchanged : nullptr
    );
    if (exchangeV_)
    {
        exchanged.setMass(dt);
    }

    scalarField dmInt(own.size(), Zero);
    List<scalarField> dmPatch(bm.size());
    // Mass out through non-coupled faces (outlets), kept for the pore gas
    // only (WP F.4); dmPatch stays zero there for remapField
    List<scalarField> dmLeave(bm.size());
    scalarField dmOut(nCells, Zero);
    scalarField vOut(nCells, Zero);
    // Held material (decision 0152): a donor with outflow through a face
    // whose flux falls below the floor, and nothing passed on through any
    // face
    // The floor keeps round-off velocities from seeding dust in empty cells.
    // Between two cells that hold material every flux counts (decision
    // 0182): dropped there, it left voids of up to 1e-9 of a cell inside a
    // slowly settling bed, and each void took load off a face
    boolList heldBack(nCells, false), passedOn(nCells, false);
    auto counts = [](const scalar v, const scalar floor, const scalar aR)
    {
        return v > floor || (v > 0 && aR > 1e-9);
    };
    auto drop = [&]
    (
        const label D, const scalar v, const scalar floor, const scalar aR
    )
    {
        if (counts(v, floor, aR))
        {
            passedOn[D] = true;
            return false;
        }
        heldBack[D] = true;
        return true;
    };
    forAll(own, facei)
    {
        if (phiI[facei] == 0) continue;
        const bool fromP = phiI[facei] > 0;
        const label D = fromP ? own[facei] : nei[facei];
        scalar v = vfInt[facei]*scale[D];
        const scalar aR = alphaL_[fromP ? nei[facei] : own[facei]];
        if (drop(D, v, 1e-9*magSf[facei]/dc[facei], aR))
        {
            continue;
        }
        const scalar dm =
            smooth_[D] > 0.5
          ? dt*mag(phiI[facei])*rhofInt[facei]
          : v*rhoM[D];
        const scalar sgn = fromP ? 1 : -1;
        dmInt[facei] = sgn*dm;
        dmOut[own[facei]] += sgn*dm;
        dmOut[nei[facei]] -= sgn*dm;
        vOut[own[facei]] += sgn*v;
        vOut[nei[facei]] -= sgn*v;
    }
    forAll(bm, patchi)
    {
        const fvPatch& p = bm[patchi];
        const labelUList& fc = p.faceCells();
        const scalarField& pPhi = phi.boundaryField()[patchi];
        const scalarField& pmS = p.magSf();
        const scalarField pdc(p.deltaCoeffs());
        dmPatch[patchi].setSize(fc.size(), Zero);
        dmLeave[patchi].setSize(fc.size(), Zero);
        const label ink = inletOfPatch_[patchi];
        forAll(fc, i)
        {
            if (pPhi[i] == 0) continue;
            const bool local = pPhi[i] > 0;
            if (!local && ink >= 0 && inletOpen_[ink])
            {
                // Fed in through an open inlet (WP 3.7a): fresh material at
                // the inlet density; the other fields get the inlet values
                // in remapField
                const scalar v = vfPatch[patchi][i];
                if (v <= 0) continue;
                const scalar dm = v*inletRho_[ink];
                charged_ += dm;
                dmPatch[patchi][i] = -dm;
                dmOut[fc[i]] -= dm;
                vOut[fc[i]] -= v;
                continue;
            }
            if (!local && followLoad[patchi])
            {
                // Pressed in under a load (decision 0220): material of the
                // cell beside the patch; remapMassWeighted gives it the
                // cell's own values (it skips non-coupled patches)
                const scalar v = vfPatch[patchi][i];
                if (v <= 0) continue;
                const scalar dm = v*rhoM[fc[i]];
                charged_ += dm;
                dmPatch[patchi][i] = -dm;
                dmOut[fc[i]] -= dm;
                vOut[fc[i]] -= v;
                continue;
            }
            const scalar v =
                vfPatch[patchi][i]
               *(local ? scale[fc[i]] : (p.coupled() ? scaleNbr[patchi][i] : 0));
            const scalar aR =
                !p.coupled() ? 0 : local ? aLNbr[patchi][i] : alphaL_[fc[i]];
            const scalar floor = 1e-9*pmS[i]/pdc[i];
            if
            (
                local ? drop(fc[i], v, floor, aR) : !counts(v, floor, aR)
            )
            {
                continue;
            }
            scalar dm;
            if (local)
            {
                dm =
                    (p.coupled() && smooth_[fc[i]] > 0.5)
                  ? dt*pPhi[i]*rhofPatch[patchi][i]
                  : v*rhoM[fc[i]];
            }
            else
            {
                dm =
                    smoothNbr[patchi][i] > 0.5
                  ? dt*mag(pPhi[i])*rhofPatch[patchi][i]
                  : v*rhoMNbr[patchi][i];
            }
            const scalar sgn = local ? 1 : -1;
            if (p.coupled())
            {
                dmPatch[patchi][i] = sgn*dm;
            }
            else
            {
                // Leaves the domain (an open outlet, WP 3.3), or goes back
                // into a choke feed (decision 0208), which then fed less
                if (ink >= 0 && inletOpen_[ink])
                {
                    charged_ -= dm;
                }
                else
                {
                    discharged_ += dm;
                }
                dmLeave[patchi][i] = dm;
            }
            dmOut[fc[i]] += sgn*dm;
            vOut[fc[i]] += sgn*v;
        }
    }

    keepRemapMass(remapMass_, dmInt, dmPatch);
    if (remapMass_)
    {
        // Pore gas (WP F.4): the mass through non-coupled faces too, out
        // through outlets (dmLeave) and in through open inlets (dmPatch)
        forAll(bm, patchi)
        {
            if (!bm[patchi].coupled())
            {
                remapMass_.ref().boundaryFieldRef()[patchi] =
                    dmPatch[patchi] + dmLeave[patchi];
            }
        }
    }

    // New mass and volume fraction; round-off dust (alpha < 1e-9 with
    // mass) gets its volume from its mass and no velocity or stress
    scalarField& alpha = alpha_.primitiveFieldRef();
    scalarField mNew(mL - dmOut);
    const scalar Kbulk =
        material().waveModulus() - 4.0*material().shearModulus()/3.0;
    boolList dust(nCells, false);
    // WP F.8c (decision 0133): material volume over a full cell (alpha
    // before the clip, above 1)
    scalarField overfill(nCells, 1.0);
    // With mu(I) dilatancy (WP 3.6g, decision 0048) the stress-implied
    // density is that of the dilated material, rho0 exp(-tr(epsP))
    const auto* law = material().kernel().frictionLaw();
    const bool dilatant = law && law->dilatant();
    forAll(mNew, celli)
    {
        if (grouped[celli])
        {
            // Mixed next (mixSmallCells): a member may be overdrawn or
            // overfilled on its own; no clipping, the group conserves
            alpha[celli] = (AL[celli] - vOut[celli])/Vt[celli];
            rho[celli] = mNew[celli]/Vt[celli];
            continue;
        }
        // A cell that gave all it had keeps the rounding of the subtraction
        // (5e-18 of a cell), or nothing: not material
        if (mNew[celli] <= 1e-14*mL[celli] || Vt[celli] <= 0)
        {
            mNew[celli] = 0;
            alpha[celli] = 0;
            rho[celli] = 0;
            continue;
        }
        scalar a = (AL[celli] - vOut[celli])/Vt[celli];
        overfill[celli] = max(a, scalar(1));
        a = min(max(a, scalar(0)), scalar(1));
        if
        (
            a >= 1 - 1e-15          // rounding (decision 0234)
         || (
                // Loosened, not separated (decision 0236): the void becomes
                // lower density. The mass is unchanged
                loosening_ > 0
             && a >= 1 - loosening_
             && mNew[celli]
             >= (1 - loosening_)*rho0_*Vt[celli]
               *(1 + max(-tr(sigma_[celli])/3, scalar(0))/Kbulk)
               *(dilatant ? Foam::exp(-tr(epsP_[celli])) : scalar(1))
            )
         || (
                flowImpedance_
             && !fullBlend_
             && a >= 1 - nearlyFull
             && mNew[celli]
             >= (1 - nearlyFullRho)*rho0_*Vt[celli]
               *(1 + max(-tr(sigma_[celli])/3, scalar(0))/Kbulk)
               *(dilatant ? Foam::exp(-tr(epsP_[celli])) : scalar(1))
            )
        )
        {
            a = 1;
        }
        if (a < 1e-9)
        {
            a = mNew[celli]/(rho0_*Vt[celli]);
            dust[celli] = true;
        }
        alpha[celli] = a;
        rho[celli] = mNew[celli]/Vt[celli];
    }

    // Held material is inert like dust (decision 0152): it gets no velocity
    // or stress, its mass and fill are kept. Fluxes at or below the floor
    // (1e-9 of a cell) are dropped so that round-off velocities seed no
    // dust; but a sliver below about 1e-9/Courant could then never leave
    // its cell, yet kept its velocity, and gravity drove it to runaway speed
    // in place (test_inlet: alpha 7e-9 at 7 m/s; the last bit of the maths
    // library's hypot decided which sliver)
    boolList alone(nCells, true);
    forAll(own, facei)
    {
        if (alphaL_[nei[facei]] > 1e-12) alone[own[facei]] = false;
        if (alphaL_[own[facei]] > 1e-12) alone[nei[facei]] = false;
    }
    forAll(bm, patchi)
    {
        if (!bm[patchi].coupled()) continue;
        const labelUList& fc = bm[patchi].faceCells();
        forAll(fc, i)
        {
            if (aLNbr[patchi][i] > 1e-12) alone[fc[i]] = false;
        }
    }
    forAll(dust, celli)
    {
        if (heldBack[celli] && !passedOn[celli] && !grouped[celli] && alone[celli])
        {
            dust[celli] = true;
        }
    }
    rho_.correctBoundaryConditions();
    alpha_.correctBoundaryConditions();

    // dmPatch for non-coupled patches stays zero except at open inlets
    // (WP 3.7a) and loaded patches (decision 0220): remapMassWeighted skips
    // them, and the boundary donor value is the cell's own (first order);
    // inlet faces bring the inlet values: velocity -speed n, stress -p I, no
    // plastic history
    List<vectorField> UIn(bm.size());
    List<symmTensorField> sIn(bm.size()), eIn(bm.size());
    List<scalarField> qIn(bm.size());
    forAll(inletPatch_, k)
    {
        if (!inletOpen_[k]) continue;
        const label patchi = inletPatch_[k];
        const vectorField n(bm[patchi].nf());
        UIn[patchi] = -inletNow_[k]*n;
        sIn[patchi] = symmTensorField(n.size(), -inletP_[k]*symmTensor::I);
        eIn[patchi] = symmTensorField(n.size(), Zero);
        qIn[patchi] = scalarField(n.size(), Zero);
    }
    const bool anyIn = inletPatch_.size() > 0;

    // Turned cells (WP G.3): U, sigma and epsP are remapped component by
    // component in the mesh lines' frame (lineRot_), so the limiter does
    // what it does on a Cartesian mesh; turned back after. Axis-aligned
    // and leaning cells (lineRot_ = I) are untouched
    bool turned = false;
    if (angled_)
    {
        forAll(lineRot_, c)
        {
            if (lineRot_[c] != tensor::I)
            {
                turned = true;
                break;
            }
        }
        // the same on every processor: the turn back ends with processor
        // exchanges (correctBoundaryConditions), which must match
        turned = returnReduceOr(turned);
    }
    auto turn = [&](const bool back)
    {
        auto Rof = [&](const label c) -> tensor
        {
            return back ? lineRot_[c].T() : lineRot_[c];
        };
        vectorField& Ui = U_.primitiveFieldRef();
        symmTensorField& si = sigma_.primitiveFieldRef();
        symmTensorField& ei = epsP_.primitiveFieldRef();
        forAll(Ui, c)
        {
            const tensor R(Rof(c));
            Ui[c] = R & Ui[c];
            si[c] = transform(R, si[c]);
            ei[c] = transform(R, ei[c]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            fvPatchVectorField& Ub = U_.boundaryFieldRef()[patchi];
            fvPatchSymmTensorField& sb = sigma_.boundaryFieldRef()[patchi];
            fvPatchSymmTensorField& eb = epsP_.boundaryFieldRef()[patchi];
            forAll(fc, i)
            {
                const tensor R(Rof(fc[i]));
                if (Ub.size()) Ub[i] = R & Ub[i];
                if (sb.size()) sb[i] = transform(R, sb[i]);
                if (eb.size()) eb[i] = transform(R, eb[i]);
                if (anyIn && UIn[patchi].size())
                {
                    UIn[patchi][i] = R & UIn[patchi][i];
                    sIn[patchi][i] = transform(R, sIn[patchi][i]);
                }
            }
        }
    };
    if (turned)
    {
        turn(false);
    }
    remapField
    (
        mesh, geo, phi, dmInt, dmPatch, mNew, lim("U"), U_, &smooth_,
        anyIn ? &UIn : nullptr
    );
    remapField
    (
        mesh, geo, phi, dmInt, dmPatch, mNew, lim("sigma"), sigma_, &smooth_,
        anyIn ? &sIn : nullptr, exchangeV_ ? &exchanged : nullptr
    );
    remapField
    (
        mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsP"), epsP_, &smooth_,
        anyIn ? &eIn : nullptr
    );
    remapField
    (
        mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsPEq"), epsPEq_, &smooth_,
        anyIn ? &qIn : nullptr
    );
    if (pc_.valid())
    {
        // Fed material arrives unloaded (pc 0, set where first loaded)
        remapField
        (
            mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsPEq"), pc_(),
            &smooth_, anyIn ? &qIn : nullptr
        );
    }
    if (fed_.valid())
    {
        // Share of fed material (decision 0172): 1 comes in
        List<scalarField> oneIn(bm.size());
        forAll(inletPatch_, k)
        {
            if (!inletOpen_[k]) continue;
            const label patchi = inletPatch_[k];
            oneIn[patchi] = scalarField(bm[patchi].size(), scalar(1));
        }
        remapField
        (
            mesh, geo, phi, dmInt, dmPatch, mNew, lim("epsPEq"), fed_(),
            &smooth_, &oneIn
        );
    }
    forAll(passengers_, k)
    {
        // open inlets bring the field's own patch value (WP T.2)
        volScalarField& f = passengers_[k];
        List<scalarField> fIn(bm.size());
        forAll(inletPatch_, j)
        {
            if (!inletOpen_[j]) continue;
            const label patchi = inletPatch_[j];
            fIn[patchi] = f.boundaryField()[patchi];
        }
        remapField
        (
            mesh, geo, phi, dmInt, dmPatch, mNew,
            limiterFromWord(passengerLimiters_[k], materialProperties_), f,
            &smooth_, anyIn ? &fIn : nullptr
        );
    }
    if (turned)
    {
        turn(true);
        U_.correctBoundaryConditions();
        sigma_.correctBoundaryConditions();
        epsP_.correctBoundaryConditions();
    }

    vectorField& U = U_.primitiveFieldRef();
    symmTensorField& sigma = sigma_.primitiveFieldRef();
    // A layer thinner than 1e-4 of a cell carries no stress of its own; it
    // lies on what is below it (decision 0182). Its strain is the cell's
    // over its fill, so the last digit of a velocity unloaded it or not,
    // and the layers on a rising bed bounced in a phase set by rounding
    const scalar thinLayer = 1e-4;
    const bool loosens = tensileStrength_ < GREAT;
    forAll(U, celli)
    {
        if (dust[celli] || mNew[celli] <= 0)
        {
            U[celli] = Zero;
            sigma[celli] = Zero;
        }
        else if (loosens && alpha[celli] < thinLayer && !grouped[celli])
        {
            sigma[celli] = Zero;
        }
    }
    if (overfillStress_)
    {
        // WP F.8c (decision 0133): the clip above kept the mass of an
        // overfilled cell in its volume, a compaction no strain saw; the
        // material takes it as an elastic volume strain ln(alpha) instead,
        // so its stress pushes the excess back out (without it the packing
        // densified with no stress, by 20 % in a long fluidised flow).
        // Not for a silo: overfilled and underfilled cells take turns in a
        // dense flow and only the first add stress, which pumped pressure
        // into the silo and cut its discharge by a quarter
        forAll(sigma, celli)
        {
            if (overfill[celli] > 1 && mNew[celli] > 0 && !dust[celli])
            {
                sigma[celli] -=
                    Kbulk*Foam::log(overfill[celli])*symmTensor::I;
            }
        }
    }
    U_.correctBoundaryConditions();
    sigma_.correctBoundaryConditions();

    if (imm && !movingWalls_)
    {
        mixSmallCells();
        fillCovered();
    }
}


// ************************************************************************* //
