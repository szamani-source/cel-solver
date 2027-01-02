/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-14, celFoam 2.4.0 of 2026-12-31

    eulerianSolid::lagrangeStep (WP 2.3)

    The scheme of decision 0013, unsplit on any fvMesh:

    1. Face states. With secondOrder, each of the nine primitive components
       (U and sigma) gets a Gauss cell gradient; the state on each side of a
       face is the cell value plus half the MC-limited slope along the line
       joining the two cell centres (on a uniform mesh exactly the 1D MC
       MUSCL slope). The half-step (Hancock) predictor adds, per cell,
       dt/2 div(sigma)/rho to U and dt/2 C:sym(grad U) to sigma, both from
       the cell's own limited face states and the elastic moduli.
       Non-coupled boundary faces reconstruct towards the patch value of
       the field through a mirror ghost cell: exact for a linear velocity
       with fixedValue patches, the cell value on zeroGradient patches.
    2. Acoustic Riemann solver per face in the face-normal frame: normal
       velocity and normal traction with the P impedance rho c_p, tangential
       velocity and shear traction with the S impedance rho c_s. Result: face
       velocity vStar and the traction tStar = sigma* & n on the owner side.
       Boundary faces from the patch type of U (decision 0018). With
       solveMomentum no (prescribed motion) the face velocity is the mean of
       the two face states, without the stress-jump term (decision 0022).
    3. phiL = vStar & Sf (decision 0014); face force F = tStar |Sf|.
       Coupled faces (cyclic, processor, processorCyclic) are solved on the
       owner side only; the other side receives vStar and -F, -phiL, so both
       sides hold bit-identical values and momentum is exchanged exactly.
    4. Momentum: m dU = dt sum(F) (if solveMomentum).
    5. Velocity gradient by Gauss from vStar over the mid-step volume;
       strain increment dt sym(L), spin dt skew(L); sigma and epsP rotated
       with Hughes-Winget, one model call per cell (none if the strain
       increment is exactly zero).
    6. rho = m / V_L, V_L = V + dt sum(phiL out of the cell).

    Gravity and walls (WP 3.1, decision 0030). Gravity g(t) is balanced in
    the face states: across a face the stress reconstruction works on the
    deviation from each cell's own hydrostatic jump
    e = -rho (g . d) gHat gHat (d the vector between the cells), so a
    column in discrete equilibrium (cell stresses differing by the mean of
    the two cells' e) has equal face states on both sides and stays at
    rest to round-off; the momentum and Hancock predictor add g. With g
    not along an axis the jump is that of a layer uniform across g's
    dominant axis (inclined layer, decision 0039). Wall
    patches (materialProperties walls): v_n = 0 unless that gives tension
    (then zero traction); sticking shear kept if at most mu times the wall
    pressure, else clipped to it with v_t from the interior characteristic.
    Damping U <- U/(1 + damping dt) after the momentum update.

    Free surface (WP 3.2a, decision 0031; materialProperties freeSurface):
    one material plus void on a Cartesian hex mesh, decision 0021 rules 1
    to 7 face by face. Partly filled cells are homogenised (alpha sigma,
    alpha z) and first order; each leans along each axis towards its fuller
    neighbour; faces the material does not touch on both sides are
    traction-free (also a pulling contact face of material without tensile
    strength); compression closes void first, expansion unloads the
    material and then opens void. alphaL_, lean_ and smooth_ go to the remap.
\*---------------------------------------------------------------------------*/

#include "celEigen.H"
#include <type_traits>
#include <algorithm>
#include "eulerianSolid.H"
#include "celNonlocal.H"
#include "cyclicFvPatch.H"
#include "processorFvPatch.H"
#include "processorPolyPatch.H"
#include "symmetryFvPatch.H"
#include "symmetryPlaneFvPatch.H"
#include "emptyFvPatch.H"
#include "wedgeFvPatch.H"
#include "PstreamBuffers.H"
#include "calculatedFvPatchFields.H"
#include "equilibriumJump.H"
#include "shearShare.H"
#include "surfaceInterpolate.H"

#include "transform.H"
#include "syncTools.H"

#include <map>
#include <tuple>

// * * * * * * * * * * * * * * * Local Helpers * * * * * * * * * * * * * * //

namespace Foam
{
namespace lagrangeStepDetail
{

//- Minmod of three numbers: zero unless all have the same sign, else the
//  one of smallest magnitude
inline scalar minmod3(const scalar a, const scalar b, const scalar c)
{
    if (a > 0 && b > 0 && c > 0)
    {
        return min(a, min(b, c));
    }
    if (a < 0 && b < 0 && c < 0)
    {
        return max(a, max(b, c));
    }
    return 0;
}


//- MC-limited slope (change of q over the cell, along the line to the
//  other cell) from the jump a = q_other - q_this and the cell-gradient
//  increment c = (x_other - x_this) & grad(q)_this, with
//  the far-side jump 2c - a. Symmetric in the two one-sided jumps.
inline scalar mcSlope(const scalar a, const scalar c)
{
    return minmod3(2*a, c, 2*(2*c - a));
}


using eulerianDetail::equilibriumJump;


//- A vol field of Type with calculated patches (constraint patches keep
//  their constraint type, so coupled patches exchange neighbour values)
template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>> workField
(
    const fvMesh& mesh,
    const word& name,
    const dimensionSet& dims
)
{
    return GeometricField<Type, fvPatchField, volMesh>::New
    (
        name,
        IOobject::NO_REGISTER,
        mesh,
        dimensioned<Type>(dims, Zero),
        fvPatchFieldBase::calculatedType()
    );
}


//- Gauss gradient (linear interpolation to faces) of each component of q.
//  Non-coupled boundary faces take the patch value of q. Coupled patches of the
//  results are evaluated, so patchNeighbourField() gives the neighbour's
//  gradient.
template<class Type>
void componentGradients
(
    const GeometricField<Type, fvPatchField, volMesh>& q,
    PtrList<volVectorField>& g
)
{
    const fvMesh& mesh = q.mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const surfaceScalarField& w = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();
    const direction nCmpt = pTraits<Type>::nComponents;

    g.setSize(nCmpt);
    for (direction d = 0; d < nCmpt; ++d)
    {
        g.set
        (
            d,
            workField<vector>(mesh, "grad" + Foam::name(d), dimless/dimLength)
        );
    }

    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        const Type qf = w[facei]*q[P] + (1 - w[facei])*q[N];
        for (direction d = 0; d < nCmpt; ++d)
        {
            const vector s = Sf[facei]*component(qf, d);
            g[d][P] += s;
            g[d][N] -= s;
        }
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pSf = Sf.boundaryField()[patchi];
        const fvPatchField<Type>& pq = q.boundaryField()[patchi];

        if (p.coupled())
        {
            const scalarField& pw = w.boundaryField()[patchi];
            const Field<Type> qn(pq.patchNeighbourField());
            forAll(fc, i)
            {
                const Type qf = pw[i]*q[fc[i]] + (1 - pw[i])*qn[i];
                for (direction d = 0; d < nCmpt; ++d)
                {
                    g[d][fc[i]] += pSf[i]*component(qf, d);
                }
            }
        }
        else
        {
            forAll(fc, i)
            {
                for (direction d = 0; d < nCmpt; ++d)
                {
                    g[d][fc[i]] += pSf[i]*component(pq[i], d);
                }
            }
        }
    }

    for (direction d = 0; d < nCmpt; ++d)
    {
        g[d].primitiveFieldRef() /= mesh.V().field();
        g[d].correctBoundaryConditions();
    }
}


//- Axisymmetric wedge meshes (WP 3.8a, decision 0061): a copy of q whose
//  values on non-coupled, non-wedge boundary faces normal to gravity (all
//  of them without gravity), such as the side wall of a vertical cylinder,
//  are linear extrapolations of the cell value instead of the cell value.
//  The cell gradient is the Gauss gradient made consistent with those
//  extrapolated face values, g_a = g0_a/(1 - K_aa), K = sum S_b d_b / V
//  over the extrapolated faces (diagonal on axis-aligned faces). On a wedge the hoop stress of a cell beside such a
//  wall is what balances the radial face forces over one cell, so a first-
//  order wall traction (the cell value) leaves an O(1) hoop stress error
//  (Lame cylinder); extrapolated, it is O(h). Faces along gravity keep the
//  hydrostatic mirror (decision 0030).
//  With onlyPatches, all faces of the marked patches and only those, whatever
//  their direction (decision 0158).
template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>> extrapolatedWalls
(
    const GeometricField<Type, fvPatchField, volMesh>& q,
    const vector& gravity,
    const boolList* onlyPatches = nullptr,
    const bool skipSymmetry = false
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> fieldType;
    const fvMesh& mesh = q.mesh();
    const direction nCmpt = pTraits<Type>::nComponents;
    const vector gHat(mag(gravity) > 0 ? gravity/mag(gravity) : vector::zero);

    wordList types(q.boundaryField().types());
    List<boolList> extrap(mesh.boundary().size());
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (p.coupled() || isA<emptyFvPatch>(p) || isA<wedgeFvPatch>(p))
        {
            continue;
        }
        // A symmetry plane mirrors the cell: nothing to extrapolate there
        // (plane and 3D meshes, decision 0203)
        if
        (
            skipSymmetry
         && (isA<symmetryFvPatch>(p) || isA<symmetryPlaneFvPatch>(p))
        )
        {
            continue;
        }
        if (onlyPatches && !(*onlyPatches)[patchi])
        {
            continue;
        }
        types[patchi] = fvPatchFieldBase::calculatedType();
        if (onlyPatches)
        {
            extrap[patchi].setSize(p.size(), true);
            continue;
        }
        const vectorField nf(p.nf());
        extrap[patchi].setSize(p.size());
        forAll(nf, i)
        {
            extrap[patchi][i] = mag(nf[i] & gHat) < 1e-6;
        }
    }
    tmp<fieldType> tx
    (
        new fieldType
        (
            IOobject
            (
                q.name() + "Walls",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            q,
            types
        )
    );
    fieldType& x = tx.ref();

    PtrList<volVectorField> g0;
    componentGradients(q, g0);
    const vectorField& C = mesh.C().primitiveField();
    const scalarField& V = mesh.V().field();

    tensorField K(mesh.nCells(), Zero);
    boolList touched(mesh.nCells(), false);
    forAll(mesh.boundary(), patchi)
    {
        if (extrap[patchi].empty()) continue;
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& Sf = p.Sf();
        const vectorField& Cf = p.Cf();
        forAll(fc, i)
        {
            if (!extrap[patchi][i]) continue;
            K[fc[i]] += (Sf[i]*(Cf[i] - C[fc[i]]))/V[fc[i]];
            touched[fc[i]] = true;
        }
    }
    forAll(mesh.boundary(), patchi)
    {
        if (extrap[patchi].empty()) continue;
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& Cf = p.Cf();
        Field<Type>& xb = x.boundaryFieldRef()[patchi];
        forAll(fc, i)
        {
            const label P = fc[i];
            Type v(q[P]);
            if (extrap[patchi][i] && touched[P])
            {
                // Faces are along the mesh axes, so K is diagonal: along
                // axis a, g_a = g0_a/(1 - K_aa). A cell with extrapolated
                // faces on both sides of an axis (one cell across) has no
                // gradient there: it keeps the cell value
                const vector d(Cf[i] - C[P]);
                if (onlyPatches)
                {
                    // Any wall direction: (I - K) g = g0
                    const tensor A(tensor::I - K[P]);
                    if (det(A) > 0.05)
                    {
                        const tensor Ai(inv(A));
                        for (direction c = 0; c < nCmpt; ++c)
                        {
                            setComponent(v, c) =
                                component(q[P], c) + (d & (Ai & g0[c][P]));
                        }
                    }
                    xb[i] = v;
                    continue;
                }
                const vector Kd(K[P].diag());
                for (direction c = 0; c < nCmpt; ++c)
                {
                    scalar dq = 0;
                    for (direction a = 0; a < vector::nComponents; ++a)
                    {
                        if (1 - Kd[a] > 0.25)
                        {
                            dq += g0[c][P][a]/(1 - Kd[a])*d[a];
                        }
                    }
                    setComponent(v, c) = component(q[P], c) + dq;
                }
            }
            xb[i] = v;
        }
    }
    return tx;
}


//- Limited face states of q on the owner side (qO) and neighbour side (qN)
//  of every internal and coupled face. Non-coupled boundary faces: qO from a
//  mirror ghost cell at 2 (Cf - C) holding 2 q_b - q_P (q_b the patch value),
//  so a linear field with exact patch values is reconstructed exactly and a
//  zeroGradient patch gives the cell value; qN = qO. With secondOrder false
//  all states are the cell values.
//  With gravity g nonzero and rho given, the reconstruction works on the
//  deviation from each side's hydrostatic jump (equilibriumJump): the
//  jump a and the gradient increments lose the equilibrium part, which
//  is added back when extrapolating to the face (decision 0030).
template<class Type>
void faceStates
(
    const GeometricField<Type, fvPatchField, volMesh>& q,
    const bool secondOrder,
    GeometricField<Type, fvsPatchField, surfaceMesh>& qO,
    GeometricField<Type, fvsPatchField, surfaceMesh>& qN,
    const volScalarField* rho = nullptr,
    const vector& gravity = Zero,
    const volScalarField* smooth = nullptr,
    const volScalarField* eFac = nullptr,
    const List<tensor>* rot = nullptr,
    const bool atFace = false
)
{
    const bool grav = rho && magSqr(gravity) > 0;
    // Where the face lies on the line between the two cell centres, as a
    // fraction from the owner (decision 0155): 0.5 on a uniform mesh;
    // with atFace each side reconstructs to the face itself, so a cell
    // larger or smaller than its neighbour (graded mesh) takes its share
    // of the slope. Fractions within 1e-9 of 0.5 are taken as 0.5, so
    // uniform meshes are unchanged bit for bit
    scalar fP = 0.5;
    // Each cell's widths along x, y and z: the extent of its face centres
    // (exact for faces along the axes and for wedge cells, whose centroid
    // lies off the radial mid point). A face sees w = sum |d_i| width_i
    // from each side along the unit line d between the centres, the same
    // formula on both sides and across processors
    tmp<volVectorField> tW;
    if (atFace)
    {
        tW = workField<vector>(q.mesh(), "cellWidth", dimLength);
        volVectorField& W = tW.ref();
        const vectorField& fC = q.mesh().faceCentres();
        const cellList& cells = q.mesh().cells();
        forAll(cells, celli)
        {
            vector lo(vector::uniform(GREAT)), hi(vector::uniform(-GREAT));
            for (const label f : cells[celli])
            {
                lo = min(lo, fC[f]);
                hi = max(hi, fC[f]);
            }
            W[celli] = hi - lo;
        }
        W.correctBoundaryConditions();
    }
    auto facePos = [&](const vector& wP, const vector& wN, const vector& d)
    {
        fP = 0.5;
        if (!atFace)
        {
            return;
        }
        const vector dh(cmptMag(d/(mag(d) + VSMALL)));
        const scalar hP = dh & cmptMag(wP);
        const scalar hN = dh & cmptMag(wN);
        if (hP + hN > 0 && mag(hP - hN) > 1e-9*(hP + hN))
        {
            fP = hP/(hP + hN);
        }
    };
    const Type zeroT(Zero);
    const fvMesh& mesh = q.mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const direction nCmpt = pTraits<Type>::nComponents;

    PtrList<volVectorField> g;
    if (secondOrder)
    {
        componentGradients(q, g);
    }
    const tmp<surfaceVectorField> tdelta(mesh.delta());
    const surfaceVectorField& delta = tdelta();

    // Owner and neighbour side states from cell values qP, qQ, gradients
    // and the vector dPQ from owner to neighbour centre
    // eP, eQ: hydrostatic jumps of the two cells over dPQ (zero without
    // gravity, which leaves the original scheme unchanged)
    auto statesCore = [&]
    (
        const Type& qP, const Type& qQ,
        const Type& DP, const Type& DQ,
        Type& outP, Type& outQ,
        const Type& eP, const Type& eQ
    )
    {
        outP = qP;
        outQ = qQ;
        const scalar wP = fP;
        const scalar wQ = (fP == 0.5 ? 0.5 : 1 - fP);
        if (!secondOrder)
        {
            if (grav)
            {
                outP += 0.5*eP;
                outQ -= 0.5*eQ;
            }
            return;
        }
        if (!grav)
        {
            for (direction d = 0; d < nCmpt; ++d)
            {
                const scalar a = component(qQ, d) - component(qP, d);
                const scalar sP = mcSlope(a, component(DP, d));
                const scalar sQ = mcSlope(a, component(DQ, d));
                setComponent(outP, d) = component(qP, d) + wP*sP;
                setComponent(outQ, d) = component(qQ, d) - wQ*sQ;
            }
            return;
        }
        for (direction d = 0; d < nCmpt; ++d)
        {
            const scalar ep = component(eP, d);
            const scalar eq = component(eQ, d);
            const scalar a =
                component(qQ, d) - component(qP, d) - 0.5*(ep + eq);
            const scalar sP = mcSlope(a, (component(DP, d)) - ep);
            const scalar sQ = mcSlope(a, (component(DQ, d)) - eq);
            if (fP == 0.5)
            {
                setComponent(outP, d) = component(qP, d) + 0.5*(sP + ep);
                setComponent(outQ, d) = component(qQ, d) - 0.5*(sQ + eq);
            }
            else
            {
                setComponent(outP, d) = component(qP, d) + wP*sP + 0.5*ep;
                setComponent(outQ, d) = component(qQ, d) - wQ*sQ - 0.5*eq;
            }
        }
    };


    // Turned cells (WP G.3): the face states are reconstructed and limited
    // in the mesh lines' frame R of the face (faceR, set per face), so a
    // turned mesh gives what a Cartesian one gives with gravity turned:
    // states, jumps and the directional derivatives along dPQ turned into
    // R, the usual component-wise rules, the result turned back
    const tensor* faceR = nullptr;
    auto rotT = [](const tensor& R, const Type& x) -> Type
    {
        if constexpr (std::is_same<Type, symmTensor>::value)
        {
            return transform(R, x);
        }
        else if constexpr (std::is_same<Type, vector>::value)
        {
            return R & x;
        }
        else
        {
            return x;
        }
    };
    auto states0 = [&]
    (
        const Type& qP, const Type& qQ,
        const UList<vector>* gP, const UList<vector>* gQ,
        const vector& dPQ,
        Type& outP, Type& outQ,
        const Type& eP, const Type& eQ
    )
    {
        Type DP(Zero), DQ(Zero);
        if (secondOrder)
        {
            for (direction d = 0; d < nCmpt; ++d)
            {
                setComponent(DP, d) = dPQ & (*gP)[d];
                setComponent(DQ, d) = dPQ & (*gQ)[d];
            }
        }
        if (!faceR)
        {
            statesCore(qP, qQ, DP, DQ, outP, outQ, eP, eQ);
            return;
        }
        const tensor& R = *faceR;
        Type oP, oQ;
        statesCore
        (
            rotT(R, qP), rotT(R, qQ), rotT(R, DP), rotT(R, DQ), oP, oQ,
            rotT(R, eP), rotT(R, eQ)
        );
        outP = rotT(R.T(), oP);
        outQ = rotT(R.T(), oQ);
    };

    // With the free surface (decision 0031): a side whose cell or a
    // neighbour of it is not full is first order; under gravity it keeps
    // the fraction f = 1 - phi of its hydrostatic jump (rule 7 of decision
    // 0021). The other side as usual. Without, states0 unchanged.
    auto states = [&]
    (
        const Type& qP, const Type& qQ,
        const UList<vector>* gP, const UList<vector>* gQ,
        const vector& dPQ,
        Type& outP, Type& outQ,
        const Type& eP, const Type& eQ,
        const scalar smP = 1, const scalar smQ = 1,
        const scalar fP = 1, const scalar fQ = 1
    )
    {
        if (smP == 1 && smQ == 1)
        {
            states0(qP, qQ, gP, gQ, dPQ, outP, outQ, eP, eQ);
            return;
        }
        Type tP(qP), tQ(qQ);
        if (smP > 0 || smQ > 0)
        {
            states0(qP, qQ, gP, gQ, dPQ, tP, tQ, eP, eQ);
        }
        const Type foP(grav ? Type(qP + (0.5*fP)*eP) : qP);
        const Type foQ(grav ? Type(qQ - (0.5*fQ)*eQ) : qQ);
        // smooth is 0 or 1 without the blend (WP 3.6h): one of the two
        outP =
            smP == 1 ? tP : (smP == 0 ? foP : Type(smP*tP + (1 - smP)*foP));
        outQ =
            smQ == 1 ? tQ : (smQ == 0 ? foQ : Type(smQ*tQ + (1 - smQ)*foQ));
    };

    auto sm = [&](const label celli) -> scalar
    {
        return smooth ? (*smooth)[celli] : 1;
    };
    auto ef = [&](const label celli) -> scalar
    {
        return eFac ? (*eFac)[celli] : 1;
    };

    // In a turned cell (square mesh lines, not on the axes; WP G.3) the
    // jump is taken in the lines' frame R, as on a Cartesian mesh with
    // gravity turned, and turned back: R^T J(R d, R g) R
    auto eqJump = [&](const scalar r, const vector& d, const label c) -> Type
    {
        if (!grav)
        {
            return zeroT;
        }
        if constexpr (std::is_same<Type, symmTensor>::value)
        {
            if (rot && !rot->empty() && (*rot)[c] != tensor::I)
            {
                const tensor& R = (*rot)[c];
                return transform
                (
                    R.T(), equilibriumJump<Type>(r, R & d, R & gravity)
                );
            }
        }
        return equilibriumJump<Type>(r, d, gravity);
    };

    List<vector> gP(nCmpt), gQ(nCmpt);

    auto turnedR = [&](const label c) -> const tensor*
    {
        return rot && !rot->empty() && (*rot)[c] != tensor::I
            ? &(*rot)[c] : nullptr;
    };

    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        if (secondOrder)
        {
            for (direction d = 0; d < nCmpt; ++d)
            {
                gP[d] = g[d][P];
                gQ[d] = g[d][N];
            }
        }
        faceR = turnedR(P);
        if (!faceR)
        {
            faceR = turnedR(N);
        }
        if (atFace)
        {
            facePos(tW()[P], tW()[N], delta[facei]);
        }
        states
        (
            q[P], q[N], &gP, &gQ, delta[facei], qO[facei], qN[facei],
            eqJump(grav ? (*rho)[P] : 0, delta[facei], P),
            eqJump(grav ? (*rho)[N] : 0, delta[facei], N),
            sm(P), sm(N), ef(P), ef(N)
        );
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        Field<Type>& pO = qO.boundaryFieldRef()[patchi];
        Field<Type>& pN = qN.boundaryFieldRef()[patchi];

        if (p.coupled())
        {
            const Field<Type> qn(q.boundaryField()[patchi].patchNeighbourField());
            const vectorField& pd = delta.boundaryField()[patchi];
            const vectorField pWn
            (
                atFace
              ? tW().boundaryField()[patchi].patchNeighbourField()
              : tmp<vectorField>::New(p.size(), Zero)
            );
            const scalarField rn
            (
                grav
              ? rho->boundaryField()[patchi].patchNeighbourField()
              : tmp<scalarField>::New(p.size(), Zero)
            );
            const scalarField smN
            (
                smooth
              ? smooth->boundaryField()[patchi].patchNeighbourField()
              : tmp<scalarField>::New(p.size(), scalar(1))
            );
            const scalarField efN
            (
                eFac
              ? eFac->boundaryField()[patchi].patchNeighbourField()
              : tmp<scalarField>::New(p.size(), scalar(1))
            );

            PtrList<vectorField> gn(secondOrder ? nCmpt : 0);
            if (secondOrder)
            {
                for (direction d = 0; d < nCmpt; ++d)
                {
                    gn.set
                    (
                        d,
                        g[d].boundaryField()[patchi].patchNeighbourField()
                    );
                }
            }

            forAll(fc, i)
            {
                if (secondOrder)
                {
                    for (direction d = 0; d < nCmpt; ++d)
                    {
                        gP[d] = g[d][fc[i]];
                        gQ[d] = gn[d][i];
                    }
                }
                faceR = turnedR(fc[i]);
                if (atFace)
                {
                    facePos(tW()[fc[i]], pWn[i], pd[i]);
                }
                states
                (
                    q[fc[i]], qn[i], &gP, &gQ, pd[i], pO[i], pN[i],
                    eqJump(grav ? (*rho)[fc[i]] : 0, pd[i], fc[i]),
                    eqJump(rn[i], pd[i], fc[i]),
                    sm(fc[i]), smN[i], ef(fc[i]), efN[i]
                );
            }
        }
        else
        {
            const Field<Type>& qb = q.boundaryField()[patchi];
            const vectorField& Cf = mesh.Cf().boundaryField()[patchi];
            const vectorField& C = mesh.C().primitiveField();
            forAll(fc, i)
            {
                if (secondOrder)
                {
                    for (direction d = 0; d < nCmpt; ++d)
                    {
                        gP[d] = g[d][fc[i]];
                    }
                }
                // The mirror ghost carries the cell's own hydrostatic
                // jump, so the deviation is mirrored (decision 0030)
                Type ghost;
                faceR = turnedR(fc[i]);
                fP = 0.5;
                const vector dG(2*(Cf[i] - C[fc[i]]));
                const Type e(eqJump(grav ? (*rho)[fc[i]] : 0, dG, fc[i]));
                states
                (
                    q[fc[i]], 2*qb[i] - q[fc[i]] + e, &gP, &gP,
                    dG, pO[i], ghost, e, e,
                    sm(fc[i]), sm(fc[i]), ef(fc[i]), ef(fc[i])
                );
                pN[i] = pO[i];
            }
        }
    }
}


//- Acoustic Riemann solution at a face with unit normal n (from L to R):
//  face velocity vS and traction tS = sigma* & n. kj >= 0 replaces the
//  shear jump coefficient zsL zsR/(zsL + zsR) of the traction (flow
//  impedance, WP 3.6c); the velocity keeps the elastic impedances. kn >= 0
//  likewise replaces the normal jump coefficient zpL zpR/(zpL + zpR)
//  (slowFlowJump, WP F.8k).
inline void riemann
(
    const vector& n,
    const vector& vL, const symmTensor& sL, const scalar zpL, const scalar zsL,
    const vector& vR, const symmTensor& sR, const scalar zpR, const scalar zsR,
    vector& vS,
    vector& tS,
    const scalar kj = -1,
    const scalar kn = -1
)
{
    const vector tL(sL & n);
    const vector tR(sR & n);

    const scalar vnL = vL & n;
    const scalar vnR = vR & n;
    const scalar tnL = tL & n;
    const scalar tnR = tR & n;
    const vector vtL(vL - vnL*n);
    const vector vtR(vR - vnR*n);
    const vector ttL(tL - tnL*n);
    const vector ttR(tR - tnR*n);

    const scalar zp = zpL + zpR;
    const scalar zs = zsL + zsR;

    const scalar vn = (zpL*vnL + zpR*vnR + (tnR - tnL))/zp;
    const scalar tn =
        kn < 0
      ? (zpR*tnL + zpL*tnR + zpL*zpR*(vnR - vnL))/zp
      : (zpR*tnL + zpL*tnR)/zp + kn*(vnR - vnL);
    const vector vt((zsL*vtL + zsR*vtR + (ttR - ttL))/zs);
    const vector tt
    (
        kj < 0
      ? (zsR*ttL + zsL*ttR + zsL*zsR*(vtR - vtL))/zs
      : (zsR*ttL + zsL*ttR)/zs + kj*(vtR - vtL)
    );

    vS = vn*n + vt;
    tS = tn*n + tt;
}


//- Boundary kinds (decision 0018)
enum class boundaryKind
{
    coupled, empty, velocity, symmetry, traction, wall, wedge
};


boundaryKind kindOf
(
    const fvPatch& p,
    const fvPatchVectorField& pU,
    const HashTable<scalar>& walls
)
{
    if (walls.found(p.name()))
    {
        if (p.coupled() || isA<emptyFvPatch>(p))
        {
            FatalErrorInFunction
                << "Patch " << p.name() << " of type " << p.type()
                << " cannot be a wall" << exit(FatalError);
        }
        return boundaryKind::wall;
    }
    if (p.coupled())
    {
        if (isA<processorFvPatch>(p) || isA<cyclicFvPatch>(p))
        {
            return boundaryKind::coupled;
        }
        FatalErrorInFunction
            << "Patch " << p.name() << " of type " << p.type()
            << ": coupled patches other than cyclic and processor are not "
            << "supported by the Lagrange step" << exit(FatalError);
    }
    if (isA<emptyFvPatch>(p))
    {
        return boundaryKind::empty;
    }
    if (isA<wedgeFvPatch>(p))
    {
        return boundaryKind::wedge;     // WP 3.8a, decision 0061
    }
    if (isA<symmetryFvPatch>(p) || isA<symmetryPlaneFvPatch>(p))
    {
        return boundaryKind::symmetry;
    }
    if (pU.fixesValue())
    {
        return boundaryKind::velocity;
    }
    return boundaryKind::traction;
}


//- Riemann solution at a rigid wall at rest with unit normal n out of the
//  cell, from the cell-side state (vL, sL): v_n = 0 unless that pulls on
//  the wall (then zero traction); sticking shear clipped to mu |t_n|
//  (decision 0030). Returns face velocity v and traction t = sigma* & n.
//  A flowing cell (WP 3.6c) gives kj >= 0, its viscosity over the distance to
//  the wall, and sinMob = sin(phi_m). Whether the wall slides, and which way,
//  is still the elastic solution's to say. The shear on a wall that slides is
//  the wall's own friction or, if less, what the flowing material can carry
//  there. The cell's shear stress alone will not do: it lags, it holds half
//  the weight in a layer one cell thick, and with the wrong sign it pushed
//  the material along (decision 0191)
inline void wallFace
(
    const vector& n,
    const vector& vL, const symmTensor& sL,
    const scalar zp, const scalar zs, const scalar mu,
    vector& v, vector& t,
    const scalar kj = -1,
    const scalar adh = 0,
    const scalar sinMob = 0
)
{
    const vector tL(sL & n);
    const scalar vnL = vL & n;
    const scalar tnL = tL & n;
    const vector vtL(vL - vnL*n);
    const vector ttL(tL - tnL*n);

    const scalar tn = tnL - zp*vnL;
    if (tn >= 0)
    {
        v = (vnL - tnL/zp)*n + vtL - ttL/zs;
        t = Zero;
        return;
    }
    const vector ttStick(ttL - zs*vtL);
    const scalar magStick = mag(ttStick);
    // Coulomb with adhesion (rough walls, WP 4.3e): |tt| <= adh - tn mu
    const scalar limit = adh - tn*mu;
    vector tt(ttStick);
    v = Zero;
    if (kj < 0)
    {
        if (magStick > limit)
        {
            tt *= limit/magStick;
            v = vtL + (tt - ttL)/zs;
        }
    }
    else
    {
        // Flowing cell. Small elastic answer: the cell's shear stress with its
        // viscosity (0040). From the strength on (or the wall's friction, if
        // less): along the elastic answer, what the material can carry.
        // Weighted in between, so that nothing jumps where the elastic answer
        // changes its sign
        const scalar strength = min(-tn*sinMob, limit);
        const vector dir(magStick > VSMALL ? ttStick/magStick : vector(Zero));
        const vector ttFlow(ttL - kj*vtL);
        const scalar carried = max(ttFlow & dir, min(magStick, strength));
        if (magStick > limit && carried >= limit)
        {
            tt = limit*dir;
            v = vtL + (tt - ttL)/zs;
        }
        else
        {
            // The wall holds; what the material cannot carry it shears
            const scalar w =
                magStick < strength ? magStick/strength : scalar(1);
            tt = (1 - w)*ttFlow + w*carried*dir;
            const scalar magTt = mag(tt);
            if (magTt > limit)
            {
                tt *= limit/magTt;
            }
        }
    }
    t = tn*n + tt;
}


//- Copy the owner-side coupled face values to the other side:
//  vStar as is, F and phi negated. Cyclic locally, processor by message.
//  With the shear cap (dO, dN not null): the slip velocities seen by the
//  owner and the neighbour cell swap sides.
void syncCoupled
(
    const fvMesh& mesh,
    surfaceVectorField& vS,
    surfaceVectorField& F,
    surfaceScalarField& phi,
    surfaceVectorField* dO = nullptr,
    surfaceVectorField* dN = nullptr
)
{
    auto& bv = vS.boundaryFieldRef();
    auto& bF = F.boundaryFieldRef();
    auto& bp = phi.boundaryFieldRef();
    const bool slip = dO && dN;

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (isA<cyclicFvPatch>(p))
        {
            const cyclicFvPatch& cp = refCast<const cyclicFvPatch>(p);
            if (!cp.owner())
            {
                const label nbr = cp.neighbPatchID();
                const vectorField v(bv[nbr]);
                const vectorField f(-bF[nbr]);
                const scalarField ph(-bp[nbr]);
                bv[patchi] = v;
                bF[patchi] = f;
                bp[patchi] = ph;
                if (slip)
                {
                    const vectorField so(dN->boundaryField()[nbr]);
                    const vectorField sn(dO->boundaryField()[nbr]);
                    dO->boundaryFieldRef()[patchi] = so;
                    dN->boundaryFieldRef()[patchi] = sn;
                }
            }
        }
    }

    if (!UPstream::parRun())
    {
        return;
    }

    // One message per neighbour processor holding every owner-side patch
    // to it, keyed by the patch tag (unique per processor pair: the plain
    // processor patch and one per cyclic for processorCyclic)
    labelHashSet nbrProcs;
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (isA<processorFvPatch>(p))
        {
            nbrProcs.insert
            (
                refCast<const processorFvPatch>(p).neighbProcNo()
            );
        }
    }

    PstreamBuffers pBufs(UPstream::commsTypes::nonBlocking);

    for (const label proci : nbrProcs.sortedToc())
    {
        label n = 0;
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (isA<processorFvPatch>(p))
            {
                const processorPolyPatch& pp =
                    refCast<const processorFvPatch>(p).procPolyPatch();
                if (pp.neighbProcNo() == proci && pp.owner())
                {
                    ++n;
                }
            }
        }

        UOPstream os(proci, pBufs);
        os << n;
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (isA<processorFvPatch>(p))
            {
                const processorPolyPatch& pp =
                    refCast<const processorFvPatch>(p).procPolyPatch();
                if (pp.neighbProcNo() == proci && pp.owner())
                {
                    os  << label(pp.tag())
                        << vectorField(bv[patchi])
                        << vectorField(bF[patchi])
                        << scalarField(bp[patchi]);
                    if (slip)
                    {
                        os  << vectorField(dO->boundaryField()[patchi])
                            << vectorField(dN->boundaryField()[patchi]);
                    }
                }
            }
        }
    }

    pBufs.finishedSends();

    for (const label proci : nbrProcs.sortedToc())
    {
        UIPstream is(proci, pBufs);
        label n;
        is >> n;

        std::map
        <
            label,
            std::tuple<vectorField, vectorField, scalarField, vectorField, vectorField>
        > got;
        for (label k = 0; k < n; ++k)
        {
            label tag;
            vectorField v, f, so, sn;
            scalarField ph;
            is >> tag >> v >> f >> ph;
            if (slip)
            {
                is >> so >> sn;
            }
            got[tag] = std::make_tuple(v, f, ph, so, sn);
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (!isA<processorFvPatch>(p))
            {
                continue;
            }
            const processorPolyPatch& pp =
                refCast<const processorFvPatch>(p).procPolyPatch();
            if (pp.neighbProcNo() != proci || pp.owner())
            {
                continue;
            }

            const auto iter = got.find(label(pp.tag()));
            if (iter == got.end() || std::get<0>(iter->second).size() != p.size())
            {
                FatalErrorInFunction
                    << "No matching face values from processor " << proci
                    << " for patch " << p.name() << exit(FatalError);
            }
            const vectorField f(-std::get<1>(iter->second));
            const scalarField ph(-std::get<2>(iter->second));
            bv[patchi] = std::get<0>(iter->second);
            bF[patchi] = f;
            bp[patchi] = ph;
            if (slip)
            {
                // the sender's owner cell is this side's neighbour
                dO->boundaryFieldRef()[patchi] = std::get<4>(iter->second);
                dN->boundaryFieldRef()[patchi] = std::get<3>(iter->second);
            }
        }
    }
}


//- Hughes-Winget rotation for the spin increment dW:
//  Q = (I - dW/2)^-1 (I + dW/2)
inline tensor hughesWinget(const tensor& dW)
{
    return inv(I - 0.5*dW) & (I + 0.5*dW);
}


// Free surface (WP 3.2a, decision 0031) ---------------------------------------

//- Volume fraction thresholds (decision 0021 rule 1)
static const scalar alphaEmpty = 1e-12;
//  A cell with less void than 1e-9 follows the rules of a full one, but keeps
//  its void (decision 0234): until 2.4.0 a gap below 1e-12 was dropped and
//  switched the rules, and there the last digit of the fill decided the step
static const scalar alphaFull = 1 - 1e-9;

//- Loose falling material (decision 0173): a cell with more void than
//  looseVoid is not part of a solid block; one with less than looseEdge of
//  the fraction above it is the front of a stream; one below looseDust is a
//  trace that a flux alpha U could not move (fluxes below 1e-9 are dropped)
static const scalar looseVoid = 0.01;
static const scalar looseEdge = 0.1;
static const scalar looseDust = 1e-6;


//- Weight of the full rules for a cell of volume fraction a, with the
//  blend (WP 3.6h, decision 0049): 1 for void <= v1, 0 for void >= v2
//  (defaults 1e-4, 1e-2), linear in log(void) between. Without the blend
//  (v2 = 0): 1 if full, else 0.
inline scalar fullWeight(const scalar a, const scalar v1, const scalar v2)
{
    if (a >= alphaFull)
    {
        return 1;
    }
    if (!(v2 > 0))
    {
        return 0;
    }
    const scalar v = 1 - a;
    if (v <= v1)
    {
        return 1;
    }
    if (v >= v2)
    {
        return 0;
    }
    return Foam::log(v2/v)/Foam::log(v2/v1);
}


//- Axis of a face normal to an axis (Cartesian mesh, checked at start)
inline direction faceAxis(const vector& S)
{
    const vector a(cmptMag(S));
    return a.x() >= a.y() && a.x() >= a.z() ? 0 : (a.y() >= a.z() ? 1 : 2);
}


//- Slab side per axis (+1 towards +x_a, -1 towards -x_a, 0 spread or
//  full) and the smooth flag (cell and every neighbour full), decision
//  0021 rule 2 face by face: the slab leans towards the fuller of the two
//  neighbours along each axis; walls, symmetry planes and prescribed
//  velocity patches mirror the cell, traction-free patches count as empty.
//  alpha must have its coupled patches evaluated.
//  Rule 9 (decision 0024, C++ in decision 0032) when gAxis >= 0 (the axis
//  of gravity): a partly filled cell with alpha >= 0.1 is spread (lean 0)
//  along each other axis d where its Youngs (1-2-1) alpha gradient is
//  larger along gAxis than along d.
void slabSides
(
    const fvMesh& mesh,
    const volScalarField& alpha,
    const UList<boundaryKind>& kinds,
    vectorField& lean,
    scalarField& smooth,
    const label gAxis = -1,
    const scalar v1 = 0,
    const scalar v2 = 0,
    const vector& gVec = Zero,
    const surfaceScalarField* faceOpen = nullptr,
    const List<tensor>* frame = nullptr,
    const vectorField* hLines = nullptr,
    const boolList* lifted = nullptr
)
{
    // Angled meshes (WP G.2, decision 0104): a face's area vector in the
    // cell's mesh-line frame; the vector itself on axis-aligned meshes
    auto L = [frame](const label c, const vector& S) -> vector
    {
        return frame ? ((*frame)[c] & S) : S;
    };
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& a = alpha.primitiveField();

    // Fraction beyond the + and - face along each axis (default: mirror)
    vectorField aPlus(mesh.nCells()), aMinus(mesh.nCells());
    forAll(a, celli)
    {
        aPlus[celli] = a[celli]*vector::one;
        aMinus[celli] = aPlus[celli];
    }
    auto set = [&](const label c, const vector& Sout0, const scalar ab)
    {
        const vector Sout(L(c, Sout0));
        const direction d = faceAxis(Sout);
        if (Sout[d] > 0)
        {
            aPlus[c][d] = ab;
        }
        else
        {
            aMinus[c][d] = ab;
        }
    };
    // Immersed walls (WP 4.3c): a face closed by a body mirrors the cell,
    // as a wall patch
    auto closed = [&](const label patchi, const label i) -> bool
    {
        if (!faceOpen)
        {
            return false;
        }
        return
            patchi < 0
          ? (*faceOpen)[i] <= 0
          : faceOpen->boundaryField()[patchi][i] <= 0;
    };
    forAll(own, facei)
    {
        if (closed(-1, facei)) continue;
        set(own[facei], Sf[facei], a[nei[facei]]);
        set(nei[facei], -Sf[facei], a[own[facei]]);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pS = p.Sf();
        if (kinds[patchi] == boundaryKind::coupled)
        {
            const scalarField an
            (
                alpha.boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                if (closed(patchi, i)) continue;
                set(fc[i], pS[i], an[i]);
            }
        }
        else if (kinds[patchi] == boundaryKind::traction)
        {
            forAll(fc, i)
            {
                if (closed(patchi, i)) continue;
                set(fc[i], pS[i], 0);
            }
        }
    }

    // A wall above the cell (outward normal against gravity, a ceiling)
    // counts as empty for the slab side only (WP 3.6e, decision 0050):
    // mirrored, it made splashed material lean against the ceiling, never
    // touch the face below and fall in place forever. The smooth flag keeps
    // the mirror (a full cell under a lid stays second order). Material that
    // the pore gas lifts falls upwards (lifted, decision 0209): for it that
    // wall is the floor; mirrored, the last layer under a rising bed leaned
    // on the floor, gained speed and stayed where it was
    vectorField aPlusL(aPlus), aMinusL(aMinus);
    if (mag(gVec) > 0)
    {
        forAll(mesh.boundary(), patchi)
        {
            if
            (
                kinds[patchi] != boundaryKind::wall
             && kinds[patchi] != boundaryKind::velocity
            )
            {
                continue;
            }
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& fc = p.faceCells();
            const vectorField& pS = p.Sf();
            forAll(fc, i)
            {
                const scalar down =
                    lifted && (*lifted)[fc[i]] ? -1 : 1;
                if (down*(pS[i] & gVec) < -1e-6*mag(pS[i])*mag(gVec))
                {
                    const vector Sl(L(fc[i], pS[i]));
                    const direction d = faceAxis(Sl);
                    if (Sl[d] > 0)
                    {
                        aPlusL[fc[i]][d] = 0;
                    }
                    else
                    {
                        aMinusL[fc[i]][d] = 0;
                    }
                }
            }
        }
    }

    lean.setSize(mesh.nCells());
    smooth.setSize(mesh.nCells());
    forAll(a, celli)
    {
        // With the blend a nearly full cell (weight >= 1/2, void below
        // sqrt(v1 v2)) has an upright slab: it touches all its faces
        const bool blend = v2 > 0;
        const bool full =
            blend
          ? fullWeight(a[celli], v1, v2) >= 0.5
          : a[celli] >= alphaFull;
        const vector dif(aPlusL[celli] - aMinusL[celli]);
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            lean[celli][d] =
                (full || mag(dif[d]) <= 1e-9) ? 0 : sign(dif[d]);
        }
        if (blend)
        {
            // Smallest weight of the cell and its neighbours
            scalar w = fullWeight(a[celli], v1, v2);
            for (direction d = 0; d < vector::nComponents; ++d)
            {
                w = min(w, fullWeight(aPlus[celli][d], v1, v2));
                w = min(w, fullWeight(aMinus[celli][d], v1, v2));
            }
            smooth[celli] = w;
        }
        else
        {
            smooth[celli] =
                (
                    full
                 && cmptMin(aPlus[celli]) >= alphaFull
                 && cmptMin(aMinus[celli]) >= alphaFull
                )
              ? 1 : 0;
        }
    }

    if (gAxis < 0)
    {
        return;
    }

    // Rule 9: centred alpha differences D per axis (aPlus - aMinus), then
    // the 1-2-1 sum of D_d over the neighbours along e (e != d); the
    // neighbour beyond a non-coupled boundary is the cell itself (copy)
    tmp<volVectorField> tD = workField<vector>(mesh, "alphaDif", dimless);
    volVectorField& D = tD.ref();
    D.primitiveFieldRef() = aPlus - aMinus;
    if (frame)
    {
        // Angled cells (WP G.2, decision 0104): the differences along the
        // mesh lines, D_a ~ 2 h_a t_a.grad(alpha), become the gradient's
        // x, y, z components (times 2 h, h the mean line length), so the
        // rule compares the gradient along gravity with the horizontal
        // one, as on an axis-aligned mesh. Along the mesh lines a leaning
        // column mixed the surface slope into the gradient along gravity
        vectorField& Dp = D.primitiveFieldRef();
        forAll(Dp, celli)
        {
            const vector& h = (*hLines)[celli];
            const scalar hm = cmptAv(h);
            vector q(Dp[celli]);
            for (direction k = 0; k < vector::nComponents; ++k)
            {
                q[k] *= h[k] > VSMALL ? hm/h[k] : 0;
            }
            Dp[celli] = inv((*frame)[celli]) & q;
        }
    }
    D.correctBoundaryConditions();
    const vectorField& Dc = D.primitiveField();

    // Neighbour D along each axis and side: index 2 e + (0 for +, 1 for -)
    List<FixedList<vector, 6>> Dn(mesh.nCells());
    forAll(Dn, celli)
    {
        Dn[celli] = Dc[celli];
    }
    auto setN = [&](const label c, const vector& Sout0, const vector& Db)
    {
        const vector Sout(L(c, Sout0));
        const direction e = faceAxis(Sout);
        Dn[c][2*e + (Sout[e] > 0 ? 0 : 1)] = Db;
    };
    forAll(own, facei)
    {
        setN(own[facei], Sf[facei], Dc[nei[facei]]);
        setN(nei[facei], -Sf[facei], Dc[own[facei]]);
    }
    forAll(mesh.boundary(), patchi)
    {
        if (kinds[patchi] != boundaryKind::coupled)
        {
            continue;
        }
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pS = p.Sf();
        const vectorField dn(D.boundaryField()[patchi].patchNeighbourField());
        forAll(fc, i)
        {
            setN(fc[i], pS[i], dn[i]);
        }
    }

    const direction g = direction(gAxis);
    const Vector<label>& geomD = mesh.geometricD();
    forAll(a, celli)
    {
        if (a[celli] < 0.1 || a[celli] >= alphaFull)
        {
            continue;
        }
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            if (d == g || geomD[d] < 0 || lean[celli][d] == 0)
            {
                continue;
            }
            // gradient along d, smoothed along g; along g, smoothed along d
            const scalar Gd =
                2*Dc[celli][d] + Dn[celli][2*g][d] + Dn[celli][2*g + 1][d];
            const scalar Gg =
                2*Dc[celli][g] + Dn[celli][2*d][g] + Dn[celli][2*d + 1][g];
            if (mag(Gg) > mag(Gd))
            {
                lean[celli][d] = 0;
            }
        }
    }
}


//- Loose falling material (decision 0173). A slab cannot stand for a thin
//  stream: where the stream thins out downwards the slab leans up, away from
//  the face it should fall through, and holds everything until the cell is
//  full; where it leans down it hands the whole cell on within a few steps.
//  On entry loose = 1 in the partly filled cells that fall. Along gravity,
//  such a cell
//    - keeps its slab up while it holds less than looseEdge of the fraction
//      above it (the front of a stream arrives);
//    - puts its slab down onto a wall or material that does not fall
//      (loose = 2: it lands), and if it is only a trace;
//    - keeps the slab rule next to a full cell, and where the last of the
//      stream lands with nothing above it (loose = 0);
//    - else is spread: the flux through its lower face is alpha U.
void looseSides
(
    const fvMesh& mesh,
    const volScalarField& alpha,
    const UList<boundaryKind>& kinds,
    volScalarField& loose,
    vectorField& lean,
    const vector& gVec,
    const surfaceScalarField* faceOpen = nullptr,
    const List<tensor>* frame = nullptr
)
{
    auto L = [frame](const label c, const vector& S) -> vector
    {
        return frame ? ((*frame)[c] & S) : S;
    };
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& a = alpha.primitiveField();
    scalarField& l = loose.primitiveFieldRef();

    // Fraction above and below; what lies below (0 nothing, 1 falling
    // material, 2 a wall or material that does not fall)
    scalarField above(a.size(), Zero), below(a.size(), Zero);
    labelList under(a.size(), Zero);
    auto set = [&]
    (
        const label c, const vector& Sout0,
        const scalar an, const scalar ln, const bool wall
    )
    {
        if (l[c] < 0.5)
        {
            return;
        }
        const vector Sout(L(c, Sout0)), gl(L(c, gVec));
        const direction d = faceAxis(gl);
        if (faceAxis(Sout) != d)
        {
            return;
        }
        if (Sout[d]*gl[d] < 0)
        {
            above[c] = an;
        }
        else
        {
            below[c] = an;
            under[c] = (wall || (an > alphaEmpty && ln < 0.5)) ? 2
              : an > alphaEmpty ? 1 : 0;
        }
    };
    forAll(own, facei)
    {
        const label P = own[facei], N = nei[facei];
        const bool shut = faceOpen && (*faceOpen)[facei] <= 0;
        set(P, Sf[facei], shut ? 0 : a[N], shut ? 0 : l[N], shut);
        set(N, -Sf[facei], shut ? 0 : a[P], shut ? 0 : l[P], shut);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pS = p.Sf();
        scalarField an, ln;
        if (p.coupled())
        {
            an = alpha.boundaryField()[patchi].patchNeighbourField();
            ln = loose.boundaryField()[patchi].patchNeighbourField();
        }
        const bool open = kinds[patchi] == boundaryKind::traction;
        forAll(fc, i)
        {
            if (faceOpen && faceOpen->boundaryField()[patchi][i] <= 0)
            {
                set(fc[i], pS[i], 0, 0, true);
            }
            else if (p.coupled())
            {
                set(fc[i], pS[i], an[i], ln[i], false);
            }
            else
            {
                set(fc[i], pS[i], 0, 0, !open);
            }
        }
    }

    forAll(a, celli)
    {
        if (l[celli] < 0.5)
        {
            continue;
        }
        const vector gl(L(celli, gVec));
        const direction d = faceAxis(gl);
        const scalar down = sign(gl[d]);
        if
        (
            max(above[celli], below[celli]) >= 1 - looseVoid
         || (under[celli] == 2 && above[celli] < looseDust)
        )
        {
            l[celli] = 0;
        }
        else if (a[celli] < looseEdge*above[celli])
        {
            lean[celli][d] = -down;
        }
        else if (under[celli] == 2)
        {
            lean[celli][d] = down;
            l[celli] = 2;
        }
        else
        {
            lean[celli][d] = a[celli] < looseDust ? down : 0;
        }
    }
    loose.correctBoundaryConditions();
}


//- Does the material of a cell touch its face with outward area vector
//  Sout (non-empty and its slab not leaning away)?
inline bool touches(const scalar a, const vector& lean, const vector& Sout)
{
    if (a <= alphaEmpty)
    {
        return false;
    }
    if (a >= alphaFull)
    {
        return true;
    }
    const direction d = faceAxis(Sout);
    return lean[d]*sign(Sout[d]) > -0.5;
}


//- Speed along n (out of the cell) of the surface of a cell's material that
//  carries no load: the material's own, plus what it springs back when its
//  pressure is let go (one-sided acoustic relation)
inline scalar surfaceSpeed
(
    const vector& n, const vector& v, const symmTensor& s, const scalar zp
)
{
    return (v & n) - ((s & n) & n)/zp;
}


//- Share of the step in which two surfaces are in contact: they close a gap
//  with the speed w and touch from then on (0: they do not meet)
inline scalar contactShare(const scalar gap, const scalar w, const scalar dt)
{
    return dt*w > gap ? (gap > 0 ? 1 - gap/(dt*w) : 1) : 0;
}


//- Do the two sides of a face meet within the step (decision 0180), and for
//  which share of it are they in contact (0: they do not meet)? n from L
//  to R, h the distance of the cell centres. A slab that does not touch the
//  face leaves the cell's void as a gap. The two surfaces move freely until
//  the gap is closed; if that happens within the step the sides are in
//  contact for the rest of it. Without this the face moved with the side
//  that touches it, and that side pushed material into a cell with a hair
//  of void without feeling its pressure, until it burst; and a bed at rest
//  lost the load between two cells for a step wherever round-off left a
//  void of 1e-10.
inline scalar meet
(
    const vector& n,
    const vector& vL, const symmTensor& sL, const scalar zpL,
    const scalar aL, const bool touchL,
    const vector& vR, const symmTensor& sR, const scalar zpR,
    const scalar aR, const bool touchR,
    const scalar h, const scalar dt
)
{
    if (aL <= alphaEmpty || aR <= alphaEmpty)
    {
        return 0;
    }
    if (touchL && touchR)
    {
        return 1;
    }
    return contactShare
    (
        h*((touchL ? 0 : 1 - aL) + (touchR ? 0 : 1 - aR)),
        surfaceSpeed(n, vL, sL, zpL) + surfaceSpeed(-n, vR, sR, zpR),
        dt
    );
}


//- The same at a wall that moves with vW, n out of the material, gap the
//  void between the material and the wall [m]
inline scalar meetsWall
(
    const vector& n, const vector& v, const symmTensor& s, const scalar zp,
    const scalar a, const vector& vW, const scalar gap, const scalar dt
)
{
    return
        a > alphaEmpty
      ? contactShare(gap, surfaceSpeed(n, v, s, zp) - (vW & n), dt)
      : 0;
}


//- Material that lands through a face (decision 0173), for voidFace: the
//  fraction aL if the L cell (loose lL = 2) lands on R, -aR if R lands on L,
//  else 0. S from L to R and gravity g in the mesh-line frame.
inline scalar landing
(
    const vector& S, const vector& g,
    const scalar aL, const scalar lL, const scalar aR, const scalar lR
)
{
    const direction d = faceAxis(g);
    if (faceAxis(S) != d || aL <= alphaEmpty || aR <= alphaEmpty)
    {
        return 0;
    }
    const bool down = S[d]*g[d] > 0;
    return down && lL > 1.5 ? aL : !down && lR > 1.5 ? -aR : 0;
}


//- Velocity along a face of material that nothing touches there: its own,
//  plus what it springs back when its shear stress is let go (decision
//  0187). n points out of the material
inline vector alongFree
(
    const vector& n, const vector& v, const symmTensor& s, const scalar zs
)
{
    const vector t(s & n);
    return v - (v & n)*n - (t - (t & n)*n)/zs;
}


//- A face whose sides are apart for the part w of the step (decision 0187):
//  each side then strains with its own speed along the face, not with that
//  of the other side, which slides past it across the gap. Adds the
//  differences from vS, the face velocity while apart, to the slips dO, dN
//  seen by the two sides
inline void apart
(
    const vector& n, const scalar w, const vector& vS,
    const vector& vL, const symmTensor& sL, const scalar zsL, const bool hasL,
    const vector& vR, const symmTensor& sR, const scalar zsR, const bool hasR,
    vector& dO, vector& dN
)
{
    const vector vt(vS - (vS & n)*n);
    if (hasL)
    {
        dO += w*(alongFree(n, vL, sL, zsL) - vt);
    }
    if (hasR)
    {
        dN += w*(alongFree(-n, vR, sR, zsR) - vt);
    }
}


//- Velocity of a traction-free face from the one-sided (characteristic)
//  relation of one side. n from L to R; side +1: the L state (vL, sL)
//  with impedances of L; side -1: the R state.
inline vector oneSided
(
    const vector& n, const label side,
    const vector& v, const symmTensor& s, const scalar zp, const scalar zs
)
{
    const vector t(s & n);
    const scalar vn = v & n;
    const scalar tn = t & n;
    const vector vt(v - vn*n);
    const vector tt(t - tn*n);
    return (vn - side*tn/zp)*n + vt - side*tt/zs;
}


//- Free-surface face (decision 0021 rules 3 and 4): contact face (both
//  sides touch) gets the Riemann solution unless its normal traction pulls
//  harder than the tensile strength sT (0: no tensile strength, decision
//  0054) by more than rounding (0230); every other face is
//  traction-free with the one-sided velocity of the side that touches it
//  (owner first), else of the side(s) holding material, else zero.
//  With loose (decision 0173) a face that parts between two sides which both
//  touch it moves with the side its material comes from. With land > 0 (the
//  fraction of the L state, which lands on R) or < 0 (minus that of the R
//  state, which lands on L) the face is free and moves with the mixture, so
//  that only material enters the cell below, not the stream's void.
//  Returns true for a contact face (Riemann solution kept).
inline bool voidFace
(
    const vector& n,
    const vector& vL, const symmTensor& sL, const scalar zpL, const scalar zsL,
    const bool hasL, const bool touchL,
    const vector& vR, const symmTensor& sR, const scalar zpR, const scalar zsR,
    const bool hasR, const bool touchR,
    const scalar sT,
    vector& vS,
    vector& tS,
    const scalar kj = -1,
    const scalar kn = -1,
    const bool loose = false,
    const scalar land = 0
)
{
    if (land != 0)
    {
        tS = Zero;
        vS = land > 0 ? land*vL + (1 - land)*vR : (1 + land)*vL - land*vR;
        return false;
    }
    bool fromR = false;
    if (touchL && touchR)
    {
        riemann(n, vL, sL, zpL, zsL, vR, sR, zpR, zsR, vS, tS, kj, kn);
        // A falling stream pulls with the rounding of its speeds, or pushes
        // with it. That sign must not decide whether a face passes shear on
        const scalar rounding = 1e-12*max(zpL, zpR)*(mag(vL) + mag(vR));
        if ((tS & n) <= sT + rounding)
        {
            return true;
        }
        fromR = loose && ((vL + vR) & n) < 0;
    }
    tS = Zero;
    if (touchL && !fromR)
    {
        vS = oneSided(n, 1, vL, sL, zpL, zsL);
    }
    else if (touchR)
    {
        vS = oneSided(n, -1, vR, sR, zpR, zsR);
    }
    else if (hasL && hasR)
    {
        vS =
            0.5
           *(
                oneSided(n, 1, vL, sL, zpL, zsL)
              + oneSided(n, -1, vR, sR, zpR, zsR)
            );
    }
    else if (hasL)
    {
        vS = oneSided(n, 1, vL, sL, zpL, zsL);
    }
    else if (hasR)
    {
        vS = oneSided(n, -1, vR, sR, zpR, zsR);
    }
    else
    {
        vS = Zero;
    }
    return false;
}


//- Principal stresses w, descending, and their directions, the columns of V,
//  by the Jacobi rotations of the material models
inline void principalAxes(const symmTensor& T, double w[3], double V[3][3])
{
    const double A[3][3] =
    {
        {T.xx(), T.xy(), T.xz()},
        {T.xy(), T.yy(), T.yz()},
        {T.xz(), T.yz(), T.zz()}
    };
    cel::constitutive::symmetricEigen(A, w, V);
}


//- Principal stresses, ascending. In a plane or a wedge the third direction
//  is one of the principal ones and the other two follow from a square
//  root. Not OpenFOAM's eigenValues: it solves a cubic, and where two
//  principal stresses are nearly equal, as sideways in every bed at rest, it
//  often finds only one real root and returns 0 for one of the others. The
//  shear cap then took a face for yielding that was far from it (decision
//  0183)
inline vector principal(const symmTensor& T)
{
    vector ev;
    if (sqr(T.xz()) + sqr(T.yz()) <= 1e-24*magSqr(T))
    {
        const scalar c = 0.5*(T.xx() + T.yy());
        const scalar r =
            Foam::sqrt(sqr(0.5*(T.xx() - T.yy())) + sqr(T.xy()));
        ev = vector(c - r, c + r, T.zz());
        std::sort(ev.begin(), ev.end());
    }
    else
    {
        double w[3], V[3][3];
        principalAxes(T, w, V);
        ev = vector(w[2], w[1], w[0]);
    }
    return ev;
}


//- Mohr-Coulomb yield function (s1 - s3)/2 + (s1 + s3)/2 sin(phi)
//  - c cos(phi) of a stress (tension positive)
inline scalar mcYield(const symmTensor& s, const scalar sinPhi, const scalar cCos)
{
    const vector ev(principal(s));
    const scalar s1 = cmptMax(ev);
    const scalar s3 = cmptMin(ev);
    return 0.5*(s1 - s3) + 0.5*(s1 + s3)*sinPhi - cCos;
}


//- Flow impedance (WP 3.6c, decision 0040). Tangent viscosity
//  d tau/d gamma_dot of the Jop mu(I) law at a cell's stress s, for
//  Mohr-Coulomb: tau = sin(phi_m) p_m with p_m = c cot(phi) - (s1 + s3)/2,
//  mu = tan(phi_m), I = I0 (mu - mu_s)/(mu_2 - mu), P = -tr(s)/3:
//  eta = p_m (1 + mu^2)^-1.5 (mu_2 - mu_s) I0/(I0 + I)^2 d sqrt(rho_s/P).
//  law = (mu_s, mu_2, I0, d, rho_s). Returns 0 for a cell more than
//  flowBand below the static surface in sin(phi) (not flowing; the band
//  keeps cells that hover at the static surface from switching every step,
//  which locked stiff layers) and sets sinMob = sin(phi_m) (0 if p_m <= 0).
static const scalar flowBand = 0.03;

inline scalar flowViscosity
(
    const symmTensor& s,
    const FixedList<scalar, 5>& law,
    const scalar cCot,
    scalar& sinMob
)
{
    sinMob = 0;
    const vector ev(principal(s));
    const scalar s1 = cmptMax(ev);
    const scalar s3 = cmptMin(ev);
    const scalar pm = cCot - 0.5*(s1 + s3);
    const scalar P = -tr(s)/3;
    // P so small that rhoS/P would overflow (a floating-point trap; the
    // stress-free silo fill at its first step, WP 3.6d): no flow viscosity,
    // as at P <= 0 (same guard as FrictionLaw::inertialNumber)
    if (pm <= 0 || !(P > 1e-300*law[4]))
    {
        return 0;
    }
    sinMob = min(0.5*(s1 - s3)/pm, 1 - 1e-12);
    const scalar muS = law[0], mu2 = law[1], I0 = law[2];
    const scalar sinS = muS/Foam::sqrt(1 + sqr(muS));
    if (sinMob < sinS*(1 - flowBand))
    {
        return 0;
    }
    const scalar mu =
        min
        (
            max(sinMob/Foam::sqrt(1 - sqr(sinMob)), muS),
            muS + (1 - 1e-6)*(mu2 - muS)
        );
    const scalar In = I0*(mu - muS)/(mu2 - mu);
    return
        pm*Foam::pow(1 + sqr(mu), -1.5)*(mu2 - muS)*I0/sqr(I0 + In)
       *law[3]*Foam::sqrt(law[4]/P);
}


//- Size of the deviator as Mohr-Coulomb reads it: (s1 - s3)/2 + sinPhi (s1 +
//  s3)/2 of the deviatoric part. The material carries it at the mean stress m
//  while it is at most sinPhi (c cot(phi) - m)
inline scalar shearLoad(const symmTensor& s, const scalar sinPhi)
{
    const vector ev(principal(s));
    const scalar m = tr(s)/3;
    const scalar a1 = cmptMax(ev) - m, a3 = cmptMin(ev) - m;
    return 0.5*(a1 - a3) + 0.5*sinPhi*(a1 + a3);
}


//- Shear jump coefficient of a face between two cells (flow impedance):
//  each side contributes zs, or 2 eta/delta if flowing (whichever is
//  smaller), in series. delta is the distance between the cell centres.
inline scalar flowJump
(
    const scalar zsL, const scalar etaL,
    const scalar zsR, const scalar etaR,
    const scalar delta
)
{
    const scalar kL = etaL > 0 ? min(zsL, 2*etaL/delta) : zsL;
    const scalar kR = etaR > 0 ? min(zsR, 2*etaR/delta) : zsR;
    return (kL > 0 && kR > 0) ? kL*kR/(kL + kR) : 0;
}


//- Components of the normal stresses along x, y and z
static const direction diag3Of[3] =
    {symmTensor::XX, symmTensor::YY, symmTensor::ZZ};


//- Rule 8 (decision 0023; C++ decision 0032): shear cap at a contact face
//  with unit normal n (L to R). The face stress is the mean of the two
//  cells' stresses sMean with its n row replaced by the Riemann traction
//  tS. The shear jump term zsL zsR (vtR - vtL)/(zsL + zsR) is scaled back
//  until the yield function is no larger than without it (or zero): with a
//  formula in plane and wedge cases, third the direction across them, and
//  with largestShare in 3D (third -1). A capped face slips: L sees
//  vtL + (tt - ttL)/zsL, R sees vtR - (tt - ttR)/zsR. Returns true if
//  capped, with tS changed and the tangential velocities dL, dR that L and
//  R see, relative to vS.
inline bool capShear
(
    const vector& n,
    const vector& vL, const symmTensor& sL, const scalar zsL,
    const vector& vR, const symmTensor& sR, const scalar zsR,
    const symmTensor& sMean,
    const scalar sinPhi, const scalar cCos,
    const label third,
    const vector& vS,
    vector& tS,
    vector& dL,
    vector& dR
)
{
    if (zsL <= 0 || zsR <= 0)
    {
        return false;
    }
    const vector tL(sL & n);
    const vector tR(sR & n);
    const vector ttL(tL - (tL & n)*n);
    const vector ttR(tR - (tR & n)*n);
    const vector vtL(vL - (vL & n)*n);
    const vector vtR(vR - (vR & n)*n);
    const scalar zs = zsL + zsR;
    const vector tb((zsR*ttL + zsL*ttR)/zs);
    const vector tj(zsL*zsR*(vtR - vtL)/zs);
    const scalar tn = tS & n;

    // face stress: tangential block of sMean, n row from the traction
    const tensor P(I - sqr(n));
    const tensor A(P & tensor(sMean) & P);
    scalar lo = 0;
    if (third >= 0)
    {
        // In a plane or a wedge the direction "third" is a principal one, and
        // the yield function f grows with the radius R of the circle of the
        // other two stresses, R^2 = ((st - tn)/2)^2 + |tt|^2. f is the
        // largest of three lines in R, one for each pair of largest and
        // smallest stress; Ry is where it reaches zero. Allowed is
        // |tb + x tj|^2 <= |tb|^2 + d2 with d2 = Ry^2 - R(tb)^2, or 0 when
        // the face is beyond yield without the jump. A bisection for x hung
        // on the last digits where f is flat (decision 0182)
        const scalar s3 = sMean.component(diag3Of[third]);
        const scalar st = tr(A) - s3;
        const scalar c = 0.5*(st + tn);
        const scalar Rb =
            Foam::sqrt(sqr(0.5*(st - tn)) + magSqr(tb));
        const scalar Ry = min
        (
            cCos - c*sinPhi,
            min
            (
                c + (2*cCos - (1 + sinPhi)*s3)/(1 - sinPhi),
                (2*cCos + (1 - sinPhi)*s3)/(1 + sinPhi) - c
            )
        );
        const scalar d2 = Ry > Rb ? (Ry - Rb)*(Ry + Rb) : 0;
        const scalar b = tb & tj;
        const scalar j2 = magSqr(tj);
        // a jump below 1e-20 Pa is none; the products below would underflow
        if (j2 <= 1e-40 || j2 + 2*b <= d2)
        {
            return false;
        }
        lo = eulerianDetail::shearShare(b, j2, d2);
    }
    else
    {
        auto faceYield = [&](const vector& tt)
        {
            return mcYield
            (
                symm(A + tn*sqr(n) + (n*tt) + (tt*n)),
                sinPhi,
                cCos
            );
        };
        const scalar f0 = faceYield(tb);
        const scalar f1 = faceYield(tb + tj);
        const scalar lim = max(f0, scalar(0));
        if (f1 <= lim)
        {
            return false;
        }
        lo = eulerianDetail::largestShare
        (
            [&](const scalar x) { return faceYield(tb + x*tj); },
            f0, f1, lim
        );
    }
    const vector tt(tb + lo*tj);
    tS = tn*n + tt;
    const vector vtS(vS - (vS & n)*n);
    dL = vtL + (tt - ttL)/zsL - vtS;
    dR = vtR - (tt - ttR)/zsR - vtS;
    return true;
}


//- Rule 12 (decision 0028; C++ WP 3.4b, decision 0035): normal jump cap at
//  a contact face with unit normal n (L to R), after the shear cap. The
//  face stress is the tangential block of sMean with the n row from the
//  traction tS (tangential part as left by rule 8). The normal jump term
//  zpL zpR (vnR - vnL)/(zpL + zpR) is scaled back (largestShare) until
//  the yield function is no larger than without it (or zero). The
//  face keeps one normal velocity (geometry, remap); each side's own
//  characteristic at the capped traction gives the normal velocity it
//  sees, returned as dL, dR (along n, relative to vS). Returns true if
//  capped, with tS changed.
inline bool capNormal
(
    const vector& n,
    const vector& vL, const symmTensor& sL, const scalar zpL,
    const vector& vR, const symmTensor& sR, const scalar zpR,
    const symmTensor& sMean,
    const scalar sinPhi, const scalar cCos,
    const vector& vS,
    vector& tS,
    vector& dL,
    vector& dR
)
{
    if (zpL <= 0 || zpR <= 0)
    {
        return false;
    }
    const scalar tnL = (sL & n) & n;
    const scalar tnR = (sR & n) & n;
    const scalar vnL = vL & n;
    const scalar vnR = vR & n;
    const scalar zp = zpL + zpR;
    const scalar nb = (zpR*tnL + zpL*tnR)/zp;
    const scalar nj = zpL*zpR*(vnR - vnL)/zp;
    const vector tt(tS - (tS & n)*n);

    const tensor P(I - sqr(n));
    const tensor A(P & tensor(sMean) & P);
    auto faceYield = [&](const scalar tn)
    {
        return mcYield
        (
            symm(A + tn*sqr(n) + (n*tt) + (tt*n)),
            sinPhi,
            cCos
        );
    };

    const scalar f0 = faceYield(nb);
    const scalar f1 = faceYield(nb + nj);
    const scalar lim = max(f0, scalar(0));
    if (f1 <= lim)
    {
        return false;
    }
    const scalar lo = eulerianDetail::largestShare
    (
        [&](const scalar x) { return faceYield(nb + x*nj); },
        f0, f1, lim
    );
    const scalar tn = nb + lo*nj;
    tS = tn*n + tt;
    const scalar vnS = vS & n;
    dL = (vnL + (tn - tnL)/zpL - vnS)*n;
    dR = (vnR - (tn - tnR)/zpR - vnS)*n;
    return true;
}

//- Immersed walls (WP 4.3a): a small cut cell and the cell it is mixed
//  with act as one cell. Sums f over each group (target plus its small
//  cells) and gives every member the sum. mixTo: target of each small cell
//  (-1 for others)
template<class Type>
void groupSum(const labelList& mixTo, Field<Type>& f)
{
    const Field<Type> f0(f);
    forAll(mixTo, celli)
    {
        if (mixTo[celli] >= 0)
        {
            f[mixTo[celli]] += f0[celli];
        }
    }
    forAll(mixTo, celli)
    {
        if (mixTo[celli] >= 0)
        {
            f[celli] = f[mixTo[celli]];
        }
    }
}

} // End namespace lagrangeStepDetail
} // End namespace Foam


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::vector Foam::eulerianSolid::fastPart
(
    const vector& d,
    vector& mean,
    const scalar most,
    const scalar crossed,
    const scalar near,
    const scalar settles,
    const scalar dt,
    const scalar tau
) const
{
    // The mean catches up faster where it is large beside 0.3 times the slip
    // of the material: what lasts there is a steady stress. What a sliding
    // band leaves beside it is an eighth of its slip (decision 0228). Only
    // while the material settles: once it stands the steady stress is known,
    // and the long memory damps a stress pattern that would grow (0233)
    const vector gap(d - mean);
    const scalar faster =
        1
      + settles*jumpCatchUp_*magSqr(mean)
       /max(magSqr(mean) + sqr(0.3)*near, VSMALL);
    mean += min(faster*dt/(dt + tau), scalar(1))*gap;
    mean /= 1 + crossed;
    const scalar limit = max(mag(d), most);
    if (magSqr(mean) > sqr(limit))
    {
        mean *= limit/mag(mean);
    }
    return d - (1 - jumpVelocity_)*mean;
}


Foam::tmp<Foam::vectorField> Foam::eulerianSolid::alternatingJump
(
    const surfaceVectorField& Sfo
)
{
    const fvMesh& mesh = mesh_;
    const label nInt = mesh.nInternalFaces();
    const label nFaces = mesh.nFaces();
    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();
    markOpposite();

    // Lasting correction and state of all faces: 0 closed or a wall (no
    // material beyond), 1 open. A coupled face is solved on its owner side
    vectorField D(nFaces, Zero);
    boolList open(nFaces, false);
    SubField<vector>(D, nInt) = jumpMean_().primitiveField();
    for (label facei = 0; facei < nInt; ++facei)
    {
        open[facei] = magSqr(Sfo[facei]) > 0;
    }
    vectorField Dn(nFaces - nInt, Zero);
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const label start = pp.start();
        const vectorField& pD = jumpMean_().boundaryField()[patchi];
        const vectorField& pS = Sfo.boundaryField()[patchi];
        forAll(pp, i)
        {
            D[start + i] = Dn[start + i - nInt] = pD[i];
            open[start + i] = magSqr(pS[i]) > 0;
        }
    }
    syncTools::swapBoundaryFaceList(mesh, Dn);
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const bool owner =
            isA<cyclicFvPatch>(pp)
          ? refCast<const cyclicFvPatch>(pp).owner()
          : refCast<const processorFvPatch>(pp).procPolyPatch().owner();
        if (owner) continue;
        const label start = pp.start();
        forAll(pp, i)
        {
            D[start + i] = Dn[start + i - nInt];
        }
    }

    // Share of a at a face that b at the opposite face turns back: the cell
    // between them then holds a maximum or a minimum. Across and along the
    // face apart; -1 without an open face on the other side of the cell
    auto back = [](const scalar ab, const scalar aa) -> scalar
    {
        return aa > ROOTVSMALL ? min(max(-ab/aa, scalar(0)), scalar(1)) : 0;
    };
    auto sides = [&]
    (
        const label facei, const label o, const vector& n,
        scalar& bN, scalar& bT
    )
    {
        bN = bT = -1;
        if (o < 0 || !open[o]) return;
        const scalar d = D[facei] & n;
        const vector t(D[facei] - d*n);
        bN = back(d*(D[o] & n), sqr(d));
        bT = back(t & D[o], magSqr(t));
    };
    // Both cells must turn it back, one a maximum, the other a minimum: a
    // single peak or step stays out. A cell with -1 sets no limit
    auto both = [](const scalar a, const scalar b) -> scalar
    {
        return a < 0 ? max(b, scalar(0)) : b < 0 ? a : min(a, b);
    };
    auto part = [&]
    (
        const label facei, const vector& n,
        const scalar oN, const scalar oT, const scalar nN, const scalar nT
    )
    {
        const vector dN((D[facei] & n)*n);
        return vector(both(oN, nN)*dN + both(oT, nT)*(D[facei] - dN));
    };
    auto normal = [](const vector& S)
    {
        return vector(S/max(mag(S), VSMALL));
    };

    auto talt = tmp<vectorField>::New(nFaces, Zero);
    vectorField& alt = talt.ref();
    scalar oN, oT, nN, nT;
    for (label facei = 0; facei < nInt; ++facei)
    {
        if (magSqr(D[facei]) <= 0) continue;
        const vector n(normal(Sfo[facei]));
        sides(facei, oppositeOwn_[facei], n, oN, oT);
        sides(facei, oppositeNei_[facei], n, nN, nT);
        alt[facei] = part(facei, n, oN, oT, nN, nT);
    }
    scalarField ownN(nFaces - nInt, Zero), ownT(nFaces - nInt, Zero);
    auto coupledFaces = [&](auto&& f)
    {
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled()) continue;
            forAll(pp, i)
            {
                f(pp.start() + i, normal(Sfo.boundaryField()[patchi][i]));
            }
        }
    };
    coupledFaces([&](const label facei, const vector& n)
    {
        const label i = facei - nInt;
        sides(facei, oppositeOwn_[facei], n, ownN[i], ownT[i]);
    });
    scalarField neiN(ownN), neiT(ownT);
    syncTools::swapBoundaryFaceList(mesh, neiN);
    syncTools::swapBoundaryFaceList(mesh, neiT);
    coupledFaces([&](const label facei, const vector& n)
    {
        const label i = facei - nInt;
        alt[facei] = part(facei, n, ownN[i], ownT[i], neiN[i], neiT[i]);
    });
    return talt;
}


void Foam::eulerianSolid::markOpposite()
{
    const fvMesh& mesh = mesh_;
    if (oppositeOwn_.size() == mesh.nFaces())
    {
        return;
    }
    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();
    oppositeOwn_.setSize(mesh.nFaces(), -1);
    oppositeNei_.setSize(mesh.nInternalFaces(), -1);
    forAll(own, facei)
    {
        oppositeOwn_[facei] =
            mesh.cells()[own[facei]].opposingFaceLabel(facei, mesh.faces());
    }
    forAll(nei, facei)
    {
        oppositeNei_[facei] =
            mesh.cells()[nei[facei]].opposingFaceLabel(facei, mesh.faces());
    }
}


Foam::tmp<Foam::scalarField> Foam::eulerianSolid::zigzagShare
(
    const volSymmTensorField& L,
    const scalarField& area,
    const surfaceVectorField& Sfo
)
{
    const fvMesh& mesh = mesh_;
    const label nInt = mesh.nInternalFaces();
    markOpposite();

    // Whether the row goes on behind the cell, or ends at the axis. A cell at
    // a wall has no second difference: its faces say nothing (-1)
    auto inRow = [&](const label c, const label behind) -> scalar
    {
        return
            (behind >= 0 && area[behind] > 0) || magSqr(L[c]) > VSMALL ? 1 : 0;
    };
    scalarField rowBeyond(mesh.nFaces() - nInt, Zero);
    forAll(rowBeyond, i)
    {
        rowBeyond[i] = inRow(mesh.faceOwner()[nInt + i], oppositeOwn_[nInt + i]);
    }
    syncTools::swapBoundaryFaceList(mesh, rowBeyond);

    // How far the second difference turns its sign between the two cells of a
    // face, 0 to 1
    auto turns = []
    (
        const symmTensor& a, const symmTensor& b, const vector& S
    ) -> scalar
    {
        const symmTensor P(symmTensor::I - sqr(S/mag(S)));
        const symmTensor ap(symm(P & a & P));
        const symmTensor bp(symm(P & b & P));
        return min
        (
            max(-(ap && bp)/max(max(magSqr(ap), magSqr(bp)), VSMALL), scalar(0)),
            scalar(1)
        );
    };
    auto least = [](const scalar a, const scalar b) -> scalar
    {
        return a < 0 ? b : b < 0 ? a : min(a, b);
    };
    scalarField turn(mesh.nFaces(), -1);
    for (label facei = 0; facei < nInt; ++facei)
    {
        const label P = mesh.faceOwner()[facei];
        const label N = mesh.faceNeighbour()[facei];
        if
        (
            area[facei] > 0
         && inRow(P, oppositeOwn_[facei]) > 0
         && inRow(N, oppositeNei_[facei]) > 0
        )
        {
            turn[facei] = turns(L[P], L[N], Sfo[facei]);
        }
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const symmTensorField Ln
        (
            L.boundaryField()[patchi].patchNeighbourField()
        );
        forAll(pp, i)
        {
            const label facei = pp.start() + i;
            const label P = pp.faceCells()[i];
            if
            (
                area[facei] > 0
             && inRow(P, oppositeOwn_[facei]) > 0
             && rowBeyond[facei - nInt] > 0
            )
            {
                turn[facei] = turns(L[P], Ln[i], Sfo.boundaryField()[patchi][i]);
            }
        }
    }

    // A dip beside a peak turns it once. A zigzag turns it again at the next
    // faces of the row
    auto tshare = tmp<scalarField>::New(turn);
    scalarField& share = tshare.ref();
    forAll(share, facei)
    {
        const label o = oppositeOwn_[facei];
        if (o >= 0) share[facei] = least(share[facei], turn[o]);
        const label on = facei < nInt ? oppositeNei_[facei] : -1;
        if (on >= 0) share[facei] = least(share[facei], turn[on]);
    }
    scalarField beyond
    (
        SubField<scalar>(share, mesh.nFaces() - nInt, nInt)
    );
    syncTools::swapBoundaryFaceList(mesh, beyond);
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        for (label facei = pp.start(); facei < pp.start() + pp.size(); ++facei)
        {
            share[facei] = least(share[facei], beyond[facei - nInt]);
        }
    }
    return tshare;
}


void Foam::eulerianSolid::markAxis()
{
    // A cell's radius at the middle of its width, V/|S1 + S2| over its two
    // wedge sides
    const fvMesh& mesh = mesh_;
    midRadius_.reset
    (
        lagrangeStepDetail::workField<scalar>
        (
            mesh, "midRadius", dimLength
        ).ptr()
    );
    volScalarField& r = midRadius_();
    vectorField Sw(mesh.nCells(), Zero);
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (!isA<wedgeFvPatch>(p)) continue;
        forAll(p, i)
        {
            Sw[p.faceCells()[i]] += p.Sf()[i];
        }
    }
    forAll(Sw, celli)
    {
        r[celli] = mesh.V()[celli]/max(mag(Sw[celli]), VSMALL);
    }
    r.correctBoundaryConditions();

    // The outer face of a cell at the axis is at twice its middle radius
    axisFace_.setSize(mesh.nFaces());
    axisFace_ = false;
    forAll(mesh.owner(), facei)
    {
        const scalar rC = min(r[mesh.owner()[facei]], r[mesh.neighbour()[facei]]);
        axisFace_[facei] = mag(mesh.Cf()[facei][wedgeR_]) > 1.98*rC;
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const scalarField rP(r.boundaryField()[patchi].patchInternalField());
        const scalarField rN(r.boundaryField()[patchi].patchNeighbourField());
        forAll(rP, i)
        {
            axisFace_[pp.start() + i] =
                mag(pp.Cf()[i][wedgeR_]) > 1.98*min(rP[i], rN[i]);
        }
    }
}


Foam::tmp<Foam::volScalarField> Foam::eulerianSolid::nearMotion
(
    const bool slip
) const
{
    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    auto tv = lagrangeStepDetail::workField<scalar>
    (
        mesh, slip ? "nearSlipSqr" : "nearSpeedSqr", sqr(dimVelocity)
    );
    volScalarField& v = tv.ref();
    auto motion = [&](const vector& a, const vector& b) -> scalar
    {
        return slip ? magSqr(a - b) : 0.25*magSqr(a + b);
    };
    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        if (alpha_[P] <= SMALL || alpha_[N] <= SMALL) continue;
        const scalar m = motion(U_[P], U_[N]);
        v[P] = max(v[P], m);
        v[N] = max(v[N], m);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const labelUList& fc = pp.faceCells();
        const vectorField Un
        (
            U_.boundaryField()[patchi].patchNeighbourField()
        );
        const scalarField an
        (
            alpha_.boundaryField()[patchi].patchNeighbourField()
        );
        forAll(fc, i)
        {
            if (alpha_[fc[i]] <= SMALL || an[i] <= SMALL) continue;
            v[fc[i]] = max(v[fc[i]], motion(U_[fc[i]], Un[i]));
        }
    }
    v.correctBoundaryConditions();

    // The stress beside a sliding band is even again after three cells
    // (decision 0207)
    for (label layer = 0; layer < 3; ++layer)
    {
        scalarField most(v.primitiveField());
        forAll(own, facei)
        {
            const label P = own[facei];
            const label N = nei[facei];
            most[P] = max(most[P], v[N]);
            most[N] = max(most[N], v[P]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled()) continue;
            const labelUList& fc = pp.faceCells();
            const scalarField vn
            (
                v.boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                most[fc[i]] = max(most[fc[i]], vn[i]);
            }
        }
        v.primitiveFieldRef() = most;
        v.correctBoundaryConditions();
    }
    return tv;
}


void Foam::eulerianSolid::lagrangeStep(const scalar dt)
{
    if (strengthVar_)
    {
        updateStrengthVariable();
    }
    if (fluidity_.valid())
    {
        solveFluidity();
    }
    using namespace lagrangeStepDetail;

    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const surfaceVectorField& Sf = mesh.Sf();
    const surfaceScalarField& magSf = mesh.magSf();
    const scalarField& V = mesh.V().field();

    const scalar M = material_->waveModulus();
    const scalar G = material_->shearModulus();
    const scalar K = M - 4.0*G/3.0;

    // WP F.8g (decision 0133): support by a pore pressure that only lowers
    // the friction: s = min(p, P) on the total stress of the step start
    if (supportP_)
    {
        const scalarField& ps = supportP_->primitiveField();
        const symmTensorField& sg = sigma_.primitiveField();
        forAll(ps, celli)
        {
            const scalar P = -tr(sg[celli])/3;
            const scalar sh = (P > 0 ? min(max(ps[celli], scalar(0)), P) : 0);
            supportShift_[celli] = sh;
            frictionScale_[celli] =
                P > 0 ? max(1 - sh/P, scalar(0)) : (ps[celli] > 0 ? 0 : 1);
        }
    }

    // Outlets open at the start of the first step at or after their
    // opening time (WP 3.3, decision 0033)
    {
        const scalar t0 = mesh.time().value() - dt;
        forAllConstIters(outletOpenTime_, iter)
        {
            if
            (
                wallFriction_.found(iter.key())
             && t0 >= iter.val() - 1e-9*dt
            )
            {
                openOutlets();
                break;
            }
        }
    }

    // Inlets open and close at the start of a step (WP 3.7a, decision 0060)
    updateInlets(mesh.time().value() - dt, dt);

    // Immersed walls (WP 4.3a, decision 0047): covered cells hold ghost
    // values for the reconstruction; the material fills the open volume Vo
    // of each cell and crosses only the open part of each face
    // (Sfo = open fraction times Sf); a wall cell has one more face, the
    // wall, with area vector wallA_ into the body
    const bool imm = immersed_;
    if (imm)
    {
        fillCovered();
    }
    const scalarField Vo(openVolume());
    tmp<surfaceVectorField> tSfo(Sf);
    if (imm)
    {
        tSfo = Sf*faceOpen_();
    }
    const surfaceVectorField& Sfo = tSfo();

    rho_.correctBoundaryConditions();
    U_.correctBoundaryConditions();
    sigma_.correctBoundaryConditions();

    // Cell mass, constant in the step
    const scalarField m(rho_.primitiveField()*Vo);

    // Inertia of each cell (decision 0094): its mass; but a residue (with free
    // surface, less than 1e-6 of a full cell's mass) gets at least half the
    // rest density times its material volume alpha Vo, as the impedances use
    // the material density rho/alpha bounded to 0.5 to 2 rho0. A trace whose
    // mass and fill disagree (1e-18 kg at alpha 1e-6) cannot then be driven
    // to runaway speeds by its own face forces. Other cells are unchanged.
    scalarField mI(m);
    if (freeSurface_)
    {
        const scalarField& a = alpha_.primitiveField();
        forAll(mI, celli)
        {
            if (a[celli] > alphaEmpty && m[celli] < 1e-6*rho0_*Vo[celli])
            {
                mI[celli] = max(m[celli], 0.5*rho0_*a[celli]*Vo[celli]);
            }
        }
    }

    // Gravity at mid-step (the driver advances the time before the step)
    const vector g(gravityAt(mesh.time().value() - 0.5*dt));

    // Pore gas (WP F.3, decision 0128): sigma is the effective stress; the
    // gas pressure acts on each cell as -sum(p_f Sf) over its open faces
    // (and its immersed wall face), so a uniform pressure exerts no force
    // and the total stress sigma - p I is in equilibrium with the loads
    auto poreForce = [&]() -> tmp<vectorField>
    {
        // Face values from the gas (WP F.4: the void pressure on faces
        // between material and void), else linear (F.3)
        tmp<surfaceScalarField> tpf
        (
            porePf_ ? tmp<surfaceScalarField>(*porePf_)
                    : fvc::interpolate(*poreP_)
        );
        const surfaceScalarField& pf = tpf();
        auto tfGas = tmp<vectorField>::New(mesh.nCells(), Zero);
        vectorField& fGas = tfGas.ref();
        forAll(own, facei)
        {
            const vector f(pf[facei]*Sfo[facei]);
            fGas[own[facei]] -= f;
            fGas[nei[facei]] += f;
        }
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const vectorField& pS = Sfo.boundaryField()[patchi];
            const scalarField& pp = pf.boundaryField()[patchi];
            forAll(fc, i)
            {
                fGas[fc[i]] -= pp[i]*pS[i];
            }
        }
        if (imm)
        {
            const scalarField& pc = poreP_->primitiveField();
            forAll(wallA_, celli)
            {
                if (wallBody_[celli] >= 0)
                {
                    fGas[celli] -= pc[celli]*wallA_[celli];
                }
            }
        }
        if (gasForce_)
        {
            // Reaction of the pore gas inertia (WP F.7)
            fGas += gasForce_->primitiveField();
        }
        return tfGas;
    };

    // Impedances, with neighbour values on coupled patches
    tmp<volScalarField> tzp = workField<scalar>(mesh, "zp", dimless);
    tmp<volScalarField> tzs = workField<scalar>(mesh, "zs", dimless);
    volScalarField& zp = tzp.ref();
    volScalarField& zs = tzs.ref();
    zp.primitiveFieldRef() = sqrt(M*rho_.primitiveField());
    zs.primitiveFieldRef() = sqrt(G*rho_.primitiveField());

    // Free surface (decision 0031): homogenised partly filled cells
    // (decision 0021 rule 3): traction alpha sigma, impedance alpha z of
    // the material (density rho/alpha, bounded), mass rho V. The face
    // states and forces use seff = alpha sigma.
    const bool fs = freeSurface_;
    List<boundaryKind> kinds(mesh.boundary().size());
    forAll(mesh.boundary(), patchi)
    {
        kinds[patchi] =
            kindOf(mesh.boundary()[patchi], U_.boundaryField()[patchi], wallFriction_);
    }
    tmp<volScalarField> tsmooth, teFac, tloose;
    tmp<volSymmTensorField> tseff;
    if (fs)
    {
        alpha_.correctBoundaryConditions();
        const scalarField& a = alpha_.primitiveField();
        const scalarField& r = rho_.primitiveField();
        forAll(a, celli)
        {
            if (a[celli] > alphaEmpty)
            {
                const scalar rm =
                    min(max(r[celli]/a[celli], 0.5*rho0_), 2*rho0_);
                zp[celli] = a[celli]*sqrt(M*rm);
                zs[celli] = a[celli]*sqrt(G*rm);
            }
            else
            {
                zp[celli] = 0;
                zs[celli] = 0;
            }
        }

        label gAxis = -1;
        if (spreadLayers_ && mag(g_) > 0)
        {
            gAxis = label(faceAxis(g_));
        }
        // Loose falling material (decision 0173): partly filled cells that
        // fall faster than half the speed sqrt(g h) of a fall over their own
        // height h
        if (looseFall_ && mag(g) > 0)
        {
            const vector gHat(g/mag(g));
            tloose = workField<scalar>(mesh, "loose", dimless);
            scalarField& loose = tloose.ref().primitiveFieldRef();
            loose = 0;
            forAll(loose, celli)
            {
                if (a[celli] > alphaEmpty && a[celli] < 1 - looseVoid)
                {
                    const scalar h =
                        cmptMag(inLines(celli, gHat)) & hCell_[celli];
                    if ((U_[celli] & gHat) > 0.5*sqrt(mag(g)*h))
                    {
                        loose[celli] = 1;
                    }
                }
            }
            tloose.ref().correctBoundaryConditions();
        }
        // Cells that the pore gas lifts: more force than their weight, and
        // on their way up (decision 0209)
        boolList lifted;
        if (poreP_ && mag(g) > 0)
        {
            const vectorField fGas(poreForce());
            lifted.setSize(mesh.nCells());
            forAll(lifted, celli)
            {
                lifted[celli] =
                    a[celli] > alphaEmpty
                 && (U_[celli] & g) < 0
                 && ((m[celli]*g + a[celli]*fGas[celli]) & g) < 0;
            }
        }
        // Open inlets count as empty for the slab side, as traction-free
        // patches (WP 3.7a, decision 0060): counted as full, the stream
        // under an inlet leaned towards it and fell in place
        slabSides
        (
            mesh, alpha_, kinds, lean_, smooth_, gAxis,
            blendVoid_[0], fullBlend_ ? blendVoid_[1] : 0, g_,
            imm ? &faceOpen_() : nullptr,
            lineDirs_.empty() ? nullptr : &lineDirs_,
            &hCell_,
            lifted.size() ? &lifted : nullptr
        );
        if (tloose.valid())
        {
            looseSides
            (
                mesh, alpha_, kinds, tloose.ref(), lean_, g,
                imm ? &faceOpen_() : nullptr,
                lineDirs_.empty() ? nullptr : &lineDirs_
            );
        }

        tsmooth = workField<scalar>(mesh, "smooth", dimless);
        tsmooth.ref().primitiveFieldRef() = smooth_;
        tsmooth.ref().correctBoundaryConditions();

        // copy of sigma (zero-gradient patches, as sigma), times alpha
        tseff.reset
        (
            new volSymmTensorField
            (
                IOobject
                (
                    "seff",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                sigma_
            )
        );
        tseff.ref().primitiveFieldRef() = a*sigma_.primitiveField();
        tseff.ref().correctBoundaryConditions();

        // Rule 7 of decision 0021: a first-order cell keeps 1 - phi of its
        // hydrostatic jump, phi = 1 - |s_gg|/(w/2) in [0, 1], w its own
        // weight per area along g (phi 0: supported, at rest; 1: free fall)
        teFac = workField<scalar>(mesh, "eFac", dimless);
        scalarField& f = teFac.ref().primitiveFieldRef();
        f = 1;
        const scalar gm = mag(g);
        if (gm > 0)
        {
            const vector gHat(g/gm);
            const symmTensorField& se = tseff().primitiveField();
            forAll(f, celli)
            {
                const scalar w =
                    gm*r[celli]*(cmptMag(inLines(celli, gHat)) & hCell_[celli]);
                if (w > 0)
                {
                    const scalar sgg = gHat & (se[celli] & gHat);
                    f[celli] = 1 - min(max(1 - mag(sgg)/(0.5*w), 0), 1);
                }
            }
        }
        teFac.ref().correctBoundaryConditions();
    }
    zp.correctBoundaryConditions();
    zs.correctBoundaryConditions();
    const volSymmTensorField& sref = fs ? tseff() : sigma_;

    // Material without cohesion that a pore pressure carries completely has no
    // strength: it flows. Its effective stress is zero up to rounding, whose
    // sign must not decide that (decision 0191)
    auto afloat = [&](const label celli)
    {
        return supportP_ && capCCos_ <= 0 && frictionScale_[celli] < 1e-9;
    };

    // Flow impedance (WP 3.6c, decision 0040): mu(I) tangent viscosity of
    // flowing full cells (0 elsewhere) and sin(phi_m), with neighbour values
    // on coupled patches
    tmp<volScalarField> teta, tsinMob;
    const bool fi = flowImpedance_ && solveMomentum_;
    if (fi)
    {
        teta = workField<scalar>(mesh, "etaFlow", dimless);
        tsinMob = workField<scalar>(mesh, "sinMob", dimless);
        scalarField& e = teta.ref().primitiveFieldRef();
        scalarField& sm = tsinMob.ref().primitiveFieldRef();
        const scalar cCot =
            capSinPhi_ > 0 ? capCCos_/capSinPhi_ : 0;
        forAll(e, celli)
        {
            const scalar w = 
                fs
              ? fullWeight
                (
                    alpha_[celli], blendVoid_[0],
                    fullBlend_ ? blendVoid_[1] : 0
                )
              : 1;
            if (w > 0 && afloat(celli))
            {
                e[celli] = SMALL;
                sm[celli] = capSinPhi_;
            }
            else if (w > 0)
            {
                // WP F.8g: with frictionOnly the law sees the effective
                // stress sigma + lambda P I
                const symmTensor sEff
                (
                    supportP_
                  ? sigma_[celli]
                  + (1 - frictionScale_[celli])
                   *max(-tr(sigma_[celli])/3, scalar(0))*symmTensor::I
                  : sigma_[celli]
                );
                e[celli] = w*flowViscosity(sEff, flowLaw_, cCot, sm[celli]);
            }
        }
        // Nonlocal fluidity (WP N.2, decision 0111; C.3, decision 0112): a
        // cell flows where the law's secant viscosity P*/g (tau = mu P*,
        // gamma_dot = g mu, P* = P + c cot(phi)) is below 10 zs over its
        // closest neighbour (2 eta dc < 10 zs), including cells below mu_s
        // that creep through the nonlocal term; its face viscosity is the
        // law's tangent d tau/d gamma_dot = b d sqrt(rho_s P*) (as the mu(I)
        // flow impedance), or the secant if smaller. Elsewhere 0, so the
        // shear cap is kept
        if (fluidity_.valid())
        {
            const surfaceScalarField& deltaCoeffs = mesh.deltaCoeffs();
            scalarField dcMax(e.size(), 0);
            forAll(own, facei)
            {
                dcMax[own[facei]] = max(dcMax[own[facei]], deltaCoeffs[facei]);
                dcMax[nei[facei]] = max(dcMax[nei[facei]], deltaCoeffs[facei]);
            }
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& p = mesh.boundary()[patchi];
                if (p.coupled())
                {
                    const labelUList& fc = p.faceCells();
                    forAll(fc, i)
                    {
                        dcMax[fc[i]] =
                            max
                            (
                                dcMax[fc[i]],
                                deltaCoeffs.boundaryField()[patchi][i]
                            );
                    }
                }
            }
            const scalarField& g = fluidity_().primitiveField();
            const auto& law = *material_->nonlocal();
            const scalar bdRho = law.b()*law.d()*Foam::sqrt(law.rhoS());
            // Flowing where the secant viscosity P*/g is below 10 z_s over
            // the closest neighbour (the margin is not sensitive: 10 and
            // 100 agree to 0.2 % in the sheared layer, decision 0112)
            const scalar nlK = 10;
            forAll(e, celli)
            {
                const scalar w =
                    fs
                  ? fullWeight
                    (
                        alpha_[celli], blendVoid_[0],
                        fullBlend_ ? blendVoid_[1] : 0
                    )
                  : 1;
                // P* = P + c cot(phi), as the law reads it (decision 0112)
                const scalar P = -tr(sigma_[celli])/3 + cCot;
                e[celli] = 0;
                // (compared without dividing by g, which can be tiny)
                const scalar zsc = Foam::sqrt(G*rho_[celli]);
                if (w > 0 && P > 0 && 2*w*P*dcMax[celli] < nlK*zsc*g[celli])
                {
                    e[celli] = w*min(P/g[celli], bdRho*Foam::sqrt(P));
                }
            }
        }
        teta.ref().correctBoundaryConditions();
        tsinMob.ref().correctBoundaryConditions();
    }

    // WP F.8j (decision 0137): yielding cells (1) with yieldShearJump no:
    // stress within flowBand (in sin phi) of the static Mohr-Coulomb surface,
    // or of the Drucker-Prager cone (decision 0160), partly filled cells too;
    // with neighbour values on coupled patches
    tmp<volScalarField> tyield;
    const bool noYieldJump = !yieldShearJump_ && solveMomentum_;
    if (noYieldJump)
    {
        tyield = workField<scalar>(mesh, "yielding", dimless);
        scalarField& y = tyield.ref().primitiveFieldRef();
        const scalar cCot = capSinPhi_ > 0 ? capCCos_/capSinPhi_ : 0;
        forAll(y, celli)
        {
            y[celli] = 0;
            if (fs && alpha_[celli] <= alphaEmpty)
            {
                continue;
            }
            if (afloat(celli))
            {
                y[celli] = 1;
                continue;
            }
            const symmTensor sEff
            (
                supportP_
              ? sref[celli]
              + (1 - frictionScale_[celli])
               *max(-tr(sref[celli])/3, scalar(0))*symmTensor::I
              : sref[celli]
            );
            // Drucker-Prager: its own cone (decision 0160). The Mohr-Coulomb
            // surface of the same phi lies outside it for most stress
            // states, so flowing cells would never reach that surface
            const scalar ratio =
                material_->strengthRatio
                (
                    sEff,
                    strengthVar_ ? epsStrength_[celli] : epsPEq_[celli]
                );
            if (ratio >= 0)
            {
                y[celli] = ratio >= 1 - flowBand;
                continue;
            }
            const vector ev(principal(sEff));
            const scalar s1 = cmptMax(ev);
            const scalar s3 = cmptMin(ev);
            const scalar pm = cCot - 0.5*(s1 + s3);
            if (pm <= 0 || 0.5*(s1 - s3) >= capSinPhi_*(1 - flowBand)*pm)
            {
                y[celli] = 1;
            }
        }
        tyield.ref().correctBoundaryConditions();
    }
    // Shear jump coefficient of a face with a yielding side: the yielding
    // side gives min(zs, 2 eta/delta) with a mu(I) viscosity, else 0; the
    // other side zs; in series. -1 (elastic jump) when neither side yields
    auto yieldJump =
        [&]
        (
            const scalar zsL, const bool yL, const scalar etaL,
            const scalar zsR, const bool yR, const scalar etaR,
            const scalar delta
        )
    {
        if (!yL && !yR)
        {
            return scalar(-1);
        }
        const scalar kL = yL ? (etaL > 0 ? min(zsL, 2*etaL/delta) : 0) : zsL;
        const scalar kR = yR ? (etaR > 0 ? min(zsR, 2*etaR/delta) : 0) : zsR;
        return (kL > 0 && kR > 0) ? kL*kR/(kL + kR) : scalar(0);
    };
    // Normal jump coefficient of a face between two yielding cells
    // (slowFlowJump, WP F.8k): the elastic zpL zpR/(zpL + zpR) times the
    // Mach number of the faster side, max |v|/c_p, between slowFlowMin and
    // 1 (low-Mach scaling of the jump, as for Godunov schemes in slow flow)
    const scalar cP = sqrt(M/rho0_);
    auto slowJump =
        [&]
        (
            const scalar zpL, const scalar zpR, const vector& vL, const vector& vR
        )
    {
        if (zpL <= 0 || zpR <= 0)
        {
            return scalar(-1);
        }
        const scalar mach =
            min(max(max(mag(vL), mag(vR))/cP, slowFlowMin_), scalar(1));
        return mach*zpL*zpR/(zpL + zpR);
    };
    const surfaceScalarField& deltaCoeffs = mesh.deltaCoeffs();
    const volScalarField* smoothPtr = fs ? &tsmooth() : nullptr;
    const volScalarField* eFacPtr = fs ? &teFac() : nullptr;
    const volScalarField* loosePtr = tloose.valid() ? &tloose() : nullptr;

    // Neighbour alpha and slab sides across coupled patches
    List<scalarField> aNbr(mesh.boundary().size());
    List<vectorField> leanNbr(mesh.boundary().size());
    // Angled meshes: the neighbour cell's mesh-line frame across coupled
    // patches (WP G.6), so a processor face reads the neighbour's side as
    // an internal face does
    List<tensorField> dirsNbr(mesh.boundary().size());
    if (fs)
    {
        tmp<volVectorField> tl = workField<vector>(mesh, "lean", dimless);
        tl.ref().primitiveFieldRef() = lean_;
        tl.ref().correctBoundaryConditions();
        tmp<volTensorField> td;
        if (!lineDirs_.empty())
        {
            td = workField<tensor>(mesh, "lineDirs", dimless);
            td.ref().primitiveFieldRef() = lineDirs_;
            td.ref().correctBoundaryConditions();
        }
        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                aNbr[patchi] =
                    alpha_.boundaryField()[patchi].patchNeighbourField();
                leanNbr[patchi] =
                    tl().boundaryField()[patchi].patchNeighbourField();
                if (td.valid())
                {
                    dirsNbr[patchi] =
                        td().boundaryField()[patchi].patchNeighbourField();
                }
            }
        }
    }
    auto inLinesNbr = [&](const label patchi, const label i, const vector& S)
    {
        return dirsNbr[patchi].empty() ? S : (dirsNbr[patchi][i] & S);
    };


    // 1. Face states ---------------------------------------------------------

    auto UO = surfaceVectorField::New
    (
        "UO", IOobject::NO_REGISTER, mesh, dimensionedVector(dimVelocity, Zero)
    );
    auto UN = surfaceVectorField::New
    (
        "UN", IOobject::NO_REGISTER, mesh, dimensionedVector(dimVelocity, Zero)
    );
    auto sO = surfaceSymmTensorField::New
    (
        "sO", IOobject::NO_REGISTER, mesh, dimensionedSymmTensor(dimPressure, Zero)
    );
    auto sN = surfaceSymmTensorField::New
    (
        "sN", IOobject::NO_REGISTER, mesh, dimensionedSymmTensor(dimPressure, Zero)
    );

    // Wall ghost of a flowing cell (WP 3.6c2, decision 0044): the velocity
    // reconstruction mirrors about the wall's last face velocity (0 where it
    // sticks) instead of the cell value, so a flowing cell's face state at
    // the wall is its extrapolated wall velocity and the face shear jump
    // (eta/distance) does not act on the whole cell velocity a second time
    tmp<volVectorField> tUw;
    if (fi)
    {
        tUw.reset(new volVectorField("Uwall", U_));
        volVectorField& Uw = tUw.ref();
        forAll(mesh.boundary(), patchi)
        {
            if (kinds[patchi] != boundaryKind::wall)
            {
                continue;
            }
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            fvPatchVectorField& pU = Uw.boundaryFieldRef()[patchi];
            const vectorField& pv = vStar_.boundaryField()[patchi];
            forAll(fc, i)
            {
                if (teta()[fc[i]] > 0)
                {
                    pU[i] = pv[i];
                }
            }
        }
    }
    else if (linearWalls_)
    {
        // Wall velocity on the straight line through the cells beside the
        // wall (decision 0158)
        boolList walls(mesh.boundary().size());
        forAll(walls, patchi)
        {
            walls[patchi] = kinds[patchi] == boundaryKind::wall;
        }
        tUw = extrapolatedWalls<vector>(U_, g, &walls);
    }
    faceStates
    (
        tUw.valid() ? tUw() : U_, secondOrder_, UO.ref(), UN.ref(), nullptr, Zero,
        smoothPtr, nullptr, angled_ ? &lineRot_ : nullptr, facePosition_
    );
    // Wall stress extrapolated at the side walls of the mesh (decision
    // 0061; on every mesh with gravity, decision 0203)
    tmp<volSymmTensorField> tsWalls;
    if (patchExtrap_ && (wedge_ || magSqr(g) > 0 || patchExtrapGiven_))
    {
        tsWalls = extrapolatedWalls(sref, g, nullptr, !wedge_);
    }
    faceStates
    (
        tsWalls.valid() ? tsWalls() : sref, secondOrder_, sO.ref(), sN.ref(),
        &rho_, g, smoothPtr, eFacPtr, angled_ ? &lineRot_ : nullptr,
        facePosition_
    );

    // Exchange of the stress along the faces (decision 0168), added to the
    // stress before the material law
    //
    // The stress components that do not act on a face (along it, P s P with
    // P = I - nn) exert no force between its two cells, so the force balance
    // and the wave solution let them drift apart from cell to cell (a
    // stationary contact). Between cells side by side across gravity the
    // alternating part of the difference, (2 d - dP - dN)/4 with d the
    // difference across the face and dP, dN the next ones along the row, is
    // exchanged with the speed stressExchange*c. It is linear in the stress:
    // a switch that depends on the sign of the differences pumps stress out
    // of the wall cells as the pressure waves pass.
    //
    // The mean stress a cell gains or loses belongs to a density: the volume
    // of material that makes up for it goes through the same face (exchangeV,
    // out of the owner, per time; decision 0210). It moves with the remap, so
    // mass, momentum, heat and history go with it; it does not strain, and it
    // takes the stress of the cell it enters
    //
    // It cures what motion makes, the error that the waves leave. At rest a
    // steady stress that bends within a cell or two, as at a hopper corner,
    // feeds it for good, and it carries the stress away in every step. So
    // where nothing near moves only a zigzag is exchanged, and anything else a
    // tenth as fast (decision 0227)
    const bool rest = quietSpeed_ > 0 && magSqr(g) > 0;
    tmp<volScalarField> tnear, tslip;
    List<scalarField> nearNbr(mesh.boundary().size());
    List<scalarField> slipNbr(mesh.boundary().size());
    auto motion = [&]
    (
        const bool slip, tmp<volScalarField>& tv, List<scalarField>& nbr
    )
    {
        tv = nearMotion(slip);
        forAll(nbr, patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                nbr[patchi] =
                    tv().boundaryField()[patchi].patchNeighbourField();
            }
        }
    };
    if (rest)
    {
        motion(false, tnear, nearNbr);
    }
    if (jumpMean_)
    {
        motion(true, tslip, slipNbr);
    }
    if (wedge_ && axisFace_.empty())
    {
        markAxis();
    }
    // Share of a correction that motion asks for: 1 where material moves, 0 at
    // rest. Without gravity, or with next to none, there is no speed to
    // compare with: the smallest one that counts is 1e-9 of the wave speed
    auto moving = [&]
    (
        const scalar vP, const scalar vN, const scalar width
    ) -> scalar
    {
        const scalar v = max(vP, vN) + 1e-18*M/rho0_;
        return v/(v + sqr(quietSpeed_)*mag(g)*width);
    };
    // Slip squared that the memory of a lasting stress step compares with
    // (fastPart, decision 0228). Material that flows needs its long memory, so
    // its speed v counts as slip, by v^4/w^2: w is 30 times the speed below
    // which it rests, that of a fall over 0.045 of a cell. A bed that settles
    // is slower, and there only the slip counts. Material that rests has its
    // long memory too: settlingAt below
    auto slipping = [&]
    (
        const scalar slip, const scalar vP, const scalar vN, const scalar width
    ) -> scalar
    {
        return slip + sqr(max(vP, vN))/(sqr(30*quietSpeed_)*mag(g)*width);
    };
    // Share of the faster memory: 1 while the material settles, 0 at rest.
    // There nothing is left to learn, and a short memory would take the damping
    // from a stress that grows slowly over three or four cells where the
    // material yields (decision 0233)
    auto settlingAt = [&](const label facei) -> scalar
    {
        return rest
          ? moving
            (
                tnear()[own[facei]], tnear()[nei[facei]],
                1/mesh.deltaCoeffs()[facei]
            )
          : 1;
    };
    auto settlingAcross = [&](const label patchi, const label i) -> scalar
    {
        return rest
          ? moving
            (
                tnear()[mesh.boundary()[patchi].faceCells()[i]],
                nearNbr[patchi][i],
                1/mesh.deltaCoeffs().boundaryField()[patchi][i]
            )
          : 1;
    };
    auto settlingBeside = [&](const label P, const scalar width) -> scalar
    {
        return rest ? moving(tnear()[P], 0, width) : 1;
    };
    auto slippingAt = [&](const label facei) -> scalar
    {
        const label P = own[facei], N = nei[facei];
        const scalar slip = max(tslip()[P], tslip()[N]);
        return rest
          ? slipping(slip, tnear()[P], tnear()[N], 1/mesh.deltaCoeffs()[facei])
          : slip;
    };
    auto slippingAcross = [&](const label patchi, const label i) -> scalar
    {
        const label P = mesh.boundary()[patchi].faceCells()[i];
        const scalar slip = max(tslip()[P], slipNbr[patchi][i]);
        return rest
          ? slipping
            (
                slip, tnear()[P], nearNbr[patchi][i],
                1/mesh.deltaCoeffs().boundaryField()[patchi][i]
            )
          : slip;
    };
    auto slippingBeside = [&](const label P, const scalar width) -> scalar
    {
        return rest
          ? slipping(tslip()[P], tnear()[P], 0, width)
          : tslip()[P];
    };
    symmTensorField dSexchange;
    exchangeV_.reset(nullptr);
    const bool rows =
        stressExchange_ > 0 && magSqr(g) > 0
     && (wedge_ || !poreP_ || exchangeGiven_);
    if (rows)
    {
        dSexchange.setSize(mesh.nCells(), Zero);
        exchangeV_.reset
        (
            surfaceScalarField::New
            (
                "exchangeV",
                IOobject::NO_REGISTER,
                mesh,
                dimensionedScalar(dimVolume/dimTime, Zero)
            ).ptr()
        );
        const vector ez(g/mag(g));
        // Area of an open face between two full cells across gravity, zero
        // for a horizontal face
        auto sideArea = [&](const vector& S, const bool full) -> scalar
        {
            const scalar mS = mag(S);
            return full && mS > 0 ? mS*(1 - sqr((S & ez)/mS)) : 0;
        };
        auto filled = [&](const label c)
        {
            return Vo[c] > 0 && (!fs || alpha_[c] >= alphaFull);
        };


        // Second difference of the stress along the row, dN - dP, in each
        // cell; zero where the neighbour on one side is missing (wall, void).
        // The axis is not a missing neighbour: no stress passes it, as across
        // a mirror, and the axis cell has no face there
        tmp<volSymmTensorField> tL
        (
            workField<symmTensor>(mesh, "rowDifference", dimPressure)
        );
        volSymmTensorField& L = tL.ref();
        scalarField side(mesh.nCells(), Zero), side2(mesh.nCells(), Zero);
        vectorField sum(mesh.nCells(), Zero);
        boolList atAxis(mesh.nCells(), false);
        // rN: middle radius of the cell across the face
        auto addL = [&]
        (
            const label c, const vector& S, const scalar a, const vector& dx,
            const symmTensor& ds, const scalar rF, const scalar rN
        )
        {
            scalar ac = a, l = mag(dx);
            if (wedge_)
            {
                // Distance between the middles of the two widths: a parabola
                // about the axis then has the same second difference in all
                // cells and is left alone
                const scalar rC = midRadius_()[c];
                ac *= rC/max(rF, VSMALL);
                l = sqrt
                (
                    max(sqr(l) - sqr(dx[wedgeR_]), scalar(0)) + sqr(rN - rC)
                );
                atAxis[c] = atAxis[c] || rF > 1.98*rC;
            }
            side[c] += ac;
            side2[c] += sqr(ac);
            sum[c] += ac*S/mag(S);
            L[c] +=
                (a/l)*(ds - hydrostaticJump(rho_[c], dx, g, c));
        };
        // Exchange through a face, positive into the owner. The wave speed is
        // that of the reference density: with the cells' own density, which
        // follows the exchange, the term would not be linear
        const scalar cRef = sqrt(M/rho0_);
        auto exchange = [&]
        (
            const symmTensor& dL, const vector& S, const scalar a
        ) -> symmTensor
        {
            const symmTensor P(symmTensor::I - sqr(S/mag(S)));
            return (dt*stressExchange_*a*cRef)*symm(P & (0.25*dL) & P);
        };

        forAll(own, facei)
        {
            const label P = own[facei];
            const label N = nei[facei];
            const vector& S = Sfo[facei];
            const scalar a = sideArea(S, filled(P) && filled(N));
            if (a <= 0) continue;
            const vector dx(mesh.C()[N] - mesh.C()[P]);
            const symmTensor ds(sref[N] - sref[P]);
            const scalar rF = wedge_ ? mag(mesh.Cf()[facei][wedgeR_]) : 1;
            addL(P, S, a, dx, ds, rF, wedge_ ? midRadius_()[N] : 1);
            addL(N, -S, a, -dx, -ds, rF, wedge_ ? midRadius_()[P] : 1);
        }
        PtrList<scalarField> pa(mesh.boundary().size());
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled()) continue;
            const labelUList& fc = pp.faceCells();
            const vectorField& pS = Sfo.boundaryField()[patchi];
            const symmTensorField sn
            (
                sref.boundaryField()[patchi].patchNeighbourField()
            );
            const vectorField dx(pp.delta());
            const scalarField rN
            (
                wedge_
              ? midRadius_().boundaryField()[patchi].patchNeighbourField()
              : tmp<scalarField>::New(pp.size(), scalar(1))
            );
            pa.set(patchi, new scalarField(pp.size(), Zero));
            forAll(fc, i)
            {
                const scalar a = pa[patchi][i] = sideArea
                (
                    pS[i],
                    filled(fc[i]) && (!fs || aNbr[patchi][i] >= alphaFull)
                );
                if (a > 0)
                {
                    addL
                    (
                        fc[i], pS[i], a, dx[i], sn[i] - sref[fc[i]],
                        wedge_ ? mag(pp.Cf()[i][wedgeR_]) : 1, rN[i]
                    );
                }
            }
        }
        forAll(side, celli)
        {
            // A: mean area of a side face. Neighbours on both sides: the
            // areas balance. Differences per length to differences per cell:
            // times the cell's width V/A
            const scalar A = side2[celli]/max(side[celli], VSMALL);
            const bool both =
                A > 0 && (mag(sum[celli]) < 0.5*A || atAxis[celli]);
            L[celli] *= both ? Vo[celli]/sqr(A) : 0;
        }
        L.correctBoundaryConditions();

        // Share of the exchange. Beside the axis of a wedge all of it stays
        tmp<scalarField> tzig;
        if (rest)
        {
            scalarField area(mesh.nFaces(), Zero);
            forAll(own, facei)
            {
                area[facei] = sideArea
                (
                    Sfo[facei], filled(own[facei]) && filled(nei[facei])
                );
            }
            forAll(mesh.boundary(), patchi)
            {
                if (!pa.set(patchi)) continue;
                forAll(pa[patchi], i)
                {
                    area[mesh.boundary()[patchi].start() + i] = pa[patchi][i];
                }
            }
            tzig = zigzagShare(L, area, Sfo);
        }
        auto exchanged = [&]
        (
            const label facei, const scalar vP, const scalar vN,
            const scalar width
        ) -> scalar
        {
            if (wedge_ && axisFace_[facei])
            {
                return 1;
            }
            const scalar m = moving(vP, vN, width);
            return m + (1 - m)*max(tzig()[facei], scalar(0.1));
        };

        forAll(own, facei)
        {
            const label P = own[facei];
            const label N = nei[facei];
            const vector& S = Sfo[facei];
            const scalar a = sideArea(S, filled(P) && filled(N));
            if (a <= 0) continue;
            symmTensor q(exchange(L[P] - L[N], S, a));
            if (rest)
            {
                q *= exchanged
                (
                    facei, tnear()[P], tnear()[N],
                    1/mesh.deltaCoeffs()[facei]
                );
            }
            dSexchange[P] += q/Vo[P];
            dSexchange[N] -= q/Vo[N];
            exchangeV_()[facei] = tr(q)/(3*K*dt);
        }
        forAll(mesh.boundary(), patchi)
        {
            if (!pa.set(patchi)) continue;
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const vectorField& pS = Sfo.boundaryField()[patchi];
            const symmTensorField Ln
            (
                L.boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                const label P = fc[i];
                const scalar a = pa[patchi][i];
                if (a <= 0) continue;
                symmTensor q(exchange(L[P] - Ln[i], pS[i], a));
                if (rest)
                {
                    q *= exchanged
                    (
                        mesh.boundary()[patchi].start() + i, tnear()[P],
                        nearNbr[patchi][i],
                        1/mesh.deltaCoeffs().boundaryField()[patchi][i]
                    );
                }
                dSexchange[P] += q/Vo[P];
                exchangeV_().boundaryFieldRef()[patchi][i] =
                    tr(q)/(3*K*dt);
            }
        }
    }

    // Cell state the wall face of an immersed wall cell sees: the cell
    // value plus the Hancock predictor increment (second order)
    vectorField Uwall;
    symmTensorField Swall;
    if (imm)
    {
        Uwall = U_.primitiveField();
        if (linearWalls_)
        {
            forAll(wallA_, celli)
            {
                if
                (
                    wallBody_[celli] >= 0 && lineOk_[celli]
                 && magSqr(wallA2_[celli]) <= 0 && mag(wallA_[celli]) > 0
                )
                {
                    Uwall[celli] += wallOffset(celli) & lineG_[0][celli];
                }
            }
        }
        Swall = sref.primitiveField();
    }
    // Stress increment from the cell centre to the immersed wall face
    // (decision 0142)
    symmTensorField dSwall;
    // In a corner cell (decision 0143) only the side face takes it: the
    // face whose normal is mostly across gravity
    const scalar magG = mag(g);
    auto sideFace = [&](const vector& A)
    {
        return magG <= 0 || mag(A & g) < 0.707*mag(A)*magG;
    };
    if (imm && (wallExtrap_ || wallLines_))
    {
        dSwall.setSize(mesh.nCells(), Zero);
        forAll(wallA_, celli)
        {
            if (wallBody_[celli] >= 0 && mag(wallA_[celli]) > 0)
            {
                dSwall[celli] =
                    wallExtrapolation(sref.primitiveField(), celli);
            }
        }
        Swall += dSwall;
    }

    // Predicted cell state (Hancock half step; the cell state when first
    // order): what a wedge side carries (WP 3.8b, decision 0061), so the
    // wedge faces move with the other faces of the cell
    vectorField Upred;
    symmTensorField Spred;
    if (wedge_)
    {
        Upred = U_.primitiveField();
        Spred = sref.primitiveField();
    }

    if (secondOrder_)
    {
        // Hancock predictor from each cell's own face states
        tmp<volVectorField> tdU = workField<vector>(mesh, "dU", dimless);
        tmp<volSymmTensorField> tdS = workField<symmTensor>(mesh, "dS", dimless);
        volVectorField& dU = tdU.ref();
        volSymmTensorField& dS = tdS.ref();

        vectorField divS(mesh.nCells(), Zero);
        tensorField gradU(mesh.nCells(), Zero);

        forAll(own, facei)
        {
            const label P = own[facei];
            const label N = nei[facei];
            const vector& S = Sfo[facei];
            divS[P] += (sO()[facei] - sref[P]) & S;
            divS[N] -= (sN()[facei] - sref[N]) & S;
            gradU[P] += S*(UO()[facei] - U_[P]);
            gradU[N] -= S*(UN()[facei] - U_[N]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& fc = p.faceCells();
            const vectorField& pS = Sf.boundaryField()[patchi];
            const symmTensorField& ps = sO().boundaryField()[patchi];
            const vectorField& pu = UO().boundaryField()[patchi];
            if (kindOf(p, U_.boundaryField()[patchi], wallFriction_)
             == boundaryKind::wall)
            {
                // The predictor sees the wall's reaction: wall Riemann
                // solution from the face states (decision 0030)
                const scalar mu = wallFriction_[p.name()];
                const scalarField& pmS = magSf.boundaryField()[patchi];
                forAll(fc, i)
                {
                    const label P = fc[i];
                    vector v(U_[P]), t(Zero);
                    const scalar share =
                        !fs || touches(alpha_[P], lean_[P], inLines(P, pS[i]))
                      ? 1
                      : meetsWall
                        (
                            pS[i]/pmS[i], pu[i], ps[i], zp[P], alpha_[P],
                            Zero, (1 - alpha_[P])*Vo[P]/pmS[i], dt
                        );
                    if (share > 0)
                    {
                        wallFace
                        (
                            pS[i]/pmS[i], pu[i], ps[i], zp[P], zs[P],
                            mu*(supportP_ ? frictionScale_[P] : scalar(1)),
                            v, t,
                            fi && teta()[P] > 0
                          ? min
                            (
                                zs[P],
                                teta()[P]
                               *deltaCoeffs.boundaryField()[patchi][i]
                            )
                          : -1,
                            0,
                            fi
                          ? tsinMob()[P]
                           *(supportP_ ? frictionScale_[P] : scalar(1))
                          : 0
                        );
                        if (share < 1)
                        {
                            t *= share;
                            v = U_[P] + share*(v - U_[P]);
                        }
                    }
                    const scalar fo =
                        imm ? faceOpen_().boundaryField()[patchi][i] : 1;
                    divS[P] += fo*(t*pmS[i] - (sref[P] & pS[i]));
                    gradU[P] += fo*pS[i]*(v - U_[P]);
                }
                continue;
            }
            const vectorField& pSo = Sfo.boundaryField()[patchi];
            if (isA<wedgeFvPatch>(p))
            {
                // Wedge side (decision 0061): the rotated cell state, as in
                // the corrector, so a cell at rest stays at rest
                const tensor& Tw = refCast<const wedgeFvPatch>(p).faceT();
                forAll(fc, i)
                {
                    const label P = fc[i];
                    divS[P] += (transform(Tw, sref[P]) - sref[P]) & pSo[i];
                    gradU[P] += pSo[i]*(transform(Tw, U_[P]) - U_[P]);
                }
                continue;
            }
            forAll(fc, i)
            {
                divS[fc[i]] += (ps[i] - sref[fc[i]]) & pSo[i];
                gradU[fc[i]] += pSo[i]*(pu[i] - U_[fc[i]]);
            }
        }
        if (imm)
        {
            // Immersed wall faces: wall Riemann solution from the cell
            // state (WP 4.3a)
            forAll(wallA_, celli)
            {
                if (wallBody_[celli] < 0 || m[celli] <= 0)
                {
                    continue;
                }
                // One wall face, or two in a corner cell (decision 0143)
                const bool two = magSqr(wallA2_[celli]) > 0;
                for (label piece = 0; piece < (two ? 2 : 1); ++piece)
                {
                    const vector A
                    (
                        !two ? wallA_[celli]
                      : piece ? wallA2_[celli]
                      : vector(wallA_[celli] - wallA2_[celli])
                    );
                    const scalar mA = mag(A);
                    vector v(U_[celli]), t(Zero);
                    const scalar share =
                        !fs
                     || touches
                        (
                            alpha_[celli], lean_[celli], inLines(celli, A)
                        )
                      ? 1
                      : meetsWall
                        (
                            A/mA, Uwall[celli], sref[celli], zp[celli],
                            alpha_[celli], wallU_[celli],
                            (1 - alpha_[celli])*Vo[celli]/mA, dt
                        );
                    if (share > 0)
                    {
                        wallFace
                        (
                            A/mA, Uwall[celli] - wallU_[celli],
                            dSwall.size() && (!two || sideFace(A))
                          ? symmTensor(sref[celli] + dSwall[celli])
                          : sref[celli],
                            zp[celli], zs[celli], bodyMu_[wallBody_[celli]],
                            v, t, -1, bodyAdhesion(wallBody_[celli])
                        );
                        v += wallU_[celli];
                        if (share < 1)
                        {
                            t *= share;
                            v = U_[celli] + share*(v - U_[celli]);
                        }
                    }
                    divS[celli] += t*mA - (sref[celli] & A);
                    gradU[celli] += A*(v - U_[celli]);
                }
            }
        }

        // The pore gas carries its part of the weight here as well. Without
        // it a bed falls in the predicted half step, and only a lasting
        // stress jump at every face holds it (decision 0212)
        if (poreP_ && solveMomentum_)
        {
            const vectorField fGas(poreForce());
            forAll(divS, celli)
            {
                if (m[celli] > 0)
                {
                    divS[celli] += (fs ? alpha_[celli] : 1)*fGas[celli];
                }
            }
        }

        // Small cut cells move and strain with the cell they are mixed
        // with (one cell for the predictor)
        scalarField mP(mI), VoP(Vo);
        if (imm)
        {
            groupSum(mixTo_, divS);
            groupSum(mixTo_, gradU);
            groupSum(mixTo_, mP);
            groupSum(mixTo_, VoP);
        }
        forAll(V, celli)
        {
            if (imm && cellOpen_[celli] <= 0)
            {
                continue;       // covered by a body
            }
            if (fs && smooth_[celli] == 0)
            {
                // First-order cell (decision 0021): no stress predictor;
                // empty cells do not move
                if (solveMomentum_ && m[celli] > 0)
                {
                    dU[celli] = 0.5*dt*(divS[celli]/mP[celli] + g);
                }
                continue;
            }
            if (solveMomentum_)
            {
                dU[celli] = 0.5*dt*(divS[celli]/mP[celli] + g);
            }
            const symmTensor D(symm(gradU[celli])/VoP[celli]);
            symmTensor Dd(dev(D));
            const bool yields =
                (fi && teta()[celli] > 0)
             || (noYieldJump && tyield()[celli] > 0.5);   // WP F.8j
            if (yields)
            {
                // Flowing cell: no elastic stress rate along the plastic
                // flow direction m = (e1 e1 - e3 e3)/sqrt(2) while loading
                double w[3], V[3][3];
                principalAxes(sigma_[celli], w, V);
                if (w[0] > w[2])
                {
                    const vector e1(V[0][0], V[1][0], V[2][0]);
                    const vector e3(V[0][2], V[1][2], V[2][2]);
                    const symmTensor mf
                    (
                        (sqr(e1) - sqr(e3))/Foam::sqrt(2.0)
                    );
                    const scalar dm = mf && Dd;
                    if (dm > 0)
                    {
                        Dd -= dm*mf;
                    }
                }
            }
            dS[celli] = 0.5*dt*(K*tr(D)*symmTensor::I + 2*G*Dd);
            if (fi || noYieldJump)
            {
                // The strength holds for the predicted stress as well
                // (decision 0191). What is left of the elastic rate turns the
                // principal axes; in half a step it can reach many times the
                // strength, and no shear cap follows between flowing cells.
                // The deviator may reach what the material carries at the
                // predicted mean stress, or what the cell has now if more
                const symmTensor& s0 = sref[celli];
                const symmTensor s1(s0 + dS[celli]);
                const scalar lift =
                    supportP_
                  ? (1 - frictionScale_[celli])*max(-tr(s0)/3, scalar(0))
                  : 0;
                const scalar r1 =
                    material_->strengthRatio
                    (
                        s1 + lift*symmTensor::I,
                        strengthVar_ ? epsStrength_[celli] : epsPEq_[celli]
                    );
                scalar f = 1;
                if (r1 >= 0)
                {
                    f =
                        max
                        (
                            1/max(r1, VSMALL),
                            mag(dev(s0))/max(mag(dev(s1)), VSMALL)
                        );
                }
                else
                {
                    const scalar load1 = shearLoad(s1, capSinPhi_);
                    scalar most = capCCos_ - capSinPhi_*(tr(s1)/3 + lift);
                    if (load1 > most)
                    {
                        most = max(most, shearLoad(s0, capSinPhi_));
                    }
                    if (load1 > max(most, scalar(0)))
                    {
                        f = max(most, scalar(0))/load1;
                    }
                }
                if (f < 1)
                {
                    dS[celli] -= (1 - f)*dev(s1);
                }
            }
            if (fs && smooth_[celli] < 1)
            {
                // Blended cell (WP 3.6h): part of the stress predictor
                dS[celli] *= smooth_[celli];
            }
        }
        dU.correctBoundaryConditions();
        dS.correctBoundaryConditions();
        if (wedge_)
        {
            Upred += dU.primitiveField();
            Spred += dS.primitiveField();
        }
        if (imm)
        {
            Uwall += dU.primitiveField();
            Swall += dS.primitiveField();
        }

        surfaceVectorField& uo = UO.ref();
        surfaceVectorField& un = UN.ref();
        surfaceSymmTensorField& so = sO.ref();
        surfaceSymmTensorField& sn = sN.ref();
        forAll(own, facei)
        {
            uo[facei] += dU[own[facei]];
            un[facei] += dU[nei[facei]];
            so[facei] += dS[own[facei]];
            sn[facei] += dS[nei[facei]];
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& fc = p.faceCells();
            vectorField& puo = uo.boundaryFieldRef()[patchi];
            vectorField& pun = un.boundaryFieldRef()[patchi];
            symmTensorField& pso = so.boundaryFieldRef()[patchi];
            symmTensorField& psn = sn.boundaryFieldRef()[patchi];
            const vectorField dUn
            (
                p.coupled()
              ? dU.boundaryField()[patchi].patchNeighbourField()
              : dU.boundaryField()[patchi].patchInternalField()
            );
            const symmTensorField dSn
            (
                p.coupled()
              ? dS.boundaryField()[patchi].patchNeighbourField()
              : dS.boundaryField()[patchi].patchInternalField()
            );
            forAll(fc, i)
            {
                puo[i] += dU[fc[i]];
                pso[i] += dS[fc[i]];
                pun[i] += dUn[i];
                psn[i] += dSn[i];
            }
        }
    }


    // 2. and 3. Riemann solver, face velocity, force and phiL ------------------

    auto tvS = surfaceVectorField::New
    (
        "vStar", IOobject::NO_REGISTER, mesh, dimensionedVector(dimVelocity, Zero)
    );
    auto tF = surfaceVectorField::New
    (
        "Fstar", IOobject::NO_REGISTER, mesh, dimensionedVector(dimForce, Zero)
    );
    surfaceVectorField& vS = tvS.ref();
    surfaceVectorField& F = tF.ref();
    nCapped_ = 0;

    // Shear cap (rule 8) and faces with a gap (decision 0187): tangential
    // velocity seen by the owner and the neighbour cell, relative to vStar
    // (zero elsewhere)
    const bool slips = shearCap_ || fs;
    tmp<surfaceVectorField> tdO, tdN;
    if (slips)
    {
        tdO = surfaceVectorField::New
        (
            "slipO", IOobject::NO_REGISTER, mesh,
            dimensionedVector(dimVelocity, Zero)
        );
        tdN = surfaceVectorField::New
        (
            "slipN", IOobject::NO_REGISTER, mesh,
            dimensionedVector(dimVelocity, Zero)
        );
    }

    // Normal cap (rule 12): normal velocity seen by the owner and the
    // neighbour cell of a capped face, relative to vStar (zero elsewhere)
    tmp<surfaceVectorField> tnO, tnN;
    nNormalCapped_ = 0;
    if (normalCap_)
    {
        tnO = surfaceVectorField::New
        (
            "nslipO", IOobject::NO_REGISTER, mesh,
            dimensionedVector(dimVelocity, Zero)
        );
        tnN = surfaceVectorField::New
        (
            "nslipN", IOobject::NO_REGISTER, mesh,
            dimensionedVector(dimVelocity, Zero)
        );
    }

    // Direction across a plane or wedge case, -1 in 3D
    label third = -1;
    if (mesh.nGeometricD() == 2)
    {
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            if (mesh.geometricD()[d] < 0)
            {
                third = d;
            }
        }
    }

    // Strain from the material velocity, damping in the force (decision 0158):
    // where both sides are full, only part of the acoustic velocity
    // correction moves the face. With a memory (stressJumpTime) a wave keeps
    // all of it and only the lasting part is cut: along the face (decision
    // 0163), with stressJumpAcross across it too (decision 0206)
    const bool partJump = jumpVelocity_ < 1 && solveMomentum_;
    // stressJumpTime wave crossings of a full cell of size h [s] (decision
    // 0163); z is its P impedance, so rho/z = z/M. At a face z is the mean
    // of both sides: a processor face then gets one value on both processors
    auto crossings = [&](const scalar z, const scalar h)
    {
        return jumpTime_*h*z/M;
    };
    // Largest correction that the stresses at a face can make, with the
    // impedances za and zb of the two sides
    auto pressed = []
    (
        const vector& n,
        const symmTensor& sa, const scalar za,
        const symmTensor& sb, const scalar zb
    )
    {
        return (mag(sa & n) + mag(sb & n))/max(za + zb, VSMALL);
    };
    // A lasting part d - fast that is small beside the speed difference du of
    // the two cells stays: flowing material keeps it, resting material loses
    // it (decision 0206). So does its part alt that alternates from face to
    // face (decision 0207)
    tmp<vectorField> talt;
    if (partJump && jumpMean_)
    {
        talt = alternatingJump(Sfo);
        if (rest)
        {
            // At rest a dip beside a peak looks the same and lasts: nothing
            // of it may stay in the strain, but for the faces beside the axis
            // of a wedge (decision 0227)
            vectorField& alt = talt.ref();
            forAll(own, facei)
            {
                if (wedge_ && axisFace_[facei]) continue;
                alt[facei] *= moving
                (
                    tnear()[own[facei]], tnear()[nei[facei]],
                    1/mesh.deltaCoeffs()[facei]
                );
            }
            forAll(mesh.boundary(), patchi)
            {
                const fvPatch& pp = mesh.boundary()[patchi];
                if (!pp.coupled()) continue;
                forAll(pp, i)
                {
                    if (wedge_ && axisFace_[pp.start() + i]) continue;
                    alt[pp.start() + i] *= moving
                    (
                        tnear()[pp.faceCells()[i]], nearNbr[patchi][i],
                        1/mesh.deltaCoeffs().boundaryField()[patchi][i]
                    );
                }
            }
        }
    }
    auto withShare = [&]
    (
        const vector& fast, const vector& d, const scalar du, const label facei
    )
    {
        const vector last(d - fast);
        const scalar most = sqr(jumpShare_*du);
        const scalar flow = most/max(most + magSqr(last), ROOTVSMALL);
        return vector
        (
            fast + flow*last + (1 - flow)*(1 - jumpVelocity_)*talt()[facei]
        );
    };
    // Share of the correction d that is left, for the slip of capped faces
    auto kept = [&](const vector& fast, const vector& d)
    {
        return min(max((fast & d)/max(magSqr(d), VSMALL), jumpVelocity_), scalar(1));
    };
    auto full = [](const scalar a)
    {
        return a > 0.99;
    };
    // Least fill of a cell and of the cells beside it. The whole correction
    // stays in the strain of a cell at a free surface: the row at the
    // surface pushes with its speed, which would leave a zigzag of the
    // stress in the rows below (decision 0212)
    tmp<volScalarField> tleast;
    if (partJump && fs)
    {
        tleast = workField<scalar>(mesh, "leastFill", dimless);
        volScalarField& least = tleast.ref();
        least.primitiveFieldRef() = alpha_.primitiveField();
        forAll(own, facei)
        {
            if (magSqr(Sfo[facei]) > 0)
            {
                const label P = own[facei];
                const label N = nei[facei];
                least[P] = min(least[P], alpha_[N]);
                least[N] = min(least[N], alpha_[P]);
            }
        }
        forAll(mesh.boundary(), patchi)
        {
            if (!mesh.boundary()[patchi].coupled()) continue;
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const vectorField& pSo = Sfo.boundaryField()[patchi];
            forAll(fc, i)
            {
                if (magSqr(pSo[i]) > 0)
                {
                    least[fc[i]] = min(least[fc[i]], aNbr[patchi][i]);
                }
            }
        }
        least.correctBoundaryConditions();
    }
    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        const vector n(Sf[facei]/magSf[facei]);
        vector t;
        bool contact = true;
        scalar share = 1;           // of the step in contact (0180)
        vector vFree(Zero);         // the face before the contact
        scalar kj = -1;
        scalar kn = -1;
        bool bothFlow = false;
        scalar capSin = capSinPhi_;
        if (fi)
        {
            const scalar eP = teta()[P], eN = teta()[N];
            if (eP > 0 || eN > 0)
            {
                kj = flowJump(zs[P], eP, zs[N], eN, 1/deltaCoeffs[facei]);
                bothFlow = eP > 0 && eN > 0;
                if (eP > 0) capSin = max(capSin, tsinMob()[P]);
                if (eN > 0) capSin = max(capSin, tsinMob()[N]);
            }
        }
        if (noYieldJump)
        {
            const bool yP = tyield()[P] > 0.5, yN = tyield()[N] > 0.5;
            kj = yieldJump
            (
                zs[P], yP, fi ? teta()[P] : 0,
                zs[N], yN, fi ? teta()[N] : 0,
                1/deltaCoeffs[facei]
            );
            bothFlow = bothFlow || (yP && yN);
            if (slowFlowJump_ && yP && yN)
            {
                kn = slowJump(zp[P], zp[N], UO()[facei], UN()[facei]);
            }
        }
        if (fs)
        {
            const scalar aP = alpha_[P], aN = alpha_[N];
            const bool tP = touches(aP, lean_[P], inLines(P, Sf[facei]));
            const bool tN = touches(aN, lean_[N], inLines(N, -Sf[facei]));
            share =
                meet
                (
                    n,
                    UO()[facei], sO()[facei], zp[P], aP, tP,
                    UN()[facei], sN()[facei], zp[N], aN, tN,
                    1/deltaCoeffs[facei], dt
                );
            contact = voidFace
            (
                n,
                UO()[facei], sO()[facei], zp[P], zs[P], aP > alphaEmpty,
                tP || share > 0,
                UN()[facei], sN()[facei], zp[N], zs[N], aN > alphaEmpty,
                tN || share > 0,
                tensileStrength_, vS[facei], t, kj, kn,
                loosePtr && ((*loosePtr)[P] > 0.5 || (*loosePtr)[N] > 0.5),
                loosePtr
              ? landing
                (
                    inLines(P, Sf[facei]), inLines(P, g),
                    aP, (*loosePtr)[P], aN, (*loosePtr)[N]
                )
              : 0
            );
            if (contact && share < 1)
            {
                vector none;
                voidFace
                (
                    n,
                    UO()[facei], sO()[facei], zp[P], zs[P], true, tP,
                    UN()[facei], sN()[facei], zp[N], zs[N], true, tN,
                    tensileStrength_, vFree, none
                );
            }
        }
        else
        {
            riemann
            (
                n,
                UO()[facei], sO()[facei], zp[P], zs[P],
                UN()[facei], sN()[facei], zp[N], zs[N],
                vS[facei], t, kj, kn
            );
        }
        if (shearCap_ && contact && solveMomentum_ && !bothFlow)
        {
            nCapped_ += capShear
            (
                n,
                UO()[facei], sO()[facei], zs[P],
                UN()[facei], sN()[facei], zs[N],
                0.5*(sref[P] + sref[N]),
                capSin, capCCos_, third, vS[facei], t,
                tdO.ref()[facei], tdN.ref()[facei]
            );
        }
        if (normalCap_ && contact && solveMomentum_)
        {
            nNormalCapped_ += capNormal
            (
                n,
                UO()[facei], sO()[facei], zp[P],
                UN()[facei], sN()[facei], zp[N],
                0.5*(sref[P] + sref[N]),
                capSinPhi_, capCCos_, vS[facei], t,
                tnO.ref()[facei], tnN.ref()[facei]
            );
        }
        if (contact && share < 1)
        {
            // In contact for the last part of the step only: the force acts
            // for that long, and until then the face is a free one
            t *= share;
            vS[facei] = share*vS[facei] + (1 - share)*vFree;
            tdO.ref()[facei] *= share;
            tdN.ref()[facei] *= share;
            if (normalCap_)
            {
                tnO.ref()[facei] *= share;
                tnN.ref()[facei] *= share;
            }
        }
        if (fs && solveMomentum_ && (!contact || share < 1))
        {
            apart
            (
                n, contact ? 1 - share : 1, contact ? vFree : vS[facei],
                UO()[facei], sO()[facei], zs[P], alpha_[P] > alphaEmpty,
                UN()[facei], sN()[facei], zs[N], alpha_[N] > alphaEmpty,
                tdO.ref()[facei], tdN.ref()[facei]
            );
        }
        if (!solveMomentum_)
        {
            // Prescribed motion: the face moves with the material on both
            // sides, no acoustic correction from stress jumps (decision 0022)
            vS[facei] = 0.5*(UO()[facei] + UN()[facei]);
        }
        else if
        (
            partJump && contact
         && (!fs || (full(tleast()[P]) && full(tleast()[N])))
        )
        {
            const vector um(0.5*(UO()[facei] + UN()[facei]));
            const vector d(vS[facei] - um);
            scalar part = jumpVelocity_;
            scalar partN = jumpVelocity_;
            if (jumpMean_)
            {
                const vector dAlong(jumpAcross_ ? d : d - (d & n)*n);
                const vector fast
                (
                    withShare
                    (
                        fastPart
                        (
                            dAlong, jumpMean_()[facei],
                            pressed(n, sO()[facei], zs[P], sN()[facei], zs[N]),
                            0.5*dt*mag(U_[P] + U_[N])*deltaCoeffs[facei],
                            slippingAt(facei), settlingAt(facei), dt,
                            crossings
                            (
                                0.5*(zp[P] + zp[N]), 1/deltaCoeffs[facei]
                            )
                        ),
                        dAlong, mag(U_[N] - U_[P]), facei
                    )
                );
                part = kept(fast, dAlong);
                partN = jumpAcross_ ? part : 1;
                vS[facei] = um + (d - dAlong) + fast;
            }
            else
            {
                vS[facei] = um + part*d;
            }
            if (shearCap_)
            {
                tdO.ref()[facei] *= part;
                tdN.ref()[facei] *= part;
            }
            if (normalCap_)
            {
                tnO.ref()[facei] *= partN;
                tnN.ref()[facei] *= partN;
            }
        }
        else if (jumpMean_ && contact)
        {
            // Nothing is cut here, but the faces beside it ask whether the
            // lasting part alternates (decision 0207)
            const vector d(vS[facei] - 0.5*(UO()[facei] + UN()[facei]));
            fastPart
            (
                jumpAcross_ ? d : d - (d & n)*n, jumpMean_()[facei],
                pressed(n, sO()[facei], zs[P], sN()[facei], zs[N]),
                0.5*dt*mag(U_[P] + U_[N])*deltaCoeffs[facei],
                slippingAt(facei), settlingAt(facei), dt,
                crossings(0.5*(zp[P] + zp[N]), 1/deltaCoeffs[facei])
            );
        }
        else if (jumpMean_)
        {
            jumpMean_()[facei] = Zero;
        }
        F[facei] = t*magSf[facei];
        phiL_[facei] = vS[facei] & Sf[facei];
    }

    // Surface loads at the start of the step (WP F.3, decision 0128)
    scalarList qLoad(mesh.boundary().size(), Zero);
    if (loadPressure_.size())
    {
        forAll(mesh.boundary(), patchi)
        {
            qLoad[patchi] = loadPressure
            (
                mesh.boundary()[patchi].name(), mesh.time().value() - dt
            );
        }
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const fvPatchVectorField& pU = U_.boundaryField()[patchi];
        const boundaryKind kind = kindOf(p, pU, wallFriction_);
        if (kind == boundaryKind::empty)
        {
            continue;
        }

        const labelUList& fc = p.faceCells();
        const vectorField& pS = Sf.boundaryField()[patchi];
        const scalarField& pmS = magSf.boundaryField()[patchi];
        const vectorField& puo = UO().boundaryField()[patchi];
        const symmTensorField& pso = sO().boundaryField()[patchi];
        vectorField& pvS = vS.boundaryFieldRef()[patchi];
        vectorField& pF = F.boundaryFieldRef()[patchi];
        scalarField& pphi = phiL_.boundaryFieldRef()[patchi];

        if (kind == boundaryKind::coupled)
        {
            // Solved on the owner side; syncCoupled copies to the other
            const bool owner =
                isA<cyclicFvPatch>(p)
              ? refCast<const cyclicFvPatch>(p).owner()
              : refCast<const processorFvPatch>(p).procPolyPatch().owner();
            if (!owner)
            {
                continue;
            }
            const vectorField& pun = UN().boundaryField()[patchi];
            const symmTensorField& psn = sN().boundaryField()[patchi];
            const scalarField zpn(zp.boundaryField()[patchi].patchNeighbourField());
            const scalarField zsn(zs.boundaryField()[patchi].patchNeighbourField());
            vectorField UNbr;
            scalarField leastN;
            if (tleast.valid())
            {
                leastN = tleast().boundaryField()[patchi].patchNeighbourField();
            }
            if (jumpMean_)
            {
                UNbr = pU.patchNeighbourField();
            }
            scalarField looseNbr;
            if (loosePtr)
            {
                looseNbr =
                    loosePtr->boundaryField()[patchi].patchNeighbourField();
            }
            symmTensorField srn;
            if (shearCap_ || normalCap_)
            {
                srn = sref.boundaryField()[patchi].patchNeighbourField();
            }
            scalarField etan, smn, yn;
            if (fi)
            {
                etan = teta().boundaryField()[patchi].patchNeighbourField();
                smn = tsinMob().boundaryField()[patchi].patchNeighbourField();
            }
            if (noYieldJump)
            {
                yn = tyield().boundaryField()[patchi].patchNeighbourField();
            }
            forAll(fc, i)
            {
                const vector n(pS[i]/pmS[i]);
                vector t;
                bool contact = true;
                scalar share = 1;
                vector vFree(Zero);
                scalar kj = -1;
                scalar kn = -1;
                bool bothFlow = false;
                scalar capSin = capSinPhi_;
                if (fi)
                {
                    const scalar eP = teta()[fc[i]], eN = etan[i];
                    if (eP > 0 || eN > 0)
                    {
                        kj = flowJump
                        (
                            zs[fc[i]], eP, zsn[i], eN,
                            1/deltaCoeffs.boundaryField()[patchi][i]
                        );
                        bothFlow = eP > 0 && eN > 0;
                        if (eP > 0) capSin = max(capSin, tsinMob()[fc[i]]);
                        if (eN > 0) capSin = max(capSin, smn[i]);
                    }
                }
                if (noYieldJump)
                {
                    const bool yP = tyield()[fc[i]] > 0.5, yN = yn[i] > 0.5;
                    kj = yieldJump
                    (
                        zs[fc[i]], yP, fi ? teta()[fc[i]] : 0,
                        zsn[i], yN, fi ? etan[i] : 0,
                        1/deltaCoeffs.boundaryField()[patchi][i]
                    );
                    bothFlow = bothFlow || (yP && yN);
                    if (slowFlowJump_ && yP && yN)
                    {
                        kn = slowJump(zp[fc[i]], zpn[i], puo[i], pun[i]);
                    }
                }
                if (fs)
                {
                    const scalar aP = alpha_[fc[i]];
                    const scalar aN = aNbr[patchi][i];
                    const bool tP =
                        touches(aP, lean_[fc[i]], inLines(fc[i], pS[i]));
                    const bool tN = touches
                    (
                        aN, leanNbr[patchi][i], inLinesNbr(patchi, i, -pS[i])
                    );
                    share =
                        meet
                        (
                            n,
                            puo[i], pso[i], zp[fc[i]], aP, tP,
                            pun[i], psn[i], zpn[i], aN, tN,
                            1/deltaCoeffs.boundaryField()[patchi][i], dt
                        );
                    contact = voidFace
                    (
                        n,
                        puo[i], pso[i], zp[fc[i]], zs[fc[i]], aP > alphaEmpty,
                        tP || share > 0,
                        pun[i], psn[i], zpn[i], zsn[i], aN > alphaEmpty,
                        tN || share > 0,
                        tensileStrength_, pvS[i], t, kj, kn,
                        loosePtr
                     && ((*loosePtr)[fc[i]] > 0.5 || looseNbr[i] > 0.5),
                        loosePtr
                      ? landing
                        (
                            inLines(fc[i], pS[i]), inLines(fc[i], g),
                            aP, (*loosePtr)[fc[i]], aN, looseNbr[i]
                        )
                      : 0
                    );
                    if (contact && share < 1)
                    {
                        vector none;
                        voidFace
                        (
                            n,
                            puo[i], pso[i], zp[fc[i]], zs[fc[i]], true, tP,
                            pun[i], psn[i], zpn[i], zsn[i], true, tN,
                            tensileStrength_, vFree, none
                        );
                    }
                }
                else
                {
                    riemann
                    (
                        n,
                        puo[i], pso[i], zp[fc[i]], zs[fc[i]],
                        pun[i], psn[i], zpn[i], zsn[i],
                        pvS[i], t, kj, kn
                    );
                }
                if (shearCap_ && contact && solveMomentum_ && !bothFlow)
                {
                    nCapped_ += capShear
                    (
                        n,
                        puo[i], pso[i], zs[fc[i]],
                        pun[i], psn[i], zsn[i],
                        0.5*(sref[fc[i]] + srn[i]),
                        capSin, capCCos_, third, pvS[i], t,
                        tdO.ref().boundaryFieldRef()[patchi][i],
                        tdN.ref().boundaryFieldRef()[patchi][i]
                    );
                }
                if (normalCap_ && contact && solveMomentum_)
                {
                    nNormalCapped_ += capNormal
                    (
                        n,
                        puo[i], pso[i], zp[fc[i]],
                        pun[i], psn[i], zpn[i],
                        0.5*(sref[fc[i]] + srn[i]),
                        capSinPhi_, capCCos_, pvS[i], t,
                        tnO.ref().boundaryFieldRef()[patchi][i],
                        tnN.ref().boundaryFieldRef()[patchi][i]
                    );
                }
                if (contact && share < 1)
                {
                    t *= share;
                    pvS[i] = share*pvS[i] + (1 - share)*vFree;
                    tdO.ref().boundaryFieldRef()[patchi][i] *= share;
                    tdN.ref().boundaryFieldRef()[patchi][i] *= share;
                    if (normalCap_)
                    {
                        tnO.ref().boundaryFieldRef()[patchi][i] *= share;
                        tnN.ref().boundaryFieldRef()[patchi][i] *= share;
                    }
                }
                if (fs && solveMomentum_ && (!contact || share < 1))
                {
                    apart
                    (
                        n, contact ? 1 - share : 1,
                        contact ? vFree : pvS[i],
                        puo[i], pso[i], zs[fc[i]], alpha_[fc[i]] > alphaEmpty,
                        pun[i], psn[i], zsn[i],
                        aNbr[patchi][i] > alphaEmpty,
                        tdO.ref().boundaryFieldRef()[patchi][i],
                        tdN.ref().boundaryFieldRef()[patchi][i]
                    );
                }
                if (!solveMomentum_)
                {
                    pvS[i] = 0.5*(puo[i] + pun[i]);
                }
                else if
                (
                    partJump && contact
                 && (!fs || (full(tleast()[fc[i]]) && full(leastN[i])))
                )
                {
                    const vector um(0.5*(puo[i] + pun[i]));
                    const vector d(pvS[i] - um);
                    scalar part = jumpVelocity_;
                    scalar partN = jumpVelocity_;
                    if (jumpMean_)
                    {
                        const vector dAlong(jumpAcross_ ? d : d - (d & n)*n);
                        const vector fast
                        (
                            withShare
                            (
                                fastPart
                                (
                                    dAlong,
                                    jumpMean_().boundaryFieldRef()[patchi][i],
                                    pressed
                                    (
                                        n, pso[i], zs[fc[i]], psn[i], zsn[i]
                                    ),
                                    0.5*dt*mag(U_[fc[i]] + UNbr[i])
                                   *deltaCoeffs.boundaryField()[patchi][i],
                                    slippingAcross(patchi, i),
                                    settlingAcross(patchi, i),
                                    dt,
                                    crossings
                                    (
                                        0.5*(zp[fc[i]] + zpn[i]),
                                        1/deltaCoeffs.boundaryField()[patchi][i]
                                    )
                                ),
                                dAlong, mag(UNbr[i] - U_[fc[i]]),
                                p.start() + i
                            )
                        );
                        part = kept(fast, dAlong);
                        partN = jumpAcross_ ? part : 1;
                        pvS[i] = um + (d - dAlong) + fast;
                    }
                    else
                    {
                        pvS[i] = um + part*d;
                    }
                    if (shearCap_)
                    {
                        tdO.ref().boundaryFieldRef()[patchi][i] *= part;
                        tdN.ref().boundaryFieldRef()[patchi][i] *= part;
                    }
                    if (normalCap_)
                    {
                        tnO.ref().boundaryFieldRef()[patchi][i] *= partN;
                        tnN.ref().boundaryFieldRef()[patchi][i] *= partN;
                    }
                }
                else if (jumpMean_ && contact)
                {
                    const vector d(pvS[i] - 0.5*(puo[i] + pun[i]));
                    fastPart
                    (
                        jumpAcross_ ? d : d - (d & n)*n,
                        jumpMean_().boundaryFieldRef()[patchi][i],
                        pressed(n, pso[i], zs[fc[i]], psn[i], zsn[i]),
                        0.5*dt*mag(U_[fc[i]] + UNbr[i])
                       *deltaCoeffs.boundaryField()[patchi][i],
                        slippingAcross(patchi, i),
                        settlingAcross(patchi, i),
                        dt,
                        crossings
                        (
                            0.5*(zp[fc[i]] + zpn[i]),
                            1/deltaCoeffs.boundaryField()[patchi][i]
                        )
                    );
                }
                else if (jumpMean_)
                {
                    jumpMean_().boundaryFieldRef()[patchi][i] = Zero;
                }
                pF[i] = t*pmS[i];
                pphi[i] = pvS[i] & pS[i];
            }
            continue;
        }

        const label ink = inletOfPatch_[patchi];
        forAll(fc, i)
        {
            const label P = fc[i];
            const vector n(pS[i]/pmS[i]);
            const vector& vL = puo[i];
            const vector tL(pso[i] & n);
            const scalar vnL = vL & n;
            const scalar tnL = tL & n;
            const vector vtL(vL - vnL*n);
            const vector ttL(tL - tnL*n);

            vector v, t;
            scalar share = 1;       // of the step in contact (0180)
            if
            (
                fs
             && (
                    kind == boundaryKind::wall
                 || kind == boundaryKind::velocity
                 || kind == boundaryKind::symmetry
                )
             && !(ink >= 0 && inletOpen_[ink])
             && !touches(alpha_[P], lean_[P], inLines(P, pS[i]))
            )
            {
                share = meetsWall
                (
                    n, vL, pso[i], zp[P], alpha_[P],
                    kind == boundaryKind::velocity ? pU[i] : vector(Zero),
                    (1 - alpha_[P])*Vo[P]/pmS[i], dt
                );
            }
            if (kind == boundaryKind::wedge)
            {
                // Axisymmetric wedge side (WP 3.8a, decision 0061): the
                // state beyond is the cell's own (predicted), turned onto the face's
                // plane (faceT, as OpenFOAM's wedge patch field). No jump,
                // so the face carries the rotated cell velocity and stress:
                // with the other side, the hoop strain rate and the hoop
                // stress. A swirl velocity crosses the face, but what
                // leaves one side enters the other, so no volume flux
                // (phiL = 0 below)
                const tensor& T = refCast<const wedgeFvPatch>(p).faceT();
                v = transform(T, Upred[P]);
                t = transform(T, Spred[P]) & n;
            }
            else if (ink >= 0 && inletOpen_[ink])
            {
                // Open inlet (WP 3.7a, decision 0060): the face moves into
                // the domain at the inlet speed; the remap fills the volume
                // it sweeps with fresh material. Traction from the interior
                // characteristic where the cell's material is at the face
                // and pressed against the fed material; else (no material
                // at the face, or it pulls away: no tension across the
                // feed) the fed material's own traction -p n
                v = -inletNow_[ink]*n;
                t = -inletP_[ink]*n;
                if (touches(alpha_[P], lean_[P], inLines(P, pS[i])))
                {
                    const scalar vn = v & n;
                    const scalar tn = tnL + zp[P]*(vn - vnL);
                    if (tn < -inletPMax_[ink])
                    {
                        // Choke feed (decision 0172): the face moves in only
                        // as fast as keeps the pressure at its limit. If the
                        // material presses harder still, it pushes the feed
                        // back (decision 0208): a face that could only move
                        // in would be pumped up by every small wave
                        const scalar vc =
                            vnL - (inletPMax_[ink] + tnL)/zp[P];
                        v = vc*n;
                        t = (tnL + zp[P]*(vc - vnL))*n + ttL - zs[P]*vtL;
                    }
                    else if (tn < -inletP_[ink])
                    {
                        inletPush_[ink] = max(inletPush_[ink], -tn);
                        t = tn*n + ttL - zs[P]*vtL;
                    }
                }
            }
            else if
            (
                fs
             && (
                    kind == boundaryKind::traction
                  ? !touches(alpha_[P], lean_[P], inLines(P, pS[i]))
                  : share <= 0
                )
            )
            {
                // Material not at the face (decision 0021 rule 3). An open
                // outlet takes the free one-sided velocity anyway, so the
                // void under the slab passes out first (rule 10b, decisions
                // 0027 and 0033); other faces stay still. Along the face the
                // material keeps its own speed: nothing holds it there
                // (decision 0187)
                t = Zero;
                v = Zero;
                if (alpha_[P] > alphaEmpty)
                {
                    v = vtL - ttL/zs[P];
                    if
                    (
                        kind == boundaryKind::traction
                     && outletOpenTime_.found(p.name())
                    )
                    {
                        v += (vnL - tnL/zp[P])*n;
                    }
                }
            }
            else if (kind == boundaryKind::velocity)
            {
                // Prescribed velocity; traction from the interior
                // characteristic s* - z v* = sL - z vL
                v = pU[i];
                const scalar vn = v & n;
                const vector vt(v - vn*n);
                // Flowing cell with nonlocal fluidity: its viscosity over
                // the half cell, if smaller than zs (WP N.2; unchanged
                // for mu(I) flow impedance)
                const scalar ks =
                    fi && fluidity_.valid() && teta()[P] > 0
                  ? min(zs[P], teta()[P]*deltaCoeffs.boundaryField()[patchi][i])
                  : zs[P];
                t = (tnL + zp[P]*(vn - vnL))*n + ttL + ks*(vt - vtL);
            }
            else if (kind == boundaryKind::wall)
            {
                wallFace
                (
                    n, vL, pso[i], zp[P], zs[P],
                    wallFriction_[p.name()]
                   *(supportP_ ? frictionScale_[P] : scalar(1)),
                    v, t,
                    fi && teta()[P] > 0
                  ? min(zs[P], teta()[P]*deltaCoeffs.boundaryField()[patchi][i])
                  : -1,
                    0,
                    fi
                  ? tsinMob()[P]*(supportP_ ? frictionScale_[P] : scalar(1))
                  : 0
                );
            }
            else if (kind == boundaryKind::symmetry)
            {
                // No normal velocity, no shear traction
                v = vtL - ttL/zs[P];
                t = (tnL - zp[P]*vnL)*n;
            }
            else if (qLoad[patchi] != 0)
            {
                // Surface load (WP F.3, decision 0128): normal traction
                // -q n, the face moves as a free surface under it
                const scalar q = qLoad[patchi];
                v = (vnL - (tnL + q)/zp[P])*n + vtL - ttL/zs[P];
                t = -q*n;
            }
            else
            {
                // Free surface: zero traction
                v = (vnL - tnL/zp[P])*n + vtL - ttL/zs[P];
                t = Zero;
            }
            if (share > 0 && share < 1)
            {
                t *= share;
                const vector vt(v - (v & n)*n);
                if (kind != boundaryKind::velocity) v *= share;
                else v -= (1 - share)*vt;
                v += (1 - share)*(vtL - ttL/zs[P]);     // decision 0187
            }
            if (partJump && kind == boundaryKind::wall && mag(v) > 0)
            {
                // A sliding wall: the material's own velocity along it
                const vector vt(v - (v & n)*n);
                if (jumpMean_)
                {
                    v += vtL - vt + fastPart
                    (
                        vt - vtL, jumpMean_().boundaryFieldRef()[patchi][i],
                        pressed(n, pso[i], zs[P], Zero, 0),
                        dt*mag(U_[P])*deltaCoeffs.boundaryField()[patchi][i],
                        slippingBeside
                        (
                            P, 1/deltaCoeffs.boundaryField()[patchi][i]
                        ),
                        settlingBeside
                        (
                            P, 1/deltaCoeffs.boundaryField()[patchi][i]
                        ),
                        dt,
                        crossings
                        (
                            zp[P], 1/deltaCoeffs.boundaryField()[patchi][i]
                        )
                    );
                }
                else
                {
                    v += (1 - jumpVelocity_)*(vtL - vt);
                }
            }
            else if (jumpMean_)
            {
                jumpMean_().boundaryFieldRef()[patchi][i] = Zero;
            }
            pvS[i] = v;
            pF[i] = t*pmS[i];
            pphi[i] = kind == boundaryKind::wedge ? 0 : (v & pS[i]);
        }
    }

    if (slips)
    {
        syncCoupled(mesh, vS, F, phiL_, &tdO.ref(), &tdN.ref());
    }
    else
    {
        syncCoupled(mesh, vS, F, phiL_);
    }
    if (normalCap_)
    {
        // copies vS, F and phiL again (unchanged) and the normal slips
        syncCoupled(mesh, vS, F, phiL_, &tnO.ref(), &tnN.ref());
    }
    if (imm && linearWalls_)
    {
        openFaceVelocities(vS);
    }
    if (nodalStrain_)
    {
        // Node velocities (WP SC.2a, decision 0156): each mesh point takes
        // the straight-line fit of the face solutions vS of the faces that
        // meet at it, at the point's position (exact for a linear field;
        // zero where every face is at rest). Each internal and processor
        // face then moves with the mean of its points: one continuous
        // velocity field gives the strain and the volume change of the
        // cells, as the nodes of a finite element do. Forces are unchanged.
        const pointField& pts = mesh.points();
        const faceList& faces = mesh.faces();
        const vectorField& Cf = mesh.faceCentres();
        const label nP = mesh.nPoints();
        scalarField sw(nP, Zero);
        vectorField sd(nP, Zero), sv(nP, Zero);
        symmTensorField sdd(nP, Zero);
        tensorField sdv(nP, Zero);
        auto addFace = [&](const label facei, const vector& v, const scalar w)
        {
            for (const label p : faces[facei])
            {
                const vector d(Cf[facei] - pts[p]);
                sw[p] += w;
                sd[p] += w*d;
                sv[p] += w*v;
                sdd[p] += w*sqr(d);
                sdv[p] += w*(d*v);
            }
        };
        forAll(own, facei)
        {
            if (imm && faceOpen_()[facei] <= 0) continue;
            if (fs && m[own[facei]] <= 0 && m[nei[facei]] <= 0) continue;
            addFace(facei, vS[facei], 1);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (isA<wedgeFvPatch>(p) || isA<emptyFvPatch>(p)) continue;
            const scalar w = p.coupled() ? 0.5 : 1;
            const vectorField& pv = vS.boundaryField()[patchi];
            const labelUList& fc = p.faceCells();
            forAll(pv, i)
            {
                if (imm && faceOpen_().boundaryField()[patchi][i] <= 0)
                {
                    continue;
                }
                if (fs && (p.coupled() ? pv[i] == vector::zero : m[fc[i]] <= 0))
                {
                    continue;
                }
                addFace(p.start() + i, pv[i], w);
            }
        }
        if (Pstream::parRun())
        {
            syncTools::syncPointList(mesh, sw, plusEqOp<scalar>(), scalar(0));
            syncTools::syncPointList(mesh, sd, plusEqOp<vector>(), vector::zero);
            syncTools::syncPointList(mesh, sv, plusEqOp<vector>(), vector::zero);
            syncTools::syncPointList
            (
                mesh, sdd, plusEqOp<symmTensor>(), symmTensor::zero
            );
            syncTools::syncPointList(mesh, sdv, plusEqOp<tensor>(), tensor::zero);
        }
        vectorField uP(nP, Zero);
        forAll(uP, p)
        {
            if (sw[p] <= 0) continue;
            const vector db(sd[p]/sw[p]), vb(sv[p]/sw[p]);
            // spread of the face centres and their velocities about the mean
            const symmTensor Cdd(sdd[p]/sw[p] - sqr(db));
            const tensor Cdv(sdv[p]/sw[p] - db*vb);
            // gradient along the directions the faces span (pseudo-inverse)
            double ev[3], E[3][3];
            principalAxes(Cdd, ev, E);
            const scalar evMax = ev[0];
            vector u(vb);
            for (direction k = 0; k < 3; ++k)
            {
                if (evMax > 0 && ev[k] > 1e-6*evMax)
                {
                    const vector e(E[0][k], E[1][k], E[2][k]);
                    // G = sum e (e . Cdv)/ev ;  u(x_p) = vb - db . G
                    u -= ((db & e)/ev[k])*(e & Cdv);
                }
            }
            uP[p] = u;
        }
        auto nodalFace = [&](const label facei, const vector& v0)
        {
            vector v(Zero);
            const face& f = faces[facei];
            for (const label p : f)
            {
                v += sw[p] > 0 ? uP[p] : v0;
            }
            return vector(v/f.size());
        };
        forAll(own, facei)
        {
            if (imm && faceOpen_()[facei] <= 0) continue;
            if (fs && m[own[facei]] <= 0 && m[nei[facei]] <= 0) continue;
            vS[facei] = nodalFace(facei, vS[facei]);
            phiL_[facei] = vS[facei] & Sf[facei];
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (!p.coupled()) continue;     // boundary faces keep their own
            vectorField& pv = vS.boundaryFieldRef()[patchi];
            scalarField& pphi = phiL_.boundaryFieldRef()[patchi];
            const vectorField& pS = Sf.boundaryField()[patchi];
            forAll(pv, i)
            {
                if (imm && faceOpen_().boundaryField()[patchi][i] <= 0)
                {
                    continue;
                }
                if (fs && pv[i] == vector::zero) continue;
                pv[i] = nodalFace(p.start() + i, pv[i]);
                pphi[i] = pv[i] & pS[i];
            }
        }
    }
    if (staggered_)
    {
        // Staggered step (WP SC.3, decision 0156): the mesh points carry
        // the momentum. Their velocities, updated with the element forces
        // of the stresses at the start of the step, move the faces; the
        // face solutions above are not used (no face forces, no slips)
        staggeredNodes(dt, g, m, vS);
        auto zero = [](surfaceVectorField& f)
        {
            f.primitiveFieldRef() = Zero;
            forAll(f.boundaryField(), patchi)
            {
                f.boundaryFieldRef()[patchi] = Zero;
            }
        };
        zero(F);
        if (slips)
        {
            zero(tdO.ref());
            zero(tdN.ref());
        }
        if (normalCap_)
        {
            zero(tnO.ref());
            zero(tnN.ref());
        }
    }
    if (imm)
    {
        // Only the open part of a face carries force and volume (WP 4.3a)
        F *= faceOpen_();
        phiL_ *= faceOpen_();
    }
    // Material that goes with the stress exchanged along the faces: per cell
    // the volume rate out of it. It takes part in the Lagrangian volume and
    // the remap, not in the strain and the void closure (decision 0210)
    scalarField dVx;
    if (rows)
    {
        dVx.setSize(mesh.nCells(), Zero);
        const surfaceScalarField& x = exchangeV_();
        forAll(own, facei)
        {
            dVx[own[facei]] += x[facei];
            dVx[nei[facei]] -= x[facei];
        }
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const scalarField& px = x.boundaryField()[patchi];
            forAll(fc, i)
            {
                dVx[fc[i]] += px[i];
            }
        }
    }
    vStar_ = vS;
    Fstar_ = F;


    // 4. Momentum, velocity gradient and Lagrangian volume ----------------------

    vectorField force(mesh.nCells(), Zero);
    tensorField T(mesh.nCells(), Zero);      // sum Sf * vStar
    scalarField dV(mesh.nCells(), Zero);     // sum phiL out of the cell
    tensorField Tn;                          // sum Sf * normal slip (rule 12)
    if (normalCap_)
    {
        Tn.setSize(mesh.nCells(), Zero);
        const surfaceVectorField& nO = tnO();
        const surfaceVectorField& nN = tnN();
        forAll(own, facei)
        {
            Tn[own[facei]] += Sfo[facei]*nO[facei];
            Tn[nei[facei]] -= Sfo[facei]*nN[facei];
        }
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            const vectorField& pS = Sfo.boundaryField()[patchi];
            const vectorField& pnO = nO.boundaryField()[patchi];
            forAll(fc, i)
            {
                Tn[fc[i]] += pS[i]*pnO[i];
            }
        }
    }
    vectorField dVa;                         // the same per face axis (fs)
    vectorField aContact;                    // faces to other cells per axis
    if (fs)
    {
        dVa.setSize(mesh.nCells(), Zero);
        aContact.setSize(mesh.nCells(), Zero);
        forAll(own, facei)
        {
            const direction dO = faceAxis(inLines(own[facei], Sf[facei]));
            const direction dN = faceAxis(inLines(nei[facei], Sf[facei]));
            dVa[own[facei]][dO] += phiL_[facei];
            dVa[nei[facei]][dN] -= phiL_[facei];
            aContact[own[facei]][dO] += magSf[facei];
            aContact[nei[facei]][dN] += magSf[facei];
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& fc = p.faceCells();
            const vectorField& pS = Sf.boundaryField()[patchi];
            const scalarField& pphi = phiL_.boundaryField()[patchi];
            forAll(fc, i)
            {
                const direction d = faceAxis(inLines(fc[i], pS[i]));
                dVa[fc[i]][d] += pphi[i];
                if (p.coupled())
                {
                    aContact[fc[i]][d] += mag(pS[i]);
                }
            }
        }
    }
    if (wedge_)
    {
        // Hoop volume rate from the wedge sides' face velocities (decision
        // 0061): the radial faces' flux (r u)' holds both u' and u/r; the
        // u/r part belongs to the hoop axis
        hoopRate_ = 0;
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (!isA<wedgeFvPatch>(p)) continue;
            const labelUList& fc = p.faceCells();
            const vectorField& pS = Sfo.boundaryField()[patchi];
            const vectorField& pvS = vS.boundaryField()[patchi];
            forAll(fc, i)
            {
                // the hoop component of the side's flux: the face
                // carries the rotated cell velocity, which lies in the
                // face's plane, so v.S itself is zero (its hoop and
                // radial parts cancel); the hoop part is u/r
                hoopRate_[fc[i]] += pvS[i][wedgeH_]*pS[i][wedgeH_];
            }
        }
        if (fs)
        {
            forAll(dVa, celli)
            {
                dVa[celli][wedgeR_] -= hoopRate_[celli];
                dVa[celli][wedgeH_] += hoopRate_[celli];
            }
        }
    }

    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        force[P] += F[facei];
        force[N] -= F[facei];
        if (slips)
        {
            // a capped face slips and across a gap nothing holds the other
            // side: each side sees its own velocity
            T[P] += Sfo[facei]*(vS[facei] + tdO()[facei]);
            T[N] -= Sfo[facei]*(vS[facei] + tdN()[facei]);
        }
        else
        {
            const tensor t(Sfo[facei]*vS[facei]);
            T[P] += t;
            T[N] -= t;
        }
        dV[P] += phiL_[facei];
        dV[N] -= phiL_[facei];
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pS = Sfo.boundaryField()[patchi];
        const vectorField& pF = F.boundaryField()[patchi];
        const vectorField& pvS = vS.boundaryField()[patchi];
        const scalarField& pphi = phiL_.boundaryField()[patchi];
        forAll(fc, i)
        {
            force[fc[i]] += pF[i];
            T[fc[i]] += pS[i]*pvS[i];
            dV[fc[i]] += pphi[i];
        }
        if (slips)
        {
            const vectorField& pdO = tdO().boundaryField()[patchi];
            forAll(fc, i)
            {
                T[fc[i]] += pS[i]*pdO[i];
            }
        }
    }

    if (imm)
    {
        // Immersed wall faces (WP 4.3a, decision 0047): one-sided Riemann
        // solution against the body (no tension, Coulomb shear cap with the
        // body's friction), from the predicted cell state, in the body's
        // frame. The force on the body is minus the force on the material.
        bodyForce_ = Zero;
        wallForce_.setSize(wallA_.size());
        wallForce_ = Zero;
        if (fs)
        {
            wallPhi_ = 0;
        }
        forAll(wallA_, celli)
        {
            if (wallBody_[celli] < 0 || m[celli] <= 0)
            {
                continue;
            }
            const label b = wallBody_[celli];
            // One wall face, or two in a corner cell (decision 0143)
            const bool two = magSqr(wallA2_[celli]) > 0;
            wallPhi2_[celli] = 0;
            for (label piece = 0; piece < (two ? 2 : 1); ++piece)
            {
            const vector A
            (
                !two ? wallA_[celli]
              : piece ? wallA2_[celli]
              : vector(wallA_[celli] - wallA2_[celli])
            );
            const scalar mA = mag(A);
            const scalar share =
                !fs || touches(alpha_[celli], lean_[celli], inLines(celli, A))
              ? 1
              : meetsWall
                (
                    A/mA, Uwall[celli], Swall[celli], zp[celli],
                    alpha_[celli], wallU_[celli],
                    (1 - alpha_[celli])*Vo[celli]/mA, dt
                );
            const vector nA(A/mA);
            const symmTensor sA
            (
                two && dSwall.size() && !sideFace(A)
              ? symmTensor(Swall[celli] - dSwall[celli])
              : Swall[celli]
            );
            // What the material does along the wall while it is not at it
            // (decision 0187), in the body's frame
            const vector vAlong
            (
                share < 1 && alpha_[celli] > alphaEmpty
              ? alongFree(nA, Uwall[celli] - wallU_[celli], sA, zs[celli])
              : vector(Zero)
            );
            if (share <= 0)
            {
                // Material not at the wall (WP 4.3c): the wall face stays
                // with the body, no force; along it the material moves
                // freely. With the body's own speed there, a gap sheared
                // the material as if it stuck to the wall
                const scalar phi = wallU_[celli] & A;
                T[celli] += A*(wallU_[celli] + vAlong);
                wallPhi_[celli] += phi;
                if (piece) wallPhi2_[celli] = phi;
                dV[celli] += phi;
                dVa[celli][faceAxis(inLines(celli, A))] += phi;
                continue;
            }
            vector v, t;
            wallFace
            (
                nA, Uwall[celli] - wallU_[celli], sA,
                zp[celli], zs[celli], bodyMu_[b], v, t, -1, bodyAdhesion(b)
            );
            if (share < 1)
            {
                t *= share;
                v = share*v + (1 - share)*vAlong;
            }
            // A wall the material sticks to (v = 0) holds it
            const bool slides = magSqr(v) > 0;
            v += wallU_[celli];
            force[celli] += t*mA;
            if (partJump && slides)
            {
                // Along a sliding wall: the material's own velocity
                const vector n(A/mA);
                const vector du(Uwall[celli] - v);
                const vector slip(du - (du & n)*n);
                if (jumpMean_)
                {
                    vector& mean =
                        (piece ? wallJump2_() : wallJump_())[celli];
                    // The body turns, or another side of it comes to the
                    // cell: only what lies along the wall as it is now
                    // counts (decision 0212)
                    mean -= (mean & n)*n;
                    T[celli] += A*(v + slip + fastPart
                    (
                        -slip, mean, pressed(n, sA, zs[celli], Zero, 0),
                        dt*mag(U_[celli])*mA/mesh.V()[celli],
                        slippingBeside(celli, mesh.V()[celli]/mA),
                        settlingBeside(celli, mesh.V()[celli]/mA), dt,
                        crossings(zp[celli], mesh.V()[celli]/mA)
                    ));
                }
                else
                {
                    T[celli] += A*(v + (1 - jumpVelocity_)*slip);
                }
            }
            else
            {
                T[celli] += A*v;
                if (jumpMean_)
                {
                    (piece ? wallJump2_() : wallJump_())[celli] = Zero;
                }
            }
            dV[celli] += v & A;
            bodyForce_[b] += t*mA;
            wallForce_[celli] += t*mA;
            if (fs)
            {
                // With void (WP 4.3c, decision 0051) material that pulls
                // away from the wall opens void in the remap: the wall
                // face's volume flux counts in the Lagrangian volume, along
                // the axis of the face's largest component (as a staircase
                // face), and no mass enters
                const scalar phi = v & A;
                wallPhi_[celli] += phi;
                if (piece) wallPhi2_[celli] = phi;
                dVa[celli][faceAxis(inLines(celli, A))] += phi;
                continue;
            }
            // Material that enters through the wall face (where it pulls
            // away from the body: the face is then a free surface, as an
            // open top), counted in the leak report
            const scalar VL = Vo[celli] + dt*dV[celli];
            if (VL > 0)
            {
                bodyMassIn_[b] -= dt*(v & A)*m[celli]/VL;
            }
            }
        }
    }
    // Pore gas: in a partly filled cell its force acts on the material part,
    // alpha
    if (poreP_)
    {
        const vectorField fGas(poreForce());
        forAll(fGas, celli)
        {
            if (m[celli] > 0)
            {
                force[celli] += (fs ? alpha_[celli] : 1)*fGas[celli];
            }
        }
    }

    if (rows)
    {
        dV += dVx;
        phiL_.primitiveFieldRef() += exchangeV_().primitiveField();
        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                phiL_.boundaryFieldRef()[patchi] +=
                    exchangeV_().boundaryField()[patchi];
            }
        }
    }

    // Small cut cells: one cell with the cell they are mixed with for the
    // momentum and the strain (decision 0047); each keeps its own volume
    // change for its density
    scalarField mG(mI), VoG(Vo), dVG(dV), dVxG(dVx);
    tensorField TG(T);
    vectorField dVaG(dVa);
    if (imm)
    {
        if (fs)
        {
            groupSum(mixTo_, dVaG);
        }
        groupSum(mixTo_, force);
        groupSum(mixTo_, mG);
        groupSum(mixTo_, VoG);
        groupSum(mixTo_, dVG);
        if (rows)
        {
            groupSum(mixTo_, dVxG);
        }
        groupSum(mixTo_, TG);
    }
    if (staggered_)
    {
        // volume strain rate, for the next step's bulk viscosity
        forAll(stagDiv_, celli)
        {
            stagDiv_[celli] = Vo[celli] > 0 ? dV[celli]/Vo[celli] : 0;
        }
    }
    if (solveMomentum_ && !staggered_)
    {
        vectorField& U = U_.primitiveFieldRef();
        const bool damp =
            mesh_.time().value() >= dampingStart_ - SMALL
         && mesh_.time().value() < dampingEnd_ - SMALL;
        forAll(U, celli)
        {
            if (imm && cellOpen_[celli] <= 0)
            {
                U[celli] = wallU_[celli];
                continue;
            }
            if (fs && m[celli] <= 0)
            {
                U[celli] = Zero;
                continue;
            }
            U[celli] += dt*(force[celli]/mG[celli] + g);
            if (damping_ > 0 && damp)
            {
                // Fed material moves freely (decision 0172): damped in the
                // air it sank at g/damping and piled up under the inlet, and
                // its heap spread as slowly. A dampingStart in controlDict
                // says when the fill is over: from then on all is damped
                const scalar w =
                    fed_.valid() && dampingStart_ <= 0
                  ? 1 - min(max(fed_()[celli], scalar(0)), scalar(1))
                  : 1;
                U[celli] /= 1 + w*damping_*dt;
            }
        }
    }


    // 5. Rotation and constitutive update --------------------------------------

    symmTensorField& sigma = sigma_.primitiveFieldRef();
    symmTensorField& epsP = epsP_.primitiveFieldRef();
    scalarField& epsPEq = epsPEq_.primitiveFieldRef();
    scalarField& rho = rho_.primitiveFieldRef();
    plasticWork_ = 0;

    // Axes of a partly filled cell open to plastic flow into its void
    // (voidPlasticFlow, decision 0095)
    static const direction diag3[3] =
        {symmTensor::XX, symmTensor::YY, symmTensor::ZZ};
    label nVoidAxes = 0;
    direction voidAxis[3];
    scalar voidDm[3], voidDm0[3], voidDmMax[3];
    scalar voidA = 1, voidMatV = 0;
    scalar matX = 0;    // volume that goes with the exchanged stress / V
    // Angled meshes (WP G.3, decision 0106): in a cell whose mesh lines
    // are square to each other but turned, the void closure works on the
    // normal components along the lines (identity elsewhere: x, y, z)
    bool voidRot = false;
    tensor voidR(tensor::I);

    // Exchange of the stress along the faces (increments from step 0). Before
    // the material law (decision 0210): added after it, a cell that lost its
    // load in this step kept a small pull, which cohesionless material cannot
    // carry and which hung on the last digit of the fill
    if (rows)
    {
        sigma += dSexchange;
    }

    forAll(sigma, celli)
    {
        nVoidAxes = 0;
        if (imm && cellOpen_[celli] <= 0)
        {
            continue;       // covered by a body: ghost values stay
        }
        matX = rows ? dt*dVxG[celli]/VoG[celli] : 0;
        scalar VL = Vo[celli] + dt*dV[celli];
        if (imm && fs && VoG[celli] != Vo[celli])
        {
            // Mixing group with void (WP 4.3c, decision 0051): each member
            // takes the group's volume ratio, so a sliver cell's own
            // volume change cannot clip its material volume; the remap
            // uses the same Lagrangian volume
            VL = Vo[celli]*(VoG[celli] + dt*dVG[celli])/VoG[celli];
        }
        const scalar Vmid =
            imm
          ? VoG[celli] + 0.5*dt*dVG[celli]
          : 0.5*(Vo[celli] + VL);

        // T/V = grad(v) in OpenFOAM order (d_i v_j); L = grad(v)^T
        const tensor L(dt*TG[celli].T()/Vmid);
        symmTensor dEps(symm(L));
        const tensor dW(skew(L));

        // Rule 12: a full cell next to capped faces strains with its own
        // characteristic velocities there, deviatoric part only; the
        // volume stays tied to the geometry (decision 0028)
        symmTensor dDev(Zero);
        if (normalCap_ && (!fs || alpha_[celli] >= alphaFull))
        {
            const symmTensor e(symm(dt*Tn[celli].T()/Vmid));
            const Vector<label>& gD = mesh.geometricD();
            symmTensor Pg(Zero);
            if (gD[0] >= 0) Pg.xx() = 1;
            if (gD[1] >= 0) Pg.yy() = 1;
            if (gD[2] >= 0) Pg.zz() = 1;
            const scalar nD = tr(Pg);
            dDev = e - (tr(e)/nD)*Pg;
        }

        if (fs)
        {
            // Void closure (decision 0021 rule 5), per axis of the
            // Cartesian cell: compression closes the void first; expansion
            // first unloads the material to its tensile strength (zero
            // when cohesionless; no cap for a full cell of a material
            // without a strength limit, decision 0054), the rest
            // opens void. Shear goes to the material. A full cell that
            // opens no void keeps the strain of the full scheme.
            const scalar a = alpha_[celli];
            if (a <= alphaEmpty)
            {
                // Round-off dust keeps its mass (it was dropped before, up
                // to 1e-12 of a cell each time), without volume or stress
                sigma[celli] = Zero;
                alphaL_[celli] = 0;
                continue;
            }
            const bool full = a >= alphaFull;
            const Vector<label>& geomD = mesh.geometricD();
            static const direction diag[3] =
                {symmTensor::XX, symmTensor::YY, symmTensor::ZZ};
            const bool whole = a >= 1;      // no void at all
            bool same = whole;
            bool opens = false;             // a full cell opens void
            scalar matV = a;                // material volume / V
            matV += matX;
            vector rs(Zero), dms(Zero);     // strain of the cell, material
            voidRot = !lineRot_.empty() && lineRot_[celli] != tensor::I;
            if (voidRot)
            {
                voidR = lineRot_[celli];
            }
            symmTensor dE(voidRot ? transform(voidR, dEps) : dEps);
            const symmTensor sF
            (
                voidRot ? transform(voidR, sigma[celli]) : sigma[celli]
            );
            nVoidAxes = 0;
            for (direction d = 0; d < vector::nComponents; ++d)
            {
                if (geomD[d] < 0 && label(d) != wedgeH_)
                {
                    continue;
                }
                // relative to the open volume; small cut cells: their
                // mixing group's (WP 4.3c)
                const scalar r =
                    imm
                  ? dt*dVaG[celli][d]/VoG[celli]
                  : dt*dVa[celli][d]/V[celli];
                // A thin layer follows the cell's strain divided by its fill
                // (decision 0184): its load changes the speed of the faces
                // it touches, and that over the fill is more than a step can
                // follow once the fill is below c dt/h. The layer then lost
                // its load in jumps. There c dt/h takes the fill's place
                const scalar layer =
                    full
                  ? scalar(1)
                  : a
                   /max
                    (
                        a,
                        0.5*dt*aContact[celli][d]/V[celli]
                       *sqrt(M/min(max(m[celli]/(a*Vo[celli]), 0.5*rho0_), 2*rho0_))
                    );
                scalar dm;
                if (r < 0)
                {
                    // compression closes the void first, except that a
                    // material without a strength limit (elastic, J2) still
                    // in tension on this axis takes it first, down to zero
                    // (the mirror of the expansion rule below; else the
                    // tension stays and pulls while the void swallows the
                    // strain, decision 0153). A material with a strength
                    // limit is held at it by its yield surface; there the
                    // rule would only switch on round-off around zero
                    const scalar dmT =
                        whole
                      ? r
                      : tensileStrength_ >= GREAT
                      ? max(r, -a*max(scalar(0), sF.component(diag[d]))/M)
                      : scalar(0);
                    dm = whole ? r : dmT + min(scalar(0), r - dmT + (1 - a));
                }
                else
                {
                    // the material carries tension up to its strength
                    // sT; a full cell of a material without a strength
                    // limit (elastic, J2) never opens void (decision 0054)
                    const scalar sT =
                        tensileStrength_ < GREAT ? tensileStrength_ : 0;
                    const scalar cap =
                        (full && tensileStrength_ >= GREAT)
                      ? GREAT
                      : a*max(scalar(0), sT - sF.component(diag[d]))/M;
                    dm = min(r*layer, cap);
                    opens = opens || dm != r;
                }
                if (dm != r)
                {
                    same = false;
                }
                rs[d] = r;
                dms[d] = dm;
                matV += dm;
            }
            // The axes share one void (decision 0187): each one above closed
            // it as if it were alone. What does not fit in the cell strains
            // the material; the axes give back the void they used in equal
            // proportion. Else a cell squeezed from two sides took in
            // material without feeling it
            {
                scalar used = 0;
                for (direction d = 0; d < vector::nComponents; ++d)
                {
                    if (rs[d] < 0) used += dms[d] - rs[d];
                }
                const scalar over = matV - VL/Vo[celli];
                if (used > 0 && over > 0)
                {
                    const scalar back = min(over/used, scalar(1));
                    for (direction d = 0; d < vector::nComponents; ++d)
                    {
                        if (rs[d] < 0)
                        {
                            const scalar give = back*(dms[d] - rs[d]);
                            dms[d] -= give;
                            matV -= give;
                        }
                    }
                }
            }
            for (direction d = 0; d < vector::nComponents; ++d)
            {
                if (geomD[d] < 0 && label(d) != wedgeH_)
                {
                    continue;
                }
                const scalar r = rs[d], dm = dms[d];
                if (voidPlasticFlow_ && !full)
                {
                    // the material may take more normal strain on this
                    // axis, up to closing the void left after r
                    voidAxis[nVoidAxes] = d;
                    voidDm[nVoidAxes] = dm;
                    voidDm0[nVoidAxes] = dm;
                    voidDmMax[nVoidAxes] = max(dm, r + (1 - a));
                    ++nVoidAxes;
                }
                // A full cell that only closes the rest of its void keeps the
                // strain of the full scheme less what the void takes, so that
                // nothing jumps when the void is gone (decision 0234)
                dE.component(diag[d]) =
                    full && !opens
                  ? dE.component(diag[d]) + (dm - r)
                  : dm/(a + 0.5*dm);
            }
            voidA = a;
            voidMatV = matV - a;
            if (!same)
            {
                dEps = voidRot ? transform(voidR.T(), dE) : dE;
                alphaL_[celli] =
                    min(max(matV*Vo[celli]/VL, scalar(0)), scalar(1));
            }
            else
            {
                alphaL_[celli] = 1;
            }
        }

        dEps += dDev;

        if (dW != tensor::zero)
        {
            const tensor Q(hughesWinget(dW));
            sigma[celli] = transform(Q, sigma[celli]);
            epsP[celli] = transform(Q, epsP[celli]);
        }

        if (dEps != symmTensor::zero || fluidity_.valid())
        {
            const symmTensor epsPStart(epsP[celli]);    // turned, before yield
            constitutiveModel::history hOld, hNew;
            constitutiveModel::toVoigt(epsP[celli], hOld.epsP, 2);
            hOld.epsPEq = epsPEq[celli];
            if (strengthVar_)
            {
                hOld.epsStrength = epsStrength_[celli];
            }
            hOld.pc = pc_.valid() ? pc_()[celli] : 0;

            // WP F.8g: the constitutive update sees sigma + s I with
            // s = lambda P_trial (lambda = min(p/P, 1) of the step start,
            // P_trial the elastic trial mean pressure), so a fully
            // supported cell keeps an elastic, isotropic total stress
            const scalar shift = supportP_
              ? (1 - frictionScale_[celli])
               *max(-tr(sigma[celli])/3 - K*tr(dEps), scalar(0))
              : 0;
            if (shift != 0)
            {
                sigma[celli] += shift*symmTensor::I;
            }

            symmTensor sNew;
            if (fluidity_.valid())
            {
                material_->updateFluidity
                (
                    dEps, dt, fluidity_()[celli], sigma[celli], hOld, sNew,
                    hNew
                );
            }
            else
            {
                material_->update(dEps, dt, sigma[celli], hOld, sNew, hNew);
            }

            // A.4 (decision 0095): a partly filled cell lets the plastic
            // normal strain of its material go into the void (the elastic
            // rules above only see unloading). A few fixed-point passes:
            // each adds the plastic extension of the last trial on the
            // cell's axes, within the void the cell has.
            if (nVoidAxes > 0)
            {
                const symmTensor eOld(constitutiveModel::fromVoigt(hOld.epsP));
                // strain along the turned lines (angled meshes)
                symmTensor dEF(voidRot ? transform(voidR, dEps) : dEps);
                for (label pass = 0; pass < 3; ++pass)
                {
                    symmTensor dPg
                    (
                        constitutiveModel::fromVoigt(hNew.epsP) - eOld
                    );
                    // the history holds 2 x shear: halve it before the
                    // tensor is turned to the cell's lines (decision 0189)
                    dPg.xy() *= 0.5;
                    dPg.yz() *= 0.5;
                    dPg.xz() *= 0.5;
                    const symmTensor dP
                    (
                        voidRot ? transform(voidR, dPg) : dPg
                    );
                    bool changed = false;
                    for (label k = 0; k < nVoidAxes; ++k)
                    {
                        const direction d = voidAxis[k];
                        const scalar ext = dP.component(diag3[d]);
                        if (ext <= 0)
                        {
                            continue;
                        }
                        const scalar dm = min
                        (
                            voidDmMax[k],
                            voidDm[k] + voidA*ext
                        );
                        if (dm > voidDm[k])
                        {
                            voidDm[k] = dm;
                            dEF.component(diag3[d]) = dm/(voidA + 0.5*dm);
                            changed = true;
                        }
                    }
                    if (!changed)
                    {
                        break;
                    }
                    // the axes share the cell's void: the material volume
                    // stays within the Lagrangian cell volume
                    scalar extra = 0, room = VL/Vo[celli] - voidA;
                    for (label k = 0; k < nVoidAxes; ++k)
                    {
                        extra += voidDm[k] - voidDm0[k];
                        room -= voidDm0[k];
                    }
                    if (extra > max(room, scalar(0)))
                    {
                        const scalar f = max(room, scalar(0))/extra;
                        for (label k = 0; k < nVoidAxes; ++k)
                        {
                            voidDm[k] =
                                voidDm0[k] + f*(voidDm[k] - voidDm0[k]);
                            dEF.component(diag3[voidAxis[k]]) =
                                voidDm[k]/(voidA + 0.5*voidDm[k]);
                        }
                    }
                    dEps = voidRot ? transform(voidR.T(), dEF) : dEF;
                    material_->update
                    (
                        dEps, dt, sigma[celli], hOld, sNew, hNew
                    );
                }
                scalar matV = voidA + matX;
                for (label k = 0; k < nVoidAxes; ++k)
                {
                    matV += voidDm[k];
                }
                if (matV != voidA + voidMatV)
                {
                    alphaL_[celli] =
                        min(max(matV*Vo[celli]/VL, scalar(0)), scalar(1));
                }
            }

            sigma[celli] = sNew - shift*symmTensor::I;
            symmTensor e(constitutiveModel::fromVoigt(hNew.epsP));
            e.xy() *= 0.5;
            e.yz() *= 0.5;
            e.xz() *= 0.5;
            epsP[celli] = e;
            epsPEq[celli] = hNew.epsPEq;
            if (plasticWork_.size())
            {
                plasticWork_[celli] = sigma[celli] && (e - epsPStart);
            }
            if (pc_.valid())
            {
                pc_()[celli] = hNew.pc;
            }
        }

        // Rest relaxation (decision 0114): horizontal block of a resting
        // full cell towards K0 times the vertical stress
        if
        (
            restTime_ > 0
         && alpha_[celli] >= alphaFull
         && mag(U_[celli]) < restSpeed_
        )
        {
            const vector n(g_/mag(g_));
            symmTensor& s = sigma[celli];
            const scalar sv = n & (s & n);
            if (sv < 0)
            {
                const symmTensor Ph(symmTensor::I - sqr(n));
                const symmTensor sh(symm(Ph & s & Ph));
                s += min(dt/restTime_, scalar(1))*(restK0_*sv*Ph - sh);
            }
        }

        // 6. Lagrangian density
        rho[celli] = m[celli]/VL;

        // WP F.8f (decision 0133): packing-dependent frictional pressure
        // (Princeton, Breard et al. 2019): the effective mean stress is at
        // most Pc(solid fraction of the filled part); above it the stress
        // is scaled towards the apex (the grains cannot carry it at this
        // packing and the cell compacts)
        const scalar aP = freeSurface_ ? alphaL_[celli] : scalar(1);
        if (princetonFr_ > 0 && aP > 0 && m[celli] > 0)
        {
            const scalar es = m[celli]/(VL*max(aP, SMALL)*princetonRhoS_);
            scalar Pc = 0;
            if (es > princetonMin_)
            {
                const scalar gap = max(princetonMax_ - es, 1e-6);
                Pc = princetonFr_*Foam::pow(es - princetonMin_, princetonR_)
                    /Foam::pow(gap, princetonS_);
            }
            symmTensor& s = sigma[celli];
            const scalar P = -tr(s)/3;
            if (P > Pc)
            {
                s *= (P > 0 ? Pc/P : 0);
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
}


// ************************************************************************* //
