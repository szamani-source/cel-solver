/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-22, celFoam 2.4.0 of 2026-12-31

    eulerianSolid: straight-line stress (materialProperties wallLines;
    decision 0167) and velocity (linearWalls; decision 0158) in the cells at
    walls.

    A wall cell whose neighbour across the wall is missing (mesh-patch wall)
    or covered (immersed wall) has a one-sided reconstruction. Taking the
    cell value for the missing side makes the cell first order there: material
    that slides along an inclined or curved wall then gets a false shear and,
    on cells whose lines are not square, a false compression. Here the missing
    values lie on the straight line through the open neighbours, which is
    exact for a linear field and any wall direction:

    - covered cells hold the line of their open neighbour (fillCovered);
    - the members of a mixing group hold the line of the group about its mean
      (mixSmallCells; mass, momentum and mass-weighted stress unchanged);
    - the immersed wall face sees the line at its own centre (wallOffset);
    - a face cut by the wall moves with the velocity at the centre of its open
      part (openFaceVelocities).

    wallLines (the default with the second-order step, decision 0203) does this for the
    stress only; every velocity stays as without lines. linearWalls adds the
    velocity lines and the last point.
\*---------------------------------------------------------------------------*/

#include "eulerianSolid.H"
#include "calculatedFvPatchFields.H"
#include "wedgeFvPatch.H"

// * * * * * * * * * * * * * * * Local Helpers * * * * * * * * * * * * * * //

namespace Foam
{
namespace wallLines
{

// Material content below which a cell takes no part in a line
static const scalar minAlpha = 0.5;

template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>> exchanged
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


//- Direction t in the face with normal n that points to the wall with area
//  vector A, and half the face's width along it. False if the wall is
//  parallel to the face.
bool towardsWall
(
    const fvMesh& mesh,
    const label facei,
    const vector& A,
    vector& t,
    scalar& half
)
{
    const vector& S = mesh.faceAreas()[facei];
    const vector n(S/mag(S));
    t = A - (A & n)*n;
    if (mag(A) <= 0 || mag(t) < 1e-3*mag(A))
    {
        return false;
    }
    t /= mag(t);
    half = 0;
    for (const label p : mesh.faces()[facei])
    {
        half = max(half, (mesh.points()[p] - mesh.faceCentres()[facei]) & t);
    }
    return true;
}

} // End namespace wallLines
} // End namespace Foam


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::eulerianSolid::wallLineCells(boolList& use) const
{
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    use.setSize(mesh_.nCells());
    use = false;
    forAll(use, celli)
    {
        if (cellOpen_[celli] <= 0) continue;
        if (cellOpen_[celli] < 1 || wallBody_[celli] >= 0) use[celli] = true;
        if (mixTo_[celli] >= 0) use[celli] = use[mixTo_[celli]] = true;
    }
    // ... and the open cells beside a covered one or at a cut face
    const surfaceScalarField& fo = faceOpen_();
    forAll(own, facei)
    {
        if (fo[facei] < 1)
        {
            for (const label c : {own[facei], nei[facei]})
            {
                if (cellOpen_[c] > 0) use[c] = true;
            }
        }
    }
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];
        if (!p.coupled()) continue;
        const labelUList& fc = p.faceCells();
        forAll(fc, i)
        {
            if (fo.boundaryField()[patchi][i] < 1 && cellOpen_[fc[i]] > 0)
            {
                use[fc[i]] = true;
            }
        }
    }
    if (freeSurface_)
    {
        forAll(use, celli)
        {
            if (alpha_[celli] < wallLines::minAlpha) use[celli] = false;
        }
    }
}


void Foam::eulerianSolid::wallGradients
(
    const boolList& use,
    const labelUList& group,
    const vectorField& x0,
    const vectorField& xq,
    const List<const vectorField*>& q,
    const List<const vectorField*>& q0,
    List<tensorField>& G,
    boolList& ok
) const
{
    const fvMesh& mesh = mesh_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const label nCells = mesh.nCells();
    const label nq = q.size();

    symmTensorField M(nCells, Zero);
    G.setSize(nq);
    for (tensorField& Gk : G)
    {
        Gk.setSize(nCells);
        Gk = Zero;
    }
    ok.setSize(nCells);
    ok = false;

    // In-plane mask: no gradient along an empty or a wedge direction
    vector mask(vector::one);
    for (direction d = 0; d < vector::nComponents; ++d)
    {
        if (mesh.geometricD()[d] < 0) mask[d] = 0;
    }
    if (wedge_) mask[wedgeH_] = 0;

    // Neighbour value qn at offset d from x0 of row c
    auto add = [&](const label c, const vector& dIn, const label k,
        const vector& qn)
    {
        const vector d(cmptMultiply(mask, dIn));
        G[k][c] += d*(qn - (*q0[k])[c])/magSqr(d);
    };
    auto addM = [&](const label c, const vector& dIn)
    {
        const vector d(cmptMultiply(mask, dIn));
        M[c] += sqr(d)/magSqr(d);
    };
    auto filled = [&](const label c)
    {
        return
            cellOpen_[c] > 0
         && (!freeSurface_ || alpha_[c] >= wallLines::minAlpha);
    };

    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        const label gP = group[P];
        const label gN = group[N];
        if (gP == gN || !filled(P) || !filled(N)) continue;
        if (use[gP])
        {
            const vector d(xq[N] - x0[gP]);
            addM(gP, d);
            for (label k = 0; k < nq; ++k) add(gP, d, k, (*q[k])[N]);
        }
        if (use[gN])
        {
            const vector d(xq[P] - x0[gN]);
            addM(gN, d);
            for (label k = 0; k < nq; ++k) add(gN, d, k, (*q[k])[P]);
        }
    }

    // Across processor (and cyclic) patches
    bool coupled = false;
    forAll(mesh.boundary(), patchi)
    {
        coupled = coupled || mesh.boundary()[patchi].coupled();
    }
    if (returnReduceOr(coupled))
    {
        scalarField f(nCells);
        forAll(f, c)
        {
            f[c] = filled(c) ? 1 : 0;
        }
        const tmp<volScalarField> tf(wallLines::exchanged(mesh, "f", f));
        // Where the neighbour's values hold, from its cell centre
        const vectorField xs(xq - C);
        const tmp<volVectorField> tx(wallLines::exchanged(mesh, "x", xs));
        PtrList<volVectorField> tq(nq);
        for (label k = 0; k < nq; ++k)
        {
            tq.set(k, wallLines::exchanged(mesh, "q", *q[k]).ptr());
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            if (!p.coupled()) continue;
            const labelUList& fc = p.faceCells();
            const vectorField pd
            (
                p.delta()
              + tx().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField fn
            (
                tf().boundaryField()[patchi].patchNeighbourField()
            );
            forAll(fc, i)
            {
                const label c = group[fc[i]];
                if (!use[c] || !filled(fc[i]) || fn[i] < 0.5) continue;
                addM(c, C[fc[i]] + pd[i] - x0[c]);
            }
            for (label k = 0; k < nq; ++k)
            {
                const vectorField qn
                (
                    tq[k].boundaryField()[patchi].patchNeighbourField()
                );
                forAll(fc, i)
                {
                    const label c = group[fc[i]];
                    if (!use[c] || !filled(fc[i]) || fn[i] < 0.5) continue;
                    add(c, C[fc[i]] + pd[i] - x0[c], k, qn[i]);
                }
            }
        }
    }

    const symmTensor off
    (
        1 - mask.x(), 0, 0, 1 - mask.y(), 0, 1 - mask.z()
    );
    forAll(M, c)
    {
        const scalar a = tr(M[c]);
        if (!use[c] || group[c] != c || a <= 0) continue;
        const symmTensor Mc(M[c] + 0.5*a*off);
        // The neighbours must span the plane (or space)
        if (det(Mc) < 0.005*pow3(a)) continue;
        const symmTensor Mi(inv(Mc));
        for (tensorField& Gk : G)
        {
            Gk[c] = Mi & Gk[c];
        }
        ok[c] = true;
    }
    for (tensorField& Gk : G)
    {
        forAll(Gk, c)
        {
            if (!ok[c]) Gk[c] = Zero;
        }
    }
}


void Foam::eulerianSolid::splitStress
(
    const symmTensorField& s,
    vectorField& a,
    vectorField& b
)
{
    a.setSize(s.size());
    b.setSize(s.size());
    forAll(s, i)
    {
        a[i] = vector(s[i].xx(), s[i].xy(), s[i].xz());
        b[i] = vector(s[i].yy(), s[i].yz(), s[i].zz());
    }
}


void Foam::eulerianSolid::updateWallLines()
{
    boolList use;
    wallLineCells(use);
    const vectorField& U = U_.primitiveField();
    vectorField sa, sb;
    splitStress(sigma_.primitiveField(), sa, sb);
    const List<const vectorField*> q({&U, &sa, &sb});
    wallGradients
    (
        use, identity(mesh_.nCells()), mesh_.C().primitiveField(),
        mesh_.C().primitiveField(), q, q, lineG_, lineOk_
    );
}


Foam::symmTensor Foam::eulerianSolid::lineStress
(
    const label k,
    const vector& d
) const
{
    const vector a(d & lineG_[1][k]);
    const vector b(d & lineG_[2][k]);
    return symmTensor(a.x(), a.y(), a.z(), b.x(), b.y(), b.z());
}


void Foam::eulerianSolid::lineGroups()
{
    const vectorField& C = mesh_.C().primitiveField();
    const scalarField& V = mesh_.V().field();
    vectorField& U = U_.primitiveFieldRef();
    symmTensorField& sigma = sigma_.primitiveFieldRef();
    const label nCells = mesh_.nCells();

    // Mean position, velocity and stress of each group, by mass
    labelList group(identity(nCells));
    boolList use(nCells, false);
    forAll(mixTo_, c)
    {
        const label t = mixTo_[c];
        if (t >= 0)
        {
            group[c] = t;
            use[t] = true;
        }
    }
    scalarField gm(nCells, Zero);
    vectorField gx(nCells, Zero), gu(nCells, Zero);
    symmTensorField gs(nCells, Zero);
    forAll(group, c)
    {
        const label t = group[c];
        if (!use[t]) continue;
        const scalar mk = rho_[c]*cellOpen_[c]*V[c];
        gm[t] += mk;
        gx[t] += mk*C[c];
        gu[t] += mk*U[c];
        gs[t] += mk*sigma[c];
    }
    forAll(use, t)
    {
        if (!use[t]) continue;
        if (gm[t] <= 0 || (freeSurface_ && alpha_[t] < wallLines::minAlpha))
        {
            use[t] = false;
            continue;
        }
        gx[t] /= gm[t];
        gu[t] /= gm[t];
        gs[t] /= gm[t];
    }

    // The mixing left every member with the value of its group, which holds
    // at the mean position of the group and not at the member's centre. At
    // the member's centre the groups above and below would read as a zero
    // slope across the wall column and flatten the line (decision 0167)
    vectorField xq(C);
    vectorField Uq(U);
    symmTensorField sq(sigma);
    forAll(group, c)
    {
        const label t = group[c];
        if (use[t])
        {
            xq[c] = gx[t];
            Uq[c] = gu[t];
            sq[c] = gs[t];
        }
    }
    vectorField sa, sb, ga, gb;
    splitStress(sq, sa, sb);
    splitStress(gs, ga, gb);
    List<tensorField> G;
    boolList ok;
    wallGradients
    (
        use, group, gx, xq, List<const vectorField*>({&Uq, &sa, &sb}),
        List<const vectorField*>({&gu, &ga, &gb}), G, ok
    );
    // Limit the lines (decision 0167): the slope of a group is the
    // difference to the cells beside it. Where the next slope inward has the
    // other sign the columns zigzag, and the line would carry the zigzag on
    // to the wall, enlarged. Per stress component no slope there, elsewhere
    // at most twice the next one
    symmTensorField phi(nCells, symmTensor(1, 1, 1, 1, 1, 1));
    {
        const cellList& cells = mesh_.cells();
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        vectorField D(nCells, Zero);
        forAll(group, c)
        {
            const label t = group[c];
            if (use[t] && c != t) D[t] += V[c]*cellOpen_[c]*(C[c] - C[t]);
        }
        // Open neighbour of cell k opposite to the direction e, outside
        // the group t (-1: none on this processor)
        auto inward = [&](const label k, const vector& e, const label t)
        {
            label best = -1;
            scalar c0 = 0.9;
            for (const label facei : cells[k])
            {
                if (!mesh_.isInternalFace(facei)) continue;
                const label nb = own[facei] == k ? nei[facei] : own[facei];
                if (cellOpen_[nb] <= coveredOpen || group[nb] == t) continue;
                const vector d(C[k] - C[nb]);
                const scalar ce = (d & e)/mag(d);
                if (ce > c0)
                {
                    c0 = ce;
                    best = nb;
                }
            }
            return best;
        };
        forAll(use, t)
        {
            if (!use[t] || !ok[t] || magSqr(D[t]) <= 0) continue;
            const vector e(D[t]/mag(D[t]));
            const label j = inward(t, e, t);
            const label jj = j < 0 ? -1 : inward(j, e, t);
            if (jj < 0) continue;
            const scalar d1 = (gx[t] - xq[j]) & e;
            const scalar d2 = (xq[j] - xq[jj]) & e;
            if (d1 <= 0 || d2 <= 0) continue;
            for (direction k = 0; k < symmTensor::nComponents; ++k)
            {
                const scalar g1 = (gs[t][k] - sq[j][k])/d1;
                const scalar g2 = (sq[j][k] - sq[jj][k])/d2;
                phi[t][k] =
                    g1*g2 <= 0 ? 0 : min(scalar(1), 2*mag(g2)/mag(g1));
            }
        }
    }
    // The line, and with it the density: each member is as dense as its
    // pressure on the line says (decision 0211). The mass of the group stays,
    // and so do its momentum and mass-weighted stress: the dense end counts
    // more, which the shifts guNew and gsNew take off again
    symmTensorField line(nCells, Zero);
    scalarField gmNew(nCells, Zero);
    vectorField guNew(nCells, Zero);
    symmTensorField gsNew(nCells, Zero);
    const scalar Kb =
        material_->waveModulus() - 4.0*material_->shearModulus()/3.0;
    scalarField dense(nCells, scalar(1));
    forAll(group, c)
    {
        const label t = group[c];
        if (!ok[t] || rho_[c] <= 0) continue;
        const vector d(C[c] - gx[t]);
        const vector a(d & G[1][t]);
        const vector b(d & G[2][t]);
        line[c] = cmptMultiply
        (
            phi[t], symmTensor(a.x(), a.y(), a.z(), b.x(), b.y(), b.z())
        );
        const scalar mk = rho_[c]*cellOpen_[c]*V[c];
        dense[c] = Foam::exp(-tr(line[c])/(3*Kb));
        gmNew[t] += mk*dense[c];
        guNew[t] += mk*dense[c]*(d & G[0][t]);
        gsNew[t] += mk*dense[c]*line[c];
    }
    scalarField& rho = rho_.primitiveFieldRef();
    forAll(group, c)
    {
        const label t = group[c];
        if (!ok[t] || rho_[c] <= 0) continue;
        // The members keep one common velocity except with linearWalls: a
        // velocity line across the pair unloads the wall cells of a
        // sliding flow, as it does in full wall cells (decision 0167)
        if (linearWalls_)
        {
            U[c] =
                gu[t] + ((C[c] - gx[t]) & G[0][t]) - guNew[t]/gmNew[t];
        }
        sigma[c] = gs[t] + line[c] - gsNew[t]/gmNew[t];
        rho[c] *= dense[c]*gm[t]/gmNew[t];
    }
}


Foam::vector Foam::eulerianSolid::wallOffset(const label k) const
{
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vector& Ck = mesh_.C()[k];
    const vector& A = wallA_[k];
    const vector n(A/mag(A));

    // The centre of the wall lies midway between the ends of the open parts
    // of the faces it cuts
    vector x(Zero);
    label nCut = 0;
    scalar hw = 0;
    vector e(n);
    scalar best = 0;
    for (const label facei : mesh_.cells()[k])
    {
        hw = max(hw, (mesh_.faceCentres()[facei] - Ck) & n);
        scalar fo = 1;
        if (mesh_.isInternalFace(facei))
        {
            fo = faceOpen_()[facei];
            const label nb = own[facei] == k ? nei[facei] : own[facei];
            const vector d(Ck - mesh_.C()[nb]);
            const scalar c = (d & n)/mag(d);
            if (cellOpen_[nb] > 0 && c > best)
            {
                best = c;
                e = d/mag(d);
            }
        }
        else
        {
            const label patchi = mesh_.boundaryMesh().whichPatch(facei);
            if (!mesh_.boundary()[patchi].coupled()) continue;
            fo = faceOpen_().boundaryField()[patchi]
                [facei - mesh_.boundaryMesh()[patchi].start()];
        }
        vector t;
        scalar half;
        if
        (
            fo > 0 && fo < 1
         && wallLines::towardsWall(mesh_, facei, A, t, half)
        )
        {
            x += mesh_.faceCentres()[facei] + (2*fo - 1)*half*t;
            ++nCut;
        }
    }
    vector d;
    if (nCut >= 2)
    {
        d = x/scalar(nCut) - Ck;
    }
    else
    {
        // Cut elsewhere: along the mesh line that runs into the wall, by
        // the open fraction of the cell
        d = e*(hw*(2*cellOpen_[k] - 1)/max(e & n, scalar(0.3)));
    }
    if (wedge_) d[wedgeH_] = 0;
    return d;
}


void Foam::eulerianSolid::openFaceVelocities(surfaceVectorField& vS)
{
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceScalarField& fo = faceOpen_();

    // The sum of the wall vectors of the two cells, the mean of their lines
    auto shift = [&]
    (
        const label facei, const scalar f, const vector& A,
        const tensor& G
    ) -> vector
    {
        vector t;
        scalar half;
        if (!wallLines::towardsWall(mesh_, facei, A, t, half))
        {
            return Zero;
        }
        return (-(1 - f)*half*t) & G;
    };
    auto full = [&](const scalar a)
    {
        return !freeSurface_ || a >= 0.99;
    };

    forAll(own, facei)
    {
        const label P = own[facei];
        const label N = nei[facei];
        if (fo[facei] <= 0 || fo[facei] >= 1) continue;
        if (!full(alpha_[P]) || !full(alpha_[N])) continue;
        const scalar n = scalar(lineOk_[P]) + scalar(lineOk_[N]);
        if (n < 0.5) continue;
        vS[facei] += shift
        (
            facei, fo[facei], wallA_[P] + wallA_[N],
            (lineG_[0][P] + lineG_[0][N])/n
        );
        phiL_[facei] = vS[facei] & mesh_.Sf()[facei];
    }

    bool coupled = false;
    forAll(mesh_.boundary(), patchi)
    {
        coupled = coupled || mesh_.boundary()[patchi].coupled();
    }
    if (!returnReduceOr(coupled))
    {
        return;
    }
    scalarField w(mesh_.nCells());
    forAll(w, c)
    {
        w[c] = lineOk_[c] ? 1 : 0;
    }
    const auto tG(wallLines::exchanged(mesh_, "G", lineG_[0]));
    const auto tA(wallLines::exchanged(mesh_, "A", wallA_));
    const auto tw(wallLines::exchanged(mesh_, "w", w));
    const auto ta
    (
        wallLines::exchanged<scalar>(mesh_, "a", alpha_.primitiveField())
    );
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];
        if (!p.coupled()) continue;
        const labelUList& fc = p.faceCells();
        const tensorField Gn(tG().boundaryField()[patchi].patchNeighbourField());
        const vectorField An(tA().boundaryField()[patchi].patchNeighbourField());
        const scalarField wn(tw().boundaryField()[patchi].patchNeighbourField());
        const scalarField an(ta().boundaryField()[patchi].patchNeighbourField());
        const scalarField& pfo = fo.boundaryField()[patchi];
        vectorField& pvS = vS.boundaryFieldRef()[patchi];
        scalarField& pphi = phiL_.boundaryFieldRef()[patchi];
        forAll(fc, i)
        {
            const label P = fc[i];
            const scalar n = w[P] + wn[i];
            if (pfo[i] <= 0 || pfo[i] >= 1 || n < 0.5) continue;
            if (!full(alpha_[P]) || !full(an[i])) continue;
            pvS[i] += shift
            (
                p.start() + i, pfo[i], wallA_[P] + An[i],
                (lineG_[0][P] + Gn[i])/n
            );
            pphi[i] = pvS[i] & p.Sf()[i];
        }
    }
}


// ************************************************************************* //
