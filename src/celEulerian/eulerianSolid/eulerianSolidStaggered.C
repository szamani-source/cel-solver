/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-22, celFoam 2.4.0 of 2026-12-31

    Staggered Lagrange step (WP SC.3, decision 0156): the step of
    Abaqus/Explicit and LS-DYNA on the fixed mesh.

    Velocities and lumped masses live on the mesh points, one stress per
    cell. Per step:

    1. Node mass m_p = sum over cells of m_c/n_c (n_c points of the cell).
    2. Node force from the stress at the start of the step,
           f_I = -(alpha sigma + q I) . b_I,   b_I = integral of N_I n dA
       over the cell surface (V times the mean gradient operator of
       Flanagan and Belytschko 1981, as hex8Body; exact for any cell with
       flat faces), q the linear and quadratic bulk viscosity from the last
       step's volume strain rate, plus viscous hourglass forces: the part
       of the cell's node velocities that no linear field holds (their
       residual of a least-squares linear fit), times 2 hourglass rho c A.
       For a parallelepiped that is Flanagan-Belytschko's viscous form.
    3. v_p += dt (f_p/m_p + g); wedge, empty and symmetry planes take the
       velocity component across them; a wall takes the component into it
       and, by Coulomb's law on that impulse, tangential velocity up to
       mu times it (penalty-free contact on nodes: the mesh points do not
       move, so there is no gap to penalise).
    4. Each face moves with the area-weighted mean of its points: face
       velocity vS and volume flux phiL. The cell strain sum(Sf vS)/V is
       then the mean-gradient strain of the element, and the volume change
       sum(phiL) its trace. The rest of the Lagrange step (void rules,
       constitutive update, density) and the remap are those of the
       cell-centred scheme.
    5. After the remap the momentum change of each cell goes to its nodes
       in equal shares (cell-centred momentum advection, Amsden et al.
       1980 SALE; Benson 1992 section 3.4).

    Not yet: immersed (STL) walls, surface loads, pore gas, inlets.
\*---------------------------------------------------------------------------*/

#include "eulerianSolid.H"
#include "emptyPolyPatch.H"
#include "wedgePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{

//- Shares of a face's area that belong to its points: integral of the
//  shape function over the face, over the face area. Triangle 1/3 each;
//  quadrilateral bilinear, 2 x 2 Gauss points; others a fan about the centre
static scalarList faceShares(const face& f, const pointField& pts)
{
    const label n = f.size();
    scalarList w(n, Zero);
    if (n == 3)
    {
        w = 1.0/3.0;
        return w;
    }
    if (n == 4)
    {
        const scalar gp = 1/Foam::sqrt(scalar(3));
        scalar A = 0;
        for (label i = 0; i < 2; ++i)
        {
            for (label j = 0; j < 2; ++j)
            {
                const scalar xi = (i ? gp : -gp), eta = (j ? gp : -gp);
                const scalar N[4] =
                {
                    0.25*(1 - xi)*(1 - eta), 0.25*(1 + xi)*(1 - eta),
                    0.25*(1 + xi)*(1 + eta), 0.25*(1 - xi)*(1 + eta)
                };
                const scalar dXi[4] =
                {
                    -0.25*(1 - eta), 0.25*(1 - eta),
                    0.25*(1 + eta), -0.25*(1 + eta)
                };
                const scalar dEta[4] =
                {
                    -0.25*(1 - xi), -0.25*(1 + xi),
                    0.25*(1 + xi), 0.25*(1 - xi)
                };
                vector a(Zero), b(Zero);
                for (label k = 0; k < 4; ++k)
                {
                    a += dXi[k]*pts[f[k]];
                    b += dEta[k]*pts[f[k]];
                }
                const scalar J = mag(a ^ b);
                for (label k = 0; k < 4; ++k)
                {
                    w[k] += N[k]*J;
                }
                A += J;
            }
        }
        forAll(w, k)
        {
            w[k] = A > 0 ? w[k]/A : 0.25;
        }
        return w;
    }
    // fan of triangles about the face centre; the centre's share goes to
    // the points equally
    const point c(f.centre(pts));
    scalar A = 0;
    for (label k = 0; k < n; ++k)
    {
        const label k1 = f.fcIndex(k);
        const scalar a = 0.5*mag((pts[f[k]] - c) ^ (pts[f[k1]] - c));
        w[k] += a/3;
        w[k1] += a/3;
        A += a;
    }
    forAll(w, k)
    {
        w[k] = w[k]/A + 1.0/(3*n);
    }
    return w;
}

} // End namespace Foam


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::eulerianSolid::staggeredSetup()
{
    const fvMesh& mesh = mesh_;
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    const labelListList& cp = mesh.cellPoints();
    const vectorField& Sf = mesh.faceAreas();
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();

    if (immersed_)
    {
        FatalErrorInFunction
            << "lagrangeScheme staggered does not take immersed (STL) walls "
            << "yet (WP SC.3c)" << exit(FatalError);
    }

    stagFaceW_.setSize(faces.size());
    forAll(faces, facei)
    {
        stagFaceW_[facei] = faceShares(faces[facei], pts);
    }

    stagB_.setSize(mesh.nCells());
    forAll(cp, celli)
    {
        stagB_[celli].setSize(cp[celli].size());
        stagB_[celli] = Zero;
    }
    auto addFace = [&](const label celli, const label facei, const scalar sgn)
    {
        const face& f = faces[facei];
        const labelList& c = cp[celli];
        forAll(f, k)
        {
            const label i = c.find(f[k]);
            stagB_[celli][i] += sgn*stagFaceW_[facei][k]*Sf[facei];
        }
    };
    forAll(own, facei)
    {
        addFace(own[facei], facei, 1);
    }
    forAll(nei, facei)
    {
        addFace(nei[facei], facei, -1);
    }

    // Planes the points stay in
    List<DynamicList<vector>> planes(mesh.nPoints());
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    for (const polyPatch& pp : pbm)
    {
        if
        (
            !isA<wedgePolyPatch>(pp) && !isA<emptyPolyPatch>(pp)
         && !isA<symmetryPolyPatch>(pp) && !isA<symmetryPlanePolyPatch>(pp)
        )
        {
            continue;
        }
        forAll(pp, i)
        {
            const vector n(normalised(Sf[pp.start() + i]));
            for (const label p : pp[i])
            {
                bool found = false;
                for (const vector& q : planes[p])
                {
                    if (mag(q & n) > 1 - 1e-8)
                    {
                        found = true;
                        break;
                    }
                }
                if (!found)
                {
                    planes[p].append(n);
                }
            }
        }
    }
    stagProj_.setSize(mesh.nPoints());
    forAll(planes, p)
    {
        const DynamicList<vector>& n = planes[p];
        if (n.empty())
        {
            stagProj_[p] = tensor::I;
        }
        else if (n.size() == 1)
        {
            stagProj_[p] = tensor::I - n[0]*n[0];
        }
        else if (n.size() == 2)
        {
            const vector t(normalised(n[0] ^ n[1]));
            stagProj_[p] = t*t;
        }
        else
        {
            stagProj_[p] = Zero;
        }
    }

    stagDiv_.setSize(mesh.nCells(), Zero);
    stagNWalls_ = -1;
}


void Foam::eulerianSolid::staggeredWalls()
{
    const fvMesh& mesh = mesh_;
    const vectorField& Sf = mesh.faceAreas();
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const label nP = mesh.nPoints();

    stagWallN_.setSize(nP);
    stagWallMu_.setSize(nP);
    forAll(stagWallN_, p)
    {
        stagWallN_[p].clear();
        stagWallMu_[p].clear();
    }
    for (const polyPatch& pp : pbm)
    {
        if (pp.coupled() || !wallFriction_.found(pp.name()))
        {
            continue;
        }
        // sum of the wall faces' area vectors at each point (over
        // processors), in the planes the point stays in
        vectorField nSum(nP, Zero);
        forAll(pp, i)
        {
            for (const label p : pp[i])
            {
                nSum[p] += Sf[pp.start() + i];
            }
        }
        syncTools::syncPointList(mesh, nSum, plusEqOp<vector>(), vector::zero);
        const scalar mu = wallFriction_[pp.name()];
        forAll(nSum, p)
        {
            if (magSqr(nSum[p]) > 0)
            {
                const vector n(stagProj_[p] & nSum[p]);
                if (mag(n) > 1e-6*mag(nSum[p]))
                {
                    stagWallN_[p].append(normalised(n));
                    stagWallMu_[p].append(mu);
                }
            }
        }
    }
    stagNWalls_ = wallFriction_.size();
}


void Foam::eulerianSolid::staggeredNodes
(
    const scalar dt,
    const vector& g,
    const scalarField& m,
    surfaceVectorField& vS
)
{
    const fvMesh& mesh = mesh_;
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    const labelListList& cp = mesh.cellPoints();
    const scalarField& V = mesh.V().field();
    const label nP = mesh.nPoints();
    const bool fs = freeSurface_;
    const scalar M = material_->waveModulus();

    if (stagB_.empty())
    {
        staggeredSetup();
    }
    if (stagNWalls_ != wallFriction_.size())
    {
        staggeredWalls();
    }

    // Node masses
    scalarField mp(nP, Zero);
    forAll(cp, celli)
    {
        if (m[celli] <= 0) continue;
        const scalar w = m[celli]/cp[celli].size();
        for (const label p : cp[celli])
        {
            mp[p] += w;
        }
    }
    syncTools::syncPointList(mesh, mp, plusEqOp<scalar>(), scalar(0));

    if (Up_.size() != nP)
    {
        // First step (and restarts): node velocities from the cells
        vectorField sum(nP, Zero);
        forAll(cp, celli)
        {
            if (m[celli] <= 0) continue;
            const vector w(m[celli]/cp[celli].size()*U_[celli]);
            for (const label p : cp[celli])
            {
                sum[p] += w;
            }
        }
        syncTools::syncPointList(mesh, sum, plusEqOp<vector>(), vector::zero);
        Up_.setSize(nP);
        forAll(Up_, p)
        {
            Up_[p] = mp[p] > 0 ? stagProj_[p] & (sum[p]/mp[p]) : Zero;
        }
    }

    // Node forces
    const scalarField h(cellSize());
    vectorField fp(nP, Zero);
    forAll(cp, celli)
    {
        if (m[celli] <= 0) continue;
        const labelList& c = cp[celli];
        const label n = c.size();
        const scalar a = fs ? alpha_[celli] : scalar(1);
        const scalar rb = m[celli]/V[celli];
        const scalar rm =
            fs ? min(max(rb/max(a, SMALL), 0.5*rho0_), 2*rho0_) : rb;
        const scalar cw = Foam::sqrt(M/rm);

        // stress with the bulk viscosity
        symmTensor s(a*sigma_[celli]);
        const scalar d = stagDiv_[celli];
        scalar q = bulkVisc1_*rb*cw*h[celli]*d;
        if (d < 0)
        {
            q -= rb*sqr(bulkVisc2_*h[celli]*d);
        }
        s += q*symmTensor::I;

        // hourglass velocities: residual of a least-squares linear fit
        vector xb(Zero), vb(Zero);
        for (const label p : c)
        {
            xb += pts[p];
            vb += Up_[p];
        }
        xb /= n;
        vb /= n;
        symmTensor A(Zero);
        tensor B(Zero);
        for (const label p : c)
        {
            const vector dx(pts[p] - xb);
            A += sqr(dx);
            B += (Up_[p] - vb)*dx;
        }
        const tensor L(B & inv(A));
        const scalar khg = 2*hourglass_*rb*cw*V[celli]/h[celli];

        forAll(c, i)
        {
            const label p = c[i];
            const vector dx(pts[p] - xb);
            const vector r(Up_[p] - vb - (L & dx));
            fp[p] -= (s & stagB_[celli][i]) + khg*r;
        }
    }
    syncTools::syncPointList(mesh, fp, plusEqOp<vector>(), vector::zero);

    // Velocities, planes and walls
    const bool damp =
        damping_ > 0 && mesh.time().value() >= dampingStart_ - SMALL
     && mesh.time().value() < dampingEnd_ - SMALL;
    forAll(Up_, p)
    {
        if (mp[p] <= 0)
        {
            Up_[p] = Zero;
            continue;
        }
        vector v(Up_[p] + dt*(fp[p]/mp[p] + g));
        if (damp)
        {
            v /= 1 + damping_*dt;
        }
        v = stagProj_[p] & v;
        forAll(stagWallN_[p], k)
        {
            const vector& n = stagWallN_[p][k];
            const scalar vn = v & n;
            if (vn > 0)
            {
                v -= vn*n;
                const vector vt(v - (v & n)*n);
                const scalar st = mag(vt);
                if (st > 0)
                {
                    v -= min(scalar(1), stagWallMu_[p][k]*vn/st)*vt;
                }
            }
        }
        Up_[p] = v;
    }
    // one value on every processor that holds the point
    syncTools::syncPointList
    (
        mesh, Up_, maxMagSqrEqOp<vector>(), vector::zero
    );

    // Face velocities and volume fluxes
    const surfaceVectorField& Sf = mesh.Sf();
    auto faceVel = [&](const label facei)
    {
        const face& f = faces[facei];
        vector v(Zero);
        forAll(f, k)
        {
            v += stagFaceW_[facei][k]*Up_[f[k]];
        }
        return v;
    };
    forAll(vS, facei)
    {
        vS[facei] = faceVel(facei);
        phiL_[facei] = vS[facei] & Sf[facei];
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        vectorField& pv = vS.boundaryFieldRef()[patchi];
        scalarField& pphi = phiL_.boundaryFieldRef()[patchi];
        const vectorField& pS = Sf.boundaryField()[patchi];
        forAll(pv, i)
        {
            pv[i] = faceVel(p.start() + i);
            pphi[i] = pv[i] & pS[i];
        }
    }

    // Cell velocities (output, remap) and the momentum before the remap
    vectorField& U = U_.primitiveFieldRef();
    stagM0_ = m;
    stagMom0_.setSize(mesh.nCells());
    forAll(cp, celli)
    {
        vector v(Zero);
        if (m[celli] > 0)
        {
            for (const label p : cp[celli])
            {
                v += Up_[p];
            }
            v /= cp[celli].size();
        }
        U[celli] = v;
        stagMom0_[celli] = m[celli]*v;
    }
}


void Foam::eulerianSolid::staggeredRemap()
{
    const fvMesh& mesh = mesh_;
    const labelListList& cp = mesh.cellPoints();
    const label nP = mesh.nPoints();
    if (Up_.size() != nP || stagM0_.size() != mesh.nCells())
    {
        return;
    }
    const scalarField mNew(rho_.primitiveField()*mesh.V().field());
    const vectorField& U = U_.primitiveField();

    scalarField mp0(nP, Zero), mp1(nP, Zero);
    vectorField dP(nP, Zero);
    forAll(cp, celli)
    {
        const scalar w = scalar(1)/cp[celli].size();
        const vector d(w*(mNew[celli]*U[celli] - stagMom0_[celli]));
        for (const label p : cp[celli])
        {
            mp0[p] += w*stagM0_[celli];
            mp1[p] += w*mNew[celli];
            dP[p] += d;
        }
    }
    syncTools::syncPointList(mesh, mp0, plusEqOp<scalar>(), scalar(0));
    syncTools::syncPointList(mesh, mp1, plusEqOp<scalar>(), scalar(0));
    syncTools::syncPointList(mesh, dP, plusEqOp<vector>(), vector::zero);
    forAll(Up_, p)
    {
        Up_[p] =
            mp1[p] > 0
          ? stagProj_[p] & ((mp0[p]*Up_[p] + dP[p])/mp1[p])
          : Zero;
    }
    syncTools::syncPointList
    (
        mesh, Up_, maxMagSqrEqOp<vector>(), vector::zero
    );
}


// ************************************************************************* //
