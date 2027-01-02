/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-18, celFoam 2.4.0 of 2026-12-31

    setImmersedWalls (WP 4.3a): see immersedWalls.H
\*---------------------------------------------------------------------------*/

#include "immersedWalls.H"

void Foam::setImmersedWalls
(
    eulerianSolid& solid,
    bodyCells& cells,
    const rigidBodies& bodies
)
{
    cells.update();
    wordList names(bodies.size());
    scalarList friction(bodies.size());
    forAll(bodies, b)
    {
        names[b] = bodies[b].name();
        friction[b] = bodies[b].friction();
    }
    solid.setWallDirections
    (
        cells.wallDir1(), cells.wallDir2(), cells.wallSep()
    );
    solid.setImmersedWalls
    (
        cells.alphaBody(),
        cells.faceOpen(),
        cells.wallVelocity(),
        cells.cellBody(),
        names,
        friction
    );
    solid.setMovingWalls(anyMoving(bodies));
    scalarList adhesion(bodies.size());
    forAll(bodies, b)
    {
        adhesion[b] = bodies[b].adhesion();
    }
    solid.setBodyAdhesion(adhesion);
}


bool Foam::anyMoving(const rigidBodies& bodies)
{
    forAll(bodies, b)
    {
        if (bodies[b].moving())
        {
            return true;
        }
    }
    return false;
}


void Foam::moveImmersedWalls
(
    eulerianSolid& solid,
    bodyCells& cells,
    const rigidBodies& bodies
)
{
    if (!solid.movingWalls())
    {
        return;
    }
    cells.update();
    solid.setWallDirections
    (
        cells.wallDir1(), cells.wallDir2(), cells.wallSep()
    );
    solid.moveImmersedWalls
    (
        cells.alphaBody(),
        cells.faceOpen(),
        cells.wallVelocity(),
        cells.cellBody()
    );
}


void Foam::moveBodies(const eulerianSolid& solid, rigidBodies& bodies)
{
    const scalar t = solid.mesh().time().value();
    const label nCoupled = solid.bodyNames().size();
    List<vector> F(bodies.size(), Zero);
    List<vector> M(bodies.size(), Zero);
    scalarList dt(bodies.size(), 0);
    forAll(bodies, b)
    {
        const rigidBody& body = bodies[b];
        if (!body.free())
        {
            continue;
        }
        // Force and moment of the material on the body: minus those of the
        // body on the material, at the pose of the Lagrange step
        if (b < nCoupled)
        {
            F[b] = -solid.bodyForce(b);
            M[b] = -solid.bodyMoment(b, body.centre());
        }
        F[b] += body.mass()*solid.gravityAt(t) + body.force(t);
        dt[b] = t - body.time();
    }
    bodies.move();
    forAll(bodies, b)
    {
        bodies[b].accelerate(F[b], M[b], dt[b]);
    }

    // Deformable bodies (WP 5.3, decision 0072): the force of the material
    // on each wall cell to the nodes of the nearest element face, summed
    // over processors, then the elements stepped to t. Each cell's force
    // is spread over four points of its wall face (decision 0073)
    const vectorField& wf = solid.wallForce();
    const vectorField& wA = solid.wallArea();
    const labelList& wb = solid.wallBody();
    const vectorField& C = solid.mesh().C().primitiveField();
    forAll(bodies, b)
    {
        rigidBody& body = bodies[b];
        if (!body.deformable())
        {
            continue;
        }
        if (b < nCoupled && wf.size() == wb.size())
        {
            forAll(wf, celli)
            {
                if
                (
                    wb[celli] != b
                 || magSqr(wf[celli]) == 0
                 || magSqr(wA[celli]) == 0
                )
                {
                    continue;
                }
                const vector n(normalised(wA[celli]));
                const vector span
                (
                    treeBoundBox
                    (
                        solid.mesh().points(),
                        solid.mesh().cellPoints()[celli]
                    ).span()
                );
                for
                (
                    const point& p
                  : rigidBody::faceSamples(C[celli], span, n)
                )
                {
                    body.addSurfaceForce(p, -0.25*wf[celli]);
                }
            }
        }
        Pstream::listCombineReduce(body.nodeForce(), plusEqOp<vector>());
        // The coming step taken as long as this one
        const scalar dtStep = t - body.time();
        body.advance(t, dtStep, solid.gravityAt(t));
    }
}
