/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31

Application
    celShearShareCheck

Description
    The share of a shear jump that a face may take (decision 0225): against
    its definition, and where the shear of the face is next to nothing. Runs
    with the trap of OpenFOAM for divisions by zero, as the solver does.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "shearShare.H"
#include "Random.H"
#include "vector.H"

using namespace Foam;
using eulerianDetail::shearShare;

int main(int argc, char *argv[])
{
    argList::noCheckProcessorDirectories();
    argList args(argc, argv);
    label nBad = 0;
    auto check = [&](const word& name, const bool ok)
    {
        Info<< (ok ? "PASS " : "FAIL ") << name << endl;
        if (!ok) ++nBad;
    };

    // 1. The largest share in [0, 1] that keeps |tb + x tj|^2 <= |tb|^2 + d2
    Random rnd(1);
    scalar over = 0, left = 0;
    for (label i = 0; i < 100000; ++i)
    {
        const vector tb(Foam::exp(scalar(14*rnd.sample01<scalar>()))*(2*rnd.sample01<vector>() - vector::one));
        const vector tj(Foam::exp(scalar(14*rnd.sample01<scalar>()))*(2*rnd.sample01<vector>() - vector::one));
        const scalar d2 = i % 3 ? magSqr(tb)*rnd.sample01<scalar>() : 0;
        const scalar limit = magSqr(tb) + d2;
        const scalar x = shearShare(tb & tj, magSqr(tj), d2);
        const scalar scale = limit + magSqr(tj);
        over = max(over, (magSqr(tb + x*tj) - limit)/scale);
        // a little more of the jump must break the limit, unless all is taken
        if (x < 1)
        {
            left = max(left, (limit - magSqr(tb + (x + 1e-6)*tj))/scale);
        }
    }
    Info<< "over the limit " << over << ", room left " << left << endl;
    check("the share is the largest that keeps the limit", over < 1e-12 && left < 1e-12);

    // 2. A face that yields and hardly carries shear: nothing of the jump fits
    for (const scalar tb : {1e-3, 1e-160, 1e-300, 1e-310, 1e-320, 4.94065645841247e-324})
    {
        const scalar x = shearShare(tb*10, 100, 0);
        Info<< "shear " << tb << " Pa: share " << x << endl;
        check("nothing of a jump that adds to the shear", x == 0);
    }
    check("no shear at all: the whole rule gives zero", shearShare(0, 100, 0) == 0);
    check("a jump against the shear is taken twice over at most", mag(shearShare(-20, 100, 0) - 0.4) < 1e-15);
    check("room for the whole jump", shearShare(0, 1, 4) == 1);

    Info<< (nBad ? "SOME CHECKS FAIL" : "ALL PASS") << endl;
    return nBad ? 1 : 0;
}
