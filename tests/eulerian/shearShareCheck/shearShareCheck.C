/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31

Application
    celShearShareCheck

Description
    The share of a shear jump that a face may take (decision 0225): against
    its definition, and where the shear of the face is next to nothing; and
    that rounding does not decide about a share (decision 0230). Runs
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

    // 3. The share found step by step (normal jump, and shear in 3D), along
    // lines through a yield function of a circle, R(x) + a + b x:
    // against 60 halvings, and with few calls
    label calls = 0, most = 0, n = 0;
    scalar wrong = 0;
    for (label i = 0; i < 100000; ++i)
    {
        const scalar c0 = 2*rnd.sample01<scalar>() - 1, c1 = 2*rnd.sample01<scalar>() - 1;
        const scalar tt = rnd.sample01<scalar>(), b = rnd.sample01<scalar>() - 0.5;
        // at yield without the jump (every third), beyond it, or below
        const scalar off = i % 3 ? 0.5*rnd.sample01<scalar>() - 0.25 : 0;
        const scalar a = off - Foam::sqrt(sqr(c0) + sqr(tt));
        label used = 0;
        auto f = [&](const scalar x)
        {
            ++used;
            return Foam::sqrt(sqr(c0 + c1*x) + sqr(tt)) + a + b*x;
        };
        const scalar f0 = f(0), f1 = f(1), lim = max(f0, scalar(0));
        if (f1 <= lim) continue;
        used = 0;
        const scalar x = eulerianDetail::largestShare(f, f0, f1, lim);
        calls += used;
        most = max(most, used);
        ++n;
        scalar lo = 0, hi = 1;
        for (label k = 0; k < 60; ++k)
        {
            const scalar mid = 0.5*(lo + hi);
            (f(mid) <= lim ? lo : hi) = mid;
        }
        // in terms of the stress: a flat f leaves the share itself open
        wrong = max(wrong, mag(f(x) - f(lo)));
    }
    Info<< n << " faces: " << scalar(calls)/n << " calls on average, at most " << most
        << ", yield function off by " << wrong << endl;
    check("the share found step by step is that of 60 halvings", wrong < 1e-12);
    check("in fewer calls than the 20 halvings before", calls < 10*n && most < 50);

    // 4. A face that with its whole jump lies on the limit: whether the last
    // digit of the stress is over it must not matter
    scalar lost = 0;
    for (label i = 0; i < 1000; ++i)
    {
        const scalar slope = 0.01 + rnd.sample01<scalar>();
        auto over = [&](const scalar x) { return slope*(x - 1) + 1e-16; };
        lost = max(lost, 1 - eulerianDetail::largestShare(over, over(0), over(1), 0));
    }
    Info<< "part of the jump lost for the last digit " << lost << endl;
    check("the last digit of the stress costs no part of the jump", lost < 1e-13);

    Info<< (nBad ? "SOME CHECKS FAIL" : "ALL PASS") << endl;
    return nBad ? 1 : 0;
}
