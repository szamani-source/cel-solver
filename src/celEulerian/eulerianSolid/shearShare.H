/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31

    Share of a jump that a face may take (rules 8 and 12, decisions 0182, 0225
    and 0230), apart from the Lagrange step so that a test can call it alone.
\*---------------------------------------------------------------------------*/

#ifndef Foam_eulerianShearShare_H
#define Foam_eulerianShearShare_H

#include "scalar.H"
#include "label.H"

namespace Foam
{
namespace eulerianDetail
{

//- Largest x in [0, 1] with |tb + x tj|^2 <= |tb|^2 + d2, for the shear tb of
//  a face without the jump tj of its two cells: b = tb & tj, j2 = |tj|^2 > 0,
//  d2 >= 0 (0: the face yields without the jump)
inline scalar shearShare(const scalar b, const scalar j2, const scalar d2)
{
    const scalar bn = b/j2;
    const scalar dn = d2/j2;
    const scalar D = Foam::sqrt(sqr(bn) + dn);
    if (b > 0)
    {
        // The jump adds to tb: nothing of it fits on a face that yields. The
        // quotient would be 0/0 where tb is so small that b/j2 is zero (0225)
        return dn > 0 ? min(dn/(bn + D), scalar(1)) : 0;
    }
    return min(D - bn, scalar(1));
}


//- Largest x in [0, 1] with f(x) <= lim, for the share of a jump in 3D and
//  for the normal jump: f0 = f(0) <= lim and f1 = f(1) > lim, and f is a
//  yield function along a line, so it is convex. False position with the
//  Illinois rule, down to rounding in about 5 calls of f. The 20 halvings
//  before left 1e-6 of the jump open: a face with its whole jump often lies
//  on the limit but for the last digit, and that digit decided whether it
//  took the jump or 1e-6 less of it (decision 0230)
template<class YieldFunction>
inline scalar largestShare
(
    const YieldFunction& f,
    const scalar f0,
    const scalar f1,
    const scalar lim
)
{
    const scalar tol = 1e-14*(f1 - f0);
    scalar lo = 0, hi = 1, gLo = f0 - lim, gHi = f1 - lim;
    if (gLo >= -tol)
    {
        // On the limit without the jump: nothing fits if f rises from there.
        // Else f dips below the limit first, and the root is further on
        lo = 1e-7;
        gLo = f(lo) - lim;
        if (gLo >= -1e-7*tol)
        {
            return 0;
        }
    }
    label side = 0;
    for (label k = 0; k < 60 && hi - lo > 1e-15; ++k)
    {
        const scalar x = lo + (hi - lo)*gLo/(gLo - gHi);
        const scalar g = f(x) - lim;
        if (mag(g) <= tol)
        {
            return x;
        }
        if (g < 0)
        {
            lo = x;
            gLo = g;
            if (side < 0) gHi *= 0.5;
            side = -1;
        }
        else
        {
            hi = x;
            gHi = g;
            if (side > 0) gLo *= 0.5;
            side = 1;
        }
    }
    return lo;
}

} // End namespace eulerianDetail
} // End namespace Foam

#endif

// ************************************************************************* //
