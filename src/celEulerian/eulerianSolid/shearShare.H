/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31

    Share of a shear jump that a face may take (rule 8, decisions 0182 and
    0225), apart from the Lagrange step so that a test can call it alone.
\*---------------------------------------------------------------------------*/

#ifndef Foam_eulerianShearShare_H
#define Foam_eulerianShearShare_H

#include "scalar.H"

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

} // End namespace eulerianDetail
} // End namespace Foam

#endif

// ************************************************************************* //
