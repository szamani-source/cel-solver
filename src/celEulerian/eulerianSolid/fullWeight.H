/*---------------------------------------------------------------------------*\
    Free surface: when a cell counts as full (decisions 0021, 0049). One
    definition for the Lagrange step and for the immersed walls (0166).
\*---------------------------------------------------------------------------*/

#ifndef Foam_eulerianFullWeight_H
#define Foam_eulerianFullWeight_H

#include "scalar.H"

namespace Foam
{
namespace eulerianDetail
{

//- Volume fraction thresholds (decision 0021 rule 1)
static const scalar alphaEmpty = 1e-12;
static const scalar alphaFull = 1 - 1e-12;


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

} // End namespace eulerianDetail
} // End namespace Foam

#endif
