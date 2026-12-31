/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31

    celFoam: coupled Eulerian-Lagrangian solver built on OpenFOAM v2512
-------------------------------------------------------------------------------
License
    GPL-3.0-or-later. See the LICENSE file in the repository root.

Namespace
    Foam::restartParts

Description
    Restart state of a run whose mesh is cut into another number of parts
    (decision 0216). Every processor writes its own state file, uniform/...
    in the time directory. reconstructPar keeps the one of processor 0 and
    decomposePar gives the same one to every processor. The file says which
    part of how many it belongs to, and sums over the processors are written
    beside each processor's own share: with other parts the first processor
    takes the sum and the others start from zero. Lists over cells or faces
    of a part mean nothing on another one and are left out.

\*---------------------------------------------------------------------------*/

#ifndef restartParts_H
#define restartParts_H

#include "dictionary.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace restartParts
{

//- Which part of how many the state belongs to
inline void setParts(dictionary& state)
{
    state.set("processors", label(Pstream::parRun() ? Pstream::nProcs() : 1));
    state.set("processor", label(Pstream::parRun() ? Pstream::myProcNo() : 0));
}


//- True if every processor has read the state it wrote itself. States
//  written before 2.4.0 do not say and count as such
inline bool sameParts(const dictionary& state)
{
    const label n = Pstream::parRun() ? Pstream::nProcs() : 1;
    const label me = Pstream::parRun() ? Pstream::myProcNo() : 0;
    return returnReduceAnd
    (
        state.getOrDefault<label>("processors", n) == n
     && state.getOrDefault<label>("processor", me) == me
    );
}


//- A processor's share of a sum over all, and the sum
template<class Type>
void setShare(dictionary& state, const word& name, const Type& share)
{
    state.set(name, share);
    state.set(word(name + "Sum"), returnReduce(share, sumOp<Type>()));
}


//- The share of this processor
template<class Type>
Type getShare(const dictionary& state, const word& name, const bool same)
{
    if (same)
    {
        return state.get<Type>(name);
    }
    return Pstream::master() ? state.get<Type>(word(name + "Sum")) : Type(Zero);
}


} // End namespace restartParts
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
