/*---------------------------------------------------------------------------*\
    See strengthVariable.H
\*---------------------------------------------------------------------------*/

#include "strengthVariable.H"

namespace Foam
{
    defineTypeNameAndDebug(strengthVariable, 0);
    defineRunTimeSelectionTable(strengthVariable, dictionary);
}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::strengthVariable> Foam::strengthVariable::New
(
    const fvMesh& mesh,
    const dictionary& dict
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Strength follows " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "strengthVariable",
            modelType,
            *dictionaryConstructorTablePtr_
        )   << nl << "Is its library named under libs in controlDict?"
            << exit(FatalIOError);
    }

    return ctorPtr(mesh, dict);
}


// ************************************************************************* //
