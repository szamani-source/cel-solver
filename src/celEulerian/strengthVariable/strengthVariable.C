/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26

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
        // celFoam has no type of its own, so without a library there is no table
        const dictionaryConstructorTableType none(0);
        FatalIOErrorInLookup
        (
            dict,
            "strengthVariable",
            modelType,
            dictionaryConstructorTablePtr_
          ? *dictionaryConstructorTablePtr_
          : none
        )   << nl << "Is its library named under libs in controlDict?"
            << exit(FatalIOError);
    }

    return ctorPtr(mesh, dict);
}


// ************************************************************************* //
