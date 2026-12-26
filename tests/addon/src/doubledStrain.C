/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26

    Stand-in for a private strength model (decisions 0164 and 0171): the
    strength curve is read at twice the plastic strain of the cell.
\*---------------------------------------------------------------------------*/

#include "strengthVariable.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

class doubledStrain
:
    public strengthVariable
{
public:

    TypeName("doubledStrain");

    doubledStrain(const fvMesh& mesh, const dictionary&)
    :
        strengthVariable(mesh)
    {}

    virtual tmp<scalarField> evaluate
    (
        const scalarField& epsPEq,
        const scalarField&
    ) const
    {
        return 2*epsPEq;
    }
};

defineTypeNameAndDebug(doubledStrain, 0);
addToRunTimeSelectionTable(strengthVariable, doubledStrain, dictionary);

} // End namespace Foam

// ************************************************************************* //
