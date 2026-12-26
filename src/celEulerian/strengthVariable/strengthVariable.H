/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26

    Plastic strain that sets the strength (cohesionCurve) of each cell.

    By default the strength follows the cell's own equivalent plastic strain.
    A library named in controlDict (libs) can add a class that supplies
    another value, chosen in constant/materialProperties:

        strengthVariable
        {
            type    <name>;
            ...     // its own entries
        }

    evaluate() is called once at the start of each Lagrange step. The value
    must not be negative.
\*---------------------------------------------------------------------------*/

#ifndef strengthVariable_H
#define strengthVariable_H

#include "fvMesh.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class strengthVariable
{
protected:

    const fvMesh& mesh_;


public:

    //- Runtime type information
    TypeName("strengthVariable");

    declareRunTimeSelectionTable
    (
        autoPtr,
        strengthVariable,
        dictionary,
        (const fvMesh& mesh, const dictionary& dict),
        (mesh, dict)
    );

    strengthVariable(const fvMesh& mesh)
    :
        mesh_(mesh)
    {}

    static autoPtr<strengthVariable> New
    (
        const fvMesh& mesh,
        const dictionary& dict
    );

    virtual ~strengthVariable() = default;

    //- Strain that sets the strength, from the equivalent plastic strain
    //  epsPEq and the material volume V [m^3] of each cell
    virtual tmp<scalarField> evaluate
    (
        const scalarField& epsPEq,
        const scalarField& V
    ) const = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
