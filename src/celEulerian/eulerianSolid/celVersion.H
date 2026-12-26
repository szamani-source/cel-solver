/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26

Description
    Version, date and author of celFoam, printed at the start of every run so
    that a log says what made it. Written by tools/author_stamp.py from
    CITATION.cff (decision 0196): do not edit the values here.
\*---------------------------------------------------------------------------*/

#ifndef celVersion_H
#define celVersion_H

#include "messageStream.H"

namespace Foam
{

static const char* const celFoamVersion = "2.3.0";
static const char* const celFoamDate = "2026-12-26";
static const char* const celFoamName = "Sia Zamani";

inline void printCelFoamVersion()
{
    Info<< "celFoam " << celFoamVersion << " (" << celFoamDate << "), author: "
        << celFoamName << nl << endl;
}

} // End namespace Foam

#endif
