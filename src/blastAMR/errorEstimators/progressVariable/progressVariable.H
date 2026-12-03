/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2019-2020
     \\/     M anipulation  | Synthetik Applied Technologies
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::errorEstimators::progressVariable

Description
    Refinement criterion driven by the progress variable of a fuel/oxidiser
    mixture:

        c = (Y0 - Y_fuel)/Y0

    with Y0 the maximum fuel mass fraction of the current solution (the fresh
    mixture). Cells where c changes steeply - the flame front - are refined.

    Two variants are available through the criterion entry:
        delta       change of c across the faces of a cell
        gradient    magnitude of grad(c)

    Dictionary entries:
        fuelField           name of the fuel mass-fraction field
        fuelMassFraction    species name when fuelField is a multicomponent
                            field (Y:CH4); optional
        criterion           delta | gradient (default: gradient)
        lowerRefineLevel / unrefineLevel / maxRefinement
                            required by errorEstimator::read

SourceFiles
    progressVariable.C

\*---------------------------------------------------------------------------*/

#ifndef progressVariable_H
#define progressVariable_H

#include "errorEstimator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace errorEstimators
{

/*---------------------------------------------------------------------------*\
                       Class progressVariable Declaration
\*---------------------------------------------------------------------------*/

class progressVariable
:
    public errorEstimator
{
    // Private Data

        //- Name of the fuel mass-fraction field
        const word fieldName_;

        //- Species name for a multicomponent field (empty if not used)
        const word fuelName_;

        //- Criterion: delta or gradient
        const word criterion_;


public:

    //- Runtime type information
    TypeName("progressVariable");


    // Constructors

        //- Construct from mesh, dictionary and name
        progressVariable
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& name
        );


    //- Destructor
    virtual ~progressVariable();


    // Member Functions

        //- Update the error field
        virtual void update(const bool scale = true);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace errorEstimators
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
