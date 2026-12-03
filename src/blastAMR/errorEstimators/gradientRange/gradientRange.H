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
    Foam::errorEstimators::gradientRange

Description
    Relative gradient criterion: the error is the magnitude of the gradient of
    a field normalised to its own instantaneous range over the mesh, so the
    thresholds are fractions of the steepest gradient rather than absolute
    units:

        e = (|grad(f)| - min(|grad(f)|))
          / (max(|grad(f)|) - min(|grad(f)|))

    e > refineThreshold      -> refine
    e < unrefineThreshold    -> unrefine
    otherwise                -> leave untouched

    Dictionary entries:
        gradField           f           field whose gradient is used
        refineThreshold     0.5         relative refinement threshold
        unrefineThreshold   0.4         relative unrefinement threshold
        lowerRefineLevel / unrefineLevel / maxRefinement
                                        still required by errorEstimator::read

SourceFiles
    gradientRange.C

\*---------------------------------------------------------------------------*/

#ifndef gradientRange_H
#define gradientRange_H

#include "errorEstimator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace errorEstimators
{

/*---------------------------------------------------------------------------*\
                        Class gradientRange Declaration
\*---------------------------------------------------------------------------*/

class gradientRange
:
    public errorEstimator
{
    // Private Data

        //- Field whose gradient defines the error
        const word gradField_;

        //- Relative refinement threshold (fraction of the gradient range)
        const scalar refineThreshold_;

        //- Relative unrefinement threshold (fraction of the gradient range)
        const scalar unrefineThreshold_;


public:

    //- Runtime type information
    TypeName("gradientRange");


    // Constructors

        //- Construct from mesh, dictionary and name
        gradientRange
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& name
        );


    //- Destructor
    virtual ~gradientRange();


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
