/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2025
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is a derivative work of OpenFOAM.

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
    Foam::fvMeshTopoChangers::amr

Description
    Minimal blastAMR adapter for OpenFOAM 14 (org).

    Wraps blastAMR's errorEstimator and fvMeshRefiner behind OpenFOAM 14's
    fvMeshTopoChanger interface, replacing the removed dynamicFvMesh based
    adaptiveFvMesh.

    Usage in system/dynamicMeshDict:

    \verbatim
    topoChanger
    {
        type            amr;
        libs            ("libamrTopoChanger.so");

        errorEstimator  Lohner;
        // ... error estimator settings ...

        // refiner settings
        refiner         hexRefiner;
        // ...
    }
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef amrTopoChanger_H
#define amrTopoChanger_H

#include "fvMeshTopoChanger.H"
#include "errorEstimator.H"
#include "fvMeshRefiner.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fvMeshTopoChangers
{

/*---------------------------------------------------------------------------*\
                    Class fvMeshTopoChangers::amr Declaration
\*---------------------------------------------------------------------------*/

class amr
:
    public fvMeshTopoChanger
{
    // Private Data

        //- Refinement control dictionary
        dictionary dict_;

        //- Error estimator providing the refinement criterion
        autoPtr<errorEstimator> error_;

        //- Mesh cutting / unrefinement / balancing engine
        autoPtr<fvMeshRefiner> refiner_;

        //- The time index used for updating
        label timeIndex_;


public:

    //- Runtime type information
    TypeName("amr");


    // Constructors

        //- Construct from fvMesh and dictionary
        amr(fvMesh& mesh, const dictionary& dict);

        //- Disallow default bitwise copy construction
        amr(const amr&) = delete;


    //- Destructor
    virtual ~amr();


    // Member Functions

        //- Update the mesh for both mesh motion and topology change
        virtual bool update();

        //- Update corresponding to the given map
        virtual void topoChange(const polyTopoChangeMap&);

        //- Update from another mesh using the given map
        virtual void mapMesh(const polyMeshMap&);

        //- Update corresponding to the given distribution map
        virtual void distribute(const polyDistributionMap&);


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const amr&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fvMeshTopoChangers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
