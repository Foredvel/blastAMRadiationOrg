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

\*---------------------------------------------------------------------------*/

#include "amrTopoChanger.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fvMeshTopoChangers
{
    defineTypeNameAndDebug(amr, 0);
    addToRunTimeSelectionTable(fvMeshTopoChanger, amr, fvMesh);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fvMeshTopoChangers::amr::amr
(
    fvMesh& mesh,
    const dictionary& dict
)
:
    fvMeshTopoChanger(mesh),
    dict_(dict),
    error_(errorEstimator::New(mesh, dict_)),
    refiner_(fvMeshRefiner::New(mesh, dict_, false, true)),
    timeIndex_(-1)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fvMeshTopoChangers::amr::~amr()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::fvMeshTopoChangers::amr::update()
{
    // Only refine once per time step
    if (timeIndex_ >= mesh().time().timeIndex())
    {
        return false;
    }
    timeIndex_ = mesh().time().timeIndex();

    // Recompute the error field used as the refinement criterion.
    // The interval / timing check is performed inside fvMeshRefiner::refine()
    // via preUpdate(), so refine() returns false on non-refinement steps.
    error_->update();
    error_->error().correctBoundaryConditions();

    // Refine / unrefine
    return refiner_->refine(error_->error(), error_->maxRefinement());
}


void Foam::fvMeshTopoChangers::amr::topoChange(const polyTopoChangeMap& map)
{
    refiner_->updateMesh(map);
}


void Foam::fvMeshTopoChangers::amr::mapMesh(const polyMeshMap& map)
{}


void Foam::fvMeshTopoChangers::amr::distribute
(
    const polyDistributionMap& map
)
{
    refiner_->distribute(map);
}


// ************************************************************************* //
