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

\*---------------------------------------------------------------------------*/

#include "gradientRange.H"
#include "fvc.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace errorEstimators
{
    defineTypeNameAndDebug(gradientRange, 0);
    addToRunTimeSelectionTable(errorEstimator, gradientRange, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::errorEstimators::gradientRange::gradientRange
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& name
)
:
    errorEstimator(mesh, dict, name),
    gradField_(dict.lookupBackwardsCompatible({"gradField", "field"})),
    refineThreshold_(dict.lookupOrDefault<scalar>("refineThreshold", 0.5)),
    unrefineThreshold_(dict.lookupOrDefault<scalar>("unrefineThreshold", 0.4))
{
    this->read(dict);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::errorEstimators::gradientRange::~gradientRange()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::errorEstimators::gradientRange::update(const bool scale)
{
    if (updateCurTimeIndex(!scale))
    {
        return;
    }

    // Read the field whose gradient is the refinement criterion
    volScalarField x
    (
        IOobject
        (
            "gradRange(" + gradField_ + ")",
            mesh_.time().name(),
            mesh_
        ),
        mesh_,
        0.0
    );
    this->getFieldValue(gradField_, x);

    const volScalarField magGradX(mag(fvc::grad(x)));

    // Normalise to the instantaneous gradient range. A completely uniform
    // field (max == min) carries no information, so it never refines.
    const scalar gMin = min(magGradX.primitiveField());
    const scalar gMax = max(magGradX.primitiveField());
    const scalar gRange = gMax - gMin;

    // Dimensioned subtraction/division: the thresholds are dimensionless
    // fractions of the gradient range, the field itself is not.
    const dimensionSet dims(magGradX.dimensions());

    if (gRange > SMALL)
    {
        // Normalised gradient, dimensionless by construction
        error_ =
            (magGradX - dimensionedScalar("gMin", dims, gMin))
           / dimensionedScalar("gRange", dims, gRange);
    }
    else
    {
        // Uniform field: nothing to refine on
        error_ = dimensionedScalar("zero", dimless, 0);
    }

    // The selection is relative: above refineThreshold refines, below
    // unrefineThreshold unrefines, the band in between leaves the cell as is.
    // Both thresholds refer to the normalised gradient above, so the levels an
    // absolute estimator would read from the dictionary are replaced here.
    lowerRefine_ = refineThreshold_;
    upperRefine_ = great;
    lowerUnrefine_ = unrefineThreshold_;
    upperUnrefine_ = great;

    if (scale)
    {
        normalize(error_);
    }
}


// ************************************************************************* //
