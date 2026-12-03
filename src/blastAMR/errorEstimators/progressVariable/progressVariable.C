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

#include "progressVariable.H"
#include "fvc.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace errorEstimators
{
    defineTypeNameAndDebug(progressVariable, 0);
    addToRunTimeSelectionTable(errorEstimator, progressVariable, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::errorEstimators::progressVariable::progressVariable
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& name
)
:
    errorEstimator(mesh, dict, name),
    fieldName_(dict.lookupBackwardsCompatible({"fuelField", "field"})),
    fuelName_(dict.lookupOrDefault<word>("fuelMassFraction", word::null)),
    criterion_(dict.lookupOrDefault<word>("criterion", "gradient"))
{
    if (criterion_ != "delta" && criterion_ != "gradient")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown progressVariable criterion " << criterion_
            << ". Valid options are: delta, gradient" << endl
            << exit(FatalIOError);
    }

    this->read(dict);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::errorEstimators::progressVariable::~progressVariable()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::errorEstimators::progressVariable::update(const bool scale)
{
    if (updateCurTimeIndex(!scale))
    {
        return;
    }

    // Fuel mass fraction
    volScalarField Y
    (
        IOobject
        (
            "progressVariable(" + fieldName_ + ")",
            mesh_.time().name(),
            mesh_
        ),
        mesh_,
        0.0
    );

    word fuelFieldName(fieldName_);
    if (fuelName_ != word::null)
    {
        fuelFieldName = word(fieldName_ + ":" + fuelName_);
    }

    this->getFieldValue(fuelFieldName, Y);

    // Fresh mixture value; a field that is nowhere fresh has no flame front
    const scalar Y0 = max(Y.primitiveField());

    if (Y0 <= SMALL)
    {
        // Nothing to burn: no cell is a refinement candidate
        error_ = 0.0;
        if (scale)
        {
            normalize(error_);
        }
        return;
    }

    // Progress variable c = (Y0 - Y)/Y0, in [0, 1]
    const dimensionSet dims(Y.dimensions());
    const dimensionedScalar Y0Dim("Y0", dims, Y0);
    const volScalarField c((Y0Dim - Y)/Y0Dim);

    if (criterion_ == "gradient")
    {
        // grad(c) carries [1/m]; scale it by the local cell size so that the
        // error is the change of c across the cell and stays dimensionless,
        // like the delta variant and like every other estimator in this set.
        const scalar Lref =
            cbrt(scalar(gSum(mesh_.V())/mesh_.nCells()));
        error_ =
            mag(fvc::grad(c))
           *dimensionedScalar("Lref", dimLength, Lref);
    }
    else
    {
        // delta: largest jump of c across the faces of each cell
        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();

        error_ = 0.0;

        for (label facei = 0; facei < mesh_.nInternalFaces(); facei++)
        {
            const label own = owner[facei];
            const label nei = neighbour[facei];

            const scalar e = mag(c[own] - c[nei]);

            error_[own] = max(error_[own], e);
            error_[nei] = max(error_[nei], e);
        }

        forAll(error_.boundaryField(), patchi)
        {
            if (c.boundaryField()[patchi].coupled())
            {
                const labelUList& faceCells =
                    c.boundaryField()[patchi].patch().faceCells();

                const scalarField fp
                (
                    c.boundaryField()[patchi].patchInternalField()
                );
                const scalarField fn
                (
                    c.boundaryField()[patchi].patchNeighbourField()
                );

                forAll(faceCells, i)
                {
                    const scalar e = mag(fp[i] - fn[i]);
                    error_[faceCells[i]] = max(error_[faceCells[i]], e);
                }
            }
        }
    }

    if (scale)
    {
        normalize(error_);
    }
}


// ************************************************************************* //
