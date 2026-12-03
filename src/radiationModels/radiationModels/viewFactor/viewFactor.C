/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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

#include "viewFactor.H"
#include "polyTopoChangeMap.H"
#include "surfaceFields.H"
#include "constants.H"
#include "greyDiffusiveViewFactorFixedValueFvPatchScalarField.H"
#include "typeInfo.H"
#include "addToRunTimeSelectionTable.H"

#include <cmath>

using namespace Foam::constant;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace radiationModels
{
    defineTypeNameAndDebug(viewFactor, 0);
    addToRadiationRunTimeSelectionTables(viewFactor);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::radiationModels::viewFactor::initialise()
{
    const polyBoundaryMesh& coarsePatches = coarseMesh_().poly().boundary();
    const volScalarField::Boundary& qrp = qr_.boundaryField();

    label count = 0;
    forAll(qrp, patchi)
    {
        // const polyPatch& pp = mesh_.poly().boundary()[patchi];
        const fvPatchScalarField& qrPatchi = qrp[patchi];

        if ((isA<fixedValueFvPatchScalarField>(qrPatchi)))
        {
            selectedPatches_[count] = qrPatchi.patch().index();
            nLocalCoarseFaces_ += coarsePatches[patchi].size();
            count++;
        }
    }

    selectedPatches_.resize(count--);

    if (debug)
    {
        Pout<< "radiationModels::viewFactor::initialise() "
            << "Selected patches:" << selectedPatches_ << endl;
        Pout<< "radiationModels::viewFactor::initialise() "
            << "Number of coarse faces:" << nLocalCoarseFaces_ << endl;
    }

    totalNCoarseFaces_ = nLocalCoarseFaces_;
    reduce(totalNCoarseFaces_, sumOp<label>());

    if (debug && Pstream::master())
    {
        InfoInFunction
            << "Total number of clusters : " << totalNCoarseFaces_ << endl;
    }

    labelListIOList subMap
    (
        IOobject
        (
            "subMap",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    labelListIOList constructMap
    (
        IOobject
        (
            "constructMap",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    IOList<label> consMapDim
    (
        IOobject
        (
            "constructMapDim",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    map_.reset
    (
        new distributionMap
        (
            consMapDim[0],
            move(subMap),
            move(constructMap)
        )
    );

    scalarListIOList FmyProc
    (
        IOobject
        (
            "F",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    labelListIOList globalFaceFaces
    (
        IOobject
        (
            "globalFaceFaces",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    List<labelListList> globalFaceFacesProc(Pstream::nProcs());
    globalFaceFacesProc[Pstream::myProcNo()] = globalFaceFaces;
    Pstream::gatherList(globalFaceFacesProc);

    List<scalarListList> F(Pstream::nProcs());
    F[Pstream::myProcNo()] = FmyProc;
    Pstream::gatherList(F);

    globalIndex globalNumbering(nLocalCoarseFaces_);

    if (Pstream::master())
    {
        Fmatrix_.reset
        (
            new scalarSquareMatrix(totalNCoarseFaces_, 0.0)
        );

        if (debug)
        {
            InfoInFunction
                << "Insert elements in the matrix..." << endl;
        }

        for (label proci = 0; proci < Pstream::nProcs(); proci++)
        {
            insertMatrixElements
            (
                globalNumbering,
                proci,
                globalFaceFacesProc[proci],
                F[proci],
                Fmatrix_()
            );
        }


        bool smoothing = readBool(coeffs_.lookup("smoothing"));
        if (smoothing)
        {
            if (debug)
            {
                InfoInFunction
                    << "Smoothing the matrix..." << endl;
            }

            for (label i=0; i<totalNCoarseFaces_; i++)
            {
                scalar sumF = 0.0;
                for (label j=0; j<totalNCoarseFaces_; j++)
                {
                    sumF += Fmatrix_()(i, j);
                }

                const scalar delta = sumF - 1.0;
                for (label j=0; j<totalNCoarseFaces_; j++)
                {
                    Fmatrix_()(i, j) *= (1.0 - delta/(sumF + 0.001));
                }
            }
        }

        constEmissivity_ = readBool(coeffs_.lookup("constantEmissivity"));
        if (constEmissivity_)
        {
            CLU_.reset
            (
                new scalarSquareMatrix(totalNCoarseFaces_, 0.0)
            );

            pivotIndices_.setSize(CLU_().m());
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiationModels::viewFactor::viewFactor(const volScalarField& T)
:
    radiationModel(typeName, T),
    finalAgglom_
    (
        IOobject
        (
            "finalAgglom",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    ),
    map_(),
    coarseMesh_
    (
        new singleCellFvMesh
        (
            IOobject
            (
                mesh_.name(),
                mesh_.polyMesh::instance(),
                mesh_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            finalAgglom_
        )
    ),
    qr_
    (
        IOobject
        (
            "qr",
            mesh_.time().name(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensions::heatFluxDensity
    ),
    Fmatrix_(),
    CLU_(),
    selectedPatches_(mesh_.boundary().size(), -1),
    totalNCoarseFaces_(0),
    nLocalCoarseFaces_(0),
    constEmissivity_(false),
    iterCounter_(0),
    pivotIndices_(0)
{
    initialise();
}


Foam::radiationModels::viewFactor::viewFactor
(
    const dictionary& dict,
    const volScalarField& T
)
:
    radiationModel(typeName, dict, T),
    finalAgglom_
    (
        IOobject
        (
            "finalAgglom",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    ),
    map_(),
    coarseMesh_
    (
        new singleCellFvMesh
        (
            IOobject
            (
                mesh_.name(),
                mesh_.polyMesh::instance(),
                mesh_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            finalAgglom_
        )
    ),
    qr_
    (
        IOobject
        (
            "qr",
            mesh_.time().name(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensions::heatFluxDensity
    ),
    Fmatrix_(),
    CLU_(),
    selectedPatches_(mesh_.boundary().size(), -1),
    totalNCoarseFaces_(0),
    nLocalCoarseFaces_(0),
    constEmissivity_(false),
    iterCounter_(0),
    pivotIndices_(0)
{
    initialise();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiationModels::viewFactor::~viewFactor()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::radiationModels::viewFactor::read()
{
    if (radiationModel::read())
    {
        return true;
    }
    else
    {
        return false;
    }
}


void Foam::radiationModels::viewFactor::insertMatrixElements
(
    const globalIndex& globalNumbering,
    const label proci,
    const labelListList& globalFaceFaces,
    const scalarListList& viewFactors,
    scalarSquareMatrix& Fmatrix
)
{
    forAll(viewFactors, facei)
    {
        const scalarList& vf = viewFactors[facei];
        const labelList& globalFaces = globalFaceFaces[facei];

        label globalI = globalNumbering.toGlobal(proci, facei);
        forAll(globalFaces, i)
        {
            Fmatrix[globalI][globalFaces[i]] = vf[i];
        }
    }
}


void Foam::radiationModels::viewFactor::calculate()
{
    // Store previous iteration
    qr_.storePrevIter();

    if (debug)
    {
        Info<< type() << ": calculating view factors" << endl;
    }

    scalarField compactCoarseT4(map_->constructSize(), 0.0);
    scalarField compactCoarseE(map_->constructSize(), 0.0);
    scalarField compactCoarseHo(map_->constructSize(), 0.0);

    globalIndex globalNumbering(nLocalCoarseFaces_);

    // Fill local averaged(T), emissivity(E) and external heatFlux(Ho)
    DynamicList<scalar> localCoarseT4ave(nLocalCoarseFaces_);
    DynamicList<scalar> localCoarseEave(nLocalCoarseFaces_);
    DynamicList<scalar> localCoarseHoave(nLocalCoarseFaces_);

    volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();

    forAll(selectedPatches_, i)
    {
        label patchID = selectedPatches_[i];

        const scalarField& Tp = T_.boundaryField()[patchID];
        const scalarField& sf = mesh_.magSf().boundaryField()[patchID];

        fvPatchScalarField& qrPatch = qrBf[patchID];

        greyDiffusiveViewFactorFixedValueFvPatchScalarField& qrp =
            refCast
            <
                greyDiffusiveViewFactorFixedValueFvPatchScalarField
            >(qrPatch);

        const scalarList eb = qrp.emissivity();

        const scalarList& Hoi = qrp.qro();

        const polyPatch& pp = coarseMesh_().poly().boundary()[patchID];
        const labelList& coarsePatchFace = coarseMesh_().patchFaceMap()[patchID];

        scalarList T4ave(pp.size(), 0.0);
        scalarList Eave(pp.size(), 0.0);
        scalarList Hoiave(pp.size(), 0.0);

        if (pp.size() > 0)
        {
            const labelList& agglom = finalAgglom_[patchID];
            label nAgglom = max(agglom) + 1;

            labelListList coarseToFine(invertOneToMany(nAgglom, agglom));

            forAll(coarseToFine, coarseI)
            {
                const label coarseFaceID = coarsePatchFace[coarseI];
                const labelList& fineFaces = coarseToFine[coarseFaceID];
                UIndirectList<scalar> fineSf
                (
                    sf,
                    fineFaces
                );

                const scalar area = sum(fineSf());

                if (area < SMALL)
                {
                    FatalErrorInFunction
                        << "Zero-area coarse face: patch " << pp.name()
                        << " coarseI=" << coarseI
                        << " coarseFaceID=" << coarseFaceID
                        << " nFineFaces=" << fineFaces.size()
                        << " area=" << area << nl
                        << "This means the agglomeration is inconsistent with "
                        << "the fine mesh (usually a stale finalAgglom after a "
                        << "topology change)."
                        << exit(FatalError);
                }

                // Temperature, emissivity and external flux area weighting
                forAll(fineFaces, j)
                {
                    label facei = fineFaces[j];
                    T4ave[coarseI] += (pow4(Tp[facei])*sf[facei])/area;
                    Eave[coarseI] += (eb[facei]*sf[facei])/area;
                    Hoiave[coarseI] += (Hoi[facei]*sf[facei])/area;
                }
            }
        }

        localCoarseT4ave.append(T4ave);
        localCoarseEave.append(Eave);
        localCoarseHoave.append(Hoiave);
    }

    // Fill the local values to distribute
    SubList<scalar>(compactCoarseT4, nLocalCoarseFaces_) = localCoarseT4ave;
    SubList<scalar>(compactCoarseE, nLocalCoarseFaces_) = localCoarseEave;
    SubList<scalar>(compactCoarseHo, nLocalCoarseFaces_) = localCoarseHoave;

    // Distribute data
    map_->distribute(compactCoarseT4);
    map_->distribute(compactCoarseE);
    map_->distribute(compactCoarseHo);

    // Distribute local global ID
    labelList compactGlobalIds(map_->constructSize(), 0.0);

    labelList localGlobalIds(nLocalCoarseFaces_);

    for(label k = 0; k < nLocalCoarseFaces_; k++)
    {
        localGlobalIds[k] = globalNumbering.toGlobal(Pstream::myProcNo(), k);
    }

    SubList<label>
    (
        compactGlobalIds,
        nLocalCoarseFaces_
    ) = localGlobalIds;

    map_->distribute(compactGlobalIds);

    // Create global size vectors
    scalarField T4(totalNCoarseFaces_, 0.0);
    scalarField E(totalNCoarseFaces_, 0.0);
    scalarField qrExt(totalNCoarseFaces_, 0.0);

    // Fill lists from compact to global indexes.
    forAll(compactCoarseT4, i)
    {
        T4[compactGlobalIds[i]] = compactCoarseT4[i];
        E[compactGlobalIds[i]] = compactCoarseE[i];
        qrExt[compactGlobalIds[i]] = compactCoarseHo[i];
    }

    Pstream::listCombineGather(T4, maxEqOp<scalar>());
    Pstream::listCombineGather(E, maxEqOp<scalar>());
    Pstream::listCombineGather(qrExt, maxEqOp<scalar>());

    Pstream::listCombineScatter(T4);
    Pstream::listCombineScatter(E);
    Pstream::listCombineScatter(qrExt);

    // Net radiation
    scalarField q(totalNCoarseFaces_, 0.0);

    if (Pstream::master())
    {
        // Variable emissivity
        if (!constEmissivity_)
        {
            scalarSquareMatrix C(totalNCoarseFaces_, 0.0);

            for (label i=0; i<totalNCoarseFaces_; i++)
            {
                for (label j=0; j<totalNCoarseFaces_; j++)
                {
                    const scalar invEj = 1.0/E[j];
                    const scalar sigmaT4 = physicoChemical::sigma.value()*T4[j];

                    if (i==j)
                    {
                        C(i, j) = invEj - (invEj - 1.0)*Fmatrix_()(i, j);
                        q[i] += (Fmatrix_()(i, j) - 1.0)*sigmaT4 - qrExt[j];
                    }
                    else
                    {
                        C(i, j) = (1.0 - invEj)*Fmatrix_()(i, j);
                        q[i] += Fmatrix_()(i, j)*sigmaT4;
                    }

                }
            }

            Info<< nl << "Solving view factor equations..." << endl;

            // Negative coming into the fluid
            LUsolve(C, q);
        }
        else // Constant emissivity
        {
            // Initial iter calculates CLU and caches it
            if (iterCounter_ == 0)
            {
                for (label i=0; i<totalNCoarseFaces_; i++)
                {
                    for (label j=0; j<totalNCoarseFaces_; j++)
                    {
                        const scalar invEj = 1.0/E[j];
                        if (i==j)
                        {
                            CLU_()(i, j) = invEj-(invEj-1.0)*Fmatrix_()(i, j);
                        }
                        else
                        {
                            CLU_()(i, j) = (1.0 - invEj)*Fmatrix_()(i, j);
                        }
                    }
                }

                if (debug)
                {
                    InfoInFunction
                        << "\nDecomposing C matrix..." << endl;
                }

                LUDecompose(CLU_(), pivotIndices_);
            }

            for (label i=0; i<totalNCoarseFaces_; i++)
            {
                for (label j=0; j<totalNCoarseFaces_; j++)
                {
                    const scalar sigmaT4 =
                        constant::physicoChemical::sigma.value()*T4[j];

                    if (i==j)
                    {
                        q[i] += (Fmatrix_()(i, j) - 1.0)*sigmaT4  - qrExt[j];
                    }
                    else
                    {
                        q[i] += Fmatrix_()(i, j)*sigmaT4;
                    }
                }
            }

            if (debug)
            {
                InfoInFunction
                    << "\nLU Back substitute C matrix.." << endl;
            }

            LUBacksubstitute(CLU_(), pivotIndices_, q);
            iterCounter_ ++;
        }
    }

    // Scatter q and fill qr
    Pstream::listCombineScatter(q);
    Pstream::listCombineGather(q, maxEqOp<scalar>());

    label globCoarseId = 0;
    forAll(selectedPatches_, i)
    {
        const label patchID = selectedPatches_[i];
        const polyPatch& pp = mesh_.poly().boundary()[patchID];
        if (pp.size() > 0)
        {
            scalarField& qrp = qrBf[patchID];
            const labelList& agglom = finalAgglom_[patchID];
            label nAgglom = max(agglom)+1;

            labelListList coarseToFine(invertOneToMany(nAgglom, agglom));

            const labelList& coarsePatchFace =
                coarseMesh_().patchFaceMap()[patchID];

            forAll(coarseToFine, coarseI)
            {
                label globalCoarse =
                    globalNumbering.toGlobal(Pstream::myProcNo(), globCoarseId);
                const label coarseFaceID = coarsePatchFace[coarseI];
                const labelList& fineFaces = coarseToFine[coarseFaceID];
                forAll(fineFaces, k)
                {
                    label facei = fineFaces[k];

                    qrp[facei] = q[globalCoarse];
                }
                globCoarseId ++;
            }
        }
    }

    // ---- DIAG begin: check qr after fill ----
    {
        forAll(qrBf, patchID)
        {
            const scalarField& qrp = qrBf[patchID];
            scalar vmin=VGREAT, vmax=-VGREAT; label nNan=0, nInf=0, nBig=0;
            forAll(qrp, i)
            {
                scalar v=qrp[i];
                if (std::isnan(v)) { nNan++; continue; }
                if (std::isinf(v)) { nInf++; continue; }
                if (mag(v) > 1e10) { nBig++; }
                vmin = min(vmin, v); vmax = max(vmax, v);
            }
            Info<< "viewFactor::calculate() POST patch "
                << mesh_.boundary()[patchID].name()
                << " size="<<qrp.size()<<" min="<<vmin<<" max="<<vmax
                <<" nNan="<<nNan<<" nInf="<<nInf<<" nBig="<<nBig<<endl;
        }
    }
    // ---- DIAG end ----

    // Relax qr if necessary
    qr_.relax();
}


Foam::tmp<Foam::volScalarField> Foam::radiationModels::viewFactor::Rp() const
{
    return volScalarField::New
    (
        "Rp",
        mesh_,
        dimensionedScalar
        (
            dimMass/pow3(dimTime)/dimLength/pow4(dimTemperature),
            0
        )
    );
}


Foam::tmp<Foam::DimensionedField<Foam::scalar, Foam::fvMesh>>
Foam::radiationModels::viewFactor::Ru() const
{
    return volScalarField::Internal::New
    (
        "Ru",
        mesh_,
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), 0)
    );
}


void Foam::radiationModels::viewFactor::topoChange
(
    const polyTopoChangeMap& map
)
{
    // Surface-to-surface radiation is defined on an agglomeration of boundary
    // faces. When the fine mesh is refined/unrefined by AMR, every child face
    // must inherit the coarse-group id of its parent face so that the number
    // of coarse faces (and therefore the view-factor matrix F) stays valid.
    //
    // This rebuilds finalAgglom_ and the singleCellFvMesh (coarseMesh_) after
    // a topology change. Fmatrix_/globalFaceFaces_/map_ are NOT touched because
    // N_coarse is unchanged.

    // Parallel support: finalAgglom_ is stored per processor (faceAgglomerate
    // -parallel numbers the coarse groups of every patch locally) and the
    // topology map handed to this function is the processor-local one. The
    // parent-inheritance logic below is therefore purely local and keeps the
    // per-processor coarse-face count invariant, which is what
    // F/globalFaceFaces_/map_ (built once in initialise()) rely on.
    // Load balancing must not have run: it moves boundary faces between
    // processors and changes the local counts, in which case the invariant
    // check below stops the run instead of silently corrupting the view
    // factors.

    const polyBoundaryMesh& boundary = mesh_.poly().boundary();
    const labelList& faceMap = map.faceMap();
    const labelList& oldPatchSizes = map.oldPatchSizes();
    const labelList& oldPatchStarts = map.oldPatchStarts();


    // Build new per-patch agglomeration arrays
    labelListIOList newAgglom
    (
        IOobject
        (
            "finalAgglom",
            mesh_.facesInstance(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        boundary.size()
    );

    forAll(boundary, patchID)
    {
        const polyPatch& pp = boundary[patchID];
        const label newStart = pp.start();
        const label newSize = pp.size();

        labelList& patchAgglom = newAgglom[patchID];
        patchAgglom.setSize(newSize, -1);

        // Patches are assumed to keep their order/index through AMR
        const label oldStart = oldPatchStarts[patchID];
        const label oldSize = oldPatchSizes[patchID];
        const labelList& oldPatchAgglom = finalAgglom_[patchID];

        label nUnmapped = 0;
        label maxGroup = -1;

        // Pass 1: inherit the coarse-group id of the parent face. This keeps
        // the number of coarse faces (and therefore F / globalFaceFaces / map_)
        // exactly invariant under refine/unrefine.
        for (label i = 0; i < newSize; ++i)
        {
            const label oldFace = faceMap[newStart + i];

            if (oldFace >= 0)
            {
                const label oldLocal = oldFace - oldStart;
                if (oldLocal >= 0 && oldLocal < oldSize)
                {
                    patchAgglom[i] = oldPatchAgglom[oldLocal];
                    maxGroup = max(maxGroup, patchAgglom[i]);
                    continue;
                }
            }

            // Face added "out of nothing" (or mapped outside this patch).
            ++nUnmapped;
        }

        // Pass 2: faces with no parent must NOT create new coarse groups (a
        // gap or a new id would change N_coarse and corrupt F). Attach them to
        // group 0, or to an identity id only if the whole patch is new.
        for (label i = 0; i < newSize; ++i)
        {
            if (patchAgglom[i] < 0)
            {
                patchAgglom[i] = (maxGroup >= 0 ? 0 : i);
            }
        }

        if (debug)
        {
            Info<< "viewFactor::topoChange patch " << pp.name()
                << ": old=" << oldSize << " new=" << newSize
                << " unmapped=" << nUnmapped
                << " maxGroup=" << maxGroup << endl;
        }
    }

    finalAgglom_ = newAgglom;

    // NOTE: coarseMesh_ is intentionally NOT rebuilt. It is the level-0
    // singleCellFvMesh whose coarse-face numbering, F, map_ and
    // globalFaceFaces_ were fixed in initialise(). AMR only subdivides fine
    // faces, so the coarse faces are unchanged; only finalAgglom_ (fine->coarse
    // group id) is updated here. Rebuilding coarseMesh_ would renumber the
    // coarse faces and corrupt the view-factor matrix.

    // Invariant check: the number of coarse faces on the RADIATING
    // (selected) patches must not change, otherwise F / map_ /
    // globalFaceFaces_ / nLocalCoarseFaces_ become inconsistent. Other
    // patches (e.g. inlet/outlet) are not part of the view-factor system.
    label nNewCoarse = 0;
    forAll(selectedPatches_, i)
    {
        const label patchID = selectedPatches_[i];
        const labelList& ag = finalAgglom_[patchID];
        if (ag.size() > 0)
        {
            nNewCoarse += max(ag) + 1;
        }
    }
    if (debug)
    {
        Info<< "viewFactor::topoChange: nNewCoarse(radiating)=" << nNewCoarse
            << " localNCoarseFaces_=" << nLocalCoarseFaces_
            << " totalNCoarseFaces_=" << totalNCoarseFaces_ << endl;
    }

    // Serial: nNewCoarse == totalNCoarseFaces_. Parallel: nLocalCoarseFaces_ is
    // this processor's share and totalNCoarseFaces_ the reduced total, so both
    // are checked.
    if (nNewCoarse != nLocalCoarseFaces_)
    {
        FatalErrorInFunction
            << "Local coarse face count changed by topology change on "
            << "processor " << Pstream::myProcNo() << ": "
            << nNewCoarse << " != " << nLocalCoarseFaces_ << nl
            << "This means AMR created/removed a coarse surface element or the "
            << "mesh has been re-balanced; the view-factor matrix F can no "
            << "longer be reused." << exit(FatalError);
    }

    label nNewCoarseGlobal = nNewCoarse;
    reduce(nNewCoarseGlobal, sumOp<label>());
    if (nNewCoarseGlobal != totalNCoarseFaces_)
    {
        FatalErrorInFunction
            << "Global coarse face count changed by topology change: "
            << nNewCoarseGlobal << " != " << totalNCoarseFaces_ << nl
            << "This means AMR created/removed a coarse surface element; "
            << "the view-factor matrix F can no longer be reused."
            << exit(FatalError);
    }

    // The field mapper leaves the boundary values of qr_ on freshly created
    // (refined) faces of a mappedWall patch uninitialised. coupledTemperature
    // reads qr_ on the interface before viewFactor::calculate() refreshes it,
    // which would feed garbage into refGrad and diverge. Recompute qr_ here so
    // the interface flux is valid immediately after the topology change.
    calculate();
}

// ************************************************************************* //
