/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 blastAMR-14 port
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

Description
    Compatibility shims for the polyTopoChange action classes that were
    removed in OpenFOAM-10+ (polyAddPoint / polyAddFace / polyAddCell /
    polyModifyFace).

    Upstream blastFoam / blastAMR recorded topology changes as small
    "action" records and replayed them via

        polyTopoChange::setAction(action)

    In OpenFOAM-10+ these records were folded back into the polyTopoChange
    member functions addPoint / addFace / addCell / modifyFace, so we keep
    the old record types and provide free-function setAction() overloads
    that translate to the new API. The call site

        meshMod.setAction(polyAddPoint(...))

    becomes

        setAction(meshMod, polyAddPoint(...))

\*---------------------------------------------------------------------------*/

#ifndef polyTopoChangeCompat_H
#define polyTopoChangeCompat_H

#include "polyTopoChange.H"
#include "face.H"
#include "point.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Old topology-change record: add a point.
struct polyAddPoint
{
    point p;
    label masterPointID;
    label zoneID;
    bool inCell;

    polyAddPoint
    (
        const point& p_,
        const label masterPointID_,
        const label zoneID_,
        const bool inCell_
    )
    :
        p(p_),
        masterPointID(masterPointID_),
        zoneID(zoneID_),
        inCell(inCell_)
    {}
};


//- Old topology-change record: add a face.
struct polyAddFace
{
    face f;
    label own;
    label nei;
    label masterPointID;
    label masterEdgeID;
    label masterFaceID;
    bool flipFaceFlux;
    label patchID;
    label zoneID;
    bool zoneFlip;

    polyAddFace
    (
        const face& f_,
        const label own_,
        const label nei_,
        const label masterPointID_,
        const label masterEdgeID_,
        const label masterFaceID_,
        const bool flipFaceFlux_,
        const label patchID_,
        const label zoneID_,
        const bool zoneFlip_
    )
    :
        f(f_),
        own(own_),
        nei(nei_),
        masterPointID(masterPointID_),
        masterEdgeID(masterEdgeID_),
        masterFaceID(masterFaceID_),
        flipFaceFlux(flipFaceFlux_),
        patchID(patchID_),
        zoneID(zoneID_),
        zoneFlip(zoneFlip_)
    {}
};


//- Old topology-change record: add a cell.
struct polyAddCell
{
    label masterPointID;
    label masterEdgeID;
    label masterFaceID;
    label masterCellID;
    label zoneID;

    polyAddCell
    (
        const label masterPointID_,
        const label masterEdgeID_,
        const label masterFaceID_,
        const label masterCellID_,
        const label zoneID_
    )
    :
        masterPointID(masterPointID_),
        masterEdgeID(masterEdgeID_),
        masterFaceID(masterFaceID_),
        masterCellID(masterCellID_),
        zoneID(zoneID_)
    {}
};


//- Old topology-change record: modify an existing face.
struct polyModifyFace
{
    face f;
    label facei;
    label own;
    label nei;
    bool flipFaceFlux;
    label patchID;
    bool removeFromZone;
    label zoneID;
    bool zoneFlip;

    polyModifyFace
    (
        const face& f_,
        const label facei_,
        const label own_,
        const label nei_,
        const bool flipFaceFlux_,
        const label patchID_,
        const bool removeFromZone_,
        const label zoneID_,
        const bool zoneFlip_
    )
    :
        f(f_),
        facei(facei_),
        own(own_),
        nei(nei_),
        flipFaceFlux(flipFaceFlux_),
        patchID(patchID_),
        removeFromZone(removeFromZone_),
        zoneID(zoneID_),
        zoneFlip(zoneFlip_)
    {}
};



//- Return the first zone index in the list, or -1 if the object is in no zone.
inline label firstZone(const labelList& zones)
{
    return zones.empty() ? -1 : zones[0];
}

// * * * * * * * * * * * * * * * *  Replay helpers  * * * * * * * * * * * * * //

inline label setAction(polyTopoChange& m, const polyAddPoint& a)
{
    return m.addPoint(a.p, a.masterPointID, a.inCell);
}


inline label setAction(polyTopoChange& m, const polyAddFace& a)
{
    return m.addFace
    (
        a.f,
        a.own,
        a.nei,
        a.masterFaceID,
        a.flipFaceFlux,
        a.patchID
    );
}


inline label setAction(polyTopoChange& m, const polyAddCell& a)
{
    return m.addCell(a.masterCellID);
}


inline void setAction(polyTopoChange& m, const polyModifyFace& a)
{
    m.modifyFace
    (
        a.f,
        a.facei,
        a.own,
        a.nei,
        a.flipFaceFlux,
        a.patchID
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //
