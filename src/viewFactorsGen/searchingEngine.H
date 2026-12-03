randomGenerator rndGen(653213);

labelHashSet includePatches;
forAll(patches, patchi)
{
    const polyPatch& pp = patches[patchi];
    if
    (
        !pp.coupled()
     && !isA<emptyPolyPatch>(pp)
     && !isA<symmetryPolyPatch>(pp)
     && !isA<symmetryPlanePolyPatch>(pp)
    )
    {
        includePatches.insert(patchi);
    }
}

labelList triSurfaceToAgglom(5*nFineFaces);

triSurface localSurface = triangulate
(
    patches,
    includePatches,
    finalAgglom,
    triSurfaceToAgglom,
    globalNumbering,
    coarsePatches
);


// Method of images: reflect the obstacle surface across each symmetry plane
// so that the reflected walls also block rays. The symmetry planes themselves
// are removed from the obstacle (they are mirrors, not occluders).
if (nSym > 0)
{
    const List<labelledTri> realFaces(localSurface.localFaces());
    const pointField realPts(localSurface.localPoints());

    DynamicList<labelledTri> faces(realFaces);
    DynamicList<point> pts(realPts);
    DynamicList<label> aggl;
    aggl.append(triSurfaceToAgglom);

    for (label mask = 1; mask < nImages; ++mask)
    {
        Map<label> pMap(realPts.size());
        forAll(realPts, pi)
        {
            pts.append(reflectPoint(realPts[pi], symPlanes, mask));
            pMap.insert(pi, pts.size() - 1);
        }

        forAll(realFaces, fi)
        {
            const labelledTri& t = realFaces[fi];
            faces.append
            (
                labelledTri
                (
                    pMap[t[0]],
                    pMap[t[1]],
                    pMap[t[2]],
                    t.region()
                )
            );
            aggl.append(triSurfaceToAgglom[fi] + mask*imageIdOffset);
        }
    }

    triSurface raw(faces, pointField(pts));
    localSurface = triSurface(raw.localFaces(), raw.localPoints());
    triSurfaceToAgglom = aggl;
}


// Determine mesh bounding boxes from the (possibly reflected) surface
List<treeBoundBox> meshBb
(
    1,
    treeBoundBox
    (
        boundBox(localSurface.points(), false)
    ).extend(1e-3)
);

// Dummy bounds dictionary
dictionary dict;
dict.add("bounds", meshBb);
dict.add
(
    "distributionType",
    searchableSurfaces::distributedTriSurface::distributionTypeNames_
    [
        searchableSurfaces::distributedTriSurface::FROZEN
    ]
);
dict.add("mergeDistance", small);


searchableSurfaces::distributedTriSurface surfacesMesh
(
    IOobject
    (
        "wallSurface.stl",
        runTime.constant(),
        searchableSurface::geometryDir(runTime),
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    localSurface,
    dict
);


triSurfaceToAgglom.resize(surfacesMesh.size());

//surfacesMesh.searchableSurface::write();

surfacesMesh.setField(triSurfaceToAgglom);
