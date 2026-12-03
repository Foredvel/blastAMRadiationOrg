# blastAMRviewFactorOrg

Adaptive mesh refinement (AMR) + surface-to-surface radiation (viewFactor) +
conjugate heat transfer boundary conditions for **OpenFOAM.org 14**.

The tree holds **sources only**. `./Allrun` builds with `wmake` and installs the
libraries and the utility into the standard user directories of the sourced
OpenFOAM environment:

```
$FOAM_USER_LIBBIN   ~/OpenFOAM/<user>-14/platforms/<platform>/lib
$FOAM_USER_APPBIN   ~/OpenFOAM/<user>-14/platforms/<platform>/bin
```

(the exact path depends on the OpenFOAM version and compiler, e.g.
`linux64GccDPInt32Opt`). Once installed they are on OpenFOAM's normal search
path: a case needs no `LD_LIBRARY_PATH` and no extra `libs` path.

## Layout

```
blastAMRviewFactorOrg/
├── Allrun              build + install everything (sources OpenFOAM's bashrc)
├── Allclean            remove build artefacts (--uninstall: remove installed files)
├── Makefile            make / make clean / make rebuild / make uninstall / make where / make list
├── README.md
└── src/
    ├── blastAMR/                     AMR port (fvMeshTopoChanger "amr")
    │   ├── dynamicMesh/              fvMeshRefiner, hexRef, polyRefiner, fvMeshBalance
    │   ├── errorEstimators/          delta, fieldValue, gradientRange, progressVariable, ...
    │   ├── amrTopoChanger/           "type amr" topo changer
    │   └── dynamicFvMesh/            adaptiveFvMesh (not built - optional)
    ├── radiationModels/              radiation models incl. viewFactor (parallel topoChange)
    ├── viewFactorsGen/               F-matrix / agglomeration generator (executable)
    └── coupledTT/                    coupledTemperature BC with qr / qrNbr coupling
└── tutorials/                        smokeTest, smokeTestPoly (example cases)
```

## Build and install

```bash
cd /home/user-t6/worktable/src/blastAMRviewFactorOrg
./Allrun              # or: make            (build + install)
JOBS=4 ./Allrun       # limit compiler jobs
./Allrun --print-dirs # show the install directories, build nothing
./Allrun --list       # list the installed files
make where            # same as --print-dirs
make uninstall        # ./Allclean --uninstall
```

Build order (enforced in `Allrun`):

| # | module | target | installed as |
|---|--------|--------|--------------|
| 1 | `src/radiationModels` | `libso` | `libradiationModels.so` |
| 2 | `src/viewFactorsGen` | exe | `viewFactorsGen` |
| 3 | `src/blastAMR/dynamicMesh` | `libso` | `libamrDynamicMesh.so` |
| 4 | `src/blastAMR/errorEstimators` | `libso` | `libamrIndicators.so` |
| 5 | `src/blastAMR/amrTopoChanger` | `libso` | `libamrTopoChanger.so` |
| 6 | `src/coupledTT` | `libso` | `libcoupledThermophysicalTransportModels.so` |

`Allrun` sources the OpenFOAM.org 14 environment itself (`/opt/openfoam14/etc/bashrc`,
then `$WM_PROJECT_DIR`, then `$HOME/OpenFOAM/OpenFOAM-14`) and clears any
OpenFOAM.com (v25xx) variables left in the calling shell, because the package
must compile against the org 14 headers. Point it elsewhere with

```bash
OF_BASHRC=/path/to/OpenFOAM-14/etc/bashrc ./Allrun
```

Scratch install (for testing without touching the user directories):

```bash
FOAM_USER_LIBBIN=/tmp/bvf/lib FOAM_USER_APPBIN=/tmp/bvf/bin ./Allrun
```

If the build reports a missing header such as
`.../src/OpenFOAM/lnInclude/baseIOdictionary.H`, stale `*.dep` files from a
different OpenFOAM tree are the cause - run `./Allclean` and build again.

`USER` must be set: with an empty `USER`, OpenFOAM puts the user directories
under `~/OpenFOAM/-14/...` instead of `~/OpenFOAM/<user>-14/...`.

## Using it in a case

Case dictionaries:

* `constant/<fluidRegion>/dynamicMeshDict`

  ```
  topoChanger
  {
      type            amr;
      libs            ("libamrTopoChanger.so");
      refiner         polyRefiner;      // or hexRefiner
      errorEstimator  delta;            // fieldValue | delta | gradientRange | progressVariable
      deltaField      T;
      refineInterval  10;
      unrefineInterval 1;
      maxRefinement   2;
      lowerRefineLevel 10;
      upperRefineLevel 500;
      maxCells        500000;
      loadBalance { balance false; }    // parallel: balancing needs an internal patch
  }
  ```
* `constant/<fluidRegion>/fvModels` — `radiation { type radiation; libs ("libradiationModels.so"); }`
* `constant/<fluidRegion>/radiationProperties` — `radiationModel viewFactor;`
* `0/<fluidRegion>/qr` — `greyDiffusiveRadiationViewFactor` on radiating patches
* `0/<fluidRegion>/T` — `coupledTemperature { Tnbr T; qr qr; }`
* `0/<solidRegion>/T` — `coupledTemperature { Tnbr T; qrNbr qr; }`
* `system/viewFactorsDict` — agglomeration / F-matrix settings

Workflow for a multi-region case (after sourcing the same bashrc):

```bash
blockMesh                       # or snappyHexMesh
faceAgglomerate -region gas     # once, before the first run
viewFactorsGen   -region gas
foamMultiRun
```

Parallel:

```bash
decomposePar -allRegions -force
mpirun -np 4 faceAgglomerate -region gas -parallel
mpirun -np 4 viewFactorsGen   -region gas -parallel
mpirun -np 4 foamMultiRun -parallel
```

Check that the solver picks up the patched copies:

```bash
ldd $FOAM_USER_LIBBIN/libamrTopoChanger.so | grep amr
ls -l $FOAM_USER_APPBIN/viewFactorsGen
```

## Patches carried by this package

Relative to stock OpenFOAM.org 14:

1. `blastAMR` — five parallel-correctness fixes: optional internal-patch check
   in `fvMeshBalance`, size-guarded `V0/V00` restore, redistribution of function
   objects after `distribute()`, `pointLevel_` synchronisation in `hexRef`, and
   exclusion of processor-seam cells (plus a one-cell halo) from refinement in
   both the hex and the poly refiner.
2. `radiationModels/viewFactor.C` — `topoChange()` works in parallel (local
   coarse-face count per rank + global reduce), instead of aborting with
   *"viewFactor::topoChange is currently single-process only"*.
3. `coupledTT/coupledTemperature` — `qrPrevious_` reset on topology change and
   relaxation only when the patch size matches (otherwise a grain of garbage in
   `sumq` after refinement).
4. Two extra error estimators: `gradientRange` and `progressVariable`.

Full details: `../../AMR_PORT_FIXES_APPLIED.md` and
`../../DIAGNOSIS_amr_viewfactor_cht.md` in the workspace root.

## Verification (2026-12-03, installed libraries)

* CHT case (gas + solid, viewFactor) run with the plugin's default environment,
  no custom `LD_LIBRARY_PATH`: `End`, qr −10 300…−10 220 W/m² on the sphere,
  +389…+884 W/m² on the walls.
* AMR serial: 2268 → 2727 → 3669 cells, `End`.
* AMR parallel, 4 ranks: `Refined`/`Unrefined` cycles, `End`, no FATAL.
* Estimators: `gradientRange` 2268 → 2727 → 3654; `progressVariable`/`delta`
  2268 → 2310; `progressVariable`/`gradient` 2268 → 2727 → 3669.
