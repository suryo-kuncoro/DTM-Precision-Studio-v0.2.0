# DTM Precision Studio v0.2.0
**Fawaid Corp.** — independent Windows x64 DTM-only application. Electron UI, R/lidR/terra ground and terrain engine, Python laspy/lazrs disk-backed LAS/LAZ tiler. No TREE_ID, normalization, nCHM or period comparison.

## Build
Create a new GitHub repository and upload the contents of this project (including hidden `.github` directory). In Actions, select **Build Windows EXE → Run workflow**, with `bundle_r=true`. The workflow builds the Python helper, bundles R and dependencies, runs streaming and synthetic R tests, builds portable + per-user setup, verifies resources and uploads the EXEs. Download the artifact after a successful build.

Expected `DTM-Precision-Studio-Portable-0.2.0.exe` and `DTM-Precision-Studio-Setup-0.2.0.exe`. Publisher metadata is not a digital signature. Use a separate repository; do not overwrite LidR Monitoring & Processing. See docs/QUICK_START.md for instructions and scientific limitations. No EXE is included in this source bundle. Local development environment lacks R and Windows; CI and real data validation are required.

## New in v0.2.0
Two independent workflows: **Generate DTM** (unchanged scientific workflow) and **Smooth & validate DTM** (existing GeoTIFF only). The smoothing workflow does not require the streaming helper or point cloud. It writes a new directory, preserves source grid and NoData mask, and never replaces the original. Select Gaussian sigma in metres or median window in cells, minimum neighborhood support, optional absolute change review threshold, and optional independent checkpoints. All filters are sensitivity tests; a smoother DTM is not necessarily more accurate. See `docs/QUICK_START.md` and `docs/Complete_Tutorial.html`.

To upgrade v0.1.0, replace files using the patch with the same relative paths (no deletions). Commit and run a new workflow. The app ID and Fawaid Corp. publisher metadata remain unchanged.
