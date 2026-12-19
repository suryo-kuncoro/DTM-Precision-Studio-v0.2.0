# DTM Precision Studio v0.2.1
**Fawaid Corp.** — independent Windows x64 DTM-only application. Electron UI, R/lidR/terra ground and terrain engine, Python laspy/lazrs disk-backed LAS/LAZ tiler. No TREE_ID, normalization, nCHM or period comparison.

## Build
Create a new GitHub repository and upload the contents of this project (including hidden `.github` directory). In Actions, select **Build Windows EXE → Run workflow**, with `bundle_r=true`. The workflow builds the Python helper, bundles R and dependencies, runs streaming and synthetic R tests, builds portable + per-user setup, verifies resources and uploads the EXEs. Download the artifact after a successful build.

Expected `DTM-Precision-Studio-Portable-0.2.1.exe` and `DTM-Precision-Studio-Setup-0.2.1.exe`. Publisher metadata is not a digital signature. Use a separate repository; do not overwrite LidR Monitoring & Processing. See docs/QUICK_START.md for instructions and scientific limitations. No EXE is included in this source bundle. Local development environment lacks R and Windows; CI and real data validation are required.

## New in v0.2.1 — Bounded gap filling and terrain smoothing
Generate DTM remains unchanged. The independent **Fill gaps & smooth DTM** workflow can repair an existing GeoTIFF without re-reading the LAS/LAZ. It optionally estimates small locally bracketed gaps from original raster cells using circular inverse-distance weights (power 2), four-direction support and a minimum valid neighbor fraction. It never extrapolates indiscriminately or recursively grows the fill. A local bracket does not prove a cell is within the true survey footprint: inspect boundaries. Remaining unsupported cells stay NoData.

Choose Gaussian smoothing (now 0.75 m trial sigma), median, optional median-before-Gaussian, or gap-only. The optional maximum-change guard retains the pre-smoothing, gap-filled baseline when the candidate change is too large; it is not proof of feature preservation. The original raster stays untouched. Output includes gap-only DTM, provenance classification, final DTM, signed differences on originally valid cells, coverage and optional checkpoint comparison. New estimates are not direct observations.

The workflow uses disk-backed Float64 BigTIFF, fixed-size kernels and no resampling. Generation remains architecturally designed for >2.147 billion points, not verified at that scale; smoothing depends on raster size, not LAS point count. Large focal windows and multiple intermediate rasters may require substantial time and SSD space. No automatic resume or guaranteed complete hole removal.

Upgrade from v0.2.0 by replacing matching paths with the patch (no deletions), or use the complete source archive. Commit all files including .github and run the Windows workflow. App ID and publisher remain unchanged.
