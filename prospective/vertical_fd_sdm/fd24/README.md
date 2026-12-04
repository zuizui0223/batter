# FD24 — annual GEDI-conditioned vertical functional diversity scenarios

**Status:** complete conditional scenario calculation and numerical verification; ecological calibration gates remain failed. No inferred observed change in bat functional diversity or population abundance.

## Inputs and reproduction
- Frozen protocol `9a96a75ed124b53462bd598af2c61842b91ca7c0`, source correction `55fc88a54e6b5670f47b4f0c02eb9290dc220ea5`; parent FD23 `782d5727454f1bb712d0e364c19b32f2c14c5fc3`.
- Annual official GEDI RH98 vf, 12 km, 2020–2022, DOI `10.3334/ORNLDAAC/2339`, collection `C3043630107-ORNL_CLOUD`, run `47282938783`, artifact `15816194824`. The annual native ZIP, per-granule hashes and grid, and all required prior input ZIP SHA-256 hashes are pinned in `results/receipt.json` and `run_fd24.py`. The acquisition workflow and frozen protocol remain on the branch. Raw global rasters are not redistributed.
- Python, numpy, pandas, scipy, rasterio, pyproj (plot: matplotlib/basemap), and the source ZIPs in the receipt. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_fd24.py /path/to/input_archives 0`, then repeat for settings `1,2,3,4` and `5,6` and `7,8,9` (comma-separated integer indices); omit index for all settings. `python summarize_fd24.py /path/to/input_archives`; `python plot_fd24.py`. The initial sensitivity batch timed out after four settings; the remaining independent checkpoints were completed. No changes to scientific conditions. The script replays FD2/FD12/FD16 reference quantities before calculation. Array outputs carry axis labels: cell, scenario, condition, coordinate, domain, metric. A `NaN` fraction denotes undefined gamma=0, not zero FD.

## Support and primary results
Original FD16 common roster 146 taxa, 4,042 coarse cells and 134,003 source 12-km cells; annual input has the original 167,361-cell grid. Primary requires 2020/22 valid heights, baseline >=5 m, heights <=80 m, >=100 shots each, valid meanbse, and >=5 paired native cells and >=50% coverage per coarse cell. Of 71,003 eligible native cells within the FD16 footprint, 53,793 in 1,925 admitted coarse cells pass the coarse rule. Primary native-weighted mean RH98 20.3223099 to 19.9702491 m; equal-coarse mean 18.6472922 to 18.3196669 m. Mean cell-wise fraction of matched-2021 native cells with monotone three-year height sequence is 0.338233 (46,735 native cells with valid intermediate observations). Different annual footprints and sampling imply these are annual raster differences, not measured paired-tree loss.

P3 reference, equal coarse cells, integrated three-domain beta/gamma, absolute 5-m bands:

| condition | fraction (%) | relative change (%) |
|---|---:|---:|
| baseline20 | 4.025609 | 0 |
| A22 | 3.980024 | -1.132397 |
| B22 | 3.792835 | -5.782338 |
| B_eq22 | 3.862582 | -4.049757 |
| C22 | 3.358154 | -16.580224 |

A: preserve profile mass with affine height change; B: remove only modeled mass above H22 when H22<H20, otherwise use A, condition on surviving joint mass; B_eq: renormalize after pooling by species; C: uniform reallocation of removed mass to remaining height for each native cell. Range membership and q fixed. These are explicitly hypothetical responses, not biological effect estimates. Relative-coordinate A invariance is exact. B mean retained mass 0.941124 is modeled mass, not bat survival. Six P3 settings in primary yield relative absolute-coordinate I3 changes of A -1.25 to -1.07%, B -7.50 to -3.37%, B_eq -4.47 to -2.74%, C -23.09 to -9.17%. Every setting/variant in the 10 selection/screening sensitivity runs gives negative mean absolute I3 change for the four responses; this is conditional robustness, not a confidence interval. Screening changes <2 m leaves B -3.06%, C -11.48%; screen using the combined annual meanbse leaves B -5.52%, C -16.11%. Meanbse screens are heuristic, not significance tests. Count10 and no_count_threshold have identical support under this source product and other criteria; not independent replication.

## Verification and files
`summary_audit.json` reports 687,511,894 scalar source-replay/integration checks including 27,440 direct replay checks on sampled primary cells; max integration error 3.109e-15. All ten output sets independently replayed for support and reference CSVs, mass decomposition, P0 control, relative A and raster readback. 67,200 regional summary rows and 3,200 map comparison rows. 24-band EPSG:6933 GeoTIFF on original grid; outside admitted support is nodata. Maps are conditional on annual height differences. Full derived archive contains all cell tables, NPZ metrics, and summaries. GitHub contains code and compact results only. No change to main.
