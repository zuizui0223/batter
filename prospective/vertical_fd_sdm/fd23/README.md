# FD23 — canopy geometry, top-space loss and foliage homogenization

Decision: `COMPLETE_CONDITIONAL_STRUCTURE_SCENARIOS_NO_CALIBRATION`. Frozen protocol `ddc9815934f77bb13ccaa81b8f4fe564e3b1c533`. No new biological fit, field observation, or calibrated forest-disturbance forecast. Prior failed validation gates unchanged.

## Design and main results
Original FD2/FD12/FD16 reference reproduced on 146 exact common-domain taxa (145 active) and 4042 cells, 134003 of the 167361 native forest input cells. Same F/A/T/I3 distances, original six P3 assumptions plus P0/P2. Absolute bins 0–80m at 5m; relative bins 16 per current canopy. Equal native-cell averaging before FD; equal species unless explicitly conditioning on surviving modeled mass. RH98 is a proxy, not independently measured usable airspace. A compresses height without changing relative niche; B removes all original modeled use above cH and conditions joint probability on surviving mass; B_eq renormalizes each species separately; C redistributes lost mass uniformly below cH. Neither B nor C predicts real population loss or behavioral response. Exact overlap integration directly from original bins for absolute B/C, separate relative rebinning; no sequential rebin approximation. Q is common-profile mixing, a purely algebraic control.

Equal-cell I3 beta/gamma percentages (reference P3):

|Condition|Relative|Absolute|Retained mass before redistribution|
|---|---:|---:|---:|
|Baseline|5.156891|4.346722|1|
|A75|5.156891|4.020048|1|
|B75|2.846827|2.235340|0.770704|
|B_eq75|3.207620|2.511756|0.770704|
|C75|1.999462|1.561077|1 after redistribution|
|A50|5.156891|2.990948|1|
|B50|1.308052|0.770153|0.564023|
|B_eq50|1.563067|0.891394|0.564023|
|C50|0.627011|0.355544|1 after redistribution|

Half-height A/B/C decrease absolute mean by 31.19/82.28/91.82% in reference. Six P3 relative reductions of absolute I3: A50 28.79–37.11%, B50 81.42–82.64%, C50 81.18–96.22%. C50 is not always lower than B50 (mass-operator scenario). Relative A unchanged exactly. B50 geographic rank rho .413667, top-decile Jaccard .017588; B_eq50 .793394/.480804. Thus simulated change of species weights under truncation substantially changes geographic rankings. Baseline absolute Australasia/Africa/Europe 7.017610/5.927937/2.846132%; B50 .835192/.587516/.317230%; South America B50 1.071011 (baseline 3.451097). Region rankings conditional on equal cell weighting and exact modeled roster; not actual future loss hotspots. All 4042 cells have lower reference B50/C50; A75 allows two small grid-related increases, so no general pointwise monotonicity claim for absolute bins. Mixing each species profile halfway with the common mean reduces beta exactly 75%, at fixed gamma and layer marginal. This is not a measured homogenization effect.

P4 is the stored FD3 two-site density model, held-study loss .519334 vs matched P3 .515495 (failed). No refit. D50/D100 homogenize each native foliage profile toward its own mean, preserving H and mean foliage. Absolute I3 5.891448% P4local, 5.860084% D50, 5.831755% D100/P4flat. Relative 7.008171/6.964954/6.924742%. The small modeled response is not evidence that foliage density is unimportant in nature. Do not compare P4 vs P3 as a pure effect. No new global calibrated SDM.

## Reproduction and checks
Inputs: all pinned ZIPs in `results/receipt.json`. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_fd23.py /path/to/archives`, then `python summarize_fd23.py /path/to/archives`, then `python plot_fd23.py`. Dependencies numpy/pandas/scipy/rasterio/pyproj/matplotlib/basemap. The initial implementation reuses the verified FD16 input reconstruction prefix, including evidence census; original source files not redistributed. Outputs `scenario_metrics.npz` G shape (4042,8,11,2,4,4), GD (4042,4,2,4,4); axis labels included. Undefined trophic ratios remain NaN. Regional summaries and map sensitivity are derived from identical cell support. P3 reference and all six scenarios, region/block5/10 and cell weights. GeoTIFF 25 bands EPSG:6933, NaN outside admitted support. 

58 manifest-member checks, 186525546 numeric/assertion scalar checks (includes 111408 explicit direct calculation checks on 40 sampled cells), max discrepancy 3.9968e-15. FD3 full-roster baseline/P4local/P4flat exact sampled replay, P0 and Q identities, direct CDF integration and explicit Rao calculations. Summary audit covers 2845568 scenario/domain/coordinate rows, 101050 raster readback cells, 15456 aggregate rows and 736 comparison rows; mass decomposition max error 2.2204e-15. These are numerical checks, not independent field evidence. Initial tool launches failed before file creation; FD3 manifest stored at fd3/manifest.json, path corrected. Initial absolute B/C75 rebin through new relative bins caused a small numerical approximation; replaced with direct original-bin overlap, reran all checks. Corrected B75/C75 absolute values 2.235340/1.561077%; half-height results unchanged. No change to frozen estimands. Compact code/results mirrored to GitHub; complete outputs in ZIP. No source masks redistributed. Main unchanged.
