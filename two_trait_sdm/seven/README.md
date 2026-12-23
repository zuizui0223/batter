# Forest-specific seven-layer extension • 23 December 2026

[Spatial array](forest7.npz) · [Tests](tests.csv) · [Aggregation sensitivity](weighting.csv) · [Manuscript extension](RESULTS.md)

![Validation and example](figure7.png)

## Data product

```python
import numpy as np
a = np.load("forest7.npz")
lat, lon = a["coordinates"].T
k = a["species"].tolist().index("carollia_perspicillata")
score = a["score"][:, k, :]     # location by height, relative scores
share = score / score.sum(axis=1, keepdims=True)
print(a["bounds_m"], a["outside_centroid"].sum())
```

17,007 locations × 18 taxa × 7 layers of 5 m, 0–35 m. NaN marks unsupported species-cells. The 1,800,211 finite scores sum over height to the previous horizontal score per supported species-cell (257,173 combinations). Locations inherit 481 horizontal parent cells. Native PAVD varies within parents. Of the locations, 871 fall outside the training centroid range (11.28–15.12 m), with 12,792 supported species-cells. The flag covers only this predictor. Values are scenario scores, not density, occupancy, or measured flight height. The two-layer product is retained. The 7-layer product has not demonstrated superior transfer.

## Reproduce

From this directory with Python 3.12, NumPy, SciPy, pandas, matplotlib. The committed inputs suffice. Original model branch febec4b28fd18d2af802072719ae5111ef844712, [data provenance](../README.md). For optional extraction, first recreate ../capture.csv per parent instructions and run python extract.py PATH_TO_MD2_NC PATH_TO_V24_SQLITE with system libnetcdf. Only the GEDI PAVD and cell indices are taken from the NetCDF here. No earlier bat height predictions are predictors. The forest records and effort ratios come from v24, with traits from bandwidth_v2. Ten eligible landscapes use archived GEDI cells (approximately 12 km, 2019–2023). Seven forest grid rows in the eleven-profile source table match the map grid exactly. Non-overlapping forests use their archived profiles for validation only.

```sh
export OPENBLAS_NUM_THREADS=1
python test.py
python checks.py
python project.py
python plot.py
```

## Model and evaluation

For each layer, use midpoint z standardized as (z−17.5)/15, local GEDI plant area volume density B centered over seven layers and divided by 0.1, and the PAVD-weighted centroid C standardized among training forests and clipped to ±2.5 SD. D and A are log digit ratio and log search-call bandwidth standardized across training taxa. Parameters follow the order below in parameters.json.

- fixed uses [z, zD, zA].
- shared adds [zC, B].
- joint adds [zCD, zCA, BD, BA].

Normalize linear scores over layers by softmax. Integrate the resulting mass with window weights proportional to layer overlap divided by window width. Predict upper share as the upper mean score divided by the sum of lower and upper means. This operator models relative encounter rates per unit effort, distinct from integrated upper mass. Primary split at 10 m is a working observation convention. Sensitivities use 5 and 15 m, plus approximate source windows in test.py. Actual net heights vary. In particular, open-ended bounds are truncated and the Salto Morato top is assumed. These scenarios do not reconstruct individual nets.

Minimize forest-balanced fractional cross-entropy with half the ridge parameter times squared coefficient norm, equal panels per forest and equal species within panel. Main penalty 0.1, alternative 0.5. Standardization and all fits exclude the evaluated forest(s). Predictions in held.csv are one-forest holdouts. Pair.csv uses simultaneous two-forest holdouts, matching species within panel comparisons, with ties excluded for rank. Average within panel comparison, then forest pair, then across pairs for each defined endpoint. In tests.csv, rank is within-forest ordering accuracy, stable and conserved are observed and predicted fractions retaining order, correct_both requires the right ordering twice. Change and magnitude are mean absolute shifts in absolute species separation conditional on observed stable order. Error is MAE of the signed shift, direction assigns half credit for no predicted change. All fractions are on a 0–1 scale. The n=10 comparison further filters the original eligible sample.

Three-layer diagnostics use equal nominal effort and condition predictions on three windows (Paranapiacaba 0–3, 4–7, 8–12 m, Salto Morato assumed 0–4, 4–8, 8–20 m). Endpoints overlap with survey rows, held out by forest. Sampling checks invert the effort adjustment before binomial or beta-binomial draws at fixed observed totals and reapply it afterwards. 2,000 draws per forest pair and scenario, reselecting stable pairs. Average conditional summaries within each panel comparison then forest pair. The rho values are assumed. Folds and species pairs overlap. These diagnostics are retrospective and do not yield independent replication.