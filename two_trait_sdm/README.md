# Two-trait forest layer SDM • v1

[Article draft](MANUSCRIPT.md) · [Validation](performance.csv) · [Spatial test](mapped_test.csv) · [NumPy cube](cube.npz)

![Comparison and example map](figure.png)

## Inputs

Built on 3722dd3696d89fa08d1d69ace882ee80faae13ec. Use the v24 SQLite database produced by [the build](../.github/workflows/vertical-db-v24.yml) from artifacts 17630219027 and 17631298051. No changes to the [prospective test](../prospective/vertical_db_integrated/bandwidth_v4/README.md). Prior [rank/guild analysis](../prospective/vertical_db_integrated/bandwidth_v3/README.md), [digit provenance](../prospective/vertical_db_integrated/bandwidth_v2/README.md), [call provenance](../prospective/vertical_db_integrated/bandwidth_v1/README.md). Only key, family, HDC status and the two log traits are read from scores_with_ratio.csv.

Download the [MD2 archive](https://github.com/zuizui0223/batter/actions/runs/47493129538/artifacts/15920803303) and extract multidimensional_sdm_v2.nc. [Horizontal model documentation](https://github.com/zuizui0223/batter/blob/d2c5cd72950225e32e5fd27b936d37399b3d9524/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v2/README.md). Retrieve [forest_H.csv](https://github.com/zuizui0223/batter/blob/456f2f754ad0b667d614c20fd45ed0918462c734/prospective/heldforest_horizontal_wing_fd/forest_H.csv) from the pinned branch. Input hashes are checked. Use Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17, matplotlib and system libnetcdf. Run in this folder with the DB and inputs in the working directory.

```sh
export OPENBLAS_NUM_THREADS=1
python model.py integrated_v24.sqlite ../prospective/vertical_db_integrated/bandwidth_v2/results/scores_with_ratio.csv forest_H.csv
python atlas.py multidimensional_sdm_v2.nc forest_H.csv
python figure.py
```

## Read the projection

```python
import numpy as np
d = np.load('cube.npz')
lat, lon = d['coordinates'].T
i = d['species'].tolist().index('carollia_perspicillata')
lower, upper = d['score'][:, i, :].T
```

The complete projection needs no upstream download to read. Floating point NaN means outside support. Coordinates are degrees in latitude, longitude order. Rows of allocation.csv hold natural-log traits and fitted upper shares. The horizontal field is legacy_horizontal_full. Forest vectors were checked against matching archived values on overlapping keys. The atlas is a full fit. Spatial evaluation uses out-of-fold shares. Only mapped_test.csv restricts the forest test to mapped taxa. spatial.csv also admits Artibeus lituratus. The two errors after TV are absolute errors in upper-minus-lower weighted mean log traits. Gains are positive for lower MAE or higher ordering accuracy relative to each comparator. Threshold sensitivities use independently selected panels. All results are exploratory.