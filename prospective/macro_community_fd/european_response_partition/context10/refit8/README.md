# Removal of both previously highlighted species

This exploratory influence analysis removes *Plecotus auritus* and *Myotis daubentonii* from both regional species rosters. The taxa were chosen after inspection of the earlier geographic comparison. Starting from the original capped pair sample, discard every comparison involving either taxon. Rebuild the regional likelihood, group/block weighting, centered AR nuisance projection, and training-region endpoint scales for the remaining eight species. Both regional estimates use the same new European reference scales and the original ridge penalty 0.1.

The outputs have the same schema and interpretation as the complete-roster fit in `../inputs/`. Only bootstrap draws containing all eight species in a connected comparison network carry coefficients. Northern *N. leisleri* remains restricted to one provider and three blocks in this eight-species network. This deletion changes both community composition and the mix of observations contributing to each fit. It measures sensitivity to deleting the two species' observations.

To reproduce from the European analysis directory after restoring original inputs:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python context10/refit8/refit.py
OPENBLAS_NUM_THREADS=1 python context10/refit8/check.py
```

The checks compare the full-data response vector for each region with a separately constructed dense design and group/block weights.
