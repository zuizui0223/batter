# Seven-species refit with the single-provider taxon removed

This support sensitivity starts from the same archived pair sample as the ten- and eight-species fits. Remove every pair involving *Plecotus auritus*, *Myotis daubentonii*, or *Nyctalus leisleri* before fitting either region. The first two taxa were chosen after the previous regional comparison. The third was the only species in the original common network present under a single northern provider. The seven remaining taxa occur under at least two providers in each regional sample.

Rebuild weights, aspect-ratio projection and European endpoint standard deviations on the seven-species samples. The seven-species model still uses ridge 0.1, the same environmental variables and the same bootstrap rules. Estimate each region independently. Coefficients are relative to the seven-species mean, in log recorded-label allocation odds per 0.1 unit of R50. Draws must contain a connected network of all seven species. This check addresses conditioning on the sole provider for *N. leisleri*. Dependence on archive composition and measurement remains.

From the European analysis directory, after restoring the original data:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python context10/refit7/run.py
```

The same implementation governs both reduced-roster refits. The final validation compares all fitted point slopes with an independent dense design. Output schema matches `../refit8/`.
