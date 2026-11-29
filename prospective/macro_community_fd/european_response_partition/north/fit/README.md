# Joint known-species B2 refits

Use the verified legacy and northern inputs described under ../input/ and the unchanged legacy sampler under ../input/src/. Results are aggregated. Species-pair columns in the bootstrap and deletion CSVs are raw log-label-odds slope differences per +0.1 R50, oriented other species minus Plecotus auritus. Dataset labels are never embedded in the output CSVs. Cluster draws from the two regions use separate seeds; replicate numbers only align reproducible pseudorandom draws.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python network.py --workers 6
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python support_sensitivity.py --workers 6
OPENBLAS_NUM_THREADS=1 python validate.py
```

The primary three-contrast maximum-deviation intervals require all ten taxa in a connected sampled comparison network. Recenter each contrast on its all-data point and divide by its own bootstrap standard deviation, then use the 95% quantile of the largest absolute value over all eligible nominated contrasts. The northern provider distribution is conditional on retaining N. leisleri's single provider. This conditioning matters for the two Myotis species even though both occur under several providers.

The secondary support sensitivity retains the same ten-species penalized estimator, the same weights and the same draws. For partially supported draws, an absent nuisance taxon contributes zero rows to the data term. A nominated difference is released only if its two endpoints are connected by observed comparisons. Myotis-only bands use all draws jointly supporting the two Myotis contrasts. This diagnostic was added after inspecting support and the initial point estimates, without adding contrasts, changing covariates or tuning the model. Both resampling schemes condition on the archives and reference scaling. These approximate intervals concern the ridge estimator and do not correct for discovery of the four contrasts in the original European analysis.

Output files in result/:

- report.json gives the common-species network size, direct support of each nominated pair, full fit, primary intervals, and bootstrap convergence.
- support_sensitivity.json gives the endpoint-supported bands and deletion ranges. *_available_draws.csv retains each difference whenever both endpoints are connected; *_delete_one.csv contains all block/provider omissions.
- *_draws.csv contains every primary draw, its full roster/connectivity status, optimizer gradient, and released contrasts. A blank coefficient indicates insufficient support. An index in *_delete_one.csv denotes the zero-based omission in locally sorted IDs.
- validation.json compares sparse and independently constructed dense designs by weights, logits and estimated slopes, and replays the upstream overall held-out score using the original 14-taxon training data.
