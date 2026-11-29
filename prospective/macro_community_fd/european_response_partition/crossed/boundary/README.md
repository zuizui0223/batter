# Direct comparisons across the latitude cutoff inside the same broad block

Of the ten species in the broader matched analysis, nine had comparable label allocations on both sides for the **same dataset, year, species pair and actual 200 km block**. Vespertilio murinus did not. All 36 pairs amongst the supported nine were represented. Four publishing datasets provided matching comparisons across six boundary-straddling blocks, yielding 253 dataset/year/pair combinations and 274 combinations after adding block. The south contributed 17,761 comparisons and 678 unique compared 1 km cells; the north provided 12,108 and 342. Weighting was equal across providers, then year/pair cells, then shared geographic blocks within cell; southern and northern total weights for every matched stratum agreed within 4.4×10⁻¹⁹. Within the same 200 km block, the northern and southern 1 km cells are distinct.

The Pearson correlation of the two estimated species slope vectors was **0.948**, with RMS slope difference **0.0853** log-odds units per 0.1 R50. The squared distance of 0.06547 did not exceed the 95% reference from paired block or provider resampling. Because the numbers of clusters were small, all count patterns were enumerated and weighted by their original multinomial probabilities:

| Unit | Complete resampling probability | Conditional Pearson percentiles (2.5/50/97.5%) | Fitted-point centered distance 95% reference | Conditional tail |
|---|---:|---:|---:|---:|
| Six geographic blocks | 84.0% (39,193/46,656) | −0.643 / +0.832 / +0.950 | 0.22630 | 0.388 |
| Four source datasets | 68.4% (175/256) | +0.643 / +0.893 / +0.967 | 0.11853 | 0.343 |

All six single-block deletions were estimable and had positive correlations (0.630–0.950). Three of four single-dataset deletions retained a connected nine-species comparison graph (correlations 0.840–0.912). Bootstrap samples and intervals are conditional on retaining a connected full roster; these descriptive percentiles do not establish universal positive alignment or regional equivalence. Refitting after removing all prior focal species was not part of this boundary test. Local changes in species composition, geography, weights and methods prevent assigning a causal explanation to any difference from the broad archive result.

Run from the parent European response directory after restoring the north/input raw archives:

```bash
OPENBLAS_NUM_THREADS=1 python crossed/boundary/run.py
```

DESIGN.md records the support-informed matching rule. Shared sampling functions are in crossed/input/prepare.py and crossed/fit/paired.py. The exports contain only anonymous cluster indices and species-level estimates.
