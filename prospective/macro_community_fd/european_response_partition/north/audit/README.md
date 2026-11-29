# Direct matched-cell rank audit

Run from the analysis root after restoring the checksummed north and European input archives:

```bash
OPENBLAS_NUM_THREADS=1 python north/audit/direct_ranks.py
```

The tables contain aggregates only. Repeated observations and duplicated licenses do not multiply a species-cell within its provider/year/block. Excluding same-cell combinations is essential. Exact rank counting uses binary searches plus subtraction of same-cell ties. The script independently checks wins, ties, sample size and mean R50 differences against explicit cross-products in each stratum with up to 250,000 cell combinations.

| Other species vs P. auritus | Discovery P(higher R50) | North P(higher R50) | North uncapped comparisons | North blocks/providers | Northern single-provider deletion range |
| --- | ---: | ---: | ---: | ---: | --- |
| R. ferrumequinum | 0.6250 | — | 0 | 0/0 | — |
| M. daubentonii | 0.4314 | 0.4224 | 8,091 | 28/12 | 0.3997–0.4413 |
| M. nattereri | 0.6598 | 0.4964 | 2,406 | 14/4 | 0.4576–0.6432 |
| N. leisleri | 0.5157 | 0.4038 | 58 | 3/1 | — |

The adjusted discovery contrasts were all positive. For M. daubentonii the simple stratified rank comparison is already below 0.5 in the discovery area. Its raw northern direction cannot by itself establish that the adjusted effect reversed between regions. For M. nattereri the northern raw ranking is close to chance and 67.9% of its block-balanced estimator weight comes from one provider. For N. leisleri only four partner-species endpoint cells and one provider contribute. R. ferrumequinum passes the original all-latitudes inclusion criterion; the old northern receipt has one matched forest cell across the northern domain and none in the archive-disjoint north. In the southern discovery model support there are 19 direct combinations between this species and P. auritus. The model also borrows information from comparisons against other species.

All 928, 415 and 62 unique actual northern direct-pair endpoint cells fall inside the respective southern direct-pair min/max ranges of R50. Fractions inside southern 5th–95th percentile intervals are 90.1%, 89.4% and 95.2%. A nominal R50 value within the southern numeric range still comes from an extrapolated canopy product north of 51.6°. These checks concern paired **recorded** labels, and their uncapped counts intentionally differ from the frozen archive model's capped counts. The delete-one ranges are influence diagnostics, not confidence intervals. Row-specific zero/empty counts denote data support and missing estimates, not zero effects.
