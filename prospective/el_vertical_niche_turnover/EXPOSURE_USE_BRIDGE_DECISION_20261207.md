# Regional structural exposure versus observed vertical allocation variability
2026-12-07 JST. **NO_ROBUST_POSITIVE_BRIDGE.** Exploratory follow-up to the existing macro and local results. Not independent field replication; no earlier successful models refitted.

## Design
Locally frozen protocol SHA256 965932ee474e07307defd49a49c92e4fb71d3b72442a22da8dc31a919abb2c28. Original archives batter_vertical_db_v1.zip (3b3fa6acf702a7445ba1e6297ae200a192f3200b9a45b1fc711716d5380a81d8), v72_all_band_exposure.zip artifact 15596925442 (ff880d4e6426109384efc78e7c9c6af06129682f164347fce2039429f691ece0), and bat_ordering_noise_and_scale_transfer.zip (6ac1ea33bda8e941319f5d168a505323f50a1806b8ee74496207795673e7d5d0) rehashed and CRC checked. South America window from original V4 code; exact taxonomy, positive effort, integer capture counts >=5. 207 rows/73 species/13 coordinate-supported forests, 203 rows with macro exposure. Each comparison two congeneric species present in two forests, >=3 shared species from >=2 other genera as common-change anchors. 90 panel-pair x species-pair rows, 13 species pairs, 17 species, 7 genera, 11 forests. Compare absolute effort-adjusted log-odds change after subtracting mean nonfocal-genus change, cap30 and .5 pseudocount. Equal genera, species pairs, forest pairs, panel pairs in succession. Exposure is the observed mean within-96km PAVD lower-half-fraction variance of the regional mapped footprint, not realized niche width or measured capture-site vegetation.

## Results
| Setting | Score | Signed difference in absolute residual log odds (high exposure minus low exposure) |
|---|---:|---:|
| Primary | .477377 | -.402375 |
| All 3 raw/normalized spatial weight variants (same order) | .477377 | -.402375 |
| Uncapped | .503846 | -.394854 |
| min10 (18 rows, 5 genera, 6 forests) | .462500 | -.148318 |
| min20 (6 rows, 3 genera, 3 forests) | .944444 | +.605055 |
| Median anchor | .345181 | -.408525 |
| No anchor | .533996 | -.278613 |

Genus omissions .390273–.556939, forest omissions .362698–.506944. Genus scores Artibeus .424969 (67 rows), Carollia .25 (8), Dermanura 1 (1), Phyllostomus .166667 (6), Saccopteryx 0 (1), Sturnira .5 (6), Uroderma 1 (1). Whole-taxon within-genus exposure permutations 9999, inclusive +1 upper rank .5671. Existing regional additive species/panel predicted probabilities matched exactly to count/effort keys for 164 rows. Conditional count draws 4999 per scenario, no refits: binomial median .463784 upper rank .4688, rho=.05 .498757/.5524, rho=.10 .497488/.5516, fitted rho=.072242 .495273/.5460. These are plug-in reference diagnostics, not calibrated tests of actual behavioral plasticity. 1/7 gates passed (min10 genus support). Preserve positive min20 descriptive result and all negatives. No ecological equivalence or independence inference; primary matched roster small and strongly taxonomically uneven; no observation correction separating actual behavior and detection.

## Reproducibility
Local archive bat_exposure_use_bridge_20261207.zip SHA256 f37c2d8aac29f18c96a3deb1f087244b98f2d0b5e1d6295cb5a0596ba22b660d, 1183608 bytes, 23 members, CRC pass. Contains exact extracted sources, protocol, run.py SHA256 9941deffa16aab587650250925abca5c592499c9c13bdcfdfffec0c352c5a970, verify.py fa8cb3347dc18575d62c5dddde76704551bea82bd30c3e2e22ed9c812c91baad, receipt.json 9358b6f1b50f8a7128057cec37e8435c18a2dc515f9a852740c296ac87e76b0d, audit.json 58993c092354d2f1770f4a420d9de4b909a27be1df054dc9f3182f2e7b3b6476, summary.csv 48e718cac6e1c36bbb32246de6a962ffb54fd67e7b02a18e38413f57b05d6f0b, null_summary.csv fc6e27b343e9661ea04a2851db4ff8815dab8eae2638a7a01d2be4fe65f0f26d, manifest.json 06b0ad48e1d0d5aa74a7989254b9508765a2f6ddc7702097a9356f0eed9d8853. Independent literal matching/observed score/nested weights/omissions/null recount/row-key audit: 16589 checks, max absolute error 3.55e-15. No independent stochastic replay, nuisance refit or original map/raster re-extraction. This remote file is a decision receipt, not the complete local archive. No main merge.

## Manuscript
Retain physical mapped exposure scale results V97/V100/V102 and observed-only extent comparison. Do not claim mapped environmental heterogeneity predicts realized vertical niche variation. No robust positive biological bridge; avoid retuning the same archive. Stronger mechanistic story requires independent location-matched vertical behavior or calibrated observation/availability data.