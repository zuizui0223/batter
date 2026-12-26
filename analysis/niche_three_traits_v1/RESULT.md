# BDFFP-corrected joint trait analysis (2026-12-26)

## Summary
The capture upper-share center shows an independent positive digit-ratio association after controlling log peak frequency, log bandwidth and log mass. Full-profile width and environmental plasticity are not established. This is an exploratory follow-up to PR122, not an independent replication. No seven-level absolute-height SDM is claimed.

## DB integration
PR122 canonical layer_records SHA-256 2107f0831e00d74869a010c9d4d09280e2de09173ef9aec94fbf3cec965da45b. The new build hook applies the 185-row audited patch before CSV/SQLite generation, checks exact old/new cells and layer totals, and is idempotent. Tested on the local pre-122 and exact PR122 post-122 CSV: 185 then 0 changed rows, with exact parsed-table equality. Full historical DB rebuild requires upstream inputs absent locally, so has not been executed. Earlier vertical_niche_v1 and gedi_multilayer_expansion_v1 outputs are historical; do not treat their ambiguous-order sensitivity/exclusion as the corrected primary analysis. This new run reconstructs from the canonical raw table, including BDFFP in the all-capture multilayer sensitivity; its effort is unknown. Binary forest_species is unchanged.

## Center
17 forests, 38 species, 176 panel-species rows (31 species repeated across forests), captured, n>=10, all direct bone and three other traits. Within-panel equal-forest-weighted coefficients per SD of log traits, interval is max forest/species delete-one SE times t critical value:
| term | beta | 95% interval |
|---|---:|---:|
| digit ratio | 0.227 | [0.061, 0.393] |
| peak | -0.002 | [-0.189, 0.184] |
| bandwidth | 0.015 | [-0.140, 0.169] |
| mass | 0.056 | [-0.008, 0.121] |
Within-family digit ratio 0.267 [0.066, 0.468]; phylogenetic GLS sensitivity (16 forests, 35 taxa, covariance from mean 20 trees; not equal forest weighting) 0.165 [0.031, 0.298]. Excluding BDFFP: 0.222. Held-forest joint MSE .05753 vs drop-digit .07108 (19.1% lower); mass only .06741. Dropping peak or bandwidth slightly improves MSE. Acoustic complete-case panel (7 forests, 22 species): peak negative, -0.259 [-0.834,0.315], but not stable evidence in simultaneous four-trait model. Earlier acoustic marginal evidence remains distinct.

## Width
3+ native layers capture, 5 forests, 24 species/57 profiles; corrected BDFFP 28 rows, both panels counted as one forest. Known/published concurrent effort only 2 forests, 11 species/13 rows: primary gate fails. All-effort exploratory normalized variance has 51 profiles/23 species; joint digit -0.056 [-0.210,0.097], peak +0.016 [-0.314,0.345], band +0.089 [-0.225,0.402]. Conditioning further on center and center squared does not establish any trait. Raw SD phylogenetic sensitivity has negative peak estimate [-0.205,-0.007], but the raw SD is geometrically dependent on center, effort is incomplete, and normalized shape and conditional analyses do not support the effect. Held-forest shape MSE .03211 vs zero .01988. Do not interpret as proof of no biological effect.

## Environmental response
GEDI 30-m PAVD, 14-forest table, binary capture center with repeat species and panel/species fixed effects: 10 forests, 24 species, 91 rows, 11 panels. Interactions per SD:
| term x GEDI | beta | forest-jackknife 95% interval |
|---|---:|---:|
| digit ratio | -0.022 | [-0.261, 0.218] |
| peak | -0.166 | [-0.341, 0.008] |
| bandwidth | -0.045 | [-0.268, 0.178] |
| mass | -0.021 | [-0.094, 0.052] |
Peak interaction remains negative excluding BDFFP (-0.110) and excluding BDFFP/Pedras/Pakitza (-0.087); weaker, not confirmed. Held-forest within-panel MSE same 10 folds: species intercept only .05300; joint .05014 (5.4% reduction); drop-peak .06089, drop-band .04601. Peak is the leading candidate, not a supported independent environmental modifier. Acoustic and actual multilayer plasticity repeat-species gates fail: corrected multi capture center 5 forests/11 repeat species, normalized width 5/10. No inference for true ecological plasticity or detection-separated occupancy.

## Reproduction
From repo root: python database/build/patch_bdffp.py database/tables/layer_records.csv.gz; OPENBLAS_NUM_THREADS=1 python analysis/niche_three_traits_v1/run.py. All regressions are on common complete cases; no imputation. Historical files are unchanged. Source-sensitivity coefficients and phylogenetic estimates are post-fit diagnostics as recorded in PLAN. Results are based on ordinal sampled heights and survey exposure, not absolute flight altitude. Binary upper share is not a proper width measure. GEDI contemporaneity and detection may confound response. Forest holdouts predict relative within-panel contrast, not absolute occupancy.
