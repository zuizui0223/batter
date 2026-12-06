# MR8 matched wing / recorded-resource geography atlas

Completed2026-12-06 JST. Read DECISION.md for the scientific outcome and limitations.

## Reproduce from the bundle

Extract MR8_MATCHED_GEOGRAPHY_ATLAS_BUNDLE.zip and enter its MR8 directory. The exact two input archives and TDWG geometry are included, so the analysis does not depend on expiring workflow artifact downloads.

Python3.12.16 was used. Install the versions in requirements.txt, then run:

```bash
python code/mr8_matched_geography_atlas.py inputs outputs
python code/render_mr8_atlas.py outputs inputs/level3.geojson
```

The analysis checks source hashes/CRCs and support identities before calculating any output. It does not rerun MR1–MR7, B61 source construction or any null model.

## Output files

| File | Meaning |
|---|---|
| outputs/mr8_matched_pair_atlas.png / .svg | Same-pair geographic ranks of wings and recorded resources, plus rank difference |
| outputs/mr8_raw_disparity_atlas.png / .svg | Raw RMS wing distance and1−Jaccard resource distance with separate units |
| outputs/mr8_support_atlas.png / .svg | Pair counts and original co-range opportunity retained |
| outputs/area_summary.csv | All462 lineage×eligible-global-area support entries, raw means, ranks, sensitivity, coverage and flags |
| outputs/pair_area_audit.csv | All1,620 candidate rows, missingness and original/retained weights |
| outputs/matched_pair_area.csv | The521 exact matched rows used by both map metrics |
| outputs/pair_summary.csv | The52 unique matched pairs; species-fixed wings and contextual resource summaries |
| outputs/matched_trait_vectors.csv | The17 measured matched bat trait vectors |
| outputs/fixed_list_contrast_audit.csv | All5,226 original MR4 cross-group contrasts, endpoint matches and sequential attrition |
| outputs/result.json | Complete numerical result, input/output hashes and unchanged inference gates |
| manifest.json | SHA256 and sizes of every bundled file except this manifest |

Geographic ranks are separate within each lineage; rank gaps are not effect sizes. Gray areas lack a plotted supported value. Hatching (<5pairs or<4bats) is a display warning, not an inference threshold. A purple outline identifies a single species pair. n_eff is weight concentration, not independent replication.

The pairs and weights match between the two metrics within each area. Species/pair composition can differ between areas. The resource map also reflects reference-list changes across excluded broad groups; only each archived MR4 two-area diagnostic holds external lists fixed.

## Source pins

- b61b.zip SHA256:47c8c9b602ba65e91621fbcffc42da5231812c2423ddee76c3f199cabad13899.
- mr4.zip SHA256:8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb.
- level3.geojson Git blob:91104e5159e31f88154833a51d3b0d1c9271083f; tdwg/wgsrpd commit52da7828aba9d461dd133c27b3bd7a4407161f54.
- Frozen MR8 protocol commit:5604ac0e779f654b5848efa9019908b87a412640.
