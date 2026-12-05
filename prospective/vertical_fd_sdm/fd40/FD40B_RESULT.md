# FD40B — measured relative-height portfolio prediction: completed, gate false

Frozen FD40 protocol 4b4687acd8d49dedf7ffba58c6825676195eef29; continuation 1bbbdde95a8004d8e96839022a5bcb2fa51a965c. [Run 47473473185](https://github.com/zuizui0223/batter/actions/runs/47473473185) completed successfully, job 145527328683, artifact 15912901312, registry digest sha256:f7ca541c805144e3384fb3f9974585a5e5e62c7703640ffbff80208f009b4004. Full raw measured raster source hashes and FD40A support census reproduced; all original GLAD/WorldClim hashes verified. FD39 original 18 score rows and support replayed (1550 numeric values, maximum difference 3.802430289037706e-11). New run recorded 19089089 assertion elements; these are not independent observations.

## Scope
Same NWBS public survey squares and fixed FD39 folds, eight strict matched verified labels; fixed recorded list size and ubiquitous common pipistrelle. GEDI/ICESat-2 RH50/RH98 (DOI 10.3334/ORNLDAAC/2294), 1-km gridded relative return-height values, fixed 51°N switch. Sampled public footprint, no confidential location recovery; no interpretation as exact foliage density, local PAVD, actual flight height, abundance or occupancy. Prior FD38 and FD39 gates unchanged. Baseline B0 retains geography, effort, coarse climate, GLAD tree fraction/height/SD/entropy plus sampled RH98, measurement coverage and ICESat fraction. U adds taxon-specific mean and SD of sampled relative return-height ratio. L adds the ratio moments × lineage; F/A/WA add wing/acoustic/both interactions to L. Same penalty and conditional-set likelihood. 

## Held support and results
Primary: 199 sites / 184 rectangles, 50 fine blocks, 19 coarse blocks, eight labels; median sampled area support 28.98%, median ratio .1547. Strict: 129 sites / 125 rectangles, 41 fine blocks, 19 coarse blocks, eight labels; median support 39.88%. Both spatial designs score all admitted sites. Region holdout scores only 78/199 (39.20%) in five admitted regions; inherited South West omission, North East too few test sites, South East/London missing P. nathusii from training. Strict regional transfer zero supported folds. Thus region gate fails before biological interpretation. No relaxed thresholds or refitting by selecting outcomes. A total of 15 supported score rows, rather than the 18 required for all settings.

Primary penalty .1; higher conditional recorded-set log score is better.
| Sample-area threshold | Design | Sites | N | B0 | L | F | A | WA | U |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | space50 | 199 | -1.108372 | -0.942276 | -0.942750 | -0.944734 | -0.945236 | -0.946944 | -0.942040 |
| 0.1 | space100 | 199 | -1.141430 | -1.001353 | -1.002997 | -1.005399 | -1.011026 | -1.013060 | -1.003709 |
| 0.1 | region | 78 | -0.982154 | -0.868622 | -0.869323 | -0.872507 | -0.874094 | -0.877068 | -0.868895 |
| 0.2 | space50 | 129 | -1.064065 | -0.831893 | -0.832460 | -0.834588 | -0.835427 | -0.837450 | -0.831984 |
| 0.2 | space100 | 129 | -1.103093 | -0.951711 | -0.953630 | -0.956578 | -0.963274 | -0.965858 | -0.953592 |

U−B0: primary +.000236 / −.002356 / −.000273; 29/50 positive fine blocks and omit-one-block minimum −.000046, so no robust increment. Across supported settings positive 4/15. WA−L: primary −.004194 / −.010063 / −.007746; positive 0/15 supported settings. WA−B0 positive 0/15; separate wing/acoustic contrasts positive 0/5 and 0/5 at primary penalty. WA−N positive 15/15, but conventional environmental baseline already explains recorded-list information. No evidence of transferable incremental relative-return-height trait effects; failure does not establish biological absence of effect or prove lineage dominance. At primary penalty FD predictions (mean pairwise distance across the eight-label observed set) do not justify secondary promotion. Region support inadequate, sample coverage limited, coarse satellite metrics and recording/detection biases remain. No new biological validation from reusing NWBS. 

## Decision
FD40 numerical measurement support succeeds; conditional ecological increment screen fails. Do not continue tuning the same English recorded lists with other relative-height ratio thresholds. Preserve the new observation source and tested limitations. Future work should prioritize genuinely height-resolved observations or an independent survey using directly observed vertical vegetation profiles, rather than interpret these canopy proxy tests as evidence of animal vertical occupancy. Main unchanged.
