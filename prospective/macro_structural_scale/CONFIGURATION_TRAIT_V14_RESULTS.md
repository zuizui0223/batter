# V14 — conditional mapped composition versus forest structural arrangement
2026-12-02 JST. Actual local execution following frozen CONFIGURATION_TRAIT_V14_DESIGN.md at a7b22bcce670ccf6c75e23f1f942fdd5120a4c84. New comparison on existing native environment, mapped range and trait inputs; not an independent field survey. Main unchanged.

## Support and estimand
Verified five source ZIP SHA256/CRC (native environment, availability, membership, V55B, V13). Replayed all 2530 V13 pair rows across designs, 1784 selected tiles, max Q error 2.22e-16. Exact moment-matched V13 pairs show insufficient variation in mapped fractions: guard24/32, 381 candidate-supported pairs, variable species-pair rows North America 5, East Asia 37, South America 14, Africa 41. Stopped exact-matched composition test. Separate regression-adjusted estimand frozen before model scores: all eligible local 96km tile pairs within the same 480km block, conditional on both endpoints >=80% known mapped states, at least one positive mapped cell, >=3 candidate taxa. Outcome is pair-centered signed difference in mapped positive fraction. Predictors are differences in geographic coordinates, 11 environmental means, supported-cell fraction, log structural variance, and Q (relative adjacent-cell difference); interact with pair-centered family and globally within-family-centered log traits. N=zero; G geography; B adds means/variance; C0 adds Q x family/mass; CW/CA add Q x wing/acoustic; CWA both. Equal region/block/pair/species weights. Training-only RMS scaling, ridge .1, no intercept. Repeated cells/taxa and conditioning on candidate sets preclude independent-pair or prospective occurrence claims.

| guard/min supported cells | rows | pairs | species | 480km blocks |
|---|---:|---:|---:|---:|
|24/32|164627|15361|89|165|
|24/48|128954|11658|87|128|
|12/32|177635|16183|89|171|
|12/48|136318|12077|87|137|

All four regional support gates pass; 2365 eligible tiles, zero degenerate Q tiles. Primary simultaneous genus/block cold-start support census: 120241/164627 rows scorable (73.038%, below 80%), 19/24/50/22 evaluable blocks by region. No cold-start fit executed; support stop.

## Held-out relative MSE reduction (positive improves)
| guard/min | split | CWA-B (%) | CWA-C0 (%) | CWA-N (%) |
|---|---|---:|---:|---:|
|24/32|block|-1.04215|+.15972|-6.79267|
|24/32|region|-.45660|-.19370|-40.11859|
|24/48|block|-.97496|-.50604|+.04271|
|24/48|region|+.45961|-.09569|-34.08048|
|12/32|block|-.80800|-.15694|-2.43637|
|12/32|region|-.89685|-.38133|-34.05691|
|12/48|block|-.69320|-.42258|+.24736|
|12/48|region|+2.93558|+1.44326|-122.67398|

Primary absolute MSE N/B/C0/CWA block .074562024/.078805504/.079754160/.079626779; region .074562024/.104000389/.104273273/.104475254. Primary CWA-B absolute gain conditional block-resampling 95% block [-.001639818,-.000134669], region [-.002821844,+.001554820]; CWA-C0 block [-.000157215,+.000446249], region [-.000733707,+.000272959]. Block-held-out configuration addition worsens baseline in all four settings; region-held-out CWA always worse than N. Apparent 12/48 regional increment over poor B does not establish prediction and does not meet regional consistency gate. Neither joint screen passes in any setting. No claim of universal absence of ecological arrangement response; potential range maps, spatial grain, conditional outcome and weak baseline limit inference.

## Independent audit and custody
All 2365 tiles and 211166 side-sharing neighbor edges recalculated using relational joins; overlap Q max difference 1.254552e-14. 320 summary/contrast/deleted-block checks max 8.326673e-17. Direct row matrix Cholesky fits (one block fold per setting, 3 nested models, 4 regions) 48 score checks max 9.714451e-17; 16 centered-support checks pass. Max original ridge gradient 6.331741e-17. First independent audit failed due to hash representation difference between NumPy-integer and Python-integer tuples when recreating fold keys; fixed audit integer canonicalization only, verified all unchanged scores. No model or gate changes.

Full local package batter_configuration_trait_v14.zip 121250 bytes SHA256 c528a3e68ac63def127c275ba959ed80bc2327c8c1640d6ca005fbf2cf366849, CRC and member SHA256 verified. Delivered in chat; not committed as ZIP. prepare.py d5fee25cd66bf1ea9ba13b6b7a49771d0ae9203129b8cbe832b9e2a7fbc102e2; support_all.py 898c051e119b15feb11ab0c175784a6b84b8a1914bcd2a76a7a2262e54b978cc; fit_v14.py 3d2dac1ec510f9f12a433ba607c70243e5184ffdf9951eaa60c221e9650d0dd6; audit.py 7f0e9c8600532a6e297a457667b8c275a9edacb33decab66cf7c013e4e4bd0df; result.json 59cfdf484d8d03a31c855266683fd31ebda9fa045c1ee1fda8002ca4515a96ae; block_scores.csv 838053e0adc48342012af3502446f6997008adad6d65417eba6e7ad4866eb954; audit.json 017bc163ea674d2243fd78239e409b14427bb86c95e0a32932cd969ff0e9fd4e. Anonymous scores and scripts only. Reproduction uses exact five pinned inputs, prior V13 support.py/run.py and archived metrics.

Decision: retain V13 environmental finding (same means/variance do not imply same arrangement). V14 does not support the proposed trait-moderated local map-composition response. Stop this repeated map-level configuration response model family rather than tuning weak predictions. Independent standardized surveys or movement data at appropriate resolution are needed for a biological configuration test. No main merge, no manuscript promotion.
