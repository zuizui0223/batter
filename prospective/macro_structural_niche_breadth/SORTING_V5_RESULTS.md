# V5 directional species allocation — 2026-12-02 JST

Executed own macro analysis on original 167361-cell grid, not field-paper reanalysis. Frozen design cb7fbecf87e1455cefc4a0ef705efe760fcd0bce. Four pinned input archives and exact grid/membership/trait hashes checked. Local executed package macro_directional_sorting_v5.zip, 42627183 bytes, SHA256 e43435c64f3b60efe882052c7286d1728bf9e3175e15338b6e8158cffcde7cfc, ZIP CRC and all member SHA256 verified. Delivered in chat; not committed as a full archive. Member hashes run.py 930e74a5a211a2fa21e25f1041aaff3363607d92b7bad778f7ca5aaebd11affc, receipt.json df0970c5b50a7faff2a5fe4b9f3c640fd8732bfcd92c1fae5160af6b43253df6, support.csv fd764a4f3c9515bd9d7f0bfee04766bd5657ac931a1987abcb356cb734923326, audit.py e0702fff2c539ffdf6c71fc678f1736c6aa747049808a2aa182c9b795f026231, audit.json 2683136a39e4398b6c9122f54dbdd304c33d6ad1087bbd9ae1534d3a7f31749c. All 40 folds/400 model evaluations (including neutral) complete. No changes to analytical design after outcomes. Two failed command invocations before code creation (tool argument and unsupported streaming execution), corrected without changing model. Independent regrouping of 176 model scores/contrasts max difference 1.11e-16; max optimizer gradient 2.22e-7; exact support census replay. All input/swaps checked, no duplicate keys.
 
## Support
Guard24: 31801 unique admitted cell pairs, 87889 swaps, 5 regions. Within-family 13129 cell pairs/22282 swaps/114 blocks/92 species/8 families; between-family 28297 cell pairs/65607 swaps/135 blocks/101 species/13 families. Scope cell pairs overlap. Guard12: 56209 unique pairs, 171504 swaps; within 23541/41561/137 blocks/96 species; between 50411/129943/158 blocks. Australasia support stop. Potential mapped distribution, 122-species trait pool, not observed communities. Neither cell pairs nor swaps are independent.

## Scores
Gain in log score (nats, higher better), each scope separately fit, same rows/weights within model comparisons. N neutral -ln2, G directional geography x family and trait descriptors, C G plus climate/cover/PAI; C0 like C without within-family-centered wing/acoustic descriptors (includes family identity and centered mass); CS adds residual height/PAVD. Spatial: test blocks excluded but other blocks of same target region allowed in training, not a target-region-only fit.
| Guard/scope/split | C-N | C-G | C-C0 | CS-C |
|---|---:|---:|---:|---:|
| 24 within spatial | -.000499 | .003435 | .006665 | -.001847 |
| 24 within region | -.120914 | -.120509 | -.100936 | -.015305 |
| 24 between spatial | .122360 | .039894 | .036389 | .000211 |
| 24 between region | -.106670 | -.033072 | -.023422 | .007131 |
| 12 within spatial | -.001293 | .000289 | .005608 | -.002724 |
| 12 within region | -.044625 | -.050046 | -.034578 | -.013234 |
| 12 between spatial | .058436 | .029377 | -.006051 | -.011814 |
| 12 between region | -.134007 | -.065477 | -.056312 | -.002883 |
Primary between spatial C-N conditional block reference [.066799,.175456], 4/5 positive regions; C-C0 [.012482,.063240], 5/5; C-G [-.000350,.077727] 3/5. Guard12 between spatial C-N [-.005155,.115701] and C-C0 [-.032774,.018361]; no robust trait addition. All predeclared joint screens fail in all cohorts. C/CS below neutral for every region-holdout aggregate. Neither vertical structural increment nor ordinary environmental increment passes frozen screen. Do not attribute regional variation to specific drivers or equate failed transfer with no ecological relationship.
 
## Same cell pair diagnostic (post-result, no refit)
Guard24 9625 common cell pairs/85 blocks/5 regions: spatial C-N within +.003445, between +.030333; C-C0 -.000862/+ .002416. Region C-N -.134076/-.228044. Guard12 17743 common pairs/114 blocks: spatial C-N -.023532/+.048252; C-C0 -.015747/-.007678; region C-N -.067171/-.132119. Rescoring same cell pairs substantially attenuates between-family primary spatial gain and shows why separately supported cohorts cannot be treated as causal comparisons. Same pair scores still involve different taxon swaps, fits, and potentially block fold assignments.
 
Decision: mapped between-family allocation has a limited spatial-holdout predictive signal, not general transferable directional sorting; regional, taxonomic and support composition affect its predictability. Trait increment not robust to boundary guard and support matching. V4 additive taxonomic-margin result remains the stronger descriptive evidence, not a mechanism. No claim of independent measured species pools, environmental filtering, 3D flight path, actual co-occurrence, or occupancy. Do not tune V5 after these scores. Next independent macro question: quantify whether geographic availability constraints alone predict mapped family turnover (with disjoint calibration blocks and matched climate support), not further rescue fits to this endpoint. Main unchanged.
