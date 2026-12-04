# Forest context by skeletal wing shape — integrated decision, 2026-12-04 JST

**Decision: LANDSCAPE_CONTEXT_INTERACTION_GATE_FAIL.** Do not add these interactions to the operational SDM. No rejection of a local vegetation-clearance mechanism: study-site representative coordinates, landscape means, temporal mismatch, species- and layer-dependent observation process. No new field measurements. Previous conditional skeletal-trait advantage retained, not generalized to all contexts.

## Canopy and woody-fraction screen
Frozen design 5a29b8d849aec1795faca5dc5fa14f1bd1bf4570. Results are separate context_*.json files. Source forest inputs represent approximately 96.5-km Simard-2005 woody-pixel means (climate-assisted); finer canopy uses archived ETH-2020 ~5km site windows, >=20 valid points per cell and >=20 cells per site. Both are landscape proxies. Coarse primary 41 capture species, 130 species-condition rows, 13 forests and 881 pair-condition rows. Fine canopy 31 capture species, 61 rows, 6 forests, five strict-species folds. Models S=K+log FL; D=S+two digit ratios; C=D+context×K/FL; I=C+context×digit ratios. Strict forest/species held-out mean MAE:

| Context | Forests scored | S | D | C | I |
|---|---:|---:|---:|---:|---:|
| coarse canopy |13|1.657954|1.576108|1.586787|1.665824|
| coarse woody fraction |13|1.657954|1.576108|3.701861|4.518016|
| fine canopy |5|1.688369|1.319736|1.452662|1.683686|

Coarse-canopy strict in-range 11 forests D 1.697632 C 1.627850 I 1.702779. Woody-fraction strict in-range 11 forests D 1.403870 C 1.486592 I 1.500204. Fine strict matched subset 4 forests, weak positive change but insufficient support; cannot override primary. No tuning of threshold or scale.

## GEDI absolute vegetation profile
Downloaded prior V95B artifact 15686265288; actual local ZIP CRC, full ZIP and member hashes verified. 167361 complete 12-km profiles, 16 contiguous 5-m bands from 0–80 m, EPSG6933, 2019–2023. Exact containing-cell join to archived coordinates (13 SDM sites + Dzibilchaltun center from fine canopy table) gave 11/14 matches; excluded Catuaba, Guacharacal, Dzibilchaltun from this archive because no containing cell, not absence. No nearest-cell fill. Shot counts in matched cells minimum 773 to 5713 across sites. Full input profile values archived in gedi_profile_results.json etc. Source-specific design cae6e0d25daf9c8a9527a5a789944ef8289e6d46 before outcome scoring; source DOI 10.3334/ORNLDAAC/2339. Profile vector sqrt-normalized and centered/RMS-scaled on unique training forests. Fixed additional diagnostics lower 0–10m foliage fraction, integrated PAVD, foliage centroid. All same species/forest folds. Strict species primary 41 species, 121 capture rows, 11 forests, 865 dependent pair-condition rows. 

| Context | S | D | C | I | I better than C forests |
|---|---:|---:|---:|---:|---:|
| Full profile |1.686959|1.615197|1.688426|1.790604|2/11|
| 0–10m fraction |1.686959|1.615197|1.710928|1.795331|1/11|
| integrated PAVD |1.686959|1.615197|1.802736|1.968855|2/11|
| foliage centroid |1.686959|1.615197|1.663511|1.703806|4/11|

Full profile strict I vs D error increase 10.86%; I vs C +6.05%. All delete-one-forest gains negative for both, range C-I -0.116988 to -0.062140. Rank D 66.00%, I 53.92%. Neither main context nor any of the 16 strict-species context/scenario checks pass the joint gain/majority/delete-one gate. Scalar in-range primary results also fail. Audio unavailable (only two matched forests). Sensitivity including physical common roster, records>=10 and >=2 specimens does not rescue the gate. Reaggregation of all 472 scored GEDI folds from condition scores exactly reproduces archived MAE and rank summaries; S/D common-baseline MAEs across all GEDI context scenarios match exactly. This verifies bookkeeping and common support, not an independent model fit. Separate Python replay saved but full checkout execution not yet performed.

## Consequence
Current evidence supports a bounded skeletal-shape increment in the captured-layer prediction, not a demonstrated dependence on mean landscape forest structure. Native PAVD profiles are gridded plant-area-density means; they cannot quantify contiguous flyable gaps or local canopy/understory geometry of individual nets. Close repeat tuning on these same site-aggregate structure predictors. Cross-branch B46 also demonstrates source/design limitations (19/20 mist-net panels two strata, no species data in Basham curation); B47 targets original Hodgkison three-stratum data with measured clutter, not yet admitted in this branch. Next admissible empirical question is species-level matched vegetation and sampling height/effort, or within-forest contrasts with independently measured structural heterogeneity. If unavailable, retain explicit model scenarios and calibration limits. Main and existing SDM unchanged.
