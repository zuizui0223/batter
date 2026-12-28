# Functional prey portfolios: bat traits and vertical activity

**Decision:** the known prey functional portfolio adds predictive information to recorded vertical activity across five existing forests, but its incremental value beyond prey-order composition and an end-to-end trait-predicted food surface are not established. Signals for DV/relative prey body size and acoustics/prey dispersal are promising and conditional on data coverage, not general mechanisms.

## Source expansion and exact taxon linkage
- Logghe et al. (2025), Northwestern European arthropod life histories and ecological traits, DOI 10.15468/75g5z9, version 1.1, original Darwin Core archive from Belgian BIF IPT. 4,874 source taxa, 10 orders, 4,874 body size values, 4,604 forest habitat codes, 2,823 dispersal codes. Literature/expert compilation; size anatomy may vary by order, dispersal is **within-order proxy**, habitat is association rather than adult flight height. For noncommercial scientific use, attribution to Logghe et al., license CC BY-NC 4.0. Not a collection of newly measured local prey. Source tables not bulk-redistributed.
- Cook et al. (2025), Traits data for the butterflies and macro-moths of Great Britain and Ireland, 2024, DOI 10.5285/dbc7cc17-cbbd-49dd-bab4-8e8855768d66, OGL-UK-3.0. Original dataset 968 taxa, 894 strict two-word species strings, 891 with valid documented forewing min/max intervals. Midpoint length not direct flight speed; no inferred dry mass used. 749 eligible recorded broad breeding habitat labels, not adult flight habitat. Distinguish size percentile from forewing length.
- Gossner et al. (2015), DOI 10.1038/sdata.2015.13; data DOI 10.5061/dryad.53ds2, 1,230 source taxa via archived public traitdataform RData, 1,229 strict names. Categorical cross-life-stage stratum labels exactly matched 29 prey/20 bats, only eight bats with >=3 prey. No numerical heights assigned.
- BatPest 1.0.1 DOI 10.5281/zenodo.7821119, existing canonical extraction only. European records restricted by documented geography: 1,384 unique bat-study-country-prey-order rows, 32 bats, 415 strict prey name strings, 36 studies. One order-conflicting row rejected for each independently matched source. Logghe: 614 strict matches, 143 prey, 30 bats; Cook: 484, 97, 28. Study-equal means within bats, no dietary biomass or true prey absences. 24 bats have >=3 Logghe size matches (median exact portfolio coverage across all 30 = 43.1%); 22 have >=3 dispersal matches (median coverage 21.3% across 28). Pest-target sampling bias persists; no geographic co-occurrence implied merely by same name.
- Newly recovered original diet data used as separate external test: Andriollo et al. 2021 DOI 10.5281/zenodo.5076026, 3 Plecotus species, 282 prey-positive samples, 592 exact prey names, 3,987 unique sample/species/prey/order records; blank-control label excluded (5 rows). Bourlat et al. 2023 DOI 10.3897/BDJ.11.e111146.suppl2, Zenodo 10142005, N. leisleri, nine genetically species-confirmed samples, 356 exact prey names, 759 unique sample/prey/order associations after marker dedup. Count occurrences only, not read abundance. No raw sequences redistributed. Training uses only existing European BatPest, excludes focal genus.
- Cistrone source already in PR158; 23 trapped prey names, eight trait-matched; 305/1,123 observed insects matched (ground 115/826 = 13.9%, canopy 190/297 = 64.0%). Strong asymmetric coverage, cannot equate missing trait data to zero food.
- Scherrer et al. DOI 10.1016/j.baae.2026.151882 supplemental DOCX recovered, nine tables of summaries/analyses, no native paired plot × stratum × taxon rows. No new local forest added. Attempts to retrieve unneeded/other original data with server restrictions/timeouts logged; no invented inputs.

## Trait -> prey traits (matched European species; smaller MSE better)
Within-order size percentile center; forest and dispersal centered by source order averages. Fixed ridge, held genus, matched support.

| Endpoint | n species/genera | Mass | Mass + DIII/DV | Mass + acoustics | All |
|---|---:|---:|---:|---:|---:|
| size_center | 21/9 | .014269 | .011386 | .017926 | .014929 |
| dispersal_center | 20/9 | .017902 | .017968 | .015877 | .015232 |
| forest_center | 21/9 | .017739 | .017800 | .016178 | .016152 |
| forewing_log (Cook) | 19/8 | .013511 | .014883 | .014446 | .015339 |

- Size: both digits vs mass +.002884 MSE (20.2% reduction), 7/9 genus wins. Adding DV conditional on mass, DIII and acoustics: +.001719, 8/9 genera, genus-equal +.002101, delete-genus +.001519 to +.002615. Adding DIII conditional on other features: +.000114 species-equal but -.000065 genus-equal. This endpoint's DV signal reverses on stricter >=5 prey and >=2 studies (16 species/8 genera, DV increment -.000221; digits vs mass -.000252). Independent Cook forewing length does not reproduce this signal. No stable separation of DIII and DV functions yet.
- Dispersal: adding acoustics to mass+DIII+DV +.002735 MSE (6/9 genera); on stricter cohort 13 species/8 genera +.002347, 5/8 genera, genus-equal deletion +.001360 to +.002779. Forest endpoint analogous +.001649 in primary but reverses (-.000917) under stricter coverage. Acoustic traits predict the documented dispersal proxy, not measured prey speed. Family holdout technically runs but only 5 scored species across 3 families for primary size due minimum training support; do not infer broad phylogenetic transfer.
- Independent molecular diet set (4 species / 2 held genera): joint size MSE .002753 vs training mean .002851 and mass .004132, small weak improvement over mean; joint dispersal .014348 vs mean .010626, forest .024000 vs mean .022384. No independent broad transfer demonstration. Distinguish genus-excluded crossfit from independent dietary-study data. Full results, including blockwise distinct cohorts, in trait_gains.csv and independent_predictions.csv.

## Macro vertical association: five existing European forests
Post-primary exploratory extension defined before fitting these responses. Tier A two-layer acoustic records, positive counts >=5, nominal equal relative effort; 25 bat×forest pairs, 11 species, five landscapes (Aargau 7, Apennines 4, Bavarian 4, Belarus_E1 2, Thayatal 8), 76,126 source-coded recorded events, no inference of bat abundance. Raw sampling-unit identities/detectability not uniform. No A+/A2 duplication or newly claimed forest. Focal holdout removes entire landscape; colder design additionally excludes focal genus from vertical and all diet-training folds. Matched complete cases and equal forest weighting.

| held-forest comparison | gain in log loss | improved forests | deletion range |
|---|---:|---:|---:|
| direct + documented 3 prey traits vs direct | +.02307 | 3/5 | +.00609 to +.03492 |
| documented 3 prey traits alone vs intercept | +.02831 | 3/5 | +.00927 to +.04539 |
| direct + trait-predicted portfolio vs direct | -.02702 | 2/5 | -.03508 to -.01728 |
| direct + trait-predicted portfolio vs direct + crossfit mean | -.00422 | 3/5 | -.01213 to +.00286 |

Cold forest+genus observed increment +.00469, deletion spans negative, predicted increment -.02684; cannot claim transfer to unseen genus. **Post-fit ablations:** observed dispersal trait alone adds +.02530 vs direct (4/5, positive deletion range), whereas size -.00535 and forest -.00332. Matched prey-order fractions alone add +.02733 (4/5). Adding all three documented functional traits to direct+order yields -.00863 (2/5, negative deletion range); thus independent predictive gain beyond taxonomic composition is not established. In cold forest+genus, order gain -.02804, order+functional increment -.03553. These are exploratory small-data comparisons, not independent replicates.

## Local resource bridge (Cistrone, one survey)
Four exact acoustic taxa with usable independent prey size profile (Barbastella barbastellus, Cnephaeus/Eptesicus serotinus, Nyctalus leisleri from independent original raw diet, Pipistrellus pipistrellus). 44 paired positive species/plot, 19 held plots, 697 passes. Nominal nights/traps not actual effort hours; conditional recorded canopy-pass share and no abundance interpretation. Trap matches only 8/23 taxa and 27.2% of individuals, strongly layer-skewed. Fixed kernel on trait-known prey size similarity (not a measured preference function), source-coded openness difference, same total known prey control. Adding documented size weighting vs total only worsens by -.00908 (6/19); joint predicted diet vs total -.00326 (11/19); joint vs mass-derived prey profile +.00094 (14/19), but joint vs mean +.000063 and deletion range spans zero. No diet bridge established. Real prey-size distributions and local prey availability/selection still need data.

## Next gate
The useful pattern is shared with fruit-eating PR154: species-level known food traits improve held-forest vertical prediction relative to direct bat traits, whereas the mechanically predicted food portfolio is not yet accurate enough. In this insect pilot the taxonomic comparator explains at least as much. Prioritize measured local prey sizes (especially ground-layer Diptera not matched by current trait DB), and independent multispecies forest resource surveys with paired dates, trap effort and actual acoustic uptime. A full horizontal climate × resource × vertical flight-accessibility model is explicitly not fitted.

## Reproduction and provenance
Source URLs, SHA-256, documented failures in acquisition_receipts.json and input_receipts.csv. Source acquisition successful for the five admitted taxon/diet sources; no failed byte substituted. Raw public archives not bulk-republished; exact links, aggregate and prediction tables included for noncommercial scientific research with source attribution as above. From repository root after downloading the named source files to a directory:
```
python -m pip install pandas numpy scipy openpyxl rdata
OPENBLAS_NUM_THREADS=1 python analysis/prey_functional_traits_v1/run.py --sources /path/to/source_files
OPENBLAS_NUM_THREADS=1 python analysis/prey_functional_traits_v1/forest_transfer.py
python analysis/prey_functional_traits_v1/validate.py
```
Gossner coverage requires rdata 1.1.0; if absent it is explicitly omitted. Independent score audit also verifies diet portfolio aggregation and exclusion of Plecotus blank controls. Post-fit forest transfer and taxonomic/endpoint ablations clearly distinguished from primary pre-fit plan. No canonical DB edits, no new workflow run, no main merge; all analyses executed locally.
