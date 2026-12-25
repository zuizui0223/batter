# V2 gate A — exact taxon crosswalk and Q2 exploratory design

2026-12-02 JST. Pre-Q2 scoring design; previous v1 scores and exploratory phylogenetic evidence known. Sources are immutable commits 473f1ad6c417bf92aec479e448d379719f1450a3 (height_sdm, traits, tree archive) and 954712daf66579741ffc27b59f5c1e3da216a761 (R50 partition).
 
Crosswalk uses exact lowercase underscore names (no synonym inference). R50 point.csv blob 7de0187cee153b4de0cef4819b2b1c2e11014506; observations.csv 54708440540f9387f7f4e704e6de72755db9cfac; traits.csv f4411fbe5807e7962826f755873756435f03ccdb; expanded_node_ages.npz da1ca7f64e0633a12265c6dfad69e2f06e15d932.

| species | forests | R50 | wing+call complete |
|---|---:|---|---|
| barbastella_barbastellus |2| no| yes|
| eptesicus_nilssonii |2| no| yes|
| myotis_bechsteinii |3| no| yes|
| myotis_daubentonii |3| yes| yes|
| myotis_myotis |3| yes| yes|
| myotis_nattereri |3| yes| yes|
| pipistrellus_nathusii |2| yes| yes|
| pipistrellus_pipistrellus |3| no| yes|
| pipistrellus_pygmaeus |3| no| no|

57 layer rows, 24 forest-species panels in four EU landscapes; 11 panels for four overlapping taxa. All four have mass/wing/call complete. Aargau/Bavarian/Thayatal are within GVSM original latitude domain; Belarus_E1 (52.6758 N) is outside (51.6 N), so not admitted to structural geographic transfer. In-domain shared taxa with >=2 forests: three Myotis; P. nathusii only one forest. Cannot identify general region×species response or local structure×height with these data. Horizontal fine-grid raw pair archives (five pinned artifact IDs in eu/inputs.json) and continuous environmental grid still required; do not substitute slopes for occurrence intensity. Same-archive R50 conditional score supports prediction of relative record allocation, not occupancy. Verified prior partition README: phylogeny alone vs independent species 7.63% lower MSE (4/7 genera), provider sensitivity 5.67%; exploratory same-estimated-slope endpoint. Exact context partition percentage remains unverified.

## Q2 first fit
Use only 9 European v1 taxa, all 4 landscapes, all 24 panels. Height-only v1 basis, no canopy interaction; same effort/height kernel as model.py: t=(z-13)/10, t^2; each level mean intensity over its listed heights, multiplied by effort. Observed normalized counts, equal forest and equal species within forest weighting. Q0 beta=0. Q1 identity covariance with v1 penalty .02 common, .03/ns species. Q2 covariance (I + mean BM)/2 from 20 expanded-node-age trees using identical per-tree age scaling in traits.py; all 9 included if exact roster matches, no tuning; otherwise support stop. Same basis, penalty and training samples. Primary forest holdout with known species; secondary forest+species holdout (remove all occurrences of test species from training). Secondary diagnostic all four R50-shared taxa evaluated on same predictions; not independent. Sensitivity exclude Belarus and use the eight taxa represented in >=2 remaining forests; three overlap taxa scored separately. In-domain sensitivity is about geographic support only, not evidence of R50 vertical effects. Retain Bavaria. For each held-out panel score observed-share cross entropy, compare equal forest means and signs; no passes treated as independent replicates. Q2 must beat Q0 and Q1 in primary and sensitivity before considering adoption; four forests insufficient for a confirmatory/generalizable gate, report leave-one-forest influence and no forced adoption. Cold-start distinct. Verify covariance symmetry/PSD and optimization gradients, probability sums and independent objective replay. No new model maps or H1 claim until source support established.