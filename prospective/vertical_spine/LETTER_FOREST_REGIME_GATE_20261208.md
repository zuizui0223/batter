# Ecology Letters: forest regime support audit and model-comparison gate
2026-12-08 JST. Outcome-aware audit, not preregistration or independent ecological confirmation. Parent vertical-spine commit 26d26589d96e9b2c3a4cdab9be73e44b98eafbbb; no edits to main, existing manuscripts, fitted predictions, or operational SDM.

## Actual archive census (recomputed)
Input: prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv at 51ac6769d90101a1c5a75e80ed57738927feb6fe; blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d. Filter capture, exclude PedrasGrandes (different sampling years), require nonempty low/high, records>=5, tree_match=True, >=2 distinct taxa per forest-condition. Count exact species and forest names, not panels as independent landscapes.
Actual executed: 231 rows, 89 taxa, 16 forest labels; exclude Makiling and Palanan for Neotropical-only: 213 rows, 75 taxa, 14 forest labels. Exact measured traits+environment input JDF29_INPUT_20261205.json at 09f235c105f7e2f90dfa971b288a532b700e2dcc: 94 rows, 29 taxa, 10 forests (11 panels; Pinkaiti two conditions). This subset is Neotropical. Do not report 90 Neotropical species /16 forests. Do not silently equate the pooled inventory counts with numbers in other panels.

## Source/condition ledger
Broad habitat descriptors below are not a binary hydrology variable. U=explicitly nonflooded; M=pooled or mixed hydrology/vegetation; ?=exact hydrological status not established here. Only the explicit source-based U label is admitted to a strict binary regime column. Unknown is not unflooded. Counts are eligible archive rows; final column is exact measured input rows.
|Forest and condition|Eligible rows|Measured rows|Descriptor / hydrology admission|Source|
|---|---:|---:|---|---|
|Amana pooled|29|17|terra firme + varzea + igapo pooled; M|https://doi.org/10.1093/czoolo/56.4.469|
|BDFFP pooled|24|11|primary Central Amazon forest; ?|https://doi.org/10.1017/S0266467401001079|
|Caparu pooled|5|0|three mixed vegetation units including igapo; M|https://hdl.handle.net/1992/21935|
|Catuaba pooled|8|0|Southwestern Amazon forest fragment; ?|https://doi.org/10.3897/neotropical.15.e47641|
|Dzibilchaltun pooled|6|0|hydrology unresolved; ?|https://www.revista.ib.unam.mx/index.php/bio/article/view/683|
|Guacharacal pooled|5|0|tropical dry forest fragment; ?|https://doi.org/10.14709/BarbJ.12.1.2019.11|
|Madre_Selva pooled|12|7|primary terra firme, explicitly U|https://hdl.handle.net/20.500.12737/5171|
|Makiling pooled|10|0|Philippine rainforest, outside Neotropics; ?|https://www.philippinemammalproject.com/uploads/1/3/6/3/136372704/ingle__1993_.vertical_stratification_of_bats_in_a_philippine_rainforest.pdf|
|Mocoa pooled|10|5|three pooled plots, exact hydrology unresolved; ?|https://doi.org/10.31687/saremMN.26.33.01.09.e1131|
|Palanan pooled|8|0|primary tropical lowland evergreen forest, outside Neotropics; ?|https://doi.org/10.3161/15081109ACC2017.19.2.007|
|Paracou pooled|46|23|primary and modified habitat pooled, no hydrologic assignment; M|https://doi.org/10.5281/zenodo.4545052|
|Paranapiacaba pooled|5|2|Atlantic forest; ?|https://doi.org/10.34188/bjaerv4n1-010|
|Pinkaiti logged|12|6|logged Amazon forest; ?|https://doi.org/10.1111/j.1523-1739.2006.00526.x|
|Pinkaiti unlogged|11|6|unlogged Amazon forest; ?|same source, same landscape|
|RioDoce pooled|13|8|Atlantic forest; ?|https://doi.org/10.1017/S026646741700027X|
|Rio_Itaya pooled|12|5|bosque de colina (hill forest), no strict flood label; ?|https://hdl.handle.net/20.500.12737/2016 and https://doi.org/10.22386/ca.v7i1.266|
|SaltoMorato pooled|15|4|Atlantic forest; ?|https://hdl.handle.net/1884/41807|

Source crosswalk: manuscripts/forest_structure_resources/FIELD_SOURCE_LEDGER_v0.5.csv at dfc93f2fa563f37c7246b2d148568efcf0c39ded. Original accessible titles/abstracts and Caparu methods/results checked for the new classifications. Some other descriptors are inherited from the archived source ledger, not a new full-text verification. No claim that unknowns cannot ultimately be resolved.

## Caparu: potential independent landscape, but pair support stop
Mesa Velasquez (2005), native repository PDF https://repositorio.uniandes.edu.co/server/api/core/bitstreams/f684dda8-166f-42a3-b54c-0ddcbf891ca2/content, printed pp. 11–19, 27–34. Survey Sept–Dec 2004 as lake receded. Sample units combine Colina–Bajo de Cano, Terraza–Bosque de Galeria, Igapo–Zona de Transicion; the transition zone is explicitly nonflooded, hence no pure flood treatment. Two low and two high nets per unit, 12 nights each. Table 3 totals and results prose: colina 10 low/14 high; terraza 2/12; igapo 18/34, including unknown captures. In colina only R. pumilio (7) and A. lituratus (6) reach >=5 total; A. obscurus (3), M. macconnelli (4) and three singleton taxa do not. In terraza the maximum named-species count is 3, so no pair reaches >=5. R. pumilio total 11, colina 7, terraza 2, therefore igapo 2. At most one taxon can meet >=5 in both colina and igapo, hence no shared >=5 species pair across any two units. This bound follows from prose counts, without reconstructing ambiguous Table 3 cells. Screenshot attempts for pp.24 and 27 failed; no claim of image-certified table transcription. No new pair effect estimated and no zero imputation. Caparu is already represented as a pooled forest in the old archive; disaggregating it is not a wholly new archive. It is a distinct landscape relative to Amana but cannot validate the registered minimum-count contrast at current support.

## Existing model transfer (not rerun)
Parent TRANSFER_DECISION.md: C/P/T/E ordinary forest CE .722868/.589204/.575922/.586980; strict forest+genus CE .749069/.684297/.604438/.602186. T-P 11.67% strict gain; E-T -1.92% ordinary and +0.37% strict. P is a five-kernel random-effects model, not pure phylogeny. 5 strict folds excluded by convergence; 88/94 rows scored. Source-label results are a subset of forest holdouts. These are conditional recorded upper/lower counts, not calibrated occupancy, absolute height, or individual AUC. No equivalence claimed with undefined manuscript M0-M4. Acoustic source not an independent calibrated endpoint (PCC11 DECISION, branch analysis/acoustic-forest-transition-pcc11-20261208).

Independent-of-Amana exploratory matched diagnostic in EXTERNAL_DECISION.md at 1767e5044a78e1d8b39ca640c22c6c586932c5ab: 11 cross-guild vs 12 within-guild pairs/11 forests; error-subtracted variance 1.009851 vs .173457; all 11 single-forest deletions retain direction. Dependent pairs, no formal independent p-value, not evidence of flood-specific causation or resource measurement.

## Prospective candidate M2-M4 design (not executed; requires support)
Use an observation-aware conditional allocation q(s,f,z) with common stratum effort offset and identical training-only preprocessing across models. Use matched scored roster; horizontal suitability separate from the vertical allocation. Proposed naming, not a retroactive rename of C/P/T/E:
- M2 baseline: same random-effect kernels and measured trait bundle as T.
- M3 adds a prespecified guild x independently documented hydrological regime term, with no target-forest outcome-derived intercept/spacing. Do not label pooled Amanã as one pure regime or learn regime by its observed outcome. Candidate support rule (new analyst choice): >=3 independently sampled landscapes per regime and shared fixed guild species-pairs meeting existing >=5 count rule, with a >=10 sensitivity. For each held-out landscape retain at least two independent training landscapes of each regime; otherwise support stop. This rule is a minimum feasibility gate, not a power guarantee.
- M4 adds prespecified layer-specific resource availability (ripe-fruit quantity and height, or other appropriate directly observed guild resources) and habitat/observation covariates with known calibration. A canopy raster or plant diet fraction alone is not measured fruit availability. No M4 fitting without those matched predictors and validation data.
- Primary test forest-equal held-out cross entropy M3 vs M2, M4 vs M3 (strict forest+genus as complementary), same row set, both splits improve and majority of forests positive, all deletion sensitivities reported; source-aware calibration and uncertainty. Held-out observations only used for scoring, training-only transforms and hyperparameters. No AUC computed on pseudo-independent individual counts. Independent acoustic verification requires paired detector height/effort and observation model; taxa/measurement process distinct from frugivore capture data.
- Current gate: no pure flooded panel in pinned 94-row complete cohort; Amanã mixed aggregate and its already examined habitat-specific data cannot be used as independent validation. Even with its split, one landscape containing all three habitats does not estimate transferable regime effects. Caparu cannot supply matched qualifying pairs. M3/M4 new fit NOT EXECUTED. Continue source intake and rank-gap harmonization; use existing transfer and scenario results with scope labels. No tuning to make E outperform T.

## Reproduction of the census
Read the pinned CSV with standard CSV reader, filter as above, group by (forest, condition), retain groups with at least two distinct species, count rows/species/forests. For the 94-row input use rows exactly, count by forest/condition. This audit does not rerun earlier scientific estimators or certify all primary sources. 
