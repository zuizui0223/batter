# U8A — paired seasonal allocation and observed FD: decision (2026-12-06 JST)

Protocol and exact trait subset frozen at 5a0104fd5d92d2ce8b2ff02af17f738811c24084. Actual Python run on hash-verified original archives (Erasmy artifact 15792713595, Yoh 15797840283; exact outer ZIP/inner ZIP/CSV SHA256 as prior B28/B29). Trait subset Git blob 846801fb9ef29ceb14492e86eb246429184d489d verified against committed file. Original observations previously recovered, not new field campaigns. Exact nominal species-code labels, no absent-row zero filling, no aliases or imputation. Distinct observation units: Erasmy minute-interval activity index, Yoh passes; no pooling with each other or with Amanã captures. 

## Primary paired support
Erasmy 388 source sessions; 49 complete six-detector plot-date sets, 294 sessions, 1192 exact-label activity records. Both seasonal windows available in 8 plot-structure contexts before count filter. After >=5 in both windows: 7 species-context pairs, 5 contexts, 3 plots, 3 labels, 146 early/181 late activity counts; mean TV .1952662975860319. Held-plot prediction only 4 pairs, 4 contexts, 3 plots, one label. No meaningful multi-species transfer or FD support.
Yoh 2664 original positive rows, 72 observed stations. Four explicitly positive season-stratum cells: 100 species-station pairs/35 stations before count cutoff. After >=5 in each season: 92 pairs, 33 stations, 2 locations, 9 nominal labels, 26167 early/14926 late passes; mean TV .26918113223516626. Held-location scoring common support: 73 pairs, 33 stations, 2 locations, 7 labels, 24959 early/13983 late passes. Selection on both-season positive observations and totals means conditional diagnostic, not forecasting occurrence, absences, total activity, or unconditional species roster. No actual detector uptime or local vegetation control.

## Early-to-late transfer
N = smoothed early allocation unchanged; C = common donor shift; S = species-specific donor shift shrunk toward common (number of donor groups/(number+2)). Whole plot/location held; same scored rows across arms. Hierarchical equal weights. No target late allocation in training. CE in nats per observed activity unit (equal species/context/blocks, not raw count weighting).

|Campaign|N|C|S|S vs N improvement|S vs C improvement|
|---|---:|---:|---:|---:|---:|
|Erasmy|.8911540693|.8681463176|.8822398675|1.000%|-1.623%|
|Yoh|.8344142601|.7224628162|.6795972914|18.554%|5.933%|

Yoh TV N/C/S .2830303431/.2479589706/.2384750061. CaboFrio CE N/C/S .9105966806/.8033867560/.7322062934; Dimona .7582318396/.6415388764/.6269882895. All seven specified Yoh settings give positive N-S and C-S gains, but only two held locations in the same landscape, and earlier and later surveys also differ by time/year. Erasmy common S-C fails; strict threshold sensitivity also reverses N-S. Frozen cross-campaign predictive transfer gate not met.

|Campaign|Setting|Paired rows|N CE|C CE|S CE|
|---|---|---:|---:|---:|---:|
|Erasmy|primary|7|.8911540693|.8681463176|.8822398675|
|Erasmy|cut1|30|1.0724183107|1.0610816222|1.0979378405|
|Erasmy|cut10|5|.8911540693|.9255423550|.9138434389|
|Erasmy|pc025|7|.9184529236|.8961882291|.9249509207|
|Erasmy|pc1|7|.8692292973|.8468294466|.8501136754|
|Erasmy|three_height|7|.8911540693|.8726975090|.8851136005|
|Yoh|primary|92|.8344142601|.7224628162|.6795972914|
|Yoh|cut1|100|.8287119864|.7323383076|.6997222146|
|Yoh|cut10|82|.8104613335|.7122002284|.6769498924|
|Yoh|pc025|92|.8424096181|.7291888246|.6851172324|
|Yoh|pc1|92|.8212225465|.7114097891|.6707122098|
|Yoh|include_edge|95|.7750523495|.6981712723|.6490905590|
|Yoh|held_transect|92|.7839368149|.6726123944|.6304978042|

Post hoc descriptive directional check, not additional preregistered test: among primary paired rows, species-by-location mean canopy shares (stations equal within transect, transects equal within location) CB rises .3794→.8977 in CaboFrio and .5777→.9572 in Dimona; P5 .3102→.6280 and .3994→.6839. MRN decreases .4000→.3333 and .7589→.6899, but just one CaboFrio station. PG and SB change signs across locations. Not a universal height shift, and no ecological interpretation of ambiguous PG code or individual-level detection.

## Observed FD support stop
Neither campaign has a primary context with >=5 matched trait species. No cross-campaign FD gate passes (wing false, PF false). Erasmy: single 2-species wing/PF context B/T .159785733→.315789474; these fractions coincide algebraically for two taxa. Yoh: no eligible wing FD context at >=2, PF 10 contexts (3 with 2 taxa, 6 with 3, 1 with 4), 2 locations, mean early .141790965→late .070254744, change -.071536221; mean absolute change .126586547. PF predicted MAE on 6 shared-support contexts N .169772885, C .141865240, S .110395214, no >=5-taxon context. Identity-distance (taxonomic, not functional) FD on 25 contexts .209409751→.104463996; six >=5-label contexts .091280592→.058302034. Held prediction strictly >=5-label support only two contexts and S worse than N (.030420269 vs .028458002 MAE). Do not promote any FD result as calibrated or general; no zero fill or lowered gate after outcome.

## Audit and reproducibility
Actual run.py SHA256 fe8b89c19dd5b123e333ea4f5415df939d04e63ee813fd8fa3f0594d8074e55d. Full result.json SHA256 f25b90106aaf25b8707a782f27ac76015edca31db95e4088426544c8be35bb28. Local ZIP U8A_seasonal_allocation.zip 122191 bytes SHA256 c03a30952d138f63c569f5fc219caf347ecf4624e86c90e55d39e2d8dfd38c7c, CRC checked, contains code, trait subset, derived tables, all 13 scenario results, manifest and audit. Original archives not included; retrieve exact artifact ZIPs and run python run.py INPUT_DIR OUTPUT_DIR. Independent CSV score/donor-count/fold-identity replay: 10441 checks, max numeric discrepancy 8.88e-16, 586 prediction rows, 287 observed FD rows, 229 FD prediction rows. Not an independent refit or original source extraction. Initial run stopped on duplicate hold keyword in export, metadata merge only fixed, numerical run then completed; no estimand/model change. Code/full outputs in user package, not claimed committed as raw files.

Decision: retain the conditional within-study seasonal prediction improvement for Yoh; do not claim general seasonal rule, trait mechanism or calibrated true 3D use. FD multi-region support fails. Next distinct priority: obtain adequate matched trait coverage and original replicated season-by-height tables with actual uptime/effort, preferably a new campaign with several independent sites and measured traits. No more tuning same sparse Erasmy cohort. No atlas/main update.
