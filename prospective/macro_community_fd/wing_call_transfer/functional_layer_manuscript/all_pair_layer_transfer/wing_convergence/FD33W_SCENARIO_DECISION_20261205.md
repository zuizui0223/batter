# FD33-W — range-pool scenario envelope, 2026-12-05

**Decision: SCENARIO_DEPENDENT_MAGNITUDE_AND_HOTSPOTS; NO_OPERATIONAL_SDM_PROMOTION.** Distinct from FD26–29 (perturbing a fixed wing-trained q) and FD32B (environmental transfer gate): vary the conditional allocation model on the same fixed mapped trait roster and spatial support. Actual original source archive bytes accessed in local runtime; no new field observation.

Protocol ed5565b191fd79e1cef8bd083463b26392854176; compact input d45a878a4e470f30502774b102800a78001b5eb1, blob 4ff7af71c356080eb20f09a269184ac4b6def30e. Compact transfer 7958 bytes FNV1a32 0491d0f8, matched local bytes. Exact original 20-tree covariance from pinned NPZ via connector, field rows and digit means from pinned sources (all source blobs in input). Three ZIP CRCs plus original ZIP and member SHA256 hashes checked: PHYLACINE 15743585403, GEDI 15686265288, Crane 15069663941; compact 18-taxon physical measurements match original CSV exactly, 10 site geometries match both grids, foliage centroid discrepancy 1.78e-15 m.

Common training 18 taxa, 10 forests, 59 species-condition rows, 3267 captures, centroid support 11.41789556–15.56627941 m. Full-training forest/condition-centered ridge lambda1 relative log odds. Models: Z uniform; K BM; W K+FL/mass+AR/WL; D K+FL/mass+digit proportions; WD both; C D+centroid×K/FL/mass; I C+centroid×digit proportions. No absolute intercept inferred: solve common offset per cell for fixed upper share 0.25/0.5/0.75. Not an empirical estimate of upper occupancy or independent forecast. Original horizontal climate suitability NetCDF was not available in local runtime (connector returned bytes, direct raw network failed); use fixed range-positive equal species weights explicitly as a separate sensitivity, not replacement of the original horizontal SDM.

South America donor bounding rectangle: 988 parent cells with 43763 native profiles; >=10 complete 12 km native profiles 812 parents; all >=5 range-positive common taxa; after donor-centroid envelope 616 cells, 35109 native profiles, 9882 species-cell incidences, 17 mapped taxa (Artibeus jamaicensis not mapped on admitted domain), richness 7–17, 21 exact rosters. No nearest cell fills. Primary physical trait domain standardized log AR/WL (squared distance divided by axes), secondary digit ratios; no measured acoustic/diet FD here. Gamma equal-weight pool Rao, beta=gamma-w Qupper-(1-w) Qlower; report beta/gamma, not alpha FD or calibrated vertical biodiversity.

## Primary w=.5, physical FD

|Model|Median between-layer fraction (%)|
|---|---:|
|Z|0 (numerical <3e-14%)|
|K|4.271090|
|W|10.546388|
|D|10.007007|
|WD|10.441733|
|C|11.093355|
|I|11.136539|

Nonuniform-model within-cell max-minus-min range median 7.287162 pp, p10 6.275298, p90 9.661156, max 16.494516. W vs D Spearman .999894, K vs D .966326, D vs I .137166. W and D tie-inclusive top-quintile sets both 208 cells, Jaccard 1; D vs I sets 208/124, Jaccard .198556. All six nonuniform scenarios intersection 55 cells/union277. Ties at quintile included (values rounded 12 decimals for numerical tie convention), not exactly 20% of cells. Only 21 distinct rosters and spatially dependent cells; no independent-cell inferential tests. Largest identical roster 16 taxa/408 cells: D constant 10.0070%; I 5.7123–14.2329% over centroid 11.4266–15.5642 m. This is context variation imposed by the scenario, not a demonstrated vegetation mechanism.

## Upper-share sensitivity, physical FD

| Assumed upper share | K median % | W median % | D median % | I median % | Six-model envelope median pp |
|---|---:|---:|---:|---:|---:|
| .25 |5.8494|19.0713|18.6151|19.3808|14.0265|
| .50 |4.2711|10.5464|10.0070|11.1365|7.2872|
| .75 |1.9544|4.4747|4.0681|4.8351|3.0103|

For D, rank Spearman w=.25 vs .50 -0.311087, .75 vs .50 .997493; W vs D positive throughout, near-identical. Secondary skeletal domain w=.5 medians K3.9287%, W6.9867%, D8.4319%, WD8.4423%, C8.6418%, I8.7353%; K vs D rank -0.205336, W vs D .999898, D vs I .468104. Thus relative ranking stability is also trait-domain dependent.

Post-score joint sensitivity (not additional model fits): across six nonuniform models and three w values, tie-inclusive upper-quintile intersection physical 23 cells, skeletal22, union616 in both. Physical FD upper>lower in 615/616 cells for every nonuniform model/share, skeletal522/616; uniform null has identical layer FD. These are conditional scenario agreements, not empirical hotspots or actual upper-canopy diversity evidence. Envelope across all 18 nonuniform settings median physical17.81713 pp, skeletal12.87452 pp. Under unknown species-specific detectability the biological FD could lie outside these ranges; no probability/coverage interpretation.

## Numerical verification and outputs

Executed Python on the exact compact input and three original ZIPs. Max ridge normal-equation vs augmented least-squares coefficient discrepancy 1.0131e-14; allocation/horizontal mass closure 1.11e-15; pairwise Rao vs moment formula 5.33e-15; between-component identity 3.86e-15; min raw beta -6.66e-16 rounding only. Saved 207522 q rows and 25872 cell-domain-model-share FD rows. Independent readback of each saved FD row from q and trait moments max 5.7732e-15. No full re-extraction of field/digit/phylogeny in local runtime; transferred compact bytes verified against Git. Full local run script, compact input, all grid outputs, receipt and maps delivered as reproducibility ZIP in chat; original archives not redistributed. Main and operational SDM unchanged.

Next: evaluate the relatively stable direction of predicted upper–lower functional contrast against genuine held-site species-by-layer observations, comparing observed-assignment nulls on the same measured trait roster. FD31B cautions that earlier cross-sectional assignment excess is not broadly robust. Do not treat this scenario agreement as empirical confirmation. Avoid further forest-interaction tuning on the same observations.
