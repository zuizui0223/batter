# Functional-axis spacing and GEDI structure in repeated species pairs
2026-12-28; PR135 frozen PCA, PR132 public GEDI expansion. Main #131–134 already merged; PR135 retargeted to main without merging. Canonical forest_species, traits, species, relatedness, native profiles and both GEDI summaries verified byte-equivalent to main by Git blob hash. New analysis on PR135 head. No new vertical observations, no canonical modifications.

## Ecological design
Use PC1 from the frozen 79-species functional space (large digit III/V, low peak frequency, narrow bandwidth; 62.7% trait variance). Compare same-method, same-guild, same-family species pairs across forests, oriented high minus low PC1. PC1 gap is the difference in frozen PCA scores, not a newly standardized SD. Signed upper-share contrast preserves direction; absolute contrast is spacing independent of direction. Primary model conditions on pair FE (time-invariant identity, ancestry and trait differences), panel×guild×family FE, forest-balanced weights, and PC2/PC3/mass differences × GEDI upper30 (30–35 m PAVD per frozen landscape SD). Estimate PC1 gap × upper30. No direct effect of canopy density identified in two-way FE model because panel FE absorbs it. Approximate 95% intervals from max(delete forest, endpoint species, dyad SE), all deletions rank-valid; p raw unless indicated. Joint model is a rotation of trait interactions, not evidence of synergy or new independent trait observations.

## Primary signed directional spacing
| Focal group | Forests / species / repeat dyads | PC1 gap × upper30 beta [95% CI] |
|---|---|---|
| Fruit capture | 12 / 13 / 47 (150 pair-panel rows) | +.162 [-.381,.705], raw p=.525, Holm p=1 |
| Aerial acoustic | 3 / 3 / 3 (9 rows) | below gates |
Pooled capture 12 / 16 / 50: +.166 [-.319,.651]. Fruit coefficient remains positive in every single forest (.118–.356), endpoint species (.0007–.289), and dyad (.092–.235) deletion; evidence imprecise. Before panel-pruning, 47 fruit dyads across 13 forests and 5 aerial acoustic dyads across 5 forests recur; the latter does not meet coverage gates. Do not infer relative guild-specific slopes from different support/methods.

## Secondary: widening irrespective of order
Fruit absolute upper-share gap (same comparison): +.304 [-.032,.639], raw p=.0715; every forest (.271–.444), species (.253–.382) and dyad (.272–.340) deletion positive. Pair-FE-only model +.324 [-.060,.709], raw p=.0911; common absolute-gap environmental term +.040 [-.094,.175] evaluated at mean available dyad trait differences. Thus suggestive trait-dependent widening rather than evidence of uniform widening; no difference-of-effects test between signed and absolute outcomes. Neither is confirmatory.

Sensitivity of PC1 gap × environment on absolute gap (exploratory; raw intervals and p):
| Environment / support | Beta [95% CI] | raw p |
|---|---|---|
| Upper30, n>=10 | +.304 [-.032,.639] | .072 |
| Upper30, n>=20 | +.412 [-2.472,3.295] | .750 |
| Upper30, exclude BDFFP | +.272 [-.071,.614] | .107 |
| 20–30 m, 5 km | +.275 [-.133,.684] | .166 |
| 20–30 m, 2 km | +.272 [-.029,.572] | .072 |
| Upper30 + lower PAVD interactions | +.356 [.046,.667] | .028 |
| Pgap | -.376 [-.809,.058] | .083 |
| PAVD trough (layer-dip proxy) | +.376 [-.446,1.198] | .336 |

The lower-layer-adjusted model's upper30 PC1 interaction is positive on every forest/species/dyad deletion; lower interaction +.263 [-.251,.778]. This is an unadjusted secondary result across many sensitivities, not an isolated confirmatory detection. More restrictive n>=20 leaves 9 forests/10 species/25 dyads and one or more endpoint deletion changes sign; substantial uncertainty remains. Approximate-coordinate exclusions do not change capture fruit data. Directional signs for upper density and pgap are consistent with denser canopy / less open landscape, but not causal or uniquely distinguishable; pgap is not measured geometric clearance. Upper30 and 20–30 m measures are not interchangeable. New 7-bin quality gate vs original 6-bin summary support inherited; spatial matching at landscape scale.

## Rank and species-level checks
Equal-dyad descriptive means, per pair/forest averaging over panels:
- Fruit capture: 47 recurrent dyads, 21 with observed sign switch, higher-PC1 species higher in 62.5% of non-tied within-pair forest occurrences (average of pair-specific proportions), mean signed gap +.093. 33/47 unadjusted pair-specific signed slopes positive (median +.158), while arithmetic mean -.139 dominated by extreme slopes from small between-forest density differences. 27/47 absolute slopes positive (median +.043).
- Aerial acoustic: 5 recurring dyads, 1 observed sign switch, 70% agreement, mean signed gap +.127. All five pair-specific signed slopes negative; only 5 dyads / 7 endpoints and non-independent; descriptive, not a guild difference. Static phylo GLS PC1 × upper30: capture fruit +.085 [-.283,.454] (13 forests / 16 species), acoustic aerial -.324 [-1.485,.837] (6 forests / 13 species). Repeated species FE fruit +.155 [-.225,.535] (13 forests / 13 species); acoustic 5 forests/7 taxa below gate. These are associations of observed upper shares, not actual stable rank or individual plasticity, sampling error may produce apparent switches. No direct detection or capture efficiency model.

## Native width remains unresolved
Native known/equal effort repeated species capture fruit: 3 forests / 3 taxa; acoustic no repeated same-family comparators after pruning. Even unknown/nonconcurrent effort capture fruit 6 forests / 7 taxa below gate. Width not reconstructed from binary proportions. No inferences about true 3D spread or behavior.

## Conclusion
PC1-related absolute functional niche separation may be more expressed in dense canopy among co-occurring fruit bats. No primary adjusted effect; do not conclude high-PC1 species consistently increase altitude or that competition drives separation. The strongest ecological candidate is trait-dependent spacing (not fixed rank), with an opposite descriptive aerial direction requiring more repeated data. Next expand repeated native multilayer captures/recordings and incorporate effort/detection uncertainty before asserting ecological mechanisms. This is not predictive evaluation.

Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/functional_axis_gedi_spacing_v1/run.py. Uses frozen scores and prior source code definitions, reproducible full coverage/effects and rank tables. Initial run failed due to forest index/column ambiguity after joining; reset index, replayed. Extended the prespecified secondary absolute-gap outcome to the same sensitivity panel, after initial primary results; label those secondary/exploratory. No primary design change.
