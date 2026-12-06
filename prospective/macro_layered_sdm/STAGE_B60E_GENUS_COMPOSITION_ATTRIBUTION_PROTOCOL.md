# B60E — Taxonomic resolution of the saved composition gain

Exploratory attribution plan frozen before new genus/component values are computed, **after** the B60D total composition gain and support-only genus census are known. Date: 2026-12-06 (Asia/Tokyo). Incoming decision commit `b8ad1343c88a0c5296c724b5df4c698e0a5efc04`; repository `zuizui0223/batter`, branch `prospective/macro-foliage-richness-20261206`.

## 1. One question and one contrast

Where does the completed B60D conditional species-composition improvement occur: prediction of genus proportions, or allocation among congeneric species? Use the **single already fixed focal contrast** B=`CF_background` versus BR=`CF_both_R_background`. Do not add further models, compare the replacement model, fit predictors, or add hypothesis tests.

The known B60D squared-Hellinger errors are B 0.11627715777682403 and BR 0.10837525689888423, giving gain 0.007901900877939792 (6.7957%) across 27 nonempty botanical areas and six held level2 groups. B60E is an exact accounting of this known error change. It is not a new independent resource-prediction result, a phylogenetic null test, or a test of local coexistence, biological turnover or temporal change.

Genus is a fixed taxonomic grouping from the original catalogue, not a phylogenetic branch-length adjustment. B58H's unsupported strict genus/degree identity null, B60C/B60D's six-group broad support stop, and all earlier FHD/vertical conclusions remain intact. The eight-group minimum is not changed. There is no confirmatory adoption decision even if an attribution component is positive.

## 2. Immutable sources and fixed support

Verify archive SHA-256, byte size, CRC and unique required member basenames.

| Archive | Artifact | Bytes | SHA-256 |
|---|---:|---:|---|
| B58V atlas | 15977111477 | 41876971 | 61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1 |
| Completed B60D | 15986724165 | 208148 | 4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8 |

Required atlas member hashes:

- `fruit_held_area_forecasts.csv.gz`: `502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437`.
- `source_taxon_catalogue.csv`: `4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c`.

Completed B60D `result.json` SHA-256: `4e9c0a0e8bf8679e02f2490d761b228382f298e429a272a49f9c10d15d49c17b`. Verify all 20 B60D manifest members. Replay the fixed12 B/BR raw and projected values, observed weights, per-area composition errors, group errors and full composition contrast from that archive before reporting the partition.

The identical 12-species roster is represented in all 58 original held areas/11 groups. Only the original 27 observed-nonempty areas in six groups enter normalized composition. Keep all 31 excluded observed-empty areas in the support audit with the original undefined-composition reason; they are not new exclusions. Normalize the same `clip(raw,0,1)` projections used in B60D. Do not rebuild the original food-plant union, change food lists, or select species/areas by an attribution result.

| Genus | Fixed species |
|---|---|
| Artibeus | jamaicensis, lituratus, obscurus, planirostris |
| Carollia | brevicauda, perspicillata |
| Chiroderma | villosum |
| Glossophaga | longirostris, soricina |
| Leptonycteris | curasoae |
| Sturnira | lilium, ludovici |

Use the exact original catalogue genus labels and exact name normalization used in B60C/D (lowercase, underscore-to-space, outer whitespace only). The six genera form a mutually exclusive exhaustive partition of the fixed12 species. Four genera have multiple roster species; the two singleton genera have exactly zero within-genus Hellinger error.

The support-only census found 162 area×genus units in the 27 nonempty areas: 128 have positive observed and both predicted genus masses, while 34 have zero observed genus mass. There are no observed-positive genus cases missing under B, BR, or both. Of 108 units for the four multispecies genera, 105 are common-positive (Artibeus 27, Carollia 24, Glossophaga 27, Sturnira 27); three Carollia units have zero observed mass. These are accounting units, not independent replicates.

## 3. Exact Hellinger and product decompositions

For each retained area, let p_s be the observed fixed12 normalized mapped weight and q_ms the normalized projected forecast for model m. Define genus totals `P_g=sum_{s in g}p_s` and `Q_mg=sum_{s in g}q_ms`. The previously scored species error is

`H_species_m = 0.5 * sum_s (sqrt(p_s)-sqrt(q_ms))^2`.

Use the following nonnegative per-genus contributions without redefining a conditional distribution at zero mass:

`G_mg = 0.5 * (sqrt(P_g)-sqrt(Q_mg))^2`

`W_mg = sqrt(P_g*Q_mg) - sum_{s in g}sqrt(p_s*q_ms)`.

Then `H_species_m = sum_g G_mg + sum_g W_mg` exactly, up to floating-point tolerance. Within a single genus, the corresponding total contribution is `0.5*sum_{s in g}(sqrt(p_s)-sqrt(q_ms))^2`, not one minus a partial affinity. G is genus-proportion error and W is the genus-overlap-weighted within-genus error. Record numerical residuals; do not silently clip tiny signed residuals or alter components to force the identity.

For every area and genus, define positive gain as B loss minus BR loss. Thus `gain_total = gain_genus + gain_within`. The **within term alone does not isolate congeneric allocation accuracy**, because its overlap weight also changes between models.

For common-supported genus units with `P_g>0`, `Q_Bg>0` and `Q_BRg>0`, define

`a_mg = sqrt(P_g*Q_mg)` and `h_mg = 0.5 * sum_{s in g}(sqrt(p_s/P_g)-sqrt(q_ms/Q_mg))^2`.

Split the within contribution by the symmetric product identity:

`conditional_profile_gain_g = 0.5*(a_Bg+a_BRg)*(h_Bg-h_BRg)`

`overlap_weight_gain_g = 0.5*(h_Bg+h_BRg)*(a_Bg-a_BRg)`.

Their sum equals `W_Bg-W_BRg`. The first uses the same nonnegative symmetric weight for the two conditional-profile errors and identifies change in allocation accuracy among congeneric species under that weight. The second captures change in the overlap weight. These are algebraic components, not causal mediation effects.

Zero handling must remain explicit even though no support transition was found in the fixed inputs:

- If `P_g=0`, both within contributions are mathematically zero; conditional h is undefined, and product-split terms are zero without assigning h=0. Genus-proportion loss may remain positive.
- If `P_g>0` and both predicted genus masses are zero, W terms are zero; conditional h remains undefined.
- If `P_g>0` and exactly one predicted genus mass is zero, leave its h undefined and assign the exact `W_Bg-W_BRg` to a separate `genus_support_transition_gain`. Do not force it into either product term.
- If a model has zero projected total across all12 species in any originally retained area, stop the normalized comparison as PREDICTION_DEGENERACY; do not drop that model's area or use a uniform distribution.

The complete signed identity is therefore

`gain_total = gain_genus + conditional_profile_gain + overlap_weight_gain + genus_support_transition_gain`.

It must hold at each genus/area where applicable, each area, each held group and the full mean. The transition term is expected to be zero from the support census. Singleton genera must have zero within/product terms within numerical tolerance.

## 4. Aggregation and reporting rules

Retain B60D's averaging: sum genus contributions within each area, average areas equally within their held level2 group, and average the six informative groups equally. Do not treat 162 genus-area units, species pairs or 105 common-supported multispecies units as additional geographic replication. Keep genus-level tables on the same full27-area/six-group denominator, including zero contributions rather than renormalizing over the areas where a genus occurs.

Report the known total error/gain and the exact genus/within and symmetric-product components, all group values, positive/negative/zero group counts, and leave-one-group ranges for descriptive sensitivity. Use absolute numerical tolerance 1e-12 for identities and for classifying computational zero in the group-sign counts (positive above +1e-12, negative below -1e-12); retain unrounded signed values. Replay archived B60D values within 1e-11. These tolerances are numerical checks, not effect thresholds. The deletion ranges are not confidence intervals. Give component gain divided by known total gain as a **signed net-gain share**; negative shares and values above 100% are allowed and must not be called proportions of a positive whole. If a denominator is zero, leave the ratio undefined.

For each of the four multispecies genera, report the same signed component contributions and common-support counts, with no per-genus p-values or post-score taxon selection. Report the mean observed normalized mass covered by common-positive multispecies genera using the same area/group weights, so that conditional-profile attribution is not mistaken for coverage of all species. Do not create an extra observed-mass-weighted conditional-error endpoint; the fixed symmetric product split is sufficient for this attribution.

Do not add nectar, wing-Q decomposition, new taxonomic levels, model-column searches, pseudo-replicate tests, bootstrap intervals, portfolio shuffles or alternative transformations. No statistical test is added, and no existing failed identity null is replaced by a positive attribution.

## 5. Outputs, independent replay and closure

Save immutable receipts; exact species/genus mapping; support and zero-case audit; raw/projected/normalized fixed12 forecasts; per-area×genus model losses and product gains; per-area and group component tables; genus summaries using fixed denominators; replay/numerical checks; and machine-readable result with `all_attributions_descriptive=true`, `broad_transfer_status=SUPPORT_STOP`, `new_models_fit=false`.

A separate implementation must use raw archived forecast and catalogue inputs, explicit scalar sums/independent CSV parsing, and no main-analysis import. Verify original B60D composition values, both algebraic identities at every aggregation level, support/coverage counts, singleton behavior, all component tables and saved output hashes. Preserve protocol, main/workflow, authoritative result, detailed area/group/genus tables, independent replay/audit and ecological decision in the existing work branch. No merge/main change.

Close the attribution after this one contrast. Its purpose is to identify the taxonomic resolution at which the already-known prediction gain occurs, with its weight dependence made explicit; it cannot manufacture new geographic support or a resource-identity mechanism.
