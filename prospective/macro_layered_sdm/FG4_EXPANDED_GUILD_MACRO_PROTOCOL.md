# FG4 — Expanded, source-audited fruit-guild macro comparison

2026-12-06 JST. Exploratory continuation after the FG3 source stop. This protocol is frozen after an outcome-blind support audit and before reading the FG4 range outcomes or fitting FG4 models. FG1/FG2 results were already known; this is not an independent preregistration. Preserve the FG3 stop and all earlier results.

## 1. Fixed source revision

Use every CF/UF row transcribed from Delaval, Henry & Charles-Dominique (2005), Table I, p153, DOI 10.3406/revec.2005.1253, as the candidate roster. Preserve the original 12 CF and 6 UF labels and all historical names in the source ledger. Methods p151 describe food-resource guilds based on observations and literature, not directly measured feeding heights. The table uses UF while the p155 footnote prints GF; preserve this discrepancy. Do not infer labels for congeners or silently relabel the two unusual UF rows.

Match to the pinned NeoBat current-name food ledger and B54 range taxonomy, retaining a separate taxon-concept review. Exclude the historical French Guianan `Artibeus jamaicensis` label because its relationship to current `A. jamaicensis` / `A. planirostris` is unresolved. Do not transfer that label to another species. Require source-compatible name concepts for the retained species; this does not guarantee population-invariant diets or eliminate historical identification uncertainty.

Independently inspect Reis & Guillaumet (1983), DOI 10.3406/revec.1983.5084, the unnumbered Table II foldout between pp152–153. Its explicit `Piper aduncum L.` resolves the nomenclatural homonym in BPR125 only. Assign WCVP accepted plant ID 2559296 to the five BPR125 Piper-aduncum ledger rows, and append that ID's native areas from the already pinned FG3 WCVP candidate extraction. Do not apply the author to any other reference or use plant geography to choose an identity. This is a source-specific nomenclatural repair, not a new voucher determination. Leave the original B58F files unchanged.

Exclude both the complete Delaval classification reference BPR027 and Bonaccorso1979/BPR013 (a directly cited guild-classification source) from food lists in every fold. The five other references named in Delaval's guild-assignment paragraph have no matching bibliography entry in the pinned NeoBat corpus. Shared broader literature history is still possible; do not claim wholly independent literature provenance. Also retain the original twelve unsafe-reference exclusions and whole-held-level2 reference exclusions, built from all original source-site rows. A reference with any held-region site is removed for both training and held-area resource construction.

Baker et al.2002, Occasional Papers217, explicitly split Central American `Carollia sowelli` from the former `C. brevicauda` complex. Delaval's French Guianan label remains source-compatible, but some NeoBat food rows retain the old name. Conservatively exclude the 12 binomial frugivory rows labeled current `C. brevicauda` from Costa Rica (BPR031,088,117), plus the one Panama row BPR048 whose post-split identity is unverified. The latter is an uncertainty exclusion, not an assertion that every Panamanian individual is sowelli. Record exact ledger rows and raw IDs. Do not reassign these records to sowelli or exclude unrelated bat records from those references. These exclusions preserve all-fold support.

NeoFrugivory v2 and the verified Munster2011 records are an audited later intake. They are not part of this primary FG4 roster, food ledger or scoring. In particular, the raw NF Sturnira-tildae/Rubus-rosifolius row conflicts with Munster Table2 and must not be used. Do not add new food records after seeing FG4 scores.

## 2. Support gate and fixed cohort

Keep FG3 thresholds unchanged: each species needs at least three accepted native food taxa and at least 80% of unique eligible original plant names resolved in every geographically eligible fold. This measures name resolution, not dietary sampling completeness. Each guild needs at least three species and two genera. Select the intersection across all eligible folds without reading mapped outcomes.

The outcome-blind audit yields the same fixed cohort in both geographic frames:

- Canopy: `Artibeus obscurus`, `Artibeus lituratus`, `Chiroderma villosum` — 3 species, 2 genera.
- Understory: `Rhinophylla pumilio`, `Carollia perspicillata`, `Carollia brevicauda` — 3 species, 2 genera.

Primary geography is WGSRPD level2 79–84, with 25 areas and 1,094 parent cells; eligible held groups are 79,80,82,83,84, covering 24 areas. Sensitivity geography is 79–85, with 30 areas and 1,153 parent cells; add held group85, covering29 areas. An area retains the inherited >=5 parent-cell criterion. A fold needs >=3 held areas, >=15 train areas and >=3 train groups. Each frame needs >=24 areas, >=4 folds and >=80% held-area coverage. The one-area group81 remains a training-only group and is explicitly reported.

Do not alter the cohort or area eligibility on inspecting outcomes. Constant outcomes and train-constant predictors remain auditable; do not silently remove species or folds. A failed source/taxon gate stops scoring.

## 3. Outcome and external resource predictors

For each species and botanical area, the response is the mean of its pinned B54 binary mapped-range membership over the exact parent cells used in FG1. This is mapped horizontal range coverage, not observed abundance, local occupancy, feeding height or activity. Reuse FG1's saved area-level environmental predictors and verify parent counts and area keys. The B54 packed response array may first be parsed only after this protocol has been committed.

For each held region, construct one external native food set per species from the safe references outside that region. At every training and held area, own-resource fraction is the fraction of those accepted plants whose native WCVP distribution contains the area. Repeated records, synonymous plant names and repeated references do not weight a plant more than once.

Construct three comparators from the same six-species cohort and the same excluded references:

1. Background: native-presence fraction of the union of all six food sets, equally weighting unique plant taxa.
2. Opposing guild: arithmetic mean of the three opposite-guild species' own-resource fractions, equally weighting species.
3. Same guild: arithmetic mean of the other two same-guild species' own-resource fractions; exclude the focal species.

These are botanical checklist proxies. They do not measure local fruit abundance, height, size, phenology or realized diets. Comparator pools differ in taxonomic richness; their contrast is predictive and is not an exchangeability-controlled causal test of food identity.

## 4. Frozen models and contrasts

Fit a separate ridge regression for each species and held region. Environmental base CF13 is `bio1,bio4,bio5,bio6,bio12,bio15,within_entropy,between_js,horizontal_entropy,RH98,npp,x,y`. Use fixed penalty0.05 in mean-squared-error units, an unpenalized intercept, training-only mean/SD scaling, and removal only of train-constant columns (SD<=1e-12). Do not tune the penalty, clip predictions to[0,1], or select variables using held scores. Save out-of-range predictions as a diagnostic.

Fit these seven resource models on identical species, areas and folds: CF; CF+background; CF+background+own; CF+background+opposing; CF+background+same; CF+background+own+opposing; CF+background+own+relative-upper-half-foliage. The last model is a predeclared secondary structural comparison using FG1's original primary foliage axis only. Do not re-screen its four alternative height axes.

The primary contrast is `MSE(CF+background+opposing) - MSE(CF+background+own)`. A positive value means own documented food geography predicts held ranges better than the opposing guild's mean food geography. Report this separately for each guild and its canopy-minus-understory difference. Also report the ratio of the guild-aggregated gain to the corresponding comparator MSE; never average unstable per-species percentage gains.

Secondary contrasts are own versus background; own versus same-guild; addition of own conditional on opposing and background; and addition of relative-upper-half foliage conditional on own and background. Report the CF-to-own total increment only as context, because generic resource prediction was already studied in B58H/MR1.

First average squared error equally over held areas for each species-fold, then equally over species within a guild, then equally over folds. Do not weight by parent counts, individual records, food-list length or guild size. Save every species-fold loss and held-area prediction. Report fold signs and the minimum/maximum mean gain after omitting one held fold. Compare core and broad geography without promoting a favorable sensitivity to primary status.

## 5. Interpretation and verification

This is an exploratory held-region predictive comparison with only five primary folds, six species and four genera. Guild and genus remain confounded, and the two Artibeus and two Carollia are not independent evolutionary replicates. Do not permute guild labels, report naive species/area p-values, claim an isolated causal guild effect, or describe source-support success as biological evidence. Predictions may transfer poorly where environmental or botanical combinations differ from training regions.

Verify archive hashes/CRCs, the exact five scoped author repairs, source independence, all-fold species support, unique area-parent joins, disjoint train/held references, native fractions in[0,1], the range/parent census, ridge coefficients against an independent augmented least-squares solution, and loss summaries recomputed from saved predictions. Replay previously available FG1 species-area fractions solely as an implementation check after the outcome-read gate; do not use them to alter this specification.

## Immutable sources

- B58F artifact15970516029 SHA256 `467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e`.
- NeoBat artifact15970310725 SHA256 `9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1`.
- FG1 artifact15984406156 SHA256 `c3e8975deea6b4cf3ad35c560dc445a5df016605a358e823137e677b81c4f884`.
- B54 artifact15909063358 SHA256 `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`.
- B54 NPZ member SHA256 `dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8`.
- Canonical area-to-level2 map SHA256 `e7a56a8d0838b73b6697897e3b347c66cb8aa3b9d88e280df282477a6071f2cf`.
- Delaval full roster CSV SHA256 `8befe21301c282021fd90d154b7a1698f0913619d7c402bd59fdf2c254e67c41`.
- Reis Table II original-image SHA256 `81029d2d2ba044e959a26584accc966fb18ab3ee470928f93658cdd85f9962fa`.

Record this protocol's commit and all input/output hashes in the run manifest. Keep source-only support, outcome results and the NeoFrugivory intake audit distinguishable.
