# FG6 — Audited food-source and roster extension of the fruit-guild macro comparison

2026-12-06 JST. Continue from the completed FG5 result commit `02a5729f1afbf2169326434b01077c6fede06c05`. This specification is fixed before reading the new Sturnira tildae response, fitting any FG6 model or calculating any FG6 ecological score. FG4/FG5 outcomes and the previous food-coverage bottleneck are already known. This is an exploratory extension, not independent confirmation or a confirmatory preregistration. Preserve all earlier data, decisions and results.

## 1. Objective and fixed comparison sequence

Test whether the understory guild's own-food predictive advantage over opposing-guild food is descriptively consistent after adding independently audited food records and one eligible understory genus. Keep the successful FG5 fractional-logit model, numerical implementation and geographic design unchanged. Assess the canopy guild and the between-guild contrast separately.

| Label | Code arm | Cohort and food inputs | Role |
|---|---|---|---|
| A | `baseline6` | Saved FG5 fractional-logit six-species predictions and old foods | Immutable baseline, no refit |
| B | `munster6` | Same six species, new positive Munster2011 records; old Solanum holds retained | Isolate the added primary study |
| C | `updated6` | Same six species, Munster2011 plus two source-scoped BPR158 Solanum asperum Rich. assignments | Isolate the documented author reassessment |
| D common six | `expanded7_common6` | Original six species' subset of actual D predictions, retaining D's seven-species resource pools | Isolate changed resource/comparator/background pools, no refit |
| D full | `expanded7` | Same updated source ledger, seven species including Sturnira tildae | **Fixed primary expanded panel** |

Report every arm and every fixed contrast, including negative results. Do not promote a more favorable arm to primary status. The sequence A→B→C→D common six→D full is a descriptive decomposition of analysis changes, not causal mediation.

Freeze the original six operational taxon units:

- Canopy: Artibeus obscurus, Artibeus lituratus, Chiroderma villosum.
- Understory: Rhinophylla pumilio, Carollia perspicillata, Carollia brevicauda.

Only D adds Sturnira tildae to understory. The expanded panel has three canopy species in two genera and four understory species in three genera: seven species, five genera. No genus occurs in both guilds. Guild assignments follow independently audited explicit source rows, not genus-based propagation. Preserve the historical broad operational concept of A. lituratus; add no historical bat-name remapping. Other roster candidates remain held by the source/food/concept audit.

## 2. Food-source and taxon identity rules fixed before outcomes

Retain the inherited NeoBat source exclusions, five BPR125 Piper aduncum repairs and thirteen Carollia brevicauda concept holds. Classification references BPR013/BPR027 and the twelve previously unsafe-geography references remain excluded from food support. For every held WGSRPD level-2 group, exclude every record from any reference that includes that group; do not remove only the local observation. Use the same external food set to calculate predictors for training and held areas.

The Munster2011 primary table contains 51 positive named bat–plant cells across seven bats and eleven plant names. Admit only these positive cells, retaining the source counts as provenance without frequency weighting. Ten plant names are source-author resolved (44 links); Piper gaudichaudianum Kunth remains unresolved (seven links) and stays in original-name coverage denominators. Never import all 83 aggregator rows as observed positive links. The entire Munster reference is Brazil/group84 and is excluded in both held84 folds. Rubus rosifolius Sm. is a positive A. lituratus observation, not a positive S. tildae cell. Preserve that observation while using only strict native distributions for the resource proxy; introduced Brazilian occurrences do not become native resource support.

The explicit source-identity reassessment is documented in `FG6_INPUT_RULE_REASSESSMENT.md`. Apply the historical source-authored operational-unit standard already used in FG4 to **exactly BPI2408 and BPI2409 in BPR158**: Carollia perspicillata–Solanum asperum Rich. and Sturnira tildae–S. asperum Rich. Both map to accepted WCVP3031520/IPNI818335-1 and its nineteen unchanged native-area rows. The original paper prints Rich., states Solanum exsiccatae were deposited at UEC/IAC and credits the plant determiner. No modern redetermination or source specimen catalogue number has been recovered. This is not a modern biological reidentification. Do not propagate the assignment to BPR021/BPR026 or other unauthored records. BPR158 itself is excluded when Brazil/group84 is held.

Keep the earlier S. grandiflorum source-concept/native-proxy compatibility hold while acknowledging that the full source author Ruiz & Pav. resolves the nomenclatural name. The historical Manaus record versus the fixed native-country list remains unexplained; a nonnative occurrence is possible. This is not proof of misidentification or permission to choose another homonym. Keep P. gaudichaudianum unselected because its partial author and fixed authority/identifier disagreement have not been resolved. Native-range absence is not a universal identity exclusion rule. No new native distributions, taxon substitutions or species-specific admission exceptions are allowed.

Eligibility remains at least three accepted food taxa with nonempty strict native distributions and at least 80% resolved original plant names **in every fixed held fold**, computed as `resolved_names * 5 >= total_names * 4`. All unresolved original names remain in denominators. Do not round 78.57% up to 80%. Before the scoped reassessment, S. tildae passes only 11/14 names in held82 and remains ineligible under the Munster-only data; this failed strict screen is retained. With the reassessment it passes 12/14 in held82, 5/6 in held84 and 17/20 in the other held groups. It has at least five accepted native-food taxa in every fold. The extension is therefore conditional on the stated historical source-identity standard; do not describe the input review as blind to previously known coverage counts.

The outcome-free preparer independently reconstructs all old six-species food sets, all three new full predictor matrices, whole-reference support lists and original-name denominators. Compare the independently authored resource matrices and food/reference sets before scoring. CF13, foliage, area/parent support and the original six species' held84 resource values must exactly match the saved FG5 design. Other independent reconstruction comparisons have absolute tolerance 1e-12. No response or ecological score is read by the preparer.

## 3. Geography, resource definitions and responses

Freeze the FG5 frames:

- Core WGSRPD79–84: 25 areas, 1,094 parent cells; held groups79,80,82,83,84; 24 evaluated areas.
- Broad WGSRPD79–85: 30 areas, 1,153 parent cells; held groups79,80,82,83,84,85; 29 evaluated areas.

Group81 remains training-only. Each area has at least five parent cells, every held fold at least three areas, and every training set at least fifteen areas in three groups. Do not change geography or exclude a fold after outcomes. Same-six arms contain 1,830 design rows (1,512 training,318 held),66 species-folds. D contains 2,135 design rows (1,764 training,371 held),77 species-folds. B+C+D total5,795 design rows,1,007 held species-area rows and1,463 logical model evaluations before reuse.

For each species and reference-excluded food set, own resource is the fraction of unique accepted food taxa native in the area. Opposing resource is the equal-species mean of the opposing guild's own-resource fractions. Same-guild resource is the equal-species mean among all other members of the focal species' guild. Background is the native fraction of the unique accepted-food union across the arm's entire cohort, not an occurrence-frequency or species-count weighted union. Preserve three-versus-four species weights in D. D common six is a reporting subset of D's predictions; do not reconstruct six-species pools for it.

The response remains the fraction of inherited parent cells covered by the mapped bat range. Old six response values and all saved FG5 predictions are read unchanged from pinned archives. Decode only the literal S. tildae row of the inherited B54 packed range cache after the protocol and input hashes pass. Join B58F uniquely assigned parent IDs to exactly the same63-area environmental table and verify parent counts before taking area means. Do not reinterpret parent counts as binomial trials, abundance or precision weights. Retain endpoint fractions0 and1.

Use equal area weight within each species-fold, equal species weight within each guild-fold and equal fold weight within each frame. No genus weighting, outcome-based species weighting or species exclusion is permitted.

## 4. Unchanged model, cache and numerical gates

Minimize the FG5 objective for each new species/fold/predictor combination:

`mean(logaddexp(0, eta) - response * eta) + (0.05 / 2) * sum(beta_slopes ** 2)`.

Use an unpenalized intercept, train-only means and population SD, dropping only predictor columns with trainingSD<=1e-12. Require0<mean(training response)<1; otherwise stop explicitly. The penalty remains0.05. No alternative penalty, unbounded ridge, clipping arm, feature search or new height threshold is introduced.

CF13 is bio1,bio4,bio5,bio6,bio12,bio15,within_entropy,between_js,horizontal_entropy,RH98,npp,x,y. Retain all seven models: CF; CF+background; CF+background+own; CF+background+opposing; CF+background+same; CF+background+own+opposing; CF+background+own+relative-upper-half foliage. The latter is secondary.

Use byte-identical FG5 Newton and independent BFGS helper implementations. The Newton helper includes the already documented near-optimum floating-point safeguard; do not retune it on FG6. Require actual Newton gradient infinity norm<=1e-10, reference gradient<=1e-8, objective disagreement<=1e-10, held-prediction disagreement<=1e-6 and coefficient disagreement<=1e-6. Record all termination flags, actual gradients, iterations and roundoff acceptances. A BFGS precision-loss flag is not silently converted to optimizer success; numerical certificates must pass independently. Save both coefficient sets and training scaling for every new fit. Record absent historical BFGS coefficients honestly for reused FG5 fits.

Do not refit any FG4 or FG5 model. Reuse saved FG5 fractional-logit fits only when ordered training/held area keys, response values, full ordered predictor matrix, feature roles, standardization rule, penalty and solver version are exactly equal. Preserve the original legacy CSV parsing of old response values and round-trip parsing of written FG5 predictors/predictions. Recalculate saved-coefficient predictions and objective/gradient certificates without optimization. Require exact scaling equality and replay errors<1e-12. Use the same exact-input check to reuse fits across B/C/D. Save cache provenance and counts; do not count reuse as independent estimation. No tolerance, rounded input or held-score-based decision may admit a cache hit.

There are1,463 logical model evaluations across B/C/D, but fewer new fits. Every old six CF fit and every held84 six-species fit in B/C is eligible for exact reuse if all checks pass. In D, enlarged comparator/background pools may change models even for the original species. Derive actual cache counts from complete input fingerprints, not a guessed count. Stop on an unresolved numerical gate; no fallback estimator, silent deletion or favorable result selection.

## 5. Primary and secondary reporting rules

For each arm, guild and frame, the primary gain is

`gain = MSE(CF_BG_OPP) - MSE(CF_BG_OWN)`.

Positive values favor own-food prediction. Report both underlying MSEs, absolute gain, gain divided by the opposing-model MSE, every fold gain, number of positive folds, and range of mean gains after omitting each fold. Do not average per-species percentages. The fixed descriptive within-guild consistency flag requires mean gain>0, at least two-thirds of folds positive (4/5 or4/6) and every leave-one-fold mean>0 **in both frames**. D full is the primary panel for this test. This flag is not a calibrated significance test or p-value. Preserve FG5's previous failed bounded-treatment consistency result.

The separate between-guild directional question remains whether understory has larger gain. Retain canopy gain minus understory gain. Direction consistency requires negative mean, at least two-thirds negative folds and every leave-one-fold mean negative in both frames. Do not reverse the directional question after scoring or infer between-guild differentiation from within-understory success.

Save all six fixed contrasts: opposing−own (primary); background−own; same−own; opposing−own+opposing; own−own+upper-half foliage (secondary); CF−own (total resource context only). Compute secondary fractional cross-entropy stably from each saved finite eta as `logaddexp(0,eta)-response*eta`. It cannot rescue a failed primary MSE result.

Report the telescoping decomposition **in absolute primary gain units**, separately per frame and guild:

`Dfull - A = (B-A) + (C-B) + (Dcommon6-C) + (Dfull-Dcommon6)`.

The four changes describe the added study, source-author reassessment, enlarged resource pools and roster composition. Never add relative percentages with changing denominators. Also report changes in underlying own and opposing MSE so a larger relative advantage is not automatically described as an improvement in own-model accuracy. The last composition term is zero for canopy by construction. Individual-species gains are descriptive context; a guild mean does not imply all species improve.

## 6. Frozen inputs, reproducibility and limits

The source-only frozen archive is `fg6_frozen_inputs.zip`,223,616bytes, SHA256 `f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e`; ten members with their own manifest. Its `design.csv` SHA256 is `938d6e7f6329f5626522a585f9c902d3ee092ab366f1fc50318e1bfd9016ab11`. The manifest pins the independent preparer and inherited source inputs. Check SHA256 and ZIP CRC before reading.

Scoring input ZIP pins:

| File | Source artifact | SHA256 |
|---|---|---|
| fg4.zip |15986380815|`e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a`|
| fg5.zip |15987587457|`8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739`|
| b54.zip |15909063358|`1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`|
| b58f.zip |15970516029|`467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e`|

The B54 range-cache member SHA256 is `dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8`. Byte-identical helper hashes: FG5 `22c3e3ea42838340969c3b140eb98f85b5ffb57f4b948088d5bab22f459d5faf`; independent solver `02db0819bd0a3b948bef772e90b6366a38a8b5cf8ce1d56afe5243e1f50c0dc7`; imported FG4 definitions `0cee121e5fe2a531452ccc96f379178ab508625540bc084aa0c858f60164920d`.

Commit this protocol and frozen input before ecological execution, then pin the protocol commit/hash in the runner. Commit the executed code before fits. Record every code/input/output hash, package version, failed numerical check if any, and CI reproduction. Independently recalculate scores/decomposition from saved predictions and replay new fit coefficients/gradients without importing the scorer. Retain whole-source and roster audits and enough inputs/code to reproduce the result. Verify all saved outputs after persistence.

Seven species in five genera still leave complete genus–guild confounding. The frames overlap and the arms share data. Native checklist distributions and mapped-range fractions are proxies, not local fruit abundance, feeding-height observations, detection-adjusted occurrence or causal guild effects. The scoped S. asperum policy changes eligibility under historical nominal concepts; a modern voucher-based conclusion is not established. No naive area/species p-values, label permutations, new penalty search or further outcome-driven roster search is part of FG6.

Primary-source identity evidence is linked in `FG6_INPUT_RULE_REASSESSMENT.md`. The statistical background and fixed solver sources remain those documented by FG5; no new inference claim is borrowed from asymptotic fractional-response theory.
