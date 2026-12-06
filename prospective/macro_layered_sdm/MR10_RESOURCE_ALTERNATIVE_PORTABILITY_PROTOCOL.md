# MR10 — geographic portability of documented resource-covering alternatives

2026-12-06 JST. Frozen before new ranking/coverage outcomes. Parent MR9 commit36a4874adcd38c80551e95eecf67556bcaf22370. Question: with a focal bat, a common alternative-species pool and external reference diets held fixed within each two-area comparison, does the identity of the alternative covering the most focal recorded resources change geographically? These are documented native-checklist opportunities, not actual functional compensation, consumption, fitness or competition.

## Inputs and domains

Use exact inputs recovered from the MR9 archive (SHA256 a59c537f3443225a84c0a4086d2f2ef9692bd5ed8c4d9bac4df32d909163a199):
pair_area_audit.csv SHA256 bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821;
area_summary.csv SHA256 d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3;
mr4.zip SHA256 8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb.
Verify source member hashes and CRC, and retain provenance.

Primary resource domain uses ALL frozen B61B pairs with nonempty local documented native resource lists on both sides; no measured-wing requirement. Secondary wing domain restricts the same design to both measured-wing species and computes a wing-nearest reference on that domain's exact alternative pool. Do not compare domain means as if the candidate pools were identical. No new trait-effect test, model, p-value, source link, imputation or reopened support gate.

## Two geographic scopes

Within-group primary: enumerate unordered pairs of matched resource areas within a lineage and the same TDWG L2 reference-exclusion group. External diets are constant. Candidate focal units are species participating in at least one domain-eligible pair in BOTH endpoint areas. The alternative pool for a focal is the set of its partner species whose pair is eligible at BOTH endpoints. Preserve units with zero or one common alternative and area pairs with no comparable focal.

Archived cross-group supplement: retain all original MR4 cross-L2 candidate area pairs and their original candidate focal species as the source denominator. Before constructing alternative pools, require both pair-area endpoints in the corresponding B61B resource or wing domain, then MR4 common-list eligibility and both-food support. Record the intermediate domain-supported focal stage separately; do not drop original candidate focal units from the audit. Each retained pair uses the same bat-specific external list excluding both broad target groups. Verify that a focal's external ID set and local resource counts are identical across its alternative partners. The MR4 geographic window is separate from full B61B; no additional cross-group opportunities are manufactured.

Support-only audit: resource domain has422 within-group and1506 cross-group New World focal-species x area-pair units with at least2 common alternatives; Old World132 and48. Old World cross-group units involve only3 focal species and one broad-group pair, with exactly2 alternatives each. These support counts do not establish discriminating resource scores.

## Primary score, secondary score and exact ties

For focal i and alternative j in area r, primary score K(i→j,r)=I(i,j,r)/n(i,r): the fraction of the focal's documented local native-listed resources also recorded for j. A candidate with extra resources is not penalized. Broader and more completely documented diets can therefore be favored; this analysis does not remove recording effort or list-degree effects.

Within-group I and local counts come directly from B61B integer columns. In MR4 use LOCAL a_n1,b_n1,a_n2,b_n2 and recover I=round[J*(n_a+n_b)/(1+J)]. Require closeness to an integer, valid intersection bounds and exact replay of J=I/(n_a+n_b-I). Never use full external a_n/b_n as local denominators. Preserve all local counts and flag a focal with only1–2 local resources at either endpoint.

K maximizers are determined from INTEGER shared counts because the focal denominator is constant over its alternatives. Secondary Jaccard measures resource-identity similarity and penalizes the alternative's extra resources; compute it independently with ties at1e-12 precision. Do not replace a flat primary K result with a favorable Jaccard result.

An eligible ranking unit needs at least2 identical alternatives at both endpoints. A metric is informative only if candidate scores vary at BOTH endpoints. All-zero and flat-positive endpoints are audited separately; they do not count as evidence of a stable preferred alternative. Partial top ties are retained as sets, without arbitrary tie-breaking. Save both endpoint top sets and maximum scores.

Primary strict switch: the two maximizer sets are disjoint. Report unchanged top sets and changed-but-intersecting top sets separately. The latter permit a shared optimal choice and are not forced switches.

## Transfer loss and wing reference

Select the source-area maximizer SET and evaluate it in the other area. Best-case-over-ties loss is the destination maximum minus the highest destination score among source maximizers: a lower bound if tied candidates could be chosen optimally. Uniform-tie loss is the destination maximum minus the mean destination score among source maximizers; this assumes equal tie selection and is not observed behavior. Report each direction and their average. Both best-case directional losses must be positive for a strict switch; zero loss is possible when top sets intersect. Report continuous losses. A labeled material-switch description requires each best-case directional loss>=0.05: five percentage points of focal recorded-resource coverage for K, not fitness or ecological compensation.

In the wing domain only, retain all alternatives minimizing the frozen species-pair RMS wing distance, invariant across endpoints. Save its overlap with each resource maximizer set, and scores at each endpoint, only within the exact common pool. This is a reference identity comparison, not predictive validation against independent realized diets. The resource maximizer is an upper bound constructed from those same recorded scores; do not claim its in-sample advantage is evidence of biological accuracy.

## Weighting and sensitivity

The sampling unit for description is focal species x area pair, not independent replication. Original candidate weights: equal focal species, then equal represented L2 group (within scope) or L2 group-pair (cross scope) for that focal, then equal candidate area pairs. Preserve all candidate weights before score-based exclusion.

Primary summaries: on informative units reweight to equal focal species, equal represented stratum per focal, equal area comparison. Report original candidate-weight retention and rankable (>=2 alternatives) weight retention. Report switches, top-set changes and bidirectional transfer losses with the same weights. Also retain species-level summaries.

Geography-first sensitivity: equal represented stratum, then equal area pair, then equal focal species present in that comparison. Representative sensitivity: at least3 common alternatives AND at least3 focal local documented resources at each endpoint, followed by both-endpoint metric informativeness. Keep all losses and unsupported subsets; never relax these conditions. Jaccard uses its own informative domain; also report the fixed intersection of K-informative and J-informative units for a like-for-like definition sensitivity. No pooling across lineage or geographic scope.

## Outputs and checks

Save source/area/candidate audits, directed alternatives with local counts and scores, all metric-specific focal comparison units (including unsupported and flat cases), summary CSV/JSON, focal-species summaries, figures, exact compact inputs, code, frozen protocol, decision and verification. Preserve zero and negative findings. No p-values or confidence intervals based on repeated records.

Validate integer resource reconstruction; source list/local count invariance; fixed candidate sets across endpoints; deterministic set-valued ties; directional bounds; strict-switch equivalence to positive conservative losses; all missing/flat masks; weight closure; source denominators; fixed wing-reference invariance; and source/output hashes. Independently review and recalculate.

Interpretation: this assesses geographic portability of rankings among documented resource-covering candidates. It cannot establish actual substitution after species loss, persistence, recruitment, abundance compensation, measured food functional equivalence, vertical use or causal niche mechanisms. All earlier source inference decisions remain unchanged. Save on the existing analysis branch; do not merge main.
