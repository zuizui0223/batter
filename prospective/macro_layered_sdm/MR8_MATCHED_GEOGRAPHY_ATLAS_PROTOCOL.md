# MR8 — matched trait / documented-resource geography atlas

2026-12-06 JST. This is a descriptive cartographic follow-up to MR3/MR4 using the full mapped geography audited in B61B. It is not a replacement test for the stopped B61 trait effects, a new SDM, a whole-community functional-diversity estimate, or a vertical-use calibration. No previous model, null, prediction or p-value is refitted. The B61A/B61B, MR3 and MR7 support decisions remain unchanged.

## 1. Frozen inputs and scope

- Parent analysis branch commit: 422043d3c37c5c78eb9b3677cdc7c8eb16f6cce2.
- B61B archive artifact 15983379454 from run 47640467073, SHA256 47c8c9b602ba65e91621fbcffc42da5231812c2423ddee76c3f199cabad13899. Verify archive CRC and its recorded pair/trait member hashes. Preserve all 1,620 candidate pair-area rows (1,506 New World, 114 Old World), all missing-food and missing-wing flags, and the 12,888 eligible mapped parent centers in 231 TDWG L3 areas / 44 L2 groups. These are mapped native-range co-memberships with external documented diets, not confirmed local presences.
- MR4 archive artifact 15981567638 from run 47635414976, SHA256 8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb. Reuse archived common-list pair-area contrasts only; do not rerun its turnover null.
- TDWG WGSRPD level3 geometry commit 52da7828aba9d461dd133c27b3bd7a4407161f54, Git blob 91104e5159e31f88154833a51d3b0d1c9271083f. Use original L3 polygons. Do not interpolate or allocate area resource values to unobserved cells.
- Lineages remain separate (source-defined Neotropical Phyllostomidae and Pteropodidae). No pooled lineage ranking or estimate, added interaction link, trait imputation, source-taxon search, or outcome-based roster selection.

## 2. Exact matched quantities

For each existing B61B unordered species pair a,b in area r, retain a mapped co-parent count c>0. Primary matched rows require both bats to have a nonempty local native-listed documented resource set and both measured wing axes. Recompute wing support and replay all Jaccards from integer counts. Trait coordinates are the existing standardized log aspect ratio and log wing loading, centered/scaled on all 264 measured source bats, not recentered on either lineage or map support. Verify the archived coordinates against the raw axes.

The species-fixed distance is dW(a,b)=sqrt(((zARa-zARb)^2+(zWLa-zWLb)^2)/2). The region-specific resource distance is dR(a,b,r)=1-regional_Jaccard. Retain genuine recorded zero overlap (distance 1); absence of either resource list is undefined, not maximum distance. Full-list distance 1-full_Jaccard is retained as a reference column, without a new model.

For each lineage and area, use the identical matched pairs and normalized co-parent counts for both area means: sum(c*d)/sum(c). These are conditional matched-pair disparities. They are not Rao diversity, abundance-weighted community FD, or measured functional distances between food plants. Map raw values and within-lineage area percentile ranks with average ties: (average_rank-1)/(n_areas-1); undefined if fewer than two finite areas. Map rank_gap=resource_rank-wing_rank. Positive means the area ranks higher in documented resource disparity than in wing disparity among that lineage's observed areas. This is a difference in geographic ranks, not a difference in physical units or an effect size. No inferential correlation, slope, significance map, or hotspot test.

## 3. Coverage, weighting and display

Calculate coverage before matched renormalization. In each candidate area report all candidate co-parent incidences, both-food incidences, matched incidences, food retention / all, matched / all, and wing retention conditional on both-food. Also report unique pairs, unique bats, group, mapped eligible parent count, and n_eff=(sum c)^2/sum(c^2). n_eff measures weight concentration, not independent replicates or degrees of freedom. Excluded or unsupported areas are grey/undefined, not zero disparity; retain their support rows.

Hatching flags fewer than 5 matched pairs OR fewer than 4 matched bats; explicitly flag one-pair areas. These are cartographic warnings, not inferential support gates. All matched areas remain in the CSV and rank denominator. No new support-passing claims, and no removal of inconvenient sparse regions.

For lineage summaries, primary descriptive means use equal represented L2 group, equal matched L3 area within group, then co-parent count within area. Report retained original opportunity weight using the original all-candidate geography weights before conditioning. Sensitivity A gives each matched pair equal weight within area. Recompute both area ranks and gaps on exactly the same area roster; retain all changes, including sign reversals. Sensitivity B gives each unique species pair equal weight, then equal represented group and area for that pair; it is a different target population that limits repeated wide-ranging pairs, not an uncertainty interval for the primary target. No standard errors, CIs or p-values from repeated pair-area rows. Save pair-level summaries showing trait invariance and local resource variation, with an explicit warning that external source diets differ across held L2 groups.

## 4. Fixed-list geographic diagnostic from MR4

Primary diagnostic: archived cross-L2 area-pair contrasts for which both endpoint species-pair/area keys also occur in the B61B matched atlas. Preserve all candidate rows and sequential losses (endpoint coverage, common-list eligibility, nonempty diets at both endpoints). For each retained row the exact same external diet for each bat excludes both target groups. Verify finite J1/J2 in [0,1], a/b diet ID counts and the full-list overlap, and constant species-fixed wing distance across endpoints. Report abs(J2-J1), fraction with nonzero change (>1e-12), >=0.10 change (with numerical tolerance), and zero/nonzero switching. Use original equal unique species-pair then equal area-comparison weights. Report original-weight retention before reweighting. Equal broad-group-pair then area-pair then species-pair is a labeled secondary description.

The shared external lists are fixed within each two-area comparison, not across every comparison for a species pair. Never build one cross-comparison Jaccard range or interpret these contrasts as observed dietary switching. Distinguish the archived MR4 geographic window from the expanded B61B atlas. No new turnover permutation or formal evidence claim.

## 5. Reproducible output and checks

Save pair rows, area summary, support ledger, pair summaries, matched MR4 contrast audit, result JSON, static atlas/support maps, source/analysis code and a decision record on the existing analysis branch. Record input and output hashes and protocol/code provenance. Validate source hashes/CRCs, uniqueness and joins, positivity/finite bounds, weight sums, exact matched metric rosters, trait constancy, rank ties, coverage identities and MR4 diet-list identities. Independently review calculations and inspect rendered maps. No main-branch merge.

Interpretation is bounded to recorded resources and mapped range opportunities. Neither trait disparity nor resource-list disparity identifies actual coexistence, competitive equivalence, abundance, feeding height, vertical niche separation, or causal mechanisms.
