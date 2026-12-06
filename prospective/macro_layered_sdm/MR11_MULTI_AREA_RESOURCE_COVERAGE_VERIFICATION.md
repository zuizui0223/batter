# MR11 verification

2026-12-06 JST. **PASS: 37 internal check groups and 533 independent comparison/integrity checks. Zero material discrepancies.**

Frozen protocol: `3756b01bcc1e60e1d25926a0ace331ea0b776112`.
Parent MR10 result: `64733d15b984ba1afffdffed42273cc99fd5e01c`.

## 1. Source integrity and frozen scope

Inputs were recovered from the MR10 archive with SHA256 `4128164b6152d1bfe44c2f3602110675312bfd22cdc40fc62c6bbf1f4bcfd580`. The parent archive CRC and member hashes were checked before extraction. The exact compact input files and provenance are included in the MR11 archive.

| Input | SHA256 |
|---|---|
| pair_area_audit.csv | `bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821` |
| area_summary.csv | `d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3` |

Both input hashes match. All source areas are defined from the primary resource-supported B61B pairs. The same 78 New World and 29 Old World focal × L2 cohorts, including unsupported cohorts, are preserved in both domains. Wing restriction changes candidate eligibility only. No region was removed to rescue common-pool support or a joint optimum. Scope remains within L2; no MR4 cross-group diet was extrapolated to multiple groups.

The support-only audit preceded scoring. It fixed the 3-area/2-candidate structural counts at 56 New World and 8 Old World resource cohorts, and 33/5 wing cohorts. The original independently selected wing-geography variant is labeled not used in the preparatory audit. The frozen implementation uses resource-defined geography throughout.

## 2. Internal checks

The main calculation passed all 37 check groups on its initial complete run. These cover source uniqueness and nonempty masks; shared/union bounds; replayed Jaccard; local focal count and full-reference-size invariance; constant wing distances; identical resource/wing original geography and weights; complete fixed candidate matrices; source support counts; integer K top sets; Jaccard ties; objective and joint-set equivalences; missingness; selected weight closure; class closure; and actual-score/loss identities.

Specific checks:

- Source pair-area rows: 1,620. Maximum absolute Jaccard replay error: `5.828670879282072e-16`.
- Directed resource-supported source records: 3,092. These give 381 focal × group × area keys for local count invariance and 107 focal × group keys for full-reference-size invariance; zero inconsistent keys.
- Wing distances: 1,042 supported directed source records across 104 directed focal–partner keys; no inconsistency after the registered numerical precision.
- Both domains have exactly the same 107 source-cohort keys and source area sets. Their original candidate weights also agree.
- The common candidate matrices contain 3,021 alternative × area records. Focal denominators are invariant across candidates in each of 595 nonempty domain-cohort-area keys. Alternative reference sizes are invariant across areas in 925 domain-cohort-candidate keys.
- For every one of 322 nonempty metric cohorts, a nonempty joint maximizer set is equivalent to zero minimum mean loss and zero minimum worst loss. Objective bounds and the mean-score identity pass.
- No cohort with at most two common candidates violates the mathematical impossibility of pairwise intersection without a joint intersection.
- All flat source areas remain in the score matrices and equal-area losses. Empty common-pool score outcomes remain missing; their selected analysis weights are zero with explicit support masks.

The compact within-group input contains list sizes and local counts, not full food-taxon ID strings. Exact reference-ID identity is inherited from the frozen B61B construction; it is not claimed as a new direct ID-level check here.

## 3. Independent full comparison

The independent implementation reads the two pinned inputs and does not import or call the main implementation. Its saved records are independently mapped to the main schema, including additional derived fields such as pairwise denominators and losses across the complete nearest-wing tie set.

**All 10 tables, 8,240 rows and 225 columns were compared. All 533 checks passed. Maximum absolute numeric difference: `1.1102230246251565e-15`, below the fixed `1e-12` tolerance.**

| Table | Rows |
|---|---:|
| cohort_support.csv | 214 |
| area_support.csv | 762 |
| alternative_area_scores.csv | 3,021 |
| metric_area_scores.csv | 1,524 |
| candidate_metrics.csv | 1,850 |
| metric_cohorts.csv | 428 |
| summary.csv | 64 |
| focal_species_summary.csv | 276 |
| exclusion_audit.csv | 97 |
| source_support_audit.csv | 4 |

All keys, numeric NA masks, local counts, actual scores, complete candidate/source-area sets, local/joint top sets, four-way classes, separate minimizing candidate sets, cross-objective ranges, exclusions, original and all eight selected weight columns, support retention, wing references and aggregates agree. The 64 summary rows differ by at most `9.992007221626409e-16`; the 276 focal summaries by at most `5.551115123125783e-16`.

Schema reconciliations are documented rather than treated as scientific changes. The independent representative-support field records the extra candidate/local-count conditions, whereas the main field also includes structural rankability; final eligibility is identical. Main area-pair counts include every source pair even for an empty pool, while pairwise outcome fractions remain missing. Set strings are compared as sorted sets, and numeric missingness is checked separately. Wing uniform losses are averages across all nearest-wing candidates, not averages inferred from range endpoints.

The machine-readable comparison is `audit/root_comparison.json`; it preserves every check, all source/output hashes and zero failures. `audit/MR11_INDEPENDENT_VERIFICATION.md` provides the independent report. Portable CLI instructions are in `audit/README.md`.

## 4. Semantic and code review

An independent reviewer passed the frozen design and final implementation. No scientific code correction or changed support threshold was required after results were observed.

The review confirmed three limits used in the decision and figures:

1. The New World 93% joint-optimum statistic is an equal-focal weighted fraction of supported focal × L2 cohorts; its raw count is 49/52. It is not a full-range, all-species or whole-ranking stability estimate.
2. The 1.0042-point New World minimax summary averages independently optimized cohort-level worst-area gaps. It is not a bound holding in every cohort, and its candidate can differ from the mean-loss optimum.
3. The benchmark maxima use the candidate pool common to all source areas in a cohort. They are not maxima over each area's unrestricted partner list. Low regret is separate from high absolute resource coverage.

The reported New World class fractions retain 56.167% unchanged top sets and 36.833% changing sets with a joint candidate. The complete primary exception table includes the one-resource Rhinophylla case and identifies it as outside representative support.

## 5. Figures, reproducibility and saving

The main figure reports the fixed-pool class distribution, the two distinct objective losses, source/support retention and absolute coverage. The exception figure includes all four informative primary resource-K cohorts with an empty joint set, every common candidate and every source area. Its 105 score cells and local-maximizer marks come from saved score/top-set records; no ranking or support criterion is changed for plotting. Both final PNGs were inspected for label overlap, clipping and correct unsupported/zero distinctions.

The archive includes the protocol, exact inputs, main/renderer code, pinned requirements, environment, full outputs, decision, verification, independent audit and source support audit. A deterministic manifest records SHA256 and byte size for every other member. ZIP CRC and every member hash are verified at packaging; the separate `.sha256` file identifies the whole archive. Published Git blobs are matched to the local bytes and the analysis-branch head is read back after the save.

No prior successful model or null analysis was rerun. No new p-value, materiality threshold, portfolio analysis, predictive-validation claim or functional-compensation claim was introduced.
