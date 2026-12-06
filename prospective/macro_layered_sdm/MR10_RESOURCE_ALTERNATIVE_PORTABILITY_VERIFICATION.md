# MR10 verification

2026-12-06 JST. **PASS: 58 internal check groups and 160 independent comparison checks; no material numerical discrepancies.**

Frozen protocol commit: `9e4edfdaa8d8a3b4dd397fc4352c9298c59b02d7`.
Parent MR9 result: `36a4874adcd38c80551e95eecf67556bcaf22370`.

## 1. Frozen inputs and inference design

The three compact inputs were extracted from the verified MR9 bundle, SHA256 `a59c537f3443225a84c0a4086d2f2ef9692bd5ed8c4d9bac4df32d909163a199`. The exact input bytes are included with provenance.

| Input | SHA256 |
|---|---|
| `pair_area_audit.csv` | `bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821` |
| `area_summary.csv` | `d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3` |
| `mr4.zip` | `8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb` |

All input hashes match. MR4 ZIP CRC is valid. The all-resource primary domain and measured-wing secondary domain were defined before scoring. Original archived cross-group focal denominators remain 1,749 New World and 223 Old World units in both domains. Within-group denominators remain the endpoint-supported focal intersection, including no-common-alternative cases. No source model, null fit, new trait-effect test or relaxed support gate was introduced.

## 2. Source and algebraic checks

The implementation checks source-key uniqueness, nonempty masks, intersection/union bounds, integer counts, local focal-count consistency, fixed candidate sets, metric-specific flat masks, exact integer K maximizers, set-valued Jaccard ties at 12 decimal places, both directional losses, the strict-switch/loss equivalence, uniform-tie loss being no lower than the best-case loss, wing-reference invariance, weight closure and frozen support counts.

- B61B source: 1,620 pair-area rows. Replayed regional Jaccard maximum absolute error: `5.828670879282072e-16`.
- B61B local focal counts: 3,240 species records across 390 species-area-group keys, zero inconsistent keys. Reference sizes: 3,240 records across 109 species-group keys, zero inconsistent keys. Within-group list identity is inherited from the fixed-list source design; this compact input does not contain the individual within-group food ID strings.
- Archived cross-group external lists: 8,646 species-list records across 125 species-group-pair keys, zero mismatches. Root additionally checks 17,292 local-count records across 931 species-area-group-pair keys, zero mismatches.
- Root reconstructs 8,646 eligible MR4 endpoint intersections, including eligible empty-food endpoints. Maximum distance to an integer is `5.329070518200751e-15`; maximum Jaccard replay error is `9.71445146547012e-17`.
- Fixed focal denominator and reference fingerprint: 18,416 directed-alternative records across 4,073 nonempty candidate units, zero inconsistent keys.
- Every nonempty analysis subset and both weighting orders sum to one. Original weights sum to one within every domain × lineage × scope before exclusions. Empty subsets retain missing rates rather than zero outcomes.

The independent implementation reconstructs 8,046 eligible-and-both-food MR4 endpoint intersections, the subset used by the analysis. The 8,046-versus-8,646 count difference is a stated source-check scope difference. It does not omit any retained analytic observation.

## 3. Independent recalculation and full comparison

The independent audit reads frozen input bytes and does not import or call the main implementation. It independently constructs candidate units, metrics, ties, losses, masks and weights, then maps its output schema to the main schema.

| Comparison | Rows |
|---|---:|
| Original candidate focal units | 5,000 |
| Metric-specific focal units | 10,000 |
| Directed candidate records | 18,416 |
| Overall summaries | 96 |
| Per-focal summaries | 415 |
| Area-pair audit | 1,023 |
| Source support summaries | 8 |
| Missingness and flatness exclusion summaries | 94 |

All keys, support counts, local resource counts, integer intersections, candidate pools, endpoint states, top sets, informative/representative/common-domain masks, switches, directional losses, candidate and selected weights, wing-reference fields, and aggregate summaries agree. **160 checks passed, zero failed. Maximum absolute numeric difference: `1.1102230246251565e-15`.**

The comparison includes both weighting orders and all three prescribed subsets. All 415 per-focal summary rows were recalculated. Provenance fields were checked from original source records. The only main-code convention consulted for the independent comparison was the representation used to hash reference IDs: sort and join with a pipe before SHA256.

Storage conventions are explicitly mapped: main-code strict/material-switch labels are missing outside informative units, while the independent audit also retains raw algebraic set relationships. Empty top-set strings/CSV NA are normalized only for set fields. Empty top sets have cardinality zero; excluded units have zero selected weight while their exclusion masks and missing score outcomes remain explicit.

The machine-readable full comparison and independent code/results are saved under the archive's `audit` directory. The comparison records exact hashes of all main CSVs.

## 4. Semantic review, correction and recheck

A separate semantic/code review passed the frozen protocol and final implementation. It confirmed the primary denominator, fixed alternatives, integer K ties, archived source-denominator preservation, and separate metric support domains.

One bookkeeping inconsistency was found in `area_pair_audit.csv`: within-group `domain_supported_focals` initially counted only focals having a common edge, while `candidate_cases.csv` correctly counted focals with support in both endpoints even if the partner sets did not overlap. The area-audit field was corrected to the endpoint-supported source focal count. Eight cross-table stage-closure checks were added. A clean re-execution passed all 58 checks. **Every scientific CSV other than the area-audit bookkeeping table remained byte-identical**, including all candidate units, scores, summary rows and exclusions. `result.json` changed only to reflect the corrected audit hash and additional checks.

The review also required the interpretation to stay conditional on tie selection. On the same 397 New World within-group units, unchanged top-set weights are 67.634% for K and 67.512% for Jaccard. The low K strict-switch rate therefore does not establish generally stable rankings or arbitrary choice portability. This boundary is stated in the decision and the dedicated tie figure.

## 5. Figures and archive verification

Both PNG figures were inspected after rendering. Labels, support counts, zero-versus-unsupported distinctions and footnotes are legible. The primary figure separates the within-group analysis from the archived cross-group supplement. The second figure compares K/J top-set categories on identical support and contrasts conservative versus uniform-tie loss for K only. No artificial confidence intervals are displayed.

The deterministic archive contains the frozen protocol, exact compact inputs, provenance, code, pinned dependencies, decision, verification, all detailed outputs, figures and independent audit. Its manifest records SHA256 and byte length for every other archive member. Packaging checks ZIP CRC and each manifest entry; an external `.sha256` file identifies the complete archive. The saved analysis-branch commit is verified by reading back its ref and matching each published Git blob SHA to the local bytes.
