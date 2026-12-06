# MR10 — documented resource-covering alternatives

## Current state

MR10 is complete. Its descriptive result distinguishes unchanged maximizer sets, changed sets with a shared optimum, and disjoint sets. Directed focal coverage often permits a shared optimal candidate, but frequent ties prevent interpreting that result as stable rankings or stable arbitrary choices. Actual biological compensation is not established.

Protocol commit: `9e4edfdaa8d8a3b4dd397fc4352c9298c59b02d7`.
Parent MR9 result commit: `36a4874adcd38c80551e95eecf67556bcaf22370`.
Date: 2026-12-06 JST.

## Entry points

1. Read `MR10_RESOURCE_ALTERNATIVE_PORTABILITY_DECISION.md` for the outcome, support and inference boundaries.
2. Read `MR10_RESOURCE_ALTERNATIVE_PORTABILITY_VERIFICATION.md` for source, numerical and semantic checks.
3. Open `mr10_alternatives/mr10_resource_alternatives.svg` for the primary coverage result; open `mr10_alternatives/mr10_tie_interpretation.svg` for the shared-support tie interpretation.
4. Use `mr10_alternatives/summary.csv` for the full prespecified summary matrix. Detailed records and exact inputs are also in the bundle.

## Reproduce from the archive

Unzip `MR10_RESOURCE_ALTERNATIVE_PORTABILITY_BUNDLE.zip` and change into `MR10`:

```bash
python -m pip install -r requirements.txt
python code/main.py --input-dir inputs --output-dir reproduced
python code/render.py --output-dir reproduced
```

The implementation verifies the three exact input SHA256 values before analysis, then runs 58 internal assertions/check groups. The main calculation creates 8 CSV files and `result.json`. Rendering creates two figures in PNG and SVG. The dependency versions and recorded environment match the producing runtime (Python 3.12.16).

The archive's `manifest.json` records SHA256 and byte length for every other archive member. Verify ZIP CRC and these hashes before reuse. In the archive, saved tables and figures are under `outputs`; this is the same content as the repository's `mr10_alternatives` directory. The independent audit code and recorded results are under `audit`.

To independently reproduce and compare the newly regenerated outputs without changing the archived audit records:

```bash
python audit/independent_mr10_audit.py --input-dir inputs --output-dir audit_reproduced
python audit/compare_root_mr10.py --input-dir inputs --audit-dir audit_reproduced --root-output-dir reproduced --output-dir audit_reproduced
```

The recorded independent comparison passed all 160 checks. The CLI accepts explicit paths, so no source-code edits are needed after extraction.

## Output schema

| File | Unit / purpose |
|---|---|
| `source_support_audit.csv` | 8 domain × lineage × scope denominator records |
| `area_pair_audit.csv` | 1,023 domain-specific geographic comparisons, including empty support |
| `candidate_cases.csv` | 5,000 original focal-species × area-pair units with original weights |
| `directed_alternatives.csv` | 18,416 candidate-level records, two endpoint local counts/scores |
| `metric_cases.csv` | 10,000 metric-specific records, including unsupported/flat cases, top sets and weights |
| `summary.csv` | 96 prespecified summary cells, empty subsets as missing rates |
| `focal_species_summary.csv` | 415 supported focal-specific summary records |
| `exclusion_audit.csv` | 94 support/endpoint-flatness strata with source-weight masses |
| `result.json` | Definitions, input/output hashes, checks and all summary cells |

`coverage` is primary K; `jaccard` is secondary identity similarity. `within` is the primary within-L2 scope; `cross` is the archived cross-L2 supplement. Source and analysis weights are distinct. Top-set changes with nonempty intersections are never strict switches. A wing-domain result must not be compared with the resource domain as if their alternative pools were identical. No old inference gate is reopened.
