# MR11 — one fixed candidate across multiple supported areas

## Current state

MR11 is complete as a descriptive analysis. A common coverage maximizer exists in 49 of 52 supported New World focal-species × L2 cohorts (93% equal-focal weight). This is conditional on the candidate pool common to every supported area in each cohort. It is not a full-distribution result, unrestricted local optimum, general ranking-stability claim or observed functional replacement.

Parent MR10 result: `64733d15b984ba1afffdffed42273cc99fd5e01c`.
Frozen MR11 protocol: `3756b01bcc1e60e1d25926a0ace331ea0b776112`.
Date: 2026-12-06 JST.

## Entry points

1. `MR11_MULTI_AREA_RESOURCE_COVERAGE_DECISION.md`: outcomes, complete exceptions, support and inference boundaries.
2. `MR11_MULTI_AREA_RESOURCE_COVERAGE_VERIFICATION.md`: source checks, independent numerical comparison and artifact checks.
3. `mr11_multi_area/mr11_multi_area_resource_coverage.svg`: overall result and support; `mr11_multi_area/mr11_nonjoint_cases.svg`: every informative primary no-joint cohort.
4. `mr11_multi_area/summary.csv`: both domains, metrics, lineages, all four prespecified subsets and both weighting orders.

## Reproduce from the archive

Unzip MR11_MULTI_AREA_RESOURCE_COVERAGE_BUNDLE.zip and change into MR11:

```bash
python -m pip install -r requirements.txt
python code/main.py --input-dir inputs --output-dir reproduced
python code/render.py --output-dir reproduced
```

The main program verifies both input SHA256 values and runs 37 check groups. It writes ten CSV files and result.json. The renderer uses saved outputs and creates two PNG/SVG figures. The original producing runtime is Python3.12.16 with the pinned dependencies in requirements.txt.

In the archive, saved analysis outputs are under outputs, corresponding to the repository directory mr11_multi_area. The independent implementation and full-comparison code/results are under audit; see audit/README.md for portable CLI commands. Reproduction can target a new audit_reproduced directory, preserving the recorded verification files.

The manifest records SHA256 and byte size for every other archive member. Check ZIP CRC and manifest hashes before reuse. The external .sha256 file identifies the complete archive.

## Outputs and units

| File | Rows | Purpose |
|---|---:|---|
| source_support_audit.csv | 4 | Domain × lineage source denominators |
| cohort_support.csv | 214 | All107 source cohorts in each of two domains, including empty pools |
| area_support.csv | 762 | Complete resource-defined cohort geography in both domains |
| alternative_area_scores.csv | 3,021 | Common-candidate local counts, scores and source support |
| metric_area_scores.csv | 1,524 | K/J area maxima, set-valued ties and flatness |
| candidate_metrics.csv | 1,850 | Actual scores, mean/worst losses and both minimizing candidate sets |
| metric_cohorts.csv | 428 | All metric cohorts, joint sets, exclusions and eight selected weight columns |
| summary.csv | 64 | Registered subset × weighting × domain × lineage × metric grid |
| focal_species_summary.csv | 276 | Supported focal-specific summaries |
| exclusion_audit.csv | 97 | Source-weight retention by support reason and source/varying area counts |

Original source weights and conditional analysis weights differ. Both domains preserve the same resource-supported area set and original cohort denominator. Every optimum and regret benchmark is calculated inside the cohort's common pool. All source areas, including flat areas, stay in the calculation. Minimum mean loss and minimum worst loss are separate objectives and may choose different species. Mean minimax loss is an average over cohort-specific worst-area optima, not a universal loss bound.
