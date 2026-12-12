# Batter — v1.0.8 release staging and clean reproducibility
12 December 2026 JST. The manuscript is frozen at 8ccbf4b6ac8fb37754ed25d44d9cb9393e529adc. This directory contains a **review-only release plan**, not a public archival deposit or new licence assignment. The existing GitHub repository is public and has no detected blanket licence; existing accessibility does not establish permission to redistribute all contents. Do not apply a single licence to third-party material.

## 1. What to review
- PRIMARY_RIGHTS_REGISTER.csv: 25 primary reports, 26 panels; seven core matched-roster capture landscapes flagged. Source object licence evidence is not a permission certificate.
- ANCILLARY_SOURCE_REGISTER.csv: major trait, phylogeny, resource and environmental objects. Separate dataset DOI from article DOI. Exact versions/linkage and underlying sources still require review.
- INPUT_MANIFEST.json: immutable code/result and input pins, and original atlas artifact hash.
- DATA_DICTIONARY.md: core table semantics and output geometry. Consult the archived source-specific field ledger for method units and strata.
- CLEAN_REPLAY_RECEIPT.json: successful clean-run check of G1, G2, G3, G6, not all historical analyses.
- RIGHTS_DECISION.md: release gate and priority outstanding actions.

## 2. Reproduce the four core analyses
Requirements: Git, Python 3 (standard library), Node.js 22.23.5 (tested). Use an authorised working clone of the repository and the release-audit branch containing this script. From its root run:
```sh
python3 manuscripts/forest_structure_resources/release_audit/clean_replay.py
```
The script fetches only the immutable source commits required when absent, verifies exact Git blob hashes, runs the original Node scripts unchanged, reconstructs archived split summary/ledger outputs, compares all nested scalar values and writes release_receipt.json. It exits nonzero on discrepancy. Existing source data stay in the working clone; do not distribute this clone as a new archive without rights review. Clean-run log: https://github.com/zuizui0223/batter/actions/runs/48963174117. Workflow is read-only with respect to Git history. 39,713 checks passed, including 34,282 numeric values; maximum scaled discrepancy 7.44e-15. This is numerical repeatability of fixed intermediate inputs, not independent raw-source reconstruction or ecological replication.

## 3. Reproduce the conditional atlas and figures
Use the separately delivered v1.0.6 figure-replay package, whose SHA256 is 66199451058bf3dee2511e589de243cf733ad202163f0ffa1bcbd01f13108c43. Original input ZIP is GitHub Actions artifact 16153971970 from run 48030933581, SHA256 d6e15c27780b78de8f053429e67ed95115d4d74aa8894fb8d9deb56b2d870d36. It contains third-party inputs and is not newly republished here. If artifact retrieval expires, recover via source version and rights review; do not fabricate a replacement.
In a local authorised working directory, place the verified input ZIP with the figure package; run `python rebuild_atlas.py ndt8-immutable-inputs.zip derived`, then `python build_figures.py`. Required libraries numpy, pandas, scipy, matplotlib, geopandas, pyogrio; use the same Natural Earth basemap fixture as the verified figure package. Fig. 5 A–E replayed from fixed inputs; Fig. 5F uses earlier scenario summary, not a refit or repeat simulation. Previous verified receipt: FIGURE_BUILD_RECEIPT_v1.0.6_geometry.json. The atlas does not forecast actual heights, use, density or geographic risk.

## 4. Required before submission
- Reconcile original-source extraction scripts/recipes against exact versions, including source-level access conditions, and re-execute all results intended for the paper; do not treat this four-script replay as full end-to-end reproducibility.
- Obtain author/institutional review of rights scope, especially G3 capture sources, Castillo-Figueroa and compound trait tables. Original repository URLs and published dataset DOIs are preferred over unnecessary copies.
- Prepare a versioned external preservation deposit with reviewer access; choose licences separately for author-owned code, derived results and third-party material. Permanent DOI or private reviewer link must actually exist before the final statement. No deposit or approval is claimed.
- Confirm authorship, contributions, funding, conflicts, ethics and AI-use disclosure. Journal policy: https://www.onlinelibrary.wiley.com/page/journal/14610248/homepage/forauthors.html.

## Draft data/code availability text — NOT submission-ready
The analyses use previously published stratified bat observations and trait, phylogenetic and environmental datasets, identified in the manuscript and source registers. Code and fixed input identifiers are versioned in the accompanying repository, and the four core scripts have been rerun against their immutable inputs. Public source datasets will be cited by persistent identifier; where source reuse is restricted, the approved access route and extraction instructions will be documented. A permanent archive identifier or private peer-review access link will be added after the full data and rights review. This wording does not certify that repository deposit, permissions or all source-to-result workflows have been completed.
