# Batch 2 follow-up audit receipt — 2026-12-13 JST

Audit-only follow-up to EVIDENCE_ADJUDICATION_BATCH2_RECEIPT_20261213.md. No ecological refits or manuscript/main changes.

## Legacy reconciliation
All 10 unique pinned source paths corresponding to the 22 path-only legacy claims were retrieved from their ledger-specified commits via the GitHub connector; each returned Git blob SHA matched the frozen decision corpus. Legacy ledger rows: 152 total, 109 exact links (71 exact blob, 16 exact pin/path, 22 newly exact pin/blob), 43 sources outside the decision-path census. Seven previously pending documents now have exact legacy links only; they are not newly scientifically adjudicated.

Frozen 665-document status: 48 prior selected-claim reviews, 66 batch-2 endpoint reviews (54 groups), 78 original-ledger-only exact links, 473 pending. Candidate claim catalog: 94 rows (63 + 31); not independent positive discoveries. Original 47-row Claude table unavailable for exact reconciliation.

## Headline metric recovery
Workflow https://github.com/zuizui0223/batter/actions/runs/49053931285 succeeded; job 150889278336; artifact 16649844341. Selected 6455 result/summary blobs, read 6452 (two decode errors, one size cap). Artifact SHA256 b092c1bd836d02a0d4c9fc883ca6de738e5829b0865644557892b28aa551249a; ZIP CRC checked. Numeric/context retrieval returned 148 genus-96.6 candidates across 55 blobs and 32 AUC-0.86 candidates across two blobs. The latter are a protocol caution and 31 rows of guild_summary.csv; their AUC point estimates range 0.605959–0.690155, not 0.86. Some numeric matches occur in CI bounds or unrelated columns. The independent_layer_sdm_validation/PROTOCOL.md at 6eff212d082b18155806ef3dd2318fcff0c4e548 line 11 explicitly cautions against importing proposed AUC 0.86–0.90 or 20% overlap change without exact version, endpoint, denominator, test set and source receipt. Neither headline established by this bounded retrieval. Do not label as disproven; unsearched history, external drafts, and artifacts may contain other evidence.

## Local deliverable
batter_evidence_audit_v2_1_20261213.zip — SHA256 249ec6c7687b00e6d027fa106b81d89b7b2458c6af9cab56d871da17e1d033b0; 682429 bytes, CRC checked. Includes 94-row catalog, 665-row revised crosswalk, 152-row legacy crosswalk, 54 review groups, 473-document pending queue, historical 118-row crosswalk, curation script, and versioned summary. The package is a local deliverable, not uploaded into the repository. Numerical anchors and provenance were checked, not raw ecological model reproduction.
