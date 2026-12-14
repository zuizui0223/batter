# Completed v12–diet join audit

This directory preserves the completed source/key audit without changing v12 or the DSEL analyses. Five source-checked DSEL species have no exact intersection with v12's fixed 24-taxon, 91-row capture cohort. The diet term in v12 is a species-level trait; it is not a measured local resource or diet sample.

## Contents

- `V12_BRIDGE_REVIEW.md`: original completed scientific/data admission report, preserved byte-for-byte.
- `source_receipt.json` and `v12_bridge_receipt.json`: original archive/input/output identity checks, preserved without trimming.
- `compact/`: exact five-species join decisions, 24-key taxon roster, 91 capture-pair keys, panel source keys, coordinate candidates, and diet-source metadata.
- `inventory/`: the executed `build_dsel_join_inventory.py` source, its original inventory/support tables, notes, receipt, and source-checked species roster.
- `COPY_MANIFEST.json`: original paths, sizes, SHA256 values, and byte-identity checks for the preserved files.

The source archive, original input CSVs/SQLite, and decoded large design manifest are retained in the accompanying audit artifact rather than duplicated here. No source archive or large prediction table is included in this directory.

## Original paths and provenance

The original audit directory was `/workspace/scratch/01c8ab6ba3f4/v12_bridge/`. The copied report and receipts retain their historical paths unchanged. In this repository copy, the source-checked `dsel_species_roster.tsv` is under `inventory/`; its SHA256 is the same value recorded in `v12_bridge_receipt.json`. The full originals referenced as `source_artifact/extracted/` belong to the accompanying artifact.

The inventory script was executed from the original `v12_bridge/` directory and resolves its workspace root relative to its own file location. Its exact bytes are preserved under `inventory/`; do not infer that moving it there changes the intended source layout. Reproduction requires restoring it at the recorded original relative location with the receipt-pinned inputs from earlier DSEL stages and the v12 artifact. Future path portability changes must be separate, newly identified code.

The archive SHA256/CRC checks, manifest decoding, and compact exports were performed through inline Python during the audit. Their original outputs are recorded in the retained receipts. No new executable is presented as if it had performed those checks. The persistent source-audit script in `inventory/` is the actual file used for its reported inventory and support audit.

## Immutable source and readback

The v12 readback source is commit `a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf` in `zuizui0223/batter`. The exact input came from Actions run `49179304310`, artifact `16703611786`; the original archive SHA256, CRC result, and both input CSV pins are retained in `source_receipt.json` and `v12_bridge_receipt.json`.

After final publication, compare all preserved paths' blob identities with `COPY_MANIFEST.json`. Read back the two source receipts, `compact/dsel_v12_exact_species_join.csv`, and `inventory/dsel_join_inventory_receipt.json` from the final immutable commit. Confirm 5-versus-24 keys, the empty exact intersection, the 91-row cohort, and the unchanged original input hashes. No new fitting or scoring is needed to verify publication.
