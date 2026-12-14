#!/usr/bin/env python3
"""Materialize the byte-frozen v15 trait-block design and its three audit tables."""
from __future__ import annotations

import argparse
import base64
import hashlib
import io
import json
from pathlib import Path
import zipfile

HERE = Path(__file__).resolve().parent
NAMES = {"design_manifest.json", "effort_overlay.csv", "job_offset_census.csv", "model_block_membership.csv"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    args = parser.parse_args()
    contract = json.loads(args.contract.read_text())
    bundle = base64.b64decode((HERE / "frozen_design.zip.b64").read_bytes(), validate=False)
    with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
        require(len(archive.namelist()) == 4 and set(archive.namelist()) == NAMES,
                "Frozen design bundle has an unexpected member")
        require(archive.testzip() is None, "Frozen design bundle CRC failed")
        payloads = {name: archive.read(name) for name in NAMES}
    require(digest(payloads["design_manifest.json"]) == contract["design_manifest_sha256"],
            "Frozen v15 design differs from contract")
    design = json.loads(payloads["design_manifest.json"])
    require(design["builder_sha256"] == contract["prepare_code_sha256"], "Design builder pin differs")
    require(digest((HERE / "prepare_trait_blocks.py").read_bytes()) == contract["prepare_code_sha256"],
            "Frozen design builder code changed")
    require(digest((HERE / "run_trait_blocks.py").read_bytes()) == contract["source_code_sha256"],
            "Frozen model adapter changed")
    require(design["trait_blocks"]["scenario_ids"] == contract["scenario_ids"] == ["nominal_6_7", "ratio_1", "ratio_5_7"],
            "Frozen alternatives differ")
    require(set(design["v15_output_pins"]) == NAMES - {"design_manifest.json"},
            "Audit member roster differs")
    for name, pin in design["v15_output_pins"].items():
        require(digest(payloads[name]) == pin, "Audit member hash differs: " + name)
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    for name, payload in payloads.items():
        destination = out / name
        require(not destination.exists() or destination.read_bytes() == payload,
                "Existing materialized design differs: " + name)
    for name, payload in payloads.items():
        (out / name).write_bytes(payload)
    receipt = dict(status="EXACT_FROZEN_V15_DESIGN_DELIVERED", zip_crc="passed",
                   bundle_sha256=digest(bundle), contract_sha256=digest(args.contract.read_bytes()),
                   file_pins={name: digest(value) for name, value in sorted(payloads.items())},
                   scientific_data_changed=False, model_fitted=False)
    (out / "delivery_receipt.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    print(json.dumps(receipt, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
