#!/usr/bin/env python3
"""Deliver the exact locally frozen v13 design to every worker.

The original v09 input pins and all supported fold semantics are independently
checked again by the model runner. We do not regenerate machine-sensitive
diagnostic JSON inside CI and do not change the scientific design checksum.
"""
from pathlib import Path
import argparse
import base64
import gzip
import hashlib
import json

HERE = Path(__file__).resolve().parent

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', type=Path, required=True)
    args = ap.parse_args()
    contract = json.loads((HERE / 'CONTRACT.json').read_bytes())
    payload = gzip.decompress(base64.b64decode((HERE / 'design_manifest.json.gz.b64').read_bytes(), validate=True))
    digest = hashlib.sha256(payload).hexdigest()
    if digest != contract['design_manifest_sha256']:
        raise ValueError('Frozen design payload SHA256 differs from contract')
    design = json.loads(payload)
    if design['cohort'] != contract['cohort'] or len(design['numerical_universe']['pair_ids']) != contract['rows']:
        raise ValueError('Frozen design identity differs from contract')
    args.out_dir.mkdir(parents=True, exist_ok=True)
    path = args.out_dir / 'design_manifest.json'
    if path.exists() and path.read_bytes() != payload:
        raise ValueError('Refusing to replace a different existing design')
    path.write_bytes(payload)
    receipt = {
        'status': 'EXACT_CANONICAL_DESIGN_DELIVERED',
        'design_manifest_sha256': digest,
        'design_bytes': len(payload),
        'contract_sha256': hashlib.sha256((HERE / 'CONTRACT.json').read_bytes()).hexdigest(),
        'materializer_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'input_and_fold_semantics_checked_by_runner': True,
        'scientific_design_amended': False,
        'local_regeneration_performed': False,
    }
    (args.out_dir / 'materialization_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt))

if __name__ == '__main__':
    main()
