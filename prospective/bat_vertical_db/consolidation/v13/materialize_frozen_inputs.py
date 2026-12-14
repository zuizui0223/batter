#!/usr/bin/env python3
"""Deliver all eleven original input byte streams pinned before v13 fitting."""
from __future__ import annotations
import argparse
import base64
import hashlib
import io
import json
from pathlib import Path
import zipfile

HERE = Path(__file__).resolve().parent


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--design-manifest', type=Path, required=True)
    ap.add_argument('--out-dir', type=Path, required=True)
    ap.add_argument('--receipt', type=Path, required=True)
    args = ap.parse_args()
    contract_bytes = (HERE / 'CONTRACT.json').read_bytes()
    contract = json.loads(contract_bytes)
    design_bytes = args.design_manifest.read_bytes()
    if sha(design_bytes) != contract['design_manifest_sha256']:
        raise ValueError('Canonical design differs')
    design = json.loads(design_bytes)
    pins = design['input_pins']
    payload = (HERE / 'frozen_inputs.zip.b64').read_bytes()
    archive_bytes = base64.b64decode(payload, validate=True)
    checked = {}
    with zipfile.ZipFile(io.BytesIO(archive_bytes)) as archive:
        if len(archive.namelist()) != len(pins) or set(archive.namelist()) != set(pins):
            raise ValueError('Input archive roster differs')
        if archive.testzip() is not None:
            raise ValueError('Input archive CRC failed')
        for name, expected in sorted(pins.items()):
            if Path(name).name != name:
                raise ValueError('Input filename is not flat')
            data = archive.read(name)
            if sha(data) != expected:
                raise ValueError('Input bytes differ from pre-fit pin: ' + name)
            destination = args.out_dir / name
            if destination.exists() and sha(destination.read_bytes()) != expected:
                raise ValueError('Refusing to overwrite another input: ' + name)
            checked[name] = data
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, data in checked.items():
        destination = args.out_dir / name
        if not destination.exists():
            destination.write_bytes(data)
        if sha(destination.read_bytes()) != pins[name]:
            raise ValueError('Input readback failed: ' + name)
    record = dict(status='EXACT_FROZEN_INPUT_BYTES_DELIVERED', input_file_count=len(pins),
                  input_sha256=pins, design_manifest_sha256=sha(design_bytes),
                  contract_sha256=sha(contract_bytes), zip_sha256=sha(archive_bytes),
                  payload_sha256=sha(payload), materializer_sha256=sha(Path(__file__).read_bytes()),
                  data_or_model_amended=False)
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    args.receipt.write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))


if __name__ == '__main__':
    main()
