#!/usr/bin/env python3
"""Materialize assigned CI artifacts from private stdin URLs; save public receipts."""
from __future__ import annotations
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import sys
import urllib.request
import zipfile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', type=Path, required=True)
    args = ap.parse_args()
    root = args.out_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    items = json.load(sys.stdin)

    def transfer(item):
        art = item['artifact']
        name = art['name']
        if Path(name).name != name or not name.startswith('bat-vertical-v15-trait-blocks-'):
            raise ValueError('Unexpected artifact name')
        folder = root / name
        folder.mkdir(exist_ok=True)
        receipt = folder / 'retrieval_receipt.json'
        target = folder / 'archive.zip'
        if receipt.exists():
            old = json.loads(receipt.read_text())
            if (old['artifact_id'], old['run_id'], old['head_sha']) != (art['id'], item['run_id'], item['head_sha']):
                raise ValueError('Different archive owner')
            if hashlib.sha256(target.read_bytes()).hexdigest() != old['zip_sha256']:
                raise ValueError('Saved archive bytes changed')
            return dict(name=name, status='already_materialized_and_hash_checked')
        partial = folder / 'archive.partial'
        with urllib.request.urlopen(item['download_url'], timeout=90) as src, partial.open('wb') as dest:
            while block := src.read(1024 * 1024):
                dest.write(block)
        digest = hashlib.sha256(partial.read_bytes()).hexdigest()
        if art.get('digest') and art['digest'] != 'sha256:' + digest:
            raise ValueError('GitHub artifact digest mismatch')
        payload = folder / 'payload'
        payload.mkdir(exist_ok=True)
        with zipfile.ZipFile(partial) as archive:
            members = archive.infolist()
            for member in members:
                if not (payload / member.filename).resolve().is_relative_to(payload):
                    raise ValueError('Unsafe ZIP member')
            bad = archive.testzip()
            if bad is not None:
                raise ValueError('ZIP CRC failure: ' + bad)
            archive.extractall(payload)
        partial.rename(target)
        public = {k: v for k, v in item.items() if k != 'download_url'}
        (folder / 'artifact_metadata.json').write_text(json.dumps(public, indent=2) + '\n')
        evidence = dict(status='MATERIALIZED_AND_CRC_VERIFIED', artifact_id=art['id'],
                        artifact_name=name, run_id=item['run_id'], head_sha=item['head_sha'],
                        zip_sha256=digest, zip_bytes=target.stat().st_size, members=len(members))
        receipt.write_text(json.dumps(evidence, indent=2) + '\n')
        return evidence

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(transfer, items):
            print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
