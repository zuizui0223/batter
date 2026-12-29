"""Recover public source snapshots; validate exact byte receipts, fail if versions drift."""
from pathlib import Path
import csv,hashlib,requests
P=Path(__file__).resolve().parent; A=P.parents[1].parent/'artifacts/bird_bat_niche_v1'
A.mkdir(parents=True,exist_ok=True)
for row in csv.DictReader((P/'source_receipts.csv').open()):
 dst=A/row['file']
 if not dst.exists():
  r=requests.get(row['url'],timeout=90);r.raise_for_status();dst.write_bytes(r.content)
 assert hashlib.sha256(dst.read_bytes()).hexdigest()==row['sha256'],dst
print('source snapshots validated')
