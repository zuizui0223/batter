"""Retrieve official original trait source (do not redistribute full CC-BY-NC archive)."""
from pathlib import Path
import requests,hashlib
P=Path(__file__).resolve().parent
url='https://ipt.biodiversity.be/archive.do?r=arthropod-trait-dataset'
r=requests.get(url,timeout=90);r.raise_for_status()
p=P/'nw_europe_arthropods.zip';p.write_bytes(r.content)
expected='ffc505f8f642925a3323ce28228178d36a1e9d4aab24b55298d674a1d9f8873d'
assert hashlib.sha256(r.content).hexdigest()==expected,'Different source version; stop and audit'
print(p.name,len(r.content),expected)
