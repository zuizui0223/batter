"""Download only publicly documented, successfully recovered assets. Check frozen digests before use."""
from pathlib import Path
import urllib.request,zipfile,json,hashlib
P=Path(__file__).parent;A=P.parents[2]/'artifacts/vertical_resources_v1';A.mkdir(parents=True,exist_ok=True)
receipt=json.loads((P/'source_manifest.json').read_text())
for f in receipt:
 if f['source_type']!='download':continue
 p=A/f['file']
 if not p.exists():
  with urllib.request.urlopen(f['url'],timeout=90) as r:p.write_bytes(r.read())
 if hashlib.sha256(p.read_bytes()).hexdigest()!=f['sha256']:raise RuntimeError('source version changed: '+f['file'])
with zipfile.ZipFile(A/'amazon_supp.zip') as z:
 for i in [2,3]:
  name=f'41598_2022_5677_MOESM{i}_ESM.pdf'
  (A/'amazon_supp').mkdir(exist_ok=True);(A/'amazon_supp'/name).write_bytes(z.read(name))
