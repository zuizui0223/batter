from pathlib import Path
import urllib.request as u,hashlib,json
P=Path(__file__).resolve().parent;A=P.parents[2]/'artifacts/accessible_prey_v1/raw';A.mkdir(parents=True,exist_ok=True)
def get(url,p,sha):
 if not p.exists():
  b=u.urlopen(u.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=90).read()
  assert hashlib.sha256(b).hexdigest()==sha
  p.write_bytes(b)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
for row in json.loads((P/'source_receipts.json').read_text()):get(row['url'],A/row['file'],row['sha256'])
tree='a8ec351797b522fa715976412b30d83aef975f01'
if not (A/'montana_tree').exists():
 b=u.urlopen('https://api.github.com/repos/smorales-mpgranch/MPG-Ranch-Bat-Diet-Study-2026/git/trees/'+tree+'?recursive=1',timeout=60).read()
 assert json.loads(b)['sha']==tree
 (A/'montana_tree').write_bytes(b)
r=json.loads((P/'swiss_mask_receipt.json').read_text());get(r['source_url'],A/'swiss_mmc1_docx',r['sha256'])
