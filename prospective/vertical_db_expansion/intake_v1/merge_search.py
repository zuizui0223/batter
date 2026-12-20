import sys,json,zipfile,csv,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'source/prospective/bat_vertical_db/systematic_search'))
from search import merge
p=Path(__file__).parent
records=[]
for fn in ['search_initial.zip','search_retry.zip']:
 with zipfile.ZipFile(p/fn) as z:
  assert z.testzip() is None
  good={r['query_id'] for r in json.loads(z.read('query_receipts.json')) if r['complete']}
  for l in z.read('native_records.jsonl').splitlines():
   r=json.loads(l)
   for q in r['query_ids']:
    if q in good:records.append(dict(r,query_id=q))
n,c=merge(records)
assert (len(records),len(n),len(c))==(791,737,660), (len(records),len(n),len(c))
with open(p/'candidates.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(c[0]));w.writeheader();w.writerows(c)
for i,r in enumerate(c): print(i,r['title'])
