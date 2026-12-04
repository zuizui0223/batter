"""Verify published Table A4.1 and recover per-season denominators."""
import hashlib, zipfile, re, io, sys, json
from pathlib import Path
import pandas as pd, numpy as np
ROOT=Path(__file__).resolve().parent; DATA=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data')
p=DATA/'fd13-season-counts.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()=='c298c50cf0512797e848ca7ecefecff1407a57bf0eb3b040cd4c47efb4c1de40'
with zipfile.ZipFile(p) as z:
 assert z.testzip() is None
 r=json.loads(z.read('receipt.json'));b=z.read(r['file']);assert len(b)==r['bytes'] and hashlib.md5(b).hexdigest()==r['md5']=='eff5d9a363094da6ca54e0fa03a8644c' and hashlib.sha256(b).hexdigest()==r['sha256']=='ef2011b6acaf48e32d9dc15ac41e012ff9ab219227900b6e11a89f9b933bce46'
a=pd.read_excel(io.BytesIO(b),header=None);assert a.shape==(22,13);assert a.iloc[4,[1,3,5,7,9,11]].tolist()==['dry','wet','dry','wet','dry','wet']
def count(v):
 if isinstance(v,(int,float)):
  assert np.isfinite(v) and v>=0 and v==int(v);return int(v)
 s=str(v).strip().splitlines();assert all(re.fullmatch(r'\s*(?:-|\d+)\s*',x) for x in s),v
 return sum(int(x.strip()) for x in s if x.strip()!='-')
rows=[];sums=np.zeros(11,dtype=int)
for _,r in a.iloc[6:21].iterrows():
 n=r[0].splitlines()[0].strip();assert re.fullmatch(r'[A-Z][a-z]+ [a-z]+',n),n
 v=np.array([count(x) for x in r[1:12]]);sums+=v;dry=int(v[[0,1,4,5,8,9]].sum());wet=int(v[[2,3,6,7,10]].sum());assert dry+wet==count(r[12]);rows.append({'species':n.lower().replace(' ','_'),'dry_samples':dry,'wet_samples':wet})
assert np.array_equal(sums,[count(x) for x in a.iloc[21,1:12]])
r=pd.DataFrame(rows);assert r.species.is_unique and len(r)==15 and int(r[['dry_samples','wet_samples']].to_numpy().sum())==454
r.to_csv(ROOT/'verified_madagascar_season_counts.csv',index=False);print(r.to_string(index=False));print('Total:',r[['dry_samples','wet_samples']].sum().to_dict())
