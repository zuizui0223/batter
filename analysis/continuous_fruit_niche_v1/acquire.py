"""Download exact public source snapshots. Fail if source bytes changed."""
from pathlib import Path
import requests,pandas as pd,hashlib,concurrent.futures
P=Path(__file__).resolve().parent
A=P.parents[2]/'artifacts/fruit_niche_v1';A.mkdir(parents=True,exist_ok=True)
base='https://gift.uni-goettingen.de/api/extended/index3.0.php'
receipt=pd.read_csv(P/'source_receipts.csv').set_index('file')
def get(k):
 if k=='fruit.xlsx':u='https://zenodo.org/api/records/15476707/files/NeotFruitMorpho.xlsx/content';p=None
 elif k=='manu.rda':u='https://raw.githubusercontent.com/funecology/fundiversity/main/data/traits_plants.rda';p=None
 elif k=='gift_meta.json':u=base;p={'query':'traits_meta'}
 elif k.startswith('gift_species_'):u=base;p={'query':'species','startat':int(k.split('_')[-1].split('.')[0])}
 else:u=base;p={'query':'traits','traitid':'1.6.2','biasref':1,'biasderiv':1,'startat':int(k.split('_')[-1].split('.')[0])}
 path=A/k
 if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest()==receipt.loc[k,'sha256']:return
 r=requests.get(u,params=p,timeout=120);r.raise_for_status()
 assert hashlib.sha256(r.content).hexdigest()==receipt.loc[k,'sha256'],f'Source changed: {k}; stop and audit'
 path.write_bytes(r.content)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:list(ex.map(get,receipt.index))
print('All 17 public source raw files verified against frozen SHA256 receipts')
