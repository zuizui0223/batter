"""Bounded official Dryad expanded archive, source schema only."""
import urllib.request,hashlib,json,zipfile,io
from pathlib import Path
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
url='https://datadryad.org/api/v2/versions/286547/download'
H={'Auto_UC_orginial.csv':(28959294,'ee4e5f78392e936ae1120832dd45040a60c7cec031e39db0d623e8dcff3dbe1e'),'Auto_UC_species_clean.csv':(80235,'cd4dd59e8e6ad93ed60bcd2c568f997cd97b7872846f1377bdd47f84749900c7'),'README.md':(1538,'2fed5276a952f0147a396734a2772abdf787c14145238fc5ca972599daaf7855'),'README.txt':(6850,'b4676856470564efacb54b0a0ff794f95f08e6ea942ae0f339847a80e65ed21f')}
r={'url':url,'version':5,'files':[]}
try:
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public source verification','Accept':'*/*'}),timeout=60) as f:b=f.read(40_000_001)
    assert len(b)<=40_000_000
    r['archive_bytes']=len(b);r['archive_sha256']=hashlib.sha256(b).hexdigest()
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(a.file_size for a in z.infolist())<=40_000_000 and z.testzip() is None
        members={Path(a.filename).name:a for a in z.infolist() if not a.is_dir()}
        assert set(members)==set(H)
        for name,(size,digest) in H.items():
            x=z.read(members[name]);assert len(x)==size and hashlib.sha256(x).hexdigest()==digest,name
            receipt=dict(name=name,bytes=size,sha256=digest)
            if name=='Auto_UC_orginial.csv':
                d=pd.read_csv(io.BytesIO(x),low_memory=False,encoding='utf-8-sig')
                receipt.update(rows=len(d),columns=[str(k) for k in d.columns],types={str(k):str(v) for k,v in d.dtypes.items()},missing={str(k):int(v) for k,v in d.isna().sum().items()},unique={str(k):int(d[k].nunique()) for k in d.columns})
                # Low-cardinality field labels only; not file paths/individual IDs.
                receipt['categories']={str(k):{str(a):int(v) for a,v in d[k].value_counts(dropna=False).items()} for k in d.columns if d[k].nunique()<=40 and (any(v in str(k).lower() for v in ['season','location','transect','distance','habitat','species','strat','type','class','site','quality','count','pass','confidence','detector']))}
                receipt['numeric_fields']={str(k):{'min':float(d[k].min()),'max':float(d[k].max()),'zero':int(d[k].eq(0).sum())} for k in d.select_dtypes(include='number') if d[k].notna().any() and np.isfinite(d[k].dropna()).all()}
                (HERE/'original_source.csv').write_bytes(x)
            elif name.lower().startswith('readme'):
                receipt['readme']=x.decode('utf-8-sig',errors='replace')[:12000]
            r['files'].append(receipt)
    r['status']='verified'
except Exception as e:r.update(status='source_stop',error=type(e).__name__+': '+str(e)[:400])
(HERE/'RAW_RECEIPT.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('RAW_SOURCE',json.dumps(r,allow_nan=False),flush=True)
