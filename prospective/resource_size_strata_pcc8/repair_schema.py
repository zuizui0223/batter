"""Repair source-only CSV parsing; validate member hashes rather than regenerated ZIP bytes."""
from pathlib import Path
import hashlib,zipfile,io,json,urllib.request,csv
import pandas as pd
HERE=Path(__file__).resolve().parent
f=HERE/'SOURCE_READBACK.json';source=json.loads(f.read_text())['sources']['boettger']
manifest={Path(x['path']).name:x for x in source['manifest']}
original=HERE/'intake_artifact'/'source_files'/'boettger'
ind=next(x for x in manifest if x.endswith('__Individuals.csv'))
b0=(original/ind).read_bytes()
assert hashlib.sha256(b0).hexdigest()==manifest[ind]['digest']
r={'original_individual_hash_verified':True,'files':[]}
try:
    url='https://datadryad.org/api/v2/versions/434337/download'
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public source verification','Accept':'*/*'}),timeout=35) as f:
        b=f.read(4000001);r['http']=f.status
    r['archive_sha256']=hashlib.sha256(b).hexdigest();r['original_archive_sha256']=source['requests'][-1]['sha256']
    r['same_zip_bytes']=r['archive_sha256']==r['original_archive_sha256']
    assert len(b)<=4000000
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        mapping={Path(x.filename).name:x for x in z.infolist() if not x.is_dir()}
        assert set(manifest)<=set(mapping)
        for name,h in manifest.items():
            raw=z.read(mapping[name]);assert hashlib.sha256(raw).hexdigest()==h['digest'] and len(raw)==h['size'],name
            if name==ind:assert raw==b0
            for enc in ['utf-8-sig','cp1252','latin-1']:
                try:tx=raw.decode(enc);break
                except UnicodeDecodeError:continue
            if '\ufffd' in tx:raise ValueError('replacement character')
            receipt={'name':name,'sha256':h['digest'],'encoding':enc}
            if name.endswith('.csv'):
                sep=csv.Sniffer().sniff(tx[:30000],delimiters=';,\t').delimiter
                d=pd.read_csv(io.StringIO(tx),sep=sep)
                receipt.update(delimiter=sep,rows=len(d),columns=[str(k) for k in d.columns],missing={str(k):int(v) for k,v in d.isna().sum().items()})
                receipt['categorical_support']={str(k):{'unique':int(d[k].nunique()),'counts':{str(a):int(v) for a,v in d[k].value_counts(dropna=False).items()} if d[k].nunique()<=30 else None} for k in d.columns if any(t in str(k).lower() for t in ['strat','height','plot','sample','family','species','habit','site','sex'])}
            else:receipt['readme']=tx
            r['files'].append(receipt)
    r['status']='verified'
except Exception as exc:r.update(status='source_stop',error=type(exc).__name__+': '+str(exc)[:400])
(HERE/'BOETTGER_REPAIR_FINAL.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('REPAIR_FINAL',json.dumps(r,allow_nan=False),flush=True)
