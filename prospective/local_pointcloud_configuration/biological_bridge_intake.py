"""Admission audit of independent public geometry/behaviour sources. No response modelling."""
from pathlib import Path
from urllib.parse import quote,urljoin
import csv,hashlib,io,json,re,zipfile
import requests,pandas as pd
OUT=Path('biological_bridge_output');OUT.mkdir(exist_ok=True)
R={'status':'START','sources':{},'scope':'Public file and schema audit only; no biological effect or direction scores.'}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('BIOLOGICAL_BRIDGE '+json.dumps(R,allow_nan=False),flush=True)
def get(url,cap=50_000_000):
    with requests.get(url,stream=True,timeout=(25,90),headers={'User-Agent':'Academic public data provenance audit'}) as q:
        q.raise_for_status()
        b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>cap:raise ValueError('byte cap')
        return bytes(b)
def csv_read(b):
    for enc in ('utf-8-sig','cp1252'):
        try:t=b.decode(enc);break
        except UnicodeDecodeError:pass
    else:raise ValueError('encoding')
    dialect=csv.Sniffer().sniff(t[:30000],delimiters=',;\t')
    df=pd.read_csv(io.StringIO(t),sep=dialect.delimiter,low_memory=False)
    return df,enc,dialect.delimiter
def summary(df):
    # Schema only. Do not reveal raw positions, location identifiers or response means.
    s={'rows':len(df),'columns':list(df.columns),'types':{str(k):str(v) for k,v in df.dtypes.items()},'missing':{str(k):int(v) for k,v in df.isna().sum().items()},'unique_counts':{str(k):int(df[k].nunique()) for k in df.columns}}
    return s
def zenodo():
    key='solar'
    a={'record_id':10149959};R['sources'][key]=a
    m=json.loads(get('https://zenodo.org/api/records/10149959',4_000_000))
    assert int(m['id'])==10149959 and 'solar farms' in m['metadata']['title'].lower()
    a['title']=m['metadata']['title'];a['doi']=m['metadata']['doi']
    a['manifest']=[{k:f.get(k) for k in ('key','size','checksum')} for f in m['files']]
    f=next(f for f in m['files'] if f['key']=='data_bats_barre et al 2023.csv')
    assert f['checksum']=='md5:60ce63b79fd8a5b9bc4771997de97839'
    b=get(f['links']['self'],8_000_000);assert len(b)==int(f['size']) and hashlib.md5(b).hexdigest()==f['checksum'].split(':')[1]
    d,enc,sep=csv_read(b)
    a.update(status='SCHEMA_VERIFIED',sha256=hashlib.sha256(b).hexdigest(),encoding=enc,delimiter=sep,**summary(d))
    (OUT/'solar.csv').write_bytes(b)
def dryad():
    key='hedgerows'
    a={'doi':'10.5061/dryad.9s4mw6mvz'};R['sources'][key]=a
    base='https://datadryad.org'
    def href(x,k):return urljoin(base,x['_links'][k]['href'])
    m=json.loads(get(base+'/api/v2/datasets/doi%3A'+quote(a['doi'],safe=''),4_000_000))
    assert 'hedgerows' in m['title'].lower()
    a['title']=m['title']
    v=max(json.loads(get(href(m,'stash:versions'),5_000_000))['_embedded']['stash:versions'],key=lambda x:int(x['versionNumber']))
    fs=json.loads(get(href(v,'stash:files'),5_000_000))['_embedded']['stash:files']
    a['version']=v['versionNumber'];a['manifest']=[{k:x.get(k) for k in ('path','size','digest','digestType')} for x in fs]
    assert sum(int(f['size']) for f in fs)<=25_000_000
    b=get(href(v,'stash:download'),40_000_000)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        for f in fs:
            name=f['path']
            hits=[n for n in z.namelist() if n==name or n.endswith('/'+name)]
            assert len(hits)==1,(name,hits)
            c=z.read(hits[0])
            assert len(c)==int(f['size'])
            if f.get('digest'):
                assert hashlib.new(f['digestType'].lower().replace('-',''),c).hexdigest()==f['digest'].lower()
            if name.lower().endswith('.csv') and 'hegderow' in name.lower():
                d,enc,sep=csv_read(c)
                a['csv']={'name':name,'sha256':hashlib.sha256(c).hexdigest(),'encoding':enc,'delimiter':sep,**summary(d)}
                (OUT/'hedgerows.csv').write_bytes(c)
            if name.lower().endswith(('.md','.txt')) and 'readme' in name.lower():
                for enc in ('utf-8-sig','cp1252'):
                    try:t=c.decode(enc);break
                    except UnicodeDecodeError:pass
                a['documentation']=t[:18000]
    assert 'csv' in a
    a['status']='SCHEMA_VERIFIED'
for key,fun in [('solar',zenodo),('hedgerows',dryad)]:
    try:fun()
    except Exception as e:R['sources'].setdefault(key,{}).update(status='SOURCE_OR_SCHEMA_STOP',error_type=type(e).__name__,error=str(e)[:400])
    save()
R['status']='INTAKE_COMPLETE';save()
