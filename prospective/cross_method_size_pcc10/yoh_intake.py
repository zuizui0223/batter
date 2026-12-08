"""Yoh original public clean dataset: source-only verification."""
import hashlib,json,urllib.request,urllib.parse,zipfile,io
from pathlib import Path
import pandas as pd
HERE=Path(__file__).resolve().parent
base='https://datadryad.org'
doi='10.5061/dryad.0vt4b8h2d'
r={'doi':doi,'requests':[],'files':[]}
def get(url,cap=4_000_000):
    assert url.startswith(base+'/api/')
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public source verification','Accept':'*/*'}),timeout=35) as f:b=f.read(cap+1)
        assert len(b)<=cap
        r['requests'].append(dict(url=url,size=len(b),sha256=hashlib.sha256(b).hexdigest()))
        return b
    except Exception as e:
        r['requests'].append(dict(url=url,error=str(e)[:300]));raise
def obj(url):return json.loads(get(url))
def href(j,k):
    return urllib.parse.urljoin(base,j.get('_links',{}).get(k,{}).get('href',''))
try:
    m=obj(base+'/api/v2/datasets/doi%3A'+urllib.parse.quote(doi,safe=''))
    r['metadata']={k:m.get(k) for k in ['title','identifier','license','publicationDate','versionNumber']}
    assert 'vertical stratification' in m['title'].lower()
    vv=obj(href(m,'stash:versions'))['_embedded']['stash:versions']
    v=min([v for v in vv if v.get('publicationDate')],key=lambda v:int(v['versionNumber']))
    vid=v.get('id') or href(v,'self').rsplit('/',1)[-1]
    r['version']=dict(id=vid,number=v['versionNumber'],publicationDate=v['publicationDate'])
    fs=obj(href(v,'stash:files'))['_embedded']['stash:files']
    r['manifest']=[{k:x.get(k) for k in ['path','size','digest','digestType']} for x in fs]
    wanted={Path(x['path']).name:x for x in fs if Path(x['path']).name in ['Auto_UC_species_clean.csv','README.txt','README.md']}
    assert 'Auto_UC_species_clean.csv' in wanted and any(n.lower().startswith('readme') for n in wanted)
    assert sum(int(x['size']) for x in fs)<3_000_000
    raw=get(href(v,'stash:download'))
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        members={Path(x.filename).name:x for x in z.infolist() if not x.is_dir()}
        for n,x in wanted.items():
            b=z.read(members[n]);assert len(b)==int(x['size'])
            assert hashlib.new(str(x['digestType']).lower().replace('-',''),b).hexdigest()==str(x['digest']).lower()
            item=dict(name=n,sha256=hashlib.sha256(b).hexdigest(),size=len(b))
            if n.endswith('.csv'):
                df=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig');item.update(rows=len(df),columns=list(df.columns),missing={str(k):int(v) for k,v in df.isna().sum().items()},types={str(k):str(v) for k,v in df.dtypes.items()},unique={str(k):int(df[k].nunique()) for k in df.columns})
                item['categories']={str(k):{str(a):int(v) for a,v in df[k].value_counts(dropna=False).items()} for k in df.columns if df[k].nunique()<=12 and not pd.api.types.is_numeric_dtype(df[k])}
            else:item['readme']=b.decode('utf-8-sig')
            r['files'].append(item)
            (HERE/('yoh_'+n)).write_bytes(b)
    r['status']='verified'
except Exception as e:r.update(status='source_stop',error=type(e).__name__+': '+str(e)[:300])
(HERE/'YOH_RECEIPT.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('YOH_SOURCE',json.dumps(r,allow_nan=False),flush=True)
