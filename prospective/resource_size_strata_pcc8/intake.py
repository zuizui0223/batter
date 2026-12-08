"""PCC8 public original data intake, no ecological scores."""
import json,hashlib,urllib.request,urllib.parse,zipfile,io,pathlib,concurrent.futures,collections
import pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
BASE='https://datadryad.org'
SOURCES={'diniz':('10.5061/dryad.sxksn03gp',['abundances.xlsx','moth_traits.xlsx','README.md']),
         'boettger':('10.5061/dryad.w3r22816r',['Moth_comm_more_diverse_in_understory_than_canopy_tropical_lowland_rainforest_nw_Ecuador__Individuals.csv','Moth_comm_more_diverse_in_understory_than_canopy_tropical_lowland_rainforest_nw_Ecuador__Species.csv','README.md']),
         'sivault':('10.5061/dryad.xpnvx0kq2',None)}
def inspect(item):
    key,(doi,wanted)=item;r={'doi':doi,'requests':[],'files':[]}
    def get(url,cap=12_000_000):
        assert url.startswith(BASE+'/api/')
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public source verification','Accept':'*/*'}),timeout=35) as f:
                b=f.read(cap+1);status=f.status
            assert len(b)<=cap
            r['requests'].append(dict(url=url,status=status,size=len(b),sha256=hashlib.sha256(b).hexdigest()))
            return b
        except Exception as exc:
            r['requests'].append(dict(url=url,error=str(exc)[:350]));raise
    def obj(url):return json.loads(get(url))
    def href(j,k):
        a=j.get('_links',{}).get(k,{}).get('href','')
        return urllib.parse.urljoin(BASE,a) if a else ''
    try:
        m=obj(BASE+'/api/v2/datasets/doi%3A'+urllib.parse.quote(doi,safe=''))
        assert m['identifier'].lower()=='doi:'+doi
        r['metadata']={k:m.get(k) for k in ['title','identifier','publicationDate','license','versionNumber']}
        vv=obj(href(m,'stash:versions'))['_embedded']['stash:versions']
        v=max([x for x in vv if x.get('publicationDate')],key=lambda x:int(x['versionNumber']))
        vid=v.get('id') or href(v,'self').rsplit('/',1)[-1]
        r['version']=dict(id=vid,number=v['versionNumber'])
        fs=obj(href(v,'stash:files') or BASE+'/api/v2/versions/'+str(vid)+'/files')['_embedded']['stash:files']
        r['manifest']=[{k:f.get(k) for k in ['path','size','digest','digestType']} for f in fs]
        manifest={pathlib.Path(f['path']).name:f for f in fs}
        if wanted is None:wanted=[x for x in manifest if x.lower().endswith(('.xlsx','.csv','.md','.txt'))]
        assert set(wanted)<=set(manifest)
        assert sum(int(f['size']) for f in fs)<10_000_000
        raw=get(href(v,'stash:download') or BASE+'/api/v2/versions/'+str(vid)+'/download')
        out=HERE/'source_files'/key;out.mkdir(parents=True,exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert z.testzip() is None
            zmap={pathlib.Path(a.filename).name:a for a in z.infolist() if not a.is_dir()}
            for name in wanted:
                f=manifest[name];b=z.read(zmap[name]);assert len(b)==int(f['size'])
                if f.get('digest') and f.get('digestType'):
                    assert hashlib.new(str(f['digestType']).lower().replace('-',''),b).hexdigest()==str(f['digest']).lower()
                receipt=dict(name=name,size=len(b),sha256=hashlib.sha256(b).hexdigest(),sheets=[])
                (out/name).write_bytes(b)
                if name.lower().endswith('.xlsx'):
                    with zipfile.ZipFile(io.BytesIO(b)) as w:assert w.testzip() is None
                    sheets=pd.read_excel(io.BytesIO(b),sheet_name=None)
                elif name.lower().endswith('.csv'):
                    d=pd.read_csv(io.BytesIO(b),sep=None,engine='python',encoding='utf-8-sig')
                    sheets={'csv':d}
                else:
                    receipt['readme']=b.decode('utf-8-sig',errors='replace')[:22000];sheets={}
                for sheet,d in sheets.items():
                    info=dict(sheet=sheet,rows=len(d),cols=[str(x) for x in d.columns],missing={str(k):int(v) for k,v in d.isna().sum().items()},types={str(k):str(v) for k,v in d.dtypes.items()})
                    for k in d.columns:
                        name2=str(k).lower()
                        if name2 in ['polgroup','group','level','stratum','strata','family','habitat','sex','treatment']:
                            info.setdefault('categories',{})[str(k)]={str(a):int(v) for a,v in d[k].value_counts(dropna=False).items()}
                        if name2 in ['plot','species','site','sample','samplingevent','sampling_event']:
                            info.setdefault('unique',{})[str(k)]=int(d[k].nunique())
                    receipt['sheets'].append(info)
                r['files'].append(receipt)
        r['status']='verified'
    except Exception as exc:r.update(status='source_stop',error=type(exc).__name__+': '+str(exc)[:500])
    return key,r
def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:result=dict(pool.map(inspect,SOURCES.items()))
    (HERE/'SOURCE_RECEIPT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for key,r in result.items():print('SOURCE',key,json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':main()
