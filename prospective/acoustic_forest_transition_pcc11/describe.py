"""PCC11B descriptive complete-case contrasts; source geometry audit."""
import json,urllib.request,urllib.parse
from pathlib import Path
import numpy as np,pandas as pd
from census import read
HERE=Path(__file__).resolve().parent
def main():
    d,mapping,K=read()
    coords=['Season','Location','Transect','Distance']
    station=d.groupby(coords).Habitat.agg(lambda x:sorted(set(x))).reset_index()
    geo=[]
    for key,x in station.groupby(coords[:3]):
        neg=set(x.loc[x.Distance<0,'Distance']);pos=set(x.loc[x.Distance>0,'Distance'])
        both=x[x.Habitat.map(len)==2]
        bn=set(both.loc[both.Distance<0,'Distance']);bp=set(both.loc[both.Distance>0,'Distance'])
        geo.append(dict(zip(coords[:3],key),distances=sorted(x.Distance.tolist()),n=len(x),negative=len(neg),positive=len(pos),edge=int(x.Distance.eq(0).sum()),both_layers=len(both),both_neg=len(bn),both_pos=len(bp),symmetric=len({-z for z in neg}&pos),symmetric_both_layers=len({-z for z in bn}&bp)))
    print('GEOMETRY',json.dumps(geo),flush=True)
    pair=d.pivot(index=coords+['Species'],columns='Habitat',values='No.').reset_index().dropna(subset=['C','U'])
    pair=pair[pair.Distance.ne(0)].copy()
    pair['d']=pair.Distance.abs();pair['side']=np.where(pair.Distance.gt(0),'primary','secondary')
    f=pair.pivot(index=['Season','Location','Transect','d','Species'],columns='side',values=['C','U'])
    f.columns=['_'.join(a) for a in f.columns];f=f.reset_index().dropna()
    f=f[f.Species.isin(mapping)].copy()
    f['mass']=f.Species.map({k:v['mass'] for k,v in mapping.items()})
    out={}
    for name,n,cap in [('min5',5,None),('min1',1,None),('min10',10,None),('cap30',5,30)]:
        x=f[(f.C_primary+f.U_primary>=n)&(f.C_secondary+f.U_secondary>=n)].copy()
        def logodds(side):
            c=x['C_'+side].to_numpy(float);u=x['U_'+side].to_numpy(float)
            if cap:
                n=c+u;w=np.minimum(n,cap)/n;c=c*w+.5;u=u*w+.5
            return np.log(c/u)
        x['D']=logodds('primary')-logodds('secondary')
        first=x.groupby(['Species','Location','Transect','Season']).D.mean().reset_index()
        second=first.groupby(['Species','Location','Transect']).D.mean().reset_index()
        third=second.groupby('Species').D.mean()
        s=[]
        for k,y in x.groupby('Species'):
            a=float(third[k]);s.append(dict(code=k,species=mapping[k]['species'],mass_g=mapping[k]['mass'],D=a,odds_ratio=float(np.exp(a)),n=len(y),sites=y.Location.nunique(),transects=y.Transect.nunique(),positive=int((y.D>0).sum()),negative=int((y.D<0).sum()),ties=int((y.D==0).sum()),range=[float(y.D.min()),float(y.D.max())]))
        r=dict(rows=len(x),species=sorted(s,key=lambda a:a['mass_g']),locations=sorted(x.Location.unique()),transects=sorted(x.Transect.unique()),ledger=x.to_dict('records'))
        out[name]=r;print('CONTRAST',name,json.dumps(r,allow_nan=False),flush=True)
    v={}
    base='https://datadryad.org'
    def get(url):
        assert url.startswith(base+'/api/')
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public source verification','Accept':'application/json'}),timeout=20) as f:
            b=f.read(1000001)
        assert len(b)<=1000000
        return json.loads(b)
    try:
        m=get(base+'/api/v2/datasets/doi%3A'+urllib.parse.quote('10.5061/dryad.0vt4b8h2d',safe=''))
        vs=get(urllib.parse.urljoin(base,m['_links']['stash:versions']['href']))['_embedded']['stash:versions']
        for a in vs:
            vid=a.get('id') or a['_links']['self']['href'].rsplit('/',1)[-1]
            if not a.get('publicationDate'):continue
            u=urllib.parse.urljoin(base,a['_links']['stash:files']['href'])
            j=get(u)
            files=j['_embedded']['stash:files']
            v[str(vid)]=dict(version=a.get('versionNumber'),published=a.get('publicationDate'),total=j.get('total'),count=len(files),files=[{k:f.get(k) for k in ['path','size','digest','digestType']} for f in files])
    except Exception as e:v['error']=str(e)[:400]
    print('VERSIONS',json.dumps(v,allow_nan=False),flush=True)
    totals=d.groupby(['Species','Habitat']).agg(rows=('No.','size'),passes=('No.','sum')).reset_index().to_dict('records')
    result=dict(geometry=geo,contrasts=out,version_manifests=v,recorded_totals=totals)
    (HERE/'PCC11B_RESULT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':main()
