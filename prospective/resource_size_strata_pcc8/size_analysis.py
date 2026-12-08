"""PCC8A paired resource size composition, exact captured moths, no bat fitting."""
from pathlib import Path
import json,hashlib,zipfile,io,urllib.request
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
SRC=HERE/'intake_artifact'/'source_files'/'diniz'
HASH={'abundances.xlsx':'5498f7e14ee622c5185493a40b51893b1e024db64299548a0e0b5c628ba84540','moth_traits.xlsx':'14521e48f98f0955b72868d379fc4aa59ecfb443ce9ac7ee28d1d4ba23802486'}
GROUP={'Moth_Arctiinae':'Erebidae: Arctiinae','Moth_Sphingidae':'Sphingidae'}
LEVEL=['Understory','Canopy']
def verified(path,h):
    b=path.read_bytes();assert hashlib.sha256(b).hexdigest()==h,path
    return b
def read():
    a=pd.read_excel(io.BytesIO(verified(SRC/'abundances.xlsx',HASH['abundances.xlsx'])))
    t=pd.read_excel(io.BytesIO(verified(SRC/'moth_traits.xlsx',HASH['moth_traits.xlsx'])))
    assert len(a)==24495 and len(t)==302 and a['plot'].nunique()==62
    assert not t['Species'].duplicated().any()
    assert list(a.columns)==['polGroup','species','plot','level']
    assert set(t.Group)==set(GROUP.values())
    assert t.BL_mean.notna().sum()==301
    t=t[np.isfinite(t.BL_mean)&(t.BL_mean>0)&(t.n>0)].copy()
    t['logL']=np.log(t.BL_mean)
    a=a[a.polGroup.isin(GROUP)].copy();assert len(a)==11876
    a['Group']=a.polGroup.map(GROUP)
    a=a.merge(t[['Species','Group','BL_mean','logL','n']],left_on=['species','Group'],right_on=['Species','Group'],how='left',validate='many_to_one')
    assert len(a)==11876
    return a
def stats(x):
    n=len(x);z=x[x.logL.notna()]
    q=z.logL.to_numpy();count=len(z);species=z.species.nunique()
    a={'n':n,'matched':count,'species':species,'coverage':count/n if n else 0}
    a['eligible']=bool(n>0 and a['coverage']>=.7 and count>=10 and species>=3)
    if count:
        a.update(mean=float(np.mean(q)),q90=float(np.sort(q)[int(np.ceil(.9*count))-1]),species_equal=float(z.drop_duplicates('species').logL.mean()),large_fraction=float((z.BL_mean>=20).mean()),mean_mm=float(z.BL_mean.mean()))
    return a
def describe(values,log=True):
    x=np.array(values,dtype=float);n=len(x)
    if n==0:return None
    mean=x.mean()
    rng=np.random.default_rng(81708);flips=rng.choice([-1,1],(9999,n));null=(flips*x).mean(axis=1)
    p=(1+np.sum(np.abs(null)>=abs(mean)-1e-14))/10000
    rng=np.random.default_rng(81709);boot=rng.choice(x,(9999,n),replace=True).mean(axis=1)
    out=dict(n=n,mean=float(mean),median=float(np.median(x)),positive=int((x>1e-12).sum()),negative=int((x< -1e-12).sum()),ties=int((np.abs(x)<=1e-12).sum()),range=[float(x.min()),float(x.max())],bootstrap95=np.quantile(boot,[.025,.975]).tolist(),signflip_p=float(p),loo=[float((x.sum()-x.max())/(n-1)),float((x.sum()-x.min())/(n-1))] if n>1 else None)
    if log:out['ratio_minus_one']=float(np.expm1(mean))
    return out
def paired(a,threshold):
    groups={}
    for (p,l),x in a.groupby(['plot','level']):groups.setdefault(str(p),{})[str(l)]=stats(x)
    rows=[]
    for p,s in sorted(groups.items()):
        if set(s)!=set(LEVEL) or not all(s[x]['eligible'] for x in LEVEL):continue
        d={k:s['Canopy'][k]-s['Understory'][k] for k in ['mean','q90','species_equal','large_fraction','mean_mm']}
        rows.append(dict(plot=p,understory=s['Understory'],canopy=s['Canopy'],delta=d))
    metrics={k:describe([r['delta'][k] for r in rows],k in ['mean','q90','species_equal']) for k in ['mean','q90','species_equal','large_fraction','mean_mm']}
    return dict(plots_with_both=sum(set(s)==set(LEVEL) for s in groups.values()),eligible=len(rows),gate=len(rows)>=threshold,matched_individuals=sum(r['canopy']['matched']+r['understory']['matched'] for r in rows),metrics=metrics,ledger=rows,all_plot_stratum_support=groups)
def decompose(a):
    rows=[]
    for p,g in a.groupby('plot'):
        d={(str(k[0]),str(k[1])):stats(x) for k,x in g.groupby(['polGroup','level'])}
        if len(d)!=4 or not all(v['eligible'] for v in d.values()):continue
        cu=np.array([d[(k,'Canopy')]['matched'] for k in GROUP]);un=np.array([d[(k,'Understory')]['matched'] for k in GROUP])
        pc=cu/cu.sum();pu=un/un.sum()
        mc=np.array([d[(k,'Canopy')]['mean'] for k in GROUP]);mu=np.array([d[(k,'Understory')]['mean'] for k in GROUP])
        within=float((.5*(pc+pu))@(mc-mu));between=float((pc-pu)@(.5*(mc+mu)));total=float(pc@mc-pu@mu)
        assert abs(total-within-between)<1e-12
        rows.append(dict(plot=str(p),within=within,between=between,total=total))
    return dict(eligible=len(rows),gate=len(rows)>=5,means={k:float(np.mean([r[k] for r in rows])) for k in ['within','between','total']} if rows else None,ledger=rows)
def score():
    a=read();out={}
    for tag in ['literal','typo_sensitivity']:
        b=a.copy()
        if tag=='typo_sensitivity':b.level=b.level.replace({'Understrory':'Understory'})
        b=b[b.level.isin(LEVEL)]
        support=dict(rows=len(b),matched=int(b.logL.notna().sum()),unmatched=int(b.logL.isna().sum()),taxa=int(b.species.nunique()),matched_taxa=int(b[b.logL.notna()].species.nunique()),plots=int(b['plot'].nunique()),group_stratum={f'{k[0]}|{k[1]}':stats(x) for k,x in b.groupby(['polGroup','level'])},excluded_typo=len(a)-len(b))
        groups={'pooled':paired(b,10)}
        for k in GROUP:groups[k]=paired(b[b.polGroup==k],5)
        out[tag]=dict(support=support,groups=groups,decomposition=decompose(b))
        print('SIZE',tag,json.dumps(dict(support=support,groups={k:{i:j for i,j in v.items() if i not in ['ledger','all_plot_stratum_support']} for k,v in groups.items()},decomposition={k:v for k,v in out[tag]['decomposition'].items() if k!='ledger'}),allow_nan=False),flush=True)
    (HERE/'PCC8A_RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return out
def repair():
    names={'Moth_comm_more_diverse_in_understory_than_canopy_tropical_lowland_rainforest_nw_Ecuador__Individuals.csv':'6c46ed0ce49459fc7160aefcee3af8238aef054ccc6b0eb253ceed3260e34b54',
           'Moth_comm_more_diverse_in_understory_than_canopy_tropical_lowland_rainforest_nw_Ecuador__Species.csv':'b37fd73c52a270bdb82e7cad1cf0a35617d84d143925e2f2a424e408607bd1c9','README.md':'11d2409f2c7f8fe9b6b738ec2af2e6733133ad99448af39e14fd635b35b6ae97'}
    url='https://datadryad.org/api/v2/versions/434337/download';r={'url':url,'files':[]}
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Academic public source verification','Accept':'*/*'}),timeout=35) as f:
            b=f.read(4000001)
        assert len(b)<=4000000 and hashlib.sha256(b).hexdigest()=='756349b7a176aa7dced900c3b65eeb1b69f6c7bdd0c6c8a533275e74b'
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            mapping={Path(x.filename).name:x for x in z.infolist() if not x.is_dir()}
            for name,h in names.items():
                raw=z.read(mapping[name]);assert hashlib.sha256(raw).hexdigest()==h
                enc=None
                for encoding in ['utf-8-sig','cp1252']:
                    try:tx=raw.decode(encoding);enc=encoding;break
                    except UnicodeDecodeError:pass
                if enc is None:raise ValueError('ambiguous encoding')
                x=dict(name=name,encoding=enc,sha256=h)
                if name.endswith('.csv'):
                    d=pd.read_csv(io.StringIO(tx),sep=None,engine='python')
                    x.update(rows=len(d),columns=list(d.columns),missing={str(k):int(v) for k,v in d.isna().sum().items()})
                    for k in d.columns:
                        if str(k).lower() in ['stratum','strata','level','family','plot','site','habitat','sex','species','subfamily','sampling','sample','sampling_event']:
                            x.setdefault('unique',{})[k]=int(d[k].nunique())
                            if d[k].nunique()<=40:x.setdefault('categories',{})[k]={str(a):int(v) for a,v in d[k].value_counts(dropna=False).items()}
                else:x['readme']=tx[:18000]
                r['files'].append(x)
        r['status']='verified_decoded_schema'
    except Exception as exc:r.update(status='source_stop',error=type(exc).__name__+': '+str(exc)[:300])
    (HERE/'BOETTGER_SCHEMA_REPAIR.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('BOETTGER_REPAIR',json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':
    score();repair();print('COMPLETE',flush=True)
