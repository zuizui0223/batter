"""PCC4: source-frozen canopy-top arrangement, not true 3D clearance."""
from pathlib import Path
import inspect,hashlib,json
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
import canopy as c
m=c.mod
HERE=Path(__file__).resolve().parent
source=HERE/'GEOMETRY_SOURCE_READBACK.json'
def read_source():
    b=source.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()=='3eda34d8c3dc154dc5c4649c5b23d610e42adcb6'
    r=json.loads(b)
    assert r['support']==dict(eligible=13,block=5,donor=8,gate=True)
    assert len(r['sites'])==13 and len(r['metrics'])==26
    assert all(x['status']=='OK' and len(x['array_sha256'])==64 and len(x['valid_sha256'])==64 for x in r['sites'])
    return pd.DataFrame(r['metrics'])
# Change ONLY the fixed design dimension and add height SD as adjustment.
# The first column remains the slope axis; kernels, REML, holdout and quadrature remain frozen.
s=inspect.getsource(m.fit)
for a,b in [("cols=['profile','canopy']","cols=['profile','canopy','height_sd']"),("np.linalg.matrix_rank(X)==3","np.linalg.matrix_rank(X)==4"),("np.eye(3)","np.eye(4)")]:
    assert s.count(a)==1,a
    s=s.replace(a,b)
env=m.__dict__.copy();exec(compile(s,'<PCC4 fixed design adaptation>','exec'),env)
fit=env['fit']
def panel(raw,e,g,radius=1000,minimum=5,cap=30):
    d=c.panel(raw,e,'expanded',minimum,cap).drop(columns=['profile','canopy'])
    z=g[(g.radius==radius)&g.eligible&(g.coverage>=.90)].copy()
    z=z[['forest','roughness','mean','sd']].rename(columns={'roughness':'profile','mean':'canopy','sd':'height_sd'})
    assert not z.forest.duplicated().any() and np.isfinite(z[['profile','canopy','height_sd']]).all().all()
    assert (z.profile>0).all() and (z.height_sd>0).all()
    d=d.merge(z,on='forest',validate='many_to_one')
    fs=set(d.forest)
    assert len(fs)>=10 and len(fs&m.EXT)>=4 and len(fs-m.EXT)>=6
    def rank(h):
        a=h.drop_duplicates('forest')[['profile','canopy','height_sd']].to_numpy()
        assert (a.std(axis=0)>1e-12).all()
        return int(np.linalg.matrix_rank(np.column_stack([np.ones(len(a)),(a-a.mean(0))/a.std(0)])))
    assert rank(d)==4 and all(rank(d[d.forest!=f])==4 for f in fs) and rank(d[~d.forest.isin(m.EXT)])==4
    return d
def fits(tr,te,K):return {k:fit(tr,te,K,a) for k,a in m.MODELS.items()}
def main():
    g=read_source();raw,e,K=m.read();d=panel(raw,e,g)
    assert (len(d),d.species.nunique(),d.forest.nunique())==(207,73,13)
    support=c.roster_info(d);support['fixed_rank']=4
    print('SUPPORT',json.dumps(support),flush=True)
    full=fits(d,d.iloc[0:0],K)
    print('FULL',json.dumps(c.succinct(full)),flush=True)
    folds={}
    for f in sorted(d.forest.unique()):
        folds[f]=fits(d[d.forest!=f],d[d.forest==f],K)
        print('FOLD',f,flush=True)
    block={'five':fits(d[~d.forest.isin(m.EXT)],d[d.forest.isin(m.EXT)],K)}
    summaries={'one':c.score(folds),'five':c.score(block)}
    for key,r in summaries.items():
        print('SUMMARY',key,json.dumps(r['all']),flush=True)
        print('STRATA',key,json.dumps({k:{i:j for i,j in v.items() if i!='by_forest'} for k,v in r.items() if k!='all'}),flush=True)
    sensitivity={}
    for tag,radius,minimum,cap in [('radius500',500,5,30),('min10',1000,10,30),('cap100',1000,5,100),('uncapped',1000,5,np.inf)]:
        h=panel(raw,e,g,radius,minimum,cap)
        sensitivity[tag]={'support':c.roster_info(h),'models':c.succinct(fits(h,h.iloc[0:0],K))}
        print('SENSITIVITY',tag,json.dumps(sensitivity[tag]),flush=True)
    out=dict(support=support,full=full,folds=folds,block=block,summary=summaries,sensitivity=sensitivity)
    (HERE/'PCC4_RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    (HERE/'PCC4_SUMMARY.json').write_text(json.dumps({k:v for k,v in out.items() if k not in ['folds','block']},indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
