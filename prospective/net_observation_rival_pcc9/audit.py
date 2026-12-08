"""PCC9: common-offset invariance and observation-design rival diagnostics."""
from pathlib import Path
import importlib.util,inspect,json
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
src=HERE.parent/'mass_directional_response_pcc7'/'directional.py'
spec=importlib.util.spec_from_file_location('pcc7',src)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
AX=m.AX;EXT=m.EXT;TRAITS=['plant','mass']
def source():
    raw,a,K,e=m.read()
    l=json.loads((HERE/'GEAR_SOURCE_LEDGER.json').read_text())['rows']
    assert len(l)==11 and len({x['forest'] for x in l})==11
    h=pd.DataFrame(l)[['forest','endpoint','low_endpoint']]
    e=e.merge(h,on='forest',validate='one_to_one')
    e['relative_endpoint']=e.endpoint/e.canopy
    return raw,a,K,e
def data(raw,a,e,minimum,cap,height=False):
    d,pre=m.panel(raw,a,e,False,minimum,cap)
    if height:
        d=d[d.endpoint.notna()].copy()
        while True:
            n=len(d)
            d=d[d.groupby('species').forest.transform('nunique')>=2]
            d=d[d.groupby('forest').species.transform('nunique')>=3]
            if len(d)==n:break
    d=d.reset_index(drop=True)
    d['panel']=d.forest+'|'+d.condition
    d['logeffort']=np.log(d.effort_ratio)
    assert d.groupby('panel').logeffort.nunique().eq(1).all()
    return d
def prepare(tr,te,traits,axes):
    species=sorted(tr.species.unique());panels=sorted(tr.panel.unique())
    if not set(te.species)<=set(species):raise ValueError('unknown species')
    ts=tr.drop_duplicates('species')[traits];tm=ts.mean();td=ts.std(ddof=0)
    means={};sds={};ranges={}
    for x in axes:
        a=tr.drop_duplicates('panel' if x=='logeffort' else 'forest')[x]
        means[x]=float(a.mean());sds[x]=float(a.std(ddof=0));ranges[x]=[float(a.min()),float(a.max())]
    if (td<=1e-12).any() or min(sds.values())<=1e-12:raise ValueError('constant predictor')
    terms=[f'{t}:{x}' for t in traits for x in axes]
    def mat(d):
        s=(d.species.to_numpy()[:,None]==np.asarray(species)[None,:]).astype(float)
        f=(d.panel.to_numpy()[:,None]==np.asarray(panels[1:])[None,:]).astype(float)
        t=((d[traits]-tm)/td).to_numpy()
        e=np.column_stack([(d[x].to_numpy()-means[x])/sds[x] for x in axes])
        return np.column_stack([s,f,(t[:,:,None]*e[:,None,:]).reshape(len(d),len(terms))])
    X=mat(tr);T=mat(te);rank=np.linalg.matrix_rank(X);cond=np.linalg.cond(X)
    if rank!=X.shape[1] or cond>1e8:raise ValueError(f'fixed design rank {rank}/{X.shape[1]}, condition {cond}')
    within=np.ones(len(te),bool)
    for x in axes:within &= te[x].between(*ranges[x]).to_numpy()
    return X,T,terms,dict(rank=int(rank),condition=float(cond),species=species,panels=panels,trait_mean=tm.to_dict(),trait_sd=td.to_dict(),env_mean=means,env_sd=sds),within
# Preserve the original covariance and REML solver; only fixed design is changed.
base=inspect.getsource(m.fit)
assert base.count('def fit(tr,te,K,traits):')==1 and base.count('prepare(tr,te,traits)')==1
base=base.replace('def fit(tr,te,K,traits):','def fit(tr,te,K,traits,axes):').replace('prepare(tr,te,traits)','prepare(tr,te,traits,axes)')
env=m.__dict__.copy();env['prepare']=prepare
exec(compile(base,'<PCC9 fixed panel design>','exec'),env);fit=env['fit']
def scored(d,held):
    tr=d[~d.forest.isin(held)].copy();raw=d[d.forest.isin(held)].copy()
    te=raw[raw.species.isin(tr.species)].copy()
    te=te[te.groupby('panel').species.transform('nunique')>=2]
    te=te[te.groupby('forest').species.transform('nunique')>=3]
    return tr,te,raw
def summarize(folds,names):
    rows=[]
    for key,r in folds.items():
        for model,x in r.items():rows.extend(dict(fold=key,model=model,**p) for p in x['pred'])
    if not rows:return None
    d=pd.DataFrame(rows);assert not d.duplicated(['forest','condition','species','model']).any()
    assert d.groupby(['forest','condition','species']).model.nunique().eq(len(names)).all()
    by=[]
    for forest,g in d.groupby('forest'):
        res={}
        for model,h in g.groupby('model'):
            ss=[]
            for condition,a in h.groupby('condition'):
                y=a.y.to_numpy();p=a.pred.to_numpy()
                y=y-y.mean();p=p-p.mean()
                ss.append([np.mean((y-p)**2),np.mean(np.abs(y-p))])
            res[model]=dict(zip(['mse','mae'],np.mean(ss,axis=0).tolist()))
        by.append(dict(forest=forest,**res))
    out=dict(rows=len(d)//len(names),forests=len(by),means={q:{k:float(np.mean([r[k][q] for r in by])) for k in names} for q in ['mse','mae']},by_forest=by,contrasts={})
    for other in names[1:]:
        q={}
        for metric in ['mse','mae']:
            diff=np.array([r[names[0]][metric]-r[other][metric] for r in by])
            q[metric]=dict(gain=float(diff.mean()),wins=int((diff>1e-6).sum()),losses=int((diff< -1e-6).sum()),ties=int((abs(diff)<=1e-6).sum()),loo_min=float(min(np.delete(diff,i).mean() for i in range(len(diff)))) if len(diff)>1 else None)
        out['contrasts'][names[0]+'_'+other]=q
    return out
def evaluate(d,K,models,hold):
    keys=[(x,{x}) for x in sorted(d.forest.unique())] if hold=='one' else [('five',EXT)]
    folds={};fail=[];attrs=[]
    for key,held in keys:
        tr,te,raw=scored(d,held)
        attrs.append(dict(fold=key,raw=len(raw),scored=len(te),forests=sorted(te.forest.unique())))
        if not len(te):continue
        try:folds[key]={name:fit(tr,te,K,TRAITS,axes) for name,axes in models.items()}
        except Exception as exc:fail.append(dict(fold=key,error=str(exc)))
    summ=summarize(folds,list(models)) if not fail else None
    if summ:
        summ['coverage']=summ['rows']/sum(x['raw'] for x in attrs)
        summ['canopy_fold_range']={name:[min(x[name]['coefs']['mass:canopy']['estimate'] for x in folds.values()),max(x[name]['coefs']['mass:canopy']['estimate'] for x in folds.values())] for name in models}
        for key,x in summ['contrasts'].items():
            x['gate']=bool(summ['forests']>=(8 if hold=='one' else 4) and summ['coverage']>=.8 and x['mse']['gain']>1e-6 and x['mse']['wins']>summ['forests']/2 and x['mae']['gain']>=-1e-6 and x['mse']['loo_min'] is not None and x['mse']['loo_min']>1e-6)
    return dict(summary=summ,attrition=attrs,failures=fail,folds=folds)
def main():
    raw,a,K,e=source();result={}
    for arm,models in [('effort',{'E0':AX,'E1':AX+['logeffort']}),('height',{'H0':AX,'H1':AX+['endpoint'],'H2':AX+['relative_endpoint']})]:
        result[arm]={}
        for tag,minimum,cap in [('primary',5,30),('min10',10,30),('cap100',5,100)]:
            d=data(raw,a,e,minimum,cap,arm=='height')
            support=m.supports(d);support['panels']=d.panel.nunique()
            if tag=='primary':assert (len(d),d.species.nunique(),d.forest.nunique())==((133,30,11) if arm=='effort' else (82,21,8)),support
            record=dict(support=support)
            if arm=='height' and (support['forests']<6 or support['species']<10):
                record['stop']='support';result[arm][tag]=record;print('RESULT',arm,tag,json.dumps(record),flush=True);continue
            cols=list(dict.fromkeys(x for axes in models.values() for x in axes))
            ec=d.drop_duplicates('forest')[cols].corr().to_dict()
            record['forest_correlations']=ec
            full={};fail=[]
            for name,axes in models.items():
                try:full[name]=fit(d,d.iloc[0:0],K,TRAITS,axes)
                except Exception as exc:fail.append(dict(model=name,error=str(exc)))
            record['full']=full;record['full_failures']=fail
            if arm=='effort' and not fail:
                r=d.copy();r.y=r.y+r.logeffort
                z=fit(r,r.iloc[0:0],K,TRAITS,AX)
                e0=full['E0']
                err=max(abs(z['coefs'][k]['estimate']-e0['coefs'][k]['estimate']) for k in e0['coefs'])
                delta=abs(z['objective']-e0['objective'])
                assert err<1e-6 and delta<1e-6,(err,delta)
                record['invariance']=dict(max_slope_delta=err,objective_delta=delta,variance_delta=max(abs(x-y) for x,y in zip(z['t'],e0['t'])))
            holds={}
            if arm=='effort':
                for h in ['one','five']:holds[h]=evaluate(d,K,models,h)
            elif tag=='primary':holds['one']=evaluate(d,K,models,'one')
            record['holds']=holds;result[arm][tag]=record
            print('RESULT',arm,tag,json.dumps({**record,'holds':{k:{a:b for a,b in x.items() if a!='folds'} for k,x in holds.items()}},allow_nan=False),flush=True)
    (HERE/'PCC9_RESULT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
