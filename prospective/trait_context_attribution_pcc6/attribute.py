"""PCC6: exact ablation attribution of original PCC5 trait context kernel."""
import importlib.util,inspect,json,math,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
src=HERE.parent/'resource_access_context_pcc5'/'fit.py'
rawcode=src.read_bytes()
assert hashlib.sha1(b'blob '+str(len(rawcode)).encode()+bytes(1)+rawcode).hexdigest()=='342c6c4eb6881c256fa68d70f832d01ee41d0f46'
spec=importlib.util.spec_from_file_location('pcc5',src)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
# Preserve original global R+T+J adjustment, change only forest-specific T.
s=inspect.getsource(m.fit)
replacements=[
('def fit(tr,te,K,joint,active,scale=1,diagnose=False):','def fit(tr,te,K,joint,active,scale=1,diagnose=False,mask=7):'),
('return np.stack([P,S,F,S*F,P*F,R*F,T*F,J*F]),global_cov',"""if not joint:raise ValueError('joint only')
        if mask==7: sub=T
        elif mask==0: sub=np.ones_like(T)
        else:
            ix=[j for j in range(len(X)) if mask & (1<<j)]
            aa=((a[X].to_numpy()-mu)/sd)[:,ix]
            bb=((b[X].to_numpy()-mu)/sd)[:,ix]
            sub=np.exp(-cdist(aa,bb,'sqeuclidean')/(2*len(X)))
        return np.stack([P,S,F,S*F,P*F,R*F,sub*F,J*F]),global_cov""")]
for a,b in replacements:
    assert s.count(a)==1,a
    s=s.replace(a,b)
env=m.__dict__.copy();exec(compile(s,'<PCC6 subset distance>','exec'),env);fit=env['fit']
AXES=['AR','PF','mass'];BG={'N':m.BASE,'R':m.BASE+[5]}
def shap(loss):
    v=np.array([loss[0]-a for a in loss]);phi=[]
    for i in range(3):
        f=0.
        for s in range(8):
            if s&(1<<i):continue
            k=s.bit_count();w=math.factorial(k)*math.factorial(2-k)/6
            f+=w*(v[s|(1<<i)]-v[s])
        phi.append(float(f))
    assert abs(sum(phi)-v[7])<1e-12
    return phi
def aggregate(ledger,d,bg):
    q=pd.DataFrame(ledger);q=q[q.bg==bg]
    assert not q.duplicated(['forest','condition','species','mask']).any()
    assert q.groupby(['forest','condition','species'])['mask'].nunique().eq(8).all()
    s=q.groupby(['forest','species','mask'])[['ce','mae']].mean().groupby(['forest','mask']).mean().unstack('mask')
    a=q[q['mask']==0]
    out=dict(rows=len(a),forests=len(s),taxa=a.species.nunique(),genera=a.genus.nunique(),coverage=len(a)/len(d),metrics={},by_forest=[])
    for metric in ['ce','mae']:
        L=s[metric].loc[:,list(range(8))].to_numpy();means=L.mean(0)
        phi=np.array(shap(means));fs=np.array([shap(row) for row in L])
        assert np.max(np.abs(fs.mean(0)-phi))<1e-12
        loo=np.array([shap(np.delete(L,i,axis=0).mean(0)) for i in range(len(L))])
        res={'losses':means.tolist(),'gain':float(means[0]-means[7]),'shapley':dict(zip(AXES,phi.tolist())),
             'shapley_pct_baseline':dict(zip(AXES,(100*phi/means[0]).tolist())),
             'single_gain':dict(zip(AXES,[float(means[0]-means[1<<i]) for i in range(3)])),
             'drop_gain':dict(zip(AXES,[float(means[7^(1<<i)]-means[7]) for i in range(3)])),
             'forest_wins':dict(zip(AXES,(fs>1e-6).sum(0).tolist())),
             'forest_losses':dict(zip(AXES,(fs< -1e-6).sum(0).tolist())),
             'loo_min':dict(zip(AXES,loo.min(0).tolist())),'loo_max':dict(zip(AXES,loo.max(0).tolist())),
             'closure':float(sum(phi)-(means[0]-means[7]))}
        out['metrics'][metric]=res
    for f,r in s.iterrows():
        out['by_forest'].append(dict(forest=f,**{metric:{'losses':[float(r[(metric,i)]) for i in range(8)],'shapley':dict(zip(AXES,shap([float(r[(metric,i)]) for i in range(8)])))} for metric in ['ce','mae']}))
    return out
def main():
    raw,a,K=m.read()
    prev=json.loads((src.parent/'EXECUTED_SUMMARY.json').read_text())['rosters']['capture_joint']['summary']['means']
    prevb=json.loads((src.parent/'PCC5B_EXECUTED_SUMMARY.json').read_text())['results']
    results={}
    for tag,minimum,cap in [('primary',5,30),('min10',10,30),('cap100',5,100)]:
        d=m.panel(raw,a,'capture',True,minimum,cap)
        if tag=='primary':assert tuple(m.support(d)[k] for k in ('rows','species','forests','genera'))==(144,36,14,24)
        print('SUPPORT',tag,json.dumps(m.support(d)),flush=True)
        ledger=[];receipts=[];fail=[]
        for genus in sorted(d.genus.unique()):
            tr=d[d.genus!=genus];te=d[d.genus==genus];donor=tr.groupby('forest').species.nunique()
            te=te[te.forest.isin(donor[donor>=2].index)]
            if not len(te):continue
            for bg,base in BG.items():
                for mask in range(8):
                    active=base+([6] if mask else [])
                    try:
                        z=fit(tr,te,K,True,active,mask=mask)
                        receipts.append(dict(genus=genus,bg=bg,mask=mask,**{k:v for k,v in z.items() if k!='pred'}))
                        ledger.extend(dict(bg=bg,mask=mask,**r) for r in z['pred'])
                    except Exception as exc:
                        fail.append(dict(genus=genus,bg=bg,mask=mask,error=str(exc)))
        summary={};ref=prev if tag=='primary' else prevb[tag]['summary']['means']
        for bg in BG:
            if any(r['bg']==bg for r in fail):continue
            z=aggregate(ledger,d,bg)
            for metric in ['ce','mae']:
                for mask,model in [(0,bg),(7,{'N':'T','R':'RT'}[bg])]:
                    assert abs(z['metrics'][metric]['losses'][mask]-ref[metric][model])<1e-6,(tag,bg,mask,metric)
            summary[bg]=z
        results[tag]=dict(support=m.support(d),summary=summary,failures=fail,fits=receipts,ledger=ledger)
        print('RESULT',tag,json.dumps(dict(support=m.support(d),summary=summary,failures=fail,fits=len(receipts),max_kkt=max((r['kkt'] for r in receipts),default=0),max_gap=max((r['gap'] for r in receipts),default=0))),flush=True)
    (HERE/'PCC6_RESULT.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    (HERE/'PCC6_SUMMARY.json').write_text(json.dumps({k:{a:b for a,b in v.items() if a not in ['fits','ledger']} for k,v in results.items()},indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
