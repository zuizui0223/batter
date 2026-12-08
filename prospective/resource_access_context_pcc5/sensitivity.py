"""Outcome-aware fixed sensitivity extension; no primary gate change."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
import fit as m
HERE=Path(__file__).resolve().parent
MODELS={k:m.MODELS[k] for k in ('N','R','T','RT')}
def summarize(ledger,d):
    q=pd.DataFrame(ledger);assert len(q)>0
    assert not q.duplicated(['forest','condition','species','model']).any()
    assert q.groupby(['forest','condition','species']).model.nunique().eq(4).all()
    site=q.groupby(['forest','species','model'])[['ce','mae']].mean().groupby(['forest','model']).mean().unstack('model')
    u=q[q.model=='N'];out=dict(rows=len(u),coverage=len(u)/len(d),taxa=u.species.nunique(),genera=u.genus.nunique(),forests=len(site),means={v:{k:float(site[v][k].mean()) for k in MODELS} for v in ('ce','mae')},contrasts={},by_forest=[])
    out['support_gate']=bool(out['forests']>=6 and out['genera']>=10 and out['coverage']>=.8)
    for a,b in [('N','T'),('R','RT')]:
        ce=site.ce[a]-site.ce[b];mae=site.mae[a]-site.mae[b]
        loo=[float(ce.drop(f).mean()) for f in ce.index]
        out['contrasts'][a+'_'+b]=dict(ce_gain=float(ce.mean()),mae_gain=float(mae.mean()),wins=int((ce>1e-6).sum()),losses=int((ce< -1e-6).sum()),ties=int((ce.abs()<=1e-6).sum()),loo_min=min(loo),loo_max=max(loo),same_original_gate=bool(out['support_gate'] and ce.mean()>1e-6 and (ce>1e-6).sum()>len(ce)/2 and mae.mean()>=-1e-6 and min(loo)>1e-6))
    for f,r in site.iterrows():out['by_forest'].append(dict(forest=f,**{v:{k:float(r[(v,k)]) for k in MODELS} for v in ('ce','mae')}))
    return out
def main():
    raw,a,K=m.read();results={}
    for tag,minimum,cap,scale in [('min10',10,30,1),('cap100',5,100,1),('prior025',5,30,.25),('prior4',5,30,4)]:
        d=m.panel(raw,a,'capture',True,minimum,cap);ledger=[];fits=[];failure=[]
        for genus in sorted(d.genus.unique()):
            tr=d[d.genus!=genus];te=d[d.genus==genus];donor=tr.groupby('forest').species.nunique();te=te[te.forest.isin(donor[donor>=2].index)]
            if not len(te):continue
            try:
                r={k:m.fit(tr,te,K,True,active,scale) for k,active in MODELS.items()}
                fits.append(dict(genus=genus,models=m.succinct(r)))
                ledger.extend(dict(model=k,**row) for k,v in r.items() for row in v['pred'])
            except Exception as ex:failure.append(dict(genus=genus,error=str(ex)))
        summary=summarize(ledger,d) if not failure else None
        results[tag]=dict(support=m.support(d),summary=summary,failure=failure,fits=fits,ledger=ledger)
        print('SENS',tag,json.dumps(dict(support=m.support(d),summary=summary,failure=failure,fits=len(fits)*4)),flush=True)
    (HERE/'PCC5B_RESULT.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
