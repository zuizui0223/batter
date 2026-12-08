"""PCC3: canopy extent proxy; same estimator as frozen PCC2."""
import importlib.util,json
from pathlib import Path
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('pcc2',HERE.parent/'phylogenetic_gradient_pcc2'/'gradient.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)

def panel(raw,e,roster,minimum=5,cap=30):
    if roster=='common':
        d=mod.panel(raw,e,minimum,cap).copy()
        # The frozen fit uses profile as slope covariate, canopy as adjustment:
        # relabel them without changing the fixed-effect span.
        d[['profile','canopy']]=d[['canopy','profile']].to_numpy()
    else:
        c=pd.read_csv(mod.P/'sdm_forest_inputs.csv')
        c=c[(c.canopy>0)&np.isfinite(c.canopy)&c.wood_fraction.between(0,1)]
        c=c[['forest','canopy','wood_fraction']].rename(columns={'canopy':'profile','wood_fraction':'canopy'})
        d=raw[(raw.method=='capture')&(raw.records>=minimum)&raw.tip.notna()&raw.forest.ne('PedrasGrandes')].dropna(subset=['low','high','effort_ratio'])
        d=d[d.effort_ratio>0].merge(c,on='forest',validate='many_to_one')
        d=d[d.groupby(['forest','condition']).forest.transform('size')>=2].reset_index(drop=True)
        assert np.allclose(d.low+d.high,d.records)
        d['tip']=d.tip.astype(int)
        n=np.minimum(cap,d.records);h=n*d.high/d.records+.5;l=n*d.low/d.records+.5
        d['y']=np.log(h/l/d.effort_ratio);d['v']=1/h+1/l
    return d

def roster_info(d):
    return {'rows':len(d),'taxa':d.species.nunique(),'forests':d.forest.nunique(),'repeat_taxa':int((d.groupby('species').forest.nunique()>=2).sum()),'forest_list':sorted(d.forest.unique()),'axis_range':[float(d.profile.min()),float(d.profile.max())]}
def allfits(tr,te,K):return {m:mod.fit(tr,te,K,a) for m,a in mod.MODELS.items()}
def succinct(f):return {m:{k:r[k] for k in ('active','t','val','beta','gap','kkt')} for m,r in f.items()}
def score(folds):
    s=mod.summarize(folds)
    for k,v in s.items():
        for a,b in [('A','C'),('B','D'),('A','B')]:
            for q in ['ce','mae']:
                diff=np.array([r[q][a]-r[q][b] for r in v['by_forest']])
                v['contrasts'][a+'_'+b][q].update({'wins_nontrivial':int((diff>1e-6).sum()),'losses_nontrivial':int((diff< -1e-6).sum()),'ties':int((np.abs(diff)<=1e-6).sum())})
    return s

def main():
    raw,e,K=mod.read();data={r:panel(raw,e,r) for r in ['common','expanded']}
    assert (len(data['common']),data['common'].species.nunique(),data['common'].forest.nunique())==(194,72,11)
    assert set(data['common'].forest)<=set(data['expanded'].forest)
    print('SUPPORT',json.dumps({r:roster_info(d) for r,d in data.items()}),flush=True)
    result={}
    for roster,d in data.items():
        full=allfits(d,d.iloc[0:0],K)
        if roster=='common':assert abs(full['A']['val']-136.1616086863068)<1e-6
        print('FULL',roster,json.dumps(succinct(full)),flush=True)
        folds={}
        for forest in sorted(d.forest.unique()):
            folds[forest]=allfits(d[d.forest!=forest],d[d.forest==forest],K)
        block={'five':allfits(d[~d.forest.isin(mod.EXT)],d[d.forest.isin(mod.EXT)],K)}
        summary={'one':score(folds),'five':score(block)}
        for hold,s in summary.items():
            print('SUMMARY',roster,hold,json.dumps(s['all']),flush=True)
            print('STRATA',roster,hold,json.dumps({k:{i:j for i,j in v.items() if i!='by_forest'} for k,v in s.items() if k!='all'}),flush=True)
        sensitivity={}
        for tag,minimum,cap in [('min10',10,30),('cap100',5,100),('uncapped',5,np.inf)]:
            h=panel(raw,e,roster,minimum,cap)
            sensitivity[tag]={'support':roster_info(h),'models':succinct(allfits(h,h.iloc[0:0],K))}
        print('SENSITIVITY',roster,json.dumps(sensitivity),flush=True)
        result[roster]={'support':roster_info(d),'full':full,'folds':folds,'block':block,'summary':summary,'sensitivity':sensitivity}
    (HERE/'PCC3_RESULT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    (HERE/'PCC3_SUMMARY.json').write_text(json.dumps({r:{k:v for k,v in a.items() if k not in ['folds','block']} for r,a in result.items()},indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
