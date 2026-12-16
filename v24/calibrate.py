"""Independent direct-loop verification plus nested leave-forest-out calibration."""
from pathlib import Path
import numpy as np,pandas as pd
from itertools import combinations
from scipy.stats import spearmanr
o=Path(__file__).resolve().parent
out=[];rows=[]
for name in ['main','n10','noMadre','noRio','noParacou']:
    b=pd.read_csv(o.parent/'v23'/('records_'+('main' if name=='noMadre' else name)+'.csv'))
    if name=='noMadre':b=b[b.landscape_id!='Madre_Selva']
    sets={}
    for f,h in b.groupby('landscape_id'):
        v=h.set_index('taxon_key').y.to_dict()
        sets[f]={(x,y):v[x]-v[y] for x,y in combinations(sorted(v),2)}
    means={f:np.mean(np.abs(list(g.values()))) for f,g in sets.items()}
    def predict(test,train):
        base=np.mean([means[f] for f in train])
        result=[]
        for (x,y),obs in sets[test].items():
            other=[sets[f][x,y] for f in train if (x,y) in sets[f]]
            if abs(obs)<1e-10 or len(other)<2:continue
            result.append([x,y,test,obs,np.mean(other),np.mean(np.abs(other)),base])
        return pd.DataFrame(result,columns='a b forest observed pred_signed width baseline'.split())
    for f in sets:
        train=[k for k in sets if k!=f]
        v=predict(f,train)
        inner=pd.concat([predict(h,[k for k in train if k!=h]) for h in train],ignore_index=True)
        grid=np.arange(21)/20
        def error(g):
            return np.abs(g.baseline.values[:,None]+(g.width-g.baseline).values[:,None]*grid-np.abs(g.observed.values[:,None]))
        loss=np.array([error(h).mean(0) for _,h in inner.groupby('forest')]).mean(0)
        j=loss.argmin();e=error(v)
        hit=np.sign(v.observed)*np.sign(v.pred_signed.round(10))
        corr=spearmanr(v.width,v.observed.abs()).statistic
        out.append([name,f,len(v),grid[j],corr,e[:,0].mean(),e[:,-1].mean(),e[:,j].mean(),e[:,10].mean(),(e[hit==1,-1]>=20).mean()])
        if name=='main':rows.append(v)
q=pd.read_csv(o/'heldout.csv')
key=['a','b','forest']
m=pd.concat(rows).merge(q,on=key,validate='1:1')
assert len(m)==len(q)==630
for k in ['observed','pred_signed','width','baseline']:
    assert np.allclose(m[k+'_x'],m[k+'_y'])
r=pd.DataFrame(out,columns='scenario forest n weight rho base direct nested half at_least20_given_correct'.split())
r.to_csv(o/'calibration.csv',index=False)
print(r.groupby('scenario').mean(numeric_only=True).round(3).to_string())
print(r[r.scenario=='main'][['forest','rho','weight']].round(3).to_string(index=False))
