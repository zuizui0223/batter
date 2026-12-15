from pathlib import Path
import pandas as pd,numpy as np
o=Path(__file__).resolve().parent
b=pd.read_csv(o/'records_main.csv')
v=pd.read_csv(o/'validation.csv')
scores=pd.read_csv(o/'scores.csv').query("scenario=='main'")
for name,g in v.groupby('feature'):
    assert not g.duplicated(['forest','taxon']).any()
    assert len(g)==len(b)
    for f,h in g.groupby('forest'):
        train=b[b.landscape_id!=f]
        ref=train.groupby('taxon_key').y.mean()
        assert np.allclose(h.baseline,ref.loc[h.taxon])
        assert np.allclose(abs(h[['baseline','common','varying']].values-h.observed.values[:,None]).mean(0),scores[(scores.feature==name)&(scores.forest==f)][['baseline','common','varying']].values[0])
# Additional diagnostic: compare predictions to mean of other taxa's mean shares in training forests.
res=[]
for f,h in v[v.feature=='canopy'].groupby('forest'):
    train=b[b.landscape_id!=f]
    ref=train.groupby('taxon_key').y.mean()
    pooled=ref.mean()
    base=abs(h.observed-h.baseline).mean()
    rank=[];other=[]
    for r in h.itertuples():
        other.append(abs(r.observed-ref.drop(r.taxon)).mean())
    for i,r in enumerate(h.itertuples()):
        for t in list(h.itertuples())[:i]:
            if r.observed!=t.observed:
                rank.append((1+np.sign((r.observed-t.observed)*(r.baseline-t.baseline)))/2)
    res.append([f,len(h),base,abs(h.observed-pooled).mean(),np.mean(other),len(rank),np.mean(rank) if rank else np.nan])
a=pd.DataFrame(res,columns='forest n same pooled other pairs concordance'.split())
print(a.round(2).to_string(index=False));print(a.mean(numeric_only=True))
a.to_csv(o/'identity.csv',index=False)
from itertools import combinations
def test(b):
    out=[]
    for f,h in b.groupby('landscape_id'):
        ref=b[b.landscape_id!=f].groupby('taxon_key').y.mean()
        pred=ref.loc[h.taxon_key].values
        obs=h.y.values
        i,j=np.triu_indices(len(h),1)
        sign=np.sign((obs[i]-obs[j])*(pred[i]-pred[j]))
        ok=obs[i]!=obs[j]
        out.append([f,abs(obs-ref.mean()).mean()-abs(obs-pred).mean(),sum(ok),sum((sign[ok]+1)/2)])
    t=pd.DataFrame(out,columns=['f','gain','n','hits'])
    return [len(t),len(b),b.taxon_key.nunique(),t.gain.mean(),sum(t.gain>0),t.n.sum(),(t.hits/t.n).mean(),t.hits.sum()/t.n.sum()]
s=[]
for k in ['main','n10','noRio','noParacou']:
    d=pd.read_csv(o/('records_'+k+'.csv'))
    s.append([k,*test(d)])
for k in sorted(b.taxon_key.unique()):
    s.append(['omit_'+k,*test(b[b.taxon_key!=k])])
for n in [4,5]:
    s.append(['atleast'+str(n),*test(b[b.groupby('taxon_key').y.transform('size')>=n])])
r=pd.DataFrame(s,columns='scenario forests rows taxa gain wins pairs forest_accuracy pair_accuracy'.split())
r.to_csv(o/'robustness.csv',index=False)
print(r.iloc[[0,1,2,3,-2,-1]].round(4).to_string(index=False));print(r.iloc[4:-2].forest_accuracy.agg(['min','max']))
# Both taxa share the same training forests. Each test forest is excluded.
stats=[]
for k in ['main','n10','noRio','noParacou']:
    d=pd.read_csv(o/('records_'+k+'.csv'))
    table=d.pivot(index='landscape_id',columns='taxon_key',values='y')
    for needed in [1,2,3]:
        data=[]
        for x,y in combinations(table,2):
            z=(table[x]-table[y]).dropna()
            if len(z)<=needed: continue
            for f,gap in z.items():
                if abs(gap)<1e-10:continue
                pred=z.drop(f).mean()
                data.append([f,x+'|'+y,(1+np.sign(gap*pred))/2 if abs(pred)>1e-10 else .5])
        r=pd.DataFrame(data,columns=['forest','pair','hit'])
        stats.append([k,needed,r.forest.nunique(),r.pair.nunique(),len(r),r.groupby('forest').hit.mean().mean(),r.groupby('pair').hit.mean().mean()])
a=pd.DataFrame(stats,columns='set min_shared forests pairs tests equal_forest equal_pair'.split())
a.to_csv(o/'matched_rank.csv',index=False)
print(a.head(6).round(3).to_string(index=False))
