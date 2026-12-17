from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/'v27'))
from common import raw,clean
p=pd.read_csv(root/'v40/pairs.csv')
d=raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>0")
d=d[d.panel_id.isin(clean.panel_id)]
assert not d.duplicated(['taxon_key','panel_id']).any()
C=d.pivot_table(index='landscape_id',columns='taxon_key',values='count_total',aggfunc='sum',fill_value=0)
print(len(d),C.shape,C.values.sum())
food=raw[raw.diet_complete==1][['taxon_key']+list(raw.filter(regex='^det_'))].drop_duplicates().set_index('taxon_key')/100
assert food.index.is_unique
F=C.index;S=pd.Index(sorted(p.species.unique()))
rng=np.random.default_rng(411217)
results=[];omits=[];matrices={}
for m in ['bray','jaccard','diet']:
    mats=[]
    for sp in S:
        c=C.drop(columns=sp)
        assert sp not in c and c.sum(axis=1).min()>0
        if m=='diet':
            if sp not in food.index:
                mats.append(np.full((len(F),len(F)),np.nan));continue
            overlap=np.minimum(food,food.loc[sp].values).sum(axis=1)
            w=overlap.reindex(c.columns).fillna(0)
            c=c*w
        if m=='jaccard':
            z=cdist(c.values>0,c.values>0,'jaccard')
        else:
            v=c.values/c.sum(axis=1).replace(0,np.nan).values[:,None]
            z=cdist(v,v,'cityblock')/2
        mats.append(z)
    M=np.array(mats)
    matrices[m]=M
    p[m]=M[S.get_indexer(p.species),F.get_indexer(p.A),F.get_indexer(p.B)]
    assert p[m].dropna().between(0,1.00000001).all()
    def fit(g,label):
        g=g[g.groupby('species').species.transform('size')>=3]
        names=pd.Index(sorted(set(g.A)|set(g.B)))
        i=S.get_indexer(g.species);a=names.get_indexer(g.A);b=names.get_indexer(g.B)
        x=g.x.values;y=g.excess.values
        w=1/g.groupby('species').species.transform('size').values
        H=pd.get_dummies(g.species,dtype=float).values
        pair=label=='pairFE'
        if pair:H=np.c_[H,pd.get_dummies(g.A+'|'+g.B,dtype=float).values]
        P=np.eye(len(g))-H@np.linalg.pinv(H*np.sqrt(w[:,None]))*np.sqrt(w)
        D=g[m].values*10
        X=(D*x)[:,None] if pair else np.c_[D,D*x]
        assert np.linalg.matrix_rank(P@X)==X.shape[1]
        L=np.linalg.pinv((P@X)*np.sqrt(w[:,None]))*np.sqrt(w)@P
        B=L@y
        if label.startswith('drop'):
            omits.append([m,label,len(names),len(set(i)),B[-1]])
            return
        assert np.allclose(L@H,0,atol=1e-7)
        ids=F.get_indexer(names)
        perms=np.array([rng.permutation(ids) for _ in range(4999)])
        T=M[i,perms[:,a],perms[:,b]]*10
        Z=(T*x)@P.T
        if not pair:
            R=T@P.T
            Z-=R*((Z*R*w).sum(1)/(R**2*w).sum(1))[:,None]
        sim=Z@(w*y)/(Z**2*w).sum(1)
        ok=np.isfinite(sim)
        prob=(1+(abs(sim[ok])>=abs(B[-1])).sum())/(1+ok.sum())
        results.append([m,label,len(names),len(set(i)),len(g),np.nan if pair else B[0],B[-1],prob,ok.sum()])
    base=p.dropna(subset=[m])
    g=base[base.cut==5]
    fit(g,'main');fit(g,'pairFE');fit(base[base.cut==10],'ten')
    fit(g[~g.species.isin(['myotis_nigricans','saccopteryx_bilineata'])],'low2')
    for name in sorted(set(g.A)|set(g.B)):fit(g[(g.A!=name)&(g.B!=name)],'dropF_'+name)
    for sp in sorted(g.species.unique()):fit(g[g.species!=sp],'dropS_'+sp)
def save(d,name):d.to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
save(p,'pairs')
save(pd.DataFrame(omits,columns='metric deletion forests species interaction'.split()),'deletions')
res=pd.DataFrame(results,columns='metric model forests species pairs slope interaction perm_two valid'.split())
save(res,'results')
print(res.round(4).to_string(index=False))
