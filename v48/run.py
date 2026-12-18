from pathlib import Path
import sqlite3,sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/'v27'))
from common import clean,raw,z,rate
G='Guacharacal';dom='artibeus_planirostris'
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
H=pd.read_sql("select landscape_id,canopy_m from forest_environment_sources where source='forest'",db).set_index('landscape_id').canopy_m
db.close()
rng=np.random.default_rng(481218)
def save(name,rows,cols):
    t=pd.DataFrame(rows,columns=cols.split())
    t.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
    return t
D=raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>0")
C=D[D.panel_id.isin(clean.panel_id)].pivot_table(index='landscape_id',columns='taxon_key',values='count_total',aggfunc='sum',fill_value=0)
assert C.loc[G].sum()==170 and C.loc[G].idxmax()==dom
food=raw[raw.diet_complete==1][['taxon_key']+list(raw.filter(regex='^det_'))].drop_duplicates().set_index('taxon_key')/100
assert food.index.is_unique
spp=clean.loc[clean.landscape_id==G,'taxon_key'].tolist()
obs=[];stats=[]
for sp in spp:
    g=clean[clean.taxon_key==sp]
    a=g[g.landscape_id==G].iloc[0]
    y=rate(g.upper_count,g.count_total,g.effort_ratio).groupby(g.landscape_id).mean()
    v=y.drop(G)
    for f in y.index:obs.append([sp,f,H.get(f),y[f],y[G]-y[f],C.loc[f,dom]/C.loc[f].sum()])
    def sample(r):
        q=rng.beta(r.upper_count+.5,r.lower_count+.5,60000)
        return rate(q,1,r.effort_ratio)
    ref=np.mean([np.mean([sample(r) for r in j.itertuples()],axis=0) for f,j in g.groupby('landscape_id') if f!=G],axis=0)
    delta=sample(a)-ref
    stats.append([sp,a.upper_count,a.lower_count,y[G],len(v),v.mean(),v.median(),y[G]-v.mean(),(v<y[G]-1e-7).sum(),*np.quantile(delta,[.025,.975]),y[G]-v[v.index.isin(H.index)].mean()])
print(save('species',stats,'species upper lower G n mean median delta higher_than q025 q975 delta_canopy').round(2).to_string(index=False))
save('sites',obs,'species forest canopy upper_pct G_minus_site dominant_fraction')
p=pd.read_csv(root/'v47/pairs.csv').dropna(subset=['canopy_m','geo','ratio','diet'])
def flag(t):return (t.A==G)|(t.B==G)
def fit(t,cols,te=None):
    w=1/np.sqrt(t.groupby('species').species.transform('size').values)
    S=pd.get_dummies(t.species,dtype=float)
    X=np.c_[S,t[cols]]
    b,_,rank,_=np.linalg.lstsq(w[:,None]*X,w*t.excess,rcond=None)
    assert rank==len(b)
    if te is not None:
        assert set(te.species)<=set(t.species)
        return np.c_[pd.get_dummies(te.species,dtype=float).reindex(columns=S.columns,fill_value=0),te[cols]]@b
    return dict(zip(cols,b[-len(cols):]))
for sp,j in p.groupby('species'):
    c=C.drop(columns=sp)
    w=np.minimum(food,food.loc[sp].values).sum(axis=1).reindex(c.columns,fill_value=0)
    for removed in [False,True]:
        h=c.mul(w,axis=1)
        if removed:h=h.drop(columns=dom,errors='ignore')
        h=h.div(h.sum(axis=1),axis=0)
        diff=abs(h.loc[j.A].values-h.loc[j.B].values)/2
        if not removed:
            assert np.allclose(diff.sum(1),j.diet)
            p.loc[j.index,'dom_part']=diff[:,h.columns.get_loc(dom)] if dom in h else 0
        else:p.loc[j.index,'removed']=diff.sum(1)
base=['geo','ratio']
models={'base':base,'height':base+['canopy_m'],'community':base+['diet'],'both':base+['canopy_m','diet'],'without_dom':base+['canopy_m','removed']}
influ=[];pred=[];common=[]
for cut,t in p.groupby('cut'):
    t=t[t.groupby('species').species.transform('size')>=3]
    te=t[flag(t)].copy();tr=t[~flag(t)]
    assert G not in set(tr.A)|set(tr.B)
    for k,cols in models.items():te[k]=fit(tr,cols,te)
    for sp,j in te.groupby('species'):
        pred.append([cut,sp,len(j),j.excess.mean(),j.diet.mean(),j.dom_part.mean(),j.removed.mean(),*[abs(j.excess-j[k]).mean() for k in models]])
    for tag in ['none','all','SU']+sorted(te.species.unique()):
        u=t if tag=='none' else t[~(flag(t)&((t.species==tag)|(tag=='all')|((tag=='SU')&t.species.isin(['sturnira_lilium','uroderma_bilobatum']))))]
        b=fit(u,models['both'])
        influ.append([cut,tag,len(u),fit(u,models['community'])['diet']/10,b['diet']/10,10*b['canopy_m'],fit(u,models['without_dom'])['removed']/10])
    for _,j in te.groupby(['A','B']):
        if len(j)<2:continue
        for r in j.itertuples():
            common.append([cut,r.species,r.B if r.A==G else r.A,len(j),r.excess,(r.excess-j.excess.mean())*len(j)/(len(j)-1)])
a=save('influence',influ,'cut omit rows diet_only diet_both height10 diet_without_dominant')
b=save('errors',pred,'cut species pairs excess diet dominant_component renormalized '+' '.join(models))
c=save('within',common,'cut species other n excess vs_others')
print(a.round(3).to_string(index=False));print(b.round(2).to_string(index=False));print(b.groupby('cut')[list(models)].mean().round(3));print(c.groupby(['cut','species']).vs_others.agg(['size','mean']))
old=pd.read_csv(root/'v47/results.csv').query("model=='main' and metric=='diet'")
assert np.allclose(a[a.omit=='none'].diet_both,old.adjusted)
assert np.allclose(b.groupby('cut').both.mean(),pd.read_csv(root/'v47/folds.csv').query("model=='main' and metric=='diet' and forest==@G").after)
assert b.renormalized.between(0,1).all()
# Recompute composition with one other species omitted throughout.
u=p[p.cut==5]
u=u[u.groupby('species').species.transform('size')>=3].copy()
u['alt']=u.diet
def coef(t):
    H=pd.get_dummies(t.species,dtype=float)
    X=np.c_[H,t[base+['canopy_m']]]
    w=1/np.sqrt(t.groupby('species').species.transform('size').values)
    P=np.eye(len(t))-X*w[:,None]@np.linalg.pinv(X*w[:,None])
    return lambda x: ((P@(x*w))@(P@(t.excess.values*w)))/np.sum((P@(x*w))**2)/10
estimate=coef(u)
assert np.isclose(estimate(u.diet.values),a.iloc[0].diet_both)
alt=[]
for other in C.columns[C.loc[G]>0]:
    for sp,j in u.groupby('species'):
        h=C.drop(columns=list({sp,other}))
        overlap=np.minimum(food,food.loc[sp].values).sum(axis=1)
        h=h.mul(overlap.reindex(h.columns,fill_value=0),axis=1)
        assert (h.loc[sorted(set(j.A)|set(j.B))].sum(axis=1)>0).all()
        h=h.div(h.sum(axis=1),axis=0)
        u.loc[j.index,'alt']=abs(h.loc[j.A].values-h.loc[j.B].values).sum(axis=1)/2
    alt.append([other,C.loc[G,other],estimate(u.alt.values),estimate(u.diet.values)-estimate(u.alt.values)])
o=save('others',alt,'omitted captures slope attenuation')
assert np.isclose(o[o.omitted==dom].slope.iloc[0],a.iloc[0].diet_without_dominant)
print(o.sort_values('attenuation',ascending=False).head())
# Secondary directional analysis with forest as the unit.
direction=[]
for sp in spp:
    if sp==dom:continue
    g=clean[clean.taxon_key==sp]
    y=rate(g.upper_count,g.count_total,g.effort_ratio).groupby(g.landscape_id).mean()
    h=C.drop(columns=sp)
    x=pd.DataFrame({'intercept':1.,'height':H/10,'dominance':h[dom]/h.sum(axis=1)*10,'y':y}).dropna()
    for omit in ['none']+sorted(x.index):
        j=x.drop(index=omit,errors='ignore')
        X=j[['intercept','height','dominance']].values
        B,_,rank,_=np.linalg.lstsq(X,j.y,rcond=None)
        if rank<3:continue
        direction.append([sp,omit,len(j),B[1],B[2],j.height.corr(j.dominance),j.height.min()*10,j.dominance.max()*10,x.loc[G,'dominance']*10])
r=save('direction',direction,'species omit forests height10 share10 correlation min_height max_share_pct G_share_pct')
print(r[r.omit.isin(['none',G])].round(2).to_string(index=False))
