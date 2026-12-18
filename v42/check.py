from pathlib import Path
import sys,itertools
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v38'))
from run import raw,clean,ac,build,select,traits,rate
u=pd.read_csv(p.parent/'v41/inventory.csv',index_col=0)
links=pd.read_csv(p/'links.csv')
names={a:c for a,b,c,_ in links.values}
names.update({b:c for a,b,c,_ in links.values})
u['canonical']=u.index.to_series().replace(names)
u['v41']=traits.ratio.reindex(u.index).fillna(u.augmented)
u['v42']=u.v41.copy()
for a,b,c,_ in links.values:
    u.loc[a,'v42']=u.loc[b,'v41']
u['origin']=u.status
u.loc[u.v41.isna() & u.v42.notna(),'origin']='linked_v42'
f=p/'wood.csv'
assert f.exists()
if f.exists():
    sw=pd.read_csv(f,index_col=0)
    for k,v in sw.ratio.items():
        assert pd.isna(u.loc[k,'v42'])
        u.loc[k,['v42','origin']]=[v,'Wood']
mal=pd.read_csv(p/'start.csv',index_col=0)
mal['estimate']=mal.aspect*mal.tip/(1+mal.tip)
mal['area_check']=2*(mal.forearm*(1+mal.tip))**2/(100*mal.aspect)
print(mal)
u['sensitivity']=u.v42.fillna(mal.estimate)
u.to_csv(p/'coverage.csv',float_format='%.10g')
print(u.groupby('origin').rows.agg(['size','sum']))
for a in ['v41','v42','sensitivity']:
    h=u[u[a].notna()]
    print(a,len(h),h.canonical.nunique(),h.rows.sum())
rng=np.random.default_rng(421218)
scores=[];variation=[]
for method,d in [('capture',clean),('acoustic',ac)]:
    d=d.copy()
    d['obs']=rate(d.upper_count,d.count_total,d.effort_ratio)
    d['key']=d.taxon_key
    d.taxon_key=d.key.replace(names)
    assert not d.duplicated(['panel_id','taxon_key']).any()
    for label in ['v41','v42','sensitivity']:
        t=d.assign(x=d.key.map(u[label])).dropna(subset=['x'])
        assert t.groupby('taxon_key').x.nunique().max()==1
        a=t[['panel_id','landscape_id','taxon_key','key','x','obs']].merge(t[['panel_id','taxon_key','key','x','obs']],on='panel_id',suffixes=['','2'])
        a=a[a.taxon_key<a.taxon_key2].copy()
        a['score']=.5+.5*np.sign(a.obs-a.obs2)*np.sign(a.x-a.x2)
        def calc(b,kind):
            if b.empty:return
            h=b.groupby(['landscape_id','panel_id']).score.mean().groupby(level=0).mean()
            scores.append([method,label,kind,t.taxon_key.nunique(),len(b),len(h),b.score.mean(),h.mean()])
        calc(a,'all')
        if label!='v41':
            prev=u.v41 if label=='v42' else u.v42
            b=a[a.key.map(prev).isna()|a.key2.map(prev).isna()].copy()
            calc(b,'added')
            if len(b):
                b.to_csv(p/(method+label+'.csv'),index=False)
                for k in sorted(set(b.key)|set(b.key2)):
                    if pd.isna(prev[k]):calc(b[(b.key!=k)&(b.key2!=k)],'omit_'+k)
        b=build(t)
        for cut in [5,10]:
            _,g,_=select(b,t,cut,'none')
            if len(g)<8 or g.genus.nunique()<5:continue
            x=np.log(t.groupby('taxon_key').x.first().reindex(g.index).values)
            y=g.excess.values
            z=np.column_stack([np.ones(len(g)),g.edge])
            q=np.eye(len(y))-z@np.linalg.pinv(z)
            r=q@y
            v=q@x
            slope=v@y/(v@v)*x.std(ddof=1)
            cor=v@r/np.linalg.norm(v)/np.linalg.norm(r)
            X=rng.permuted(np.tile(x,(19999,1)),axis=1)@q
            sim=X@r/np.linalg.norm(X,axis=1)/np.linalg.norm(r)
            def loss(X):
                pred=np.zeros(len(y))
                for genus in g.genus.unique():
                    test=g.genus.values==genus
                    pred[test]=X[test]@np.linalg.lstsq(X[~test],y[~test],rcond=None)[0]
                return np.sqrt(np.mean((pred-y)**2))
            variation.append([method,label,cut,len(y),g.genus.nunique(),slope,cor,(1+(abs(sim)>=abs(cor)-1e-10).sum())/20000,loss(z),loss(np.column_stack([z,x]))])
for file,rows,cols in [('scores',scores,'method stage subset pool_taxa pairs forests pooled balanced'),('variation',variation,'method stage cut n genera slope r p rmse0 rmse1')]:
    result=pd.DataFrame(rows,columns=cols.split()).sort_values(cols.split()[:3])
    print(result.round(5).to_string(index=False))
    result.to_csv(p/(file+'.csv'),index=False,float_format='%.10g')
d=clean.copy()
d['x']=d.taxon_key.map(u.v42)
d=d.dropna(subset=['x'])
d.taxon_key=d.taxon_key.replace(names)
d['obs']=rate(d.upper_count,d.count_total,d.effort_ratio)
d['genus']=d.taxon_key.str.split('_').str[0]
d=d[['taxon_key','genus','panel_id','landscape_id','obs','x']]
a=d.merge(d,on=['panel_id','landscape_id'],suffixes=['','2'])
a=a[a.taxon_key<a.taxon_key2].copy()
assert len(a)==1257
t=d.groupby('taxon_key').first().sort_index()
idx=t.index.get_indexer(a.taxon_key);jdx=t.index.get_indexer(a.taxon_key2)
y=np.sign(a.obs-a.obs2).values
def weights(b):
    return (1/b.groupby('panel_id').panel_id.transform('size')/b.groupby('landscape_id').panel_id.transform('nunique')/b.landscape_id.nunique()).reindex(a.index,fill_value=0)
W=np.stack([weights(b) for b in [a,a[a.genus==a.genus2],a[a.genus!=a.genus2]]],axis=1)
def predict(x):
    return (.5+.5*np.sign(x[:,idx]-x[:,jdx])*y)@W
x=t.x.values
obs=predict(x[None,:])[0]
groups=[ix for ix in t.groupby('genus').indices.values() if len(ix)>1]
print('genera',[(t.genus.iloc[g[0]],len(g)) for g in groups])
res=[]
rng=np.random.default_rng(4212)
for mode in ['all','within_genus']:
    draws=[]
    for _ in range(100):
        X=np.tile(x,(200,1))
        for ix in ([np.arange(len(t))] if mode=='all' else groups):
            X[:,ix]=rng.permuted(X[:,ix],axis=1)
        draws.append(predict(X))
    sim=np.vstack(draws)
    for k,lab in enumerate(['all','congeneric','between']):
        sub=a[W[:,k]>0]
        res.append([mode,lab,len(sub),sub.landscape_id.nunique(),sub[['taxon_key','taxon_key2']].drop_duplicates().shape[0],obs[k],sim[:,k].mean(),(1+(sim[:,k]>=obs[k]-1e-10).sum())/(1+len(sim))])
r=pd.DataFrame(res,columns='shuffle subset comparisons forests distinct_pairs score null_mean one_sided_p'.split())
print(r.to_string(index=False))
r.to_csv(p/'genus.csv',index=False)
same=a[a.genus==a.genus2]
other=a[(a.genus!=a.genus2)&a.panel_id.isin(same.panel_id)]
def summarize(b):
    return b.assign(s=.5+.5*np.sign(b.obs-b.obs2)*np.sign(b.x-b.x2)).groupby(['landscape_id','panel_id']).s.mean().groupby(level=0).mean()
paired=pd.concat([summarize(same),summarize(other)],axis=1,keys=['within','between']).dropna()
print(paired,paired.mean())
paired.to_csv(p/'matched.csv')
assert sw.n.tolist()==[96,149]
assert sw.max_relative_area_error.max()<.002
assert (sw.ratio/(1+sw.max_relative_area_error)).iloc[1]>(sw.ratio/(1-sw.max_relative_area_error)).iloc[0]
assert (u.v42.count(),u.loc[u.v42.notna(),'canonical'].nunique(),u.loc[u.v42.notna(),'rows'].sum())==(77,70,413)
assert len(paired)==9 and len(same)==44
