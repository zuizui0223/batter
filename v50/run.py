from pathlib import Path
import sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/'v27'))
from common import clean,raw,rate
A='artibeus_planirostris'
G=['Guacharacal','Guaribas_SEMA3']
s=pd.read_csv(root/'v49/traits.csv').query('analysis_mass_g<=25 and det_fruit>=50').taxon_key
d=raw[raw.panel_id.isin(clean.panel_id)&(raw.count_total>0)&(raw.binomial_archive_key==1)&(raw.paired_counts_known==1)]
assert len(d)==442
a=clean[clean.taxon_key==A].copy()
a['pos']=rate(a.upper_count,a.count_total,a.effort_ratio)
a['total']=a.panel_id.map(d.groupby('panel_id').count_total.sum())
a['pct']=100*a.count_total/a.total
a=a.rename(columns={'count_total':'an','upper_count':'au','lower_count':'al'})
q=clean[clean.taxon_key.isin(s)].merge(a[['panel_id','landscape_id','pos','an','au','al','total','pct']],on=['panel_id','landscape_id'],validate='many_to_one')
q['y']=rate(q.upper_count,q.count_total,q.effort_ratio)
q['share']=100*q.an/(q.total-q.count_total)
q['effort']=np.log(q.effort_ratio)
q['gap']=abs(q.y-q.pos)
keys=['taxon_key','landscape_id']
q=q[keys+['panel_id','an','au','al','count_total','upper_count','lower_count','effort_ratio','pos','y','share','pct','effort','gap']]
def save(df,name):df.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
save(q,'panels')
def subset(f,minimum=3):
    t=f.groupby(keys,as_index=False).mean(numeric_only=True)
    return t[t.groupby('taxon_key').y.transform('size')>=minimum].copy()
def fit(t,cols,y='y',test=None):
    h=pd.get_dummies(t.taxon_key,dtype=float)
    w=1/np.sqrt(t.groupby('taxon_key').y.transform('size').values)
    x=np.c_[h,t[cols]]
    b,_,rank,_=np.linalg.lstsq(w[:,None]*x,t[y]*w,rcond=None)
    assert rank==len(b)
    if test is None:return b[-1]*10
    assert set(test.taxon_key)<=set(t.taxon_key)
    u=pd.get_dummies(test.taxon_key,dtype=float).reindex(columns=h.columns,fill_value=0)
    return np.mean(abs(test[y]-(np.c_[u,test[cols]]@b).clip(0,100)))
main=subset(q)
save(main,'cells')
print(main.groupby('taxon_key').y.size())
print(main[['taxon_key','landscape_id','pos','y','share']].round(1).to_string(index=False))
res=[];fold=[]
for k,f in [('main',q),('noGG',q[~q.landscape_id.isin(G)]),('tenA',q[q.an>=10]),('tenSmall',q[q.count_total>=10]),('tenBoth',q[(q.an>=10)&(q.count_total>=10)]),('pooled',q[~q.panel_id.str.contains('flooded2012')]),('noPooled',q[~q.panel_id.str.contains('capture_Madre_Selva')]),('effort',q),('allShare',q),('two',q)]:
    t=subset(f,2 if k=='two' else 3)
    if t.empty:continue
    sh='pct' if k=='allShare' else 'share'
    controls=[sh]+(['effort'] if k=='effort' else [])
    cols=controls+['pos']
    vals=[fit(t,['pos']),fit(t,cols),fit(t,['pos',sh]),fit(t,[sh],'gap')]
    for n in sorted(t.landscape_id.unique()):
        tr=t[t.landscape_id!=n];te=t[t.landscape_id==n]
        assert n not in tr.landscape_id.values
        if np.linalg.matrix_rank(np.c_[pd.get_dummies(tr.taxon_key,dtype=float),tr[cols]])<tr.taxon_key.nunique()+len(cols):continue
        fold.append([k,n,fit(tr,cols),fit(tr,[sh],'gap'),fit(tr,controls,test=te),fit(tr,cols,test=te)])
    res.append([k,t.landscape_id.nunique(),t.taxon_key.nunique(),len(t),*vals])
r=pd.DataFrame(res,columns='model forests species cells pos_only pos_adjusted share_adjusted gap_share'.split())
l=pd.DataFrame(fold,columns='model forest pos_adjusted gap_share base both'.split())
save(r,'results');save(l,'folds')
print(r.round(2).to_string(index=False));print(l[l.model=='main'].round(2))
from itertools import permutations
z=l[l.model=='main']
print(z[['base','both']].mean())
target=q[q.taxon_key.isin(main.taxon_key)].copy()
other=d[(d.taxon_key!=A)&~d.taxon_key.isin(s)]
controls=[];large=pd.read_csv(root/'v49/traits.csv').query('analysis_mass_g>=35').taxon_key
for name,h in [('rest',other),('nonfruit',other[other.det_fruit<50]),('otherlarge',other[other.taxon_key.isin(large)])]:
    c=h.groupby('panel_id')[['upper_count','count_total']].sum()
    b=target.copy()
    b['background']=rate(b.panel_id.map(c.upper_count),b.panel_id.map(c.count_total),b.effort_ratio)
    b['N']=b.panel_id.map(c.count_total)
    b=b[b.N>=5]
    t=subset(b)
    if len(t)<6:continue
    cols=['share','background','pos']
    controls.append([name,t.landscape_id.nunique(),t.taxon_key.nunique(),len(t),fit(t,['share','pos']),fit(t,cols),fit(t,['share','pos','background'])])
bg=pd.DataFrame(controls,columns='group forests species n before after background'.split())
save(bg,'background');print(bg.round(2))
# Exact permutation on one panel per forest (pooled Madre Selva)
v=subset(q[~q.panel_id.str.contains('flooded2012')])
assert v.groupby('landscape_id').pos.nunique().max()==1
pos=v.groupby('landscape_id').pos.first()
P=np.array(list(permutations(pos.values)))[:,pos.index.get_indexer(v.landscape_id)]
def proj(t):
    w=1/np.sqrt(t.groupby('taxon_key').y.transform('size').values)
    X=np.c_[pd.get_dummies(t.taxon_key,dtype=float),t.share]*w[:,None]
    return (np.eye(len(t))-X@np.linalg.pinv(X))*w
R=proj(v)
X=P@R.T
sim=10*(X@(R@v.y.values))/(X*X).sum(1)
obs=fit(v,['share','pos'])
assert np.isclose(sim[0],obs)
print('perm',len(sim),obs,np.mean(abs(sim)>=abs(obs)-1e-10))
# Shared draws for A across focal species in the same panel
rng=np.random.default_rng(501218)
def draw(g,u,ll):
    x=rng.beta(g[u].values[:,None]+.5,g[ll].values[:,None]+.5,size=(len(g),20000))
    return rate(x,1,g.effort_ratio.values[:,None])
uniq=target.drop_duplicates('panel_id').set_index('panel_id')
pa=draw(uniq,'au','al')[uniq.index.get_indexer(target.panel_id)]
py=draw(target,'upper_count','lower_count')
def group(x):
    return pd.DataFrame(x,index=pd.MultiIndex.from_frame(target[keys])).groupby(level=[0,1]).mean().loc[pd.MultiIndex.from_frame(main[keys])].values
R=proj(main)
x=R@group(pa);y=R@group(py)
beta=10*(x*y).sum(0)/(x*x).sum(0)
assert np.isclose(fit(main,['share','pos']),10*np.dot(R@main.pos,R@main.y)/np.sum((R@main.pos)**2))
diag=pd.DataFrame([['forest_permutation',len(sim),*np.quantile(sim,[.025,.5,.975]),np.mean(abs(sim)>=abs(obs)-1e-10)],['sampling',len(beta),*np.quantile(beta,[.025,.5,.975]),np.mean(beta<=0)]],columns='method draws q025 median q975 fraction'.split())
save(diag,'diagnostics');print(diag)
sp=[]
for key,j in main.groupby('taxon_key'):
    sp.append([key,len(j),j.pos.max()-j.pos.min(),j.pos.corr(j.y),fit(main[main.taxon_key!=key],['share','pos'])])
sp=pd.DataFrame(sp,columns='species n range_A correlation slope_without'.split())
save(sp,'species');print(sp.round(2))
assert name=='otherlarge'
print(h[h.panel_id.isin(target.panel_id)].taxon_key.unique())
print(t.pos.corr(t.background))
cv=[]
for n in sorted(t.landscape_id.unique()):
    tr=t[t.landscape_id!=n];te=t[t.landscape_id==n]
    if not set(te.taxon_key)<=set(tr.taxon_key):continue
    cv.append([n,fit(tr,cols),*[fit(tr,cl,test=te) for cl in [['share'],['share','pos'],['share','background'],cols]]])
cv=pd.DataFrame(cv,columns='forest conditional_A share_only A other both'.split())
save(cv,'comparison');print(cv.round(2));print(cv.mean(numeric_only=True))
assert np.allclose(t[['y','share','pos']],main[['y','share','pos']])
# Secondary forest-level permutation with equal panel means, all seven species
avg=a.groupby('landscape_id').pos.mean()
assert len(avg)==7
U=np.array(list(permutations(avg.values)))[:,avg.index.get_indexer(main.landscape_id)]
V=U@proj(main).T
sl=10*(V@(proj(main)@main.y.values))/(V*V).sum(1)
print(sl[0],np.mean(abs(sl)>=abs(sl[0])-1e-10))
pd.DataFrame([dict(n=len(sl),slope=sl[0],two_sided=np.mean(abs(sl)>=abs(sl[0])-1e-10),corr=t.pos.corr(t.background))]).to_csv(out/'forest.csv',index=False)
