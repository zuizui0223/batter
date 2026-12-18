import sys,itertools,io,base64
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw,archive,clean,rate
u=pd.read_csv(p.parent/'v42/coverage.csv',index_col=0)
rat=u.dropna(subset=['v42']).groupby('canonical').v42.first()
assert u.groupby('canonical').v42.nunique().max()==1
aud=pd.read_csv(p.parent/'v43/audit.csv').drop_duplicates('sp').set_index('sp')
ac=raw.query("method=='acoustic' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5")
keys=['a','b']
def observations(d,n=5):
 d=d[d.taxon_key.isin(u.dropna(subset=['v42']).index)&(d.count_total>=n)].copy()
 d['a']=d.taxon_key.map(u.canonical)
 assert not d.duplicated(['panel_id','a']).any()
 d['obs']=rate(d.upper_count,d.count_total,d.effort_ratio)
 assert d.groupby('panel_id').effort_ratio.nunique().max()==1
 rows=[]
 for panel,h in d.sort_values('a').groupby('panel_id'):
    for x,y in itertools.combinations(h.itertuples(),2):
        s=np.sign(x.upper_count*y.count_total-y.upper_count*x.count_total)
        rows.append((x.a,y.a,x.landscape_id,panel,s,x.obs-y.obs,min(x.count_total,y.count_total)))
 return pd.DataFrame(rows,columns='a b forest panel sign gap n'.split())
def aggregate(obs,ties=False):
 b=obs.groupby(keys+['forest'],as_index=False)[['sign','gap','n']].mean()
 b['sign']=np.sign(b.sign)
 if not ties:b=b[b.sign!=0]
 z=b.merge(b,on=keys,suffixes=['','2'])
 z=z[z.forest<z.forest2].copy()
 z['agree']=(1+z.sign*z.sign2)/2
 z['effort']=np.log(np.minimum(z.n,z.n2))
 z['forest_pair']=z.forest+'|'+z.forest2
 z['fixed']=z.agree-z.groupby('forest_pair').agree.transform('mean')
 z['change']=abs(z.gap-z.gap2)
 z['strength']=(abs(z.gap)+abs(z.gap2))/2
 z['diff']=z.a.map(rat)-z.b.map(rat)
 z['correct']=(z.agree==1)&(z.sign*z['diff']>0)
 z['opposite']=(z.agree==1)&(z.sign*z['diff']<0)
 h=z.groupby(keys).agg(stable=('agree','mean'),both_correct=('correct','mean'),both_opposite=('opposite','mean'),forest_pairs=('agree','size'),log_n=('effort','mean'),mean_gap=('strength','mean'),gap_change=('change','mean')).reset_index()
 h['forests']=np.rint((1+np.sqrt(1+8*h.forest_pairs))/2).astype(int)
 h['delta']=abs(h.a.map(rat)-h.b.map(rat))
 h['log_delta']=abs(np.log(h.a.map(rat)/h.b.map(rat)))
 h['same_genus']=h.a.str.split('_').str[0]==h.b.str.split('_').str[0]
 return h,z
def slope(x,y):
 x=np.asarray(x);y=np.asarray(y)
 return ((x-x.mean())@y)/np.sum((x-x.mean())**2)
def labels(h):
 return sorted(set(h.a)|set(h.b))
def test(h,mode='all',draws=19999,control=None,col='delta'):
 names=labels(h)
 x=rat[names].values
 if col=='log_delta':x=np.log(x)
 i=pd.Index(names).get_indexer(h.a);j=pd.Index(names).get_indexer(h.b)
 y=h.stable.values
 Z=np.ones((len(h),1)) if control is None else np.column_stack([np.ones(len(h)),control])
 Q=np.linalg.qr(Z,mode='reduced')[0]
 y=y-Q@(Q.T@y)
 def stat(X):
    A=abs(X[:,i]-X[:,j])
    A-=A@Q@Q.T
    return A@y/np.linalg.norm(A,axis=1)/np.linalg.norm(y)
 obs=stat(x[None,:])[0]
 blocks={'all':['all']*len(x),'genus':[k.split('_')[0] for k in names],'detail':aud.reindex(names).detail.fillna('na').tolist()}[mode]
 groups=[np.flatnonzero(np.array(blocks)==v) for v in sorted(set(blocks)) if blocks.count(v)>1]
 rng=np.random.default_rng(451218)
 X=np.tile(x,(draws,1))
 for ix in groups:X[:,ix]=rng.permuted(X[:,ix],axis=1)
 sim=np.concatenate([stat(part) for part in np.array_split(X,40)])
 return obs,(1+sum(sim>=obs-1e-10))/(1+draws),sim.mean(),sum(map(len,groups))
o=observations(clean)
h,z=aggregate(o)
def stats(k,b,col='delta',control=None,mode='all',draws=19999):
 x=b[col].values;y=b.stable.values
 if control is not None:
    Q=np.linalg.qr(np.column_stack([np.ones(len(b)),control]),mode='reduced')[0]
    x=x-Q@(Q.T@x);y=y-Q@(Q.T@y)
 r,pv,null,moved=test(b,mode,draws,control,col)
 rows.append([k,len(b),len(labels(b)),b.stable.mean(),slope(x,y)*10,r,pv,null,moved,draws])
rows=[]
assert len(h)==266 and len(z)==754 and len(o)==1257
assert np.allclose(h.both_correct+h.both_opposite,h.stable)
h['quartile']=pd.qcut(h.delta,4,labels=False)+1
qs=h.groupby('quartile').agg(n=('a','size'),lo=('delta','min'),hi=('delta','max'),agreement=('stable','mean'),predicted=('both_correct','mean'),reverse=('both_opposite','mean'),avg_gap_pp=('mean_gap','mean'),n_ge3=('forests',lambda x:(x>=3).sum()))
qs.to_csv(p/'quartiles.csv')
stats('main',h,draws=99999)
stats('within_genus_shuffle',h,mode='genus',draws=99999)
stats('within_detail_shuffle',h,mode='detail',draws=99999)
stats('log_distance',h,col='log_delta')
stats('n10',aggregate(observations(clean,10))[0])
stats('archive',aggregate(observations(archive))[0])
stats('ties_half',aggregate(o,True)[0])
stats('acoustic',aggregate(observations(ac))[0])
stats('3plus',h[h.forests>=3])
stats('4plus',h[h.forests>=4])
stats('only_two',h[h.forests==2])
stats('same_detail',h[h.a.map(aud.detail)==h.b.map(aud.detail)],mode='detail')
stats('same_genus',h[h.same_genus],mode='genus')
stats('without_molossus',h[~(h.a.str.startswith('molossus_')|h.b.str.startswith('molossus_'))])
stats('without_desmodus',h[~(h.a.str.startswith('desmodus_')|h.b.str.startswith('desmodus_'))])
# Covariates defined without the observed direction or height separation.
t=np.load(io.BytesIO(base64.decodebytes((p.parent/'v43/tree.b64').read_bytes())))
tree_names=pd.Index(t['names'])
i,j=np.triu_indices(len(tree_names),1)
age=np.zeros((len(tree_names),len(tree_names)))
age[i,j]=age[j,i]=t['v'][t['code']].mean(0)
l=tree_names.get_indexer(h.a.map(aud.tree));r=tree_names.get_indexer(h.b.map(aud.tree))
assert min(l.min(),r.min())>=0
h['age']=age[l,r]
h['same_detail']=h.a.map(aud.detail)==h.b.map(aud.detail)
controls=h[['log_n','forests','age','same_detail','same_genus']].astype(float).values
stats('adjusted',h,control=controls)
stats('adjusted_detail_shuffle',h,control=controls,mode='detail')
stats('before_specimens',h[h.a.isin(u[u.original.notna()].canonical)&h.b.isin(u[u.original.notna()].canonical)])
pd.DataFrame(rows,columns='case pairs species mean_stability pp_per_0.1 r p_upper null_r movable_species draws'.split()).to_csv(p/'tests.csv',index=False)
h.to_csv(p/'pairs.csv',index=False)
# Weighted within-forest-pair and additive species effects. Drop singular directions by least squares.
z=z.merge(h[keys+['delta','forest_pairs','age','same_detail','same_genus','quartile']],on=keys)
W=1/np.sqrt(z.forest_pairs.to_numpy())
F=pd.get_dummies(z.forest_pair,dtype=float).values
S=pd.get_dummies(z.a,dtype=float).add(pd.get_dummies(z.b,dtype=float),fill_value=0).values
N=z[['effort','age','same_detail','same_genus']].values.astype(float)
effects=[]
for label,A in [('forest_pair',F),('species',S),('joint',np.column_stack([F,S,N]))]:
 X=A*W[:,None];Y=z[['delta','agree']].values*W[:,None]
 dx,dy=(Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]).T
 effects.append([label,10*dx@dy/(dx@dx)])
pd.DataFrame(effects,columns=['adjustment','pp_per_0.1']).to_csv(p/'effects.csv',index=False)
omit=[]
def influence(kind,key,b):
    omit.append([kind,key,len(b),10*slope(b.delta,b.stable),b[b.delta>=qs.lo.iloc[-1]].stable.mean()])
for f in sorted(set(z.forest)|set(z.forest2)):
    influence('forest',f,aggregate(o[o.forest!=f])[0])
for typ,digits in [('species',labels(h)),('genus',sorted(set(k.split('_')[0] for k in labels(h))))]:
 for k in digits:
    hit=lambda x:x==k if typ=='species' else x.str.startswith(k+'_')
    influence(typ,k,h[~(hit(h.a)|hit(h.b))])
pd.DataFrame(omit,columns=['type','omitted','pairs','pp_per_0.1','top_stability']).to_csv(p/'omissions.csv',index=False)
# Independent identity: matches are choose(up,2)+choose(down,2).
g=o.groupby(keys+['forest']).sign.mean().reset_index()
g=g[g.sign!=0]
a=g.assign(pos=g.sign>0).groupby(keys).pos.agg(['sum','size'])
a=a[a['size']>=2];n=a['size'];k=a['sum']
np.testing.assert_allclose((k*(k-1)+(n-k)*(n-k-1))/(n*(n-1)),h.set_index(keys).stable.loc[a.index])
print(qs)
print(pd.read_csv(p/'tests.csv').round(5).to_string(index=False))
print(effects)
print(pd.read_csv(p/'omissions.csv').groupby('type')[['pp_per_0.1','top_stability']].agg(['min','max']))
# Directional comparisons condition only on the magnitude seen at the source forest.
blocks=[]
for src,dst,gap in [('forest','forest2','gap'),('forest2','forest','gap2')]:
 tmp=z.copy()
 tmp['source']=tmp[src];tmp['target']=tmp[dst];tmp['initial']=abs(tmp[gap])
 blocks.append(tmp)
ordered=pd.concat(blocks,ignore_index=True)
ordered['stratum']=pd.cut(ordered.initial,[0,10,25,50,101],right=False)
ordered['w']=1/(2*ordered.forest_pairs)
def weighted_estimate(df,cols):
 x=df[cols+['delta']].values
 w=np.sqrt(df.w.values)
 D=np.column_stack([np.ones(len(df)),x])*w[:,None]
 return np.linalg.lstsq(D,df.agree.values*w,rcond=None)[0][-1]*10
ordered['square']=ordered.initial**2
ordered['cube']=ordered.initial**3
extra=[['all',len(ordered),weighted_estimate(ordered,[])],['source_gap_cubic',len(ordered),weighted_estimate(ordered,['initial','square','cube'])]]
for k,b in ordered.groupby('stratum',observed=True):
 extra.append([str(k),len(b),weighted_estimate(b,[])])
pd.DataFrame(extra,columns=['source_gap','ordered_comparisons','pp_per_0.1']).to_csv(p/'initial.csv',index=False)
# Simulate phylogenetically autocorrelated log traits without conditioning on vertical rank.
species=labels(h)
idx=tree_names.get_indexer(aud.loc[species,'tree'])
ii=pd.Index(species).get_indexer(h.a);jj=pd.Index(species).get_indexer(h.b)
rng=np.random.default_rng(20261218)
y=h.stable.values-h.stable.mean()
y/=np.linalg.norm(y)
obs=np.corrcoef(h.log_delta,h.stable)[0,1]
bm=[]
for k,vals in enumerate(t['v'][t['code']]):
 D=np.zeros_like(age);D[i,j]=D[j,i]=vals
 K=1-D[np.ix_(idx,idx)]/D.max()
 e,U=np.linalg.eigh(K)
 assert min(e)>-1e-7
 T=rng.normal(size=(5000,len(idx)))@(U*np.sqrt(np.maximum(e,0))).T
 A=abs(T[:,ii]-T[:,jj]);A-=A.mean(1,keepdims=True)
 R=A@y/np.linalg.norm(A,axis=1)
 bm.append([k,obs,R.mean(),len(R),int(sum(R>=obs))])
pd.DataFrame(bm,columns='tree obs_log_r mean_r draws exceed'.split()).to_csv(p/'bm.csv',index=False)
print(extra,'BM p',(1+sum(x[-1] for x in bm))/100001)
# Residualize with ordered, pair-balanced weights without a dense comparison-by-comparison matrix.
w=ordered.w.to_numpy()
g=ordered.initial.values/100
B=np.column_stack([np.ones(len(g)),g,g*g,g*g*g])
inv=np.linalg.inv(B.T@(w[:,None]*B))
Y=ordered.agree.values
ry=Y-B@inv@(B.T@(w*Y))
ix=pd.MultiIndex.from_frame(h[keys]).get_indexer(pd.MultiIndex.from_frame(ordered[keys]))
assert min(ix)>=0 and np.allclose(np.bincount(ix,w),1)
L=np.array([np.bincount(ix,w*b) for b in B.T])
c=np.bincount(ix,w*ry)
def partial(X):
 v=abs(X[:,ii]-X[:,jj]);t0=v@L.T
 ss=(v*v).sum(1)-(t0@inv*t0).sum(1)
 return v@c/np.sqrt(ss*(w*ry@ry))
xx=rat[species].values
stat=partial(xx[None,:])[0]
rng=np.random.default_rng(451219)
sim=np.concatenate([partial(rng.permuted(np.tile(xx,(1000,1)),axis=1)) for _ in range(50)])
pd.DataFrame([dict(partial_r=stat,p_upper=(1+sum(sim>=stat))/50001,draws=len(sim))]).to_csv(p/'partial.csv',index=False)
