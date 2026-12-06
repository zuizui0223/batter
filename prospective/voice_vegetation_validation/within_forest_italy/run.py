import numpy as np, pandas as pd, statsmodels.api as sm
from scipy.linalg import qr
from scipy.stats import t
from pathlib import Path
import json, itertools, math
P=Path(__file__).resolve().parent
p=pd.read_csv(P/'plot_input.csv'); p.index=np.arange(1,21); p.index.name='plot'
tt=pd.read_csv(P/'traits.csv').set_index('species'); z=(np.log(tt)-np.log(tt).mean())/np.log(tt).std(ddof=0)
U=(p.open_ground-p.open_canopy)/(200-p.open_ground-p.open_canopy)
def norm(a):return (a-a.mean())/a.std(ddof=0)
p['U']=U;p['zU']=norm(U);p['zUpper']=norm(100-p.open_canopy)
rows=[]
for i,r in p.iterrows():
 for s in tt.index:
  l,h=r[s+'_low'],r[s+'_high'];rows.append(dict(plot=i,species=s,low=l,high=h,n=l+h,U=r.U,zU=r.zU,zUpper=r.zUpper,**{'z'+k:v for k,v in z.loc[s].items()}))
a=pd.DataFrame(rows)
assert a.groupby('species').n.sum().to_dict()==dict(BB=266,ES=5,NL=41,PP=385)
a.to_csv(P/'all_rows.csv',index=False)
def prepare(data,cap=30,minn=1):
 d=data[data.n>=minn].copy();d=d[d.groupby('plot').species.transform('size')>=2].copy().reset_index(drop=True)
 if not len(d):return d,None,None,None
 n=d.n.to_numpy(); e=np.minimum(n,cap) if cap else n
 y=np.log((e*d.high/n+.5)/(e*d.low/n+.5)).to_numpy()
 w=1/d.groupby('plot').species.transform('size').to_numpy()
 X=np.column_stack([pd.get_dummies(d.species,dtype=float),pd.get_dummies(d['plot'],dtype=float).iloc[:,1:]])
 return d,y,w,X
def fit(name,data,cap=30,minn=1,ve='zU',adj=False):
 d,y,w,X=prepare(data,cap,minn);out=dict(analysis=name,rows=len(d),plots=d['plot'].nunique(),species=d.species.nunique())
 if X is None:return {**out,'status':'no_rows'}
 Z=d[['zPF','zAR','zmass'] if adj else ['zPF']].to_numpy()*d[ve].to_numpy()[:,None]
 A=np.column_stack([X,Z]);rank=np.linalg.matrix_rank(A);out.update(rank=int(rank),columns=A.shape[1],df_resid=int(len(d)-rank))
 if rank!=A.shape[1] or len(d)<=rank or out['plots']<2:return {**out,'status':'rank_or_df_failure'}
 m=sm.WLS(y,A,weights=w).fit(cov_type='cluster',cov_kwds={'groups':d['plot'].to_numpy(),'use_correction':True},use_t=True)
 j=X.shape[1]; beta=m.params[j];se=m.bse[j];crit=t.ppf(.975,out['plots']-1)
 return {**out,'status':'ok','beta':float(beta),'se_plot_cluster':float(se),'ci_low':float(beta-crit*se),'ci_high':float(beta+crit*se),'p_cluster_two_sided':float(2*t.sf(abs(beta/se),out['plots']-1))}
res=[fit('primary',a),fit('adjust_AR_mass',a,adj=True),fit('uncapped',a,cap=None),fit('min5',a,minn=5),fit('upper_cover',a,ve='zUpper')]
for s in tt.index:res.append(fit('omit_species_'+s,a[a.species!=s]))
d,y,w,X=prepare(a);d.to_csv(P/'primary_rows.csv',index=False)
for i in sorted(d['plot'].unique()):res.append(fit('omit_plot_'+str(i),a[a['plot']!=i]))
pd.DataFrame(res).to_csv(P/'results.csv',index=False)
sw=np.sqrt(w); Q=qr(X*sw[:,None],mode='economic')[0];yy=y*sw;ry=yy-Q@(Q.T@yy)
ids=np.array(sorted(d['plot'].unique())); j=np.searchsorted(ids,d['plot']); u=p.loc[ids,'zU'].to_numpy();f=d.zPF.to_numpy()
def bfun(v):
 x=f*v[j]*sw;x=x-Q@(Q.T@x);den=x@x
 return (x@ry)/den if den>1e-12 else np.nan
obs=bfun(u);assert abs(obs-res[0]['beta'])<1e-10
rng=np.random.default_rng(20261206);draw=np.array([bfun(rng.permutation(u)) for _ in range(4999)])
q=p.loc[ids].reset_index(drop=True); groups=[np.asarray(x,dtype=int) for x in q.groupby(['mean_height','basal_area','dbh']).indices.values()];total=math.prod(math.factorial(len(g)) for g in groups)
restricted=[]
if total>=20:
 for perm in itertools.product(*(itertools.permutations(g) for g in groups)):
  v=u.copy()
  for g,gp in zip(groups,perm):v[g]=u[list(gp)]
  restricted.append(bfun(v))
r=np.array(restricted)
assert np.isfinite(draw).all() and np.isfinite(r).all()
pd.DataFrame({'beta':draw}).to_csv(P/'permutation_all.csv',index=False)
pd.DataFrame({'beta':r}).to_csv(P/'permutation_restricted.csv',index=False)
summary=dict(primary=res[0],informative_plots=ids.tolist(),total_selected_passes=int(d.n.sum()),permutation_all=dict(draws=len(draw),negative_p=float((1+sum(draw<=obs+1e-12))/(len(draw)+1)),two_sided_p=float((1+sum(abs(draw)>=abs(obs)-1e-12))/(len(draw)+1))),restricted=dict(assignments=total,group_sizes=[len(g) for g in groups],negative_p=float(np.mean(r<=obs+1e-12)) if len(r) else None,two_sided_p=float(np.mean(abs(r)>=abs(obs)-1e-12)) if len(r) else None),proxy=dict(U_mean=float(U.mean()),U_sd=float(U.std(ddof=0)),U_min=float(U.min()),U_max=float(U.max())),results=res)
(P/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='results'},indent=2));print(pd.DataFrame(res).to_string(index=False))
