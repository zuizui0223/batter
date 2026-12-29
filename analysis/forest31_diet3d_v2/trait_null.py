from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import ndtr
P=Path(__file__).resolve().parent.parent/'forest31_3dsdm_v1';O=P/'outputs';I=P/'inputs'
E=pd.read_csv(O/'held_genus_affinity_estimates.csv');D=pd.read_csv(O/'diet_training_species.csv')
R=pd.read_csv(I/'fruit_resource_candidates.csv.gz')
M=pd.read_csv(O/'matched_bat_membership.csv.gz').query("mode=='dual' and cohort=='joint' and panel=='presence_union_15km'").reset_index(drop=True)
T=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/global_functional_species.csv.gz')
T['rel_d3']=T.ln_d3-T.ln_mass/3;T['rel_d5']=T.ln_d5-T.ln_mass/3
cols=['ln_mass','rel_d3','rel_d5','ln_peak']
D=D[D['mode'].eq('dual')].dropna(subset=cols+['log_stature','log_width']).copy()
E=E.query("mode=='dual' and cohort=='joint' and model=='joint'").set_index('bat_key')
keys=np.array(sorted(set(D.bat_key)|set(M.bat_key)))
X=T.set_index('bat_key').loc[keys,cols].to_numpy();G=T.set_index('bat_key').loc[keys,'genus'].to_numpy()
assert np.isfinite(X).all()
random=np.random.default_rng(9172);n=5001
perm=np.vstack([np.arange(len(keys)),[random.permutation(len(keys)) for _ in range(n-1)]])
Xs=X[perm]
pred={}
for b in M.bat_key.unique():
 g=E.loc[b,'genus'];z=D[D.genus.ne(g)];tr=np.searchsorted(keys,z.bat_key);te=np.searchsorted(keys,b)
 y=z[['log_stature','log_width']].to_numpy();ym=y.mean(axis=0)
 x=Xs[:,tr,:];mu=x.mean(axis=1);sd=np.maximum(x.std(axis=1),1e-8);x=(x-mu[:,None,:])/sd[:,None,:]
 beta=np.linalg.solve(np.swapaxes(x,1,2)@x+4*np.eye(4),np.swapaxes(x,1,2)@(y-ym))
 pred[b]=ym+np.einsum('ni,nij->nj',(Xs[:,te,:]-mu)/sd,beta)
 assert np.allclose(pred[b][0],E.loc[b,['stature_mu','width_mu']].to_numpy(float))
q=[]
for r in M.itertuples():
 z=R[(R.forest==r.forest)&(R.resource_panel==r.panel)].dropna(subset=['log_stature','log_width'])
 e=E.loc[r.bat_key];mu=pred[r.bat_key];lp=-.5*((z.log_stature.to_numpy()[:,None]-mu[:,0])/e.stature_sigma)**2-.5*((z.log_width.to_numpy()[:,None]-mu[:,1])/e.width_sigma)**2
 w=z.weight.to_numpy()[:,None]*np.exp(lp);u=1-ndtr((np.log(r.rh99/2)-np.log(.8*z.h.to_numpy()))/z.sigma.to_numpy())
 q.append(u@w/w.sum(axis=0))
p=np.array(q);assert np.allclose(M.joint,p[:,0])
rows=[]
for scope,mask in [('primary61',np.ones(len(M),bool)),('oracle51',M.bat_key.isin(E.index[E.stature_obs.notna()&E.width_obs.notna()]).to_numpy())]:
 a=M.loc[mask].reset_index(drop=True);pp=p[mask];y=a.upper_share.to_numpy();num=np.zeros(n);den=np.zeros(n)
 for f in a.forest.unique():
  idx=np.flatnonzero(a.forest.eq(f)); 
  if len(idx)<2:continue
  x=pp[idx]-pp[idx].mean(axis=0);yy=y[idx]-y[idx].mean();num+=np.mean(x*yy[:,None],axis=0);den+=np.mean(x*x,axis=0)
 b=num/den
 print(scope,'rows',len(a),'training_pool',len(D),'training_genera',D.genus.nunique(),'shuffle_pool',len(keys),'observed',b[0],'null negative',np.mean(b[1:]<0),'null median',np.median(b[1:]),'null95',np.quantile(b[1:],[.025,.975]),'p lower', (1+np.sum(b[1:]<=b[0]))/n)

 rows.append(dict(scope=scope,n=len(a),training_species=len(D),training_genera=D.genus.nunique(),shuffle_species=len(keys),observed_beta=b[0],n_permutations=n-1,negative_fraction=np.mean(b[1:]<0),null_median=np.median(b[1:]),null_lo=np.quantile(b[1:],.025),null_hi=np.quantile(b[1:],.975),p_lower=(1+np.sum(b[1:]<=b[0]))/n))
pd.DataFrame(rows).to_csv(Path(__file__).resolve().parent/'outputs/trait_shuffle.csv',index=False)
