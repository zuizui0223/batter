"""Same-species trait/resource/space domain contrasts with fixed phylogeny sensitivities."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.linalg import solve_triangular
# derive inputs and helper definitions only (not the other fits)
src=Path('analyze.py').read_text();exec(src.split('for typname,b in [(\'all_positive\',a)')[0])
phy=np.load(BASE/'outputs/phylo_cor.npz'); ids=pd.Index(phy['accepted_key']);cor=phy['cor']
rows=[];sens=[];membership=[]
def norm(x):return (x-x.mean())/x.std(ddof=0).replace(0,np.nan)
def gls(u,Y,base,targets,mode,block):
 n=len(u);X0=np.column_stack([np.ones(n),norm(u[base])])
 if mode=='family_FE':X0=np.column_stack([X0,pd.get_dummies(u.family,drop_first=True,dtype=float)])
 X1=norm(u[targets]).to_numpy()
 if not np.isfinite(X0).all() or not np.isfinite(X1).all():return None
 X=np.column_stack([X0,X1])
 if mode.startswith('PGLS'):
  lam=float(mode[4:]);ix=ids.get_indexer(u.index)
  if min(ix)<0:return None
  K=cor[np.ix_(ix,ix)];V=(1-lam)*np.eye(n)+lam*K
  try:L=np.linalg.cholesky(V+1e-9*np.eye(n))
  except np.linalg.LinAlgError:return None
  Y=solve_triangular(L,Y,lower=True);X=solve_triangular(L,X,lower=True);X0=X[:,:X0.shape[1]]
 # Rank gate concerns added trait effects (an aliased nuisance column does not by itself invalidate the increment).
 e,r=fit(X,Y);er,rr=fit(X0,Y)
 if n-r<5 or r-rr!=len(targets) or er<=1e-10:return None
 B=np.linalg.lstsq(X,Y,rcond=None)[0][-len(targets):,0]
 result=dict(rank=r,base_rank=rr,nuisance_alias=X0.shape[1]-rr,delta_R2=1-e/er,adjusted_delta_R2=1-(e/(n-r))/(er/(n-rr)))
 for c,b in zip(targets,B):result['beta_'+c]=b
 # separate conditional blocks
 for lab,tr in block.items():
  keep=[i for i,c in enumerate(targets) if c not in tr]
  Xr=X[:,list(range(X0.shape[1]))+[X0.shape[1]+i for i in keep]]
  e0,q=fit(Xr,Y)
  if r-q==len(tr) and e0>1e-10:result['partial_'+lab]=1-e/e0
 return result
for typname,b in [('all_positive',a),('typical_only',a[a['count'].eq(2)])]:
 P=pd.crosstab(b.accepted_key,b.order);P=P.loc[P.sum(axis=1)>=2];P=P.div(P.sum(axis=1),axis=0)
 X=np.sqrt(P.to_numpy());Z=X-X.mean(0);uu,s,_=np.linalg.svd(Z,full_matrices=False);scores=pd.DataFrame(uu[:,:3]*s[:3],index=P.index,columns=['foodPC1','foodPC2','foodPC3'])
 u=m.join(scores,how='inner');u=u[u.guild.eq('insect')]
 for name,t in [('peak',['peak']),('wings_peak',['AR','WL','peak']),('digits_peak',['DIII','DV','peak'])]:
  # tree-matched cohort for ALL modes; no model-dependent species selection
  c=u.dropna(subset=['mass']+clim+list(scores.columns)+['open_vs_clutter']+t)
  c=c.loc[c.index.intersection(ids)]
  # no family with one member excluded: rank handles nuisance constants; same exact species rows
  for k in c.index:membership.append(dict(gate=typname,trait=name,bat=k,habitat=c.loc[k,'open_vs_clutter']))
  for mode in ['OLS','family_FE','PGLS0.5','PGLS0.9']:
   meta=dict(gate=typname,trait=name,mode=mode,n=len(c),families=c.family.nunique(),open=int(c.open_vs_clutter.eq(1).sum()),clutter=int(c.open_vs_clutter.eq(0).sum()))
   for response,Y,base,tar in [('coded_space',c[['open_vs_clutter']].to_numpy(),['mass']+clim+list(scores.columns),t),('diet',np.sqrt(P.loc[c.index].to_numpy()),['mass']+clim,t),('climate',norm(c[clim]).to_numpy(),['mass'],t)]:
    rec=dict(meta,domain=response)
    if len(c)<12 or min(meta['open'],meta['clutter'])<4:
     rows.append(dict(rec,status='insufficient_overlap'));continue
    blocks={'peak':['peak']} if 'peak' in t else {}
    if 'AR' in t:blocks['wings']=['AR','WL']
    if 'DIII' in t:blocks['digits']=['DIII','DV']
    ans=gls(c,Y,base,tar,mode,blocks)
    if ans is None:rows.append(dict(rec,status='rank_or_df_failure'));continue
    # multiresponse coefficient columns are arbitrary first response: omit from diet/climate
    if response!='coded_space':ans={k:v for k,v in ans.items() if not k.startswith('beta_')}
    rows.append(dict(rec,status='exploratory',**ans))
    if response=='coded_space':
     for drop in ['family','genus']:
      for val in c[drop].unique():
       q=c[c[drop].ne(val)]
       if len(q)<12 or min(q.open_vs_clutter.eq(1).sum(),q.open_vs_clutter.eq(0).sum())<4:continue
       r=gls(q,q[['open_vs_clutter']].to_numpy(),base,tar,mode,blocks)
       if r:
        sens.append(dict(rec,drop=drop,omitted=val,n_kept=len(q),**r))
pd.DataFrame(rows).to_csv(OUT/'afrobat_same_cohort_domains.csv',index=False)
pd.DataFrame(sens).to_csv(OUT/'afrobat_same_cohort_LOO.csv',index=False)
pd.DataFrame(membership).to_csv(OUT/'afrobat_same_cohort_membership.csv',index=False)
print(pd.DataFrame(rows).query("status=='exploratory' and trait=='peak'").reindex(columns=['gate','trait','mode','n','domain','delta_R2','adjusted_delta_R2','beta_peak','nuisance_alias']).to_string(index=False))
print(pd.DataFrame(rows).query("status=='exploratory' and trait=='wings_peak' and domain=='coded_space'").reindex(columns=['gate','mode','n','partial_peak','partial_wings','beta_peak','beta_AR','beta_WL']).to_string(index=False))
