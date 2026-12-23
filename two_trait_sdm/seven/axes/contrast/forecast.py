"""Out-of-forest forecast comparison with trait and protocol sensitivities."""
from contrast import *
from itertools import combinations
T=['digit','narrow','log_pf','log_ar','log_mass']
models={'D':[0],'N':[1],'PF':[2],'AR':[3],'M':[4],'DN':[0,1],'PF_AR':[2,3],'D_PF_AR_M':[0,2,3,4],'all':[0,1,2,3,4]}
rows=[];diag=[]
for case in ['main','phyllo']:
 d=filter_data(prep(case).dropna(subset=T),True)
 for f,g in combinations(sorted(d.f.unique()),2):
  a=filter_data(d[~d.f.isin([f,g])],True)
  x=d[d.f==f];y=d[d.f==g]
  if len(set(x.key)&set(y.key))<2:continue
  E=a.drop_duplicates('f').C
  sp=a.drop_duplicates('key')[T]
  N=pd.get_dummies(a[['key','panel']],dtype=float).values
  Q=null_space(N.T).T
  Y=Q@a.q
  tr=(a[T]-sp.mean())/sp.std()
  X=Q@(tr.values*((a.C-E.mean())/E.std()).values[:,None])
  for name,idx in models.items():
   B=X[:,idx]
   for pen in [0.,.1,1.]:
    if pen==0 and np.linalg.matrix_rank(B,tol=1e-8)<len(idx):continue
    coef=np.linalg.solve(B.T@B+pen*np.eye(len(idx)),B.T@Y)
    for p,u in x.groupby('p'):
     for o,v in y.groupby('p'):
      h=u.merge(v,on='key',suffixes=['1','2'])
      if len(h)<2:continue
      i,j=np.triu_indices(len(h),1)
      t=h[[k+'1' for k in T]].values/sp.std().values
      pred=((t[i]-t[j])[:,idx]@coef)*(v.C.iloc[0]-u.C.iloc[0])/E.std()
      delta=(h.q2-h.q1).values
      obs=delta[i]-delta[j]
      keep=abs(obs)>1e-10
      hit=np.where(abs(pred)<1e-10,.5,pred*obs>0)
      rows.append([case,f,g,p,o,name,pen,len(i),abs(obs).mean(),abs(obs-pred).mean(),hit[keep].mean() if keep.any() else np.nan])
 # Estimability and trait alignment after removing species and panel means
 sp=d.drop_duplicates('key')[T];E=d.drop_duplicates('f').C
 Q=null_space(pd.get_dummies(d[['key','panel']],dtype=float).values.T).T
 tr=(d[T]-sp.mean())/sp.std()
 X=Q@(tr.values*((d.C-E.mean())/E.std()).values[:,None])
 for j,k in enumerate(T):
  residual=X[:,j]-np.delete(X,j,axis=1)@np.linalg.lstsq(np.delete(X,j,axis=1),X[:,j],rcond=None)[0]
  diag.append([case,len(sp),k,(X[:,j]@X[:,j])/(residual@residual)])
pd.DataFrame(diag,columns=['case','taxa','axis','vif']).to_csv(out/'overlap.csv',index=False)
z=pd.DataFrame(rows,columns='case f g p1 p2 model penalty n baseline mae direction'.split())
z=z.groupby(['case','penalty','model','f','g']).mean(numeric_only=True).reset_index()
z.to_csv(out/'edges.csv',index=False)
s=[]
for (case,penalty,name),v in z.groupby(['case','penalty','model']):
 gain=v.baseline-v.mae
 deletion=[gain[(v.f!=k)&(v.g!=k)].mean() for k in set(v.f)|set(v.g)]
 s.append([case,penalty,name,len(v),v.baseline.mean(),v.mae.mean(),gain.mean(),v.direction.mean(),min(deletion),max(deletion)])
b=pd.DataFrame(s,columns='case penalty model edges baseline mae gain direction delete_min delete_max'.split())
b.to_csv(out/'performance.csv',index=False)
print(b.query("penalty==0.1").round(4).to_string(index=False))

