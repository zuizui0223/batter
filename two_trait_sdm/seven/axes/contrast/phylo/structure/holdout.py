"""Paired-forest transfer of signed interspecific changes in upper share."""
from structure import *
rows=[]
for case in ['main','family','n10']:
 a=cohort()
 if case=='family':a=a[a.family=='Phyllostomidae']
 if case=='n10':a=a[a.total>=10]
 a=filter_d(a,False)
 for f,g in itertools.combinations(sorted(a.f.unique()),2):
  keep=a.f.isin([f,g]);b=a[keep].copy();tr=filter_d(a[~keep],True)
  if len(set(b[b.f==f].key)&set(b[b.f==g].key))<2:continue
  tr['pc']=pca(tr,tr)[0][:,0];b['pc']=pca(tr,b)[0][:,0]
  fields=['digit','pc','log_mass']
  sp=tr.drop_duplicates('key')[fields]
  X=((tr[fields]-sp.mean())/sp.std()).values
  N=pd.get_dummies(tr[['key','panel']],dtype=float).values
  Q=null_space(N.T).T
  y=Q@tr.q.values
  D=[]
  for p,u in b[b.f==f].groupby('p'):
   for o,v in b[b.f==g].groupby('p'):
    h=u.merge(v,on='key',suffixes=['1','2'])
    if len(h)<2:continue
    i,j=np.triu_indices(len(h),1);t=h[[k+'1' for k in fields]].values/sp.std().values
    delta=(h.q2-h.q1).values
    common=np.array([{h.key.iloc[l],h.key.iloc[r]}=={'artibeus_lituratus','carollia_perspicillata'} for l,r in zip(i,j)])
    D.append((p,o,delta[i]-delta[j],t[i]-t[j],common))
  for name in primary+['centroid','grid_centroid',*['grid'+str(i*5) for i in range(7)]]:
   c=tr.drop_duplicates('f')[name]
   C=((tr[name]-c.mean())/c.std()).values
   ix=ids(tr);K0=K[np.ix_(ix,ix)];S=(ix[:,None]==ix[None,:]).astype(float)
   V=np.array([Q@k@Q.T for k in [K0*np.outer(C,C),S*np.outer(C,C),np.eye(len(tr))]])
   A=Q@(X*C[:,None])
   change=(b.loc[b.f==g,name].iloc[0]-b.loc[b.f==f,name].iloc[0])/c.std()
   for model,idx in [('control',[0,2]),('full',[0,1,2]),('acoustic_mass',[1,2])]:
    assert np.linalg.matrix_rank(A[:,idx])==len(idx)
    beta=reml(y,A[:,idx],np.zeros_like(V[0]),V)[0]
    for p,o,obs,t,common in D:
     pred=t[:,idx]@beta*change
     for key,valid in [('all',np.ones(len(obs),bool)),('omit_pair',~common)]:
      if not valid.any():continue
      ok=valid&(abs(obs)>1e-10)
      hit=np.where(abs(pred)<1e-10,.5,pred*obs>0)
      rows.append([case,name,model,f,g,p,o,key,valid.sum(),abs(obs[valid]).mean(),abs(obs[valid]-pred[valid]).mean(),hit[ok].mean() if ok.any() else np.nan])
 print(case,flush=True)
a=pd.DataFrame(rows,columns='case feature model f g p1 p2 score n baseline error direction'.split())
s=a.groupby(['case','feature','score','f','g','model'])[['baseline','error','direction']].mean().reset_index()
out=[]
for k,v in s.groupby(['case','feature','score']):
 e=v.pivot(index=['f','g'],columns='model',values='error')
 diff=e.control-e.full
 loo=[diff[[i!=x and j!=x for i,j in e.index]].mean() for x in set(v.f)|set(v.g)]
 out.append([*k,len(e),v.baseline.mean(),e.control.mean(),e.full.mean(),e.acoustic_mass.mean(),v[v.model=='full'].direction.mean(),diff.mean(),(diff>0).sum(),min(loo),max(loo)])
r=pd.DataFrame(out,columns='case feature score edges zero_change control full acoustic_mass direction gain wins min_gain max_gain'.split())
r.to_csv('holdouts.csv',index=False)
s.query("case=='main' and score=='all'").to_csv('edges_structure.csv',index=False)
print(r.query('case=="main" and score=="all"').round(4).to_string(index=False))

