"""Paired-forest transfer of signed interspecific changes in upper share."""
from acoustic import *
rows=[];excluded=[]
for case in ['density','adjusted']:
 a=panel(metrics())
 if case=='family':a=a[a.family=='Phyllostomidae']
 if case=='n10':a=a[a.total>=10]
 a=filter_d(a,False)
 for f,g in itertools.combinations(sorted(a.f.unique()),2):
  keep=a.f.isin([f,g]);b=a[keep].copy();tr=filter_d(a[~keep],True)
  if len(set(b[b.f==f].key)&set(b[b.f==g].key))<2:continue
  tr['pc']=pca(tr,tr)[0][:,0];b['pc']=pca(tr,b)[0][:,0]
  fields=['digit','log_mass']+calls+['pc']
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
  ix=ids(tr);K0=K[np.ix_(ix,ix)];S=(ix[:,None]==ix[None,:]).astype(float)
  e=envs if case=='adjusted' else envs[:1]
  lookup=metrics(train=tr.f.unique()).set_index('f')
  for k in e:
   tr[k]=tr.f.map(lookup[k])
   b[k]=b.f.map(lookup[k])
  z=tr.drop_duplicates('f')[e]
  C=((tr[e]-z.mean())/z.std()).values
  delta=(b.drop_duplicates('f').set_index('f').loc[g,e].values.astype(float)-b.drop_duplicates('f').set_index('f').loc[f,e].values.astype(float))/z.std().values
  change=delta
  R=C@C.T/len(e)
  V=np.array([Q@k@Q.T for k in [K0*R,S*R,np.eye(len(tr))]])
  A=Q@np.hstack([X*c[:,None] for c in C.T])
  for model in ['pc']+calls+['joint','control']+['omit_'+k for k in calls]:
   idx=indices(fields,model if model in calls+['pc'] else 'joint',len(e))
   if model=='control':idx=[j for j in idx if j%6<2]
   if model.startswith('omit_'):idx=[j for j in idx if j!=fields.index(model[5:])]
   if len(y)<=len(idx) or np.linalg.matrix_rank(A[:,idx])<len(idx):
    excluded.append([case,f,g,model,len(y),np.linalg.matrix_rank(A[:,idx])])
    continue
   beta=reml(y,A[:,idx],np.zeros_like(V[0]),V)[0]
   for p,o,obs,T,common in D:
    pred=np.hstack([T*c for c in change])[:,idx]@beta
    for key,valid in [('all',np.ones(len(obs),bool)),('omit_pair',~common)]:
     if not valid.any():continue
     ok=valid&(abs(obs)>1e-10)
     hit=np.where(abs(pred)<1e-10,.5,pred*obs>0)
     rows.append([case,model,f,g,p,o,key,valid.sum(),abs(obs[valid]).mean(),abs(obs[valid]-pred[valid]).mean(),hit[ok].mean() if ok.any() else np.nan])
 print(case,flush=True)
pd.DataFrame(excluded,columns='case f g model dimension rank'.split()).to_csv('acoustic_excluded.csv',index=False)
a=pd.DataFrame(rows,columns='case model f g p1 p2 score n baseline error direction'.split())
s=a.groupby(['case','score','f','g','model'])[['baseline','error','direction']].mean().reset_index()
s.to_csv('acoustic_edges.csv',index=False)
out=[]
for k,v in s.groupby(['case','score','model']):
 diff=v.baseline-v.error
 loo=[diff[(v.f!=x)&(v.g!=x)].mean() for x in set(v.f)|set(v.g)]
 out.append([*k,len(v),v.baseline.mean(),v.error.mean(),v.direction.mean(),diff.mean(),(diff>0).sum(),min(loo),max(loo)])
r=pd.DataFrame(out,columns='case score model edges zero_change mae direction gain wins min_gain max_gain'.split())
r.to_csv('acoustic_prediction.csv',index=False)
print(r.query('score=="all"').round(4).to_string(index=False))
pairs=[]
for case,v in s[s.score=='all'].groupby('case'):
 w=v.pivot(index=['f','g'],columns='model',values='error')
 for k in calls:
  g=(w['omit_'+k]-w.joint).dropna()
  pairs.append([case,k,len(g),g.mean(),(g>0).sum()])
pd.DataFrame(pairs,columns=['case','trait','n','gain_adding','wins']).to_csv('acoustic_gain.csv',index=False)
