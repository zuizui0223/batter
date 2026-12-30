import pandas as pd,numpy as np
from scipy.stats import t,false_discovery_control
tr=np.load('subset.npz')
cols='MC3 PP3 PD3 MC5 PP5 PD5'.split()
raw=pd.read_csv('linked.csv',index_col=0)
out=[]
cache={};C_all=tr["C"]
def fit(u,y,mod,xs):
 d=u.dropna(subset=[y]+xs);n=len(d)
 if n<len(xs)+4:return
 idx=pd.Index(tr['keys']).get_indexer(d.index)
 assert min(idx)>=0 and d.index.is_unique
 W=d[xs+[y]].values;W=(W-W.mean(0))/W.std(0)
 X=np.c_[np.ones(n),W[:,:-1]];k=X.shape[1];Y=W[:,-1]
 for j,C in enumerate(C_all):
  ck=(tuple(idx),j)
  if ck not in cache:cache[ck]=np.linalg.eigh(C[np.ix_(idx,idx)]/C[0,0])
  e,V=cache[ck]
  v=1+np.linspace(0,1,21)[:,None]*(e-1)
  U=V.T@X;h=V.T@Y
  inv=np.linalg.inv(U.T@(U[None,:,:]/v[:,:,None]))
  b=(inv@((h/v)@U)[:,:,None])[:,:,0]
  rss=(((h-b@U.T)**2)/v).sum(1)
  l=np.argmin(n*np.log(rss/n)+np.log(v).sum(1))
  se=np.sqrt(np.diag(inv[l])*rss[l]/(n-k))
  for i,key in enumerate(xs,1):
   out.append([y,mod,n,j,key,b[l,i],2*t.sf(abs(b[l,i]/se[i]),n-k)])
for variant in ['primary','mxfirst','ctonly','mxonly','no_voice','no_mol','strict_subset']:
 r=raw[(raw[cols]>0).all(axis=1)].copy()
 if variant=='mxfirst':r=r.iloc[::-1]
 if variant in ['ctonly','mxonly']:r=r[r.source==variant[:2].upper()]
 if variant=='no_mol':r=r[r.family!='Molossidae']
 z=r[~r.index.duplicated()].copy()
 z['MX']=(z.source=='MX').astype(float)
 z['ratio']=np.log(z[cols[:3]].sum(axis=1)/z[cols[3:]].sum(axis=1))
 z[cols+['FA']]=np.log(z[cols+['FA']])
 for x in ['MC','PP','PD']:z[x]=z[x+'3']-z[x+'5']
 if variant=='primary':
  z.to_csv('panel.csv')
  v=z.dropna(subset=['capture']);print(v.shape)
 for y in ['aspect','loading','capture']:
  u=z.dropna(subset=[y,'FA','mass']+([] if variant=='no_voice' else ['voice_low']))
  if variant=='strict_subset':u=u.dropna(subset=['capture','aspect','loading'])
  ctrl=['mass','FA']+([] if variant=='no_voice' else ['voice_low'])+(['MX'] if u.MX.nunique()>1 else [])
  for x in cols+['MC','PP','PD','ratio']:
   fit(u,y,variant,[*ctrl,x])
  if variant=='primary':
   for i in range(3):fit(u,y,'joint',ctrl+[cols[i],cols[i+3]])
   fit(u,y,'ratios',ctrl+['MC','PP','PD'])
   if y=='capture':
    for key in u.index:
     for x in cols+['MC','PP','PD','ratio']:
      w=u.drop(key);fit(w,y,'omit_'+key,[c for c in ctrl if w[c].nunique()>1]+[x])
f=pd.DataFrame(out,columns='axis model n tree term b p'.split())
f=f[f.term.isin(cols+['MC','PP','PD','ratio'])]
f.to_csv('fits.csv.gz',index=False)
a=f.groupby(['axis','model','n','term']).agg(b=('b','median'),p=('p','median'),min_b=('b','min'),max_b=('b','max')).reset_index()
for terms in [cols,['MC','PP','PD'],['ratio']]:
 ok=(a.model=='primary')&a.term.isin(terms)
 a.loc[ok,'q']=false_discovery_control(a.loc[ok,'p'])
a.to_csv('effects.csv',index=False)
print(a.query('model=="primary"').round(4).to_string(index=False))
