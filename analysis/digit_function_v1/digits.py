import numpy as np,pandas as pd
from scipy.stats import t,false_discovery_control
tr=np.load('../environmental_ou_v1/trees.npz')
a=pd.read_csv('bones.csv',index_col=0)
z=pd.read_csv('../environmental_ou_v1/panel.csv',index_col=0).loc[tr['keys']].join(a[['digit3_mm','digit5_mm','forearm_mm','digit_basis']])
z=z.join(pd.read_csv('../prey_sonar_v1/species.csv',index_col=0)[['stems']])
z['III']=np.log(z.digit3_mm);z['V']=np.log(z.digit5_mm);z['FA']=np.log(z.forearm_mm)
z['ratio']=z.III-z.V;z['meanlog']=(z.III+z.V)/2
z['interaction']=(z.ratio-z.ratio.mean())*(z.voice_low-z.voice_low.mean())
z=z[z.ratio.notna()].copy();z.to_csv('panel.csv')
out=[]
def fit(u,y,mod,xs):
 d=u.dropna(subset=[y]+xs);n=len(d)
 if n<len(xs)+7:return
 idx=pd.Index(tr['keys']).get_indexer(d.index)
 W=d[xs+[y]].values;W=(W-W.mean(0))/W.std(0)
 X=np.c_[np.ones(n),W[:,:-1]];k=X.shape[1];Y=W[:,-1]
 for j,C in enumerate(tr['C']):
  e,V=np.linalg.eigh(C[np.ix_(idx,idx)]/C[0,0])
  v=1+np.linspace(0,1,21)[:,None]*(e-1)
  U=V.T@X;h=V.T@Y
  inv=np.linalg.inv(U.T@(U[None,:,:]/v[:,:,None]))
  b=(inv@((h/v)@U)[:,:,None])[:,:,0]
  rss=(((h-b@U.T)**2)/v).sum(1)
  l=np.argmin(n*np.log(rss/n)+np.log(v).sum(1))
  se=np.sqrt(np.diag(inv[l])*rss[l]/(n-k))
  for i,key in enumerate(xs,1):
   out.append([y,mod,n,j,key,b[l,i],2*t.sf(abs(b[l,i]/se[i]),n-k)])
for y in ['capture','acoustic','food_height','above','aspect','loading','rain','stems','moths','flies','beetles']:
 for name,xs in [('ratio',['mass','FA','ratio']),('joint',['mass','FA','III','V']),('shape',['mass','FA','meanlog','ratio']),('sonar',['mass','FA','ratio','voice_low']),('both',['mass','FA','III','V','voice_low']),('synergy',['mass','FA','ratio','voice_low','interaction']),('full',['mass','FA','ratio','voice_low','aspect','loading'])]:
  if y in xs:continue
  fit(z,y,name,xs)
f=pd.DataFrame(out,columns='axis model n tree term b p'.split())
f.to_csv('trees.csv.gz',index=False)
a=f.groupby(['axis','model','n','term']).agg(b=('b','median'),p=('p','median'),min_b=('b','min'),max_b=('b','max')).reset_index()
for mod,terms in [('ratio',['ratio']),('joint',['III','V']),('sonar',['ratio','voice_low']),('synergy',['interaction'])]:
 ok=(a.model==mod)&a.term.isin(terms)
 a.loc[ok,'q']=false_discovery_control(a.loc[ok,'p'])
a.to_csv('effects.csv',index=False)
print(a.query('model=="ratio" and term=="ratio" or (model=="joint" and term in ["III","V"] and axis in ["capture","food_height","aspect"])').round(4).to_string(index=False))
