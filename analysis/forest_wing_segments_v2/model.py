import pandas as pd,numpy as np
from scipy.stats import t,false_discovery_control
tr=np.load('subset.npz')
cols='MC3 PP3 PD3 MC5 PP5 PD5'.split()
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
z=pd.read_csv('traits.csv',index_col=0).drop(columns='FA')
d=pd.read_csv('community.csv').query('not rank_only')
r=pd.read_csv('available.csv',index_col=0)
old=pd.read_csv('capture.csv')
def panel(method,mod):
 b=r.iloc[::-1] if mod=='Hfirst' else r
 b=b[~b.index.duplicated()].join(z).dropna(subset=['FA','mass','voice_low'])
 if mod=='historic':b=b[b.source=='H']
 if mod=='strict':b=b.drop('trinycteris_nicefori platyrrhinus_helleri gardnerycteris_crenulata hsunycteris_thomasi molossus_rufus dermanura_cinerea myotis_nigricans sturnira_lilium uroderma_bilobatum micronycteris_megalotis'.split(),errors='ignore')
 if mod=='noMol':b=b[b.family!='Molossidae']
 if mod=='phyllo':b=b[b.family=='Phyllostomidae']
 if mod=='repeat':b=b[b.n.isna()|(b.n>=2)]
 if mod=='duration':b=b.dropna(subset=['voice_long'])
 if mod=='legacy':w=old[old.bat.isin(b.index)].copy()
 else:
  w=d[d.method==method].copy()
  if mod.startswith('dropF_'):w=w[w.forest!=mod[6:]]
  if mod!='community':w=w[w.bat.isin(b.index)]
  w=w[w.groupby('forest').bat.transform('size')>=2].copy()
  w['upper']=w.upper_share-w.groupby('forest').upper_share.transform('mean')
  w=w[w.bat.isin(b.index)]
 b=b.join(w.groupby('bat').upper.mean(),how='inner')
 b['ratio']=np.log(b[cols[:3]].sum(axis=1)/b[cols[3:]].sum(axis=1))
 b[cols+['FA']]=np.log(b[cols+['FA']])
 for k in ['MC','PP','PD']:b[k]=b[k+'3']-b[k+'5']
 for k in ['H','MX']:b[k]=(b.source==k).astype(float)
 return b,w
terms=cols+['MC','PP','PD','ratio']
def run(b,method,mod):
 if len(b)<10:return
 ctrl=['mass','FA','voice_low']+[k for k in ['H','MX'] if b[k].nunique()>1]
 if mod=='duration':ctrl+=['voice_long']
 b=b.copy();b[method]=b.upper
 for k in terms:fit(b,method,mod,ctrl+[k])
 if mod in ['main','legacy','community','Hfirst','strict','noMol','historic','phyllo']:
  for j in range(3):fit(b,method,mod+'_joint',ctrl+[cols[j],cols[j+3]])
  fit(b,method,mod+'_parts',ctrl+['MC','PP','PD'])
for method in ['capture','acoustic']:
 b,w=panel(method,'main');b.to_csv(method+'_panel.csv');w.to_csv(method+'_matched.csv',index=False)
 print(method,len(b),len(w),w.forest.nunique(),b.source.value_counts().to_dict(),flush=True)
 for mod in ['main','community','strict','noMol','Hfirst','historic','phyllo','duration','repeat']+(['legacy'] if method=='capture' else []):
  run(panel(method,mod)[0],method,mod)
 for key in b.index:run(b.drop(key),method,'dropS_'+key)
 for f in w.forest.unique():run(panel(method,'dropF_'+f)[0],method,'dropF_'+f)
f=pd.DataFrame(out,columns='axis model n tree term b p'.split())
f=f[f.term.isin(terms)]
f.to_csv('fits.csv.gz',index=False)
a=f.groupby(['axis','model','n','term']).agg(b=('b','median'),p=('p','median'),lo=('b','min'),hi=('b','max')).reset_index()
for mod,variables in [('main',cols),('main',['MC','PP','PD']),('main',['ratio']),('main_joint',cols),('main_parts',['MC','PP','PD'])]:
 ok=a.model.eq(mod)&a.term.isin(variables)
 a.loc[ok,'q']=false_discovery_control(a.loc[ok,'p'])
a.to_csv('effects.csv',index=False)
print(a[a.model.str.startswith('main')].round(4).to_string(index=False))
