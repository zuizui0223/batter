import pandas as pd,numpy as np
from scipy.stats import t,false_discovery_control
p='../forest_wing_segments_v2/'
d=pd.read_csv(p+'community.csv').query('not rank_only')
x=pd.read_csv('audit.csv',index_col=0)
tr=np.load(p+'subset.npz');trees=tr['C']
out=[];counts=[];members=[]
def panel(group,method):
 u=x.copy()
 if group=='broad':u.plant_share=u.plant_share.fillna(d.groupby('bat').diet_plant_pct.first())
 if group=='alternate':
  for i in ['low','long']:u['voice_'+i]=u['alternate_'+i].fillna(u['voice_'+i])
 if group=='strict':u=u.drop('trinycteris_nicefori platyrrhinus_helleri gardnerycteris_crenulata hsunycteris_thomasi molossus_rufus dermanura_cinerea myotis_nigricans sturnira_lilium uroderma_bilobatum micronycteris_megalotis mesophylla_macconnelli lampronycteris_brachyotis carollia_castanea lophostoma_silvicola'.split(),errors='ignore')
 if group not in ['total','broad']:u=u[u.source!='total']
 u=u.dropna(subset='voice_low voice_long mass FA ratio dry plant_share'.split())
 w=d[d.bat.isin(u.index)].copy()
 if method!='pooled':w=w[w.method==method]
 g=['method','forest'];w=w[w.groupby(g).bat.transform('size')>=2].copy()
 w['upper']=w.upper_share-w.groupby(g).upper_share.transform('mean')
 a=w.groupby(['bat','method']).upper.mean().reset_index()
 a['rec']=(a.method=='acoustic').astype(float)
 u=u.join(a.groupby('bat')[['rec','upper']].mean(),how='inner')
 counts.append([group,method,len(u),len(w),w.forest.nunique(),u.family.nunique(),u.plant_share.nunique()])
 members.append(u.assign(group=group,method=method))
 return u
def score(u,group,method,design,lam):
 n=len(u);idx=pd.Index(tr['keys']).get_indexer(u.index);assert min(idx)>=0
 Y=['dry','plant_share','upper']
 if n<12:return
 if u.plant_share.nunique()<2:Y.remove('plant_share')
 cats=['source','realm']+(['family'] if group=='families' else [])
 X=np.column_stack([np.ones(n),u[['mass','FA','rec']],pd.get_dummies(u[cats],drop_first=True,dtype=float)])
 from scipy.linalg import qr
 _,_,ix=qr(X,pivoting=True,mode='economic');X=X[:,ix[:np.linalg.matrix_rank(X)]]
 A=u[['voice_low','voice_long'] if design=='pair' else ['voice_low']].values
 B=u[['MC','PH'] if design=='pair' else ['ratio']].values
 k=X.shape[1]+2*A.shape[1]
 if n-k<5:return
 y=u[Y].values
 C=trees[:,idx][:,:,idx];C=C/C[:,0,0][:,None,None]
 W=np.linalg.inv((1-lam)*np.eye(n)+lam*C)
 # Precision after dropping each species by Schur complement
 def rss(F):
  WF=W@F;P=W-WF@np.linalg.inv(F.T@WF)@WF.transpose(0,2,1)
  e=P@y;r=(y*e).sum(1)
  den=np.diagonal(P,axis1=1,axis2=2)[:,:,None]
  return np.concatenate([r[:,None,:],r[:,None,:]-np.divide(e**2,den,out=np.zeros_like(e),where=den>1e-9)],axis=1)
 r=rss(X);ra=rss(np.c_[X,A]);rb=rss(np.c_[X,B]);rf=rss(np.c_[X,A,B])
 va=(rb-rf)/r;vb=(ra-rf)/r
 delta=np.median(vb-va,axis=0)
 se=delta[1:].std(axis=0,ddof=0)*np.sqrt(n-1)
 for i,yname in enumerate(Y):
  v=(vb-va)[:,0,i]
  out.append([group,method,design,lam,n,k,yname,np.median(va[:,0,i]),np.median(vb[:,0,i]),delta[0,i],v.min(),v.max(),se[i],2*t.sf(abs(delta[0,i]/se[i]),n-1),delta[1:,i].min(),delta[1:,i].max()])
for g in ['core','total','broad','alternate','strict','families']:
 for m in (['pooled','capture','acoustic'] if g in ['core','total','broad'] else ['pooled']):
  u=panel(g,m)
  for design in (['one'] if g in ['total','broad'] else ['pair','one']):
   for l in ([.5,0,.95] if g in ['core','total'] else [.5]):score(u,g,m,design,l)
pd.concat(members).to_csv('members.csv')
pd.DataFrame(counts,columns='group method n records forests families diet_values'.split()).to_csv('counts.csv',index=False)
f=pd.DataFrame(out,columns='group method design lambda n k axis sound wing difference treeMin treeMax jackSE p looMin looMax'.split())
ok=(f.group=='core')&(f.method=='pooled')&(f.design=='pair')&(f['lambda']==.5)
f.loc[ok,'q']=false_discovery_control(f.loc[ok,'p'])
f.to_csv('effects.csv',index=False)
print(f[ok].round(4))
