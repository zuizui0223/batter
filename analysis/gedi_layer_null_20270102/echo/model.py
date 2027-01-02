import numpy as np,pandas as pd
from itertools import combinations
from scipy.stats import t
b=pd.read_csv('bats.csv').dropna(subset=['guild'])
P=pd.read_csv('phy.csv',index_col=0)
E=pd.read_csv('profiles.csv').set_index('forest')
assert E.shots.sum()==15588
rows=[]
for (f,m,g),h in b.groupby(['forest','method','guild']):
 for a,c in combinations(h.sort_values('bat').itertuples(),2):
  rows.append([f,m,g,a.bat,c.bat,a.upper_share-c.upper_share,a.overlap-c.overlap,np.log(a.overlap/c.overlap),a.ratio-c.ratio,a.mass-c.mass,a.voice_low-c.voice_low,P.loc[a.bat,c.bat]])
d=pd.DataFrame(rows,columns='f m g a b y echo log wing mass freq kin'.split())
d['pair']=d.m+'|'+d.a+'|'+d.b
d['block']=d.f+'|'+d.m+'|'+d.g
d['panel']=d.f+'|'+d.m
print(len(d),d.pair.nunique(),len(set(d.a)|set(d.b)),d.f.nunique(),d.panel.nunique())
print(d.groupby('m').agg({'f':'nunique','pair':['size','nunique']}))
metrics=['density','run5','open5','order5','run10','run15','order10','order15','wd_density','wd_run5','wd_order5','wd_run10','wd_run15']
out=[];leave=[]
def eligible(h,rep):
 while True:
  n=len(h)
  if rep:h=h[h.groupby('pair').f.transform('nunique')>=2]
  h=h[h.groupby('block').pair.transform('size')>1]
  if len(h)==n:return h
def fit(h,k,mode,key,rep):
 h=eligible(h,rep)
 if h.f.nunique()<4:return None
 x=h[[key,'wing','mass','freq','kin']].abs().values
 z=E.loc[h.f,k].values
 y=h.y.abs().values
 W=np.sqrt(1/h.groupby('panel').a.transform('size')/h.groupby('f').m.transform('nunique')).values
 D=pd.get_dummies(h.block,dtype=float).values
 if mode=='exposure':
  y=y*abs(z);X=np.c_[x,D]
 elif mode=='modulation':
  s=abs(E[k]);v=(abs(z)-s.mean())/s.std()
  X=np.c_[x*v[:,None],x,D]
  if rep:X=np.c_[X,pd.get_dummies(h.pair,dtype=float)]
 X=X*W[:,None];y=y*W
 L=np.linalg.pinv(X)[0]
 if not np.allclose(L@X,np.eye(1,X.shape[1])[0],atol=1e-6):return None
 return L@y,h.f.nunique(),h.pair.nunique(),len(h),len(set(h.a)|set(h.b))
if __name__=='__main__':
 for name,h,key,rep in [('main',d,'echo',False),('log',d,'log',False),('trim',d[d.echo.abs()<=1],'echo',False),('capture',d[d.m=='capture'],'echo',False),('acoustic',d[d.m=='acoustic'],'echo',False),('repeat',d,'echo',True)]:
  h=eligible(h,rep)
  for k in metrics if name=='main' else metrics[:2]:
   for mode in (['modulation'] if rep else ['exposure','modulation']):
    fit0=fit(h,k,mode,key,rep)
    if fit0 is None:continue
    est,nf,npair,n,ns=fit0
    fs=sorted(h.f.unique())
    vals=[]
    for f in fs:
     a=fit(h[h.f!=f],k,mode,key,rep)
     if a is not None:
      vals.append(a[0]);leave.append([name,k,mode,f,a[0]])
    se=np.std(vals)*np.sqrt(len(vals)-1)
    half=se*t.ppf(.975,len(vals)-1)
    out.append([name,k,mode,nf,npair,n,ns,est,est-half,est+half,2*t.sf(abs(est/se),len(vals)-1),min(vals),max(vals),len(vals)])
 o=pd.DataFrame(out,columns='model metric test forests pair_methods records species beta lo hi p omit_min omit_max n_omit'.split())
 o.to_csv('models.csv',index=False)
 pd.DataFrame(leave,columns='model metric test forest beta'.split()).to_csv('omit.csv',index=False)
 print(o[o.metric.isin(metrics[:4])].round(5).to_string(index=False))
