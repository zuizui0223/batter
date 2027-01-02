import sys
sys.path.insert(0,'../joint')
from traits import *
from scipy.stats import t
def make(h):
 out=[]
 if 'forest' not in h:h=h.assign(forest=h.cluster)
 for (f,site,m,guild),v in h.dropna(subset=['foraging_group']).groupby(['cluster','forest','method','foraging_group']):
  if guild=='unclassified':continue
  for a,c in combinations(v.sort_values('bat').itertuples(),2):
   out.append([f,site+'|'+m,m,guild,a.bat,c.bat,abs(a.upper_share-c.upper_share),a.upper_share,c.upper_share])
 return pd.DataFrame(out,columns='forest panel method guild a b gap ya yb'.split())
def add(d):
 d=d.copy()
 d['block']=d.panel.astype(str)+'|'+d.guild
 i=ids.get_indexer(d.a);j=ids.get_indexer(d.b)
 assert (i!=j).all()
 assert min(i.min(),j.min())>=0
 x,w,m,f=(z[['long_call','ratio','mass','lower_call']].values[i]-z[['long_call','ratio','mass','lower_call']].values[j]).T
 d['opp']=(x*w < -1e-12).astype(float)
 d['balance']=-2*x*w/np.maximum(x*x+w*w,1.e-12)
 d['untied']=abs(x*w)>1e-12
 d['dx']=abs(x);d['dw']=abs(w);d['size']=abs(m);d['freq']=abs(f);d['kin']=K[i,j]
 d['pair']=d.a+'|'+d.b
 return d
D=add(pd.read_csv('comp_pairs.csv'))
assert np.array_equal(D.opposed,D.opp)
allraw=add(make(raw.join(db.foraging_group,on='bat')))
gedi=pd.read_csv('../echo/bats.csv').rename(columns={'forest':'cluster','guild':'foraging_group'})
gd=add(make(gedi))
def fit(d,key,curved=False):
 d=d[d.untied].copy()
 d=d[d.groupby('block')[key].transform('nunique')>1]
 if len(d)<10:return
 w=np.sqrt(1/d.groupby('panel').a.transform('size')/d.groupby('forest').panel.transform('nunique')).values
 x=d[['dx','dw','size','freq','kin']].values
 if curved:x=np.c_[x,x[:,:2]**2,x[:,0]*x[:,1]]
 X=np.c_[d[key],x,pd.get_dummies(d.block,dtype=float)]*w[:,None]
 l=np.linalg.pinv(X)[0]
 if not np.allclose(l@X,np.eye(1,X.shape[1])[0]):return
 return l@(d.gap*w)*100,d
out=[];omit=[]
for lab,h in [('pool',D),('capture',D[D.method=='capture']),('acoustic',D[D.method=='acoustic']),('fruit',D[D.guild=='fruit']),('insect',D[D.guild.isin(['aerial','animal_glean'])]),('no_boundary',D[(D.ya>0)&(D.ya<1)&(D.yb>0)&(D.yb<1)]),('curved',D),('all_records',allraw),('gedi',gd)]:
 for k in ['opp','balance']:
  res=fit(h,k,lab=='curved')
  if res is None:continue
  est,u=res
  if u.forest.nunique()<4:continue
  jack=[]
  for f in sorted(u.forest.unique()):
   v=fit(u[u.forest!=f],k,lab=='curved')
   if v is None:break
   jack.append(v[0]);omit.append([lab,k,'forest',f,v[0]])
  if len(jack)!=u.forest.nunique():continue
  if lab=='pool':
   for sp in sorted(set(u.a)|set(u.b)):
    omit.append([lab,k,'species',sp,fit(u[(u.a!=sp)&(u.b!=sp)],k)[0]])
  df=len(jack)-1;se=np.std(jack)*np.sqrt(df);half=t.ppf(.975,df)*se
  out.append([lab,k,len(jack),len(u),u.pair.nunique(),len(set(u.a)|set(u.b)),est,est-half,est+half,2*t.sf(abs(est)/se,df)])
o=pd.DataFrame(out,columns='subset predictor forests records pairs species beta_pp lo hi p_two'.split())
o.to_csv('comp_adjust.csv',index=False)
pd.DataFrame(omit,columns='subset predictor unit omitted beta_pp'.split()).to_csv('comp_omit.csv',index=False)
print(o.round(3).to_string(index=False))
print(D.groupby('opp').gap.agg(['mean','size']))
