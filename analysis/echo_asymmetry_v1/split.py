import sys
sys.path.insert(0,'../echo_plasticity_v1')
from plastic import *
os.environ['REGION']='1'
def data(v):
 v=v.reset_index(drop=True)
 h=makepairs(v)
 h['pair']=h.bat1+'|'+h.bat2+'|'+h.method
 for s in 'AB':
  for i in '12':
   for m in ['upper_share','n']:h[m+i+s]=v[m].values[h['index'+i+s]]
  h['op'+s]=v.op.values[h['index1'+s]]
 h['guild']=v.guild.values[h.index1A]
 h['stable']=(h.gapA*h.gapB>0)
 # use co-surveys outside both focal forests, including those without GEDI
 lookup=c.pivot(index='id',columns='forest',values='upper_share')
 ref=lookup.loc[h.bat1+'|'+h.method].values-lookup.loc[h.bat2+'|'+h.method].values
 for s in 'AB':ref[np.arange(len(h)),lookup.columns.get_indexer(h['forest'+s])]=np.nan
 h['others']=np.isfinite(ref).sum(1)
 h['rank']=np.sign(np.round(np.nansum(ref,1),12))
 h['direction']=np.sign(h.opB-h.opA)
 return h
def ends(h,how):
 a,b=h.upper_share1A.values,h.upper_share2A.values
 c1,d=h.upper_share1B.values,h.upper_share2B.values
 if how=='external':
  k=h['rank'].values>0
  return np.where(k,d-b,c1-a),np.where(k,a-c1,b-d)
 return np.minimum(c1,d)-np.minimum(a,b),np.maximum(a,b)-np.maximum(c1,d)
def weights(h):
 w=1/h.groupby('pair').pair.transform('size').values
 return w/w.sum()
rows=[]
def calc(v,label,perm=0,omit='',metric='op'):
 v=v.reset_index(drop=True)
 h=data(v)
 f,ix=permutations(v,perm)
 for how in ['all','stable','external','reversed']:
  m={'all':np.ones(len(h),bool),'stable':h.stable,'external':h['rank'].ne(0),'reversed':h.gapA*h.gapB<0}[how]
  j=h[m].copy()
  if len(j)<2:continue
  w=weights(j)
  lo,up=ends(j,how)
  Y=np.c_[lo,up,lo+up,lo-up]
  x=f[metric].values
  X=x[ix[:,f.index.get_indexer(j.forestB)]]-x[ix[:,f.index.get_indexer(j.forestA)]]
  den=(X*X)@w
  slopes=X@(w[:,None]*Y)/np.maximum(den[:,None],1e-12)
  obs=(w*np.sign(X[0]))@Y
  pp=(abs(slopes)>=abs(slopes[0])-1e-10).mean(0) if perm else [np.nan]*4
  if label=='main':
   j['lower_up']=lo*np.sign(X[0]);j['upper_down']=up*np.sign(X[0])
   j['compression']=j.lower_up+j.upper_down
   j[['forestA','forestB','bat1','bat2','method','guild','opA','opB','gapA','gapB','others','rank','lower_up','upper_down','compression']].to_csv(how+'.csv',index=False)
  for q,key in enumerate(['lower_up','upper_down','compression','asymmetry']):
   rows.append([label,omit,how,key,len(set(j.forestA)|set(j.forestB)),len(set(j.bat1)|set(j.bat2)),j.pair.nunique(),len(j),obs[q],slopes[0,q],pp[q]])
def save():pd.DataFrame(rows,columns='label omit set outcome forests species pairs comparisons mean per_m p'.split()).to_csv('split.csv',index=False)
if __name__=='__main__':
 v=panel();calc(v,'main',4999);save()
 for mode in ['fruit','insects','nonEU','bones','capture','acoustic','three']:calc(panel(mode=mode),mode,999)
 for cut in [6,10,20]:calc(panel(cut=cut),'n'+str(cut),999)
 for l in ['ten','fifteen','near','wide','overlap','days','hq']:calc(panel(l),l,999)
 calc(v,'sparse',999,metric='sparse')
 calc(repeated(c.dropna(subset=['guild']).merge(e.query('label=="main"'),on='forest')),'unfiltered',999)
 for i in v.forest.unique():calc(panel(omit=i),'drop',omit=i)
 for i in v.bat.unique():calc(v[v.bat!=i],'species',omit=i)
 save()
