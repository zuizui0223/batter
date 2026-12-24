from test import *
shots=pd.read_csv('shots.csv.gz').merge(pd.read_csv('troughs.csv.gz'),on=['f','shot_number'],validate='one_to_one')
assert len(shots)==18453
def metrics(kind='main',train=None):
 s=shots.copy()
 s['w']=1/s.groupby(['f','block']).d30.transform('size') if kind=='block' else 1.
 s['w']/=s.groupby('f').w.transform('sum')
 s['inc']=(s.gap7>0).astype(float)
 cols=['d30','gap7','gap6','inc']
 raw=s[cols].mul(s.w,axis=0).groupby(s.f).sum()
 raw['depth']=raw.gap7/raw.inc
 for k,prefix,edges in [('d30','D',[-1,0,.005,.01,.02,.03,.04,.05,.06,.07,.08,.09,.1,.12,.15,2]),('gap7','G',[-1,0,.01,.025,.05,.1,.15,.2,2])]:
  if kind=='coarse':edges=[-1,0,.01,.03,.06,.1,2] if prefix=='D' else [-1,0,.05,.1,2]
  grp=pd.cut(s[k],edges,labels=False)
  mass=s.w.groupby([s.f,grp]).sum().unstack()
  assert mass.min().min()>0 and not mass.isna().any().any()
  if train is not None:mass=mass.loc[train]
  ref=mass.min() if kind=='overlap' else mass.mean()
  ref/=ref.sum()
  w=s.w*grp.map(ref)/s.w.groupby([s.f,grp]).transform('sum')
  if kind=='calibrated':
   from scipy.optimize import brentq
   from scipy.special import softmax
   for j in ref.index[1:]:
    h=s.loc[grp==j].groupby('f')[k]
    l=h.min().max();u=h.max().min()
    assert u>l
    target=np.clip(h.mean().mean(),l+.05*(u-l),u-.05*(u-l))
    for f,v in h:
     z=(v.values-target)/(u-l)
     rate=brentq(lambda r:softmax(r*z)@z,-1e4,1e4)
     w.loc[v.index]=ref[j]*softmax(rate*z)
   assert (w*s[k]).groupby(s.f).sum().std()<1e-10
  assert np.allclose(w.groupby([s.f,grp]).sum().unstack(),ref.values)
  val=s[cols].mul(w,axis=0).groupby(s.f).sum()
  raw[prefix+'_ess']=1/(w*w).groupby(s.f).sum()
  raw=raw.join(val.add_prefix(prefix+'_'))
 raw['D_depth']=raw.D_gap7/raw.D_inc
 return raw.reset_index()
def panel(e):
 return d.merge(e,on='f',validate='many_to_one')
if __name__=='__main__':
 rows=[];loo=[];frames=[]
 terms=[['G_d30'],['D_gap7'],['G_d30','D_gap7'],['d30','D_gap7'],['G_d30','gap7'],['G_d30','D_gap6'],['G_d30','D_inc'],['G_d30','D_depth'],['D_inc','D_depth']]
 for kind in ['main','overlap','coarse','block','calibrated']:
  e=metrics(kind);frames.append(e.assign(scenario=kind))
  a=panel(e)
  for pair in terms:
   for case in (['main','family','AR','effort','forcedK','n10','no_common'] if kind=='main' else ['main']):
    for row in estimate_pair(a,pair,case):rows.append([kind,case,*row])
   if kind=='main' and len(pair)==2 and pair in terms[2:5]:
    for field in ['f','key']:
     for key in filter_d(a,True)[field].unique():
      for row in estimate_pair(a[a[field]!=key],pair):loo.append([field,key,*row])
 labels='model field rows taxa forests beta se lo hi nominal first_variance'.split()
 pd.concat(frames).to_csv('balanced_profiles.csv',index=False)
 r=pd.DataFrame(rows,columns=['scenario','case']+labels)
 r.to_csv('balanced_models.csv',index=False)
 pd.DataFrame(loo,columns=['omit','id']+labels).to_csv('balanced_influence.csv',index=False)
 print(r.query("scenario=='main' and case=='main'")[['model','field','beta','lo','hi']].round(3).to_string(index=False))
