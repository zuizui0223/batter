"""Run from pool with OPENBLAS_NUM_THREADS=1. Reuse the community-level randomization."""
import pool as p
import numpy as np,pandas as pd
d=p.d.copy()
env=['rh99_5km','pgap_5km','middle_5km','resource15']
E=pd.read_csv('../inputs/environment.csv').set_index('cluster')[env]
E=E.loc[d.forest.unique()]
d=d.join((E-E.mean())/E.std(),on='forest')
d['meanmass']=(p.z.mass.values[d.ia]+p.z.mass.values[d.ib])/2
d['clim']=np.log(p.w[d.i,d.ia]*p.w[d.i,d.ib])
d['pair']=d.a+'|'+d.b
d['block']=d.i.astype(str)+'|'+d.guild
d['variable']=d.groupby('block').recorded.transform('nunique')>1
sim={}
for tag,fix,wei in [('fixed',True,True),('uniform',True,False),('climate',False,True)]:
 for step,X in p.draw(fix,73191,wei):
  if step=='final':sim[tag]=(X[:,d.i,d.ia]&X[:,d.i,d.ib]).T.astype(float)
out=[];omit=[];bins=[]
def fit(name,h,key='high',e=4,weight='forest',species=False,leave=False):
 h=h.dropna(subset=env[:e])
 if h.empty:return
 # restrict to strata where at least one pair is recorded and one not
 h=h[h.variable]
 s=h[key].values.astype(float)
 if key in ['joint','finejoint']:s=(s-.6)/.2
 if len(set(s))<2:return
 w=h.wing.values
 x=np.c_[w,s,w*s,h[['meanmass','size','kin','clim']],pd.get_dummies(h.block,dtype=float)]
 if e:
  a=h[env[:e]].values
  x=np.c_[x,w[:,None]*a,s[:,None]*a]
 if name=='guild_slopes':
  a=pd.get_dummies(h.guild,dtype=float).values[:,1:]
  x=np.c_[x,w[:,None]*a,s[:,None]*a]
 if species:
  eye=np.eye(len(p.ids))
  x=np.c_[x,eye[h.ia]+eye[h.ib]]
 if weight=='forest':wt=1/h.groupby('forest').i.transform('size').values
 elif weight=='pair':wt=1/h.groupby('pair').i.transform('size').values
 else:wt=np.ones(len(h))
 def contrast(i):
  z=x[i]*np.sqrt(wt[i,None])
  L=np.zeros((3,x.shape[1]));L[0,0]=1;L[1,[0,2]]=1;L[2,2]=1
  T=L@np.linalg.pinv(z)
  if not np.allclose(T@z,L,atol=1.e-7):return
  return T*np.sqrt(wt[i])*100
 T=contrast(np.ones(len(h),bool))
 if T is None:return
 y=h.recorded.values.astype(float)
 for tag,V in sim.items():
  if name!='full' and tag!='fixed':continue
  b=T@y;r=T@V[h.index];null=r.mean(1)
  for j,m in enumerate(['reference','similar','interaction']):
   lo,hi=np.quantile(r[j],[.025,.975])
   out.append([name,key,tag,m,h.forest.nunique(),h.pair.nunique(),len(h),y.sum(),b[j],null[j],b[j]-null[j],lo,hi,(1+(r[j]>=b[j]-1e-9).sum())/(p.B+1),(1+(abs(r[j]-null[j])>=abs(b[j]-null[j])-1e-9).sum())/(p.B+1)])
  if leave and tag=='fixed':
   delta=y-V[h.index].mean(1)
   for k in ['forest','species']:
    for u in sorted(set(h.forest) if k=='forest' else set(h.a)|set(h.b)):
     i=(h.forest!=u if k=='forest' else (h.a!=u)&(h.b!=u)).values
     t=contrast(i)
     if t is not None:omit.append([name,k,u,*(t@delta[i])])
 if name=='full':
  for high in [True,False]:
   for lo,hi in [(0,.5),(.5,1),(1,np.inf)]:
    v=h[(h.high==high)&(h.wing>=lo)&(h.wing<hi)]
    bins.append([high,lo,hi,v.forest.nunique(),v.pair.nunique(),len(v),v.recorded.sum(),v.recorded.mean(),sim['fixed'][v.index].mean()])
fit('full',d,leave=True)
fit('continuous',d,'joint',leave=True)
M=pd.read_csv('../inputs/diet_matrix.csv',index_col=0)
A=M.loc[d.a].values;B=M.loc[d.b].values
d['finejoint']=np.minimum(A,B).sum(1)*d.sound
fine=d[(A.sum(1)>0)&(B.sum(1)>0)]
fit('fine',fine,'finejoint',leave=True)
fit('coarse_matched',fine,'joint')
fit('guild_slopes',d)
fit('very',d,'very')
fit('GEDI',d,e=3)
fit('block_only',d,e=0)
fit('opportunity',d,weight='row')
fit('pair',d,weight='pair')
fit('species_FE',d,species=True)
for k in ['capture','acoustic','fruit','aerial','animal_glean']:
 fit(k,d[(d.method==k)|(d.guild==k)],leave=True)
o=pd.DataFrame(out,columns='model similarity null term forests pairs opportunities recorded slope null_mean excess null025 null975 p_upper p_two'.split())
o.to_csv('interaction.csv',index=False)
pd.DataFrame(omit,columns='model unit omitted reference similar interaction'.split()).to_csv('influence.csv',index=False)
pd.DataFrame(bins,columns='high min_wing max_wing forests pairs opportunities records rate expected'.split()).to_csv('wing_bins.csv',index=False)
print(o.query("term=='interaction' or model=='full'").round(4).to_string(index=False))
