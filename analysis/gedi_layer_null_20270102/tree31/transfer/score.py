from itertools import combinations
import numpy as np,pandas as pd
from scipy.stats import spearmanr
s=pd.read_csv('scores.csv');l=pd.read_csv('layers.csv')
rng=np.random.default_rng(310292)
stats=[]
for (mode,axis),r in l.groupby(['mode','axis']):
 t=r.pivot(index=['forest','method'],columns='model',values='pred')
 obs=r.drop_duplicates(['forest','method']).set_index(['forest','method']).observed.reindex(t.index)
 t['flat']=0.
 errors=t.sub(obs,axis=0).abs().groupby(level=0).mean()
 idx=rng.integers(0,len(errors),(9999,len(errors)))
 for name in t:
  v=t[name];d=(errors[name]-errors.integrated).values[idx].mean(1)
  stats.append([mode,axis,name,len(errors),len(t),errors[name].mean(),(v*obs>0).sum(),spearmanr(obs,v).statistic if name!='flat' else np.nan,*np.quantile(d,[.025,.975])])
fd=pd.DataFrame(stats,columns='pool axis model forests panels MAE signs rho gain_lo gain_hi'.split())
fd.to_csv('fd.csv',index=False);print(fd.round(4).to_string(index=False))
def compare(rows):
 # Each focal species and unordered pair of partners, retain strict baseline and reference orders
 out=[]
 for i,g in pd.concat([rows,rows.rename(columns={'i':'j','j':'i'})]).groupby('i'):
  if len(g)<2:continue
  for name in ['wing','additive','integrated','history_only']:
   x,y,z=[g[k].values for k in ['D2','D3',name]]
   dx,dy,dz=[k[:,None]-k for k in (x,y,z)]
   for eps in [0,.05]:
    ok=(dx>eps+1e-9)&(abs(dy)>eps+1e-9)
    if ok.sum():
     flip=(dy<0)&ok; pred=(dz< -1e-9)&ok
     out.append([name,eps,ok.sum(),flip.sum(),(flip&pred).sum(),(pred&~flip).sum(),(ok&(abs(dz)<=1e-9)).sum(),(ok&(dz*dy>0)&(abs(dz)>1e-9)).sum()])
 return out
def overlap(h,q):
 return np.minimum(h[:,None,:]*q[:,None,:],h[None,:,:]*q[None,:,:]).sum(-1)+np.minimum(h[:,None,:]*(1-q[:,None,:]),h[None,:,:]*(1-q[None,:,:])).sum(-1)
w=s.pivot(index=['forest','method','key'],columns='model',values='q').join(s[s.model=='wing'].set_index(['forest','method','key'])[['H','obs']]).reset_index()
tests=[];pairs=[]
for method,g in w.groupby('method'):
 for mode in ['matched','sdm']:
  def mat(k):return g.pivot(index='key',columns='forest',values=k)
  keys=mat('obs').index;O=mat('obs').values;H=mat('H').fillna(0).values
  known=np.isfinite(O);hit=known&(H>0)
  def norm(x):return x/np.maximum(x.sum(axis=1,keepdims=True),1e-12)
  h=norm(H*known if mode=='matched' else H)
  baseline=overlap(h,np.ones_like(h))
  target=overlap(h if mode=='matched' else norm(known),np.nan_to_num(O))
  models=[overlap(h,mat(v).fillna(0).values) for v in ['wing','additive','integrated','history_only']]
  support=hit if mode=='matched' else known
  count=support.astype(int)@support.astype(int).T
  ii,jj=np.where(np.triu(count>=2,1)&(baseline>0))
  a=pd.DataFrame(dict(i=keys[ii],j=keys[jj],n=count[ii,jj],D2=baseline[ii,jj],D3=target[ii,jj],wing=models[0][ii,jj],additive=models[1][ii,jj],integrated=models[2][ii,jj],history_only=models[3][ii,jj]))
  pairs.append(a.assign(method=method,pool=mode))
  for threshold in [2,3,5]:
   aa=a.query('n>=@threshold')
   tests.extend([[mode,method,threshold,len(aa),*row] for row in compare(aa)])
pd.concat(pairs).to_csv('pairs.csv',index=False)
r=pd.DataFrame(tests,columns='pool method min_groups pairs model eps comparisons observed_flips recovered false_flips ties correct'.split()).groupby(['pool','method','min_groups','pairs','model','eps']).sum().reset_index()
r['baseline']=1-r.observed_flips/r.comparisons;r['accuracy']=(r.correct+.5*r.ties)/r.comparisons
r.to_csv('reversal.csv',index=False)
print(r.query('min_groups==3 and eps==0').round(3).to_string(index=False))
# Strictly within held forests: order of partners by local contribution to D.
loc=[]
for (f,m),g in w.query('H>0 and obs==obs').groupby(['forest','method']):
 x=g.H.to_numpy()[:,None];i,j=np.triu_indices(len(g),1)
 d=pd.DataFrame(dict(i=g.key.to_numpy()[i],j=g.key.to_numpy()[j],D2=np.minimum(x[i,0],x[j,0])))
 for k in ['obs','wing','additive','integrated','history_only']:
  d['D3' if k=='obs' else k]=overlap(x,g[k].to_numpy()[:,None])[i,j]
 loc.extend([[f,m,*row] for row in compare(d)])
z=pd.DataFrame(loc,columns='forest method model eps comparisons observed_flips recovered false_flips ties correct'.split())
z=z.groupby(['forest','method','model','eps']).sum().reset_index()
z['baseline']=1-z.observed_flips/z.comparisons;z['accuracy']=(z.correct+.5*z.ties)/z.comparisons
z.to_csv('local.csv',index=False)
print(z.query('eps==0').groupby(['model','forest'])[['baseline','accuracy']].mean().groupby(level=0).mean())
print(z.query('eps==0').groupby('model')[['observed_flips','recovered','false_flips','ties']].sum())
# At a held site, use the H-only map overlap to rank two partners. Reference is local 1-|qi-qj|.
h=pd.concat([pd.read_csv('../../inputs/climate.csv'),pd.read_csv('extra.csv')]).pivot(index='forest',columns='bat_key',values='climate_score').fillna(0)
out=[]; qrows=[]
for (f,m),a in w.dropna(subset=['obs']).groupby(['forest','method']):
 tr=w.dropna(subset=['obs']).query('forest!=@f and method==@m')
 for model in ['wing','additive','integrated','history_only']:
  train=tr.groupby('key').obs.mean()
  hist=a.key.map(train);good=hist.notna()
  if good.any():
   err=(a.obs-hist).abs()[good].mean()
   delta=(a.obs-hist)[good];p=(a[model]-hist)[good]
   qrows.append([f,m,model,len(a),good.sum(),(a.obs-a[model]).abs().mean(),err,(a.obs-a[model]).abs()[good].mean(),((delta*p)>0).sum(),(delta!=0).sum()])
 a=a[a.H>0]
 if len(a)<3:continue
 hh=h.loc[w[w.method==m].forest.unique(),a.key].to_numpy().T
 hh/=hh.sum(axis=1,keepdims=True)
 i,j=np.triu_indices(len(a),1)
 d=pd.DataFrame(dict(i=a.key.to_numpy()[i],j=a.key.to_numpy()[j],D2=overlap(hh,np.ones_like(hh))[i,j]))
 for k in ['obs','wing','additive','integrated','history_only']:
  q=a[k].to_numpy();d['D3' if k=='obs' else k]=1-abs(q[i]-q[j])
 out.extend([[f,m,*row] for row in compare(d)])
rr=pd.DataFrame(out,columns='forest method model eps comparisons observed_flips recovered false_flips ties correct'.split()).groupby(['forest','method','model','eps']).sum().reset_index()
rr['baseline']=1-rr.observed_flips/rr.comparisons;rr['accuracy']=(rr.correct+.5*rr.ties)/rr.comparisons
rr.to_csv('partner.csv',index=False)
print(rr.query('eps==0').groupby(['model','forest'])[['baseline','accuracy']].mean().groupby(level=0).agg(['mean','size']))
print(rr.query('eps==0').groupby('model')[['comparisons','observed_flips','recovered','false_flips','correct']].sum())
u=pd.DataFrame(qrows,columns='forest method model n shared mae history_mae repeat_mae direction_correct direction_n'.split())
u.to_csv('use.csv',index=False)
print(u.groupby(['model','forest'])[['mae','history_mae','repeat_mae']].mean().groupby(level=0).agg(['mean','size']))
print(u.groupby('model')[['direction_correct','direction_n']].sum())
