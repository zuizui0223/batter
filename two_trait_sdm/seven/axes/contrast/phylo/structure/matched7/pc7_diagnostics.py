"""Aggregation, influence and sampling diagnostics for the held-out model."""
import numpy as np,pandas as pd
from scipy.stats import spearmanr
r=pd.read_csv('pc7_dyads.csv')
l=pd.read_csv('pc7_links.csv').query("model=='integrated'").copy()
l['gain']=l.change-l.error
l['win']=l.gain>0
v=[]
for f in ['none']+sorted(set(l.f1)|set(l.f2)):
 a=l[(l.f1!=f)&(l.f2!=f)]
 v.append([f,len(a),a.win.sum(),a.gain.mean(),a.direction.mean(),a.magnitude.mean()/a.change.mean(),spearmanr(a.delta,a.estimate).statistic])
v=pd.DataFrame(v,columns='omit edges wins gain direction ratio signed_spearman'.split())
print(v.round(4))
v.to_csv('pc7_influence.csv',index=False)
valid=r.dropna(subset=['stable'])
j=valid[valid.stable==1]
print('ties',len(r)-len(valid),'stable',len(j),'reversed',len(valid)-len(j))
rows=[]
for mode in ['forest_pair','panel_pair','dyad','row']:
 def score(h,cols):
  if mode=='forest_pair':return h.groupby(['f1','f2','p1','p2'])[cols].mean().groupby(level=[0,1]).mean().mean()
  if mode=='panel_pair':return h.groupby(['f1','f2','p1','p2'])[cols].mean().mean()
  if mode=='dyad':return h.groupby(['a','b'])[cols].mean().mean()
  return h[cols].mean()
 rows.append(dict(mode=mode,**score(valid,['stable','conserved','correct_both','rev_hit','stable_hit']),**score(j,['change','magnitude','error','direction'])))
o=pd.DataFrame(rows)
o.to_csv('pc7_weights.csv',index=False)
print(o.round(4).to_string(index=False))
# Within each held forest pair draw each species-panel once per replicate.
# Overlapping forest pairs are averaged descriptively, not used as independent replicates.
rng=np.random.default_rng(7824)
runs=3000
rows=[]
def avg(z,ok):
 return np.divide((z*ok).sum(1),ok.sum(1),out=np.full(len(z),np.nan),where=ok.sum(1)>0)
def mean(x):
 return np.nansum(x)/np.isfinite(x).sum() if np.isfinite(x).any() else np.nan
for rho in [0,.02,.1]:
 for mode in ['constant','integrated']:
  for (f,g),e in r.groupby(['f1','f2']):
   cache={}
   for (p,q),t in e.groupby(['p1','p2']):
    gaps=[]
    for end,panel in [('1',p),('2',q)]:
     y=[]
     for role in ['a','b']:
      tmp=[]
      for u in t.to_dict('records'):
       key=end,panel,u[role]
       share=u['pred_'+role+end] if mode=='integrated' else (u['pred_'+role+'1']+u['pred_'+role+'2'])/2
       n=int(u['total_'+role+end]);rr=u['r_'+role+end]
       if key not in cache:
        prob=share*rr/(1-share+share*rr)
        if rho:prob=rng.beta(prob*(1/rho-1),(1-prob)*(1/rho-1),size=runs)
        k=rng.binomial(n,prob,size=runs)
        cache[key]=k/(k+(n-k)*rr)
       tmp.append(cache[key])
      y.append(np.stack(tmp,axis=1))
     gaps.append(y[0]-y[1])
    prod=gaps[0]*gaps[1];delta=abs(abs(gaps[1])-abs(gaps[0]))
    rows.append([rho,mode,f,g,p,q,mean(avg(prod>0,abs(prod)>1e-10)),mean(avg(delta,prod>1e-10))])
o=pd.DataFrame(rows,columns='rho model f g p q stability change'.split()).groupby(['rho','model','f','g'])[['stability','change']].mean().groupby(level=[0,1]).mean()
o.to_csv('pc7_sampling.csv')
print(o.round(4))
