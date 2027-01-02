import numpy as np,pandas as pd
from scipy.stats import spearmanr
rng=np.random.default_rng(20270102)
rows=[];comparisons=[];by=[]
def evaluate(mode,area,target,d):
 g=d.groupby(['model','forest'])
 loss=g.err.mean().unstack('model')
 for k,v in d.groupby('model'):
  m=v.groupby('forest')[['err','sq','hit','rho','bias']].mean()
  rows.append([mode,area,target,k,len(m),len(v),m.err.mean(),np.sqrt(m.sq.mean()),m.hit.mean(),m.rho.mean(),m.bias.mean()])
 for a,b in [('euclid','direction'),('euclid','fixed'),('euclid','weighted'),('weighted','weighted_dir'),('control','euclid')]:
  diff=loss[a]-loss[b]
  idx=rng.integers(len(diff),size=(9999,len(diff)))
  boot=diff.to_numpy()[idx].mean(1)
  comparisons.append([mode,area,target,a,b,len(diff),diff.mean(),*np.quantile(boot,[.025,.975]),(diff>1e-10).sum(),(diff< -1e-10).sum()])
  if mode=='main' and a=='euclid' and b=='direction':
   for f,v in diff.items():by.append([area,target,f,loss.loc[f,a],loss.loc[f,b],v])
for mode in ['main','known','guild','no_phy','wingrank']:
 gap=pd.read_csv(mode+'_gap.csv')
 if mode=='main':
  assert gap.query("model=='euclid' and subset=='all'").pairs.sum()==3372
  assert gap.query("model=='euclid' and subset=='same'").pairs.sum()==1089
 for area in (['all','capture','acoustic'] if mode=='main' else ['all']):
  h=gap if area=='all' else gap[gap.method==area]
  for name,v in h.groupby('subset'):
   if mode=='guild' and name!='same':continue
   evaluate(mode,area,'gap_'+name,v.assign(err=v.mae,sq=v.mse,rho=v.spearman,hit=np.nan,bias=np.nan))
  if mode=='guild':continue
  d=pd.read_csv(mode+'_fd.csv')
  if area!='all':d=d[d.method==area]
  for target,v in d.groupby('target'):
   assert v.groupby(['forest','site','method'])['observed'].nunique().max()==1
   for k in ['observed','upper','lower','strength']:
    y=v.observed if k in ['observed','strength'] else v[k]
    q=v.predicted if k in ['observed','strength'] else v['predicted_'+k]
    if k=='strength':y,q=y.abs(),q.abs()
    err=q-y
    hit=(q*y>0).astype(float) if k=='observed' else np.nan
    evaluate(mode,area,target+'_'+k,v.assign(err=abs(err),sq=err**2,rho=np.nan,hit=hit,bias=err))
s=pd.DataFrame(rows,columns='mode area target model forests panels mae rmse sign_accuracy mean_panel_spearman bias'.split())
c=pd.DataFrame(comparisons,columns='mode area target base alternative forests gain_mae lo hi wins losses'.split())
s.to_csv('scores.csv',index=False);c.to_csv('paired.csv',index=False)
pd.DataFrame(by,columns='area target forest euclid direction gain'.split()).to_csv('forest.csv',index=False)
print(s.query("mode=='main' and area=='all' and target in ['gap_all','wing_observed','sonar_observed','joint_observed']").round(5).to_string(index=False))
print(c.query("mode=='main' and area=='all' and alternative=='direction'").round(5).to_string(index=False))
