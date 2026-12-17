import pandas as pd,numpy as np,os
from pathlib import Path
from scipy.special import expit
os.chdir(Path(__file__).resolve().parent)
a=pd.read_csv('observations.csv')
a['S']=np.log(a.LD3/a.LD5)
x=a[['log_AR','log_FL','log_PF','plant_diet_fraction','S']].values
y=np.log((a.upper_count+.5)/(a.lower_count+.5)/a.effort_ratio).values
phy=np.load('phylogeny.npz')
si=pd.Index(phy['names']).get_indexer(a.taxon_key)
assert min(si)>=0
K=phy['cov'][np.ix_(si,si)]
rows=[]
for sub,df in [('all',a),('noMol',a[a.genus!='molossus']),('clean',a[a.archive_zero_unverified==0]),('ten',a[a.count_total>=10])]:
 df=df[df.groupby('panel_id').panel_id.transform('size')>=2]
 for scheme in ['panel','genus']:
  for pn,p in df.groupby('panel_id'):
   f=p.landscape_id.iloc[0]
   for e in ([p] if scheme=='panel' else [v for _,v in p.groupby('genus')]):
    b=df[~df.genus.isin(e.genus)&df.landscape_id.ne(f)]
    b=b[b.groupby('panel_id').taxon_key.transform('size')>=2]
    if b.landscape_id.nunique()<5 or b.taxon_key.nunique()<8 or b.genus.nunique()<5:continue
    ix=b.index;j=e.index
    w=len(b)/(b.landscape_id.nunique()*b.groupby('landscape_id').panel_id.transform('nunique')*b.groupby('panel_id').panel_id.transform('size'))
    z=x[b.drop_duplicates('taxon_key').index];X=(x-z.mean(0))/z.std(0)
    X[:,[0,4]]/=np.sqrt(3)
    v={}
    for mask in range(8):
        A=X[:,[0,1]+[k+2 for k in range(3) if mask&(1<<k)]]
        G=K+A@A.T
        for lam in [.25,1,4]:
            H=G[np.ix_(ix,ix)]+np.diag(lam/w)
            c=np.linalg.solve(H,np.c_[y[ix],np.ones(len(ix))]);h=c[:,0].sum()/c[:,1].sum()
            v[f'm{mask}_{lam}']=h+G[np.ix_(j,ix)]@(c[:,0]-h*c[:,1])
    rows.append(pd.DataFrame(dict(subset=sub,scheme=scheme,forest=f,panel=pn,taxon=e.taxon_key,genus=e.genus,pair_id=e.pair_id,y=y[j],p=e.upper_count/e.count_total,offset=np.log(e.effort_ratio),**v)))
d=pd.concat(rows,ignore_index=True)
d.to_csv('pred.csv',index=False)
m=d.query("subset=='all' and scheme=='panel'").merge(pd.read_csv('control_predictions.csv'),on='pair_id',validate='one_to_one')
assert len(m)==73
np.testing.assert_allclose(m.m7_1,m.S,atol=1e-10);np.testing.assert_allclose(m.m3_1,m.base,atol=1e-10)
out=[]; units=[]
for (sub,sch),g in d.groupby(['subset','scheme']):
 for lam in [.25,1,4]:
  r=g[[f'm{k}_{lam}' for k in range(8)]].copy();r.columns=range(8)
  z=r.sub(g.y,axis=0)
  gp=[g.forest,g.panel]
  b=z.groupby(gp)
  n=b.size()
  comp=dict(mse=z**2,mae=100*abs(expit(r.add(g.offset,axis=0)).sub(g.p,axis=0)),mean=b.mean()**2,contrast=2*b.var(),centered=b.var(ddof=0))
  for met,t in comp.items():
   if met in ['mse','mae']: t=t.groupby(gp).mean()
   f=t.groupby(level=0).mean().dropna()
   if sub=='all' and sch=='panel' and lam==1:units.append(f.assign(metric=met))
   for base,full,name in [(6,7,'PF'),(3,7,'S'),(5,7,'diet'),(2,3,'PF_noS'),(2,6,'S_noPF')]:
    a0,a1=f[base],f[full]
    gain=lambda x,y:100*(1-y/x)
    loo=gain(a0.sum()-a0,a1.sum()-a1)
    out.append([sub,sch,lam,met,name,len(g),len(f),a0.mean(),a1.mean(),gain(a0.mean(),a1.mean()),sum(a0>a1),loo.min(),loo.max()])
pd.concat(units).to_csv('forests.csv')
u=pd.DataFrame(out,columns='subset scheme lambda_ metric added rows forests base full gain wins minLOO maxLOO'.split())
u.to_csv('summary.csv',index=False)
print(u.query("subset=='all' and scheme=='panel' and lambda_==1 and (added=='PF' or metric in ['mse','contrast'])").round(3).to_string(index=False))
print(u.query("metric=='mse' and added=='PF' and (lambda_==1 or subset=='all')").round(2).to_string(index=False))
