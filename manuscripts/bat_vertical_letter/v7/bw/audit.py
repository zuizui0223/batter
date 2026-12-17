import sqlite3,glob,pandas as pd,numpy as np
from scipy.stats import spearmanr
db=sqlite3.connect(glob.glob('*.sqlite')[0])
b=pd.read_sql("select * from trait_source_values where source_field='Band'",db)
assert b.taxon_key.is_unique
print(b[b.source_flag=='True'].taxon_key)
b=b.rename(columns={'numeric_value':'Band'})
raw=pd.read_csv('pair_decisions_v09.csv').merge(b[['taxon_key','Band','source_flag']],how='left',on='taxon_key')
raw=raw.query('count_total>=5 and effort_ratio>0').copy()
print(raw.shape,raw.landscape_id.nunique(),raw.taxon_key.nunique())
raw['u']=raw.upper_count/(raw.upper_count+raw.effort_ratio*raw.lower_count)
raw['S']=raw.LD3/raw.LD5
rows=[]
for k in ['Band','S','PF','plant_diet_fraction']:
 for (f,p,m),v in raw.groupby(['landscape_id','panel_id','method']):
  g=v.dropna(subset=[k,'u'])
  if len(g)<4 or min(g[k].nunique(),g.u.nunique())<2:continue
  rows.append([k,f,p,m,len(g),spearmanr(g[k],g.u).statistic])
r=pd.DataFrame(rows,columns='trait forest panel method n rho'.split())
r.to_csv('ranks.csv',index=False)
r['w']=r.n-3;r['z']=np.arctanh(r.rho.clip(-.999999,.999999))*r.w
for (k,m),g in list(r.groupby(['trait','method']))+[((k,'all'),g) for k,g in r.groupby('trait')]:
 t=g.groupby('forest')[['w','z']].sum()
 print(k,m,len(t),sum(t.z<0),np.tanh(t.z.sum()/t.w.sum()),'max',g.rho.abs().max())
a=pd.read_csv('observations.csv').merge(b[['taxon_key','Band','source_flag']],on='taxon_key',validate='many_to_one')
print(a.shape,a.Band.min(),a.source_flag.value_counts())
a['S']=np.log(a.LD3/a.LD5)
a['B']=np.log(a.Band)
phy=np.load('phylogeny.npz')
si=pd.Index(phy['names']).get_indexer(a.taxon_key)
assert min(si)>=0
K=phy['cov'][np.ix_(si,si)]
y=np.log((a.upper_count+.5)/(a.lower_count+.5)/a.effort_ratio).values
rows=[]
for mode in ['panel','genus']:
 for pn,p in a.groupby('panel_id'):
  if len(p)<2:continue
  f=p.landscape_id.iloc[0]
  for e in ([p] if mode=='panel' else [v for _,v in p.groupby('genus')]):
   tr=a[~a.genus.isin(e.genus)&a.landscape_id.ne(f)]
   tr=tr[tr.groupby('panel_id').taxon_key.transform('size')>=2]
   if tr.landscape_id.nunique()<5 or tr.taxon_key.nunique()<8 or tr.genus.nunique()<5:continue
   i=tr.index;j=e.index
   w=len(tr)/(tr.landscape_id.nunique()*tr.groupby('landscape_id').panel_id.transform('nunique')*tr.groupby('panel_id').panel_id.transform('size'))
   for transform in ['B','Band']:
    x=a[['log_AR','log_FL','plant_diet_fraction','log_PF','S',transform]].values
    z=x[tr.drop_duplicates('taxon_key').index];X=(x-z.mean(0))/z.std(0)
    X[:,[0,4]]/=np.sqrt(3)
    for lam in [.25,1,4]:
     v={}
     for key,omit in [('full',[]),('noB',[5]),('noS',[4]),('noPF',[3]),('noBoth',[3,5])]:
      A=np.delete(X,omit,axis=1)
      G=K+A@A.T
      H=G[np.ix_(i,i)]+np.diag(lam/w)
      c=np.linalg.solve(H,np.c_[y[i],np.ones(len(i))]);h=c[:,0].sum()/c[:,1].sum()
      v[key]=h+G[np.ix_(j,i)]@(c[:,0]-h*c[:,1])
     rows.append(pd.DataFrame(dict(mode_=mode,transform_=transform,lam=lam,forest=f,panel=pn,taxon=e.taxon_key,y=y[j],**v)))
d=pd.concat(rows)
d.to_csv('pred.csv',index=False)
out=[]
for (m,t,l),g in d.groupby(['mode_','transform_','lam']):
 for x,y1 in [('noB','full'),('noS','full'),('noPF','full'),('noBoth','noPF')]:
  z=g[[x,y1]].sub(g.y,axis=0)
  for metric in ['total','within']:
   if metric=='within':
    if m=='genus':continue
    z=z-z.groupby([g.forest,g.panel]).transform('mean')
   q=(z**2).groupby([g.forest,g.panel]).mean().groupby(level=0).mean()
   loo=q.sum()-q
   u=100*(1-loo[y1]/loo[x])
   out.append([m,t,l,x,y1,metric,len(g),g.taxon.nunique(),len(q),q[x].mean(),q[y1].mean(),100*(1-q[y1].mean()/q[x].mean()),sum(q[x]>q[y1]),u.min(),u.max()])
s=pd.DataFrame(out,columns='mode_ transform_ lam before after metric rows taxa forests base full gain wins low high'.split())
s.to_csv('scores.csv',index=False)
print(s.query("lam==1 and transform_=='B'").round(2).to_string(index=False))
d=d.query("transform_=='B' and lam==1").copy()
cols=['forest','panel','taxon']
test=d.query("mode_=='panel'")[cols]
assert len(test)==33
out=[]
for mode,g in d.groupby('mode_'):
 g=g.merge(test,on=cols,validate='one_to_one')
 assert len(g)==33
 for name in ['total','within','mean']:
  v=g[['noB','full','noPF','noBoth','noS']].sub(g.y,axis=0)
  gp=[g.forest,g.panel]
  if name=='within':v-=v.groupby(gp).transform('mean')
  if name=='mean':v=v.groupby(gp).transform('mean')
  q=(v**2).groupby(gp).mean().groupby(level=0).mean()
  q.to_csv(mode+'_'+name+'.csv')
  ix=np.random.default_rng(20261217).integers(len(q),size=(50000,len(q)))
  for x,y1 in [('noB','full'),('noS','full'),('noPF','full'),('noBoth','noPF'),('noBoth','full')]:
   diff=100*(1-q[y1].values[ix].mean(1)/q[x].values[ix].mean(1))
   out.append([mode,name,x,y1,q[x].mean(),q[y1].mean(),100*(1-q[y1].mean()/q[x].mean()),sum(q[y1]<q[x]),*np.percentile(diff,[2.5,97.5])])
o=pd.DataFrame(out,columns='scheme target before after base full gain wins lo hi'.split())
o.to_csv('matched.csv',index=False)
print(o.query("before=='noB' or (scheme=='panel' and target=='total')").round(3).to_string(index=False))
print(test.panel.nunique())
