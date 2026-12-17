import pandas as pd,numpy as np
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
a=pd.read_csv('observations.csv')
d=pd.read_csv('pred.csv').query("subset=='all' and scheme=='panel'").copy()
phy=np.load('phylogeny.npz')
si=pd.Index(phy['names']).get_indexer(a.taxon_key)
K=phy['cov'][np.ix_(si,si)]
D=np.sqrt(a.filter(regex='^det_').values/100)
assert np.allclose((D**2).sum(1),1)
y=np.log((a.upper_count+.5)/(a.lower_count+.5)/a.effort_ratio).values
for pn,p in d.groupby('panel'):
 b=a[~a.genus.isin(p.genus)&a.landscape_id.ne(p.forest.iloc[0])]
 b=b[b.groupby('panel_id').taxon_key.transform('size')>=2]
 i=b.index;j=pd.Index(a.pair_id).get_indexer(p.pair_id)
 assert min(j)>=0
 w=len(b)/(b.landscape_id.nunique()*b.groupby('landscape_id').panel_id.transform('nunique')*b.groupby('panel_id').panel_id.transform('size'))
 t=b.drop_duplicates('taxon_key').index
 x=np.c_[a.log_AR,a.log_FL,a.log_PF,np.log(a.LD3/a.LD5)]
 X=(x-x[t].mean(0))/x[t].std(0)
 X[:,[0,3]]/=np.sqrt(3)
 R=(D-D[t].mean(0))/np.sqrt(D[t].var(0).sum())
 for k,cols in [('detail',[0,1,2,3]),('noPF',[0,1,3]),('noS',[0,1,2])]:
  Z=np.c_[X[:,cols],R]
  G=K+Z@Z.T
  H=G[np.ix_(i,i)]+np.diag(1/w)
  c=np.linalg.solve(H,np.c_[y[i],np.ones(len(i))]);h=c[:,0].sum()/c[:,1].sum()
  d.loc[p.index,k]=h+G[np.ix_(j,i)]@(c[:,0]-h*c[:,1])
d.to_csv('detail_predictions.csv',index=False)
e=pd.read_csv('expanded.csv').query("scheme=='panel'").copy()
cols=['m3_1','m5_1','m6_1','m7_1','detail','noPF','noS']
r=d.set_index(['panel','taxon'])[cols+['y']]
def get(i):return r.loc[list(zip(e.panel,e.pair.str.split('|',regex=False).str[i]))].reset_index(drop=True)
v=get(0)-get(1)
np.testing.assert_allclose(v.y,e.obs,atol=1e-7)
np.testing.assert_allclose(v.m7_1,e.S,atol=1e-7)
v[['panel','forest','fruit','pair']]=e[['panel','forest','fruit','pair']].values
out=[]
for name,b in [('allocation',d),('pairs',v),('fruit',v[v.fruit==True]),('fruit_center',v[v.fruit==True])]:
 u=(b[cols].sub(b.y,axis=0)**2).groupby([b.forest,b.panel]).mean().groupby(level=0).mean()
 if name=='fruit_center':
  n=(1+np.sqrt(1+8*b.groupby(['forest','panel']).size()))/2
  assert n.sum()==45 and (n%1==0).all()
  u=(b[cols].sub(b.y,axis=0)**2).groupby([b.forest,b.panel]).mean().mul((n-1)/(2*n),axis=0).groupby(level=0).mean()
  assert abs(u.m3_1.mean()-1.484)<.001 and abs(u.m7_1.mean()-1.282)<.001
 for ref,new,label in [('m6_1','m7_1','PF'),('m3_1','m7_1','S'),('m7_1','detail','replace_plant'),('m5_1','detail','add_details'),('noPF','detail','PF_details'),('noS','detail','S_details')]:
  l=u.sum()-u
  gain=100*(1-l[new]/l[ref])
  out.append([name,label,len(b),len(u),u[ref].mean(),u[new].mean(),100*(1-u[new].mean()/u[ref].mean()),sum(u[new]<u[ref]),gain.min(),gain.max()])
z=pd.DataFrame(out,columns='outcome change rows forests before after gain wins minLOO maxLOO'.split())
z.to_csv('detail.csv',index=False);print(z.round(2).to_string(index=False))
