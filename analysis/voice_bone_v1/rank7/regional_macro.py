"""Within-region conditional contrasts. Run from rank7."""
from regions import *
from itertools import permutations,product
links=pd.read_csv(folder.parent/'links.csv' if folder!=Path('.') else 'links.csv').query("group=='bone' and order==1").copy()
links['observed']=100*(abs(links.dif2)-abs(links.dif1))
rng=np.random.default_rng(2526)
rows=[];effects=[]
def test_region(h,E,label):
 # Aggregate each forest contrast once, with equal region weight.
 k=h.groupby(['region','f1','f2'])['observed'].mean().reset_index()
 w=1/k.groupby('region').f1.transform('size').values/k.region.nunique()
 regs=blocks(E,'main')
 ids=[np.where(regs.values==r)[0] for r in sorted(regs.unique())]
 idx=np.arange(len(E))
 if len(E)==10:
  draws=[]
  for perm in product(*[permutations(ii) for ii in ids]):
   u=idx.copy()
   for ii,pr in zip(ids,perm):u[ii]=pr
   draws.append(u)
  perm=np.array(draws)
 else:
  perm=np.tile(idx,(10000,1))
  for ii in ids:perm[1:,ii]=rng.permuted(perm[1:,ii],axis=1)
 i=E.index.get_indexer(k.f1);j=E.index.get_indexer(k.f2)
 T=E.temperature.values;C=E.tree.values
 # Jointly permute the paired weather and cover vector inside each region.
 X=T[perm[:,j]]-T[perm[:,i]];Z=(C[perm[:,j]]-C[perm[:,i]])/10
 y=k.observed.values
 xx=X**2@w;zz=Z**2@w;xz=(X*Z)@w;xy=X@(w*y);zy=Z@(w*y)
 det=xx*zz-xz*xz
 for name,b in [('temperature',(xy*zz-zy*xz)/det),('tree10',(zy*xx-xy*xz)/det)]:
  effects.append([label,name,b[0],len(b),np.mean(abs(b)>=abs(b[0])-1e-10),np.mean(b<=b[0]+1e-10)])
def scores(h,label):
 for scope,t in [('all',h),('aligned',h[h.aligned]),('opposed',h[~h.aligned])]:
  for region,v in [('mean',t),*list(t.groupby('region'))]:
   if len(v)==0:continue
   w=weight(v)
   rows.append([label,scope,region,v.region.nunique(),v.held.nunique(),len(v),v.groupby(['sa','sb']).ngroups,w@v.signed,w@(v.signed<0)])
for label in ['10_panel','10_macro','15_macro']:
 if label=='10_panel':
  a=pair[pair.stable].copy()
  a['observed']=a.delta*100
 else:
  a=links.rename(columns={'s1':'sa','s2':'sb'}).copy()
  a['held']=a.f1+'|'+a.f2;a['p1']=a.f1;a['p2']=a.f2
 e=env.loc[g.index] if label.startswith('10') else env.loc[env.index.isin(set(a.f1)|set(a.f2))]
 r=blocks(e,'main')
 a['region']=a.f1.map(r)
 a=a[a.region==a.f2.map(r)].copy()
 a['dT']=a.f2.map(e.temperature)-a.f1.map(e.temperature)
 a['dC']=a.f2.map(e.tree)-a.f1.map(e.tree)
 a['aligned']=a.dT*a.dC>0
 a['signed']=np.sign(a.dT)*a.observed
 scores(a,label)
 if label=='10_panel':
  a=a.groupby(['region','f1','f2','p1','p2'])['observed'].mean().reset_index()
 test_region(a,e,label)
 if label=='15_macro':
  for f in sorted(e.index):scores(a[(a.f1!=f)&(a.f2!=f)],'omit_'+f)
  scores(a[(a.sa!='artibeus_lituratus')|(a.sb!='carollia_perspicillata')],'no_focal')
  print(e.assign(block=r)[['block']])
v=pd.DataFrame(rows,columns='sample scope region blocks edges rows dyads signed compressed'.split())
v.to_csv('region_observed.csv',index=False)
print(v.query("scope=='aligned' and not sample.str.startswith('omit')").round(3).to_string(index=False))
out=pd.DataFrame(effects,columns='sample predictor slope permutations p_joint_two_sided p_joint_lower'.split())
print(out.round(4));out.to_csv('region_partial.csv',index=False)
