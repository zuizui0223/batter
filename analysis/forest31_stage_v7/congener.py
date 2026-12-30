import numpy as np,pandas as pd,itertools
from pathlib import Path
P=Path('../forest31_stage_v5/inputs');V=Path('../forest31_stage_v6')
l=pd.read_csv(P/'named_diet_links.csv.gz')
old=l[l.unit.str.contains('Vesterinen et al., 2018',regex=False)]
f=pd.read_csv('finland_links.csv').assign(unit='Finland2018')
k=['bat','order','prey']
print('overlap',len(old.merge(f,on=k)),len(l[k].drop_duplicates().merge(f,on=k)))
l=l[l.unit.str.contains(r'Andriollo|Bourlat|\|(?:Spain|Portugal|France|Germany|Finland|UK|Southern Europe|Italy|Sweden|Latvia|Belgium|Czech Republic|Portugal and Germany)$')]
t=pd.concat([pd.read_csv(V/'traits.csv')[['order','prey','size_rank']],pd.read_csv('finland_traits.csv')]).drop_duplicates(['order','prey'])
d=pd.concat([l,f[l.columns]]).drop_duplicates(k).merge(t,validate='m:1')
d=d[~d.order.isin(['Araneae','Isopoda','Opiliones'])]
d.to_csv('diet_union.csv.gz',index=False,compression={'method':'gzip','mtime':0})
w=pd.read_csv('expanded.csv');w['genus']=w.bat.str.split('_').str[0]
w['region']=np.where(w.forest.isin(['Amana','BDFFP','Nouragues']),'Neotropics',np.where(w.forest=='Greensboro','NA','Europe'))
w=w[w.duplicated(['forest','genus'],False)]
print('total',len(w),w.bat.nunique(),w.genus.nunique(),w.forest.nunique())
summary=[];raw=[];rng=np.random.default_rng(812)
for panel,food in [('all',d),('moth',d[d.order=='Lepidoptera'])]:
 for threshold in ([0,3,5] if panel=='all' else [3,5]):
  v=w.merge(food.groupby('bat').size_rank.agg(['mean','size']).reset_index(),how='left')
  if threshold:v=v[v['size']>=threshold]
  v=v[v.duplicated(['forest','genus'],False)]
  s=v.drop_duplicates('bat').reset_index(drop=True)
  pairs=[]
  for (forest,g),z in v.groupby(['forest','genus']):
   for i,j in itertools.combinations(z.itertuples(),2):
    pairs.append([forest,g,i.bat,j.bat,abs(i.upper_share-j.upper_share)])
  p=pd.DataFrame(pairs,columns='forest genus left right upper_gap'.split())
  if not len(p):continue
  a=s.set_index('bat').index.get_indexer(p.left);b=s.set_index('bat').index.get_indexer(p.right)
  block=p.forest+'_'+p.genus
  wt=1/np.sqrt(block.map(block.value_counts()).values)
  C=pd.get_dummies(block,dtype=float).values*wt[:,None];R=(np.eye(len(wt))-C@np.linalg.pinv(C))*wt[None,:]
  ix=np.tile(np.arange(len(s))[:,None],(1,9999))
  for idx in s.groupby(['region','genus']).indices.values():
   ix[idx,:]=idx[np.argsort(rng.random((len(idx),9999)),axis=0)]
  for col in ['mass_g','aspect_ratio','peak_frequency_khz','mean']:
   val=s[col].values if col=='mean' else np.log(s[col].values)
   p[col+'_gap']=abs(val[a]-val[b])
  raw.append(p.assign(panel=panel,threshold=threshold))
  for target in ['upper_gap','mean_gap']:
   if not threshold and target=='mean_gap':continue
   Y=R@p[target].values
   if np.linalg.norm(Y)<1e-8:continue
   for col in ['peak_frequency_khz','aspect_ratio','mass_g','mean']:
    if col=='mean' and (not threshold or target=='mean_gap'):continue
    val=s[col].values if col=='mean' else np.log(s[col].values)
    X=R@abs(val[a]-val[b]);Q=R@abs(val[ix[a]]-val[ix[b]])
    r=Y@X/(np.linalg.norm(Y)*np.linalg.norm(X));null=Y@Q/(np.linalg.norm(Y)*np.linalg.norm(Q,axis=0))
    avg=null.mean();pv=(1+sum(abs(null-avg)>=abs(r-avg)-1e-9))/10000
    use=block.map(block.value_counts())>1
    summary.append([panel,threshold,col,target,len(s),len(p),p.forest.nunique(),p.genus.nunique(),sum(use),p[use].forest.nunique(),p[use].genus.nunique(),len(set(p[use].left)|set(p[use].right)),r,avg,pv])
pd.concat(raw).to_csv('congener_pairs.csv',index=False)
pd.DataFrame(summary,columns='panel minimum trait target bats pairs forests genera informative_pairs informative_forests informative_genera informative_bats r null_mean p'.split()).to_csv('congener.csv',index=False)
# Fine-scale same-plot, exact species detections, including sparse rows
a=pd.read_csv(P/'apennines_bats.csv')
a.merge(a,on=['Plot','genus']).query("bat_x<bat_y").to_csv('local_congeners.csv',index=False)
# Direct same-plot overlay. Linked European diet histories are external.
q=pd.read_csv('local_congeners.csv')
sp=pd.read_csv('height_species.csv').query("project=='Apennines' and mid==mid and n>0")
links=pd.concat([l,f[l.columns]]).drop_duplicates(k)
out=[]
for row in q.itertuples():
 u=sp[sp.unit==row.Plot]
 for bat in [row.bat_x,row.bat_y]:
  diet=links[(links.bat==bat)&(links.order=='Lepidoptera')]
  for layer,vv in u.groupby('layer'):
   match=vv[vv.prey.isin(diet.prey)]
   out.append([row.Plot,bat,layer,vv.height_m.iloc[0],vv.n.sum(),np.average(vv.mid,weights=vv.n),diet.prey.nunique(),len(match),match.n.sum(),'|'.join(match.prey)])
pd.DataFrame(out,columns='plot bat layer height n span diet_species matches matched_n listed'.split()).to_csv('overlay.csv',index=False)
