import pandas as pd,numpy as np,itertools
from pathlib import Path
P=Path('../forest31_stage_v5/inputs');V=Path('../forest31_stage_v6')
b=pd.read_csv(P/'apennines_bats.csv').rename(columns={'Plot':'unit'})
l=pd.read_csv(P/'named_diet_links.csv.gz')
l=l[l.unit.str.contains(r'Andriollo|Bourlat|\|(?:Spain|Portugal|France|Germany|Finland|UK|Southern Europe|Italy|Sweden|Latvia|Belgium|Czech Republic|Portugal and Germany)$')]
l=l.merge(pd.read_csv(V/'traits.csv')).drop_duplicates(['bat','order','prey'])
l=l[~l.order.isin(['Araneae','Opiliones','Isopoda'])]
s=pd.read_csv('size_counts.csv').query("project=='Apennines'")
out=[];profiles=[];rng=np.random.default_rng(7001)
species=pd.read_csv('height_species.csv').query("project=='Apennines' and mid==mid")
modes=[]
for omit in [[],['orgyia antiqua'],['eilema caniola'],['orgyia antiqua','eilema caniola']]:
 q=species[~species.prey.isin(omit)].copy()
 # mean size contrast on plots with both strata sampled and matched moths present
 q['mm']=q.n*q.mid
 a=q.groupby(['unit','layer'])[['n','mm']].sum()
 k=a.groupby('unit').n.min()>0;a=a.loc[a.index.get_level_values(0).isin(k[k].index)]
 a['big']=a.mm/a.n;a['small']=0.
 modes.append((('continuous_'+'+'.join(omit),0),a.reset_index()))
for (metric,cut),d in modes+list(s.groupby(['metric','cut'])):
 t=d.pivot(index='unit',columns='layer',values=['big','small','n'])
 delta=lambda a:np.log((t[a]['upper']+.5)/(t[a]['lower']+.5))
 g=(delta('big')-delta('small')).rename('contrast')
 if metric.startswith('continuous'):g=(t.big.upper-t.big.lower).rename('contrast')
 y=b.merge(g,on='unit');y['total']=y.unit.map(delta('n'))
 info=[metric,cut,*([np.nan]*4 if metric.startswith('continuous') else [t.big.upper.sum(),t.small.upper.sum(),t.big.lower.sum(),t.small.lower.sum()]),sum(g>0),sum(g<0),g.mean()]
 profiles.append(y.assign(metric=metric,cut=cut))
 for scope,q in [('all',l),('moth',l.query("order=='Lepidoptera'"))]:
  diet=q.groupby('bat').size_rank.agg(['mean','size']).reset_index().query('size>=3')
  z=y.merge(diet);z=z[z.groupby('bat').unit.transform('size')>=2]
  if len(z)==0:continue
  for col in ['mean','peak_frequency_khz','aspect_ratio']:
   # Stable species and plot effects, plus species-trait interaction with total count contrast
   f=z[col] if col=='mean' else np.log(z[col])
   C=np.c_[pd.get_dummies(z[['bat','unit']],dtype=float),f*z.total]
   A=np.eye(len(z))-C@np.linalg.pinv(C);v=A@z.y.values
   ix=g.index.get_indexer(z.unit)
   G=np.column_stack([g.values]+[rng.permutation(g.values) for _ in range(4999)])
   X=A@(f.values[:,None]*G[ix])
   if np.linalg.norm(X[:,0])<1e-7 or np.linalg.matrix_rank(A,tol=1e-7)<3:continue
   rho=v@X/(np.linalg.norm(v)*np.maximum(1e-10,np.linalg.norm(X,axis=0)))
   out.append(info+[scope,col,len(z),z.bat.nunique(),z.unit.nunique(),np.linalg.matrix_rank(A,tol=1e-7)-1,rho[0],np.mean(abs(rho)>=abs(rho[0])-1e-10)])
pd.DataFrame(out,columns='metric cut bigU smallU bigL smallL positive negative mean_contrast diet predictor rows bats plots residual_df r p_shuffle_plot'.split()).to_csv('local.csv',index=False)
pd.concat(profiles).to_csv('local_rows.csv',index=False)
# species dyads: difference, not signed rank. Keep species profile fixed across forests.
rows=[];summ=[]
v=pd.read_csv(V/'bridge_rows.csv')
allb=pd.read_csv(P.parent/'outputs/forest_observed_two_layer.csv').query("method=='acoustic'").merge(pd.read_csv(P/'bat_traits.csv.gz').rename(columns={'accepted_key':'bat'}))
cc=['mass_g','peak_frequency_khz','aspect_ratio']
allb=allb.dropna(subset=cc)
allb=allb[allb.groupby('forest').bat.transform('size')>=3]
allb.to_csv('expanded.csv',index=False)
for minimum,w in list(v.groupby('minimum'))+[('complete_traits',allb)]:
 for omit in ['none']+sorted(w.forest.unique()):
  z=w[w.forest!=omit];u=z.drop_duplicates('bat').set_index('bat')
  pairs=[]
  for forest,a in z.groupby('forest'):
   for i,j in itertools.combinations(a.itertuples(),2):
    pairs.append([forest,i.bat,j.bat,abs(i.upper_share-j.upper_share)])
  p=pd.DataFrame(pairs,columns=['forest','left','right','height_gap'])
  a=u.index.get_indexer(p.left);b=u.index.get_indexer(p.right)
  wt=1/np.sqrt(p.groupby('forest').left.transform('size').values)
  X=pd.get_dummies(p.forest,dtype=float).values*wt[:,None]
  R=(np.eye(len(p))-X@np.linalg.pinv(X))*wt[None,:];Y=R@p.height_gap.values
  for c in (cc if minimum=='complete_traits' else ['mean']+cc):
   x=u[c].values if c=='mean' else np.log(u[c].values)
   Q=np.column_stack([x]+[rng.permutation(x) for _ in range(4999)])
   D=abs(Q[a]-Q[b]);p[c+'_gap']=D[:,0];D=R@D
   r=Y@D/(np.linalg.norm(Y)*np.linalg.norm(D,axis=0))
   summ.append([minimum,omit,c,len(u),len(p),p.forest.nunique(),p.groupby('forest').size().gt(1).sum(),r[0],np.mean(abs(r)>=abs(r[0])-1e-10)])
  if omit=='none':rows.append(p.assign(minimum=minimum))
pd.concat(rows).to_csv('pairs.csv',index=False)
pd.DataFrame(summ,columns='min omit predictor bats dyads forests informative r p'.split()).to_csv('macro.csv',index=False)
