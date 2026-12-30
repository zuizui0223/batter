import pandas as pd,numpy as np
rng=np.random.default_rng(113)
T=pd.read_csv('../forest31_stage_v5/inputs/bat_traits.csv.gz').rename(columns={'accepted_key':'bat'})
T=T[['bat','digit3_over_digit5','mass_g','diet_fruit_pct']].dropna(subset=['digit3_over_digit5','mass_g'])
T['genus']=T.bat.str.split('_').str[0]
F=pd.read_csv('../forest31_3dsdm_v1/inputs/diet_training_units.csv').query("mode=='stature'").rename(columns={'bat_key':'bat','log_stature':'y'}).merge(T)
N=pd.read_csv('../../database/tables/food_links.csv.gz').query("source=='NeoBat interactions' and growth_form in ['Tree','Shrub']").rename(columns={'accepted_key':'bat','study':'unit'}).merge(T)
N=N.drop_duplicates(['bat','unit','food']);N['y']=(N.growth_form=='Tree').astype(float)
N=N.groupby(['unit','bat']).agg(y=('y','mean'),n_matched=('food','size')).reset_index().merge(T)
B=pd.read_csv('../../database/tables/food_links.csv.gz').query("source=='seed-dispersal networks (B64C)'").rename(columns={'accepted_key':'bat'})
B['plant']=B.food.str.lower().str.strip();B['unit']=B.study+'|'+B.lat.astype(str)+'|'+B.lon.astype(str)
B=B.merge(pd.read_csv('../forest31_inventory_v2/inputs/tallo_species_height.csv')).drop_duplicates(['bat','unit','plant'])
B['y']=np.log(B.height_m)
B=B.groupby(['unit','bat']).agg(y=('y','mean'),n_matched=('plant','size')).reset_index().merge(T)
results=[];out=[]
for name,D in [('GIFT',F),('NeoBat_tree',N),('Tallo',B)]:
 D=D.copy();D['panel']=name;out.append(D)
 for mode in ['pooled','site','pooled_2units','site_2plants','pooled_fruit','site_fruit']:
  q=D.copy()
  if 'fruit' in mode:q=q[q.diet_fruit_pct>=50]
  if '2plants' in mode:q=q[q.n_matched>=2]
  if '2units' in mode:q=q[q.groupby('bat').unit.transform('size')>=2]
  if mode.startswith('pooled'):q=q.groupby('bat').y.mean().reset_index().merge(T);q['unit']='all'
  q=q[q.groupby('unit').bat.transform('nunique')>=2]
  if q.bat.nunique()<5:continue
  s=q.drop_duplicates('bat').reset_index(drop=True);idx=s.set_index('bat').index.get_indexer(q.bat)
  w=1/np.sqrt(q.groupby('unit').bat.transform('size').values)
  for adj in ['rank','mass','mass_genus']:
   C=pd.get_dummies(q.unit,dtype=float).values
   if adj!='rank':C=np.c_[C,np.log(q.mass_g)]
   if adj=='mass_genus':C=np.c_[C,pd.get_dummies(q.genus,dtype=float)]
   C=C*w[:,None]
   if len(q)-np.linalg.matrix_rank(C)<3:continue
   M=(np.eye(len(q))-C@np.linalg.pinv(C))*w[None,:]
   y=M@(q.y.rank().values if adj=='rank' else q.y.values)
   a=s.digit3_over_digit5.rank().values if adj=='rank' else np.log(s.digit3_over_digit5.values)
   z=M@np.eye(len(s))[idx]
   def fit(x):
    v=z@x
    return (y@v)/(np.linalg.norm(y)*np.maximum(np.linalg.norm(v,axis=0),1e-10))
   obs=fit(a);P=a[np.argsort(rng.random((len(a),9999)),axis=0)]
   W=np.tile(a[:,None],(1,9999))
   for g in s.groupby('genus').indices.values():W[g]=a[g][np.argsort(rng.random((len(g),9999)),axis=0)]
   test=lambda r:(1+sum(abs(r-r.mean())>=abs(obs-r.mean())-1e-10))/10000
   results.append([name,mode,adj,len(s),s.genus.nunique(),len(q),q.unit.nunique(),obs,test(fit(P)),test(fit(W))])
pd.concat(out).to_csv('food_units.csv',index=False)
r=pd.DataFrame(results,columns='source scale adjustment bats genera profiles units r p_free p_genus'.split())
r.to_csv('fruit.csv',index=False)
print(r.query("scale in ['pooled','site']").round(4).to_string(index=False))
