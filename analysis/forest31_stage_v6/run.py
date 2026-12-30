from pathlib import Path
import numpy as np,pandas as pd,itertools
P=Path('../forest31_stage_v5');rng=np.random.default_rng(195)
L=pd.read_csv(P/'inputs/named_diet_links.csv.gz');T=pd.read_csv('traits.csv');H=pd.read_csv('height.csv.gz');F=pd.read_csv('flight.csv');F['order']='Lepidoptera'
V=pd.read_csv(P/'outputs/forest_observed_two_layer.csv').query("method=='acoustic'")
B=pd.read_csv(P/'inputs/bat_traits.csv.gz').rename(columns={'accepted_key':'bat'})
H['moment']=H.n*H.height_m
h=H.query("project=='Belgium'").groupby(['order','prey']).agg(n=('n','sum'),m=('moment','sum')).reset_index();h['height']=h.m/h.n
t=T.merge(F,how='outer').merge(h[['order','prey','height']],how='outer')
a=L.merge(t,on=['order','prey'],validate='m:1')
EU=a.unit.str.contains(r'Andriollo|Bourlat|\|(Spain|Portugal|France|Germany|Finland|UK|Southern Europe|Italy|Sweden|Latvia|Belgium|Czech Republic|Portugal and Germany)$'.replace('(','(?:'))
print('flight',F.males.sum(),F.merge(T).shape);print(h.assign(height=h.height.round(2)).to_string(index=False))
res=[];pan=[];reg=[];matched=[]
for name,d in [('Europe',a[EU]),('all',a),('EU_no_pronuba',a[EU&a.prey.ne('noctua pronuba')])]:
 for target in ['speed_ms','distance_m','height','size_rank','Dispersal_ability']:
  b=d.dropna(subset=[target]);x=b.drop_duplicates(['bat','order','prey']);q=x.groupby('bat')[target].agg(['mean','size']).reset_index()
  pan.append(q.assign(panel=name,trait=target))
  for m in [1,2,3,5]:
   u=q[q['size']>=m];z=V.merge(u);z=z[z.groupby('forest').bat.transform('size')>=2]
   res.append([name,target,m,len(b),b.prey.nunique(),len(u),len(z),z.forest.nunique(),z.bat.nunique()])
   if len(z):
    matched.append(z.assign(panel=name,trait=target,min_n=m))
   if m<2:continue
   for scope,g in [('vertical',z),('predator',u.merge(B))]:
    if scope=='vertical':features=['upper_share']
    else:features=['peak_frequency_khz','call_bandwidth_khz','aspect_ratio','wing_loading_N_m2','digit3_over_digit5']
    for f in features:
     w=g.dropna(subset=[f]+(['mass_g'] if scope=='predator' else [])).copy()
     if w.bat.nunique()<5:continue
     vals=w.drop_duplicates('bat').set_index('bat')['mean'];ii=vals.index.get_indexer(w.bat)
     if scope=='vertical':
      X=pd.get_dummies(w.forest,dtype=float).values;weight=1/np.sqrt(w.groupby('forest').bat.transform('size').values);y=w[f].values
     else:
      X=np.c_[np.ones(len(w)),np.log(w.mass_g)];weight=np.ones(len(w));y=np.log(w[f].values)
     W=X*weight[:,None];M=(np.eye(len(w))-W@np.linalg.pinv(W))*weight[None,:]
     A=np.column_stack([vals.values]+[rng.permutation(vals.values) for _ in range(1999)])
     v=M@A[ii];r=M@y;den=np.linalg.norm(v,axis=0)*np.linalg.norm(r);rho=(r@v)/np.where(den<1e-10,np.nan,den)
     if np.isfinite(rho[0]):reg.append([name,target,m,f,len(vals),len(w),rho[0],(np.abs(rho)>=abs(rho[0])-1e-10).sum()/np.isfinite(rho).sum()])
pd.DataFrame(res,columns=['panel','trait','min_n','links_before_filter','prey_before_filter','bats','records','forests','vertical_bats']).to_csv('support.csv',index=False)
pd.concat(pan).to_csv('profiles.csv',index=False);pd.concat(matched).to_csv('vertical.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(reg,columns=['panel','trait','min_n','response','bats','records','r','nominal_p']).to_csv('effects.csv',index=False)
# Same-study bat pairs. Hold diets and family composition fixed, shuffle traits of matched prey species once globally within each family.
rr=[]
for target in ['speed_ms','height','size_rank','Dispersal_ability']:
 d=a[EU].dropna(subset=[target]).copy();d['family']=d.family.fillna('Noctuidae') if target=='speed_ms' else d.family
 for minimum in [2,3]:
  s=d.groupby(['unit','bat']).prey.nunique();s=s[s>=minimum];s=s[s.groupby(level=0).transform('size')>=2]
  if not len(s):continue
  A=d.drop_duplicates(['order','prey']).reset_index(drop=True);A['id']=A.index
  mat=d.merge(A[['order','prey','id']],on=['order','prey']).pivot_table(index=['unit','bat'],columns='id',values=target,aggfunc='size',fill_value=0).reindex(index=s.index,columns=A.index,fill_value=0).values
  mat=mat/mat.sum(1,keepdims=True);U=s.index.get_level_values(0);D=np.tile(A[target].values[:,None],(1,2000))
  for ids in A.groupby(['order','family']).indices.values():
   D[ids,1:]=D[ids,1:][np.argsort(rng.random((len(ids),1999)),axis=0),np.arange(1999)]
  scores=mat@D;allg=[]
  for unit in U.unique():
   pairs=list(itertools.combinations(np.where(U==unit)[0],2));allg.append(np.mean([abs(scores[i]-scores[j]) for i,j in pairs],axis=0))
  v=np.mean(allg,axis=0);rr.append([target,minimum,len(s),s.index.get_level_values(1).nunique(),len(allg),v[0],v[1:].mean(),np.mean(v>=v[0]-1e-10),np.mean(v<=v[0]+1e-10)])
pd.DataFrame(rr,columns=['trait','minimum','profiles','bats','units','observed_gap','null_gap','p_greater','p_less']).to_csv('within_family.csv',index=False)
