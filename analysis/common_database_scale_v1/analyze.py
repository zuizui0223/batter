from pathlib import Path
import pandas as pd,numpy as np,hashlib
P=Path(__file__).resolve().parent; A=P.parents[1].parent/'artifacts/common_database_scale_v1'
R=P.parents[1]
# Prefer existing repo outputs, falling back to byte-identical checked local copies.
inputs={'vertical_profiles.csv.gz':('global_observed_niche_bridge_v1','1dc2d4ed16c12c7fea521181827af11a0e0199a1'),'observed_three_axis_matrix.csv.gz':('global_observed_niche_bridge_v1','bf26b2f0d3f418f5ae1ed65b373b45718dd5b5b0'),'extended_resource_matrix.csv.gz':('global_resource_extension_africa_v1','9c588a1e32f5df3c1129ce8e935dd1d172d00459')}
def read(name):
 folder,sha=inputs[name];path=R/'analysis'/folder/'outputs'/name
 if not path.exists():path=A/name
 b=path.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\x00'+b).hexdigest()==sha, name
 return pd.read_csv(path)
V=read('vertical_profiles.csv.gz');M=read('observed_three_axis_matrix.csv.gz');E=read('extended_resource_matrix.csv.gz')
assert len(M)==len(E)==1476 and M.bat.is_unique and E.accepted_key.is_unique and len(V)==635
assert V.bat.eq(V.accepted_key).all() and not V.duplicated(['unit','bat']).any()
assert V.upper_share.between(0,1).all() and V.effort_lower.gt(0).all() and V.effort_upper.gt(0).all()
assert np.allclose(V.upper_share,(V.upper/V.effort_upper)/(V.upper/V.effort_upper+V.lower/V.effort_lower))
d=V.merge(M,on='bat',validate='many_to_one').merge(E[['accepted_key','neobat_original|fruit|tree|primary|mean']],on='accepted_key',validate='many_to_one')
for c in ['mass_g','digit3_mm','digit5_mm','peak_frequency_khz']:d['log_'+c]=np.log(d[c].where(d[c]>0))
cl=['bio1_mean','bio4_mean','bio12_mean','bio15_mean'];mass=['log_mass_g'];tr=['log_digit3_mm','log_digit5_mm','log_peak_frequency_khz']
foodspec=[
 ('fricke_tree','fruit',['fricke:tree_or_palm_resource']),('neobat_tree','fruit',['neobat_original|fruit|tree|primary|mean']),
 ('fricke_width','fruit',['fricke:log_fruit_width_mm_resource']),('fricke_plant_family','fruit',[f'plant_fricke_positive_family_food_PC{i}' for i in range(1,4)]),
 ('arthropod_order','insect',[f'arthropod_order_food_PC{i}' for i in range(1,4)]),('arthropod_family','insect',[f'arthropod_prey_family_food_PC{i}' for i in range(1,4)])]
d=d[d.climate_primary.eq(True)&d.diet_certainty.eq('certainty ABC')].copy()
def prep(q, f, traits):
 q=q.dropna(subset=mass+cl+f+(tr if traits else []));q=q[q.groupby('unit').bat.transform('nunique')>=2].copy()
 return q
def stats(q,food,pc1,traits,gate=True):
 q=q[q.groupby('unit').bat.transform('nunique')>=2].copy()
 nsp=q.bat.nunique();nf=q.landscape_id.nunique();nu=q.unit.nunique()
 info=dict(rows=len(q),species=nsp,forests=nf,units=nu)
 if nsp<10 or nf<4:return {**info,'status':'coverage'}
 # equal forest, equal unit within forest, equal species within unit
 uf=q[['landscape_id','unit']].drop_duplicates();uweight=uf.groupby('landscape_id').unit.nunique()
 w=(1/q.landscape_id.map(uweight)/q.groupby('unit').bat.transform('size')).to_numpy()**.5
 def centre(x):
  x=np.asarray(x,float);one=x.ndim==1;x=x[:,None] if one else x
  df=pd.DataFrame(x,index=q.index);z=(df-df.groupby(q.unit).transform('mean')).to_numpy()*w[:,None]
  return z[:,0] if one else z
 # effective rank of observed species contrasts; conservative useful support, not independent sample size
 I=pd.get_dummies(q.bat,dtype=float).to_numpy();rank=np.linalg.matrix_rank(centre(I));info['contrast_rank']=rank
 # standardize each predictor over distinct included species
 sp=q.drop_duplicates('bat').set_index('bat')
 def Z(cols):
  x=sp[cols];sd=x.std(ddof=0).replace(0,np.nan);x=(x-x.mean())/sd
  if x.isna().any().any():return None
  return x.loc[q.bat].to_numpy()
 C=Z(cl);F=Z(food);B=Z(mass);T=Z(tr) if traits else None
 if any(x is None for x in [C,F,B]+([T] if traits else [])):return {**info,'status':'constant'}
 if pc1:
  v=sp[cl];v=(v-v.mean())/v.std(ddof=0);u,s,h=np.linalg.svd(v.to_numpy(),full_matrices=False);C=C@h[0][:,None]
  F=F[:,:1]
 Y=centre(q.upper_share.to_numpy());B=centre(B);C=centre(C);F=centre(F);T=centre(T) if traits else None
 blocks={'base':B,'climate':C,'food':F};blocks.update({'trait':T} if traits else {})
 def RSS(keys):
  X=np.column_stack([blocks[k] for k in keys]);r=np.linalg.matrix_rank(X);rss=float(np.sum((Y-X@np.linalg.lstsq(X,Y,rcond=None)[0])**2))
  return rss,r,X.shape[1],np.linalg.cond(X)
 fullkeys=list(blocks);rf,k,p,cond=RSS(fullkeys);r0,b0,_,_=RSS(['base'])
 info.update(full_rank=k,full_predictors=p,condition=cond)
 if k<p or rank-k<3 or r0<=1e-14:return {**info,'status':'rank'}
 rc,kc,_,_=RSS(['base','climate']);rr,kr,_,_=RSS(['base','food']);rnc,knc,_,_=RSS([j for j in fullkeys if j!='climate']);rnf,knf,_,_=RSS([j for j in fullkeys if j!='food'])
 def adj(rss,k):return 1-(rss/(rank-k))/(r0/(rank-b0))
 ret={**info,'status':'fit','full_adj_gain':adj(rf,k),'climate_adj_gain':adj(rc,kc),'food_adj_gain':adj(rr,kr),'climate_base_partial':1-rc/r0,'food_base_partial':1-rr/r0,'climate_unique':1-rf/rnc,'food_unique':1-rf/rnf,'climate_unique_adj':adj(rf,k)-adj(rnc,knc),'food_unique_adj':adj(rf,k)-adj(rnf,knf)}
 ret['food_minus_climate_adj']=ret['food_adj_gain']-ret['climate_adj_gain']
 if traits:
  rnt,knt,_,_=RSS([j for j in fullkeys if j!='trait']);ret['trait_unique']=1-rf/rnt;ret['trait_unique_adj']=adj(rf,k)-adj(rnt,knt)
 # same-row conditional coefficient for one-dimensional measured resource (SD units)
 if len(food)==1:
  X=np.column_stack([blocks[k] for k in fullkeys]);focus=B.shape[1]+C.shape[1];ret['food_beta']=np.linalg.lstsq(X,Y,rcond=None)[0][focus]
 return ret
out=[];membership=[];deletion=[]
for n in [5,10]:
 for source,g,food in foodspec:
  for method in ['capture','acoustic']:
   a=d[d.n.ge(n)&d.guild.eq(g)&d.method.eq(method)]
   for fflag in [False,True]:
    q=prep(a,food,fflag)
    for mode in ['full','equal_1d']:
     info=dict(source=source,guild=g,method=method,nmin=n,traits=fflag,mode=mode)
     res=stats(q,food,mode=='equal_1d',fflag);out.append({**info,**res})
     if res['status']!='fit':continue
     for z in q[['bat','landscape_id','unit','genus']].to_dict('records'):membership.append({**info,**z})
     for b in ['landscape_id','genus']:
      for code in q[b].unique():
       r=stats(q[q[b]!=code],food,mode=='equal_1d',fflag)
       deletion.append({**info,'drop_type':b,'drop_id':code,**r})
out=pd.DataFrame(out);out.to_csv(P/'matched_comparisons.csv',index=False);pd.DataFrame(membership).to_csv(P/'membership.csv.gz',index=False,compression={'method':'gzip','mtime':0});pd.DataFrame(deletion).to_csv(P/'deletions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print(out[(out.status=='fit')&(out.nmin==5)&(out['mode']=='full')][['source','method','species','forests','rows','traits','contrast_rank','climate_adj_gain','food_adj_gain','climate_unique','food_unique','food_beta','condition']].to_string(index=False))
print(out.status.value_counts())
