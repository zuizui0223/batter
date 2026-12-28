from pathlib import Path
import itertools,re
import numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent; R=O.parents[1]; D=R/'database/tables'
def read(f):return pd.read_csv(D/(f+'.csv.gz'),low_memory=False)
T=read('traits').set_index('accepted_key');S=read('species').set_index('accepted_key')
B=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
F=['finger','peak','band','mass']; diet=['diet_invertebrate_pct','diet_fruit_pct','diet_nectar_pct','diet_vertebrate_pct']
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])),'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
for v in pd.read_csv(R/'analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
 if v.key in U.index and pd.isna(U.loc[v.key,v.trait]):U.loc[v.key,v.trait]=v.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
scale=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0);U=(np.log(U)-scale.mean_log)/scale.sd_log
U=U.join(S[['family','genus']]).join(T[['foraging_group']+diet]).rename(columns={'foraging_group':'guild'})
a=read('forest_species');a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012',na=False)&a.value_kind.str.startswith('share')&a.method.isin(['capture','acoustic'])]
a=a.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].copy();a['block']=a.method+'|'+a.forest+'|'+a.panel
d=pd.read_csv(R/'analysis/niche_three_traits_v1/multilayer_profiles.csv').drop(columns=F+['family','genus'])
ds={'binary':a,'binary_n20':a[a.n>=20],'multi_all':d,'multi_effort':d[d.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])]}
ds={k:q.join(U,on='key').dropna(subset=['guild','family','genus']) for k,q in ds.items()}
cov=[];eff=[];pairrows=[]
def fit(q,cols,y,pair):
 if not pair:
  q=q[q.groupby('group').key.transform('size')>=2]
  z=q[cols+[y]]-q.groupby('group')[cols+[y]].transform('mean')
 else:z=q[cols+[y]]
 if not len(q):return None
 w=1/np.sqrt(q.groupby('forest').forest.transform('size').to_numpy());x=z[cols].to_numpy()*w[:,None];v=z[y].to_numpy()*w
 if np.linalg.matrix_rank(x,tol=1e-9)<len(cols):return None
 return np.linalg.lstsq(x,v,rcond=None)[0]
def analyze(q,lab,m,scope,spec,cols,y,pair=False):
 q=q.dropna(subset=cols+[y]).copy()
 if not pair:q=q[q.groupby('group').key.transform('size')>=2]
 sp=sorted(set(q.a)|set(q.b)) if pair else sorted(q.key.unique())
 nf=q.forest.nunique(); ns=len(sp);ng=q.group.nunique();npair=q.pair.nunique() if pair else np.nan
 b=fit(q,cols,y,pair)
 ok=bool(nf>=3 and ns>=10 and b is not None)
 cov.append([lab,m,scope,spec,y,len(q),nf,ns,ng,npair,ok])
 if not ok:return
 j=[]; ranges=[]
 for axis,ids in [('forest',q.forest.unique()),('species',sp)]:
  vals=[]
  for x in ids:
   xq=q[q.forest!=x] if axis=='forest' else q[(q.a!=x)&(q.b!=x)] if pair else q[q.key!=x]
   v=fit(xq,cols,y,pair)
   if v is not None:vals.append(v)
  if len(vals)!=len(ids):j.append(np.full(len(cols),np.nan));ranges.append((np.full(len(cols),np.nan),np.full(len(cols),np.nan)));continue
  vs=np.array(vals);j.append(np.sqrt((len(vs)-1)/len(vs)*((vs-vs.mean(0))**2).sum(0)));ranges.append((vs.min(0),vs.max(0)))
 se=np.maximum(j[0],j[1]);df=min(nf,ns)-1;ci=t.ppf(.975,df)*se
 for i,c in enumerate(cols):
  pv=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
  eff.append([lab,m,scope,spec,y,c,nf,ns,len(q),b[i],b[i]-ci[i],b[i]+ci[i],pv,ranges[0][0][i],ranges[0][1][i],ranges[1][0][i],ranges[1][1][i]])
mods={'joint':F,**{c+'_mass':[c,'mass'] for c in F[:3]}}
for lab,h0 in ds.items():
 for m in ['capture','acoustic']:
  h=h0[h0.method==m].copy()
  for tax in ['genus','family']:
   h['group']=h.block+'|'+h[tax]+'|'+h.guild
   for spec,cols in mods.items():
    for y in (['center','width'] if lab.startswith('multi') else ['center']):
     analyze(h,lab,m,tax+'_guild',spec,cols,y)
# Documented food labels; no species-level taxonomy reconciliation beyond exact labels.
food=read('food_links')
# Exclude non-binomial and poorly resolved descriptions. Plant vs prey separated by source kind.
food['category']=np.where(food.food_kind.str.startswith('plant',na=False),'plant',np.where(food.food_kind.str.contains('insect|arthropod|arachnid',case=False,na=False),'prey','other'))
food['label']=food.food.fillna('').str.strip().str.lower()
food=food[food.category.ne('other')&food.label.str.fullmatch(r'[a-z]+ [a-z][a-z-]+')&~food.label.str.endswith((' sp',' spp',' indet',' unidentified',' unknown',' cf',' aff'))]
foods=food.groupby(['accepted_key','category']).label.agg(set).to_dict()
sis=read('sister_species');sis=sis[sis.sister_trees>=500];sister={tuple(sorted([x.a_accepted,x.b_accepted])) for x in sis.itertuples() if pd.notna(x.a_accepted) and pd.notna(x.b_accepted)}
for m,h in ds['binary'].groupby('method'):
 for block,g in h.groupby('block'):
  for x,y in itertools.combinations(sorted(g.itertuples(),key=lambda r:r.key),2):
   if x.guild!=y.guild or x.family!=y.family:continue
   close=x.genus==y.genus
   share=[];joint_food=[]
   for cat in ['plant','prey']:
    xfood=foods.get((x.key,cat),set());yfood=foods.get((y.key,cat),set())
    if min(len(xfood),len(yfood))>=3:
     share.append(cat if xfood&yfood else '')
     joint_food.extend(sorted(xfood&yfood))
   diet_l1=sum(abs(getattr(x,c)-getattr(y,c)) for c in diet)
   pairrows.append(dict(method=m,forest=x.forest,block=block,group=block+'|'+x.family+'|'+x.guild,pair=x.key+'|'+y.key,a=x.key,b=y.key,guild=x.guild,family=x.family,congeneric=close,sister=(x.key,y.key) in sister,same_food=bool(any(share)),food_type='|'.join(v for v in share if v),shared_labels='|'.join(joint_food),diet_l1=diet_l1,center=x.center-y.center,**{c:getattr(x,c)-getattr(y,c) for c in F}))
pairs=pd.DataFrame(pairrows)
pairs.to_csv(O/'pairs.csv',index=False)
for m,q in pairs.groupby('method'):
 for tax,g in [('genus',q[q.congeneric]),('family',q)]:
  for scope,h in [('shared_food',g[g.same_food]),('similar_diet',g[g.diet_l1.le(20)]),('sister',g[g.sister])]:
   for spec,cols in mods.items():analyze(h,'binary',m,tax+'_'+scope,spec,cols,'center',True)
c=pd.DataFrame(cov,columns=['dataset','method','scope','spec','outcome','rows','forests','species','groups','unique_pairs','fit_gate'])
v=pd.DataFrame(eff,columns=['dataset','method','scope','spec','outcome','term','forests','species','rows','beta','lo','hi','p_approx','forest_delete_min','forest_delete_max','species_delete_min','species_delete_max'])
v['holm_primary']=np.nan
ids=v.index[(v.dataset=='binary')&(v.scope=='genus_guild')&(v.spec=='joint')&v.term.ne('mass')&v.p_approx.notna()]
ii=v.loc[ids].sort_values('p_approx').index
v.loc[ii,'holm_primary']=np.minimum(1,np.maximum.accumulate(v.loc[ii,'p_approx'].to_numpy()*np.arange(6,6-len(ii),-1))) if len(ii) else []
c.to_csv(O/'coverage.csv',index=False);v.to_csv(O/'effects.csv',index=False)
print(c[(c.dataset=='binary')&(c.spec=='joint')].to_string(index=False))
print(v[(v.dataset=='binary')&(v.spec=='joint')].to_string(index=False))
