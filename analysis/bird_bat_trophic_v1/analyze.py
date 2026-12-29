from pathlib import Path
import pandas as pd,numpy as np,re,hashlib,json
P=Path(__file__).resolve().parent; R=P.parents[1]; A=R.parent/'artifacts/bird_bat_niche_v1'; F=R.parent/'artifacts/fruit_niche_v1'
rng=np.random.default_rng(20261229)
def key(x):
 if pd.isna(x):return None
 x=str(x).strip().replace('_',' ').lower()
 m=re.fullmatch(r'([a-z]+) ([a-z]+(?:-[a-z]+)?)',x)
 return x if m and m[2] not in ('sp','spp','cf','aff','indet','unknown','morphospecies','nov','spec') else None
def positive(x): 
 x=pd.to_numeric(x,errors='coerce');return x.where(x>0)
def unique_median(x):return np.median(x.dropna().unique()) if x.notna().any() else np.nan
def save(d,n):d.to_csv(P/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
s=pd.concat([pd.DataFrame(json.loads(f.read_text())) for f in sorted(F.glob('gift_species_*.json'))],ignore_index=True)
h=pd.concat([pd.DataFrame(json.loads(f.read_text())) for f in sorted(F.glob('gift_height_*.json'))],ignore_index=True)
assert len(s)==371239 and s.work_ID.is_unique and len(h)==70231 and h.work_ID.is_unique
h=h.merge(s[['work_ID','work_species']],on='work_ID',validate='one_to_one');h['plant']=h.work_species.map(key);h['stature']=positive(h.trait_value);h=h[h.plant.notna()&h.stature.notna()&~h.plant.duplicated(keep=False)].set_index('plant').stature
p=pd.read_excel(F/'fruit.xlsx',sheet_name='dataset');p['plant']=p['GEN_ sp.'].map(key);p['pizo']=positive(p.FRDIAM)
p=p[p.plant.notna()&p.SOURCE.notna()].groupby(['plant','SOURCE']).pizo.median().groupby('plant').median()
a=pd.read_csv(A/'atlantic.csv',encoding='latin1',low_memory=False)
assert len(a)==8320
a['guild']=np.select([a.Frug_Class.eq('Aves'),a.Frug_Order.eq('Chiroptera')],['bird','bat'],'other')
a=a[a.guild.ne('other')&a['Type of Interaction'].eq('Mutualistic')].copy();assert len(a)==6971
a['animal']=a.Frugivore_Species.map(key);a['plant']=a.Plant_Species.map(key)
a=a[a.animal.notna()&a.plant.notna()].copy()
for c,z in [('fruit','fruit_diameter'),('seed','seed_diameter'),('mass','Frug_Body_Mass'),('gape','Frug_Mean_Gape_Size')]:a[c]=positive(a[z])
plant=a.groupby('plant')[['fruit','seed']].agg(unique_median)
colors=a.groupby('plant').Fruit_color.agg(lambda x: x.dropna().unique()[0] if x.dropna().nunique()==1 else np.nan)
plant['green_brown']=colors.map(lambda x: float(x in ['green','brown']) if pd.notna(x) else np.nan)
animal=a.groupby(['guild','animal'])[['mass','gape']].agg(unique_median).reset_index()
animal['gape_inclusive']=animal.gape;animal.loc[animal.animal.eq('carollia castanea'),'gape']=np.nan
T=pd.read_csv(R/'database/tables/traits.csv.gz').set_index('accepted_key'); assert T.index.is_unique
for n,c in [('finger','digit3_over_digit5'),('ar','aspect_ratio'),('peak','peak_frequency_khz')]:
 animal[n]=animal.animal.str.replace(' ','_').map(positive(T[c])).where(animal.guild.eq('bat'))
# Exact study and named site; otherwise explicit coordinates; never silently pool missing sites.
a['study']=a['Study reference'];a['site']=a.Study_Location
miss=a.site.isna()&a.Latitude.notna()&a.Longitude.notna()
a.loc[miss,'site']=a.loc[miss,'Latitude'].astype(str)+','+a.loc[miss,'Longitude'].astype(str)
a=a[a.study.notna()&a.site.notna()].copy();a['unit']=a.study+'|'+a.site
a['method']=a.Study_Method
base=['guild','study','unit','animal']
a=a[base+['plant','method']].drop_duplicates(base+['plant']).merge(plant,left_on='plant',right_index=True,validate='many_to_one').merge(animal,on=['guild','animal'],validate='many_to_one')
a=a.join(h,on='plant').join(p,on='plant');a['ratio']=a.fruit/a.gape;a['ratio_inclusive']=a.fruit/a.gape_inclusive
for c in ['ratio','ratio_inclusive']:a[c+'_exceed']=a[c].map(lambda x:float(x>1) if pd.notna(x) else np.nan)
a['fruit_seed_ratio']=a.fruit/a.seed
a['dataset']='ATLANTIC';a['realm']='Neotropic'
# Avian global benchmark: no use of potential/nonobserved edges or imputed diameter in main.
v=pd.read_csv(A/'avian_network.csv');assert set(v.Interaction_observed.unique())=={0,1}; print("avian downloaded rows and observed",len(v),v.Interaction_observed.sum(),flush=True)
v=v[v.Interaction_observed.eq(1)].copy();v['animal']=v.bird.map(key);v['plant']=v.plant.map(key)
v=v[v.animal.notna()&v.plant.notna()].copy();v['study']=v.net;v['unit']=v.net;v['guild']='bird';v['dataset']='AVIAN'
e=pd.read_csv(A/'avian_env.csv').set_index('id');v['realm']=v.net.map(e.realm)
b=pd.read_csv(A/'avian_bird_traits.csv');b['animal']=b.bsp.map(key);b=b[b.animal.notna()&~b.animal.duplicated(keep=False)].set_index('animal')
for n,c in [('mass','Body_mass'),('beak','Beak_width'),('kipps','Kipps')]:v[n]=v.animal.map(positive(b[c]))
f=pd.read_excel(A/'avian_full.xlsx',sheet_name='Fruit traits');f['plant']=f.spp.map(key);f=f[f.plant.notna()&~f.plant.duplicated(keep=False)].set_index('plant')
v['fruit_inclusive']=v.plant.map(positive(f.diam));v['fruit']=v.plant.map(positive(f.diam).where(f.Imputed_diam.eq(0)));v=v.join(h,on='plant').join(p,on='plant');v['method']='network'
v=v.drop_duplicates(base+['plant'])
# join outcome-specific profiles; exact unique plant links.
L=pd.concat([a,v],ignore_index=True)
cols=['dataset','guild','study','unit','animal','realm'];end=['fruit','fruit_inclusive','seed','stature','pizo','green_brown','ratio','ratio_inclusive','ratio_exceed','ratio_inclusive_exceed','fruit_seed_ratio']
C=[];Q=[]
for (ds,g),d in L.groupby(['dataset','guild']):
 for z in end:
  m=d[d[z].notna()].copy()
  if m.empty:continue
  C.append([ds,g,z,len(d),d.animal.nunique(),d.plant.nunique(),d.study.nunique(),d.unit.nunique(),len(m),m.animal.nunique(),m.plant.nunique(),m.study.nunique(),m.unit.nunique()])
  m['value0']=m[z] if z.endswith('exceed') or z=='green_brown' else np.log(m[z])
  k=d.groupby(cols).agg(total=('plant','nunique'),method=('method',lambda x:x.iloc[0] if x.nunique()==1 else 'mixed')).reset_index()
  m=m.groupby(cols).agg(known=('plant','nunique'),value=('value0','mean')).reset_index()
  k=k.merge(m,on=cols,how='inner');k['coverage']=k.known/k.total;k['endpoint']=z;Q.append(k)
C=pd.DataFrame(C,columns=['dataset','guild','endpoint','links','animals','plants','studies','units','matched_links','matched_animals','matched_plants','matched_studies','matched_units']);save(C,'coverage.csv')
Q=pd.concat(Q,ignore_index=True)
traits=['mass','gape','gape_inclusive','finger','ar','peak','beak','kipps']
D=L.groupby(['dataset','guild','animal'])[traits].agg(unique_median).reset_index()
Q=Q.merge(D,on=['dataset','guild','animal'],validate='many_to_one');Q['genus']=Q.animal.str.split().str[0]
save(Q,'profiles.csv.gz')
# Summaries equal species weights. Each within-species profile equal unit weight.
S=[]
for label,n,c in [('primary',3,.25),('strict',5,.5)]:
 for (ds,g,z),d in Q[(Q.known>=n)&(Q.coverage>=c)].groupby(['dataset','guild','endpoint']):
  for scope,dd in [('all',d),('mass_10_100',d[d.mass.between(10,100)]),('networks',d[d.method.isin(['Network study','network'])]),('network_mass_10_100',d[d.method.isin(['Network study','network'])&d.mass.between(10,100)]),('Neotropic',d[d.realm.eq('Neotropic')])]:
   if not len(dd):continue
   q=dd.groupby('animal').value.mean()
   val=q if z=='green_brown' or z.endswith('exceed') else np.exp(q)
   S.append([ds,g,z,label,scope,len(dd),dd.study.nunique(),dd.unit.nunique(),len(q),val.mean(),val.median(),val.quantile(.25),val.quantile(.75)])
save(pd.DataFrame(S,columns=['dataset','guild','endpoint','panel','scope','profiles','studies','units','species','species_mean','species_median','q25','q75']),'summaries.csv')
# Unit weighted fixed effects. Permute same species' full predictor vectors jointly; report mutable species.
def fit(d,focus,controls,group='unit',min_group=3,perms=999):
 cols=[focus]+controls
 d=d.dropna(subset=cols+['value']).copy();d=d[d[cols].gt(0).all(axis=1)]
 d=d[d.groupby(group).animal.transform('nunique')>=min_group].copy().reset_index(drop=True)
 info={'profiles':len(d),'units':d[group].nunique(),'studies':d.study.nunique(),'species':d.animal.nunique()}
 if info['studies']<3 or info['species']<6:return {**info,'status':'insufficient'}
 sp=d.drop_duplicates('animal').set_index('animal');ix=sp.index.get_indexer(d.animal);x=np.log(sp[cols].to_numpy());y=d.value.to_numpy();u=pd.factorize(d[group])[0];cnt=np.bincount(u);w=1/np.sqrt(cnt[u])
 def center(z):
  z=np.asarray(z)
  if z.ndim==1:return (z-np.bincount(u,weights=z)[u]/cnt[u])*w
  return np.column_stack([center(z[:,j]) for j in range(z.shape[1])])
 Y=center(y)
 def coef(z,mask=None):
  X=center(z[ix]); xx=X if mask is None else X[mask]; yy=Y if mask is None else Y[mask]
  if np.linalg.matrix_rank(xx)<len(cols):return np.nan
  return np.linalg.lstsq(xx,yy,rcond=None)[0][0]
 obs=coef(x)
 if not np.isfinite(obs):return {**info,'status':'rank deficient'}
 loo=np.array([coef(x,d.study.ne(t).to_numpy()) for t in d.study.unique()]);loo=loo[np.isfinite(loo)]
 rev={**info,'status':'fit','beta':obs,'delete_study_min':min(loo) if len(loo) else np.nan,'delete_study_max':max(loo) if len(loo) else np.nan}
 for kind in ['species','genus']:
  gr=[np.arange(len(sp))] if kind=='species' else [np.asarray(g) for g in sp.groupby('genus').indices.values() if len(g)>1]
  rev['mutable_'+kind]=sum(map(len,gr))
  if not gr:continue
  z=[]
  for _ in range(perms):
   i=np.arange(len(sp))
   for g in gr:i[g]=rng.permutation(g)
   z.append(coef(x[i]))
  z=np.asarray(z);z=z[np.isfinite(z)]
  rev['p_'+kind]=(1+np.sum(np.abs(z)>=abs(obs)-1e-12))/(len(z)+1)
  rev['perm_'+kind]=len(z)
 return rev
rows=[]
for lab,n,c in [('primary',3,.25),('strict',5,.5)]:
 for (ds,g),d in Q[(Q.known>=n)&(Q.coverage>=c)].groupby(['dataset','guild']):
  scopes=[('all',d),('mass_10_100',d[d.mass.between(10,100)])] if ds=='ATLANTIC' else [('all',d),('Neotropic',d[d.realm.eq('Neotropic')])]
  for scope,dd in scopes:
   specs=[('fruit','gape'),('seed','gape'),('stature','gape'),('pizo','gape')] if ds=='ATLANTIC' else [('fruit','beak'),('fruit_inclusive','beak'),('stature','kipps'),('pizo','beak')]
   if g=='bat':specs += [(z,t) for z in ['fruit','stature'] for t in ['finger','ar','peak']]
   for z,t in specs:
    result=fit(dd[dd.endpoint.eq(z)],t,['mass'])
    rows.append({'dataset':ds,'guild':g,'panel':lab,'scope':scope,'endpoint':z,'trait':t,**result})
# Cross-source capture bridge: species-level diet means, capture forest conditional. Proxy, not same-time.
vb=pd.read_csv(R/'analysis/continuous_fruit_niche_v1/capture_profiles.csv');vb['animal']=vb.bat.str.replace('_',' ');vb['study']=vb.forest;vb['unit']=vb.forest
for z in ['fruit','seed','stature','ratio']:
 d=Q[(Q.dataset=='ATLANTIC')&(Q.guild=='bat')&(Q.endpoint==z)&(Q.known>=3)&(Q.coverage>=.25)]
 t=d.groupby('animal').agg(logdiet=('value','mean'),mass=('mass','first'),genus=('genus','first')).reset_index();t['diet']=np.exp(t.logdiet)
 x=vb.merge(t,on='animal');x['value']=x.upper
 rows.append({'dataset':'CAPTURE_BRIDGE','guild':'bat','panel':'primary','scope':'all','endpoint':'upper_capture_fraction','trait':z,**fit(x,'diet',['mass'],min_group=2)})
results=pd.DataFrame(rows)
save(results,'associations.csv')
mix=a.groupby(['study','unit']).guild.nunique();mi=mix[mix==2].reset_index()[['study','unit']]
# Post-result exploratory mixed-unit diagnostic, not an independent common-period panel.
mixedQ=Q.merge(mi,on=['study','unit'])
ms=[]
for (g,z),d in mixedQ[(mixedQ.known>=3)&(mixedQ.coverage>=.25)].groupby(['guild','endpoint']):
 q=d.groupby('animal').value.mean()
 val=q if z=='green_brown' or z.endswith('exceed') else np.exp(q)
 ms.append([g,z,len(q),val.median(),val.mean()])
save(pd.DataFrame(ms,columns=['guild','endpoint','species','species_median','species_mean']),'mixed_profiles.csv')
save(a.merge(mi,on=['study','unit']).groupby(['study','unit','guild']).agg(links=('plant','size'),species=('animal','nunique'),plants=('plant','nunique')).reset_index(),'mixed_units.csv')
print(C.to_string(index=False))
print(results[(results.panel=='primary')&(results.scope=='all')].to_string(index=False))
