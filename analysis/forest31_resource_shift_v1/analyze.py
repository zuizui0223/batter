"""Same-species forest contrasts; evidence grades are not pooled."""
import argparse,sqlite3,json
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).parent
p=argparse.ArgumentParser();p.add_argument('--db',required=True,type=Path);p.add_argument('--bridge',type=Path,default=P.parent/'forest31_macro_bridge_v1'/'outputs');p.add_argument('--out',type=Path,default=P/'outputs');a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
c=sqlite3.connect(a.db)
def q(t):return pd.read_sql_query('select * from '+t,c)
def save(x,n):
 x.to_csv(a.out/n,index=False)
 if n in ('within_species_membership.csv','within_species_pairs.csv','local_diet_ledger.csv'):
  # gzip mtime=0, reproducible compressed repository copy
  import gzip
  with open(a.out/(n+'.gz'),'wb') as fh:
   with gzip.GzipFile(filename='',mode='wb',fileobj=fh,mtime=0) as z:z.write((a.out/n).read_bytes())

v=pd.read_csv(a.bridge/'forest_species_bridge.csv.gz')
f=pd.read_csv(a.bridge/'forest31_coverage.csv');assert len(f)==31 and len(v)==360
s=q('species_master');canon=set(s.bat_key)
def norm(x):return str(x).lower().strip().replace('_',' ')
def key(x):return norm(x).replace(' ','_')
# Source-keyed original diet. Original supplied labels and distinct studies retained.
old=q('src_canonical_food_links')
named={'Itaya appendix 4':('Rio_Itaya','same_survey','2009-07 to 2009-12'),'Supi et al. 2026':('SaltoMorato','same_survey','2013-09 to 2014-08'),'Tavares 2007':('RioDoce','named_period_unverified','unknown'),'Munster 2008':('SaltoMorato','named_other_period','2007-12 to 2008-10'),'Rios-Blanco 2015':('Guacharacal','nearby_not_plot','unknown')}
rows=[]
for study,(forest,grade,period) in named.items():
 z=old[old.study.eq(study)]
 # nearby precise coordinate gate from previous bridge; title confirmed but not same forest.
 if study=='Rios-Blanco 2015':z=z[z.locality.eq('Betanci-Guacamayas')]
 if study=='Munster 2008':z=z[z.locality.eq('Brazil')&z.lat.between(-25.17,-25.16)&z.lon.between(-48.26,-48.24)]
 for r in z.itertuples():
  if r.food_kind!='plant' or r.bat_key not in canon:continue
  rows.append(dict(forest=forest,bat_key=r.bat_key,food=r.food,source=study,grade=grade,period=period,count=r.count))
# Carlos same *campaign period* but do not assume same plot/date or individual. 
cb=pd.read_csv(P.parent/'forest31_macro_bridge_v1/inputs/carlos_botelho_fruit_genus_links.csv')
for r in cb.itertuples():rows.append(dict(forest=r.forest,bat_key=r.bat_key,food=r.food,source=r.study,grade='same_period_named_plot_unverified',period=r.period,count=np.nan))
# Bernard exact source original-name crosswalk from the original BDFFP study; unresolved split taxa omitted.
z=q('src_canonical_layer_records');z=z[z.landscape_id.eq('BDFFP')&z.source_id.eq('A:capture_BDFFP')];x=z[['name_original','bat_key']].drop_duplicates().dropna()
xm=dict(zip(x.name_original.map(key),x.bat_key));xm['ectophylla_macconnelli']='mesophylla_macconnelli' # species-name synonym from same published survey
bd=pd.read_csv(P/'inputs/bdffp_diet_edges.csv');bd['bat_key']=bd.name_original.map(key).map(xm)
# Historical Pteronotus parnellii complex cannot be apportioned to local modern species.
bd.loc[bd.name_original.eq('Pteronotus parnellii'),'bat_key']=np.nan
save(bd,'bdffp_diet_keyed.csv')
for r in bd[bd.food_type.eq('fruit_or_seed')&bd.bat_key.notna()].itertuples():rows.append(dict(forest='BDFFP',bat_key=r.bat_key,food=r.food,source=r.source,grade='same_survey',period=r.period,count=np.nan))
m=pd.read_csv(P/'inputs/morro_diet_counts.csv')
for r in m[~m.food.eq('Arthropoda')].itertuples():rows.append(dict(forest=r.forest,bat_key=r.bat_key,food=r.food,source=r.source,grade='same_survey',period=r.period,count=r.count))
diet=pd.DataFrame(rows);diet=diet[diet.bat_key.isin(canon)].drop_duplicates(['forest','bat_key','food','source','grade','period','count']).copy();diet['food_key']=diet.food.map(norm)
# Exclude unidentified taxa at genus level. Genus summaries represent known maximum stature
# of documented plant species, NOT measured fruiting height. Dedup species in trait reference.
plant=q('src_fruit_links_178');plant=plant[plant.plant_height_m.gt(0)].copy();plant['food_key']=plant.plant.map(norm)
# Exclude confirmed focal local studies and original label families; genus lookup should not depend on focal food lists.
refn=plant[['study','locality']].fillna('').agg(' '.join,axis=1).str.lower()
plant=plant[~refn.str.contains('itaya|salto morato|salto_morato|moraes weber|bernard|rios-blanco|tavares 2007|carlos botelho|munster',regex=True)]
plant=plant[plant.food_key.str.match(r'^[a-z]+ [a-z]+$')&~plant.food_key.str.contains(r'\bsp\b|\bcf\b|\baff\b')].copy()
ph=plant.groupby('food_key').plant_height_m.median();ph=ph[ph.gt(0)]
ref=ph.rename('height_m').reset_index();ref['genus']=ref.food_key.str.split().str[0];ref['log_height']=np.log(ref.height_m)
gm=ref.groupby('genus').agg(genus_height=('log_height','median'),reference_species=('food_key','nunique'))
gm=gm[gm.reference_species.ge(2)]
diet['genus']=diet.food_key.str.split().str[0];diet['genus_stature']=diet.genus.map(gm.genus_height)
diet['exact_stature']=np.log(diet.food_key.map(ph));diet['genus_n_reference']=diet.genus.map(gm.reference_species)
save(diet,'local_diet_ledger.csv')
save(gm.reset_index(),'plant_genus_stature_reference.csv')
# Fixed same-method response and local diet changes. All-period analysis equally weights studies, not link counts.
scopes={'same_survey':['same_survey'],'same_period':['same_survey','same_period_named_plot_unverified'],'named_any_period':['same_survey','same_period_named_plot_unverified','named_other_period','named_period_unverified'],'named_and_nearby':['same_survey','same_period_named_plot_unverified','named_other_period','named_period_unverified','nearby_not_plot']}
modelrows=[];members=[];pairs=[];coefs=[]
def fit_within(d,term,y,tag,group='bat_key',forest_fe=False):
 d=d.dropna(subset=[term,y,group,'forest']).copy()
 d=d[d.groupby(group)[group].transform('size').ge(2)].copy().reset_index(drop=True)
 n,ns,nf=len(d),d[group].nunique(),d.forest.nunique()
 for r in d.itertuples():members.append(dict(model=tag,forest=r.forest,bat_key=r.bat_key,x=getattr(r,term),upper_share=getattr(r,y)))
 def model(zz):
  if len(zz)<3:return np.nan
  w=1/zz.groupby(group)[group].transform('size').to_numpy()
  x=zz[term].to_numpy();Y=zz[y].to_numpy()
  dm=pd.get_dummies(zz[group],dtype=float)
  if forest_fe:dm=pd.concat([dm,pd.get_dummies(zz.forest,dtype=float)],axis=1)
  X=dm.to_numpy(float);sw=np.sqrt(w)
  xx=x-X@np.linalg.lstsq(X*sw[:,None],x*sw,rcond=None)[0]
  yy=Y-X@np.linalg.lstsq(X*sw[:,None],Y*sw,rcond=None)[0]
  den=np.sum(w*xx**2)
  return np.sum(w*xx*yy)/den if den>1e-12 else np.nan
 b=model(d)
 for bat,z in d.groupby(group):
  z=z.sort_values('forest')
  for i in range(len(z)):
   for j in range(i+1,len(z)):
    A,B=z.iloc[i],z.iloc[j]
    pairs.append(dict(model=tag,bat_key=bat,forest_a=A.forest,forest_b=B.forest,dx=B[term]-A[term],dy=B[y]-A[y]))
 loo=[]
 for k in d.forest.unique():
  dz=d[d.forest.ne(k)];dz=dz[dz.groupby(group)[group].transform('size').ge(2)];loo.append(model(dz))
 # Small forest number => descriptive, no pseudo-replication inference. Count sign agreements per species, not independent pair p-values.
 pp=[r for r in pairs if r['model']==tag];p0=pd.DataFrame(pp)
 both=p0[(p0.dx.abs()>1e-10)&(p0.dy.abs()>1e-10)] if len(p0) else p0
 match=int((both.dx*both.dy>0).sum()) if len(both) else 0
 modelrows.append(dict(model=tag,n=n,species=ns,forests=nf,forest_FE=forest_fe,beta=b,pairs_with_nonzero_changes=len(both),concordant_pairs=match,leave_forest_finite=int(np.isfinite(loo).sum()),leave_forest_min=np.nanmin(loo) if np.isfinite(loo).any() else np.nan,leave_forest_max=np.nanmax(loo) if np.isfinite(loo).any() else np.nan,status='descriptive' if np.isfinite(b) else 'not_estimable'))
for scope,grades in scopes.items():
 z=diet[diet.grade.isin(grades)].copy()
 # Genus-level, equal distinct genera with known reference heights, minimum two genera per study (sensitivity one genus).
 for level,hcol,idcol in [('genus','genus_stature','genus'),('exact','exact_stature','food_key')]:
  h=z.dropna(subset=[hcol]).drop_duplicates(['forest','bat_key','source',idcol])
  h=h.groupby(['forest','bat_key','source']).agg(food_axis=(hcol,'mean'),taxa=(idcol,'nunique')).reset_index()
  for minimum in (1,2):
   x=h[h.taxa.ge(minimum)].groupby(['forest','bat_key']).agg(food_axis=('food_axis','mean'),n_sources=('source','nunique')).reset_index()
   d=v[v.method.eq('capture')&v.guild.eq('fruit')].merge(x,on=['forest','bat_key'],validate='one_to_one')
   for fe in (False,True):fit_within(d,'food_axis','upper_share',f'diet_{scope}_{level}_min{minimum}_fe{int(fe)}',forest_fe=fe)
# Structure-only comparison, never label as measured resources. Same bat and same method across different landscapes.
for guild in ('fruit','insect'):
 for method in ('capture','acoustic'):
  z=v[v.guild.eq(guild)&v.method.eq(method)].copy()
  fit_within(z,'upper_pavd_share','upper_share',f'structure_{guild}_{method}')
  fit_within(z,'rh99','upper_share',f'canopy_{guild}_{method}')
# Actual layer-specific insect quantity, native protocol preserved. Bavaria only taxa with row-sum and frequency verification.
b=pd.read_csv(P/'inputs/bavarian_insect_cells.csv');b=b[b.consistent.eq(True)].copy()
a1=q('apennines_resource')
resources=[]
for order in ['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']:
 for layer,zz in a1.groupby('Stratum'):
  resources.append(dict(forest='Apennines',source='Cistrone paired plot survey',order=order,scope='sampled order',area='interior',layer='upper' if layer=='canopy' else 'lower',count=zz[order].sum(min_count=1),effort=zz.n_traps.sum(),height_m=zz.Height_m.mean(),matched_bat_period=True,protocol='light trap (paired plot)'))
for order,zz in b.groupby('order'):
 for area,off in [('exterior_edge_type',0),('interior_edge_type',5)]:
  for layer,pos in [('upper',4),('lower',5)]:
   resources.append(dict(forest='Bavarian',source='Müller et al. 2007 Appendix 1-4',order=order,scope='saproxylic beetles+Elateridae / heteropterans / aculeates / neuropteroid taxa',area=area,layer=layer,count=zz[f'position_{off+pos}_count'].sum(),effort=6,height_m=np.nan,matched_bat_period=False,protocol='flight interception trap; forest interior position; May-Sep 2006'))
b2=pd.read_csv(P/'inputs/bdffp_hymenoptera.csv')
for (area,layer),zz in b2.groupby(['area','layer']):
 resources.append(dict(forest='BDFFP',source='Querino et al. 2011 Table 1',order='Hymenoptera',scope='parasitoid families only',area=area,layer=layer,count=zz.stratum_total.iloc[0],effort=6,height_m=zz.height_m.iloc[0],matched_bat_period=False,protocol='suspended trap, 2004-2005'))
rs=pd.DataFrame(resources);save(rs,'insect_layer_quantities.csv')
r=rs[~(rs.forest.eq('BDFFP')&rs.area.eq('edge'))].groupby(['forest','order','scope','protocol','matched_bat_period','layer']).agg(count=('count','sum'),effort=('effort','sum')).reset_index();r['rate']=r['count']/r.effort
ri=r.pivot(index=['forest','order','scope','protocol','matched_bat_period'],columns='layer',values='rate').reset_index();ri['resource_upper_share']=ri.upper/(ri.upper+ri.lower);save(ri,'insect_layer_share.csv')
# Direct pair support (same bat identity and method); count possible pairs, but incompatible order scopes and sampling years
# cannot identify an availability-adjusted cross-forest coefficient. No numerical pooling.
frs=rs.forest.unique();candidate=[]
for (bat,method),z in v[v.guild.eq('insect')&v.forest.isin(frs)].groupby(['bat_key','method']):
 if len(z)<2:continue
 z=z.sort_values('forest')
 for i in range(len(z)):
  for j in range(i+1,len(z)):
   a0,b0=z.iloc[i],z.iloc[j]
   orders=set(ri[ri.forest.eq(a0.forest)].order)&set(ri[ri.forest.eq(b0.forest)].order)
   candidate.append(dict(bat_key=bat,method=method,forest_a=a0.forest,forest_b=b0.forest,change=b0.upper_share-a0.upper_share,common_order_labels=';'.join(sorted(orders)),strict_same_period_comparable_scope=False,reason='different prey taxon scope/protocol and at least one unpaired period'))
save(pd.DataFrame(candidate),'direct_resource_pair_support.csv')
save(pd.DataFrame(modelrows),'within_species_results.csv');save(pd.DataFrame(members),'within_species_membership.csv');save(pd.DataFrame(pairs),'within_species_pairs.csv')
# Same period as source labels, no claim of same date/plot. Exact fruit height quantity still absent.
f['named_local_diet']=f.forest.isin(diet[~diet.grade.eq('nearby_not_plot')].forest)
f['same_survey_local_diet']=f.forest.isin(diet[diet.grade.eq('same_survey')].forest)
f['same_campaign_or_survey_diet']=f.forest.isin(diet[diet.grade.isin(scopes['same_period'])].forest)
f['measured_layer_insect_counts']=f.forest.isin(rs.forest)
f['matched_layer_fruit_quantity']=False
f['same_period_insect_layer_counts']=f.forest.eq('Apennines')
f['ground_fruitfall_or_seedfall']=f.forest.isin(['Morro_do_Elefante','Nouragues'])
save(f,'coverage31.csv')
assert len(candidate)==1 and not any(r['strict_same_period_comparable_scope'] for r in candidate)
summary=dict(forests=len(f),vertical_forests=v.forest.nunique(),species=v.bat_key.nunique(),rows=len(v),named_diet_forests=int(f.named_local_diet.sum()),same_survey_diet_forests=int(f.same_survey_local_diet.sum()),same_campaign_or_survey_diet_forests=int(f.same_campaign_or_survey_diet.sum()),measured_layer_insect_forests=int(f.measured_layer_insect_counts.sum()),same_period_insect_forests=int(f.same_period_insect_layer_counts.sum()),direct_resource_same_species_pairs=len(candidate),strict_resource_pair_count=0,layer_fruit_quantity_forests=0,bavaria_taxa=int(len(b)),bavaria_capture_count=int(b.count_sum.sum()),bdffp_parasitoids=12835,bdffp_diet_edges=len(bd),bdffp_diet_taxa=bd.name_original.nunique())
(a.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
o=a.out/'Forest31_resource_shift.sqlite'
if o.exists():o.unlink()
with sqlite3.connect(o) as db:
 for folder,prefix in [(P/'inputs','source_'),(a.out,'')]:
  for ff in folder.glob('*.csv'):
   pd.read_csv(ff).to_sql(prefix+ff.stem,db,index=False)
 assert db.execute('pragma integrity_check').fetchone()[0]=='ok'
print(json.dumps(summary,indent=2))
