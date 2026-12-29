"""Plant-only fruit-resource potential followed by within-species bat contrasts.
No diet link, plant links from bat studies, fecal information or species-specific food preferences enter resource construction.
"""
import argparse,json,re,sqlite3
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import ndtr
P=Path(__file__).parent
ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,default=P/'inputs');ap.add_argument('--out',type=Path,default=P/'outputs');a=ap.parse_args();I=a.inputs;O=a.out;O.mkdir(exist_ok=True,parents=True)
def read(n):return pd.read_csv(I/n,low_memory=False)
def save(x,n):
 x.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def bn(x):
 m=re.match(r'^([a-z][a-z-]*)\s+([a-z][a-z-]*)(?:\s|$|\()',str(x).lower().strip().replace('_',' '))
 if not m or m[2] in ['sp','spp','cf','aff','indet','unknown','species','hybrid','var','subsp']:return None
 return m[1]+' '+m[2]
f=pd.read_csv(P.parent/'forest31_resource_shift_v1'/'outputs/coverage31.csv')
V=pd.read_csv(P.parent/'forest31_macro_bridge_v1'/'outputs/forest_species_bridge.csv.gz')
assert len(f)==31 and len(V)==360 and V.bat_key.nunique()==141
f=f.merge(V.groupby('forest').rh99.first().rename('rh99'),on='forest',how='left',validate='one_to_one')
# Trait assembly: independent fruit morphology, fruit type/dryness only. No dispersal interaction evidence.
g=read('gift_plant_traits.csv.gz');mor=read('fleshy_species_evidence.csv');crop=read('manu_crop_traits.csv');th=read('tallo_species_height.csv')
px=g[(g.trait.eq('fleshy')&g.trait_value.eq('fleshy'))|(g.trait.eq('type')&g.trait_value.isin(['berry','drupe','baccate','pome']))].plant.unique()
negative=set(g[g.trait.eq('fleshy')&g.trait_value.eq('dry')].plant)
positive=set(mor.plant)|set(px);conflict=positive&negative
known=positive-conflict
# No use of dry fruit/unknown as absence from the whole community; only resolved positive community support.
height=pd.DataFrame({'plant':sorted(set(g.plant)|set(th.plant)|set(crop.plant)|positive)})
height['fleshy_confirmed']=height.plant.isin(known);height['fruit_conflict']=height.plant.isin(conflict)
for tr in ['meanheight','maxheight']:
 x=g[g.trait.eq(tr)].copy();x['v']=pd.to_numeric(x.trait_value,errors='coerce');x=x[x.v.between(.05,120)];y=x.groupby('plant').v.median()
 height[tr]=height.plant.map(y)
height=height.merge(th.rename(columns={'height_m':'tallo_median','n':'tallo_n','q10':'tallo_q10','q90':'tallo_q90'}),on='plant',how='left',validate='one_to_one')
cx=crop.groupby('plant').agg(manu_height=('plant_height_m','median'),crop_mass_g=('crop_mass_g','median'))
height=height.merge(cx,on='plant',how='left',validate='one_to_one')
# Prefer actual species height measurements in Manu (fruiting plant estimates), then multiple Tallo measured trees,
# then floristic mean height, then max*0.65 as a separately tagged assumption.
H=height
H['h']=np.nan;H['height_source']='missing'
for h,source,test in [('manu_height','Manu fruiting plant height',H.manu_height.gt(0)),('tallo_median','Tallo observed height median',H.tallo_n.ge(5)&H.tallo_median.gt(0)),('meanheight','GIFT mean plant height',H.meanheight.gt(0)),('maxheight','0.65 × GIFT maximum height',H.maxheight.gt(0))]:
 test=test&H.h.isna();H.loc[test,'h']=H.loc[test,h]*(.65 if h=='maxheight' else 1);H.loc[test,'height_source']=source
H['sigma']=.45
sel=H.height_source.eq('Tallo observed height median')&H.tallo_q10.gt(0)&H.tallo_q90.gt(0)
H.loc[sel,'sigma']=((np.log(H.loc[sel,'tallo_q90'])-np.log(H.loc[sel,'tallo_q10']))/2.563).clip(.2,.85)
# Phenology: independent Brazilian herbarium specimens. Annual incidence is not actual fraction of productive local stems.
ph=read('harvard_species_month.csv')
ph['prob']=(ph.fruit_positive+1)/(ph.specimens+2)
phs=ph[ph.specimens.ge(2)].groupby('plant').agg(phen_months=('month','nunique'),phen_specimens=('specimens','sum'),phen_equal_month=('prob','mean'))
phs.loc[(phs.phen_months<4)|(phs.phen_specimens<12),'phen_equal_month']=np.nan
H=H.merge(phs,on='plant',how='left',validate='one_to_one')
# Secondary observed GIFT flowering/fruiting start/end values only; not assigned to tropical local months when source climate unknown.
# Source occurrences: presence lists, not observed local abundance.
oc=read('flora_occurrence_names.csv.gz');oc=oc[oc.plant.notna()]
st=read('named_tree_stems.csv.gz')
sp=read('splot_near_reference_species.csv.gz')
mo=read('morro_1990_vertical_stems.csv');mo['plant']=mo.plant_original.map(bn);mo['weight']=mo[['lower','middle','upper']].sum(axis=1)
ca=read('carlos_2001_dominant_stems.csv');ca['plant']=ca.plant_original.map(bn);ca['weight']=ca.stems_ha
# Reference species matching retained for every actual source list, not only fruit subset.
def ctable(df,group,weight='weight'):
 return df.groupby(group,dropna=False)[weight].sum().reset_index()
comps=[]
for rad in (5,15):
 # each source separate, union of names independent of sampling frequency
 for src in ['GBIF_scientificName_facet','iNaturalist','GBIF_page_sample','union']:
  z=oc[oc.radius_km.eq(rad)]
  if src!='union':z=z[z.source.eq(src)]
  z=z[['forest','plant']].drop_duplicates();z['weight']=1.;z['panel']=f'presence_{src}_{rad}km';z['evidence']='regional presence-only (square)';comps.append(z)
# sPlot: quantitative plot inventory, nearby only; equal plot weights to avoid more plots dominating.
for rad in (5,15,30):
 zz=sp[sp.distance_km.le(rad)&sp.plant.notna()&sp.Relative_cover.gt(0)].copy()
 zz['weight']=zz.Relative_cover / zz.groupby('PlotObservationID').Relative_cover.transform('sum')
 q=ctable(zz,['forest','plant']);q['panel']=f'splot_cover_{rad}km';q['evidence']='near-reference plot relative cover';comps.append(q)
# Counts of adult standing stems in named reserves: actual plant counts but fruit presence not measured.
q=ctable(st[st.plant.notna()].assign(weight=1.),['forest','plant']);q['panel']='named_stem_counts';q['evidence']='named stand tree counts';comps.append(q)
q=mo[mo.plant.notna()][['forest','plant','weight']].copy();q['panel']='named_stem_counts';q['evidence']='named stand tree counts';comps.append(q)
q=ca[['forest','plant','weight']].copy();q['panel']='dominant_stems_only';q['evidence']='selected dominant species, not full plot';comps.append(q)
# Salto independent vegetation description (not a complete inventory and no count); keep out of standardized tests.
sl=pd.read_csv(P.parent/'forest31_resource_shift_v1'/'inputs/salto_vegetation_strata.csv')
sl['plant']=sl.plant.map(bn);sl=sl[sl.plant.notna()][['forest','plant']].drop_duplicates();sl['weight']=1.;sl['panel']='named_vegetation_list';sl['evidence']='named vegetation list, nonquantitative';comps.append(sl)
comp=pd.concat(comps,ignore_index=True);comp=ctable(comp,['forest','plant','panel','evidence'])
comp=comp.merge(H,on='plant',how='left',validate='many_to_one');comp['fleshy_confirmed']=comp.fleshy_confirmed.fillna(False).astype(bool);comp['h_known']=comp.h.gt(0)
comp=comp.merge(f[['forest','rh99','region','country']],on='forest',validate='many_to_one')
# Native sample strata of Morro, direct stem abundance (not fruit count), held separate as independent profile.
native=mo.merge(H[['plant','fleshy_confirmed','phen_equal_month']],on='plant',how='left')
native['fleshy_confirmed']=native.fleshy_confirmed.fillna(False).astype(bool)
save(native,'morro_native_layer_potential.csv')
NS=native[native.fleshy_confirmed]
ntotal=native[['lower','middle','upper']].sum();nfruit=NS[['lower','middle','upper']].sum()
save(pd.DataFrame({'layer':['lower','middle','upper'],'all_stems':ntotal.values,'confirmed_fleshy_stems':nfruit.values}), 'morro_native_layer_summary.csv')
# Local DBH-specific calculation for the two stem inventories: Tallo species allometry when within training support.
# For Nouragues, measured local height-D relationship by species where sufficient.
alli=read('tallo_allometry.csv');hd=read('nouragues_height_samples.csv');loc=[]
for plant,z in hd.dropna(subset=['plant','H','D']).groupby('plant'):
 if len(z)<10 or z.D.nunique()<4:continue
 slope,intercept=np.polyfit(np.log(z.D),np.log(z.H),1)
 if .05<=slope<=1.2:loc.append(dict(plant=plant,n=len(z),intercept=intercept,slope=slope,sd=np.std(np.log(z.H)-intercept-slope*np.log(z.D)),dmin=z.D.min(),dmax=z.D.max()))
loc=pd.DataFrame(loc)
# Individual stems provide better height potential than adult taxon median. Reuse same model for both forest inventories.
stm=st[st.plant.notna()].merge(H,on='plant',how='left',validate='many_to_one')
for prefix,df in [('tallo_',alli),('local_',loc)]:
 stm=stm.merge(df.add_prefix(prefix).rename(columns={prefix+'plant':'plant'}),on='plant',how='left',validate='many_to_one')
for prefix,allowed in [('tallo_',stm.dbh_cm.gt(0)),('local_',stm.forest.eq('Nouragues')&stm.dbh_cm.gt(0))]:
 hit=allowed&stm.dbh_cm.ge(stm[prefix+'dmin'])&stm.dbh_cm.le(stm[prefix+'dmax'])&stm[prefix+'intercept'].notna()
 stm.loc[hit,'h']=np.exp(stm.loc[hit,prefix+'intercept']+stm.loc[hit,prefix+'slope']*np.log(stm.loc[hit,'dbh_cm']))
 stm.loc[hit,'sigma']=stm.loc[hit,prefix+'sd'].clip(.15,.85);stm.loc[hit,'height_source']=prefix+'DBH allometry (within observed range)'
stm['weight']=1.;stm['panel']='named_stems_DBH_height';stm['evidence']='named stand individuals';stm['fleshy_confirmed']=stm.fleshy_confirmed.fillna(False).astype(bool);stm['h_known']=stm.h.gt(0)
stm=stm.merge(f[['forest','rh99','country','region']],on='forest',validate='many_to_one')
# Quantities in relative units: plant count/cover/presence × phenological score × height allocation; never call tonnes of fruit.
# 0.8H fruit bearing position, assumed lognormal position uncertainty. Add 0.6 and 1.0 sensitivity.
profiles=[];coverage=[];lay=[]
def profile(z,forest,panel,mode,fruitfrac,threshold,weighted):
 positive=z[z.fleshy_confirmed].copy()
 known=positive[positive.h_known].copy()
 if mode=='phenology' or mode=='phen_subset_unweighted':
  known=known[known.phen_equal_month.notna()&known.country.eq('Brazil')]
 if mode=='crop_mass':
  known=known[known.crop_mass_g.gt(0)]
 if len(known)==0:return
 w=known.weight.to_numpy(float).copy()
 if mode=='phenology':w*=known.phen_equal_month.to_numpy()
 if mode=='crop_mass':w*=known.crop_mass_g.to_numpy()
 if not np.isfinite(w).all() or w.sum()<=0:return
 H=known.h.to_numpy(float)*fruitfrac;sg=known.sigma.to_numpy(float);cut=threshold
 share=float(np.sum(w*(1-ndtr((np.log(cut)-np.log(H))/sg)))/w.sum())
 n=known.plant.nunique();nh=positive.plant.nunique();ratio=float(known.weight.sum()/positive.weight.sum()) if len(positive) else np.nan
 # Non-zero positive confirmed lower bound in plant inventory; no complete coverage of fruit-type status.
 out=dict(forest=forest,panel=panel,mode=mode,fruit_position_factor=fruitfrac,threshold=weighted,threshold_m=cut,fruit_species=n,all_fleshy_species=nh,known_weight=float(known.weight.sum()),fleshy_weight=float(positive.weight.sum()),total_weight=float(z.weight.sum()),weighted_completeness=ratio,upper_share_potential=share,weighted_units=float(w.sum()),height_sources=';'.join(sorted(known.height_source.unique())),eligible=n>=5 and ratio>=.5,subset_eligible=(mode in ['phenology','phen_subset_unweighted','crop_mass']) and n>=3 and ratio>=.05)
 profiles.append(out)
 if fruitfrac==.8 and weighted=='absolute_10m':
  bins=[0,5,10,15,20,30,40,np.inf];prev=np.zeros(len(H))
  for lo,hi in zip(bins[:-1],bins[1:]):
   now=np.ones(len(H)) if np.isinf(hi) else ndtr((np.log(hi)-np.log(H))/sg)
   lay.append(dict(forest=forest,panel=panel,mode=mode,height_lo_m=lo,height_hi_m=hi,resource_units=float(np.sum(w*(now-prev))),share=float(np.sum(w*(now-prev))/w.sum()),eligible=out['eligible']));prev=now
for (forest,panel),z in pd.concat([comp,stm[comp.columns.intersection(stm.columns).tolist()+[x for x in ['h_known'] if x not in comp.columns]]],ignore_index=True,sort=False).groupby(['forest','panel']):
 # parent GEDI for relative threshold; plants/diets independent; separate from PAVD.
 rh=f.set_index('forest').rh99.get(forest); 
 coverage.append(dict(forest=forest,panel=panel,plant_species=z.plant.nunique(),fleshy_species=z[z.fleshy_confirmed].plant.nunique(),height_fleshy_species=z[z.fleshy_confirmed&z.h_known].plant.nunique(),phenology_fleshy_species=z[z.fleshy_confirmed&z.h_known&z.phen_equal_month.notna()&z.country.eq('Brazil')].plant.nunique()))
 for frac in [.6,.8,1.]:
  for label,cut in [('absolute_10m',10.),('relative_half_canopy',rh*.5)]:
   if not np.isfinite(cut) or cut<=0:continue
   for mode in ['annual_unweighted','phenology','phen_subset_unweighted','crop_mass']:
    profile(z,forest,panel,mode,frac,cut,label)
A=pd.DataFrame(profiles);C=pd.DataFrame(coverage);L=pd.DataFrame(lay)
save(A,'resource_potential_profiles.csv.gz');save(C,'forest_source_coverage.csv');save(L,'layer_potential_bins.csv.gz')
# Store only local composition membership and evidence; no bat diet links.
save(comp[['forest','plant','panel','evidence','weight','fleshy_confirmed','fruit_conflict','h','sigma','height_source','phen_equal_month','phen_months','phen_specimens','crop_mass_g']],'local_plant_resource_membership.csv.gz')
# Monthly allocation only for directly observed species-months with >=2 specimens; no missing-month zero/imputation.
# For Brazilian presence lists: restricted observed subset, not forest fruit production. Explicit coverage.
monthrows=[]
for (forest,panel),z in comp[comp.country.eq('Brazil')&comp.fleshy_confirmed&comp.h_known].groupby(['forest','panel']):
 for m in range(1,13):
  zz=z.merge(ph[ph.month.eq(m)&ph.specimens.ge(2)][['plant','prob']],on='plant',how='inner',validate='many_to_one')
  if not len(zz):continue
  w=zz.weight.to_numpy(float)*zz.prob.to_numpy();pup=1-ndtr((np.log(10)-np.log(.8*zz.h))/zz.sigma)
  monthrows.append(dict(forest=forest,panel=panel,month=m,matched_species=zz.plant.nunique(),confirmed_fleshy_species=z.plant.nunique(),weight_coverage=zz.weight.sum()/z.weight.sum(),potential_units=w.sum(),upper_share_10m=np.sum(w*pup)/w.sum()))
save(pd.DataFrame(monthrows),'phenology_monthly_potential.csv.gz')
# Within-species FE using eligible fruit capture rows; no food use per species applied to resource metrics. Forest FE is not identifiable for common forest-level X.
# Equal total weight per species, LOFO and species-pair direction only (dependent contrasts); controls = canopy height and upper PAVD.
res=[];membership=[];pairs=[]
def within(d,ctrl):
 d=d.dropna(subset=['upper_share','upper_share_potential']+ctrl).copy();d=d[d.groupby('bat_key').bat_key.transform('size').ge(2)]
 def fit(z):
  z=z[z.groupby('bat_key').bat_key.transform('size').ge(2)].copy()
  if len(z)<4 or z.forest.nunique()<2:return np.nan
  w=1/z.groupby('bat_key').bat_key.transform('size').to_numpy();sw=np.sqrt(w)
  X=pd.get_dummies(z.bat_key,dtype=float).to_numpy()
  if ctrl:X=np.column_stack([X,z[ctrl].to_numpy(float)])
  xx=z.upper_share_potential.to_numpy();yy=z.upper_share.to_numpy()
  x=xx-X@np.linalg.lstsq(X*sw[:,None],xx*sw,rcond=None)[0];y=yy-X@np.linalg.lstsq(X*sw[:,None],yy*sw,rcond=None)[0]
  den=np.sum(w*x*x)
  return np.sum(w*x*y)/den if den>1e-10 else np.nan
 b=fit(d);loo=[fit(d[d.forest.ne(forest)]) for forest in d.forest.unique()];loo=[v for v in loo if np.isfinite(v)]
 return d,b,loo
for (panel,mode,frac,threshold),z in A[A.eligible|A.subset_eligible].groupby(['panel','mode','fruit_position_factor','threshold']):
 if panel.startswith(('dominant','named_vegetation')):continue
 d=V[V.guild.eq('fruit')&V.method.eq('capture')].merge(z[['forest','upper_share_potential']],on='forest',validate='many_to_one')
 for ctrl in ([[],['rh99'],['rh99','upper_pavd_share']] if frac==.8 else [[]]):
  dd,b,loo=within(d,ctrl);name=f'{panel}|{mode}|{frac}|{threshold}|'+('+'.join(ctrl) if ctrl else 'species_FE')
  ok=0;total=0
  for bat,zz in dd.groupby('bat_key'):
   zz=zz.sort_values('forest');p,q=np.triu_indices(len(zz),1)
   x=zz.upper_share_potential.to_numpy();y=zz.upper_share.to_numpy();forests=zz.forest.to_numpy()
   dx=x[q]-x[p];dy=y[q]-y[p];valid=(np.abs(dx)>1e-10)&(np.abs(dy)>1e-10)
   ok+=int(np.sum((dx*dy>0)&valid));total+=int(valid.sum())
   if mode=='annual_unweighted' and frac==.8 and threshold=='absolute_10m' and not ctrl:
    for j,k,dxi,dyi in zip(p[valid],q[valid],dx[valid],dy[valid]):
     pairs.append(dict(model=name,bat_key=bat,forest_a=forests[j],forest_b=forests[k],dx=dxi,dy=dyi))
  if mode=='annual_unweighted' and frac==.8 and not ctrl:
   for r in dd.itertuples():membership.append(dict(model=name,forest=r.forest,bat_key=r.bat_key,upper_share=r.upper_share,resource_upper_share=r.upper_share_potential))
  res.append(dict(model=name,panel=panel,mode=mode,frac=frac,threshold=threshold,controls='+'.join(ctrl),rows=len(dd),species=dd.bat_key.nunique(),forests=dd.forest.nunique(),beta=b,concordant_pairs=ok,nonzero_pairs=total,loo_n=len(loo),loo_min=min(loo) if loo else np.nan,loo_max=max(loo) if loo else np.nan,status='descriptive' if np.isfinite(b) else 'not_estimable',strict_profile_forests=int(z.eligible.sum()),subset_profile_forests=int(z.subset_eligible.sum())))
R=pd.DataFrame(res);save(R,'within_species_results.csv.gz');save(pd.DataFrame(membership),'within_species_membership.csv');save(pd.DataFrame(pairs),'within_species_pairs.csv.gz')
# Comparisons for phenology vs non-weighted use same phen-covered plants, not differing composition. Main no exact date correspondence available.
ff=f[['forest','country','region','lat','lon','coordinate_note','eligible_rows','eligible_species','rh99']].copy()
for panel,z in C.groupby('panel'):
 y=z.set_index('forest');ff[panel+'_plant_species']=ff.forest.map(y.plant_species).fillna(0).astype(int)
 ff[panel+'_height_fleshy_species']=ff.forest.map(y.height_fleshy_species).fillna(0).astype(int)
ff['named_actual_layered_stem_inventory']=ff.forest.eq('Morro_do_Elefante')
save(ff,'coverage31.csv')
summary=dict(forests=31,vertical_rows=len(V),bat_species=V.bat_key.nunique(),matched_reference_fleshy_species=len(known),phenology_species_with_annual_incidence=int(H.phen_equal_month.notna().sum()),morro_native_stems=int(ntotal.sum()),morro_confirmed_fleshy_stems=int(nfruit.sum()),named_count_forests=int(C[C.panel.eq('named_stem_counts')].forest.nunique()),candidate_profiles=len(A),eligible_profiles=int(A.eligible.sum()),named_count_frugivorous_forests=int(V[(V.guild.eq('fruit'))&V.forest.isin(C[C.panel.eq('named_stem_counts')].forest)].forest.nunique()),occurrence_forests=oc.forest.nunique())
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
db=O/'Forest31_plant_potential.sqlite'
if db.exists():db.unlink()
with sqlite3.connect(db) as c:
 for fp in O.glob('*.csv*'):
  pd.read_csv(fp).to_sql(fp.name.split('.csv')[0],c,index=False)
 assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
print(json.dumps(summary,indent=2))
