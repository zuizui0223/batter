from pathlib import Path
import pandas as pd,numpy as np,re,zipfile,itertools,rdata,warnings
warnings.filterwarnings('ignore')
def sib(a,b):return Path('../'+a) if Path('../'+a).exists() else Path('../'+b)
BASE=sib('global_functional_niche_atlas_v1','global_macro');FINE=sib('global_fine_trophic_niche_v1','global_fine');RES=sib('global_resource_niche_v1','global_resource');VERT=sib('global_observed_niche_bridge_v1','global_vertical')
OUT=Path('outputs');OUT.mkdir(exist_ok=True)
def exact(x):
 if not isinstance(x,str):return None
 x=x.strip().replace('_',' ')
 return x if re.fullmatch(r'[A-Z][a-z-]+ [a-z-]+',x) and x.split()[1] not in ['sp','spp','cf','aff','species','unknown','unidentified'] else None
def authorstrip(x):
 if not isinstance(x,str):return None
 mm=re.match(r'^([A-Z][a-z-]+ [a-z-]+)(?:$|\s+\(?[A-ZÀ-ÖØ-Þ]|\s+\d)',x.strip())
 return exact(mm.group(1)) if mm else None
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
nfile=Path('../../database/tables/species_names.csv.gz') if Path('../../database/tables/species_names.csv.gz').exists() else BASE/'inputs/species_names.csv.gz'
n=pd.read_csv(nfile).dropna(subset=['name_in_source','accepted_key']);n=n[n.accepted_key.isin(m.index)].assign(low=lambda x:x.name_in_source.str.lower().str.strip())
mp=dict(zip(m.name.str.lower(),m.index))
for k,g in n.groupby('low'):
 if g.accepted_key.nunique()==1 and k not in mp:mp[k]=g.accepted_key.iloc[0]
# reproducible exact type join
k=['source_taxon_name','target_taxon_name','target_taxon_path','study_title','source_specimen_occurrence_id','target_taxon_external_id','latitude','longitude']
raw=pd.read_csv(FINE/'inputs/globi_chiroptera.csv',usecols=k+['interaction_type'],low_memory=False)
u=raw[k+['interaction_type']].drop_duplicates().groupby(k,dropna=False).interaction_type.agg(lambda x:'|'.join(sorted(set(x.dropna())))).reset_index()
q=pd.read_pickle(FINE/'inputs/matched.pkl');z=q.merge(u,on=k,how='left',validate='many_to_one')
z['dataset']=np.select([z.source_short.str.contains('Bat Eco-Interactions',regex=False),z.source_short.str.contains('Tuneu-Corral',regex=False)],['batbase','pest'],default='other')
z.groupby(['dataset','interaction_type'],dropna=False).agg(rows=('accepted_key','size'),bats=('accepted_key','nunique')).reset_index().to_csv(OUT/'interaction_type_audit.csv',index=False)
d=z[z.dataset.isin(['batbase','pest'])&z.interaction_type.isin(['eats','preysOn'])&z.target_taxon_path.str.contains(r'(?:^| \| )Arthropoda(?:$| \| )',regex=True,na=False)].copy()
d['prey']=d.target_taxon_name.map(exact);d['study']=d.study_citation.str.strip()
d=d[d.prey.notna()&d.study.notna()&d.study.ne('')].copy()
orders=['Araneae','Coleoptera','Hemiptera','Orthoptera','Diptera','Hymenoptera','Odonata','Lepidoptera','Blattodea','Ephemeroptera','Neuroptera','Trichoptera','Plecoptera','Phasmatodea','Phasmida','Dermaptera','Psocodea','Thysanoptera','Isopoda','Scorpiones','Opiliones','Mecoptera','Mantodea','Siphonaptera']
def order(x):
 a=set(x.split(' | '))&set(orders)
 return next(iter(a)) if len(a)==1 else None
d['order']=d.target_taxon_path.map(order)
d['site']=np.where(d.latitude.notna()&d.longitude.notna(),d.latitude.round(2).astype(str)+','+d.longitude.round(2).astype(str),'')
# exact family match and distinct source priority
D=[]
def summarize(g,source,basis,prey,family,length):
 g=g[[prey,family,length]].rename(columns={prey:'prey',family:'family',length:'length_mm'}).copy()
 g.length_mm=pd.to_numeric(g.length_mm,errors='coerce');g=g[g.prey.notna()&g.family.notna()&g.length_mm.gt(0)&np.isfinite(g.length_mm)]
 g=g.groupby(['prey','family']).agg(length_mm=('length_mm','median'),n_values=('length_mm','size')).reset_index()
 g=g[~g.prey.duplicated(False)].assign(source=source,basis=basis)
 D.append(g)
# measured individual bodies
a=rdata.read_rda('inputs/pollimetry.rdata')['pollimetry_dataset'];a['prey']=a.Species.map(exact);summarize(a,'pollimetry','specimen','prey','Family','BL')
a=rdata.read_rda('inputs/heteroptera_raw.rda')['heteroptera_raw'];a['prey']=a.SpeciesID.map(authorstrip);summarize(a,'heteroptera_raw','specimen','prey','Family','Body_length')
# Carabids metadata is necessarily known family; name and length derived from source
a=rdata.read_rda('inputs/carabids.rda')['carabids'];a['prey']=a.name_correct.map(exact);a['family']='Carabidae';summarize(a,'carabids','species_measurement_summary','prey','family','body_length')
# existing reference
za=zipfile.ZipFile(RES/'inputs/logghe.zip');tax=pd.read_csv(za.open('taxon.txt'),sep='\t');mo=pd.read_csv(za.open('measurementorfacts.txt'),sep='\t');tax['prey']=tax.scientificName.map(authorstrip);tax=tax[tax.prey.notna()&tax.taxonRank.eq('species')];tax=tax[~tax.prey.duplicated(False)]
mo=mo[mo.measurementType.eq('Body_size')&mo.measurementUnit.eq('mm')]
a=tax[['id','prey','family']].merge(mo,on='id');summarize(a,'logghe','compiled','prey','family','measurementValue')
a=rdata.read_rda('inputs/arthropodtraits.rda')['arthropodtraits'];a['prey']=a.SpeciesID.map(authorstrip);summarize(a,'gossner','compiled','prey','Family','Body_Size')
# Odonata adult body length (not Body_Size = wing proxy); paired range only.
a=pd.read_csv('inputs/odonata.csv');a['prey']=a.Species.map(exact);a['length']=(a.Body_length_min+a.Body_length_max)/2;a.loc[~a.Body_length_min.gt(0)|a.Body_length_max.lt(a.Body_length_min),'length']=np.nan;summarize(a,'odonata','compiled_range','prey','Family','length')
tr=pd.concat(D,ignore_index=True);tr.to_csv(OUT/'prey_length_sources.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# match family exactly in taxonomy path; reject source conflicts, never extrapolate to genus
L=d.rename(columns={'source':'interaction_source'}).merge(tr,on='prey',how='left');L=L[[isinstance(f,str) and isinstance(p,str) and f in p.split(' | ') for f,p in zip(L.family,L.target_taxon_path)]].copy()
keys=['dataset','accepted_key','study','prey']
audit=L.drop_duplicates(keys+['source']).groupby(['dataset','source','basis']).agg(links=('prey','size'),prey=('prey','nunique'),bats=('accepted_key','nunique'),studies=('study','nunique')).reset_index()
audit.to_csv(OUT/'new_length_link_coverage.csv',index=False)
priority={'pollimetry':0,'heteroptera_raw':1,'carabids':2,'logghe':3,'gossner':4,'odonata':5}
L['priority']=L.source.map(priority);L=L.sort_values('priority')
# use one source per exact prey/family, per study edge (source priority fixed)
exactlinks=d.drop_duplicates(keys)[keys+['order']]
baseline=L[L.source.eq('logghe')].drop_duplicates(keys)
expanded=L.drop_duplicates(keys)
cov0=[]
for ver,ln in [('baseline',baseline),('expanded',expanded)]:
 for ds,q in exactlinks.groupby('dataset'):
  g=ln[ln.dataset.eq(ds)]
  cov0.append(dict(version=ver,dataset=ds,total_exact_links=len(q),matched_links=len(g),matched_prey=g.prey.nunique(),matched_bats=g.accepted_key.nunique(),matched_studies=g.study.nunique()))
pd.DataFrame(cov0).to_csv(OUT/'length_union_coverage.csv',index=False)
same=expanded.merge(baseline[keys+['length_mm']],on=keys,how='inner',suffixes=('_expanded','_baseline'))
same['log_ratio']=np.log(same.length_mm_expanded/same.length_mm_baseline)
same.groupby(['dataset','source']).log_ratio.agg(n='size',median='median',min='min',max='max').reset_index().to_csv(OUT/'source_replacement_audit.csv',index=False)
profiles=[]; study=[]
for version,linked in [('baseline_logghe',baseline),('expanded',expanded),('new_measured_only',L[L.basis.isin(['specimen','species_measurement_summary'])].drop_duplicates(keys))]:
 e=exactlinks.merge(linked[keys+['length_mm','source','basis']],on=keys,how='left',validate='one_to_one')
 for scope in ['all','Diptera','Hymenoptera','Coleoptera','Hemiptera','Odonata','Araneae','Orthoptera']:
  h=e if scope=='all' else e[e.order.eq(scope)]
  for (ds,b,st),g in h.groupby(['dataset','accepted_key','study']):
   t=g[g.length_mm.notna()];x=np.log(t.length_mm.to_numpy());n=len(x);coverage=n/len(g)
   for gate,f in [('primary',.5),('coverage25',.25)]:
    if n<2 or coverage<f:continue
    study.append(dict(version=version,dataset=ds,scope=scope,gate=gate,bat=b,study=st,matched=n,exact=len(g),mean=float(x.mean()),breadth=float(np.abs(x[:,None]-x).sum()/(n*(n-1))),new_share=float(t.source.ne('logghe').mean())))
S=pd.DataFrame(study);S.to_csv(OUT/'insect_study_profiles.csv.gz',index=False,compression={'method':'gzip','mtime':0})
P=S.groupby(['version','dataset','scope','gate','bat']).agg(studies=('study','nunique'),matched=('matched','sum'),exact=('exact','sum'),mean=('mean','mean'),breadth=('breadth','mean'),new_share=('new_share','mean')).reset_index();P.to_csv(OUT/'insect_profiles.csv',index=False)
# explicit dietary plant channel from original NeoBat, Aziz compiled flower/fruit
a=pd.read_csv('inputs/neobat_NeoBat_Interactions_Records.csv',encoding='latin1')
a['bat']=a.CurrentBatSpecies.str.lower().str.strip().map(mp);a['plant']=a.CurrentPlantSpecies.map(exact)
a=a[a.Interaction.isin(['Nectarivory','Frugivory'])&a.bat.notna()&a.plant.notna()&(a.Weight.isna()|a.Weight.gt(0))].copy()
a['channel']=a.Interaction.map({'Nectarivory':'flower','Frugivory':'fruit'});a['dataset']='neobat_original';a['study']=a.RefCode; a['site']=a.SiteCode
print('NeoBat life forms',a.LifeForm.value_counts(dropna=False).to_dict())
a['tree']=a.LifeForm.map({'Tree':1.,'Palm':1.,'Palm-tree':1.,'Vine':0.,'Shrub':0.,'Herb':0.,'Liana':0.,'Epiphyte':0.,'Climber':0.});a['family']=a.PlantFamily
fd=Path('../../database/tables/food_links.csv.gz') if Path('../../database/tables/food_links.csv.gz').exists() else BASE/'inputs/food_links.csv.gz'
b=pd.read_csv(fd,low_memory=False);b=b[b.source.str.contains('Aziz et al.',regex=False,na=False)&b.food_kind.isin(['plant, flower','plant, fruit'])&b.accepted_key.isin(m.index)].copy()
b['bat']=b.accepted_key;b['plant']=b.food.map(exact);b=b[b.plant.notna()&b.study.notna()].copy();b['channel']=b.food_kind.str.split(', ').str[1];b['dataset']='aziz';b['site']=b.locality;b['tree']=np.nan;b['family']=np.nan
plants=pd.concat([a,b],ignore_index=True,sort=False)
plantkeys=['dataset','channel','bat','study','plant']
# aggregate architecture by unanimous value, don't overwrite original missing or conflicting values
def uniqueval(x):
 u=x.dropna().unique();return u[0] if len(u)==1 else np.nan
plants=plants.groupby(plantkeys,dropna=False).agg(tree=('tree',uniqueval),family=('family',uniqueval)).reset_index()
# NLP source floral range literal numeric cm only, no coercion of strings/ranges/unknown.
nh=pd.read_csv('inputs/nhm_combined.csv',usecols=['taxon','corolla tube min. length [cm]','corolla tube max. length [cm]','plant min. height [m]','plant max. height [m]'],low_memory=False)
nh['plant']=nh.taxon.map(exact)
nh=nh[nh.plant.notna()&~nh.plant.duplicated(False)].copy()
def unit(s,u):
 return pd.to_numeric(s.astype(str).str.extract(r'^([0-9]+(?:\.[0-9]+)?) '+u+'$',expand=False),errors='coerce')
mn=unit(nh['corolla tube min. length [cm]'],'cm');mx=unit(nh['corolla tube max. length [cm]'],'cm')
# strict paired ranges; gross-error guard 0.1-500 mm, recorded mins maxs retained
valid=mn.gt(0)&mx.ge(mn)&mn.ge(.01)&mx.le(50)
nh['tube_min_cm']=mn.where(valid);nh['tube_max_cm']=mx.where(valid);nh['log_corolla_mm']=np.log(10*np.sqrt(nh.tube_min_cm*nh.tube_max_cm))
plants=plants.merge(nh[['plant','tube_min_cm','tube_max_cm','log_corolla_mm']],on='plant',how='left',validate='many_to_one')
plants.to_csv(OUT/'plant_exact_resource_links.csv.gz',index=False,compression={'method':'gzip','mtime':0})
N=[];F=[]
for (ds,chan,b,st),g in plants.groupby(['dataset','channel','bat','study']):
 for met in ['tree','log_corolla_mm']:
  if met=='log_corolla_mm' and chan!='flower':continue
  x=g[met].dropna().to_numpy();n=len(x)
  if n<2 or n/len(g)<.25:continue
  for gate,f in [('primary',.5),('coverage25',.25)]:
   if n/len(g)<f:continue
   N.append(dict(dataset=ds,channel=chan,bat=b,study=st,metric=met,gate=gate,matched=n,exact=len(g),mean=x.mean(),breadth=np.abs(x[:,None]-x).sum()/(n*(n-1))))
# plant associated resource taxonomic profile all species and family composition, no bloom availability
T=pd.DataFrame(N);T.to_csv(OUT/'plant_study_profiles.csv',index=False)
U=T.groupby(['dataset','channel','metric','gate','bat']).agg(studies=('study','nunique'),matched=('matched','sum'),exact=('exact','sum'),mean=('mean','mean'),breadth=('breadth','mean')).reset_index()
U.to_csv(OUT/'plant_profiles.csv',index=False)
# count and exact documented flower and fruit plants, independent resource channel
cov=plants.groupby(['dataset','channel']).agg(links=('plant','size'),bat=('bat','nunique'),plants=('plant','nunique'),studies=('study','nunique'),corolla_matched=('log_corolla_mm','count'),tree_matched=('tree','count')).reset_index()
cov.to_csv(OUT/'plant_channel_coverage.csv',index=False)
print('links',audit.to_string(index=False));print('insect whole gate',P[P.scope.eq('all')&P.gate.eq('primary')].groupby(['version','dataset']).bat.nunique().to_string())
print('plant coverage',cov.to_string(index=False))
print('plant profiles',U[U.gate.eq('primary')].groupby(['dataset','channel','metric']).bat.nunique().to_string())
