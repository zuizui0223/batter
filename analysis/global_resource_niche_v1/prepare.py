import pandas as pd,numpy as np,re,zipfile
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
FINE=Path('../global_fine_trophic_niche_v1') if Path('../global_fine_trophic_niche_v1').exists() else Path('../global_fine')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
d=pd.read_pickle(FINE/'inputs/matched.pkl')
# use only exact binomial prey labels, no imputation, no taxon-to-species extrapolation
def exact(x):
 if not isinstance(x,str):return None
 x=x.strip().replace('_',' ')
 return x if re.fullmatch(r'[A-Z][a-z-]+ [a-z-]+',x) and x.split()[1] not in ['sp','spp','cf','aff','species','unknown'] else None
def authorstrip(x):
 if not isinstance(x,str):return None
 # trait source scientificName includes authors; exactly binomial core, no infraspecific names
 mm=re.match(r'^([A-Z][a-z-]+ [a-z-]+)(?:$|\s+\(?[A-ZÀ-ÖØ-Þ]|\s+\d)',x)
 return exact(mm.group(1)) if mm else None
d['prey']=d.target_taxon_name.map(exact)
d['study']=d.study_citation.str.strip()
d['domain']=np.where(d.target_taxon_path.str.contains(r'(?:^| \| )Arthropoda(?:$| \| )',na=False),'arthropod',np.where(d.target_taxon_path.str.contains(r'(?:^| \| )(?:Plantae|Viridiplantae|Spermatophytes|Magnoliophyta|Angiospermae|Embryophyta|Tracheophyta)(?:$| \| )',na=False),'plant','other'))
d['dataset']=np.select([d.source_short.str.contains(x,regex=False) for x in ['Bat Eco-Interactions','Tuneu-Corral','Fricke,','Bello,','NeoFrugivory:'] ],['batbase','pest','fricke','atlantic','neofrugivory'],default='other')
d['site']=np.where(d.latitude.notna()&d.longitude.notna(),d.latitude.round(2).astype(str)+','+d.longitude.round(2).astype(str),'')
d=d[d.prey.notna()&d.study.notna()&d.study.ne('')&(((d.domain=='arthropod')&d.dataset.isin(['batbase','pest']))|((d.domain=='plant')&d.dataset.isin(['fricke','atlantic','neofrugivory'])))].copy()
d=d.drop_duplicates(['dataset','accepted_key','study','site','prey'])
# IMPORTANT: Fricke GloBI adapter emits value=0 candidate combinations as eats.
# Original binary interaction matrix is authoritative. Audit then replace Fricke only.
r=pd.read_csv('inputs/fricke_net.long0.tsv',sep='\t',low_memory=False)
r=r[r['animal.order'].eq('Chiroptera')].copy()
name_map=dict(zip(m.name.str.lower(),m.index))
N=Path('../../database/tables/species_names.csv.gz') if Path('../../database/tables/species_names.csv.gz').exists() else BASE/'inputs/species_names.csv.gz'
n=pd.read_csv(N).dropna(subset=['name_in_source','accepted_key']);n=n[n.accepted_key.isin(m.index)].assign(low=lambda q:q.name_in_source.str.lower().str.strip())
for k,q in n.groupby('low'):
 if q.accepted_key.nunique()==1 and k not in name_map:name_map[k]=q.accepted_key.iloc[0]
r['accepted_key']=r['animal.accepted.species'].str.lower().str.strip().map(name_map)
r['prey']=r['plant.accepted.species'].map(exact)
r['study']=r['study.id'].astype(str)
r['site']=np.where(r.latitude.notna()&r.longitude.notna(),r.latitude.round(2).astype(str)+','+r.longitude.round(2).astype(str),'')
r['raw_family']=r['plant.family']
r['dataset']='fricke';r['domain']='plant';r['target_taxon_path']=None
raw=r[r.accepted_key.notna()&r.prey.notna()].copy()
kcols=['accepted_key','study','prey']
matches=raw.groupby(kcols).value.max().rename('original_value').reset_index()
glo=d[d.dataset.eq('fricke')].drop_duplicates(kcols)
audit=glo.merge(matches,on=kcols,how='left')
pd.DataFrame([dict(raw_bat_rows=len(r),raw_zero=int(r.value.eq(0).sum()),raw_positive=int(r.value.gt(0).sum()),raw_positive_fleshy=int((r.value.gt(0)&r.fleshy.eq('f')).sum()),globi_exact_study_species_links=len(glo),globi_exact_positive=int(audit.original_value.gt(0).sum()),globi_exact_zero_only=int(audit.original_value.eq(0).sum()),globi_exact_unmatched=int(audit.original_value.isna().sum()),direct_exact_positive=int((raw.value.gt(0)&raw.fleshy.eq('f')).sum()))]).to_csv('outputs/fricke_zero_audit.csv',index=False)
raw=raw[raw.value.gt(0)&raw.fleshy.eq('f')]
d=pd.concat([d[~d.dataset.eq('fricke')],raw],ignore_index=True,sort=False)

d=d.drop_duplicates(['dataset','accepted_key','study','site','prey'])
# Logghe exact species, order-relative dispersal score and habitat affinities. Not observed vertical habitat.
z=zipfile.ZipFile('inputs/logghe.zip')
tax=pd.read_csv(z.open('taxon.txt'),sep='\t'); mo=pd.read_csv(z.open('measurementorfacts.txt'),sep='\t'); des=pd.read_csv(z.open('description.txt'),sep='\t')
tax['prey']=tax.scientificName.map(authorstrip); tax=tax[tax.prey.notna()&tax.taxonRank.eq('species')].copy()
# reject ambiguities
tax=tax[~tax.prey.duplicated(False)]
mo=mo[mo.measurementType.isin(['Body_size','Dispersal_ability'])]; mo['val']=pd.to_numeric(mo.measurementValue,errors='coerce'); mo=mo[((mo.measurementType=='Body_size')&mo.measurementUnit.eq('mm')&mo.val.gt(0))|((mo.measurementType=='Dispersal_ability')&mo.measurementUnit.eq('ratio within order')&mo.val.between(0,1))]
l=tax[['id','prey','order','family']].merge(mo.pivot_table(index='id',columns='measurementType',values='val',aggfunc='median'),on='id',how='left')
de=des[des.type.isin(['Diurnality','Habitat_forest','Habitat_grassland','Habitat_agriculture','Habitat_fresh_marshes'])].pivot_table(index='id',columns='type',values='description',aggfunc=lambda x:x.iloc[0] if x.nunique()==1 else np.nan)
l=l.merge(de,on='id',how='left')
l['log_length_mm']=np.log(l.Body_size)
for c in ['Habitat_forest','Habitat_grassland','Habitat_agriculture','Habitat_fresh_marshes']: l[c]=pd.to_numeric(l[c],errors='coerce')
l['nocturnal']=l.Diurnality.map({'nocturnal':1,'diurnal':0}) # cathemeral missing, not forced
l['order_dispersal']=l.Dispersal_ability
# relative within order rank, not an absolute movement length
l['order_dispersal_percentile']=l.groupby('order').order_dispersal.rank(pct=True)
l['source']='logghe'
# require documented GloBI taxon path includes the corresponding order or family if present to avoid homonyms
ins=d[d.domain.eq('arthropod')].merge(l,on='prey',how='left')
ok=[isinstance(p,str) and isinstance(f,str) and f in p.split(' | ') for p,f in zip(ins.target_taxon_path,ins.family)]
for c in ['log_length_mm','order_dispersal','order_dispersal_percentile','nocturnal','Habitat_forest','Habitat_grassland','Habitat_agriculture','Habitat_fresh_marshes']:ins.loc[~np.array(ok),c]=np.nan
# AnimalTraits actual reported mass, no allometric conversion. Not always adult or wet/dry; separate as sensitivity.
a=pd.read_csv('inputs/animaltraits_arthropod_mass.csv.gz');a['prey']=a.species.map(exact);a=a[a.prey.notna()&a['body mass - units'].eq('kg')].copy();a['mass']=pd.to_numeric(a['body mass'],errors='coerce');a=a[a.mass.gt(0)]
a=a.groupby(['prey','family'],as_index=False).mass.median();a=a[~a.prey.duplicated(False)].rename(columns={'family':'mass_family'});a['log_mass_mg']=np.log(a.mass*1e6)
ins=ins.merge(a[['prey','mass_family','log_mass_mg']],on='prey',how='left'); ok=[isinstance(p,str) and isinstance(f,str) and f in p.split(' | ') for p,f in zip(ins.target_taxon_path,ins.mass_family)];ins.loc[~np.array(ok),'log_mass_mg']=np.nan
# NeoFrugivory: source accepted species only, exclude conflicting duplicates, never transfer genus-level means.
p=pd.read_csv('inputs/neo_Plants.txt',sep='\t');p['prey']=p.Plant_name_accepted.map(exact)
p=p[p.prey.notna()&p.Plant_sp_current.map(exact).notna()].copy()
# species with multiple measurements: median of reported positive numeric values, category unanimous only
def unanimous(x):
 x=x.dropna().unique();return x[0] if len(x)==1 else np.nan
for c in ['fruit_wd_cm','fruit_le_cm','seed_wd_cm','seed_le_cm']:
 p[c]=pd.to_numeric(p[c],errors='coerce').where(lambda x:x>0)
p['life_form']=p.life_form.str.lower()
p=p.groupby('prey',as_index=False).agg(fruit_wd_cm=('fruit_wd_cm','median'),fruit_le_cm=('fruit_le_cm','median'),seed_wd_cm=('seed_wd_cm','median'),plant_family=('Plant_family_current',unanimous),life_form=('life_form',unanimous),fruit_type=('fruit_type',unanimous))
p['log_fruit_width_mm']=np.log(p.fruit_wd_cm*10);p['log_fruit_length_mm']=np.log(p.fruit_le_cm*10);p['log_seed_width_mm']=np.log(p.seed_wd_cm*10);p['tree_or_palm']=p.life_form.map({'tree':1,'palm':1,'shrub':0,'herb':0,'liana':0,'epiphyte':0})
plants=d[d.domain.eq('plant')].merge(p,on='prey',how='left')
ok=[(isinstance(f,str) and rf==f) if ds=='fricke' else (isinstance(path,str) and isinstance(f,str) and f in path.split(' | ')) for path,f,rf,ds in zip(plants.target_taxon_path,plants.plant_family,plants.raw_family,plants.dataset)]
for c in ['log_fruit_width_mm','log_fruit_length_mm','log_seed_width_mm','tree_or_palm']:plants.loc[~np.array(ok),c]=np.nan
# Strict resource matching for each study×bat×species. Duplicates across sites deduplicated for species profiles.
cols=['dataset','accepted_key','study','site','prey','domain']
metrics=['log_length_mm','order_dispersal_percentile','nocturnal','Habitat_forest','Habitat_grassland','Habitat_agriculture','Habitat_fresh_marshes','log_mass_mg','log_fruit_width_mm','log_fruit_length_mm','log_seed_width_mm','tree_or_palm']
D=pd.concat([ins,plants],ignore_index=True)
D[cols+metrics].to_pickle('inputs/linked.pkl')
out=[]
for (ds,dom),g in D.groupby(['dataset','domain']):
 q=g.drop_duplicates(['accepted_key','study','prey'])
 for c in metrics:
  s=q[q[c].notna()]
  if len(s):out.append([ds,dom,c,len(q),q.accepted_key.nunique(),len(s),s.prey.nunique(),s.accepted_key.nunique(),s.study.nunique()])
coverage=pd.DataFrame(out,columns=['dataset','domain','metric','all_exact_links','all_bats','matched_links','matched_prey','matched_bats','matched_studies'])
coverage.to_csv('outputs/link_coverage.csv',index=False);print(coverage.to_string(index=False))
print('source traits',len(l),len(p),len(a));print('union batbase exact',D[D.dataset.eq('batbase')].accepted_key.nunique())
