"""Rebuild cross-PR database offline (Python 3 + pandas). No taxon or context imputation."""
import argparse, hashlib, json, sqlite3, tarfile
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--repo',type=Path,default=HERE.parents[1])
p.add_argument('--inputs',type=Path,default=None,help='optional local flat receipt-verified inputs')
p.add_argument('--out',type=Path,default=HERE/'generated')
args=p.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
receipts=json.loads((HERE/'input_receipts.json').read_text())
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
data={}; catalog=[]; source_catalog=[]
for r in receipts:
    f=(args.inputs/r['name']) if args.inputs else ((HERE/'inputs'/r['name']) if r['pr']!=183 else args.repo/r['path'])
    if not f.is_file():raise FileNotFoundError(f)
    b=f.read_bytes()
    assert blob(b)==r['blob'] and len(b)==r['bytes'], f
    if f.name.endswith('tar.gz') or r['name'].endswith('tar.gz'):
        with tarfile.open(f) as t:
            for m in t.getmembers():
                if m.isfile() and m.name.endswith('.csv'):
                    key='regional_'+Path(m.name).stem
                    data[key]=pd.read_csv(t.extractfile(m),low_memory=False)
                    source_catalog.append(dict(**r,table=key,member=m.name,rows=len(data[key])))
    else:
        key=r['name'].split('.csv')[0]
        data[key]=pd.read_csv(f,low_memory=False,compression='gzip' if r['name'].endswith('.gz') else None)
        source_catalog.append(dict(**r,table=key,member='',rows=len(data[key])))
master=data['species_177'].copy().rename(columns={'bat':'bat_key'}); ext=data['resource_matrix_179'].rename(columns={'accepted_key':'bat_key'})
assert master.bat_key.is_unique and ext.bat_key.is_unique and set(master.bat_key)==set(ext.bat_key)
keys=set(master.bat_key); canon=set(data['canonical_species'].accepted_key)
assert keys<=canon and len(keys)==1476
# Keep competing values, not silent overwrite. Reconciliation table distinguishes null coverage from conflicts.
audit=[]
for c in sorted(set(master.columns)&set(ext.columns)-{'bat_key'}):
    ab=master[['bat_key',c]].merge(ext[['bat_key',c]],on='bat_key',suffixes=('_177','_179'))
    a,b=ab[c+'_177'],ab[c+'_179']; both=a.notna()&b.notna()
    eq=(a==b)
    if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
        eq=(a.astype(float)-b.astype(float)).abs()<=1e-8*(1+a.astype(float).abs()+b.astype(float).abs())
    audit.append(dict(field=c,both=int(both.sum()),only_177=int((a.notna()&b.isna()).sum()),only_179=int((a.isna()&b.notna()).sum()),conflicts=int((both&~eq).sum())))
master=master.merge(ext.rename(columns={c:'ext__'+c for c in ext if c!='bat_key'}),on='bat_key',validate='one_to_one').copy()
# Full digit measurements only; the PR184 candidates are deliberately not promoted.
master['digit3_over_digit5_measured']=master.digit3_mm/master.digit5_mm
def norm(x):return str(x).strip().lower().replace(' ','_') if pd.notna(x) else None
def mapbat(x):
    k=norm(x)
    return k if k in keys else None
out=args.out/'BatNicheDB_Integrated_v1.sqlite'
if out.exists():out.unlink()
db=sqlite3.connect(out)
db.execute('PRAGMA foreign_keys=ON')
def save(name,d,role,grain,note):
    d.to_sql(name,db,index=False,if_exists='fail')
    catalog.append(dict(table=name,rows=len(d),role=role,grain=grain,note=note))
save('species_master',master,'primary species backbone','MDD species','PR177 + PR179; ext__ fields preserve source, no imputation')
db.execute('CREATE UNIQUE INDEX species_master_key ON species_master(bat_key)')
save('species_field_reconciliation',pd.DataFrame(audit),'audit','field','Comparable same-named source columns; not overwritten')
# Immutable inputs, mapped exact taxon if available; source table/row is a stable pointer, not new independent sampling.
crosswalk=[]
for name,d in data.items():
    d=d.copy()
    d.insert(0,'source_row',range(1,len(d)+1))
    field=next((c for c in ['accepted_key','bat','species','key','animal'] if c in d and not pd.api.types.is_numeric_dtype(d[c])),None)
    if name in ['three172_species','fruit170_observed_height']:field='Unnamed: 0'
    if field:
        raw=d[field]
        d['bat_key']=raw.map(mapbat)
        if name=='bird_bat_profiles_180':
            d.loc[d.guild!='bat','bat_key']=None
        valid=d.guild.eq('bat') if name=='bird_bat_profiles_180' else raw.notna()
        for x,n in raw[valid].value_counts().items():crosswalk.append(dict(source_table=name,source_name=x,bat_key=mapbat(x),rows=n,status='exact_MDD' if mapbat(x) else ('canonical_not_MDD' if norm(x) in canon else 'unresolved')))
    pair_fields={'fruit170_pairs':('a','b'),'atlas173_congeneric_pairs':('key_a','key_b'),'atlas173_diet_pairs_dedup':('key_a','key_b'),'vertical177_dyads':('bat1','bat2')}
    if name in pair_fields:
        for pos,col in zip(('a','b'),pair_fields[name]):
            d['bat_key_'+pos]=d[col].map(mapbat)
    is_prior=name.startswith(('fruit170_','three172_','coupling170','chain170','variance170'))
    save('src_'+name,d,'prior analysis input/result' if is_prior else 'source snapshot','source-native row (see original columns)','May overlap other source snapshots; do not pool counts across representations; old metrics not harmonized to current endpoints')
    db.execute(f'CREATE UNIQUE INDEX "ix_{name}_row" ON "src_{name}"(source_row)')
    if field:db.execute(f'CREATE INDEX "ix_{name}_bat" ON "src_{name}"(bat_key)')
save('taxon_crosswalk',pd.DataFrame(crosswalk),'audit','source table × original taxon','Exact name key only; birds are not matched to bat species')
# Source-local context IDs must not be silently treated as the same forest/period.
def context(namespace,*bits):return namespace+'|'+json.dumps([None if pd.isna(x) else str(x) for x in bits],ensure_ascii=False,separators=(',',':'))
v=data['vertical_177'].copy()
v.insert(0,'source_row',range(1,len(v)+1));v['bat_key']=v.bat.map(mapbat)
assert v.bat_key.notna().all() and not v.duplicated(['unit','bat_key']).any()
v['context_id']=v.unit.map(lambda x:context('vertical_177',x))
save('vertical_binary',v,'analysis observation','source panel/station/period × species × method','Effort-corrected upper share; captures/acoustics not pooled')
db.execute('CREATE UNIQUE INDEX vertical_binary_key ON vertical_binary(context_id,bat_key)')
tri=data['native_three_layer_177'].copy();tri.insert(0,'source_row',range(1,len(tri)+1));tri['bat_key']=tri.accepted_key.map(mapbat)
tri['context_id']=tri.unit.map(lambda x:context('native_three_layer_177',x))
save('vertical_native_three_layer',tri,'alternative observation','source panel/period × species × method','Native 3-layer distribution; not additional independent survey')
# Standardize *profile* rows but retain original endpoint, gate and scale and study-local IDs.
t=[]
for name in ['fruit_profiles_178','prey_profiles_174','bird_bat_profiles_180','plant_study_179','insect_study_179']:
    for i,r in enumerate(data[name].to_dict('records'),1):
        group=r.get('guild','bat'); animal=r.get('bat',r.get('animal'))
        ep=r.get('endpoint',r.get('metric','log_length_mm'))
        dataset=r.get('dataset',r.get('source','fruit_links_178'))
        unit=r.get('unit',r.get('study'))
        # Duplicated alternative gates/versions preserved, never pooled. Original source row retains breadth and other fields.
        scale=('proportion_or_index' if ep in ['green_brown','ratio_exceed','ratio_inclusive_exceed','night','night_strict','dispersal','size'] else 'source_log_dimension_or_ratio')
        known=r.get('known',r.get('matched')); total=r.get('total',r.get('exact'))
        coverage=r.get('coverage')
        if coverage is None and pd.notna(known) and pd.notna(total) and total>0:coverage=known/total
        t.append(dict(profile_id=f'{name}:{i}',source_table='src_'+name,source_row=i,dataset=dataset,study=r.get('study'),
                      context_id=context(name,dataset,r.get('study'),unit),unit=unit,region=r.get('region',r.get('realm',r.get('country'))),
                      consumer=animal,consumer_group=group,bat_key=mapbat(animal) if group=='bat' else None,
                      endpoint=ep,scale=scale,value=r.get('value',r.get('mean')),known=known,total=total,coverage=coverage,
                      gate=r.get('gate'),version=r.get('version'),scope=r.get('scope'),channel=r.get('channel'),
                      location_grain='published study/unit; not same-site-date match'))
t=pd.DataFrame(t)
save('trophic_profiles',t,'analysis profiles','source study/unit × consumer × endpoint × gate/version','Overlapping profiles; keep dataset/endpoint/gate separate; stature is not fruit height, links not consumption')
db.execute('CREATE UNIQUE INDEX trophic_profile_id ON trophic_profiles(profile_id)')
db.execute('CREATE INDEX trophic_bat ON trophic_profiles(bat_key)')
# Paired evidence: plot-level within-source, no cross-survey label matching.
ap=data['apennines_passes'].copy()
ar=data['apennines_resource'].copy()
assert ar.groupby('Plot').size().eq(2).all() and set(ap.Plot)==set(ar.Plot)
ap['context_id']=ap.Plot.map(lambda x:context('Cistrone_Apennines',x))
ap['bat_key']=ap.key.map(mapbat)
ar['context_id']=ar.Plot.map(lambda x:context('Cistrone_Apennines',x))
save('apennines_bat',ap,'paired evidence','plot × reported species','Detected passes; period not explicitly resolved in source table; no nightly matching')
save('apennines_resource',ar,'paired evidence','plot × layer','Measured trap count; same plot, no consumed prey')
sw=data['swiss_plot_year'].copy()
assert not sw.duplicated(['plot','year','group']).any()
sw['context_id']=[context('Swiss_2023_2024',a,b) for a,b in zip(sw['plot'],sw['year'])]
sw['bat_key']=sw.group.map(lambda x:mapbat('pipistrellus_pipistrellus') if x=='Ppipi' else None)
maskcols=[c for c in sw if c.endswith(('_upper','_lower','_contrast'))]
swr=sw[['context_id','plot','year','cover','pai','ch','chsd']+maskcols].drop_duplicates()
assert len(swr)==66 and swr.context_id.is_unique
save('swiss_resource',swr,'paired evidence','plot × year','Prey masks overlap; not independent taxonomic abundances. Source collection round matched; not nightly.')
save('swiss_bat',sw[['context_id','plot','year','group','bat_key','upper_active','lower_active','upper_bins','lower_bins','y']],
     'paired evidence','plot × year × acoustic group','Ppipi only species; LRE/MRE/SRE are guilds. Activity bins, not passes.')
contexts=[]
for _,r in v.drop_duplicates('context_id').iterrows():contexts.append(dict(context_id=r.context_id,source='vertical_177',location=r.landscape_id,station=r.station,period=r.period,method=r.method,join_class='vertical_only'))
for _,r in tri.drop_duplicates('context_id').iterrows():contexts.append(dict(context_id=r.context_id,source='native_three_layer_177',location=r.landscape_id,station=None,period=r.period,method=r.method,join_class='alternative_vertical'))
for _,r in t.drop_duplicates('context_id').iterrows():contexts.append(dict(context_id=r.context_id,source=r.source_table,location=r.unit,station=None,period=None,method=None,join_class='trophic_only'))
for _,r in ar.drop_duplicates('context_id').iterrows():contexts.append(dict(context_id=r.context_id,source='Cistrone_Apennines',location='Apennines',station=r.Plot,period=None,method='acoustic/trap',join_class='paired_plot'))
for _,r in swr.iterrows():contexts.append(dict(context_id=r.context_id,source='Swiss_2023_2024',location='Swiss study',station=r['plot'],period=str(r.year),method='acoustic/trap',join_class='paired_plot_year_collection_round'))
ctx=pd.DataFrame(contexts);assert ctx.context_id.is_unique
save('context_registry',ctx,'reference','source-native context','No locality-name crosswalk implies co-observation')
db.execute('CREATE UNIQUE INDEX context_key ON context_registry(context_id)')
# Same-row views: never form a species x forest x food Cartesian product.
db.execute("""CREATE VIEW vertical_with_species AS SELECT v.*,s.family,s.genus,s.guild,s.climate_primary,s.digit3_mm,s.digit5_mm,s.digit_basis,s.peak_frequency_khz,s.mass_g,s.bio1_mean,s.bio12_mean FROM vertical_binary v JOIN species_master s USING(bat_key)""")
db.execute("""CREATE VIEW trophic_with_species AS SELECT t.*,s.family,s.genus,s.guild,s.climate_primary,s.digit3_mm,s.digit5_mm,s.digit_basis,s.peak_frequency_khz,s.mass_g FROM trophic_profiles t JOIN species_master s USING(bat_key) WHERE t.consumer_group='bat'""")
db.execute("""CREATE VIEW apennines_paired AS SELECT b.*,r.Stratum,r.Height_m,r.n_traps,r.Total_individuals,r.Coleoptera,r.Diptera,r.Hymenoptera,r.Lepidoptera,r.Trichoptera FROM apennines_bat b JOIN apennines_resource r USING(context_id)""")
db.execute("""CREATE VIEW swiss_paired AS SELECT b.*,r.cover,r.pai,r.ch,r.chsd,r.LRE_upper,r.LRE_lower,r.MRE_upper,r.MRE_lower,r.Ppipi_upper,r.Ppipi_lower,r.SRE_upper,r.SRE_lower FROM swiss_bat b JOIN swiss_resource r USING(context_id)""")
# Evidence coverage on fixed backbone, not a claimed local all-axis joint dataset.
coverage=pd.DataFrame({'bat_key':master.bat_key,'guild':master.guild,'climate_primary':master.climate_primary,
 'full_digits':master[['digit3_mm','digit5_mm']].notna().all(axis=1),'peak':master.peak_frequency_khz.notna(),
 'mass':master.mass_g.notna()})
coverage['food_link']=coverage.bat_key.isin(data['canonical_food_links'].accepted_key)
coverage['trophic_profile_value']=coverage.bat_key.isin(t.loc[(t.consumer_group=='bat')&t.value.notna(),'bat_key'])
for method in ['capture','acoustic']:
    eligible=v[(v.method==method)&(v.n>=5)]
    coverage[method+'_n5']=coverage.bat_key.isin(eligible.bat_key)
coverage['any_vertical_n5']=coverage.capture_n5|coverage.acoustic_n5
coverage['all_species_level_axes']=coverage.climate_primary&coverage.full_digits&coverage.peak&coverage.trophic_profile_value&coverage.any_vertical_n5
save('species_coverage',coverage,'audit','MDD species','Species-level intersection, NOT co-located data')
cov=[]
for guild,g in [('all',coverage),*coverage.groupby('guild')]:
    cov.append({'guild':guild,'species':len(g),**{c:int(g[c].sum()) for c in coverage.columns if c not in ['bat_key','guild']}})
pd.DataFrame(cov).to_csv(args.out/'coverage.csv',index=False)
# Ensure exact context and taxon links. Candidate admission and duplicated masks must remain separate.
for table in ['vertical_binary','vertical_native_three_layer','trophic_profiles','apennines_bat','apennines_resource','swiss_bat','swiss_resource']:
    assert db.execute(f'SELECT COUNT(*) FROM "{table}" t LEFT JOIN context_registry c USING(context_id) WHERE c.context_id IS NULL').fetchone()[0]==0
for table in ['vertical_binary','vertical_native_three_layer','trophic_profiles','apennines_bat','swiss_bat']:
    assert db.execute(f'SELECT COUNT(*) FROM "{table}" t LEFT JOIN species_master s USING(bat_key) WHERE t.bat_key IS NOT NULL AND s.bat_key IS NULL').fetchone()[0]==0
assert not data['na_digits_184'].primary_db_eligible.any()
assert not data['na_species_184'].joint_primary_ready.any()
assert db.execute('SELECT count(*) FROM vertical_with_species').fetchone()[0]==len(v)
assert db.execute('SELECT count(*) FROM swiss_paired').fetchone()[0]==264
assert db.execute('SELECT count(*) FROM apennines_paired').fetchone()[0]==2*len(ap)
save('input_catalog',pd.DataFrame(source_catalog),'provenance','source table/member','Git blob SHA and original ref verified')
save('table_catalog',pd.DataFrame(catalog),'provenance','table','Table grain and role')
db.commit();assert db.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
# Materialized reusable tables in addition to the SQLite build (gzip timestamp fixed).
for name in ['species_master','vertical_binary','trophic_profiles','context_registry']:
    pd.read_sql_query(f'SELECT * FROM {name}',db).to_csv(args.out/(name+'.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
db.close()
pd.DataFrame(catalog).to_csv(args.out/'table_catalog.csv',index=False)
pd.DataFrame(source_catalog).to_csv(args.out/'input_catalog.csv',index=False)
pd.DataFrame(audit).to_csv(args.out/'reconciliation.csv',index=False)
pd.DataFrame(crosswalk).query("status!='exact_MDD'").to_csv(args.out/'unmatched_taxa.csv',index=False)
# Reproducible report, non-additive source support.
summary={'input_files':len(receipts),'source_tables':len(data),'total_tables':len(catalog),'master_species':len(master),'canonical_species':len(canon),
 'master_columns':len(master.columns),'canonical_sites':len(data['canonical_sites']),'canonical_food_rows':len(data['canonical_food_links']),
 'canonical_resource_rows':len(data['canonical_resources']),'vertical_binary_rows':len(v),'vertical_native_three_layer_rows':len(tri),
 'vertical_n5':{m:{'rows':len(g),'species':g.bat_key.nunique(),'landscapes':g.landscape_id.nunique()} for m,g in v[v.n>=5].groupby('method')},
 'trophic_profiles':len(t),'trophic_profiles_by_source':t.groupby('source_table').size().to_dict(),
 'trophic_bat_profiles':int(t.consumer_group.eq('bat').sum()),'trophic_bird_profiles':int(t.consumer_group.eq('bird').sum()),
 'regional_diet_units':data['regional_diet_sample_incidence'].unit.nunique(),
 'regional_local_all_four':int(data['regional_regional_evidence_matrix'].local_all_four.sum()),
 'na_joint_primary_ready':int(data['na_species_184'].joint_primary_ready.sum()),
 'apennines_plots':ar.Plot.nunique(),'swiss_plots':sw['plot'].nunique(),'swiss_plot_years':len(swr),
 'measured_resource_height_rows':len(data['resource_height_165']),'contexts':len(ctx),
 'pr170_grid_cells':len(data['fruit170_cells']),'pr170_species':len(data['fruit170_species']),'pr172_species_rows':len(data['three172_species']),
 'atlas173_congeneric_pair_rows':len(data['atlas173_congeneric_pairs']),'vertical177_dyad_rows':len(data['vertical177_dyads']),
 'integrity':'ok'}
(args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
