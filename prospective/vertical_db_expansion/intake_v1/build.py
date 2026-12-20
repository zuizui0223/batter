"""Build additive native database. Base never mutated; incompatible units kept separate."""
import csv,hashlib,io,json,sqlite3,zipfile,os
from pathlib import Path
import pandas as pd
p=Path(__file__).parent
base=p.parent/'frozen.zip'
assert hashlib.sha256(base.read_bytes()).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
manifest=json.loads((p/'source_manifest.json').read_text())
for r in manifest:
 b=(p/'source'/r['path']).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==r['blob'],r['path']
with zipfile.ZipFile(base) as z: b=z.read('BatVerticalDB_v0.9_design.sqlite')
dest=p/'BatVerticalDB_expanded.sqlite';dest.write_bytes(b)
c=sqlite3.connect(dest)
before={t:c.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0] for t, in c.execute("SELECT name FROM sqlite_master WHERE type='table'")}
registry=[]
def put(name,df,source,role,gate):
 assert name not in before and not df.empty
 df.to_sql(name,c,index=False,if_exists='fail')
 registry.append(dict(table_name=name,rows=len(df),source=source,role=role,gate=gate,add_to_binary=False,independent_holdout_eligible=False))
def tab(path):return pd.read_csv(p/'source'/path,keep_default_na=False)
for r in manifest:
 path=r['path'];stem=Path(path).stem
 if not path.endswith('.csv') or stem in ('diet_native_additions','representation_registry','source_manifest','joined','sources'):continue
 if path.startswith('local_diet/'):role='alternative_resource_view';gate='overlap; do not sum with capture/diet matrices'
 elif stem in ('capture_native_additions','cistrone_bat_native'):role='native_alternate_height';gate='same campaign; no additive binary'
 elif stem in ('iwokrama','pakitza'):role='new_landscape_native';gate='rounded or effort unknown; ordinal only'
 elif stem=='locations_supplement':role='environment_location';gate='source scope only'
 elif stem=='ref2018':role='traits';gate='sex-specific measurements; concept review'
 else:role='resource_or_environment';gate='source unit only; no binary pooling'
 put('exp_'+stem,tab(path),path+'@'+r['blob'],role,gate)
# Taï selected original count cells, native names and separate effort
tai=tab('v37/tai/joined.csv');rows=[]
for _,r in tai.iterrows():
 for year,L,U,le,ue in [(1996,'L0','U0',972,1080),(1997,'L1','U1',1201.25,1800.75)]:
  for layer,col,eff in [('lower',L,le),('upper',U,ue)]:
   rows.append(dict(landscape='Tai',campaign='Henry2004_Tai',year=year,layer=layer,taxon_original=r['key'],count=int(r[col]),effort_net_hours=eff,source_doi='10.1017/S0266467404006145',source_locator='Table 1 via v29/samples.py and v37/tai/joined.csv',note='six taxa selected on both years; stations differ by layer; original taxonomic concepts'))
d=pd.DataFrame(rows);assert len(d)==24 and d['count'].sum()==499
put('exp_tai_layer_counts',d,'v29/samples.py; v37/tai/joined.csv','new_landscape_native','sensitivity; selected taxa and station confounding')
put('exp_tai_traits',tab('v37/tai/sources.csv'),'v37/tai/sources.csv','trait_metadata','original names and source uncertainty')
# The previous committed CSV was truncated and contains tool warning text. Regenerate from actual archived source JSON.
s=json.loads((p/'source/association_review/source_0.json').read_text());rows=[]
for bat,v in s['early']['rows'].items():
 assert sum(v[:-1])==v[-1]
 for food,n in zip(s['early']['columns'][:-1],v[:-1]):
  rows.append(dict(campaign='SaltoMorato_2007_2008_diet',bat_original=bat,food_original=food,count=n,denominator=v[-1],source=s['early']['url'],unit='food category count',zero_status='source zero' if n==0 else 'positive'))
t=pd.read_csv(io.StringIO(s['late']['raw']),sep='\t',index_col=0)
for bat in t:
 for food,n in t[bat].items():
  rows.append(dict(campaign='SaltoMorato_2013_2014_diet',bat_original=bat,food_original=food,count=n,denominator=int(t[bat].sum()),source='https://doi.org/10.1002/oik.11609',unit='food incidence count',zero_status='source zero' if n==0 else 'positive'))
diet=pd.DataFrame(rows);assert len(diet)==389 and (diet['count']>0).sum()==113
put('exp_diet_native_recovered',diet,'association_review/source_0.json@5419789f22b43f214a8b18f9eb2c249a10ba070c','diet','regenerated; non-independent incidence; overlapping layer diet possible')
# Makiling presence: blanks = not listed, not biological absence.
m=pd.read_csv(p/'new/makiling2020.csv');assert list(m.iloc[:,2:].sum())==[6,8,7] and len(m)==13
m=m.melt(id_vars=['taxon_original','guild_original'],var_name='layer',value_name='listed')
m['campaign']='Gonzalez2020_Makiling';m['landscape']='Makiling';m['source_doi']='10.3897/BDJ.8.e56999';m['locator']='Table 5 pp18-19';m['period']=m.layer.map({'understorey':'2016-07','subcanopy':'2017-03/04','canopy':'2018-02/03'})
m['note']='Table plus=1 blank=0; not true absence; effort/year confounded; E. robusta prose conflicts with subcanopy table'
put('exp_makiling_presence',m,'Gonzalez et al 2020 Table 5','new_campaign_same_landscape','presence only; no independent landscape')
n=pd.read_csv(p/'new/nigeria2019_table1.csv',keep_default_na=False);x=n.iloc[:,1:-1].apply(pd.to_numeric,errors='coerce').fillna(0)
assert (x.sum(axis=1)==n.total).all() and n.total.sum()==239
n['source_doi']='10.11609/jott.5294.11.14.14788-14801';n['note']='PDF text extraction; locality column totals inconsistent with abstract; quarantine; do not correct by inference'
put('exp_nigeria_quarantine',n,'Tanshi et al 2019 Table 1','new campaign horizontal','column position conflict; 159/35/45 vs printed 130/64/45; no stratum assignment')
# Existing source native aux tables are not duplicated; register pointers including San Rafael and Francis etc.
for t in ['native_observations','aux_francis','aux_andreozzi_composition','aux_andreozzi_effort','aux_andreozzi_bounds','aux_whybird','aux_menzel','aux_yurubi','aux_yurubi_metadata']:
 registry.append(dict(table_name=t,rows=before[t],source='frozen.sqlite existing table',role='existing_native_keep',gate='original gates preserved',add_to_binary=False,independent_holdout_eligible=False))
sc=pd.read_csv(p/'screen_660.csv',keep_default_na=False);assert len(sc)==660 and sc.record_id.nunique()==660
put('exp_candidate_screen',sc,'two exact search artifacts + merge_search.py + screen.py','bibliography','metadata triage only')
pd.DataFrame(registry).to_sql('exp_integration_registry',c,index=False,if_exists='fail')
# preserve every old table count and each original table value (SQLite except order not needed)
orig=sqlite3.connect(':memory:');orig.deserialize(b)
for t,n in before.items():
 assert c.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0]==n
 # equality in row order; same unchanged native database
 assert list(c.execute(f'SELECT * FROM "{t}"'))==list(orig.execute(f'SELECT * FROM "{t}"'))
assert c.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
c.commit()
summary={'frozen_binary_pairs':before['v09_pair_decisions'],'frozen_native_rows':before['native_observations'],'new_module_tables':sum(x['table_name'].startswith('exp_') for x in registry),'new_module_rows_including_bibliography':sum(x['rows'] for x in registry if x['table_name'].startswith('exp_')),'new_module_rows_excluding_bibliography':sum(x['rows'] for x in registry if x['table_name'].startswith('exp_') and x['table_name']!='exp_candidate_screen'),'primary_new_forests':0,'screen_counts':sc.title_stage.value_counts().to_dict(),'africa_asia_title_hints':int(sc.africa_asia_title_hint.sum()),'integrity':'ok; all frozen rows equal','registry':registry}
(p/'integration_result.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
pd.DataFrame(registry).to_csv(p/'integration_registry.csv',index=False)
print(json.dumps({k:v for k,v in summary.items() if k!='registry'},indent=2))
