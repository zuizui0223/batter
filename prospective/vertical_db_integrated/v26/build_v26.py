"""Integrate acquired Cévennes original workbook records and acquisition receipts."""
import pathlib,sqlite3,sys,shutil,hashlib,json,collections
import openpyxl
base,out,raw=map(pathlib.Path,sys.argv[1:4]);assert base.resolve()!=out.resolve()
out.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(base,out)
c=sqlite3.connect(out);c.row_factory=sqlite3.Row
files=[raw/'cevennes_41598_2021_89660_MOESM1_ESM.xlsx',raw/'cevennes_41598_2021_89660_MOESM2_ESM.xlsx']
sha=['21b2934de8946658fa8e89949550541ab9176a966447ea8feb73fafdd0e4c280','024d189a85042e3bdce238be5349205ab588f3c3d2fea46997775bf538caf1df']
assert [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]==sha
a,b=[openpyxl.load_workbook(f,data_only=True,read_only=True) for f in files]
def read(w,s,head,key):
 vals=list(w[s].values);idx=next(i for i,r in enumerate(vals) if head in r)
 h=vals[idx]
 return [dict((name,v) for name,v in zip(h,r) if name is not None) for r in vals[idx+1:] if isinstance(r[h.index(key)],str) and '_' in r[h.index(key)]]
local=read(a,'local','SiteID','SiteID');land=read(a,'landscape','SiteID','SiteID');moth=read(b,'moth abundance','SiteID','SiteID');bat=read(b,'bat activity','SiteID','SiteID')
sites={r['SiteID'] for r in local};assert len(sites)==len(local)==len(land)==len(moth)==42 and sites=={r['SiteID'] for r in land}=={r['SiteID'] for r in moth}
def canon(s):
 if s in sites:return s
 if s.endswith('_rxs') and s[:-4]+'_res' in sites:return s[:-4]+'_res'
 raise ValueError(s)
assert len(bat)==84 and len({r['SiteNightID'] for r in bat})==84 and {canon(r['SiteID']) for r in bat}==sites
assert len({r['PairID'] for r in bat})==21
assert all(v==2 for v in collections.Counter(canon(r['SiteID']) for r in bat).values())
taxa={'Pip':'Pipistrellus pipistrellus','Barb':'Barbastella barbastellus','Hyp':'Hypsugo savii','Nyc':'Nyctalus spp.','Plec':'Plecotus spp.','Lhb':'Rhinolophus hipposideros','Pnk':'Pipistrellus nathusii/kuhlii','PigMin':'Pipistrellus pygmaeus/Miniopterus schreibersii','MyoNat':'Myotis nattereri'}
c.executescript("""
create table int_cevennes_bat_activity_v26(site_key text,site_original text,pair_id text,site_night_id text,night integer,source_column text,taxon_label text,maximum_error_risk_pct integer,activity_minutes integer,value_status text,layer_scope text,source_sha256 text,primary key(site_night_id,source_column));
create table int_cevennes_site_features_v26(site_key text,feature_scope text,feature_json text,source_sha256 text,primary key(site_key,feature_scope));
create table int_cevennes_alias_audit_v26(site_original text primary key,site_key text,match_rule text);
create table int_multisite_source_receipt_v26(source text primary key,receipt_json text);
""")
src='https://doi.org/10.1038/s41598-021-89660-z'
for r in bat:
 s=canon(r['SiteID']);assert s.rsplit('_',1)[0]==r['PairID']
 for k,v in taxa.items():
  for tol in (10,50):
   col=k+str(tol);n=r[col]
   status='published_value'
   if n=='NA':
    assert k=='PigMin' and s=='Aig_05_mix';n=None;status='source_NA_roost_outlier_exclusion'
   else:assert isinstance(n,int) and n>=0
   layer='ground_only_Batlogger' if k=='Pip' else 'layer_unspecified_stand_night_activity'
   c.execute('insert into int_cevennes_bat_activity_v26 values(?,?,?,?,?,?,?,?,?,?,?,?)',(s,r['SiteID'],r['PairID'],r['SiteNightID'],int(r['Night']),col,v,tol,n,status,layer,sha[1]))
for s in sorted({r['SiteID'] for r in bat}):
 t=canon(s);c.execute('insert into int_cevennes_alias_audit_v26 values(?,?,?)',(s,t,'exact' if s==t else 'one_to_one_pair_suffix_rxs_to_res_in_other_sheets'))
for scope,rs,hs in [('local',local,sha[0]),('landscape',land,sha[0]),('moth',moth,sha[1])]:
 for r in rs:
  assert r['SiteID'] in sites
  c.execute('insert into int_cevennes_site_features_v26 values(?,?,?,?)',(r['SiteID'],scope,json.dumps(r,ensure_ascii=False),hs))
for s in sorted(sites):
 pair=s.rsplit('_',1)[0]
 c.execute('insert into int_hierarchical_site_registry_v25 values(?,?,?,?,?,?,?,?)',('Cevennes','Froidevaux_2021',s,pair,'forest_stand','horizontal_composition_structure','horizontal_site_night_activity_layer_unspecified',src))
c.execute('insert into int_multisite_acquisition_v25 values(?,?,?,?,?)',('Cevennes',42,src,'original_supplement_recovered','42 stands, 21 pairs, 84 site nights; 9 taxa x 2 classification thresholds, not vertical layers; site covariates and moth counts'))
c.execute('insert into int_multisite_acquisition_v25 values(?,?,?,?,?)',('BDFFP',164,'https://doi.org/10.5061/dryad.0vt4b8h2d','download_requires_authentication','Dryad file metadata fetched; CSV download HTTP 401; Zenodo companion contains R scripts only; no point observations admitted'))
for k,v in json.loads((raw/'receipt.json').read_text()).items():c.execute('insert into int_multisite_source_receipt_v26 values(?,?)',(k,json.dumps(v,ensure_ascii=False)))
c.commit()
result={'tier_A_landscape':31,'prior_v24_sites_and_towers':46,'limousin_sites':44,'cevennes_stands':42,'cevennes_pairs':21,'cevennes_site_nights':84,'cevennes_activity_cells':c.execute('select count(*) from int_cevennes_bat_activity_v26').fetchone()[0],'cevennes_feature_records':c.execute('select count(*) from int_cevennes_site_features_v26').fetchone()[0],'distinct_registered_locations':c.execute("select count(*) from (select distinct landscape,site_key from int_hierarchical_site_registry_v25)").fetchone()[0],'BDFFP_observed_points_added':0,'vertical_quantitative_sites':10,'strict_vertical_sites':3,'integrity':c.execute('pragma integrity_check').fetchone()[0]}
assert result['integrity']=='ok' and result['distinct_registered_locations']==132
print(json.dumps(result,indent=2));(pathlib.Path(__file__).parent/'result_v26.json').write_text(json.dumps(result,indent=2)+'\n')
