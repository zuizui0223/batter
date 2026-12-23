"""Add original published horizontal site matrices; distinguish point-level vertical data."""
import pathlib,sqlite3,csv,sys,json,shutil,collections,hashlib,math
base,out=map(pathlib.Path,sys.argv[1:3]);root=pathlib.Path(__file__).parent
assert base.resolve()!=out.resolve();out.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(base,out)
c=sqlite3.connect(out);c.row_factory=sqlite3.Row
c.executescript("""
create table int_hierarchical_site_registry_v25 (landscape text,study_block text,site_key text,parent_site text,unit_type text,endpoint text,qualification text,source text,primary key(landscape,study_block,site_key,endpoint));
create table int_limousin_site_v25(site_id text primary key,department text,commune_table3 text,site_table3 text,commune_table5 text,site_table5 text,stations_both_layers integer,five_min_bins integer,weighted_contacts real,weighted_contacts_hour real,richness integer,richness_pct real,species_rate_sum real,rate_excess real,rate_audit text,source_sha256 text);
create table int_limousin_site_species_v25(site_id text,taxon text,weighted_contacts_hour real,value_status text,endpoint text,primary key(site_id,taxon));
create table int_multisite_acquisition_v25(study text,nominal_points integer,source_url text,status text,notes text);
""")
c.execute("""insert into int_hierarchical_site_registry_v25 select distinct landscape,study_block,site_key,landscape,unit_type,endpoint,status,source_id from int_validation_panel_v24 where unit_type in ('forest_plot','forest_site','tower_station')""")
meta=list(csv.DictReader((root/'limousin_sites.csv').open()));obs=list(csv.DictReader((root/'limousin_horizontal.csv').open()))
assert len(meta)==44 and len(obs)==1100
sha='50ed08a9ac854e184aa5002226945143f7682d3ab1efb44ef2e16d4a2e6964a0'
url='https://gmhl.asso.fr/wp-content/uploads/2023/06/GMHL_2020_Stratification-verticale-activite-chiropteres-forestiers.pdf'
counts=collections.Counter();sums=collections.defaultdict(float)
for r in obs:
 v=float(r['weighted_contacts_hour']) if r['weighted_contacts_hour'] else None
 if v is not None and v>0:counts[r['site_id']]+=1;sums[r['site_id']]+=v
 c.execute('insert into int_limousin_site_species_v25 values(?,?,?,?,?)',(r['site_id'],r['taxon'],v,r['value_status'],'horizontal_layer_pooled_weighted_rate'))
for r in meta:
 i=r['site_id'];assert counts[i]==int(r['richness'])
 diff=sums[i]-float(r['weighted_contacts_hour'])
 status='excess_over_reported_all_taxa_flag' if diff>0.3 else 'no_large_positive_excess'
 c.execute('insert into int_limousin_site_v25 values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(*r.values(),sums[i],diff,status,sha))
 c.execute('insert into int_hierarchical_site_registry_v25 values(?,?,?,?,?,?,?,?)',('Limousin','Barataud_Giosa_2020',i,'Limousin','forest_site','horizontal_composition','horizontal_published_rates_flagged' if diff>0.3 else 'horizontal_published_rates',url))
c.execute('insert into int_multisite_acquisition_v25 values(?,?,?,?,?)',('Limousin',44,url,'published_site_tables_recovered','Table 3 and 5; species rates pool both layers; 44 sites; 2 excess rate flags; not vertical validation'))
# Optional archive results are recorded by subsequent source-specific adapter; do not silently add nominal points.
receipt=pathlib.Path(sys.argv[3]) if len(sys.argv)>3 else None
if receipt and receipt.exists():
 c.execute('create table int_multisite_source_receipt_v25 (source text primary key,receipt_json text)')
 for k,v in json.loads(receipt.read_text()).items():c.execute('insert into int_multisite_source_receipt_v25 values(?,?)',(k,json.dumps(v,ensure_ascii=False)))
c.commit()
result={'tier_A_landscapes':31,'prior_distinct_sites_and_towers':46,'limousin_horizontal_sites':len(meta),'limousin_horizontal_cells':len(obs),'limousin_positive_species_site_cells':sum(counts.values()),'limousin_rate_audit_flags':c.execute("select count(*) from int_limousin_site_v25 where rate_audit like 'excess%'").fetchone()[0],'registered_distinct_locations':c.execute("select count(*) from (select distinct landscape,site_key from int_hierarchical_site_registry_v25)").fetchone()[0],'vertical_quantitative_sites_prior':10,'integrity':c.execute('pragma integrity_check').fetchone()[0]}
assert result['integrity']=='ok';print(json.dumps(result,indent=2));(root/'result_v25.json').write_text(json.dumps(result,indent=2)+'\n')
