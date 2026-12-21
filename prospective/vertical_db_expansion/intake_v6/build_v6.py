"""Append original paired net counts without altering the frozen model design."""
import argparse,csv,sqlite3,shutil,json,pathlib,math
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');a=p.parse_args()
here=pathlib.Path(__file__).parent
assert pathlib.Path(a.base).resolve()!=pathlib.Path(a.output).resolve()
assert not pathlib.Path(a.output).exists()
shutil.copyfile(a.base,a.output)
c=sqlite3.connect(a.output)
def metrics(view):
    return c.execute(f'select count(*),count(distinct pair_id),count(distinct landscape_id) from {view}').fetchone()
assert metrics('v5_retrospective_binary')==(1500,750,30)
assert c.execute("select count(*) from v5_retrospective_binary where lower(landscape_id) like '%botelho%' or lower(forest) like '%botelho%' or source_url like '%36514%'").fetchone()[0]==0
frozen=metrics('binary_observations')
holdout=c.execute('select count(*) from binary_observations where independent_holdout_eligible="true"').fetchone()[0]
with open(here/'botelho2020_counts.csv',encoding='utf-8') as fp: rows=list(csv.DictReader(fp))
assert len(rows)==34 and len({r['taxon_original'] for r in rows})==34
methods=['ground','canopy','roost']
assert [sum(int(r[m]) for r in rows) for m in methods]==[304,41,67]
assert [sum(int(r[m])>0 for r in rows) for m in methods]==[22,14,11]
assert all(int(r[m])>=0 for r in rows for m in methods)
source='https://doi.org/10.3897/zoologia.37.e36514'
c.execute('CREATE TABLE v6_botelho_source_counts(taxon_original TEXT PRIMARY KEY, ground INTEGER, canopy INTEGER, roost INTEGER)')
c.executemany('INSERT INTO v6_botelho_source_counts VALUES (?,?,?,?)',[(r['taxon_original'],*(int(r[m]) for m in methods)) for r in rows])
c.execute('CREATE TABLE v6_botelho_native (landscape_id TEXT, taxon_original TEXT, method TEXT, count INTEGER, effort REAL, effort_unit TEXT, height_min_m REAL, height_max_m REAL, source_url TEXT, source_locator TEXT, PRIMARY KEY(taxon_original,method))')
effort={'ground':39600,'canopy':2017.5,'roost':42}
heights={'ground':(.5,3),'canopy':(8,10.5),'roost':(None,None)}
for r in rows:
    for m in methods:
        c.execute('INSERT INTO v6_botelho_native VALUES (?,?,?,?,?,?,?,?,?,?)',('Carlos_Botelho',r['taxon_original'],m,int(r[m]),effort[m],'m2h' if m!='roost' else 'search_h',*heights[m],source,'Table 1 pp4-5; methods p2; abstract p1'))
cols=[r[1] for r in c.execute('pragma table_info(binary_observations)')]
c.execute('CREATE TABLE v6_botelho_binary AS SELECT * FROM binary_observations WHERE 0')
for r in rows:
    if int(r['ground'])+int(r['canopy'])==0: continue
    key=r['taxon_original'].lower().replace(' ','_')
    for m,layer in [('ground','lower'),('canopy','upper')]:
        d=dict(pair_id='Carlos_Botelho|capture|pooled|'+key,campaign_id='Claudio2020_PECB_2016_17',landscape_id='Carlos_Botelho',forest='Carlos Botelho State Park',condition='pooled',method='capture',layer=layer,taxon_original=r['taxon_original'],taxon_key=key,taxon_resolution='source_label_pending_current_mapping',count=int(r[m]),count_status='source_exact',effort_m2h=effort[m],effort_upper_lower_ratio=effort['canopy']/effort['ground'],native_height_note='ground 0.5-3 m; elevated net approx 8-10.5 m (not necessarily top canopy)',height_min_m=heights[m][0],height_max_m=heights[m][1],effort_note='48 nights; 10 ground nets and one elevated net each night; pooled park-level effort',unit_note='net capture records; roost excluded; independent individuals not asserted',source_url=source,source_locator='Table 1 pp4-5; methods p2; abstract p1',role='retrospective_landscape_validation',rights='CC BY; Claudio et al. 2020',taxonomy_gate='source_label_pending_current_mapping',primary_admission='landscape_retrospective_only',effort_source_url=source,prior_analysis_exposure='candidate_bibliography_preexisting; model_exposure_not_established',independent_holdout_eligible='false',capture_count_type='capture_events',view_id='v6_retrospective_binary',source_origin='Claudio2020 Table 1',effort_quality='reported_m2h',count_unit='capture_record',analysis_gate='paired_park_scale; elevated_net_only_8-10.5m; low_upper_effort; microhabitat and GEDI not linked')
        c.execute('INSERT INTO v6_botelho_binary VALUES ('+','.join('?' for _ in cols)+')',[d.get(k) for k in cols])
c.execute('CREATE VIEW v6_retrospective_binary AS SELECT * FROM v5_retrospective_binary UNION ALL SELECT * FROM v6_botelho_binary')
assert metrics('v6_retrospective_binary')==(1554,777,31)
assert c.execute('select count(*) from v6_botelho_native').fetchone()[0]==102
assert c.execute('select sum(count) from v6_botelho_binary').fetchone()[0]==345
assert c.execute('select count(*) from v6_botelho_binary where independent_holdout_eligible!="false"').fetchone()[0]==0
assert frozen==metrics('binary_observations') and holdout==c.execute('select count(*) from binary_observations where independent_holdout_eligible="true"').fetchone()[0]
# Keep source-level screening decisions keyed to existing 660 records when available.
audit=list(csv.DictReader(open(here/'source_audit.csv',encoding='utf-8')))
c.execute('CREATE TABLE v6_source_audit(source_id TEXT, region TEXT, status TEXT, source_url TEXT, reason TEXT)')
c.executemany('INSERT INTO v6_source_audit VALUES (?,?,?,?,?)',[tuple(r[k] for k in ('source_id','region','status','source_url','reason')) for r in audit])
# Coverage only: exact source labels against frozen feature registry, not taxonomic adjudication.
coverage=dict(c.execute('select taxon_key, functional_mass_AR_PF_diet from species_feature_coverage').fetchall())
keys={r[0] for r in c.execute('select distinct taxon_key from v6_botelho_binary')}
result={'base_cells_pairs_landscapes':metrics('v5_retrospective_binary'),'retrospective_cells_pairs_landscapes':metrics('v6_retrospective_binary'),'native_rows':102,'net_captures':345,'roost_captures_excluded':67,'net_taxa':27,'effort_m2h':{m:effort[m] for m in ('ground','canopy')},'upper_lower_effort_ratio':effort['canopy']/effort['ground'],'layer_capture_rate_per_1000_m2h':{'lower':304/39600*1000,'upper':41/2017.5*1000},'exact_label_registry_matches':len(keys&coverage.keys()),'functional_mass_AR_PF_diet_exact_label_matches':sum(bool(coverage.get(k)) for k in keys),'new_independent_holdouts':0,'frozen_cells_pairs_landscapes':frozen,'source_audit_rows':len(audit)}
c.commit()
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
result['integrity']='ok'
print(json.dumps(result,indent=2))
