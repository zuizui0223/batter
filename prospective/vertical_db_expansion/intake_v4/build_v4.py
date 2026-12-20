"""Replay verified source intake against v3; retain frozen rows unchanged."""
import argparse,csv,sqlite3,shutil,json,pathlib,math
p=argparse.ArgumentParser()
p.add_argument('base');p.add_argument('output')
a=p.parse_args()
here=pathlib.Path(__file__).parent
assert pathlib.Path(a.base).resolve()!=pathlib.Path(a.output).resolve()
shutil.copyfile(a.base,a.output)
c=sqlite3.connect(a.output)
def read(f): return list(csv.DictReader(open(here/f,encoding='utf-8')))
def import_csv(f,table,types):
    rows=read(f);keys=list(rows[0])
    c.execute('CREATE TABLE '+table+' ('+','.join('"'+k+'" '+types.get(k,'TEXT') for k in keys)+')')
    c.executemany('INSERT INTO '+table+' VALUES ('+','.join('?' for k in keys)+')',[tuple(r[k] for k in keys) for r in rows])
    return rows
tai=import_csv('tai2004_counts.csv','v4_tai_source_counts',{k:'INTEGER' for k in ['lower_1996','upper_1996','lower_1997','upper_1997']})
duco=import_csv('duco2023_species_totals.csv','v4_duco_species_margins',{k:'INTEGER' for k in ['luzon_fragment','luzon_reforestation','mindanao_fragment','mindanao_reforestation']})
layers=import_csv('duco2023_layer_margins.csv','v4_duco_layer_margins',{'count':'INTEGER','effort_m2h':'REAL','richness':'INTEGER'})
tr=import_csv('trinidad2005_effort.csv','v4_trinidad_effort_margins',{k:'INTEGER' for k in ['ground_count','upper_count','harp_count','ground_net_h','upper_net_h']})
traits=import_csv('tai2004_traits.csv','v4_tai_traits',{'forearm_mm':'REAL','forearm_sd_mm':'REAL','forearm_n':'INTEGER'})
site=import_csv('tai2004_site.csv','v4_tai_site',{'lat':'REAL','lon':'REAL','canopy_m':'REAL','emergent_min_m':'REAL','emergent_max_m':'REAL'})
assert {r['taxon_original'] for r in traits}=={r['taxon_original'] for r in tai[:8]}
audit=import_csv('candidate_audit.csv','v4_candidate_audit',{'attachment_row':'INTEGER'})
assert [sum(int(r[k]) for r in tai[:8]) for k in ['lower_1996','upper_1996','lower_1997','upper_1997']]==[76,103,62,291]
assert sum(sum(int(r[k]) for k in ['lower_1996','upper_1996','lower_1997','upper_1997']) for r in tai)==534
assert [sum(int(r[k]) for r in duco) for k in list(duco[0])[1:]]==[2574,606,2959,9193]
assert sum(int(r['count']) for r in layers)==15332 and math.isclose(sum(float(r['effort_m2h']) for r in layers),4014878.4)
assert [sum(int(r[k]) for r in tr) for k in ['ground_count','upper_count','harp_count']]==[1831,130,76]
assert c.execute("select count(*) from binary_observations where lower(landscape_id)='tai'").fetchone()[0]==0
source='https://doi.org/10.1017/S0266467404006145'
c.execute('''CREATE TABLE v4_tai_native (landscape_id TEXT, year INTEGER, taxon_original TEXT, layer TEXT, count INTEGER, effort_net_h REAL, effort_m2h REAL, native_height_note TEXT, source_url TEXT, source_locator TEXT, inclusion TEXT, primary_key_note TEXT)''')
eff={1996:(972,1080),1997:(1201.25,1800.75)}
for r in tai:
    for year,(lo,up) in eff.items():
        for layer,h,e in [('lower','1.5 m net height',lo),('upper','16.5, 20.5, 24.5, 36.5 m net heights',up)]:
            c.execute('INSERT INTO v4_tai_native VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',('Tai',year,r['taxon_original'],layer,int(r[f'{layer}_{year}']),e,e*25,h,source,r['source_locator'],'source_excluded_savanna_visitor' if r is tai[-1] else 'source_analytic_community','layer pooled across nonmatched stations'))
cols=[r[1] for r in c.execute('pragma table_info(binary_observations)')]
c.execute('CREATE TABLE v4_tai_binary AS SELECT * FROM binary_observations WHERE 0')
for r in tai[:8]:
    key=r['taxon_original'].lower().replace(' ','_')
    for layer,idx in [('lower',0),('upper',1)]:
        d=dict(pair_id='Tai|capture|pooled|'+key,campaign_id='Henry2004_Tai',landscape_id='Tai',forest='Tai National Park (SRET)',condition='pooled',method='capture',layer=layer,taxon_original=r['taxon_original'],taxon_key=key,taxon_resolution='historical_original_name_pending_current_mapping',count=sum(int(r[f'{layer}_{y}']) for y in eff),count_status='source_exact',effort_m2h=sum(v[idx] for v in eff.values())*25,effort_upper_lower_ratio=2880.75/2173.25,native_height_note='lower 1.5 m; upper 16.5,20.5,24.5,36.5 m',effort_note='reported actual net-hours x 25 m2; separate stations but same landscape and years',unit_note='capture events, two recaptures across study not allocated',source_url=source,source_locator='Table 1 p24',role='retrospective_landscape_validation',rights='source factual transcription, redistribution license not verified',taxonomy_gate='historical_label_retained_current_mapping_pending',primary_admission='landscape_retrospective_only',effort_source_url=source,prior_analysis_exposure='historically_exposed',independent_holdout_eligible='false',capture_count_type='capture_events',view_id='v4_retrospective_binary',source_origin='Henry2004 Table 1',effort_quality='reported_net_h_times_net_area',count_unit='capture_record',analysis_gate='separate_stations_sensitivity_required_not_primary_heldout')
        c.execute('INSERT INTO v4_tai_binary VALUES ('+','.join('?' for k in cols)+')',[d.get(k) for k in cols])
# Explicit working inventory; never silently change primary or heldout tables.
c.execute('CREATE VIEW v4_retrospective_binary AS SELECT * FROM binary_observations UNION ALL SELECT * FROM v4_tai_binary')
old=c.execute('select count(*), count(distinct pair_id),count(distinct landscape_id) from binary_observations').fetchone()
new=c.execute('select count(*), count(distinct pair_id),count(distinct landscape_id) from v4_retrospective_binary').fetchone()
assert old==(1458,729,28) and new==(1474,737,29),(old,new)
assert c.execute('select sum(count) from v4_tai_binary').fetchone()[0]==532
assert c.execute('select count(*) from v4_tai_native').fetchone()[0]==36
old_tai=c.execute('select year,layer,taxon_original,count,effort_net_hours from exp_tai_layer_counts').fetchall()
assert len(old_tai)==24 and sum(x[3] for x in old_tai)==499
for x in old_tai:
    assert c.execute('select count,effort_net_h from v4_tai_native where year=? and layer=? and taxon_original=?',x[:3]).fetchone()==x[3:],x
# This is a descriptive capture-rate-weighted CWM, not a model fit.
cwms={}
for layer in ('lower','upper'):
    v=c.execute('select b.count/b.effort_m2h,t.forearm_mm from v4_tai_binary b join v4_tai_traits t using(taxon_original) where b.layer=?',(layer,)).fetchall()
    cwms[layer]=sum(rate*val for rate,val in v)/sum(rate for rate,val in v)

assert c.execute('select count(*) from v4_tai_binary where independent_holdout_eligible!="false"').fetchone()[0]==0
assert c.execute('select count(*) from v4_retrospective_binary where pair_id is null').fetchone()[0]==0
c.commit()
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
result={'base_binary_cells':old[0],'base_pairs':old[1],'base_landscapes':old[2],'retrospective_cells':new[0],'retrospective_pairs':new[1],'retrospective_landscapes':new[2],'new_independent_holdouts':0,'tai_source_captures':534,'tai_analytic_captures':532,'tai_new_vs_previously_selected':33,'tai_source_taxa':9,'tai_analytic_taxa':8,'tai_native_rows':36,'tai_effort_m2h':{'lower':54331.25,'upper':72018.75},'duco_marginal_captures':15332,'trinidad_marginal_captures':2037,'candidate_audit_rows':len(audit),'tai_forearm_source_coverage':8,'tai_capture_rate_weighted_forearm_mm':cwms,'tai_legacy_native_cells_match':24,'tai_exact_labels_in_frozen_trait_coverage':c.execute('select count(distinct taxon_key) from species_feature_coverage where taxon_key in (select taxon_key from v4_tai_binary)').fetchone()[0],'integrity':'ok'}
print(json.dumps(result,indent=2))
